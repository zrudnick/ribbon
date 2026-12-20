#include "messages.h"

#include <algorithm>
#include <chrono>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <set>

// What snowdrop tells the user on stderr: warnings and errors go through the
// logger (one format and colour for all of them), and input that is skipped
// read by read is counted and reported once at the end, with a summary of
// what the output holds.

extern bool QUIET;
extern bool guided;
extern std::string out_fname;
extern std::string tmp_path; // the temporary directory of the run
extern std::string demultiplexed_dir;
extern std::string quant_dir;
extern std::map<std::string, double> frag_len_by_cell;

namespace snowdrop {

  SkippedInput skipped_input;
  OutputSummary output_summary;

  // When the run started, for the elapsed time of the progress lines
  static std::chrono::steady_clock::time_point run_start
      = std::chrono::steady_clock::now();

  // A printf-style message as one string
  std::string printf_text(const char *format, ...) {
    char buf[2048];
    va_list args;
    va_start(args, format);
    vsnprintf(buf, sizeof buf, format, args);
    va_end(args);
    return buf;
  }

  // After a fatal error: removes the temporary directory of the run
  // (out_dir/tmp_XXXXXX, made by mkdtemp in process_options) so no
  // half-written files stay behind, then exits with code 1.
  void exit_after_error() {
    logger->flush_log();
    std::string dir = tmp_path;
    while (!dir.empty() && dir.back() == '/') dir.pop_back();
    if (std::filesystem::path(dir).filename().string().rfind("tmp_", 0) == 0) {
      std::error_code ignored;
      std::filesystem::remove_all(dir, ignored);
    }
    std::exit(1);
  }

  // One "[snowdrop] ..." line on stderr, after the log lines queued before it.
  // With continued, the line belongs to the block above it: the tag is left
  // out and the text lines up under the first line's.
  void print_snowdrop_line(bool continued, const char *format, ...) {
    logger->flush_log();
    va_list args;
    va_start(args, format);
    fprintf(stderr, continued ? "         " : "[snowdrop] ");
    vfprintf(stderr, format, args);
    fprintf(stderr, "\n");
    va_end(args);
  }

  // 1234567 -> "1,234,567"
  std::string with_commas(int64_t n) {
    std::string digits = std::to_string(n < 0 ? -n : n);
    std::string out;
    for (size_t i = 0; i < digits.size(); i++) {
      if (i && (digits.size() - i) % 3 == 0) out += ',';
      out += digits[i];
    }
    return n < 0 ? "-" + out : out;
  }

  // The time since start_run_clock, as "42s", "3m 05s" or "1h 02m"
  std::string elapsed_text() {
    int64_t s = std::chrono::duration_cast<std::chrono::seconds>(
        std::chrono::steady_clock::now() - run_start).count();
    char buf[32];
    if (s < 60)
      snprintf(buf, sizeof buf, "%lds", (long)s);
    else if (s < 3600)
      snprintf(buf, sizeof buf, "%ldm %02lds", (long)(s / 60), (long)(s % 60));
    else
      snprintf(buf, sizeof buf, "%ldh %02ldm", (long)(s / 3600),
               (long)(s % 3600 / 60));
    return buf;
  }

  void start_run_clock() { run_start = std::chrono::steady_clock::now(); }

  // The value of a GTF attribute in a transcript line ("" if absent). The
  // name follows a space, or the tab before the first attribute.
  static std::string attribute_value(const std::string& line,
                                     const std::string& name) {
    const std::string key = name + " \"";
    size_t pos = 0;
    while ((pos = line.find(key, pos)) != std::string::npos
           && pos > 0 && line[pos - 1] != ' ' && line[pos - 1] != '\t')
      pos += key.size();
    if (pos == std::string::npos) return "";
    pos += key.size();
    size_t end = line.find('"', pos);
    return end == std::string::npos ? "" : line.substr(pos, end - pos);
  }

  // Counts one output transcript, from its transcript line.
  void OutputSummary::add_transcript(const std::string& line, int32_t exons,
                                     int32_t length) {
    transcripts++;
    if (exons == 1) single_exon++;
    if (!attribute_value(line, "reference_id").empty()) annotated++;
    gene_ids.push_back(attribute_value(line, "gene_id"));
    lengths.push_back(length);
    // The cells: one `cell "name:coverage"` attribute each
    int32_t cells = 0;
    const std::string key = " cell \"";
    size_t pos = 0;
    while ((pos = line.find(key, pos)) != std::string::npos) {
      pos += key.size();
      size_t colon = line.find(':', pos), end = line.find('"', pos);
      if (end == std::string::npos) break;
      size_t name_end = colon < end ? colon : end;
      transcripts_per_cell[line.substr(pos, name_end - pos)]++;
      cells++;
      pos = end;
    }
    cells_per_transcript.push_back(cells);
  }

  // The median of a list of numbers (sorts it)
  template <typename T> static T median_of(std::vector<T>& values) {
    if (values.empty()) return 0;
    std::sort(values.begin(), values.end());
    return values[values.size() / 2];
  }

  // The peak memory of the run, from /proc (empty where there is none)
  static std::string peak_memory_text() {
    std::ifstream status("/proc/self/status");
    std::string key;
    while (status >> key) {
      if (key == "VmHWM:") {
        double kb;
        status >> kb;
        char buf[32];
        if (kb >= 1024 * 1024)
          snprintf(buf, sizeof buf, "%.1f GB", kb / (1024 * 1024));
        else
          snprintf(buf, sizeof buf, "%.0f MB", kb / 1024);
        return buf;
      }
      status.ignore(1 << 10, '\n');
    }
    return "";
  }

  // The end-of-run summary: what the output holds and where it is, for the
  // work that comes after (not how snowdrop got there).
  void report_output_summary() {
    if (QUIET) return;
    OutputSummary& o = output_summary;
    std::set<std::string> genes(o.gene_ids.begin(), o.gene_ids.end());
    std::string memory = peak_memory_text();
    print_snowdrop_line(false, "done in %s%s", elapsed_text().c_str(),
                      memory.empty() ? ""
                                     : (" (peak memory " + memory + ")").c_str());
    print_snowdrop_line(false, "output: %s", out_fname == "stdout"
                                        ? "standard output" : out_fname.c_str());
    if (!demultiplexed_dir.empty())
      print_snowdrop_line(true, "  per-cell GTFs: %s/ (%s files)",
                        demultiplexed_dir.c_str(),
                        with_commas(frag_len_by_cell.size()).c_str());
    if (!quant_dir.empty())
      print_snowdrop_line(true, "  read count tables: %s/ (%s cells + pooled.quant)",
                        quant_dir.c_str(),
                        with_commas(frag_len_by_cell.size()).c_str());
    print_snowdrop_line(false, "final report:");
    print_snowdrop_line(true, "  transcripts: %s in %s genes (%s multi-exon, %s "
                      "single-exon)", with_commas(o.transcripts).c_str(),
                      with_commas(genes.size()).c_str(),
                      with_commas(o.transcripts - o.single_exon).c_str(),
                      with_commas(o.single_exon).c_str());
    if (guided)
      print_snowdrop_line(true, "  matching a -G transcript (reference_id): %s; "
                        "novel: %s", with_commas(o.annotated).c_str(),
                        with_commas(o.transcripts - o.annotated).c_str());
    if (o.transcripts) {
      print_snowdrop_line(true, "  median length: %s bp",
                        with_commas(median_of(o.lengths)).c_str());
      std::vector<int32_t>& per_transcript = o.cells_per_transcript;
      int32_t median_cells = median_of(per_transcript);
      print_snowdrop_line(true, "  cells per transcript: median %d, range %d-%d",
                        median_cells, per_transcript.front(),
                        per_transcript.back());
    }
    // Cells: every cell with alignments, transcripts or not
    std::vector<int64_t> per_cell;
    for (const auto& cell : frag_len_by_cell) {
      auto it = o.transcripts_per_cell.find(cell.first);
      per_cell.push_back(it == o.transcripts_per_cell.end() ? 0 : it->second);
    }
    if (!per_cell.empty()) {
      int64_t with_transcripts = std::count_if(
          per_cell.begin(), per_cell.end(), [](int64_t n) { return n > 0; });
      int64_t median_transcripts = median_of(per_cell);
      print_snowdrop_line(true, "  cells with transcripts: %s of %s",
                        with_commas(with_transcripts).c_str(),
                        with_commas(per_cell.size()).c_str());
      print_snowdrop_line(true, "  transcripts per cell: median %s, range %s-%s",
                        with_commas(median_transcripts).c_str(),
                        with_commas(per_cell.front()).c_str(),
                        with_commas(per_cell.back()).c_str());
    }
  }

  // Reports the input that was skipped during the run, one line per kind.
  void report_skipped_input() {
    const SkippedInput& s = skipped_input;
    if (s.reads_without_barcode)
      log_warning("skipped %s alignments without a cell barcode (BC tag), "
                  "for example read %s",
                  with_commas(s.reads_without_barcode).c_str(),
                  s.first_read_without_barcode.c_str());
    if (s.invalid_mappings)
      log_warning("skipped %s alignments with an invalid position or under "
                  "10 bp aligned", with_commas(s.invalid_mappings).c_str());
    if (!s.chromosomes_without_guides.empty()) {
      std::string names;
      for (size_t i = 0; i < s.chromosomes_without_guides.size() && i < 5; i++)
        names += (i ? ", " : "") + s.chromosomes_without_guides[i];
      if (s.chromosomes_without_guides.size() > 5) names += ", ...";
      // A note, not a warning: unplaced contigs often have no annotation
      LOG_INFO(logger, "note: {} sequences with alignments have no transcripts "
               "in the -G annotation ({}); reads there were assembled de novo",
               s.chromosomes_without_guides.size(), names);
    }
  }
} // namespace snowdrop
