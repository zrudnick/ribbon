#pragma once

#include <cstdint>
#include <map>
#include <string>
#include <vector>

#include "quill/LogMacros.h"
#include "quill/Logger.h"

extern quill::Logger *logger;

// What snowdrop tells the user on stderr (see messages.cpp): warnings and errors
// through the logger, notes on skipped input counted and reported once at the
// end, the end-of-run summary of the output, and number and time formatting
// for the progress lines.

namespace snowdrop {
  // Input that was skipped, counted while reading and reported once at the
  // end of the run (report_skipped_input) instead of once per read
  struct SkippedInput {
    int64_t reads_without_barcode = 0;
    std::string first_read_without_barcode;
    int64_t invalid_mappings = 0;
    // With guides: chromosomes with alignments but no guides
    std::vector<std::string> chromosomes_without_guides;
  };
  extern SkippedInput skipped_input;

  // What the output holds, gathered while the final GTF is written
  // (write_final_output) and reported at the end of the run
  struct OutputSummary {
    int64_t transcripts = 0;
    int64_t single_exon = 0;
    int64_t annotated = 0; // with a reference_id
    std::vector<std::string> gene_ids;
    std::vector<int32_t> lengths;
    std::vector<int32_t> cells_per_transcript;
    std::map<std::string, int64_t> transcripts_per_cell;
    void add_transcript(const std::string& transcript_line, int32_t exons,
                        int32_t length);
  };
  extern OutputSummary output_summary;

  // A printf-style message as one string (for the macros below)
  std::string printf_text(const char *format, ...)
      __attribute__((format(printf, 1, 2)));
  // Removes the temporary directory of the run and exits with code 1
  [[noreturn]] void exit_after_error();
  // Prints a "[snowdrop] ..." line (no time, not coloured); a continued line
  // of the same block gets no tag and is indented to line up
  void print_snowdrop_line(bool continued, const char *format, ...)
      __attribute__((format(printf, 2, 3)));
  void report_skipped_input();
  void report_output_summary();

  std::string with_commas(int64_t n);
  std::string elapsed_text();
  void start_run_clock();
} // namespace snowdrop

// Warnings and errors, printf-style. Macros, so that the log line names the
// file and line of the call (the logger takes them from where LOG_* is).
// A warning: the run goes on.
#define log_warning(...) \
  LOG_WARNING(logger, "warning: {}", snowdrop::printf_text(__VA_ARGS__))
// An error the caller handles (it stops the run itself).
#define log_error(...)                                                     \
  do {                                                                     \
    LOG_ERROR(logger, "error: {}", snowdrop::printf_text(__VA_ARGS__));     \
    logger->flush_log();                                                   \
  } while (0)
// An error that ends the run at once (exit code 1).
#define fatal_error(...)                                                   \
  do {                                                                     \
    LOG_ERROR(logger, "error: {}", snowdrop::printf_text(__VA_ARGS__));     \
    snowdrop::exit_after_error();                                            \
  } while (0)
