#include "snowdrop.h"
#include <string_view>

// Turns BAM records into reads (CReadAln): strand from the tags, exons and
// junctions from the CIGAR, junction checks against the MD tag and pairing of
// mates.

// UMI mode (platform sq3 or sq3x): read 1 with a UMI has the orientation of
// the transcript
extern bool smartseq3;
// The platform and the rules it sets (see choose_platform)
extern std::string platform;
extern bool tso_invasion_check;
extern bool umi_start_piles_everywhere;
extern bool require_umi_starts;  // off with --keep-paths-without-umi-starts
extern GenomeFasta g_fasta;
extern std::string cram_ref;
extern bool fr_strand;
extern bool rf_strand;
// Anchor length for junction to be considered well supported
extern uint32_t junction_support;

namespace snowdrop {

  // To prevent repeated reallocation for each parsed read

  // Result of checking a mismatch position against the exon boundaries.
  enum JunctionScanResult { JS_OK, JS_VIOLATION, JS_OUT_OF_SEGS };

  // The tags snowdrop uses, in one pass over the record's tags; the first copy
  // of each, as bam_aux_get would find it
  ReadTags read_tags(GSamRecord *brec) {
    ReadTags tags;
    bool nh = false, hi = false, nm = false, nm_star = false, yc = false;
    bool bc = false, ub = false, md = false, xs = false, ts = false;
    bam1_t *b = brec->get_b();
    for (uint8_t *s = bam_aux_first(b); s; s = bam_aux_next(b, s)) {
      const char *t = bam_aux_tag(s);
      char type = (char)*s;
      auto is = [t](char a, char c) { return t[0] == a && t[1] == c; };
      auto first_char = [&]() {
        return type == 'A' || type == 'Z' ? (char)s[1] : (char)0;
      };
      if (!nh && is('N', 'H')) { nh = true; tags.nh = bam_aux2i(s); }
      else if (!hi && is('H', 'I')) { hi = true; tags.hi = bam_aux2i(s); }
      else if (!nm && is('N', 'M')) { nm = true; tags.nm = bam_aux2i(s); }
      else if (!nm_star && is('n', 'M')) {
        nm_star = true; tags.nm_star = bam_aux2i(s);
      }
      else if (!yc && is('Y', 'C')) { yc = true; tags.yc = bam_aux2i(s); }
      else if (!bc && is('B', 'C')) { bc = true; tags.bc = bam_aux2Z(s); }
      else if (!ub && is('U', 'B')) { ub = true; tags.ub = bam_aux2Z(s); }
      else if (!md && is('M', 'D')) { md = true; tags.md = bam_aux2Z(s); }
      else if (!xs && is('X', 'S')) { xs = true; tags.xs = first_char(); }
      else if (!ts && is('t', 's')) { ts = true; tags.ts = first_char(); }
    }
    return tags;
  }

  // Returns the strand ('+', '-' or '.') for a read: the tagged splice strand
  // if present, otherwise inferred from the library type (--fr/--rf), read
  // pairing and orientation.
  char get_strand(GSamRecord *brec, const ReadTags& tags) {
    // XS gets priority; minimap2's ts is relative to the read, so flip it for
    // a reverse read
    char tagged = tags.xs;
    if (tagged == 0 && (tags.ts == '+' || tags.ts == '-'))
      tagged = brec->revStrand() ? (tags.ts == '+' ? '-' : '+') : tags.ts;
    char strand = (tagged == '+' || tagged == '-') ? tagged : '.';
    // Set strand if stranded library
    if (strand == '.' && (fr_strand || rf_strand)) {
      bool is_rev = brec->revStrand();
      // The orientation that means the + strand for a single read or for the
      // first read of a pair, given the library type.
      bool is_plus_orientation = (rf_strand && is_rev) || (fr_strand && !is_rev);
      if (brec->isPaired()) { // read is paired
        if (brec->pairOrder() == 1) { // first read in pair
          strand = is_plus_orientation ? '+' : '-';
        } else {
          strand = is_plus_orientation ? '-' : '+';
        }
      } else {
        strand = is_plus_orientation ? '+' : '-';
      }
    }
    return strand;
  }

  // Returns whether two exon-coordinate lists are identical (same count, same
  // start/end per exon).
  bool exon_match(SmallVec<GSeg, 2>& prev_exons, GVec<GSeg>& exons) {
    if (count_of(prev_exons) != exons.Count()) return false;

    for (int32_t i = 0; i < exons.Count(); i++) {
      if (prev_exons[i].end != exons[i].end
        || prev_exons[i].start != exons[i].start) {
          return false;
      }
    }

    return true;
  }

  // Checks whether a stored read has the same deletions next to its splice
  // sites as a new read (new_read_deletions: per intron, the deletion before
  // it in .start and after it in .end), so that such reads are not merged.
  bool junction_deletions_match(CReadAln *read,
                                GVec<GSeg>& new_read_deletions) {
    // Reads with a different number of junctions cannot share a deletion
    // pattern
    if (count_of(read->juncs) != new_read_deletions.Count()) return (false);

    // Compare the deletion lengths around each junction.
    for (int32_t i = 0; i < count_of(read->juncs); i++) {
      // Deletion length before junction i: gap between the end of exon i and
      // the junction start
      uint32_t start_j = read->segs[i].end - read->juncs[i]->start;
      // Deletion length after junction i: gap between the junction end and the
      // start of exon i+1
      uint32_t end_j = read->juncs[i]->end - read->segs[i + 1].start;
      if (start_j != new_read_deletions[i].start
          || end_j != new_read_deletions[i].end) return (false);
    }

    return (true);
  }

  // Records the exon segments of a new read as read's segments and registers
  // each junction between consecutive exons in the bundle's junction list
  // (adding the null junction first).
  static void process_exons(CReadAln *read, GSamRecord& brec,
                            JunctionList& junction, GReadAlnData& aln_data,
                            char strand) {
    for (int32_t i = 0; i < brec.exons.Count(); i++) {
      read->len += brec.exons[i].len();
      if (i) {
        // Register the intron before this exon in the bundle's junction list.
        if (!count_of(junction)) { // always add null junction first
          junction.push_back(std::make_unique<CJunction>(0, 0, '.'));
        }
        char j_strand = strand;
        uint32_t j_start = brec.exons[i - 1].end;
        uint32_t j_end = brec.exons[i].start;

        CJunction *shared_junction = add_junction_if_new(
            junction, std::make_unique<CJunction>(j_start, j_end, j_strand));
        if (count_of(aln_data.juncs))
          shared_junction->guide_match = aln_data.juncs[i - 1]->guide_match;
        if (shared_junction) {
          read->juncs.push_back(shared_junction);
        }
      }
      read->segs.push_back(brec.exons[i]);
    }
  }

  // Moves i (and rd_len) past the segments before parsed_len, then checks if the
  // segment at parsed_len lies within junction_support of its start or end;
  // extra_right shifts the end check for deletions.
  static JunctionScanResult advance_and_check_junction_support(CReadAln *rd,
                                                               int32_t parsed_len,
                                                               int32_t extra_right,
                                                               int32_t& i,
                                                               int32_t& rd_len) {
    while (i < count_of(rd->segs)
           && rd_len + (int32_t)rd->segs[i].len() < parsed_len) {
      rd_len += rd->segs[i].len();
      i++;
    }

    // Report a violation if the position is too close to an exon boundary.
    if (i == count_of(rd->segs)) return JS_OUT_OF_SEGS;
    bool too_close_to_start
        = i && parsed_len - rd->segs[i].start < junction_support;
    bool too_close_to_end = i < count_of(rd->segs) - 1
        && rd->segs[i].end + extra_right - parsed_len < junction_support;
    if (too_close_to_start || too_close_to_end) return JS_VIOLATION;
    return JS_OK;
  }

  // Returns true if the MD string of the read (mismatches and deletions)
  // has one within junction_support of an exon boundary.
  bool md_has_junction_violation(CReadAln *read, char *md_str,
                                 int32_t ref_start) {
    char *p = md_str;

    int32_t i = 0;
    int32_t parsed_len = ref_start;
    int32_t rd_len = 0;

    while (*p != '\0') {
      if (*p >= '0' && *p <= '9') {
        char *num_end = NULL;
        // Number of matching bases
        parsed_len += (uint32_t)strtoul(p, &num_end, 10);
        p = num_end;
        continue;
      }
      if (*p == '^') { // deletion --> found a problem with deletion

        int32_t del_length = 0; // tracking deletion length
        char del_base = *(++p);
        while (del_base >= 'A' && del_base <= 'Z') {
          del_length++;
          del_base = *(++p);
        }
        JunctionScanResult js = advance_and_check_junction_support(read,
            parsed_len, 1 - del_length, i, rd_len);
        if (js == JS_OUT_OF_SEGS) break;
        if (js == JS_VIOLATION) return true;
        parsed_len += del_length;
        continue;
      }
      if (*p >= 'A' && *p <= 'Z') { // mismatch
        JunctionScanResult js = advance_and_check_junction_support(read,
            parsed_len, 0, i, rd_len);
        if (js == JS_OUT_OF_SEGS) break;
        if (js == JS_VIOLATION) return true;
        parsed_len++;
      }
      p++;
    }

    return false;
  }

  // Returns true if the CIGAR of the read has an insertion within
  // junction_support of an exon boundary.
  bool cigar_has_junction_violation(CReadAln *read, bam1_t *b) {
    uint32_t *cigar = bam_get_cigar(b);
    int32_t i = 0;
    int32_t parsed_len = 0;
    int32_t rd_len = 0;

    for (uint32_t j = 0; j < b->core.n_cigar; ++j) {
      int32_t op = bam_cigar_op(cigar[j]);
      bool advances_reference = op == BAM_CMATCH || op == BAM_CEQUAL
                                || op == BAM_CDIFF || op == BAM_CDEL;
      if (advances_reference) {
        parsed_len += bam_cigar_oplen(cigar[j]);
      } else if (op == BAM_CINS) {
        JunctionScanResult js = advance_and_check_junction_support(read,
            parsed_len, 0, i, rd_len);
        if (js == JS_OUT_OF_SEGS) break;
        if (js == JS_VIOLATION) return true;
      }
    }

    return false;
  }

  // Returns true if the read has a mismatch, deletion or insertion (from MD
  // tag and CIGAR) within junction_support of an exon boundary, so that its
  // junctions are not trusted. Reads without an MD tag are not checked.
  bool mismatch_anchor(CReadAln *read, char *md_str, int32_t ref_start,
                       bam1_t *b) {
    if (md_str == NULL) return false;
    return md_has_junction_violation(read, md_str, ref_start)
        || cigar_has_junction_violation(read, b);
  }

  // Records that read `r` is paired with the read at `partner_idx`, adding
  // read_count to the count of that pair if it is already known, otherwise
  // adding a new pair.
  static void add_or_update_pair(CReadAln *r, int32_t partner_idx,
                                 float read_count) {
    bool not_found = true;
    for (int32_t i = 0; i < count_of(r->pairs); i++)
      if (r->pairs[i].mate == partner_idx) {
        r->pairs[i].count += read_count;
        not_found = false;
        break;
      }
    if (not_found) { // we didn't see the pairing before
      r->pairs.push_back({partner_idx, read_count});
    }
  }

  // Resolves pairing between read n and its mate: if the mate was already seen
  // (stored in hash_read), records the pair on both reads; otherwise stores read
  // n so its mate can find it later.
  static void process_pairs(ReadList& reads, int32_t read_idx,
                            GSamRecord& brec,
                            PairTable& hash_read,
                            int32_t curr_start, int32_t read_start, int32_t nh,
                            int32_t hi,
                            float read_count) {
    // Only consider mate pairing data if mates are on the same
    // chromosome/contig and are properly paired
    if (brec.refId() == brec.mate_refId()) {
      int32_t mate_start = brec.mate_start();
      // If pairstart is in a previous bundle we don't care about it
      if (curr_start <= mate_start) {
        uint64_t name_hash = std::hash<std::string_view>{}(brec.name());
        // The mate starts before us (or at our start): look it up by its key
        // (name, its start, hit index)
        if (mate_start <= read_start) {
          auto mate_it = hash_read.find({name_hash, mate_start, hi});
          const int32_t *mate_idx_ptr =
              mate_it == hash_read.end() ? NULL : &mate_it->second;
          // A mate folded into this very read (an identical copy) is no pair
          if (mate_idx_ptr) {
            if (*mate_idx_ptr != read_idx) {
              if (reads[*mate_idx_ptr]->nh > nh)
                read_count = float(1) / reads[*mate_idx_ptr]->nh;
              add_or_update_pair(reads[*mate_idx_ptr].get(), read_idx,
                                 read_count);
              add_or_update_pair(reads[read_idx].get(), *mate_idx_ptr,
                                 read_count);
            }
            hash_read.erase(mate_it);
          } else if (mate_start == read_start) {
            // Both mates start here and the mate comes after us: store
            // ourselves for it (both mates have this same key)
            hash_read.emplace(PairKey{name_hash, read_start, hi}, read_idx);
          }
        } else { // we might still see the pair in the future
          // Store this read under its own key so its mate can find it.
          hash_read.emplace(PairKey{name_hash, read_start, hi}, read_idx);
        }
      }
    } //<-- if mate is mapped on the same chromosome
  }

  // A key from a read's strand, cell and UMI number (see
  // BundleData::reads_at_start); reads with equal keys are still compared
  // field by field
  static uint64_t read_copy_key(char strand, int32_t cell_id, int32_t umi) {
    return ((uint64_t)(uint32_t)umi << 32)
           ^ ((uint64_t)(uint32_t)cell_id << 8) ^ (uint8_t)strand;
  }

  // The bucket of a key in a table of 2^k heads: the top bits of the key
  // times an odd constant. Not the low bits: for reads without a UMI, those
  // differ only by strand.
  static inline size_t start_bucket(uint64_t key, size_t size) {
    return (key * 0x9E3779B97F4A7C15ULL) >> (64 - __builtin_ctzll(size));
  }

  // Index of a stored read that this alignment is a copy of (same start,
  // strand, cell, UMI, aligned blocks and deletions next to splice sites),
  // or -1. Reads come sorted by start, so only the reads at this start, with
  // the same key, can be copies.
  int32_t find_identical_read(BundleData& bundle, GSamRecord& brec,
                              char strand, int32_t cell_id,
                              int32_t umi, uint64_t key) {
    // A new start: no stored read starts here yet
    if (bundle.reads_at_start_pos != (int32_t)brec.start) {
      bundle.reads_at_start.clear();
      bundle.reads_at_start_heads.clear();
      bundle.reads_at_start_pos = brec.start;
      return -1;
    }
    // A small pile: scan all its entries, newest first; a big one: only the
    // key's bucket
    auto& entries = bundle.reads_at_start;
    auto& heads = bundle.reads_at_start_heads;
    int32_t e = heads.empty() ? count_of(entries) - 1
                              : heads[start_bucket(key, heads.size())];
    for (; e >= 0; e = heads.empty() ? e - 1 : entries[e].next) {
      if (entries[e].key != key) continue;
      int32_t i = entries[e].read;
      CReadAln& read = *bundle.reads[i];
      if (read.strand != strand || read.bc != cell_id || read.umi != umi)
        continue;
      if (exon_match(read.segs, brec.exons)
          && junction_deletions_match(&read, brec.juncsdel))
        return i;
    }
    return -1;
  }

  // Piles of reads at one start smaller than this are scanned, bigger ones
  // get a hash table (BundleData::reads_at_start_heads)
  const int32_t index_pile_size = 64;

  // Stores a new read (index read, with hash key) among the reads at the
  // current start; builds the hash table once the pile is big, and doubles it
  // when it is half full
  static void add_read_at_start(BundleData& bundle, uint64_t key,
                                int32_t read) {
    auto& entries = bundle.reads_at_start;
    auto& heads = bundle.reads_at_start_heads;
    entries.push_back({key, read, -1});
    int32_t n = count_of(entries);
    if (n < index_pile_size) return;
    if (heads.empty() || (size_t)n * 2 > heads.size()) {
      // (Re)build the table with all entries
      heads.assign(heads.empty() ? 2 * index_pile_size : 2 * heads.size(), -1);
      for (int32_t e = 0; e < n; e++) {
        int32_t& head = heads[start_bucket(entries[e].key, heads.size())];
        entries[e].next = head; head = e;
      }
    } else {
      int32_t& head = heads[start_bucket(key, heads.size())];
      entries[n - 1].next = head; head = n - 1;
    }
  }

  // Adds one BAM alignment to the bundle: builds its CReadAln (or updates the
  // identical read that it duplicates), registers its junctions and their
  // support and pairs it with its mate (process_pairs).
  void process_read_in(int32_t curr_start, int32_t curr_end, BundleData& bundle,
                       PairTable& hash_read,
                       GReadAlnData& aln_data) {
    // Get the BAM record, the bundle lists and the properties of the alignment.
    GSamRecord& brec = *(aln_data.brec); // bam record
    ReadList& reads = bundle.reads; // list of reads gathered so far
    JunctionList& junction = bundle.junction; // junctions added so far
    char strand = aln_data.strand;
    int32_t nh = aln_data.nh;
    int32_t hi = aln_data.hi;
    int32_t read_start = brec.start;
    CReadAln *read = NULL; // read is initialized with NULL

    // Read the mismatch count and the cell barcode and UMI tags.
    const ReadTags& tags = aln_data.tags;
    double mismatch_count = (double)tags.nm; // read mismatch

    char *barcode = NULL;
    char *umi = NULL;
    // Read specific single cell data in process_read_in()
    barcode = tags.bc; // cell barcode
    umi = tags.ub; // UMI barcode

    if (!barcode || !strlen(barcode)) {
      // Counted, and reported once at the end of the run
      if (skipped_input.reads_without_barcode++ == 0)
        skipped_input.first_read_without_barcode = brec.name();
      return;
    }

    // Get the cell number from the cell barcode; a barcode not seen before in
    // this bundle gets the next free number
    auto cell_it = bundle.cell_name.find(barcode);
    if (cell_it == bundle.cell_name.end())
      cell_it = bundle.cell_name
                    .emplace(barcode, count_of(bundle.cell_name)).first;
    int32_t cell_id = cell_it->second;

    // The same for the UMI, numbered from 1 (0: no UMI)
    int32_t umi_id = 0;
    if (umi && *umi) {
      auto umi_it = bundle.umi_id.find(umi);
      if (umi_it == bundle.umi_id.end())
        umi_it = bundle.umi_id.emplace(umi, count_of(bundle.umi_id) + 1).first;
      umi_id = umi_it->second;
    }

    // In smartseq3 mode read 1 with umi has the same orientation as transcript
    if (smartseq3) {
      if (umi && strlen(umi)) { // read has UMI bar code
        char ustrand = '.';
        if (brec.flags() & BAM_FREAD1) { // read 1
          if (brec.flags() & BAM_FREVERSE) ustrand = '-';
          else ustrand = '+';
        }
        if (brec.flags() & BAM_FREAD2) { // read 2
          if (brec.flags() & BAM_FREVERSE) ustrand = '+';
          else ustrand = '-';
        }
        // Conflicting strands -> read is probably incorrect; do not use it
        if (strand != '.' && ustrand != strand) return;
        strand = ustrand;
      }
    }

    // A copy of a stored read (same alignment, cell and UMI) adds to that
    // read's count instead of making a new read. It still adds to read_count
    // below: copies are folded, not deduplicated.
    uint64_t copy_key = read_copy_key(strand, cell_id, umi_id);
    int32_t read_idx = find_identical_read(bundle, brec, strand, cell_id,
                                           umi_id, copy_key);

    // Extend the bundle to this alignment and count it.
    if (bundle.end < curr_end) {
      bundle.start = curr_start;
      bundle.end = curr_end;
    }
    bundle.num_reads++; // number of reads gets increased no matter what

    // Set up a new read, or update the read that this alignment duplicates.
    if (read_idx < 0) { // a new read

      std::unique_ptr<CReadAln> new_read = std::make_unique<CReadAln>(
          strand, nh, cell_id, umi_id, brec.start, brec.end);
      new_read->is_read1 = (brec.flags() & BAM_FREAD1) != 0;
      new_read->has_mapped_mate = brec.isPaired()
          && (brec.flags() & BAM_FMUNMAP) == 0;
      if (smartseq3 && umi_id) new_read->umi_strand = strand;
      read = new_read.get();

      process_exons(read, brec, junction, aln_data, strand);
      reads.push_back(std::move(new_read));
      read_idx = count_of(reads) - 1;
      add_read_at_start(bundle, copy_key, read_idx);
    } else if (nh < reads[read_idx]->nh) {
      // A copy keeps the smallest nh, so the multi-hit share is the best one
      reads[read_idx]->nh = nh;
    }

    // Extend the end of the bundle if the alignment reaches past it.
    if ((int32_t)brec.end > curr_end) {
      curr_end = brec.end;
      bundle.end = curr_end;
    }

    // Add the alignment's weight (shared by its hits) to the read count.
    float read_count = (float)tags.yc; // alignment count
    if (!read_count) read_count = 1;

    read_count /= nh;
    // Increase single count just in case we don't see the pair
    reads[read_idx]->read_count += read_count;

    // Store the mismatch count per junction so that we can eliminate it later
    if (!mismatch_count) {
      // Paired mismatch : big problem with STAR alignments
      mismatch_count = (double)tags.nm_star;
      if (brec.isPaired()) mismatch_count /= 2;
    }
    if (brec.clipL) mismatch_count++;
    if (brec.clipR) mismatch_count++;

    if (count_of(reads[read_idx]->juncs)) {
      bool mismatch = false;
      if (mismatch_count / reads[read_idx]->len > mismatch_frac) mismatch = true;
      else if (mismatch_count && count_of(reads[read_idx]->juncs)) {
        // Penalize mismatch that's too close to ss
        if (brec.clipL
            && reads[read_idx]->segs[0].len() < junction_support
            + brec.clipL) mismatch = true;
        else if (brec.clipR
                 && reads[read_idx]->segs.back().len() < junction_support
                 + brec.clipR) mismatch = true;
        // Or a mismatch, deletion or insertion near an exon boundary
        else if (mismatch_anchor(reads[read_idx].get(), tags.md,
                                 curr_start, brec.get_b())) mismatch = true;
      }

      // If read is PacBio we might want to increase the mismatch fraction,
      // although the nm only gets used for longintrons
      for (int32_t i = 0; i < count_of(reads[read_idx]->juncs); i++) {
        if (mismatch || nh > 2) reads[read_idx]->juncs[i]->nm += read_count;
        if (reads[read_idx]->segs[i].len() > long_intron_anchor
            && reads[read_idx]->segs[i + 1].len() > long_intron_anchor)
          reads[read_idx]->juncs[i]->mm += read_count;
        reads[read_idx]->juncs[i]->n_reads += read_count;
      }
    }

    // Pair the read with its mate.
    process_pairs(reads, read_idx, brec, hash_read, curr_start, read_start, nh,
                  hi, read_count);
  }

  // What a sample of the reads says about the platform (see choose_platform).
  struct PlatformSample {
    int64_t reads = 0;            // mapped primary alignments looked at
    int64_t umi_reads = 0;        // of them, with a UMI (non-empty UB tag)
    int64_t molecules = 0;        // distinct UMI molecules (read 1 5' ends)
    int64_t genome_molecules = 0; // of them, on chromosomes of the genome
    int64_t invasion_like = 0;    // of those, GGG in the 4 bases upstream
    int64_t control_like = 0;     // GGG 21-24 bp upstream (local background)
  };

  // The genome bases start..end (1-based, inclusive) of chrom, upper case, read
  // from the FASTA (malloc'ed, the caller frees it); NULL if chrom is not in
  // the genome. Shorter than asked at the end of the chromosome.
  char *fetch_bases(faidx_t *genome, const char *chrom, int64_t start,
                    int64_t end) {
    if (!faidx_has_seq(genome, chrom)) return NULL;
    hts_pos_t len = 0;
    char *bases = faidx_fetch_seq64(genome, chrom, start - 1, end - 1, &len);
    for (hts_pos_t i = 0; bases && i < len; i++)
      bases[i] = toupper(bases[i]);
    return bases;
  }

  // True if the 4 genome bases from from to from + 3 (1-based) contain GGG on
  // the strand (CCC on the forward strand for '-').
  static bool has_ggg(faidx_t *genome, const std::string& chrom, int64_t from,
                      char strand) {
    if (from < 1) return false;
    char *bases = fetch_bases(genome, chrom.c_str(), from, from + 3);
    if (!bases) return false;
    bool found = false;
    if (strlen(bases) == 4) {
      char g = strand == '+' ? 'G' : 'C';
      int32_t run = 0;
      for (int32_t i = 0; i < 4 && !found; i++) {
        run = (bases[i] == g) ? run + 1 : 0;
        found = run == 3;
      }
    }
    free(bases);
    return found;
  }

  // Reads the first alignments of each input file (about max_reads in all,
  // the mitochondrial chromosome left out): how many have a UMI and, with a
  // genome, how many UMI molecules have GGG right before their 5' end, the
  // trace of TSO strand invasion, against the same 4 bases 20 bp further
  // upstream.
  static PlatformSample sample_reads(const std::vector<std::string>& in_files,
                                     faidx_t *genome) {
    const int64_t max_reads = 2000000;
    const int64_t enough_molecules = 50000;
    PlatformSample sample;
    std::unordered_set<std::string> seen;
    for (const std::string& file : in_files) {
      GSamReader reader(file.c_str(), cram_ref.empty() ? NULL : cram_ref.c_str());
      int64_t budget = max_reads / count_of(in_files);
      std::string chrom;
      bool chrom_in_genome = false;
      GSamRecord *brec;
      while (budget > 0 && sample.molecules < enough_molecules
             && (brec = reader.next()) != NULL) {
        std::unique_ptr<GSamRecord> owned(brec);
        if (brec->isUnmapped() || !brec->isPrimary()
            || (brec->flags() & BAM_FSUPPLEMENTARY)) continue;
        if (chrom != brec->refName()) {
          chrom = brec->refName();
          chrom_in_genome = genome && faidx_has_seq(genome, chrom.c_str());
        }
        if (is_mitochondrial(chrom)) continue;
        budget--; sample.reads++;
        const char *umi = brec->tag_str("UB");
        if (!umi || !*umi) continue;
        sample.umi_reads++;

        // A molecule: read 1 (or an unpaired read) with its UMI, cell, strand
        // and 5' end
        if (brec->isPaired() && !(brec->flags() & BAM_FREAD1)) continue;
        char strand = (brec->flags() & BAM_FREVERSE) ? '-' : '+';
        int64_t five_prime = strand == '+' ? brec->start : brec->end;
        const char *cell = brec->tag_str("BC");
        std::string key = std::string(cell ? cell : "") + ":" + umi + ":"
            + strand + ":" + std::to_string(five_prime);
        if (!seen.insert(key).second) continue;
        sample.molecules++;
        if (!chrom_in_genome) continue;
        sample.genome_molecules++;
        // The 4 bases upstream on the strand, and the control 20 bp further
        int64_t up = strand == '+' ? five_prime - 4 : five_prime + 1;
        int64_t control = strand == '+' ? up - 20 : up + 20;
        sample.invasion_like += has_ggg(genome, chrom, up, strand);
        sample.control_like += has_ggg(genome, chrom, control, strand);
      }
    }
    return sample;
  }

  // Sets the rules of the platform (--library): UMI mode (smartseq3), the
  // TSO-invasion check and the UMI start piles on every chromosome. With auto
  // the platform is chosen from a sample of the reads (sample_reads): no UMI
  // reads -> none; UMI reads whose 5' ends have GGG upstream more than
  // invasion_fold times as often as 20 bp further up -> sq3 (Smart-seq3, whose
  // TSO invades); otherwise sq3x (Smart-seq3xpress). Without a genome, or with
  // too few molecules to tell, UMI reads get the sq3 rules without the check
  // (the invasion piles then only start transcripts on the mitochondrial
  // chromosome). Returns false (after a message) if the choice is impossible.
  bool choose_platform(const std::vector<std::string>& in_files) {
    const double invasion_fold = 3;
    const int64_t min_molecules = 2000;
    // Below this share of UMI reads, a transcript without UMI starts is often
    // real, so we warn that the UMI-start rule may cost transcripts
    const double low_umi_percent = 5;
    faidx_t *genome = g_fasta.get();
    std::string reason;

    // The input files must exist before we sample them (FileIO::add checks
    // again, for the main pass).
    for (const std::string& file : in_files)
      if (file != "-" && (!std::filesystem::exists(file)
                          || std::filesystem::is_directory(file)))
        fatal_error("the input file %s does not exist", file.c_str());

    bool from_stdin = false;
    for (const std::string& file : in_files)
      if (file == "-") from_stdin = true;
    if (platform == "auto" && from_stdin) {
      log_error("with input from stdin, give --library (auto reads a "
                "sample of the input first)");
      return false;
    }

    // We sample the reads unless they come from stdin or the library has no
    // UMI reads: auto chooses the platform from the sample, and every UMI
    // library gets its share of UMI reads
    PlatformSample sample;
    bool sampled = !from_stdin && platform != "none";
    if (sampled) sample = sample_reads(in_files, genome);
    double umi_percent = sampled && sample.reads
        ? 100.0 * sample.umi_reads / sample.reads : -1;

    // Set when auto cannot tell Smart-seq3 from Smart-seq3xpress although
    // there is a genome: sq3 then runs without the invasion check
    bool invasion_undecided = false;
    if (platform == "auto") {
      char buf[512];
      if (sample.umi_reads == 0) {
        platform = "none";
        snprintf(buf, sizeof buf, "no UMI reads in %s sampled primary "
                 "alignments", with_commas(sample.reads).c_str());
        reason = buf;
      } else {
        // Only the molecules on chromosomes of the genome were checked
        double inv = sample.genome_molecules
            ? 100.0 * sample.invasion_like / sample.genome_molecules : 0;
        double ctl = sample.genome_molecules
            ? 100.0 * sample.control_like / sample.genome_molecules : 0;
        snprintf(buf, sizeof buf, "UMI reads %.1f%% of %s sampled primary "
                 "alignments; %s UMI molecules",
                 umi_percent,
                 with_commas(sample.reads).c_str(),
                 with_commas(sample.molecules).c_str());
        reason = buf;
        if (!genome) {
          platform = "sq3";
          reason += "; no --fasta";
        } else if (sample.genome_molecules < min_molecules) {
          platform = "sq3";
          invasion_undecided = true;
          reason += "; too few molecules to look for TSO strand invasion: "
                    "sq3 rules without the invasion check";
        } else {
          snprintf(buf, sizeof buf, "; GGG before %.1f%% of their 5' ends "
                   "(%.1f%% 20 bp further upstream)", inv, ctl);
          reason += buf;
          platform = inv > invasion_fold * std::max(ctl, 0.5) ? "sq3" : "sq3x";
        }
      }
    }

    // The rules of the platform
    smartseq3 = platform == "sq3" || platform == "sq3x";
    tso_invasion_check = platform == "sq3" && genome != NULL
                         && !invasion_undecided;
    umi_start_piles_everywhere = platform == "sq3x" || tso_invasion_check;
    // Always printed, also with --quiet: the library protocol changes the
    // results
    fprintf(stderr, "[snowdrop] library protocol %s%s%s%s\n", platform.c_str(),
            reason.empty() ? "" : " (", reason.c_str(),
            reason.empty() ? "" : ")");
    // Without a genome, auto cannot tell Smart-seq3 from Smart-seq3xpress,
    // so its note also names sq3x
    if (platform == "sq3" && !genome)
      print_snowdrop_line(true, "note: for Smart-seq3 data, giving the genome "
                        "with --fasta improves accuracy%s", reason.empty()
                        ? "" : "; for Smart-seq3xpress data, use -l sq3x");

    // With few UMI reads, missing UMI starts say little about a transcript
    if (smartseq3 && require_umi_starts && umi_percent >= 0
        && umi_percent < low_umi_percent)
      log_warning("only %.1f%% of the reads have a UMI, so the UMI-start "
                  "rule may drop real transcripts, especially with few cells; "
                  "for higher sensitivity, use "
                  "--keep-paths-without-umi-starts", umi_percent);
    return true;
  }

} // namespace snowdrop

//---- FileIO: merging the input files into one stream of records

// Heap order of the pending records: the first in genomic order is on top.
static bool comes_later(const std::unique_ptr<InputRecord>& a,
                        const std::unique_ptr<InputRecord>& b) {
  return *a < *b;
}

// The merge rank of a record's chromosome; records without one (unmapped,
// at the end of a file) come last.
int32_t FileIO::rank_of(int32_t file_idx, GSamRecord *brec) const {
  int32_t tid = brec->refId();
  if (tid < 0 || tid >= count_of(rank_of_tid[file_idx])) return INT32_MAX;
  return rank_of_tid[file_idx][tid];
}

// Adds a record to the heap of pending records.
void FileIO::push_pending(std::unique_ptr<InputRecord> rec) {
  pending_recs.push_back(std::move(rec));
  std::push_heap(pending_recs.begin(), pending_recs.end(), comes_later);
}

// Reads the next record of a file into the heap. Streams of several files
// must not go back to an earlier chromosome: that would interleave the
// files, so we stop with an error instead.
void FileIO::read_into_pending(int32_t file_idx) {
  // Reuse a spare record if we have one, otherwise make a new one
  std::unique_ptr<InputRecord> rec;
  if (!spare_recs.empty()) {
    rec = std::move(spare_recs.back());
    spare_recs.pop_back();
    if (!readers[file_idx]->next_into(*rec->brec)) {
      spare_recs.push_back(std::move(rec));
      return;
    }
    rec->file_idx = file_idx;
  } else {
    GSamRecord *new_brec = readers[file_idx]->next();
    if (new_brec == NULL) return;
    rec = std::make_unique<InputRecord>(new_brec, file_idx, 0);
  }
  GSamRecord *brec = rec->brec.get();
  int32_t rank = rank_of(file_idx, brec);

  // Check the order of a stream (one file alone is read as it is).
  if (!by_index && count_of(files) > 1) {
    if (rank < last_rank[file_idx]) {
      error = "Error: input file " + files[file_idx]
              + " is not sorted in the chromosome order of its header ("
              + brec->refName() + " comes after "
              + (last_rank[file_idx] < count_of(ref_order)
                     ? ref_order[last_rank[file_idx]] : "unplaced reads")
              + ").\nWith several input files, index each of them "
                "(samtools index) or sort them (samtools sort).";
      return;
    }
    last_rank[file_idx] = rank;
  }
  rec->ref_rank = rank;
  push_pending(std::move(rec));
}

// Builds the merge order of the chromosomes (the first file's header order,
// then names only later files have) and maps each file's tids to it.
void FileIO::build_ref_order() {
  std::unordered_map<std::string, int32_t> rank_of_name;
  for (auto& reader : readers) {
    sam_hdr_t *hdr = reader->header();
    rank_of_tid.emplace_back(hdr->n_targets);
    for (int32_t tid = 0; tid < hdr->n_targets; ++tid) {
      std::string name = hdr->target_name[tid];
      auto found = rank_of_name.emplace(name, count_of(ref_order));
      if (found.second) ref_order.push_back(name);
      rank_of_tid.back()[tid] = found.first->second;
    }
  }

  // The inverse map, for loading one chromosome of each file.
  for (auto& ranks : rank_of_tid) {
    tid_of_rank.emplace_back(ref_order.size(), -1);
    for (int32_t tid = 0; tid < count_of(ranks); ++tid)
      tid_of_rank.back()[ranks[tid]] = tid;
  }
}

// By index: once the pending records are used up, loads the first record of
// each file on the next chromosome that has any.
void FileIO::load_next_chromosome() {
  while (pending_recs.empty() && next_rank < count_of(ref_order)) {
    for (int32_t i = 0; i < count_of(readers); ++i) {
      int32_t tid = tid_of_rank[i][next_rank];
      if (tid >= 0 && readers[i]->seekRef(tid)) read_into_pending(i);
    }
    ++next_rank;
  }
}

// Returns the next record across all input files in genomic order (a k-way
// merge over each file's next unread record), refilling from whichever file
// the returned record came from. Returns NULL once every file is exhausted,
// or on an error (then error is set).
GSamRecord *FileIO::next() {
  // The previous record is done: keep it to read a later alignment into
  if (current_rec) spare_recs.push_back(std::move(current_rec));
  if (!error.empty()) return NULL;
  if (by_index) load_next_chromosome();
  if (pending_recs.empty()) return NULL;

  // Take the record that comes first and refill from its file.
  std::pop_heap(pending_recs.begin(), pending_recs.end(), comes_later);
  current_rec = std::move(pending_recs.back());
  pending_recs.pop_back();
  read_into_pending(current_rec->file_idx);
  if (!error.empty()) {
    current_rec.reset();
    return NULL;
  }
  return current_rec->brec.get();
}

// Opens all registered input files, decides how to merge them and loads the
// first records.
void FileIO::start() {
  for (const std::string& file : files) {
    readers.push_back(std::make_unique<GSamReader>(
        file.c_str(), cram_ref.empty() ? NULL : cram_ref.c_str()));
  }
  build_ref_order();

  // Several files are merged by index when every one of them has an index.
  by_index = count_of(files) > 1;
  for (int32_t i = 0; by_index && i < count_of(files); ++i)
    by_index = files[i] != "-" && readers[i]->loadIndex();

  // Load the first record of each file (by index: of the first chromosome).
  last_rank.assign(files.size(), 0);
  if (by_index) load_next_chromosome();
  else
    for (int32_t i = 0; i < count_of(readers); ++i) read_into_pending(i);
}

// Closes all input readers.
void FileIO::stop() {
  for (auto& reader : readers) reader->bclose();
}

// Registers an input file path (or "-" for stdin), after checking it exists.
void FileIO::add(const char *fn) {
  std::string sfn(fn);
  // Must exist and not be a directory
  bool is_stdin = sfn == "-";
  if (!is_stdin
      && (!std::filesystem::exists(fn) || std::filesystem::is_directory(fn))) {
    fatal_error("the input file %s does not exist", fn);
  }
  files.push_back(sfn);
}
