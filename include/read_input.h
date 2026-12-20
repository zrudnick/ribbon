#pragma once

#include "snowdrop.h"

// Turns BAM records into reads (CReadAln): strand from the tags, exons and
// junctions from the CIGAR, junction checks against the MD tag and pairing of
// mates.

namespace snowdrop {
  // The key a read waits under for its mate (see process_pairs): a 64-bit hash
  // of the read name, the start the pair is looked up by and the hit index.
  // Numbers instead of a "name-start.=hi" string: no string building per read.
  // Two names would need the same 64-bit hash, start and hit index in one
  // bundle to be confused, which practically never happens.
  struct PairKey {
    uint64_t name_hash;
    int32_t start;
    int32_t hi;
    bool operator==(const PairKey& o) const {
      return name_hash == o.name_hash && start == o.start && hi == o.hi;
    }
  };
  struct PairKeyHash {
    size_t operator()(const PairKey& k) const {
      uint64_t start_hi = ((uint64_t)(uint32_t)k.start << 32) | (uint32_t)k.hi;
      return k.name_hash ^ (start_hi * 0x9E3779B97F4A7C15ULL);
    }
  };
  // Reads waiting for their mate, by PairKey
  using PairTable = std::unordered_map<PairKey, int32_t, PairKeyHash>;

  char get_strand(GSamRecord *brec, const ReadTags& tags);
  ReadTags read_tags(GSamRecord *brec);
  char *fetch_bases(faidx_t *genome, const char *chrom, int64_t start,
                    int64_t end);

  void process_read_in(int32_t curr_start, int32_t curr_end, BundleData& bundle,
                       PairTable& hash_read,
                       GReadAlnData& aln_data);

  bool choose_platform(const std::vector<std::string>& in_files);
} // namespace snowdrop
