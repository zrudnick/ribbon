#include "ribbon.h"
#include "predictions.h"
#include <map>
#include <tuple>

// -S: a bundle with more than this share of its coverage from multi-hit
// reads (NH > 1) is mostly repeats and is not assembled
extern float max_multi_read_share;

// minimum number for a transcript to be printed
extern int32_t min_transcript_len;
// See drop_shadowed_paths in flow.cpp (off with --keep-shadowed-paths)
extern bool drop_shadowed;
// With --quant: the directory of the read count tables (empty: off)
extern std::string quant_dir;
// UMI mode, and the deduplication it turns on (off with --keep-pcr-copies; see
// weight_reads_by_molecule)
extern bool smartseq3;
extern bool dedup_pcr_copies;

// The per-bundle assembly driver. infer_transcripts runs once for each bundle:
// it turns the reads into read groups and pre-graphs of groups, builds one
// splice graph per stranded pre-graph (splice_graph.cpp), fills the graphs with
// transfrags (transfrag.cpp) and extracts the transcripts (flow.cpp). A strand
// is '-' (negative), '+' (positive) or '.' (unknown); bp_coverage[strand] is
// the per-base coverage of the reads of that strand, with bp_coverage['.']
// holding the total (see get_region_coverage in coverage.cpp). state
// (AssemblyState, graph.h) carries the groups and pre-graphs between the steps.

namespace ribbon {

  // Adds a single-exon prediction for [start, end] that is not tied to a cell
  // or a strand, with the coverage per bp of the bundle, if it is longer than
  // min_transcript_len. Returns whether it was added.
  bool add_single_exon_prediction(BundleData *bundle, int32_t gene_count,
                                  uint32_t start, uint32_t end) {
    int32_t len = end - start + 1;
    if (len <= min_transcript_len) return false;

    int32_t ref_start = bundle->start;
    double cov = get_region_coverage('.', start - ref_start, end - ref_start,
                                     bundle->bp_coverage) / len;
    std::unique_ptr<CPrediction> p = std::make_unique<CPrediction>(
        gene_count - 1, nullptr, -1, start, end, cov, '.', len);
    p->exons.push_back(GSeg(start, end));
    p->exon_cov.push_back((float)cov);
    bundle->predictions.push_back(std::move(p));
    return true;
  }

  // Predicts single-exon transcripts from the coverage alone in unknown-strand
  // pre-graphs (state.pre_graph_list['.']): each segment is split at its trim
  // points and every piece above min_transcript_len is a prediction. Returns
  // the gene count.
  int32_t predict_unstranded_pre_graphs(BundleData *bundle,
                                        AssemblyState& state) {
    int32_t ref_start = bundle->start;
    BpCoverage& bp_coverage = bundle->bp_coverage;

    int32_t gene_count = 0;

    // These are neutral pre-graphs that do not overlap any signed reads
    for (int32_t b = 0; b < count_of(state.pre_graph_list['.']); b++) {
      PreGraphSegment *first_segment
          = state.pre_graph_segment_list['.']
                [state.pre_graph_list['.'][b]->start_node].get();
      // && (count_of(guides) || adaptive || pre_graph_list[1][b]->len >=
      // min_transcript_len)) { // there might be small transfrags that are
      // worth showing, but here we are ignoring them
      auto& neutral_pre_graph = state.pre_graph_list['.'][b];
      bool has_coverage = neutral_pre_graph->cov;
      bool has_few_multi_reads = has_coverage
          && (neutral_pre_graph->multi / neutral_pre_graph->cov)
                 <= max_multi_read_share;
      if (has_coverage && has_few_multi_reads) {
        // The pre-graph might contain multiple fragments of a transcript but
        // since we
        // don't know the complete structure -> print only the pieces that are
        // well represented
        PreGraphSegment *curr_pre_graph_segment = first_segment;
        bool made_prediction = false;
        while (curr_pre_graph_segment != NULL) {
          // The first segment that makes no prediction yet counts as a gene
          if (!made_prediction) { gene_count++; }

          // Split the node at its trim points and predict a transcript
          // for each piece that is long enough.
          std::vector<CTrimPoint> trim_point;
          // Sign should not matter as we are in a totally neutral zone
          find_all_trim_points(ref_start, '-', curr_pre_graph_segment->start,
                               curr_pre_graph_segment->end, bp_coverage,
                                   trim_point);

          uint32_t prediction_start = curr_pre_graph_segment->start;
          uint32_t prediction_end = curr_pre_graph_segment->end;

          for (int32_t i = 0; i < count_of(trim_point); i++) {
            if (trim_point[i].pos) {
              if (trim_point[i].start) {
                if (add_single_exon_prediction(
                        bundle, gene_count, prediction_start,
                        trim_point[i].pos - coverage_window_len))
                  made_prediction = true;
                prediction_start = trim_point[i].pos;
              } else {
                if (add_single_exon_prediction(bundle, gene_count, prediction_start,
                                               trim_point[i].pos))
                  made_prediction = true;
                prediction_start = trim_point[i].pos + coverage_window_len;
              }
            }
          }

          // The last piece, after the final trim point.
          if (add_single_exon_prediction(bundle, gene_count, prediction_start,
                                         prediction_end))
            made_prediction = true;
          curr_pre_graph_segment = curr_pre_graph_segment->next_node;
        }
      }
    }

    return gene_count;
  }

  // A pre-graph gets a splice graph if it has coverage and is long enough with
  // few enough multi-hit reads (with or without guides).
  static bool is_pre_graph_worth_processing(const PreGraph& pre_graph) {
    if (!pre_graph.cov) return false;
    bool has_few_multi_reads
        = (pre_graph.multi / pre_graph.cov) <= max_multi_read_share;
    bool is_long_enough = pre_graph.len >= min_transcript_len;
    return has_few_multi_reads && is_long_enough;
  }

  // Builds the splice graph and the transfrag index of each pre-graph of one
  // strand ('-' or '+') that is worth processing.
  static void get_stranded_splice_graphs(BundleData *bundle,
                                         AssemblyState& state,
                                         GraphTables& tables,
                                         char strand) {
    std::vector<GffObj *>& guides = bundle->guides;
    PreGraphList& pre_graphs = state.pre_graph_list[strand];
    PreGraphSegmentList& segments = state.pre_graph_segment_list[strand];

    // The data of each graph g of this strand (see GraphTables)
    SegmentNodesList& pre_graph_segment_to_graph_nodes
        = tables.pre_graph_segment_to_graph_nodes[strand];
    std::vector<SpliceGraph>& splice_graphs = tables.splice_graphs[strand];

    pre_graph_segment_to_graph_nodes.resize(count_of(segments));
    if (!count_of(pre_graphs)) return;

    // One graph slot per pre-graph; only the pre-graphs worth processing get a
    // graph (the others keep a node count of 0).
    int32_t pre_graph_count = count_of(pre_graphs);
    splice_graphs.resize(pre_graph_count);

    int32_t guide_cursor = 0;
    for (int32_t i = 0; i < pre_graph_count; i++) {
      SpliceGraph& graph = splice_graphs[i];

      // Each guide may add a source and a sink link to the graph.
      int32_t n_overlapping_guides = count_guides_overlapping_pre_graph(
          guides, strand, segments[pre_graphs[i]->start_node]->start,
          segments[pre_graphs[i]->last_node_id]->end, guide_cursor);
      graph.edge_count += 2 * n_overlapping_guides;

      if (is_pre_graph_worth_processing(*pre_graphs[i])) {
        graph.node_count = build_splice_graph(bundle, state, tables, strand, i);
        if (!graph.node_count) continue;

        graph.transfrag_index = build_transfrag_index(graph);
      }
    }
  }

  // Builds the splice graph and the transfrag index of each stranded pre-graph
  // that is worth processing. The graphs are left in tables.
  void get_splice_graphs(BundleData *bundle, AssemblyState& state,
                         GraphTables& tables) {
    for (char strand : {'-', '+'}) {
      get_stranded_splice_graphs(bundle, state, tables, strand);
    }
  }

  void free_pre_graphs(AssemblyState& state) {
    for (char strand : {'-', '.', '+'}) {
      state.pre_graph_segment_list[strand].clear();
      state.pre_graph_list[strand].clear();
    }
  }

  // Adds every read, or pair of reads, to the transfrags of its graph. Each
  // fragment also carries its raw / deduplicated count (raw_scale, 1 unless
  // weight_reads_by_molecule ran), for the raw coverage of the nodes.
  void fill_transfrags(BundleData *bundle, AssemblyState& state,
                       GraphTables& tables) {
    ReadList& reads = bundle->reads;

    for (int32_t n = 0; n < count_of(reads); n++) {
      bool has_raw = reads[n]->read_count_raw >= 0;
      float single_count = reads[n]->read_count;
      float single_raw = has_raw ? reads[n]->read_count_raw : 0;
      for (int32_t j = 0; j < count_of(reads[n]->pairs); j++) {
        int32_t np = reads[n]->pairs[j].mate;
        if (np > -1) {
          single_count -= reads[n]->pairs[j].count;
          if (has_raw) single_raw -= reads[n]->pairs[j].count_raw;
          if (n < np) {
            float raw_scale = has_raw && reads[n]->pairs[j].count > 0
                ? reads[n]->pairs[j].count_raw / reads[n]->pairs[j].count : 1;
            assign_fragment_to_transfrags(bundle, state, tables, n, np,
                                          reads[n]->pairs[j].count, raw_scale,
                                          1);
          }
        }
      }
      if (single_count > epsilon) {
        float raw_scale = has_raw ? std::max(1.0f, single_raw / single_count)
                                  : 1;
        // A mate without its other mate here (another bundle) is half of a
        // fragment for --quant: the two halves of a split pair make one
        float fragment_share = reads[n]->has_mapped_mate ? 0.5 : 1;
        assign_fragment_to_transfrags(bundle, state, tables, n, -1,
                                      single_count, raw_scale, fragment_share);
      }
    }
  }

  void free_read_groups(AssemblyState& state) {
    state.group.clear();
    free_list(state.read_group);
  }

  // Per graph: matches the guides, cleans the transfrags and extracts the
  // transcripts of each cell, then frees the graph. Returns the updated
  // gene_count.
  int32_t extract_transcripts_from_graphs(BundleData *bundle,
                                          GraphTables& tables,
                                          int32_t gene_count) {
    std::vector<GffObj *>& guides = bundle->guides;
    int32_t cell_count = count_of(bundle->cell_name);
    // The data of each graph g on a strand s (see GraphTables)

    // Process each graph: guides, transfrags, low-coverage flags and the
    // transcripts of each cell.
    for (char strand : {'-', '+'}) {
      for (int32_t i = 0; i < count_of(tables.splice_graphs[strand]); i++) {
        SpliceGraph& graph = tables.splice_graphs[strand][i];
        if (graph.node_count) {
          // Match the guides to the graph: their links to the source and sink
          // and their backbone transfrags (process_transfrags)
          std::vector<CGuide> matched_guides;
          if (count_of(guides))
            process_reference_guides(graph, strand, matched_guides, bundle);

          // Process transfrags to eliminate noise, and set compatibilities,
          // and node memberships
          process_transfrags(graph, matched_guides, bundle);

          // Find transcripts now
          // mark nodes/junctions in the graph that are below the (10%)
          // coverage threshold
          BitVec low_cov_flags(graph.node_count + graph.edge_count);
          FlowContext context = {graph, strand, bundle, 0};
          mark_low_coverage_nodes_and_edges(context, low_cov_flags);

          // Keep the cells' abundances from before the flow, and where this
          // graph's predictions start, for drop_shadowed_paths.
          std::vector<std::vector<float>> original_cell_abundance;
          if (drop_shadowed || !quant_dir.empty())
            for (const auto& transfrag : graph.transfrag)
              original_cell_abundance.push_back(transfrag->cell_abundance);
          int32_t first_prediction = count_of(bundle->predictions);

          // For all single cells in the bundle compute their transcripts
          // independently
          for (int32_t c = 0; c < cell_count; c++) {
            context.cell = c;
            gene_count = find_transcripts(context, gene_count,
                                          low_cov_flags);
          }

          // Take cells off the paths that other paths explain better, then
          // forget the graph paths.
          if (drop_shadowed)
            drop_shadowed_paths(context, original_cell_abundance,
                                first_prediction);
          // With --quant: keep what the re-split of shared coverage needs (it
          // runs after the filters, see resplit_quant_coverage), with the
          // bundle's mean fragment size (see assign_fragment_to_transfrags)
          if (!quant_dir.empty()) {
            double fragments = 0, bases = 0;
            for (int32_t c = 0; c < count_of(bundle->cell_placed_fragments);
                 c++) {
              fragments += bundle->cell_placed_fragments[c];
              bases += bundle->cell_fragment_bases[c];
            }
            if (fragments > 0)
              save_quant_paths(context, original_cell_abundance,
                               first_prediction, bases / fragments);
          }
          for (int32_t p = first_prediction; p < count_of(bundle->predictions);
               p++)
            if (bundle->predictions[p]) bundle->predictions[p]->path_nodes.clear();
        }
        // Clean up what can be cleaned
        graph.transfrag_index = TransfragIndex();
        graph.transfrag.clear();
        graph.nodes.clear();
      }

      // Final clean up of the strand: the map from segments to graph nodes
      tables.pre_graph_segment_to_graph_nodes[strand].clear();
    }

    return gene_count;
  }

  // The count of read i that is in none of its pairs (the code everywhere
  // recomputes it as read_count minus the pair counts)
  float unpaired_count(const ReadList& reads, int32_t i) {
    float count = reads[i]->read_count;
    for (int32_t j = 0; j < count_of(reads[i]->pairs); j++)
      if (reads[i]->pairs[j].mate > -1) count -= reads[i]->pairs[j].count;
    return count > 0 ? count : 0.0f;
  }

  // Scales pair j of read i by factor, on both reads of the pair (the read and
  // its mate each hold the pair's count), and their read_count with it, so
  // that their unpaired counts do not change.
  void scale_pair_count(ReadList& reads, int32_t i, int32_t j, float factor) {
    int32_t mate = reads[i]->pairs[j].mate;
    float old_count = reads[i]->pairs[j].count;
    float new_count = old_count * factor;
    reads[i]->pairs[j].count = new_count;
    reads[i]->read_count -= old_count - new_count;
    for (int32_t k = 0; k < count_of(reads[mate]->pairs); k++)
      if (reads[mate]->pairs[k].mate == i) {
        float old_mate_count = reads[mate]->pairs[k].count;
        float new_mate_count = old_mate_count * factor;
        reads[mate]->pairs[k].count = new_mate_count;
        reads[mate]->read_count -= old_mate_count - new_mate_count;
        break;
      }
  }

  // In UMI mode: counts each molecule once instead of every PCR copy. Copies of
  // a molecule share its UMI but not always their alignment (SmartSeq3
  // amplifies full-length cDNA before tagmentation, so read 2 often differs),
  // so a UMI molecule is (cell, UMI, strand) in the bundle: its reads weigh
  // 1 / nh in total, shared over its pairs and unpaired reads in proportion to
  // their counts. Internal reads (no UMI) can only be recognized as copies when
  // the whole pair is identical: such a pair (folded in process_read_in)
  // weighs at most 1 / nh. The counts before this are kept in read_count_raw
  // and each pair's count_raw (junction n_reads, filled at read time, stays raw).
  void weight_reads_by_molecule(BundleData *bundle) {
    if (!smartseq3 || !dedup_pcr_copies) return;
    ReadList& reads = bundle->reads;
    int32_t n_reads = count_of(reads);
    for (auto& read : reads) {
      read->read_count_raw = read->read_count;
      for (ReadPair& pair : read->pairs) pair.count_raw = pair.count;
    }

    // UMI molecules: the reads of each (cell, UMI, strand)
    std::map<std::tuple<int32_t, int32_t, char>, std::vector<int32_t>>
        molecules;
    for (int32_t i = 0; i < n_reads; i++)
      if (reads[i]->umi)
        molecules[{reads[i]->bc, reads[i]->umi, reads[i]->strand}].push_back(i);
    for (auto& molecule : molecules) {
      const std::vector<int32_t>& members = molecule.second;
      // The molecule's total count: its pairs (each once) and unpaired reads
      double total = 0;
      int32_t min_nh = 1000;
      auto counts_pair = [&](int32_t i, int32_t j) {
        int32_t mate = reads[i]->pairs[j].mate;
        return mate > i || (mate > -1 && reads[mate]->umi != reads[i]->umi);
      };
      for (int32_t i : members) {
        min_nh = std::min<int32_t>(min_nh, std::max<int32_t>(1, reads[i]->nh));
        total += unpaired_count(reads, i);
        for (int32_t j = 0; j < count_of(reads[i]->pairs); j++)
          if (counts_pair(i, j)) total += reads[i]->pairs[j].count;
      }
      if (total <= 0) continue;
      // Never weigh a molecule up
      float factor = std::min(1.0, (1.0 / min_nh) / total);
      if (factor >= 1) continue;
      for (int32_t i : members) {
        float unpaired = unpaired_count(reads, i);
        for (int32_t j = 0; j < count_of(reads[i]->pairs); j++)
          if (counts_pair(i, j)) scale_pair_count(reads, i, j, factor);
        reads[i]->read_count -= unpaired * (1 - factor);
      }
    }

    // Internal reads: an identical pair, or the identical unpaired copies of a
    // read, weigh at most 1 / nh
    for (int32_t i = 0; i < n_reads; i++) {
      if (reads[i]->umi) continue;
      float max_count = 1.0f / std::max<int32_t>(1, reads[i]->nh);
      float unpaired = unpaired_count(reads, i);
      for (int32_t j = 0; j < count_of(reads[i]->pairs); j++) {
        int32_t mate = reads[i]->pairs[j].mate;
        if (mate > i && !reads[mate]->umi
            && reads[i]->pairs[j].count > max_count)
          scale_pair_count(reads, i, j, max_count / reads[i]->pairs[j].count);
      }
      if (unpaired > max_count) reads[i]->read_count -= unpaired - max_count;
    }
  }

  // Assembles the transcripts of one bundle (called by process_bundle in
  // threads.cpp): finishes the junction support and coverage, then builds
  // the splice graphs and extracts the transcripts.
  void infer_transcripts(BundleData *bundle) {
    weight_reads_by_molecule(bundle);
    compute_junction_support(bundle);

    ReadList& reads = bundle->reads;
    JunctionList& junction = bundle->junction;
    std::vector<GffObj *>& guides = bundle->guides;

    mark_guides_with_covered_introns(guides);

    // Form groups on strands: all groups below are kept per strand ('-', '.'
    // unknown, '+')
    AssemblyState state(junction, count_of(reads));
    propagate_junction_support(bundle, state);
    assign_reads_to_groups(bundle, state);
    merge_close_groups(bundle, state);
    form_pre_graphs_from_groups(state);

    // Predict the unknown-strand pre-graphs from their coverage.
    int32_t gene_count = predict_unstranded_pre_graphs(bundle, state);

    // For the stranded pre-graphs: build a splice graph for each, put the reads
    // into the transfrags of the graphs, and extract the transcripts.
    bool has_stranded_groups = state.start_group['-'] != NULL
                               || state.start_group['+'] != NULL;
    if (has_stranded_groups) {
      GraphTables tables;
      // In UMI mode (on the mitochondrial chromosome, or everywhere with
      // umi_start_piles_everywhere): transcript starts from 5' UMI molecules,
      // used as trim points when the graph is built
      find_start_peaks(bundle);
      get_splice_graphs(bundle, state, tables);
      free_pre_graphs(state);
      fill_transfrags(bundle, state, tables);
      free_read_groups(state);
      gene_count = extract_transcripts_from_graphs(bundle, tables,
                                                   gene_count);
    } else {
      // No stranded groups: no graphs, only free what is left.
      free_pre_graphs(state);
      free_read_groups(state);
    }
  }

} // namespace ribbon
