#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace ortholoom {

struct Protein {
    uint32_t id = 0;
    uint32_t species_id = 0;
    std::string name;
    std::vector<uint8_t> seq;      // 0..19 standard AA (NCBI BLOSUM62 order), 20 = X/ambig
    std::vector<uint8_t> masked;   // 1 if low-complexity masked for seeding
    uint64_t seq_offset = 0;       // reserved
    uint32_t length() const { return static_cast<uint32_t>(seq.size()); }
};

struct Dataset {
    std::vector<std::string> species_names;
    std::vector<Protein> proteins;
    std::vector<uint64_t> species_aa;
    std::vector<uint32_t> species_count;
    uint64_t total_aa = 0;
    uint32_t num_species() const { return static_cast<uint32_t>(species_names.size()); }
    uint32_t num_proteins() const { return static_cast<uint32_t>(proteins.size()); }
};

struct Hit {
    uint32_t target = 0;
    int32_t raw_score = 0;
    float adj_score = 0.0f;
    float bitscore = 0.0f;
    float evalue = 0.0f;
    float pident = 0.0f;     // fraction identical among non-gap aligned cols [0,1]
    float norm_score = 0.0f; // OrthoFinder-style length & species-pair normalized score
    uint16_t aln_len = 0;
    uint16_t q_cov_len = 0;  // aligned residues in query
    uint16_t t_cov_len = 0;  // aligned residues in target
    uint16_t matches = 0;
    uint16_t mismatches = 0;
};

struct WeightedEdge {
    uint32_t u = 0;
    uint32_t v = 0;
    float weight = 0.0f;
};

struct Config {
    int threads = 1;
    // Alignment parameters
    double evalue_cutoff = 1e-2;
    double bitscore_min = 24.0;
    double short_bitscore_min = 20.0;
    uint32_t short_len_thresh = 80;
    int gap_open = 11;       // total penalty for length-1 gap = gap_open + gap_extend
    int gap_extend = 1;
    int xdrop_ungapped = 18;
    int min_ungapped_score = 34;
    int u_margin = 10;       // single-hit ungapped cutoff >= min_raw_needed - u_margin
    int u2_margin = 16;      // 2-hit diagonal ungapped cutoff >= min_raw_needed - u2_margin
    int extra_seed_wt = -1;  // -1=auto (0 if total_aa<=2.5M else 1), or explicit 0/1/2
    int seed_alpha = 13;     // 12 (RED12) or 13 (RED13 balanced)
    double comp_bias_scale = 1.0;
    double comp_bias_slack = 0.25;
    int max_cands_per_sp = 64;
    int max_hits_per_sp = 40;
    double min_q_or_t_cov = 0.20;
    bool use_comp_bias = true;
    bool use_seg_mask = true;
    // Graph / normalization parameters
    double rbnh_min_evalue = 1e-3;
    double rbnh_min_norm = 0.0;
    double inparalog_tie_tol = 0.98;
    double cross_hit_keep_ratio = 0.0; // 0 = disabled (RBNH + inparalog + symmetric best hits)
    double best_hit_tol = 0.99;        // tie tolerance for best hit in species
    int sym_mode = 0;                  // 0=pure RBNH+inparalog (refined by phylo_merge), 1=include sub-RBNH co-orthologs
    double edge_min_norm = 0.10;
    // MCL parameters
    double mcl_inflation = 1.5;
    int mcl_max_iter = 100;
    double mcl_prune_thresh = 1e-4;
    int mcl_max_k = 200;
    double mcl_self_loop_scale = 1.0; // 1.0 * max incident weight
    // Phylo refinement parameters
    bool enable_phylo = true;
    bool enable_phylo_merge = true;
    bool enable_disjoint_merge = true;
    double phylo_min_overlap_frac = 0.4;
    int phylo_min_overlap_species = 2;
    bool phylo_require_basal_both = true;
    double phylo_min_split_sep = 0.05;
    int phylo_max_og_size = 500;
    double merge_min_evalue = 1e-4;
    double merge_max_clock_ratio = 2.2;
    int merge_min_loss_adv = 2;
    // Post-clustering orphan rescue
    bool enable_rescue = true;
    double rescue_min_bitscore = 32.0;
    double rescue_min_evalue = 1e-4;
    double rescue_min_pident = 0.35;
    double rescue_min_qcov = 0.70;
    double rescue_margin = 1.25;
};

} // namespace ortholoom
