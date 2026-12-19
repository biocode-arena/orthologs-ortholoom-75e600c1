#pragma once

#include "common.hpp"
#include "matrix.hpp"
#include <vector>

namespace ortholoom {

// Soft-masks low-complexity regions (SEG-inspired Shannon entropy filter) for seeding only.
void mask_low_complexity_regions(Dataset& ds, const Config& cfg);

// Computes all-vs-all significant protein hits (directed per query, sorted by target id).
// Optional exact_mode skips prefiltering (useful for recall benchmarking on small datasets).
std::vector<std::vector<Hit>> search_all_vs_all(
    Dataset& ds,
    const KarlinParams& kp,
    const Config& cfg,
    bool exact_mode = false);

// Computes pairwise Gotoh alignment between two proteins (banded for large pairs; used by phylo refinement).
Hit align_pair_exact(
    const Protein& q,
    const Protein& t,
    const KarlinParams& kp,
    const Config& cfg,
    double db_aa);

// Fast banded pairwise alignment for phylogenetic distance estimation on large proteins.
Hit align_pair_fast(
    const Protein& q,
    const Protein& t,
    const KarlinParams& kp,
    const Config& cfg,
    double db_aa);

} // namespace ortholoom
