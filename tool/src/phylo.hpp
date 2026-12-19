#pragma once

#include "common.hpp"
#include "graph.hpp"
#include "matrix.hpp"
#include <cstdint>
#include <vector>

namespace ortholoom {

// Refines initial MCL orthogroups using species-tree inference (NJ + STRIDE-inspired duplication
// evidence + MAD rooting) and gene-tree root duplication (out-paralog) splitting.
// Also optionally performs conservative orphan rescue.
void refine_orthogroups_phylo(
    const Dataset& ds,
    const KarlinParams& kp,
    const std::vector<std::vector<Hit>>& hits_by_query,
    const GraphResult& gr,
    std::vector<uint32_t>& group_of_protein,
    const Config& cfg);

} // namespace ortholoom
