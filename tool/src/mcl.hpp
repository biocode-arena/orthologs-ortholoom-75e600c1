#pragma once

#include "common.hpp"
#include <cstdint>
#include <vector>

namespace ortholoom {

// Runs deterministic per-component sparse Markov Clustering (MCL) over undirected weighted edges.
// Returns group_of_protein (values in [0, num_groups), deterministic ordering).
std::vector<uint32_t> run_sparse_mcl(
    uint32_t num_nodes,
    const std::vector<WeightedEdge>& edges,
    const Config& cfg);

} // namespace ortholoom
