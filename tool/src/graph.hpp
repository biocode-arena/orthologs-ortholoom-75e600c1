#pragma once

#include "common.hpp"
#include <vector>

namespace ortholoom {

struct NormParams {
    double a = 0.45;
    double b = 0.0;
    bool valid = false;
};

struct GraphResult {
    std::vector<WeightedEdge> edges; // undirected unique (u < v)
    std::vector<std::vector<std::pair<uint32_t, uint32_t>>> rbnh_pairs; // [A*S+B] -> pairs (q in A, h in B)
    std::vector<NormParams> norm_params; // [A*S+B]
    // Symmetrized best-hit lookup per protein for fast phylo distances / rescue
};

GraphResult build_orthogroup_graph(
    const Dataset& ds,
    std::vector<std::vector<Hit>>& hits_by_query,
    const Config& cfg);

} // namespace ortholoom
