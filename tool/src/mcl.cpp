#include "mcl.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <numeric>
#include <thread>
#include <utility>
#include <vector>

namespace ortholoom {
namespace {

struct DSU {
    std::vector<uint32_t> parent;
    std::vector<uint32_t> rank;
    explicit DSU(uint32_t n) : parent(n), rank(n, 0) {
        std::iota(parent.begin(), parent.end(), 0u);
    }
    uint32_t find(uint32_t x) {
        while (parent[x] != x) {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        return x;
    }
    void unite(uint32_t a, uint32_t b) {
        a = find(a);
        b = find(b);
        if (a == b) return;
        if (rank[a] < rank[b]) std::swap(a, b);
        parent[b] = a;
        if (rank[a] == rank[b]) ++rank[a];
    }
};

using SparseCol = std::vector<std::pair<uint32_t, double>>;

std::vector<std::vector<uint32_t>> mcl_component(
    const std::vector<uint32_t>& nodes,
    const std::vector<std::tuple<uint32_t, uint32_t, double>>& local_edges,
    const Config& cfg) {

    const uint32_t k = static_cast<uint32_t>(nodes.size());
    if (k <= 2) {
        return {nodes};
    }

    std::vector<SparseCol> cur(k), nxt(k);
    std::vector<double> max_w(k, 0.0);
    for (const auto& [u, v, w] : local_edges) {
        cur[u].emplace_back(v, w);
        cur[v].emplace_back(u, w);
        if (w > max_w[u]) max_w[u] = w;
        if (w > max_w[v]) max_w[v] = w;
    }

    // Add self-loops scaled by maximum incident edge weight (standard MCL convention)
    for (uint32_t j = 0; j < k; ++j) {
        double sl = std::max(1e-6, cfg.mcl_self_loop_scale * max_w[j]);
        cur[j].emplace_back(j, sl);
        double sum = 0.0;
        for (const auto& [r, w] : cur[j]) sum += w;
        double inv = 1.0 / sum;
        for (auto& [r, w] : cur[j]) w *= inv;
        std::sort(cur[j].begin(), cur[j].end(), [](const auto& a, const auto& b) {
            return a.first < b.first;
        });
    }

    std::vector<double> acc(k, 0.0);
    std::vector<uint32_t> seen(k, 0);
    std::vector<uint32_t> touched;
    touched.reserve(std::min<uint32_t>(k, 256));
    uint32_t gen = 1;

    const double inflation = cfg.mcl_inflation;
    const double prune_thresh = cfg.mcl_prune_thresh;
    const size_t max_k = static_cast<size_t>(std::max(1, cfg.mcl_max_k));

    for (int iter = 0; iter < cfg.mcl_max_iter; ++iter) {
        double max_chaos = 0.0;
        double max_diff = 0.0;

        for (uint32_t j = 0; j < k; ++j) {
            if (++gen == 0) {
                std::fill(seen.begin(), seen.end(), 0);
                gen = 1;
            }
            touched.clear();
            for (const auto& [mid, w_mj] : cur[j]) {
                for (const auto& [row, w_rm] : cur[mid]) {
                    if (seen[row] != gen) {
                        seen[row] = gen;
                        acc[row] = w_rm * w_mj;
                        touched.push_back(row);
                    } else {
                        acc[row] += w_rm * w_mj;
                    }
                }
            }

            // Inflate & prune
            auto& out = nxt[j];
            out.clear();
            double sum = 0.0;
            double max_val = 0.0;
            for (uint32_t r : touched) {
                double v = std::pow(acc[r], inflation);
                if (v > 0.0) {
                    acc[r] = v;
                    if (v > max_val) max_val = v;
                } else {
                    acc[r] = 0.0;
                }
            }
            const double cutoff = std::max(prune_thresh, prune_thresh * max_val);
            for (uint32_t r : touched) {
                if (acc[r] >= cutoff) {
                    out.emplace_back(r, acc[r]);
                }
            }
            if (out.empty() && !touched.empty()) {
                // Keep largest entry deterministically
                uint32_t best_r = touched[0];
                double best_v = acc[best_r];
                for (uint32_t r : touched) {
                    if (acc[r] > best_v || (acc[r] == best_v && r < best_r)) {
                        best_v = acc[r];
                        best_r = r;
                    }
                }
                out.emplace_back(best_r, 1.0);
            }
            if (out.size() > max_k) {
                std::partial_sort(out.begin(), out.begin() + static_cast<std::ptrdiff_t>(max_k), out.end(),
                    [](const auto& a, const auto& b) {
                        if (a.second != b.second) return a.second > b.second;
                        return a.first < b.first;
                    });
                out.resize(max_k);
            }
            for (const auto& [r, v] : out) sum += v;
            double inv = (sum > 0.0) ? (1.0 / sum) : 1.0;
            double col_max = 0.0, col_sq = 0.0;
            for (auto& [r, v] : out) {
                v *= inv;
                if (v > col_max) col_max = v;
                col_sq += v * v;
            }
            double chaos = std::max(0.0, col_max - col_sq);
            if (chaos > max_chaos) max_chaos = chaos;
            std::sort(out.begin(), out.end(), [](const auto& a, const auto& b) {
                return a.first < b.first;
            });

            // Quick convergence diff against cur[j]
            size_t p1 = 0, p2 = 0;
            const auto& oldc = cur[j];
            while (p1 < oldc.size() || p2 < out.size()) {
                double d = 0.0;
                if (p1 < oldc.size() && p2 < out.size() && oldc[p1].first == out[p2].first) {
                    d = std::abs(oldc[p1].second - out[p2].second);
                    ++p1; ++p2;
                } else if (p2 == out.size() || (p1 < oldc.size() && oldc[p1].first < out[p2].first)) {
                    d = oldc[p1].second;
                    ++p1;
                } else {
                    d = out[p2].second;
                    ++p2;
                }
                if (d > max_diff) max_diff = d;
            }
        }
        cur.swap(nxt);
        if (iter >= 3 && (max_chaos < 1e-4 || max_diff < 1e-5)) break;
    }

    // Extract partition deterministically: link each node j to its strongest attractor row
    DSU dsu(k);
    for (uint32_t j = 0; j < k; ++j) {
        if (cur[j].empty()) continue;
        uint32_t best_r = cur[j][0].first;
        double best_v = cur[j][0].second;
        for (const auto& [r, v] : cur[j]) {
            if (v > best_v + 1e-12 || (std::abs(v - best_v) <= 1e-12 && r < best_r)) {
                best_v = v;
                best_r = r;
            }
        }
        dsu.unite(j, best_r);
    }

    // Group local nodes by DSU root
    std::vector<uint32_t> root_to_cid(k, k);
    std::vector<std::vector<uint32_t>> clusters;
    for (uint32_t j = 0; j < k; ++j) {
        uint32_t r = dsu.find(j);
        if (root_to_cid[r] == k) {
            root_to_cid[r] = static_cast<uint32_t>(clusters.size());
            clusters.emplace_back();
        }
        clusters[root_to_cid[r]].push_back(nodes[j]);
    }
    return clusters;
}

} // namespace

std::vector<uint32_t> run_sparse_mcl(
    uint32_t num_nodes,
    const std::vector<WeightedEdge>& edges,
    const Config& cfg) {

    std::vector<uint32_t> group(num_nodes);
    std::iota(group.begin(), group.end(), 0u);
    if (num_nodes == 0 || edges.empty()) return group;

    DSU dsu(num_nodes);
    for (const auto& e : edges) {
        if (e.u < num_nodes && e.v < num_nodes) dsu.unite(e.u, e.v);
    }

    // Build connected components sorted deterministically
    std::vector<uint32_t> root_map(num_nodes, num_nodes);
    std::vector<std::vector<uint32_t>> comps;
    for (uint32_t i = 0; i < num_nodes; ++i) {
        uint32_t r = dsu.find(i);
        if (root_map[r] == num_nodes) {
            root_map[r] = static_cast<uint32_t>(comps.size());
            comps.emplace_back();
        }
        comps[root_map[r]].push_back(i);
    }

    const uint32_t num_comps = static_cast<uint32_t>(comps.size());
    std::vector<uint32_t> local_idx(num_nodes, 0);
    for (uint32_t c = 0; c < num_comps; ++c) {
        const auto& nodes = comps[c];
        for (uint32_t li = 0; li < nodes.size(); ++li) {
            local_idx[nodes[li]] = li;
        }
    }

    std::vector<std::vector<std::tuple<uint32_t, uint32_t, double>>> comp_edges(num_comps);
    for (const auto& e : edges) {
        uint32_t c = root_map[dsu.find(e.u)];
        comp_edges[c].emplace_back(local_idx[e.u], local_idx[e.v], static_cast<double>(e.weight));
    }

    std::vector<std::vector<std::vector<uint32_t>>> comp_clusters(num_comps);
    const int nthreads = std::max(1, std::min(cfg.threads, static_cast<int>(num_comps)));
    std::atomic<uint32_t> next_c{0};
    auto worker = [&]() {
        while (true) {
            uint32_t c = next_c.fetch_add(1, std::memory_order_relaxed);
            if (c >= num_comps) break;
            comp_clusters[c] = mcl_component(comps[c], comp_edges[c], cfg);
        }
    };
    std::vector<std::thread> pool;
    for (int t = 0; t < nthreads; ++t) pool.emplace_back(worker);
    for (auto& th : pool) th.join();

    // Assign canonical group IDs in deterministic component order
    uint32_t gid = 0;
    for (uint32_t c = 0; c < num_comps; ++c) {
        for (auto& cl : comp_clusters[c]) {
            for (uint32_t u : cl) group[u] = gid;
            ++gid;
        }
    }
    return group;
}

} // namespace ortholoom
