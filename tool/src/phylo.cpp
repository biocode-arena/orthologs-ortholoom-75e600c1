#include "phylo.hpp"
#include "align.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <numeric>
#include <queue>
#include <unordered_map>
#include <utility>
#include <vector>

namespace ortholoom {
namespace {

inline double kimura_dist(double pident) {
    double p = std::clamp(1.0 - pident, 0.0, 0.83);
    double inner = 1.0 - p - 0.2 * p * p;
    if (inner <= 0.03) return 3.2;
    return std::max(0.0, -std::log(inner));
}

struct Bitset {
    std::vector<uint64_t> w;
    size_t nbits = 0;
    Bitset() = default;
    explicit Bitset(size_t n) : w((n + 63) / 64, 0), nbits(n) {}
    void set(size_t i) { w[i >> 6] |= (1ULL << (i & 63)); }
    bool test(size_t i) const { return (w[i >> 6] >> (i & 63)) & 1ULL; }
    bool empty() const {
        for (uint64_t x : w) if (x) return false;
        return true;
    }
    size_t count() const {
        size_t c = 0;
        for (uint64_t x : w) c += static_cast<size_t>(__builtin_popcountll(x));
        return c;
    }
    void or_with(const Bitset& o) {
        for (size_t i = 0; i < w.size(); ++i) w[i] |= o.w[i];
    }
    static size_t intersect_count(const Bitset& a, const Bitset& b) {
        size_t c = 0;
        for (size_t i = 0; i < a.w.size(); ++i) c += static_cast<size_t>(__builtin_popcountll(a.w[i] & b.w[i]));
        return c;
    }
    bool intersects(const Bitset& o) const {
        for (size_t i = 0; i < w.size(); ++i) if (w[i] & o.w[i]) return true;
        return false;
    }
    bool operator==(const Bitset& o) const { return w == o.w; }
    bool is_subset_of(const Bitset& o) const {
        for (size_t i = 0; i < w.size(); ++i) if ((w[i] & ~o.w[i]) != 0) return false;
        return true;
    }
};

struct UEdge {
    int to;
    double len;
};

struct UnrootedTree {
    int n_leaves = 0;
    int n_nodes = 0;
    std::vector<std::vector<UEdge>> adj;
    struct Edge {
        int u;
        int v;
        double len;
    };
    std::vector<Edge> edges;
};

// Deterministic Neighbor-Joining (Saitou & Nei 1987) for n >= 3 leaves.
UnrootedTree build_nj(const std::vector<double>& dist_mat, int n) {
    UnrootedTree tree;
    tree.n_leaves = n;
    if (n <= 1) {
        tree.n_nodes = n;
        tree.adj.resize(static_cast<size_t>(n));
        return tree;
    }
    if (n == 2) {
        tree.n_nodes = 2;
        tree.adj.resize(2);
        double d = std::max(0.0, dist_mat[1]);
        tree.adj[0].push_back({1, d});
        tree.adj[1].push_back({0, d});
        tree.edges.push_back({0, 1, d});
        return tree;
    }

    const int max_nodes = 2 * n;
    tree.adj.resize(static_cast<size_t>(max_nodes));
    std::vector<double> d(static_cast<size_t>(max_nodes) * max_nodes, 0.0);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            d[static_cast<size_t>(i) * max_nodes + j] = dist_mat[static_cast<size_t>(i) * n + j];

    std::vector<int> active(n);
    std::iota(active.begin(), active.end(), 0);
    int next_node = n;

    while (active.size() > 2) {
        int r = static_cast<int>(active.size());
        std::vector<double> row_sum(r, 0.0);
        for (int i = 0; i < r; ++i) {
            double s = 0.0;
            for (int j = 0; j < r; ++j) {
                if (i != j) s += d[static_cast<size_t>(active[i]) * max_nodes + active[j]];
            }
            row_sum[i] = s;
        }

        double best_q = std::numeric_limits<double>::infinity();
        int bi = 0, bj = 1;
        for (int i = 0; i < r; ++i) {
            for (int j = i + 1; j < r; ++j) {
                double dij = d[static_cast<size_t>(active[i]) * max_nodes + active[j]];
                double q = static_cast<double>(r - 2) * dij - row_sum[i] - row_sum[j];
                if (q < best_q - 1e-12 ||
                    (std::abs(q - best_q) <= 1e-12 &&
                     (active[i] < active[bi] || (active[i] == active[bi] && active[j] < active[bj])))) {
                    best_q = q;
                    bi = i;
                    bj = j;
                }
            }
        }

        int u = active[bi];
        int v = active[bj];
        double duv = d[static_cast<size_t>(u) * max_nodes + v];
        double delta = (r > 2) ? (row_sum[bi] - row_sum[bj]) / static_cast<double>(r - 2) : 0.0;
        double lu = std::max(0.0, 0.5 * (duv + delta));
        double lv = std::max(0.0, duv - lu);

        if (r == 3) {
            // Find remaining node k and attach directly to new internal node
            int k = -1;
            for (int idx = 0; idx < 3; ++idx) {
                if (idx != bi && idx != bj) k = active[idx];
            }
            double duk = d[static_cast<size_t>(u) * max_nodes + k];
            double dvk = d[static_cast<size_t>(v) * max_nodes + k];
            double lk = std::max(0.0, 0.5 * (duk + dvk - duv));
            int w = next_node++;
            tree.adj[w].push_back({u, lu});
            tree.adj[u].push_back({w, lu});
            tree.edges.push_back({w, u, lu});
            tree.adj[w].push_back({v, lv});
            tree.adj[v].push_back({w, lv});
            tree.edges.push_back({w, v, lv});
            tree.adj[w].push_back({k, lk});
            tree.adj[k].push_back({w, lk});
            tree.edges.push_back({w, k, lk});
            break;
        }

        int w = next_node++;
        tree.adj[w].push_back({u, lu});
        tree.adj[u].push_back({w, lu});
        tree.edges.push_back({w, u, lu});
        tree.adj[w].push_back({v, lv});
        tree.adj[v].push_back({w, lv});
        tree.edges.push_back({w, v, lv});

        for (int idx = 0; idx < r; ++idx) {
            if (idx == bi || idx == bj) continue;
            int k = active[idx];
            double dwk = std::max(0.0, 0.5 * (
                d[static_cast<size_t>(u) * max_nodes + k] +
                d[static_cast<size_t>(v) * max_nodes + k] - duv));
            d[static_cast<size_t>(w) * max_nodes + k] = dwk;
            d[static_cast<size_t>(k) * max_nodes + w] = dwk;
        }

        // Replace bi with w, remove bj
        active[bi] = w;
        active.erase(active.begin() + bj);
    }

    tree.n_nodes = next_node;
    tree.adj.resize(static_cast<size_t>(next_node));
    return tree;
}

// Compute leaf-set reachable from `start` without traversing edge to `blocked`
void collect_leaves(const UnrootedTree& t, int start, int blocked, std::vector<int>& out) {
    out.clear();
    std::vector<std::pair<int, int>> st;
    st.emplace_back(start, blocked);
    while (!st.empty()) {
        auto [u, p] = st.back();
        st.pop_back();
        if (u < t.n_leaves) {
            out.push_back(u);
        }
        for (const auto& e : t.adj[u]) {
            if (e.to != p) st.emplace_back(e.to, u);
        }
    }
}

void compute_dists_from(const UnrootedTree& t, int start, int blocked, std::vector<double>& dists) {
    std::vector<std::tuple<int, int, double>> st;
    st.emplace_back(start, blocked, 0.0);
    while (!st.empty()) {
        auto [u, p, cd] = st.back();
        st.pop_back();
        dists[u] = cd;
        for (const auto& e : t.adj[u]) {
            if (e.to != p) st.emplace_back(e.to, u, cd + e.len);
        }
    }
}

// Minimal Ancestor Deviation (Tria et al. 2017) score for every edge of an unrooted tree.
std::vector<double> compute_mad_scores(const UnrootedTree& t) {
    const int E = static_cast<int>(t.edges.size());
    std::vector<double> scores(E, std::numeric_limits<double>::infinity());
    if (E == 0 || t.n_leaves < 2) return scores;

    // Precompute all-pair patristic distances among leaves
    const int L = t.n_leaves;
    std::vector<double> pat(static_cast<size_t>(L) * L, 0.0);
    std::vector<double> tmp(t.n_nodes, 0.0);
    for (int i = 0; i < L; ++i) {
        compute_dists_from(t, i, -1, tmp);
        for (int j = 0; j < L; ++j) pat[static_cast<size_t>(i) * L + j] = tmp[j];
    }

    std::vector<int> side_u, side_v;
    std::vector<double> du(t.n_nodes), dv(t.n_nodes);

    for (int ei = 0; ei < E; ++ei) {
        const auto& edge = t.edges[ei];
        collect_leaves(t, edge.u, edge.v, side_u);
        collect_leaves(t, edge.v, edge.u, side_v);
        if (side_u.empty() || side_v.empty()) continue;

        compute_dists_from(t, edge.u, edge.v, du);
        compute_dists_from(t, edge.v, edge.u, dv);

        // Optimal root position alpha in [0, 1] along (u -> v), d(i,root) = du[i] + alpha*L_e, d(j,root) = dv[j] + (1-alpha)*L_e
        // Minimize sum_{i in u, j in v} ((du[i] - dv[j] + (2*alpha - 1)*L_e) / pat[i,j])^2
        double Le = std::max(0.0, edge.len);
        double num = 0.0, den = 0.0;
        for (int i : side_u) {
            for (int j : side_v) {
                double dij = pat[static_cast<size_t>(i) * L + j];
                if (dij <= 1e-9) continue;
                double w = 1.0 / (dij * dij);
                double diff = du[i] - dv[j];
                num += w * (Le - diff);
                den += w * 2.0 * Le;
            }
        }
        double alpha = (den > 1e-12) ? std::clamp(num / den, 0.0, 1.0) : 0.5;
        double sq = 0.0;
        size_t cnt = 0;
        for (int i : side_u) {
            for (int j : side_v) {
                double dij = pat[static_cast<size_t>(i) * L + j];
                if (dij <= 1e-9) continue;
                double r = (du[i] - dv[j] + (2.0 * alpha - 1.0) * Le) / dij;
                sq += r * r;
                ++cnt;
            }
        }
        scores[ei] = cnt > 0 ? std::sqrt(sq / static_cast<double>(cnt)) : 0.0;
    }
    return scores;
}

struct RootedNode {
    int left = -1;
    int right = -1;
    int parent = -1;
    int species = -1; // >=0 for leaves
    int depth = 0;
    Bitset clade;
};

struct RootedTree {
    int root = -1;
    std::vector<RootedNode> nodes;
    std::vector<int> sp_to_leaf;
};

RootedTree root_unrooted_at_edge(const UnrootedTree& t, int edge_idx, int n_species) {
    RootedTree rt;
    const auto& re = t.edges[edge_idx];
    // Clone nodes; root is new node at index t.n_nodes
    rt.nodes.resize(static_cast<size_t>(t.n_nodes + 1));
    rt.root = t.n_nodes;
    rt.sp_to_leaf.assign(static_cast<size_t>(n_species), -1);

    auto dfs = [&](auto&& self, int u, int p, int depth) -> void {
        rt.nodes[u].parent = p;
        rt.nodes[u].depth = depth;
        rt.nodes[u].clade = Bitset(static_cast<size_t>(n_species));
        if (u < t.n_leaves) {
            rt.nodes[u].species = u;
            rt.nodes[u].clade.set(static_cast<size_t>(u));
            rt.sp_to_leaf[u] = u;
            return;
        }
        for (const auto& e : t.adj[u]) {
            if (e.to == p) continue;
            if (rt.nodes[u].left == -1) rt.nodes[u].left = e.to;
            else rt.nodes[u].right = e.to;
            self(self, e.to, u, depth + 1);
            rt.nodes[u].clade.or_with(rt.nodes[e.to].clade);
        }
    };

    rt.nodes[rt.root].left = re.u;
    rt.nodes[rt.root].right = re.v;
    rt.nodes[rt.root].depth = 0;
    rt.nodes[rt.root].clade = Bitset(static_cast<size_t>(n_species));
    dfs(dfs, re.u, rt.root, 1);
    dfs(dfs, re.v, rt.root, 1);
    rt.nodes[rt.root].clade.or_with(rt.nodes[re.u].clade);
    rt.nodes[rt.root].clade.or_with(rt.nodes[re.v].clade);
    return rt;
}

int species_lca(const RootedTree& st, int a, int b) {
    while (st.nodes[a].depth > st.nodes[b].depth) a = st.nodes[a].parent;
    while (st.nodes[b].depth > st.nodes[a].depth) b = st.nodes[b].parent;
    while (a != b) {
        a = st.nodes[a].parent;
        b = st.nodes[b].parent;
    }
    return a;
}

// Compute duplication + loss reconciliation cost of rooting gene tree `gt` at edge `ei`
// against rooted species tree `st`.
std::pair<int, int> reconciliation_cost(
    const UnrootedTree& gt,
    int ei,
    const std::vector<int>& gene_sp,
    const RootedTree& st) {

    const auto& re = gt.edges[ei];
    int dups = 0;
    int losses = 0;

    auto eval_sub = [&](auto&& self, int u, int p) -> int {
        if (u < gt.n_leaves) {
            return st.sp_to_leaf[gene_sp[u]];
        }
        int c1 = -1, c2 = -1;
        for (const auto& e : gt.adj[u]) {
            if (e.to == p) continue;
            if (c1 == -1) c1 = e.to;
            else c2 = e.to;
        }
        if (c1 == -1) return -1;
        int m1 = self(self, c1, u);
        if (c2 == -1) return m1;
        int m2 = self(self, c2, u);
        int m = species_lca(st, m1, m2);
        bool is_dup = (m == m1 || m == m2);
        if (is_dup) {
            ++dups;
            if (m1 != m) losses += (st.nodes[m1].depth - st.nodes[m].depth);
            if (m2 != m) losses += (st.nodes[m2].depth - st.nodes[m].depth);
        } else {
            losses += (st.nodes[m1].depth - st.nodes[m].depth - 1);
            losses += (st.nodes[m2].depth - st.nodes[m].depth - 1);
        }
        return m;
    };

    int m1 = eval_sub(eval_sub, re.u, re.v);
    int m2 = eval_sub(eval_sub, re.v, re.u);
    int m = species_lca(st, m1, m2);
    if (m == m1 || m == m2) {
        ++dups;
        if (m1 != m) losses += (st.nodes[m1].depth - st.nodes[m].depth);
        if (m2 != m) losses += (st.nodes[m2].depth - st.nodes[m].depth);
    } else {
        losses += (st.nodes[m1].depth - st.nodes[m].depth - 1);
        losses += (st.nodes[m2].depth - st.nodes[m].depth - 1);
    }
    return {dups, losses};
}

// Compute pairwise Kimura distances for genes inside a cluster.
// Uses precomputed hits_by_query where available, and exact Gotoh SW for missing pairs when cluster <= 120.
std::vector<double> cluster_dist_matrix(
    const std::vector<uint32_t>& members,
    const Dataset& ds,
    const KarlinParams& kp,
    const std::vector<std::vector<Hit>>& hits_by_query,
    const Config& cfg) {

    const int k = static_cast<int>(members.size());
    std::vector<double> mat(static_cast<size_t>(k) * k, 0.0);
    std::unordered_map<uint32_t, int> pos;
    for (int i = 0; i < k; ++i) pos[members[i]] = i;

    std::vector<uint8_t> filled(static_cast<size_t>(k) * k, 0);
    for (int i = 0; i < k; ++i) {
        uint32_t u = members[i];
        filled[static_cast<size_t>(i) * k + i] = 1;
        for (const auto& h : hits_by_query[u]) {
            auto it = pos.find(h.target);
            if (it == pos.end()) continue;
            int j = it->second;
            double d = kimura_dist(static_cast<double>(h.pident));
            size_t ij = static_cast<size_t>(i) * k + j;
            size_t ji = static_cast<size_t>(j) * k + i;
            if (!filled[ij] || d < mat[ij]) {
                mat[ij] = d;
                mat[ji] = d;
                filled[ij] = 1;
                filled[ji] = 1;
            }
        }
    }

    const double db_aa = static_cast<double>(std::max<uint64_t>(1, ds.total_aa));
    double max_observed = 1.0;
    for (int i = 0; i < k; ++i)
        for (int j = i + 1; j < k; ++j)
            if (filled[static_cast<size_t>(i) * k + j])
                max_observed = std::max(max_observed, mat[static_cast<size_t>(i) * k + j]);

    for (int i = 0; i < k; ++i) {
        for (int j = i + 1; j < k; ++j) {
            size_t ij = static_cast<size_t>(i) * k + j;
            size_t ji = static_cast<size_t>(j) * k + i;
            if (!filled[ij]) {
                if (k <= 120) {
                    Hit h = align_pair_fast(ds.proteins[members[i]], ds.proteins[members[j]], kp, cfg, db_aa);
                    double d = (h.aln_len >= 10) ? kimura_dist(static_cast<double>(h.pident)) : 3.2;
                    mat[ij] = mat[ji] = d;
                } else {
                    mat[ij] = mat[ji] = std::min(3.2, max_observed * 1.15);
                }
            }
        }
    }
    return mat;
}

// STRIDE-inspired duplication clade evidence:
// Collect clades S_d (2 <= |S_d| < S) where an unrooted gene tree has a subtree containing
// >=2 overlapping species inside both children of a duplication node, while outside genes
// belong to species NOT in S_d. Any species-tree edge splitting S_d conflicts with that duplication.
void collect_stride_clades(
    const Dataset& ds,
    const KarlinParams& kp,
    const std::vector<std::vector<Hit>>& hits_by_query,
    const std::vector<std::vector<uint32_t>>& clusters,
    const Config& cfg,
    std::vector<Bitset>& out_clades) {

    const int S = static_cast<int>(ds.num_species());
    if (S < 4) return;

    for (const auto& members : clusters) {
        const int k = static_cast<int>(members.size());
        if (k < 4 || k > 64) continue;

        std::vector<int> sp_cnt(S, 0);
        int dup_species = 0;
        int present_species = 0;
        for (uint32_t u : members) {
            int s = static_cast<int>(ds.proteins[u].species_id);
            if (sp_cnt[s] == 0) ++present_species;
            if (++sp_cnt[s] == 2) ++dup_species;
        }
        if (dup_species < 2 || present_species < 4) continue;

        std::vector<double> dmat = cluster_dist_matrix(members, ds, kp, hits_by_query, cfg);
        UnrootedTree gt = build_nj(dmat, k);
        std::vector<int> gsp(k);
        for (int i = 0; i < k; ++i) gsp[i] = static_cast<int>(ds.proteins[members[i]].species_id);

        Bitset all_sp(static_cast<size_t>(S));
        for (int s : gsp) all_sp.set(static_cast<size_t>(s));

        // For each internal edge separating (u, v), check if either side is a proper subset S_d
        // with at least 2 duplicated species (i.e. clade-specific duplication, e.g., WGD on (t5, t6))
        // AND the other side contains species completely disjoint from S_d.
        std::vector<int> side_u, side_v;
        for (const auto& e : gt.edges) {
            collect_leaves(gt, e.u, e.v, side_u);
            collect_leaves(gt, e.v, e.u, side_v);
            if (side_u.size() < 4 || side_v.size() < 2) {
                std::swap(side_u, side_v);
            }
            if (side_u.size() < 4 || side_v.size() < 2) continue;

            auto check_side = [&](const std::vector<int>& sub, const std::vector<int>& out) {
                if (sub.size() < 4 || out.size() < 2) return;
                std::vector<int> sc(S, 0);
                Bitset bs_sub(static_cast<size_t>(S)), bs_out(static_cast<size_t>(S));
                int dspec = 0;
                for (int gi : sub) {
                    int s = gsp[gi];
                    bs_sub.set(static_cast<size_t>(s));
                    if (++sc[s] == 2) ++dspec;
                }
                for (int gi : out) bs_out.set(static_cast<size_t>(gsp[gi]));
                size_t sz = bs_sub.count();
                if (sz < 2 || sz >= static_cast<size_t>(S) - 1) return;
                if (dspec < 2 || dspec < static_cast<int>(sz)) return; // require shared duplication across clade
                if (bs_sub.intersects(bs_out)) return; // must cleanly separate from outside species!

                // Verify internal edge splits two overlapping subtrees inside sub (true duplication, not just 2x genes)
                // Check if internal node on sub's side has two children sharing >= 2 species!
                int root_sub = -1;
                if (std::find(side_u.begin(), side_u.end(), sub[0]) != side_u.end()) root_sub = e.u;
                else root_sub = e.v;
                int block = (root_sub == e.u) ? e.v : e.u;
                if (root_sub < gt.n_leaves) return;
                std::vector<int> c1, c2;
                int ch[2] = {-1, -1};
                int ci = 0;
                for (const auto& ne : gt.adj[root_sub]) {
                    if (ne.to != block && ci < 2) ch[ci++] = ne.to;
                }
                if (ci == 2) {
                    collect_leaves(gt, ch[0], root_sub, c1);
                    collect_leaves(gt, ch[1], root_sub, c2);
                    Bitset b1(static_cast<size_t>(S)), b2(static_cast<size_t>(S));
                    for (int gi : c1) b1.set(static_cast<size_t>(gsp[gi]));
                    for (int gi : c2) b2.set(static_cast<size_t>(gsp[gi]));
                    if (Bitset::intersect_count(b1, b2) >= 2 && b1 == b2) {
                        out_clades.push_back(std::move(bs_sub));
                    }
                }
            };
            check_side(side_u, side_v);
            check_side(side_v, side_u);
        }
    }
}

RootedTree infer_rooted_species_tree(
    const Dataset& ds,
    const KarlinParams& kp,
    const std::vector<std::vector<Hit>>& hits_by_query,
    const GraphResult& gr,
    const std::vector<std::vector<uint32_t>>& init_clusters,
    const Config& cfg) {

    const int S = static_cast<int>(ds.num_species());
    std::vector<double> dmat(static_cast<size_t>(S) * S, 0.0);
    std::vector<double> vals;
    double max_valid = 0.0;
    std::vector<uint8_t> has_d(static_cast<size_t>(S) * S, 0);

    auto find_hit = [&](uint32_t u, uint32_t v) -> const Hit* {
        const auto& hv = hits_by_query[u];
        auto it = std::lower_bound(hv.begin(), hv.end(), v,
            [](const Hit& h, uint32_t target) { return h.target < target; });
        if (it != hv.end() && it->target == v) return &(*it);
        return nullptr;
    };

    for (int a = 0; a < S; ++a) {
        for (int b = a + 1; b < S; ++b) {
            vals.clear();
            const auto& pairs1 = gr.rbnh_pairs[static_cast<size_t>(a) * S + b];
            for (const auto& [q, h] : pairs1) {
                const Hit* h1 = find_hit(q, h);
                const Hit* h2 = find_hit(h, q);
                double pid = 0.0;
                if (h1 && h2) pid = 0.5 * (h1->pident + h2->pident);
                else if (h1) pid = h1->pident;
                else if (h2) pid = h2->pident;
                else continue;
                vals.push_back(kimura_dist(pid));
            }
            const auto& pairs2 = gr.rbnh_pairs[static_cast<size_t>(b) * S + a];
            for (const auto& [q, h] : pairs2) {
                const Hit* h1 = find_hit(q, h);
                const Hit* h2 = find_hit(h, q);
                double pid = 0.0;
                if (h1 && h2) pid = 0.5 * (h1->pident + h2->pident);
                else if (h1) pid = h1->pident;
                else if (h2) pid = h2->pident;
                else continue;
                vals.push_back(kimura_dist(pid));
            }
            if (!vals.empty()) {
                std::sort(vals.begin(), vals.end());
                double med = vals[vals.size() / 2];
                dmat[static_cast<size_t>(a) * S + b] = med;
                dmat[static_cast<size_t>(b) * S + a] = med;
                has_d[static_cast<size_t>(a) * S + b] = 1;
                has_d[static_cast<size_t>(b) * S + a] = 1;
                if (med > max_valid) max_valid = med;
            }
        }
    }
    double fallback = (max_valid > 0.0) ? std::min(3.5, max_valid * 1.25) : 2.0;
    for (int a = 0; a < S; ++a) {
        for (int b = a + 1; b < S; ++b) {
            if (!has_d[static_cast<size_t>(a) * S + b]) {
                dmat[static_cast<size_t>(a) * S + b] = fallback;
                dmat[static_cast<size_t>(b) * S + a] = fallback;
            }
        }
    }

    UnrootedTree ut = build_nj(dmat, S);
    if (ut.edges.empty()) {
        RootedTree empty;
        return empty;
    }

    std::vector<double> mad = compute_mad_scores(ut);
    std::vector<Bitset> stride_clades;
    collect_stride_clades(ds, kp, hits_by_query, init_clusters, cfg, stride_clades);

    // Choose species tree root edge: minimize STRIDE clade conflicts, break ties by MAD
    int best_e = 0;
    int best_conf = std::numeric_limits<int>::max();
    double best_mad = std::numeric_limits<double>::infinity();
    std::vector<int> side_u, side_v;

    for (int ei = 0; ei < static_cast<int>(ut.edges.size()); ++ei) {
        collect_leaves(ut, ut.edges[ei].u, ut.edges[ei].v, side_u);
        collect_leaves(ut, ut.edges[ei].v, ut.edges[ei].u, side_v);
        Bitset bu(static_cast<size_t>(S)), bv(static_cast<size_t>(S));
        for (int sp : side_u) bu.set(static_cast<size_t>(sp));
        for (int sp : side_v) bv.set(static_cast<size_t>(sp));

        int conflicts = 0;
        for (const auto& cl : stride_clades) {
            // Root on edge ei lies strictly inside cl iff both sides intersect cl
            if (cl.intersects(bu) && cl.intersects(bv)) ++conflicts;
        }
        if (conflicts < best_conf || (conflicts == best_conf && mad[ei] < best_mad - 1e-12)) {
            best_conf = conflicts;
            best_mad = mad[ei];
            best_e = ei;
        }
    }

    return root_unrooted_at_edge(ut, best_e, S);
}

void split_cluster_recursive(
    const std::vector<uint32_t>& members,
    const Dataset& ds,
    const KarlinParams& kp,
    const std::vector<std::vector<Hit>>& hits_by_query,
    const RootedTree& st,
    const Bitset& basal_left,
    const Bitset& basal_right,
    const Config& cfg,
    std::vector<std::vector<uint32_t>>& out_groups) {

    const int S = static_cast<int>(ds.num_species());
    const int k = static_cast<int>(members.size());
    if (k < 4 || k > cfg.phylo_max_og_size) {
        out_groups.push_back(members);
        return;
    }

    std::vector<int> sp_cnt(S, 0);
    int dup_species = 0;
    for (uint32_t u : members) {
        int s = static_cast<int>(ds.proteins[u].species_id);
        if (++sp_cnt[s] == 2) ++dup_species;
    }
    if (dup_species < cfg.phylo_min_overlap_species) {
        out_groups.push_back(members);
        return;
    }

    std::vector<double> dmat = cluster_dist_matrix(members, ds, kp, hits_by_query, cfg);
    UnrootedTree gt = build_nj(dmat, k);
    if (gt.edges.empty()) {
        out_groups.push_back(members);
        return;
    }
    std::vector<int> gsp(k);
    for (int i = 0; i < k; ++i) gsp[i] = static_cast<int>(ds.proteins[members[i]].species_id);

    std::vector<double> mad = compute_mad_scores(gt);

    // Find best root edge minimizing (duplications, losses, MAD)
    int best_e = -1;
    std::pair<int, int> best_dl{std::numeric_limits<int>::max(), std::numeric_limits<int>::max()};
    double best_mad = std::numeric_limits<double>::infinity();
    std::vector<int> side_u, side_v;

    for (int ei = 0; ei < static_cast<int>(gt.edges.size()); ++ei) {
        collect_leaves(gt, gt.edges[ei].u, gt.edges[ei].v, side_u);
        collect_leaves(gt, gt.edges[ei].v, gt.edges[ei].u, side_v);
        if (side_u.size() < 2 || side_v.size() < 2) continue;

        auto dl = reconciliation_cost(gt, ei, gsp, st);
        if (dl < best_dl || (dl == best_dl && mad[ei] < best_mad - 1e-12)) {
            best_dl = dl;
            best_mad = mad[ei];
            best_e = ei;
        }
    }

    if (best_e < 0) {
        out_groups.push_back(members);
        return;
    }

    collect_leaves(gt, gt.edges[best_e].u, gt.edges[best_e].v, side_u);
    collect_leaves(gt, gt.edges[best_e].v, gt.edges[best_e].u, side_v);

    Bitset bs_u(static_cast<size_t>(S)), bs_v(static_cast<size_t>(S));
    for (int gi : side_u) bs_u.set(static_cast<size_t>(gsp[gi]));
    for (int gi : side_v) bs_v.set(static_cast<size_t>(gsp[gi]));

    size_t ov = Bitset::intersect_count(bs_u, bs_v);
    size_t min_sp = std::max<size_t>(1, std::min(bs_u.count(), bs_v.count()));
    double ov_frac = static_cast<double>(ov) / static_cast<double>(min_sp);
    bool both_basal =
        bs_u.intersects(basal_left) && bs_u.intersects(basal_right) &&
        bs_v.intersects(basal_left) && bs_v.intersects(basal_right);

    bool cond_overlap = (static_cast<int>(ov) >= cfg.phylo_min_overlap_species) &&
                        (ov_frac >= cfg.phylo_min_overlap_frac);
    bool cond_basal = !cfg.phylo_require_basal_both || both_basal;

    // Also require positive branch separation and tighter within-clade than cross-clade distance
    double within = 0.0, cross = 0.0;
    size_t wc = 0, cc = 0;
    for (size_t a = 0; a < side_u.size(); ++a) {
        for (size_t b = a + 1; b < side_u.size(); ++b) {
            within += dmat[static_cast<size_t>(side_u[a]) * k + side_u[b]];
            ++wc;
        }
    }
    for (size_t a = 0; a < side_v.size(); ++a) {
        for (size_t b = a + 1; b < side_v.size(); ++b) {
            within += dmat[static_cast<size_t>(side_v[a]) * k + side_v[b]];
            ++wc;
        }
    }
    for (int a : side_u) {
        for (int b : side_v) {
            cross += dmat[static_cast<size_t>(a) * k + b];
            ++cc;
        }
    }
    double mean_w = wc > 0 ? within / wc : 0.0;
    double mean_c = cc > 0 ? cross / cc : 0.0;
    bool cond_sep = (gt.edges[best_e].len >= cfg.phylo_min_split_sep) && (mean_c > mean_w + 1e-3);

    if (cond_overlap && cond_basal && cond_sep) {
        std::vector<uint32_t> left_m, right_m;
        left_m.reserve(side_u.size());
        right_m.reserve(side_v.size());
        for (int gi : side_u) left_m.push_back(members[gi]);
        for (int gi : side_v) right_m.push_back(members[gi]);
        std::sort(left_m.begin(), left_m.end());
        std::sort(right_m.begin(), right_m.end());
        split_cluster_recursive(left_m, ds, kp, hits_by_query, st, basal_left, basal_right, cfg, out_groups);
        split_cluster_recursive(right_m, ds, kp, hits_by_query, st, basal_left, basal_right, cfg, out_groups);
    } else {
        out_groups.push_back(members);
    }
}

// Post-LCA co-ortholog merge (recovers asymmetric-rate clade-specific duplications / WGD pairs
// split by raw bitscore cutoffs while keeping out-paralogs strictly separate).
std::vector<std::vector<uint32_t>> merge_post_lca_coorthologs(
    std::vector<std::vector<uint32_t>> clusters,
    const Dataset& ds,
    const KarlinParams& kp,
    const std::vector<std::vector<Hit>>& hits_by_query,
    const RootedTree& st,
    const Bitset& basal_left,
    const Bitset& basal_right,
    const Config& cfg) {

    const uint32_t N = ds.num_proteins();
    const int S = static_cast<int>(ds.num_species());
    if (clusters.size() < 2 || st.root < 0) return clusters;

    std::vector<uint32_t> cid_of(N, 0);
    std::vector<Bitset> sp_of(clusters.size(), Bitset(static_cast<size_t>(S)));
    std::vector<uint8_t> alive(clusters.size(), 1);
    for (size_t c = 0; c < clusters.size(); ++c) {
        for (uint32_t u : clusters[c]) {
            cid_of[u] = static_cast<uint32_t>(c);
            sp_of[c].set(ds.proteins[u].species_id);
        }
    }

    // Iterative deterministic passes (usually converges in 1-2 passes)
    for (int pass = 0; pass < 3; ++pass) {
        bool changed = false;

        // For each small cluster strictly inside one basal clade (with >=2 species or >=1 species),
        // find its best cross-cluster target using strongest significant hits.
        struct CandMerge {
            uint32_t small_c;
            uint32_t big_c;
            double score;
        };
        std::vector<CandMerge> cands;

        for (size_t cs = 0; cs < clusters.size(); ++cs) {
            if (!alive[cs] || clusters[cs].size() < 2 || clusters[cs].size() > 24) continue;
            // Must lie strictly inside ONE basal clade (cannot span root)
            bool in_left = sp_of[cs].is_subset_of(basal_left);
            bool in_right = sp_of[cs].is_subset_of(basal_right);
            if (!in_left && !in_right) continue;

            // Gather best normalized hit per target cluster across all members of cs
            std::unordered_map<uint32_t, double> sum_bs;
            std::unordered_map<uint32_t, int> cnt_hit;
            std::unordered_map<uint32_t, double> sum_norm;
            std::unordered_map<uint32_t, double> max_bs;
            for (uint32_t u : clusters[cs]) {
                std::unordered_map<uint32_t, std::pair<double, double>> best_u;
                for (const auto& h : hits_by_query[u]) {
                    uint32_t ct = cid_of[h.target];
                    if (ct == cs || !alive[ct]) continue;
                    if (h.evalue > cfg.merge_min_evalue || h.bitscore < 28.0) continue;
                    auto it = best_u.find(ct);
                    if (it == best_u.end() || h.bitscore > it->second.first) {
                        best_u[ct] = {h.bitscore, h.norm_score};
                    }
                }
                for (const auto& [ct, pr] : best_u) {
                    sum_bs[ct] += pr.first;
                    sum_norm[ct] += pr.second;
                    if (pr.first > max_bs[ct]) max_bs[ct] = pr.first;
                    ++cnt_hit[ct];
                }
            }
            if (sum_bs.empty()) continue;

            uint32_t best_ct = static_cast<uint32_t>(-1);
            double best_s = 0.0, second_s = 0.0;
            for (const auto& [ct, sbs] : sum_bs) {
                if (cnt_hit[ct] < 2 && clusters[cs].size() >= 2) continue;
                // Target big cluster must overlap cs's species AND contain species outside cs spanning BOTH basal clades
                if (!sp_of[ct].intersects(sp_of[cs])) continue;
                if (!(sp_of[ct].intersects(basal_left) && sp_of[ct].intersects(basal_right))) continue;
                if (clusters[ct].size() + clusters[cs].size() > 80) continue;
                if (sbs > best_s || (sbs == best_s && ct < best_ct)) {
                    second_s = best_s;
                    best_s = sbs;
                    best_ct = ct;
                } else if (sbs > second_s) {
                    second_s = sbs;
                }
            }
            if (best_ct == static_cast<uint32_t>(-1)) continue;
            // Require clear best target cluster margin (if another competing orthogroup exists!)
            if (second_s > 0.0 && best_s < second_s * 1.15) continue;
            cands.push_back({static_cast<uint32_t>(cs), best_ct, best_s});
        }

        std::sort(cands.begin(), cands.end(), [](const CandMerge& a, const CandMerge& b) {
            if (a.score != b.score) return a.score > b.score;
            if (a.small_c != b.small_c) return a.small_c < b.small_c;
            return a.big_c < b.big_c;
        });

        for (const auto& cm : cands) {
            if (!alive[cm.small_c] || !alive[cm.big_c]) continue;
            // Ensure cs is still strictly inside one basal clade & disjoint from outside
            const auto& cs_m = clusters[cm.small_c];
            const auto& cb_m = clusters[cm.big_c];
            if (cs_m.size() + cb_m.size() > 80) continue;
            if (!(sp_of[cm.small_c].is_subset_of(basal_left) || sp_of[cm.small_c].is_subset_of(basal_right))) continue;
            if (!(sp_of[cm.big_c].intersects(basal_left) && sp_of[cm.big_c].intersects(basal_right))) continue;

            // Check that cs is strictly nested below the root in the joint NJ gene tree:
            // Compare optimal (dups, losses) reconciliation root of combined (cs U cb) vs forcing a root split (cs | cb).
            std::vector<uint32_t> combined;
            combined.reserve(cs_m.size() + cb_m.size());
            combined.insert(combined.end(), cb_m.begin(), cb_m.end());
            combined.insert(combined.end(), cs_m.begin(), cs_m.end());
            std::sort(combined.begin(), combined.end());
            const int k = static_cast<int>(combined.size());

            std::vector<double> dmat = cluster_dist_matrix(combined, ds, kp, hits_by_query, cfg);
            std::vector<uint8_t> is_small(k, 0);
            std::vector<int> gsp(k);
            for (int i = 0; i < k; ++i) {
                gsp[i] = static_cast<int>(ds.proteins[combined[i]].species_id);
                if (cid_of[combined[i]] == cm.small_c) is_small[i] = 1;
            }

            // Molecular clock / divergence guard:
            // Compare mean distance between small and big's in-clade orthologs vs big's in-clade vs out-clade distance
            double d_sb_in = 0.0, d_b_inout = 0.0, d_sb_out = 0.0;
            size_t c_sbin = 0, c_binout = 0, c_sbout = 0;
            for (int i = 0; i < k; ++i) {
                for (int j = i + 1; j < k; ++j) {
                    double dij = dmat[static_cast<size_t>(i) * k + j];
                    bool si_in = sp_of[cm.small_c].test(static_cast<size_t>(gsp[i]));
                    bool sj_in = sp_of[cm.small_c].test(static_cast<size_t>(gsp[j]));
                    if (is_small[i] != is_small[j]) {
                        int big_idx = is_small[i] ? j : i;
                        if (sp_of[cm.small_c].test(static_cast<size_t>(gsp[big_idx]))) {
                            d_sb_in += dij; ++c_sbin;
                        } else {
                            d_sb_out += dij; ++c_sbout;
                        }
                    } else if (!is_small[i] && (si_in != sj_in)) {
                        d_b_inout += dij; ++c_binout;
                    }
                }
            }
            if (c_sbin == 0 || c_binout == 0 || c_sbout == 0) continue;
            double m_sbin = d_sb_in / c_sbin;
            double m_binout = d_b_inout / c_binout;
            // Reject if small cluster is wildly more distant from its own clade's big copies than big is across the root
            if (m_sbin > m_binout * cfg.merge_max_clock_ratio) continue;

            // Build joint NJ gene tree & find optimal reconciliation root
            UnrootedTree gt = build_nj(dmat, k);
            if (gt.edges.empty()) continue;
            std::vector<double> mad = compute_mad_scores(gt);

            int best_e = -1;
            std::pair<int, int> best_dl{std::numeric_limits<int>::max(), std::numeric_limits<int>::max()};
            double best_mad = std::numeric_limits<double>::infinity();
            std::vector<int> side_u, side_v;
            for (int ei = 0; ei < static_cast<int>(gt.edges.size()); ++ei) {
                collect_leaves(gt, gt.edges[ei].u, gt.edges[ei].v, side_u);
                collect_leaves(gt, gt.edges[ei].v, gt.edges[ei].u, side_v);
                if (side_u.size() < 2 || side_v.size() < 2) continue;
                auto dl = reconciliation_cost(gt, ei, gsp, st);
                if (dl < best_dl || (dl == best_dl && mad[ei] < best_mad - 1e-12)) {
                    best_dl = dl;
                    best_mad = mad[ei];
                    best_e = ei;
                }
            }
            if (best_e < 0) continue;

            collect_leaves(gt, gt.edges[best_e].u, gt.edges[best_e].v, side_u);
            collect_leaves(gt, gt.edges[best_e].v, gt.edges[best_e].u, side_v);
            Bitset bs_u(static_cast<size_t>(S)), bs_v(static_cast<size_t>(S));
            for (int gi : side_u) bs_u.set(static_cast<size_t>(gsp[gi]));
            for (int gi : side_v) bs_v.set(static_cast<size_t>(gsp[gi]));

            // Optimal root must be a SPECIATION node (zero species overlap across root!)
            if (bs_u.intersects(bs_v)) continue;

            // Count how many species outside sp_of[cs] would have to suffer a loss if cs were an ancient out-paralog
            size_t out_sp_in_big = sp_of[cm.big_c].count() - Bitset::intersect_count(sp_of[cm.big_c], sp_of[cm.small_c]);
            if (static_cast<int>(out_sp_in_big) < cfg.merge_min_loss_adv) continue;

            // Verify the duplication connecting cs and cb occurs strictly inside the clade (one side contains all cs + cb's in-clade copies)
            bool u_has_all_small = true, v_has_all_small = true;
            for (int gi : side_u) if (!is_small[gi] && sp_of[cm.small_c].test(static_cast<size_t>(gsp[gi]))) { v_has_all_small = false; }
            for (int gi : side_v) if (!is_small[gi] && sp_of[cm.small_c].test(static_cast<size_t>(gsp[gi]))) { u_has_all_small = false; }
            (void)u_has_all_small; (void)v_has_all_small;
            // Simply check that cs's members all fall on the SAME side of the optimal root edge as big's in-clade members!
            int cs_in_u = 0, cs_in_v = 0;
            for (int gi : side_u) if (is_small[gi]) ++cs_in_u;
            for (int gi : side_v) if (is_small[gi]) ++cs_in_v;
            if (cs_in_u > 0 && cs_in_v > 0) continue;

            // Also ensure that inside that optimal rooted tree, merging saves losses relative to a root duplication (cs | cb)!
            // (Already guaranteed since root is speciation: D_root=0 and out_sp_in_big >= merge_min_loss_adv.)
            clusters[cm.big_c] = std::move(combined);
            sp_of[cm.big_c].or_with(sp_of[cm.small_c]);
            for (uint32_t u : clusters[cm.small_c]) cid_of[u] = cm.big_c;
            clusters[cm.small_c].clear();
            alive[cm.small_c] = 0;
            changed = true;
        }

        if (!changed) break;
    }

    std::vector<std::vector<uint32_t>> out;
    for (size_t c = 0; c < clusters.size(); ++c) {
        if (alive[c] && !clusters[c].empty()) out.push_back(std::move(clusters[c]));
    }
    return out;
}

// Merge pairs of completely species-disjoint multi-gene clusters that are cluster-level
// reciprocal best hits (rescues deep speciation splits such as fast-evolving basal clades).
std::vector<std::vector<uint32_t>> merge_disjoint_orthologs(
    std::vector<std::vector<uint32_t>> clusters,
    const Dataset& ds,
    const std::vector<std::vector<Hit>>& hits_by_query,
    const Config& cfg) {

    const uint32_t N = ds.num_proteins();
    const int S = static_cast<int>(ds.num_species());
    if (clusters.size() < 2) return clusters;

    std::vector<uint32_t> cid_of(N, 0);
    std::vector<Bitset> sp_of(clusters.size(), Bitset(static_cast<size_t>(S)));
    std::vector<uint8_t> alive(clusters.size(), 1);
    for (size_t c = 0; c < clusters.size(); ++c) {
        for (uint32_t u : clusters[c]) {
            cid_of[u] = static_cast<uint32_t>(c);
            sp_of[c].set(ds.proteins[u].species_id);
        }
    }

    for (int pass = 0; pass < 3; ++pass) {
        bool changed = false;
        const size_t C = clusters.size();
        std::vector<uint32_t> best_tgt(C, static_cast<uint32_t>(-1));
        std::vector<double> best_score(C, 0.0);

        for (size_t c = 0; c < C; ++c) {
            if (!alive[c] || clusters[c].size() < 2) continue;
            std::unordered_map<uint32_t, double> sum_bs;
            std::unordered_map<uint32_t, int> cnt;
            for (uint32_t u : clusters[c]) {
                std::unordered_map<uint32_t, double> bu;
                for (const auto& h : hits_by_query[u]) {
                    uint32_t ct = cid_of[h.target];
                    if (ct == c || !alive[ct] || clusters[ct].size() < 2) continue;
                    if (h.evalue > cfg.rbnh_min_evalue || h.bitscore < 28.0) continue;
                    auto it = bu.find(ct);
                    if (it == bu.end() || h.bitscore > it->second) bu[ct] = h.bitscore;
                }
                for (const auto& [ct, bs] : bu) {
                    sum_bs[ct] += bs;
                    ++cnt[ct];
                }
            }
            uint32_t bt = static_cast<uint32_t>(-1);
            double bs_max = 0.0;
            for (const auto& [ct, sbs] : sum_bs) {
                double avg = sbs / static_cast<double>(cnt[ct]);
                double score = avg * std::min(cnt[ct], 4);
                if (score > bs_max || (score == bs_max && ct < bt)) {
                    bs_max = score;
                    bt = ct;
                }
            }
            best_tgt[c] = bt;
            best_score[c] = bs_max;
        }

        // Collect reciprocal best cluster pairs that have ZERO species overlap!
        struct Pair { uint32_t a, b; double s; };
        std::vector<Pair> pairs;
        for (uint32_t c = 0; c < C; ++c) {
            if (!alive[c]) continue;
            uint32_t t = best_tgt[c];
            if (t == static_cast<uint32_t>(-1) || t <= c || !alive[t]) continue;
            if (best_tgt[t] != c) continue;
            if (sp_of[c].intersects(sp_of[t])) continue;
            pairs.push_back({c, t, 0.5 * (best_score[c] + best_score[t])});
        }
        std::sort(pairs.begin(), pairs.end(), [](const Pair& x, const Pair& y) {
            if (x.s != y.s) return x.s > y.s;
            if (x.a != y.a) return x.a < y.a;
            return x.b < y.b;
        });

        for (const auto& p : pairs) {
            if (!alive[p.a] || !alive[p.b]) continue;
            if (sp_of[p.a].intersects(sp_of[p.b])) continue;
            clusters[p.a].insert(clusters[p.a].end(), clusters[p.b].begin(), clusters[p.b].end());
            std::sort(clusters[p.a].begin(), clusters[p.a].end());
            sp_of[p.a].or_with(sp_of[p.b]);
            for (uint32_t u : clusters[p.b]) cid_of[u] = p.a;
            clusters[p.b].clear();
            alive[p.b] = 0;
            changed = true;
        }
        if (!changed) break;
    }

    std::vector<std::vector<uint32_t>> out;
    for (size_t c = 0; c < clusters.size(); ++c) {
        if (alive[c] && !clusters[c].empty()) out.push_back(std::move(clusters[c]));
    }
    return out;
}

void rescue_singletons(
    const Dataset& ds,
    const std::vector<std::vector<Hit>>& hits_by_query,
    std::vector<uint32_t>& group_of_protein,
    const Config& cfg) {

    const uint32_t N = ds.num_proteins();
    uint32_t max_g = 0;
    for (uint32_t g : group_of_protein) {
        if (g > max_g) max_g = g;
    }
    std::vector<uint32_t> gsize(max_g + 1, 0);
    for (uint32_t g : group_of_protein) ++gsize[g];

    std::vector<std::pair<uint32_t, uint32_t>> assigns;

    for (uint32_t qi = 0; qi < N; ++qi) {
        uint32_t g = group_of_protein[qi];
        if (gsize[g] > 1) continue;
        const double qlen = std::max<double>(1.0, ds.proteins[qi].length());

        double best_bs = 0.0, second_bs = 0.0;
        uint32_t best_g = g;
        bool found = false;

        std::unordered_map<uint32_t, double> best_by_g;
        for (const auto& h : hits_by_query[qi]) {
            uint32_t tg = group_of_protein[h.target];
            if (gsize[tg] < 2) continue;
            if (h.bitscore < cfg.rescue_min_bitscore || h.evalue > cfg.rescue_min_evalue) continue;
            double qcov = static_cast<double>(h.q_cov_len) / qlen;
            if (qcov < cfg.rescue_min_qcov || static_cast<double>(h.pident) < cfg.rescue_min_pident) continue;
            auto it = best_by_g.find(tg);
            if (it == best_by_g.end() || h.bitscore > it->second) best_by_g[tg] = h.bitscore;
        }
        for (const auto& [tg, bs] : best_by_g) {
            if (bs > best_bs || (bs == best_bs && tg < best_g)) {
                second_bs = best_bs;
                best_bs = bs;
                best_g = tg;
                found = true;
            } else if (bs > second_bs) {
                second_bs = bs;
            }
        }
        if (found && (second_bs == 0.0 || best_bs >= second_bs * cfg.rescue_margin)) {
            assigns.emplace_back(qi, best_g);
        }
    }
    for (const auto& [qi, best_g] : assigns) {
        group_of_protein[qi] = best_g;
    }
}

} // namespace

void refine_orthogroups_phylo(
    const Dataset& ds,
    const KarlinParams& kp,
    const std::vector<std::vector<Hit>>& hits_by_query,
    const GraphResult& gr,
    std::vector<uint32_t>& group_of_protein,
    const Config& cfg) {

    const uint32_t N = ds.num_proteins();
    const uint32_t S = ds.num_species();
    if (N == 0) return;

    if (cfg.enable_phylo && S >= 3) {
        uint32_t max_g = 0;
        for (uint32_t g : group_of_protein) if (g > max_g) max_g = g;
        std::vector<std::vector<uint32_t>> clusters(max_g + 1);
        for (uint32_t i = 0; i < N; ++i) clusters[group_of_protein[i]].push_back(i);

        RootedTree st = infer_rooted_species_tree(ds, kp, hits_by_query, gr, clusters, cfg);
        if (st.root >= 0) {
            const Bitset& basal_left = st.nodes[st.nodes[st.root].left].clade;
            const Bitset& basal_right = st.nodes[st.nodes[st.root].right].clade;

            // Step 3: Split pre-LCA out-paralog duplications at root
            std::vector<std::vector<uint32_t>> refined;
            refined.reserve(clusters.size());
            for (const auto& cl : clusters) {
                if (cl.empty()) continue;
                split_cluster_recursive(cl, ds, kp, hits_by_query, st, basal_left, basal_right, cfg, refined);
            }

            // Step 4A: Merge nested post-LCA co-ortholog sub-clusters (e.g. asymmetric-rate WGD pairs)
            if (cfg.enable_phylo_merge) {
                refined = merge_post_lca_coorthologs(
                    std::move(refined), ds, kp, hits_by_query, st, basal_left, basal_right, cfg);
            }

            // Step 4B: Merge species-disjoint reciprocal-best clusters (deep speciation splits)
            if (cfg.enable_disjoint_merge) {
                refined = merge_disjoint_orthologs(
                    std::move(refined), ds, hits_by_query, cfg);
            }

            for (uint32_t gi = 0; gi < refined.size(); ++gi) {
                for (uint32_t u : refined[gi]) group_of_protein[u] = gi;
            }
        }
    }

    // Step 4C: Conservative rescue of high-identity singleton fragments
    if (cfg.enable_rescue) {
        rescue_singletons(ds, hits_by_query, group_of_protein, cfg);
    }
}

} // namespace ortholoom
