#include "graph.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <utility>
#include <vector>

namespace ortholoom {
namespace {

struct FitSample {
    double x; // log10(Lq * Lt)
    double y; // log10(bitscore)
};

NormParams fit_ols(const std::vector<FitSample>& pts, const NormParams& prior, double prior_weight) {
    NormParams res = prior;
    if (pts.empty()) return res;
    if (pts.size() < 3) {
        // Only adjust intercept using prior slope
        double sum = 0.0;
        for (const auto& p : pts) sum += (p.y - prior.a * p.x);
        res.a = prior.a;
        res.b = sum / static_cast<double>(pts.size());
        res.valid = true;
        return res;
    }

    double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
    for (const auto& p : pts) {
        sx += p.x;
        sy += p.y;
        sxx += p.x * p.x;
        sxy += p.x * p.y;
    }
    double n = static_cast<double>(pts.size());
    double xm = sx / n;
    double ym = sy / n;
    double denom = sxx - n * xm * xm;
    double a_ols = (denom > 1e-6) ? ((sxy - n * xm * ym) / denom) : prior.a;
    a_ols = std::clamp(a_ols, 0.10, 0.85);

    // Shrink slope toward global prior when sample size is small
    double alpha = n / (n + prior_weight);
    double a = alpha * a_ols + (1.0 - alpha) * prior.a;
    a = std::clamp(a, 0.15, 0.75);
    double b = ym - a * xm;

    res.a = a;
    res.b = b;
    res.valid = true;
    return res;
}

std::vector<FitSample> select_top_bin_samples(std::vector<std::pair<double, double>>& raw) {
    // raw holds (L_q * L_t, bitscore)
    std::vector<FitSample> samples;
    if (raw.empty()) return samples;
    std::sort(raw.begin(), raw.end(), [](const auto& u, const auto& v) {
        if (u.first != v.first) return u.first < v.first;
        return u.second > v.second;
    });
    const size_t M = raw.size();
    size_t bin_size = (M >= 5000) ? 1000 : ((M >= 1000) ? 200 : 0);
    if (bin_size == 0) {
        // Fallback handled by caller (RBH/top-1)
        return samples;
    }
    samples.reserve(M / 20 + 16);
    for (size_t i = 0; i < M; i += bin_size) {
        size_t end = std::min(M, i + bin_size);
        // Avoid tiny leftover bin
        if (M - end > 0 && M - end < bin_size / 2) end = M;
        size_t cnt = end - i;
        std::sort(raw.begin() + static_cast<std::ptrdiff_t>(i), raw.begin() + static_cast<std::ptrdiff_t>(end),
            [](const auto& u, const auto& v) { return u.second > v.second; });
        size_t take = std::max<size_t>(1, cnt / 20); // top 5%
        for (size_t k = 0; k < take; ++k) {
            double x = std::log10(std::max(1.0, raw[i + k].first));
            double y = std::log10(std::max(1.0, raw[i + k].second));
            samples.push_back({x, y});
        }
        if (end == M) break;
    }
    return samples;
}

inline uint64_t pack_edge(uint32_t u, uint32_t v) {
    if (u > v) std::swap(u, v);
    return (static_cast<uint64_t>(u) << 32) | static_cast<uint64_t>(v);
}

} // namespace

GraphResult build_orthogroup_graph(
    const Dataset& ds,
    std::vector<std::vector<Hit>>& hits_by_query,
    const Config& cfg) {

    const uint32_t N = ds.num_proteins();
    const uint32_t S = ds.num_species();
    GraphResult gr;
    gr.norm_params.resize(static_cast<size_t>(S) * S);
    gr.rbnh_pairs.resize(static_cast<size_t>(S) * S);
    if (N == 0 || S == 0) return gr;

    // 1. Collect hits grouped by species pair (A, B) for normalization
    // For global prior, collect top-1 hit per (query, target_species)
    std::vector<FitSample> global_samples;
    std::vector<std::vector<std::pair<double, double>>> pair_raw(static_cast<size_t>(S) * S);
    std::vector<std::vector<FitSample>> pair_top1(static_cast<size_t>(S) * S);

    for (uint32_t qi = 0; qi < N; ++qi) {
        const uint32_t sa = ds.proteins[qi].species_id;
        const double lq = std::max<double>(1.0, ds.proteins[qi].length());
        std::vector<float> best_bs(S, -1.0f);
        std::vector<uint32_t> best_t(S, 0);

        for (const auto& h : hits_by_query[qi]) {
            const uint32_t sb = ds.proteins[h.target].species_id;
            const double lt = std::max<double>(1.0, ds.proteins[h.target].length());
            pair_raw[static_cast<size_t>(sa) * S + sb].emplace_back(lq * lt, static_cast<double>(h.bitscore));
            if (h.bitscore > best_bs[sb]) {
                best_bs[sb] = h.bitscore;
                best_t[sb] = h.target;
            }
        }
        for (uint32_t sb = 0; sb < S; ++sb) {
            if (best_bs[sb] > 0.0f) {
                double lt = std::max<double>(1.0, ds.proteins[best_t[sb]].length());
                FitSample fs{std::log10(lq * lt), std::log10(std::max(1.0, static_cast<double>(best_bs[sb])))};
                pair_top1[static_cast<size_t>(sa) * S + sb].push_back(fs);
                if (sb != sa) global_samples.push_back(fs);
            }
        }
    }

    NormParams default_prior{0.45, 0.0, true};
    NormParams global_prior = fit_ols(global_samples, default_prior, 0.0);

    // 2. Fit per-species-pair (A, B) length-normalization models
    // Use OrthoFinder 2015 top-5% per length bin when M >= 1000; otherwise top-1 per query shrunk toward global prior.
    // For (A, A) self-species, use average of A's inter-species fits (or global prior) so scores are comparable.
    for (uint32_t sa = 0; sa < S; ++sa) {
        for (uint32_t sb = 0; sb < S; ++sb) {
            if (sa == sb) continue;
            size_t idx = static_cast<size_t>(sa) * S + sb;
            auto& raw = pair_raw[idx];
            if (raw.size() >= 1000) {
                auto samples = select_top_bin_samples(raw);
                gr.norm_params[idx] = fit_ols(samples, global_prior, 15.0);
            } else {
                // On smaller species pairs, use top-1 per query (tight proxy for ortholog curve)
                gr.norm_params[idx] = fit_ols(pair_top1[idx], global_prior, 25.0);
            }
        }
    }
    for (uint32_t sa = 0; sa < S; ++sa) {
        double a_sum = 0.0, b_sum = 0.0;
        int cnt = 0;
        for (uint32_t sb = 0; sb < S; ++sb) {
            if (sa == sb) continue;
            const auto& np = gr.norm_params[static_cast<size_t>(sa) * S + sb];
            if (np.valid) {
                a_sum += np.a;
                b_sum += np.b;
                ++cnt;
            }
        }
        if (cnt > 0) {
            gr.norm_params[static_cast<size_t>(sa) * S + sa] = NormParams{a_sum / cnt, b_sum / cnt, true};
        } else {
            gr.norm_params[static_cast<size_t>(sa) * S + sa] = global_prior;
        }
    }

    // 3. Assign normalized bitscore B' to every hit & find per-(query, species) best hit
    // best_norm[qi][sb], best_raw_bs[qi][sb]
    std::vector<float> best_norm(static_cast<size_t>(N) * S, 0.0f);
    std::vector<float> best_bs_per_sp(static_cast<size_t>(N) * S, 0.0f);
    std::vector<uint32_t> best_target_per_sp(static_cast<size_t>(N) * S, std::numeric_limits<uint32_t>::max());

    for (uint32_t qi = 0; qi < N; ++qi) {
        const uint32_t sa = ds.proteins[qi].species_id;
        const double lq = std::max<double>(1.0, ds.proteins[qi].length());
        for (auto& h : hits_by_query[qi]) {
            const uint32_t sb = ds.proteins[h.target].species_id;
            const double lt = std::max<double>(1.0, ds.proteins[h.target].length());
            const auto& np = gr.norm_params[static_cast<size_t>(sa) * S + sb];
            double expected = std::pow(10.0, np.b + np.a * std::log10(lq * lt));
            if (expected < 1.0) expected = 1.0;
            h.norm_score = static_cast<float>(static_cast<double>(h.bitscore) / expected);

            // Only eligible hits participate in best-hit / RBNH discovery
            uint32_t min_len = std::min(ds.proteins[qi].length(), ds.proteins[h.target].length());
            bool ok_ev = (min_len < cfg.short_len_thresh)
                ? (h.bitscore >= cfg.short_bitscore_min)
                : (h.evalue <= cfg.rbnh_min_evalue);
            if (!ok_ev) continue;

            size_t off = static_cast<size_t>(qi) * S + sb;
            if (h.norm_score > best_norm[off] ||
                (h.norm_score == best_norm[off] && h.target < best_target_per_sp[off])) {
                best_norm[off] = h.norm_score;
                best_bs_per_sp[off] = h.bitscore;
                best_target_per_sp[off] = h.target;
            }
        }
    }

    // Helper: symmetrized best-hit lookup using sorted hits_by_query
    auto find_hit = [&](uint32_t u, uint32_t v) -> const Hit* {
        const auto& hv = hits_by_query[u];
        auto it = std::lower_bound(hv.begin(), hv.end(), v,
            [](const Hit& h, uint32_t target) { return h.target < target; });
        if (it != hv.end() && it->target == v) return &(*it);
        return nullptr;
    };

    // 4. Identify Reciprocal Best Normalized Hits (RBNHs) across distinct species
    // Also tolerate ties within best_hit_tol (e.g., identical recent paralogs!).
    std::vector<float> min_rbnh_bs(N, std::numeric_limits<float>::max());
    std::vector<float> max_rbnh_bs(N, 0.0f);
    std::vector<uint8_t> has_rbnh(N, 0);
    // Keep per-protein lowest raw bitscore among its RBNHs (S_q in OrthoFinder 2015)
    // AND per-(protein, species) raw bitscore of its RBNH in that species.
    std::vector<float> rbnh_bs_by_sp(static_cast<size_t>(N) * S, -1.0f);

    std::unordered_map<uint64_t, float> edge_map;
    edge_map.reserve(static_cast<size_t>(N) * 8);

    auto add_edge = [&](uint32_t u, uint32_t v, float w) {
        if (u == v || w < static_cast<float>(cfg.edge_min_norm)) return;
        uint64_t k = pack_edge(u, v);
        auto it = edge_map.find(k);
        if (it == edge_map.end()) edge_map.emplace(k, w);
        else if (w > it->second) it->second = w;
    };

    for (uint32_t qi = 0; qi < N; ++qi) {
        const uint32_t sa = ds.proteins[qi].species_id;
        for (const auto& h : hits_by_query[qi]) {
            const uint32_t ti = h.target;
            const uint32_t sb = ds.proteins[ti].species_id;
            if (sb == sa) continue;
            if (h.norm_score < static_cast<float>(cfg.rbnh_min_norm)) continue;

            float bn_q_b = best_norm[static_cast<size_t>(qi) * S + sb];
            if (bn_q_b <= 0.0f || h.norm_score < bn_q_b * static_cast<float>(cfg.best_hit_tol)) continue;

            const Hit* rev = find_hit(ti, qi);
            if (!rev) continue;
            float bn_t_a = best_norm[static_cast<size_t>(ti) * S + sa];
            if (bn_t_a <= 0.0f || rev->norm_score < bn_t_a * static_cast<float>(cfg.best_hit_tol)) continue;

            float sym_norm = 0.5f * (h.norm_score + rev->norm_score);
            if (qi < ti) {
                gr.rbnh_pairs[static_cast<size_t>(sa) * S + sb].emplace_back(qi, ti);
                add_edge(qi, ti, sym_norm);
            }
            has_rbnh[qi] = 1;
            has_rbnh[ti] = 1;
            if (h.bitscore < min_rbnh_bs[qi]) min_rbnh_bs[qi] = h.bitscore;
            if (h.bitscore > max_rbnh_bs[qi]) max_rbnh_bs[qi] = h.bitscore;
            if (rev->bitscore < min_rbnh_bs[ti]) min_rbnh_bs[ti] = rev->bitscore;
            if (rev->bitscore > max_rbnh_bs[ti]) max_rbnh_bs[ti] = rev->bitscore;

            size_t off_q = static_cast<size_t>(qi) * S + sb;
            if (h.bitscore > rbnh_bs_by_sp[off_q]) rbnh_bs_by_sp[off_q] = h.bitscore;
            size_t off_t = static_cast<size_t>(ti) * S + sa;
            if (rev->bitscore > rbnh_bs_by_sp[off_t]) rbnh_bs_by_sp[off_t] = rev->bitscore;
        }
    }

    // 5. OrthoFinder-style graph edges:
    // For each gene q with RBNH cutoff S_q = min_rbnh_bs[q] (weakest reciprocal best hit across species,
    // which approximates divergence to the root LCA):
    //   - Connect intra-species in-paralogs (q, q2 in A) whose raw bitscore >= inparalog_tie_tol * S_q
    //     (Wait: use average of normalized scores weighted properly so MCL sees strong in-paralog cohesion!)
    //   - Connect cross-species co-orthologs (q in A, h in B) whose raw bitscore >= inparalog_tie_tol * S_q
    //     (handles species-specific or shared post-LCA duplications, e.g., WGD co-orthologs!)
    //   - For genes without any RBNH (e.g., extra in-paralog copies whose partner already took the RBNH slot):
    //     connect to their best hit(s) in species A (intra-species) if stronger than their best hit to any other species,
    //     AND connect to their best inter-species hit(s) if the reverse edge confirms proximity!
    for (uint32_t qi = 0; qi < N; ++qi) {
        const uint32_t sa = ds.proteins[qi].species_id;
        if (has_rbnh[qi]) {
            const float thresh_bs = min_rbnh_bs[qi] * static_cast<float>(cfg.inparalog_tie_tol);
            for (const auto& h : hits_by_query[qi]) {
                const uint32_t ti = h.target;
                const uint32_t sb = ds.proteins[ti].species_id;
                const Hit* rev = find_hit(ti, qi);
                if (sb == sa) {
                    // In-paralog candidate: closer than q's weakest RBNH (or t's weakest RBNH)
                    float rbs = rev ? std::max(h.bitscore, rev->bitscore) : h.bitscore;
                    if (rbs >= thresh_bs) {
                        // Weight using normalized score relative to species self-scale
                        float w = rev ? 0.5f * (h.norm_score + rev->norm_score) : h.norm_score;
                        add_edge(qi, ti, w);
                    }
                } else if (cfg.sym_mode >= 1) {
                    // Co-ortholog / cross-species edge >= thresh_bs
                    float rbs = rev ? 0.5f * (h.bitscore + rev->bitscore) : h.bitscore;
                    if (rbs >= thresh_bs) {
                        float w = rev ? 0.5f * (h.norm_score + rev->norm_score) : h.norm_score;
                        add_edge(qi, ti, w);
                    }
                }
            }
        } else {
            // Gene has no RBNH: typical for duplicated in-paralogs (or divergent/fragmented orthologs!)
            float best_cross_bs = 0.0f;
            float best_cross_norm = 0.0f;
            uint32_t best_cross_t = std::numeric_limits<uint32_t>::max();
            for (const auto& h : hits_by_query[qi]) {
                const uint32_t sb = ds.proteins[h.target].species_id;
                if (sb != sa) {
                    if (h.bitscore > best_cross_bs) {
                        best_cross_bs = h.bitscore;
                    }
                    if (h.norm_score > best_cross_norm) {
                        best_cross_norm = h.norm_score;
                        best_cross_t = h.target;
                    }
                }
            }
            // Add intra-species in-paralog edges stronger than best cross-species hit
            for (const auto& h : hits_by_query[qi]) {
                const uint32_t ti = h.target;
                const uint32_t sb = ds.proteins[ti].species_id;
                if (sb == sa && h.bitscore >= best_cross_bs * static_cast<float>(cfg.inparalog_tie_tol) &&
                    h.evalue <= cfg.rbnh_min_evalue) {
                    const Hit* rev = find_hit(ti, qi);
                    float w = rev ? 0.5f * (h.norm_score + rev->norm_score) : h.norm_score;
                    add_edge(qi, ti, w);
                }
            }
            // Also add best cross-species hit if it clears threshold (lets divergent/secondary copies attach to their clade)
            if (best_cross_t != std::numeric_limits<uint32_t>::max()) {
                const Hit* h = find_hit(qi, best_cross_t);
                if (h) {
                    uint32_t min_len = std::min(ds.proteins[qi].length(), ds.proteins[best_cross_t].length());
                    bool ok_ev = (min_len < cfg.short_len_thresh)
                        ? (h->bitscore >= cfg.short_bitscore_min)
                        : (h->evalue <= cfg.rbnh_min_evalue);
                    if (ok_ev && h->norm_score >= 0.35f) {
                        const Hit* rev = find_hit(best_cross_t, qi);
                        float w = rev ? 0.5f * (h->norm_score + rev->norm_score) : (0.8f * h->norm_score);
                        add_edge(qi, best_cross_t, w);
                    }
                }
            }
        }
    }

    // 6. Optional extra cross-species hits above cross_hit_keep_ratio * best_norm(q, B)
    if (cfg.cross_hit_keep_ratio > 0.0) {
        for (uint32_t qi = 0; qi < N; ++qi) {
            const uint32_t sa = ds.proteins[qi].species_id;
            for (const auto& h : hits_by_query[qi]) {
                const uint32_t ti = h.target;
                const uint32_t sb = ds.proteins[ti].species_id;
                if (sb == sa || h.evalue > cfg.rbnh_min_evalue) continue;
                float bn = best_norm[static_cast<size_t>(qi) * S + sb];
                if (bn > 0.0f && h.norm_score >= bn * static_cast<float>(cfg.cross_hit_keep_ratio)) {
                    const Hit* rev = find_hit(ti, qi);
                    float w = rev ? 0.5f * (h.norm_score + rev->norm_score) : (0.7f * h.norm_score);
                    add_edge(qi, ti, w);
                }
            }
        }
    }

    // Materialize sorted deterministic edge list
    gr.edges.reserve(edge_map.size());
    for (const auto& [k, w] : edge_map) {
        gr.edges.push_back(WeightedEdge{
            static_cast<uint32_t>(k >> 32),
            static_cast<uint32_t>(k & 0xFFFFFFFFULL),
            w
        });
    }
    std::sort(gr.edges.begin(), gr.edges.end(), [](const WeightedEdge& a, const WeightedEdge& b) {
        if (a.u != b.u) return a.u < b.u;
        return a.v < b.v;
    });

    return gr;
}

} // namespace ortholoom
