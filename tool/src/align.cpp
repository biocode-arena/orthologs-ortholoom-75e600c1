#include "align.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <thread>
#include <unordered_map>
#include <vector>

namespace ortholoom {
namespace {

constexpr int NUM_SEEDS = 4;
constexpr uint32_t SEED_LEN = 10;
constexpr uint32_t SEED_WT = 6;
constexpr uint32_t SEED_BUCKETS_12 = 12u * 12u * 12u * 12u * 12u * 12u; // 2,985,984
constexpr uint32_t SEED_BUCKETS_13 = 13u * 13u * 13u * 13u * 13u * 13u; // 4,826,809

constexpr int SEED_OFFSETS[NUM_SEEDS][SEED_WT] = {
    {0, 1, 3, 5, 7, 8}, // span 9
    {0, 1, 2, 5, 7, 9}, // span 10
    {0, 2, 4, 5, 8, 9}, // span 10
    {0, 1, 4, 6, 7, 9}, // span 10
};
// Flanking extra reduced-alphabet positions packed inside Posting::pos_fp upper bits (zero extra memory!)
constexpr int SEED_EXTRA_OFF[NUM_SEEDS][2] = {
    {2, 6},
    {3, 8},
    {1, 6},
    {2, 8},
};

// Also a 3-mer exact 20-letter index for short sequences (< 120 aa)
constexpr uint32_t K3_ALPHA = 20;
constexpr uint32_t K3_BUCKETS = K3_ALPHA * K3_ALPHA * K3_ALPHA; // 8,000

constexpr uint32_t POS_BITS = 18; // supports sequences up to 262,143 aa
constexpr uint32_t POS_MASK = (1u << POS_BITS) - 1u;

struct Posting {
    uint32_t seq_id;
    uint32_t pos_fp; // lower 18 bits: pos; upper 14 bits: extra reduced-alphabet fingerprint
};

inline uint32_t pack_pos_fp(uint32_t pos, uint32_t fp) {
    return (pos & POS_MASK) | (fp << POS_BITS);
}
inline uint32_t get_pos(const Posting& p) { return p.pos_fp & POS_MASK; }
inline uint32_t get_fp(const Posting& p) { return p.pos_fp >> POS_BITS; }

inline bool encode_extra_fp(
    const uint8_t* seq, const uint8_t* masked, uint32_t len, uint32_t start,
    const int extra_off[2], int extra_wt, const uint8_t* rmap, uint32_t alpha, uint32_t& fp_out) {
    uint32_t fp = 0;
    for (int k = 0; k < extra_wt; ++k) {
        uint32_t p = start + static_cast<uint32_t>(extra_off[k]);
        if (p >= len) return false;
        if (masked && masked[p]) return false;
        uint8_t r = rmap[seq[p]];
        if (r >= alpha) return false;
        fp = fp * alpha + r;
    }
    fp_out = fp;
    return true;
}

struct CSRIndex {
    uint32_t num_buckets = 0;
    std::vector<uint32_t> offsets; // size num_buckets + 1
    std::vector<Posting> postings;
};

inline bool encode_spaced_seed(
    const uint8_t* seq, const uint8_t* masked, uint32_t len, uint32_t start,
    const int offsets[SEED_WT], const uint8_t* rmap, uint32_t alpha, uint32_t& code_out) {
    uint32_t code = 0;
    for (uint32_t k = 0; k < SEED_WT; ++k) {
        uint32_t p = start + static_cast<uint32_t>(offsets[k]);
        if (p >= len) return false;
        if (masked && masked[p]) return false;
        uint8_t r = rmap[seq[p]];
        if (r >= alpha) return false;
        code = code * alpha + r;
    }
    code_out = code;
    return true;
}

CSRIndex build_spaced_seed_index(
    const Dataset& ds, int seed_idx, uint32_t max_posting, int extra_wt,
    const uint8_t* rmap, uint32_t alpha, uint32_t num_buckets) {
    CSRIndex idx;
    idx.num_buckets = num_buckets;
    std::vector<uint32_t> counts(num_buckets, 0);
    const int* off = SEED_OFFSETS[seed_idx];
    const int* eoff = SEED_EXTRA_OFF[seed_idx];
    const uint32_t span = static_cast<uint32_t>(off[SEED_WT - 1] + 1);

    for (const auto& p : ds.proteins) {
        const uint32_t len = p.length();
        if (len < span || len > POS_MASK) continue;
        const uint8_t* seq = p.seq.data();
        const uint8_t* msk = p.masked.empty() ? nullptr : p.masked.data();
        uint32_t code = 0, fp = 0;
        for (uint32_t i = 0; i + span <= len; ++i) {
            if (encode_spaced_seed(seq, msk, len, i, off, rmap, alpha, code) &&
                (extra_wt == 0 || encode_extra_fp(seq, msk, len, i, eoff, extra_wt, rmap, alpha, fp))) {
                ++counts[code];
            }
        }
    }

    idx.offsets.resize(num_buckets + 1, 0);
    uint64_t total = 0;
    for (uint32_t b = 0; b < num_buckets; ++b) {
        idx.offsets[b] = static_cast<uint32_t>(total);
        if (counts[b] <= max_posting) {
            total += counts[b];
        } else {
            counts[b] = 0; // suppress ultra-frequent repetitive buckets
        }
    }
    idx.offsets[num_buckets] = static_cast<uint32_t>(total);
    idx.postings.resize(total);

    std::vector<uint32_t> cursor(idx.offsets.begin(), idx.offsets.begin() + num_buckets);
    for (const auto& p : ds.proteins) {
        const uint32_t len = p.length();
        if (len < span || len > POS_MASK) continue;
        const uint8_t* seq = p.seq.data();
        const uint8_t* msk = p.masked.empty() ? nullptr : p.masked.data();
        uint32_t code = 0, fp = 0;
        for (uint32_t i = 0; i + span <= len; ++i) {
            if (encode_spaced_seed(seq, msk, len, i, off, rmap, alpha, code) &&
                (extra_wt == 0 || encode_extra_fp(seq, msk, len, i, eoff, extra_wt, rmap, alpha, fp)) &&
                counts[code] > 0) {
                idx.postings[cursor[code]++] = Posting{p.id, pack_pos_fp(i, fp)};
            }
        }
    }
    // Sort large buckets by fp so queries can binary-search to exact extra_fp in O(log B + hits)!
    if (extra_wt > 0) {
        for (uint32_t b = 0; b < num_buckets; ++b) {
            uint32_t s = idx.offsets[b], e = idx.offsets[b + 1];
            if (e - s > 16) {
                std::sort(idx.postings.begin() + s, idx.postings.begin() + e,
                    [](const Posting& x, const Posting& y) {
                        uint32_t fx = get_fp(x), fy = get_fp(y);
                        if (fx != fy) return fx < fy;
                        if (x.seq_id != y.seq_id) return x.seq_id < y.seq_id;
                        return get_pos(x) < get_pos(y);
                    });
            }
        }
    }
    return idx;
}

CSRIndex build_k3_index(const Dataset& ds, uint32_t max_posting) {
    CSRIndex idx;
    idx.num_buckets = K3_BUCKETS;
    std::vector<uint32_t> counts(K3_BUCKETS, 0);
    for (const auto& p : ds.proteins) {
        const uint32_t len = p.length();
        if (len < 3) continue;
        const uint8_t* seq = p.seq.data();
        const uint8_t* msk = p.masked.empty() ? nullptr : p.masked.data();
        for (uint32_t i = 0; i + 3 <= len; ++i) {
            if (msk && (msk[i] || msk[i + 1] || msk[i + 2])) continue;
            uint8_t a = seq[i], b = seq[i + 1], c = seq[i + 2];
            if (a >= 20 || b >= 20 || c >= 20) continue;
            ++counts[(static_cast<uint32_t>(a) * 20u + b) * 20u + c];
        }
    }
    idx.offsets.resize(K3_BUCKETS + 1, 0);
    uint64_t total = 0;
    for (uint32_t b = 0; b < K3_BUCKETS; ++b) {
        idx.offsets[b] = static_cast<uint32_t>(total);
        if (counts[b] <= max_posting) {
            total += counts[b];
        } else {
            counts[b] = 0;
        }
    }
    idx.offsets[K3_BUCKETS] = static_cast<uint32_t>(total);
    idx.postings.resize(total);
    std::vector<uint32_t> cursor(idx.offsets.begin(), idx.offsets.begin() + K3_BUCKETS);
    for (const auto& p : ds.proteins) {
        const uint32_t len = p.length();
        if (len < 3) continue;
        const uint8_t* seq = p.seq.data();
        const uint8_t* msk = p.masked.empty() ? nullptr : p.masked.data();
        for (uint32_t i = 0; i + 3 <= len; ++i) {
            if (msk && (msk[i] || msk[i + 1] || msk[i + 2])) continue;
            uint8_t a = seq[i], b = seq[i + 1], c = seq[i + 2];
            if (a >= 20 || b >= 20 || c >= 20) continue;
            uint32_t code = (static_cast<uint32_t>(a) * 20u + b) * 20u + c;
            if (counts[code] > 0) {
                idx.postings[cursor[code]++] = Posting{p.id, pack_pos_fp(i, 0)};
            }
        }
    }
    return idx;
}

// Precompute BLOSUM62 neighbor list for 3-mers with score >= threshold (BLASTP-style)
inline void collect_k3_neighbors(uint8_t a, uint8_t b, uint8_t c, int threshold, std::vector<uint16_t>& out) {
    out.clear();
    if (a >= 20 || b >= 20 || c >= 20) return;
    int max_b = 0, max_c = 0;
    for (int j = 0; j < 20; ++j) {
        if (BLOSUM62[b][j] > max_b) max_b = BLOSUM62[b][j];
        if (BLOSUM62[c][j] > max_c) max_c = BLOSUM62[c][j];
    }
    for (int x = 0; x < 20; ++x) {
        int sx = BLOSUM62[a][x];
        if (sx + max_b + max_c < threshold) continue;
        for (int y = 0; y < 20; ++y) {
            int sxy = sx + BLOSUM62[b][y];
            if (sxy + max_c < threshold) continue;
            for (int z = 0; z < 20; ++z) {
                if (sxy + BLOSUM62[c][z] >= threshold) {
                    out.push_back(static_cast<uint16_t>((x * 20 + y) * 20 + z));
                }
            }
        }
    }
}

struct UngappedResult {
    int score = 0;
    int best_q = 0;
    int best_t = 0;
};

inline UngappedResult extend_ungapped(
    const uint8_t* q, int qlen, int qpos,
    const uint8_t* t, int tlen, int tpos,
    int xdrop) {

    // Extend right
    int best_r = 0, cur = 0;
    int rq = qpos, rt = tpos;
    int max_r = std::min(qlen - qpos, tlen - tpos);
    int best_dr = 0;
    for (int d = 0; d < max_r; ++d) {
        cur += BLOSUM62[q[rq + d]][t[rt + d]];
        if (cur > best_r) {
            best_r = cur;
            best_dr = d + 1;
        } else if (best_r - cur > xdrop) {
            break;
        }
    }

    // Extend left
    int best_l = 0;
    cur = 0;
    int max_l = std::min(qpos, tpos);
    int best_dl = 0;
    for (int d = 1; d <= max_l; ++d) {
        cur += BLOSUM62[q[qpos - d]][t[tpos - d]];
        if (cur > best_l) {
            best_l = cur;
            best_dl = d;
        } else if (best_l - cur > xdrop) {
            break;
        }
    }

    UngappedResult res;
    res.score = best_l + best_r;
    // Anchor center inside high-scoring segment for banded SW
    res.best_q = qpos + (best_dr - best_dl) / 2;
    res.best_t = tpos + (best_dr - best_dl) / 2;
    return res;
}

struct SWScratch {
    std::vector<int32_t> H;
    std::vector<int32_t> E;
    std::vector<uint8_t> tb; // packed traceback: bits 0..1 hsrc (0=stop,1=diag,2=E,3=F), bit2 eext, bit3 fext
    std::vector<std::pair<uint16_t, uint16_t>> aligned_pairs;
};

double compute_comp_bias(
    const uint8_t* q, const uint8_t* t,
    const std::vector<std::pair<uint16_t, uint16_t>>& aligned_pairs,
    const KarlinParams& kp,
    const Config& cfg) {
    if (aligned_pairs.empty()) return 0.0;
    std::array<double, 20> fq{}, ft{};
    int valid = 0;
    for (auto [qi, ti] : aligned_pairs) {
        uint8_t a = q[qi], b = t[ti];
        if (a < 20 && b < 20) {
            fq[a] += 1.0;
            ft[b] += 1.0;
            ++valid;
        }
    }
    if (valid < 10) return 0.0;
    double inv = 1.0 / valid;
    for (int i = 0; i < 20; ++i) {
        fq[i] *= inv;
        ft[i] *= inv;
    }
    double e_aln = 0.0;
    for (int i = 0; i < 20; ++i) {
        double fqi = fq[i];
        if (fqi == 0.0) continue;
        const int8_t* srow = BLOSUM62[i];
        double row_sum = 0.0;
        for (int j = 0; j < 20; ++j) {
            if (ft[j] != 0.0) row_sum += ft[j] * static_cast<double>(srow[j]);
        }
        e_aln += fqi * row_sum;
    }
    // Excess pairwise expected score relative to dataset background; full penalty crushes biased/TM/poly-X decoys
    // while leaving normal diverse orthologs (e_aln ~= kp.bg_expected) unpenalized.
    double excess = (e_aln - kp.bg_expected) - cfg.comp_bias_slack;
    if (excess <= 0.0) return 0.0;
    return excess * static_cast<double>(valid) * cfg.comp_bias_scale;
}

int gotoh_sw_score_only_banded(
    const Protein& qp,
    const Protein& tp,
    int center_diag,
    int half_band,
    const Config& cfg,
    SWScratch& sc) {
    const int m = static_cast<int>(qp.length());
    const int n = static_cast<int>(tp.length());
    if (m == 0 || n == 0) return 0;
    const uint8_t* q = qp.seq.data();
    const uint8_t* t = tp.seq.data();
    const int gap_open_ext = cfg.gap_open + cfg.gap_extend;
    const int gap_ext = cfg.gap_extend;
    constexpr int NEG_INF = -100000000;

    int best_score = 0;
    if (static_cast<int64_t>(m) * n <= 64000 || half_band >= std::max(m, n)) {
        sc.H.assign(static_cast<size_t>(n + 1), 0);
        sc.E.assign(static_cast<size_t>(n + 1), NEG_INF);
        for (int i = 1; i <= m; ++i) {
            const int8_t* srow = BLOSUM62[q[i - 1]];
            int32_t h_diag = 0, h_left = 0, e_left = NEG_INF;
            for (int j = 1; j <= n; ++j) {
                const int32_t h_up = sc.H[j];
                const int32_t f_val = std::max(h_up - gap_open_ext, sc.E[j] - gap_ext);
                sc.E[j] = f_val;
                const int32_t e_val = std::max(h_left - gap_open_ext, e_left - gap_ext);
                e_left = e_val;
                int32_t h_val = h_diag + srow[t[j - 1]];
                if (e_val > h_val) h_val = e_val;
                if (f_val > h_val) h_val = f_val;
                if (h_val < 0) h_val = 0;
                h_diag = h_up;
                h_left = h_val;
                sc.H[j] = h_val;
                if (h_val > best_score) best_score = h_val;
            }
        }
        return best_score;
    }

    const int W = half_band;
    sc.H.assign(static_cast<size_t>(n + 2), 0);
    sc.E.assign(static_cast<size_t>(n + 2), NEG_INF);
    for (int i = 1; i <= m; ++i) {
        const int j_lo = std::max(1, i + center_diag - W);
        const int j_hi = std::min(n, i + center_diag + W);
        if (j_lo > j_hi) continue;
        const int prev_lo = std::max(1, (i - 1) + center_diag - W);
        const int prev_hi = std::min(n, (i - 1) + center_diag + W);
        const int8_t* srow = BLOSUM62[q[i - 1]];
        int32_t h_diag = (j_lo - 1 >= prev_lo && j_lo - 1 <= prev_hi) ? sc.H[j_lo - 1] : 0;
        int32_t h_left = 0;
        int32_t e_left = NEG_INF;
        for (int j = j_lo; j <= j_hi; ++j) {
            const bool up_valid = (j >= prev_lo && j <= prev_hi);
            const int32_t h_up = up_valid ? sc.H[j] : 0;
            const int32_t f_up = up_valid ? sc.E[j] : NEG_INF;
            const int32_t f_val = std::max(h_up - gap_open_ext, f_up - gap_ext);
            sc.E[j] = f_val;
            int32_t e_val = (j > j_lo) ? std::max(h_left - gap_open_ext, e_left - gap_ext) : NEG_INF;
            e_left = e_val;
            int32_t h_val = h_diag + srow[t[j - 1]];
            if (e_val > h_val) h_val = e_val;
            if (f_val > h_val) h_val = f_val;
            if (h_val < 0) h_val = 0;
            h_diag = h_up;
            h_left = h_val;
            sc.H[j] = h_val;
            if (h_val > best_score) best_score = h_val;
        }
    }
    return best_score;
}

Hit gotoh_sw_banded(
    const Protein& qp,
    const Protein& tp,
    int center_diag, // t - q
    int half_band,
    bool full_matrix,
    int known_ungapped_score,
    const KarlinParams& kp,
    const Config& cfg,
    double db_aa,
    SWScratch& sc,
    bool* hit_band_edge = nullptr) {

    const int m = static_cast<int>(qp.length());
    const int n = static_cast<int>(tp.length());
    Hit hit;
    hit.target = tp.id;
    if (hit_band_edge) *hit_band_edge = false;
    if (m == 0 || n == 0) return hit;

    const uint32_t min_len_qt = std::min(qp.length(), tp.length());
    const double bs_floor = (min_len_qt < cfg.short_len_thresh) ? cfg.short_bitscore_min : cfg.bitscore_min;
    int min_raw_needed = std::max(1, static_cast<int>(std::floor((bs_floor * kp.ln2 + std::log(kp.k_gapped)) / kp.lambda_gapped)));
    double ev_max = (min_len_qt < cfg.short_len_thresh) ? std::max(cfg.evalue_cutoff, 1.0) : cfg.evalue_cutoff;
    double eff = static_cast<double>(m) * db_aa * kp.k_gapped / std::max(1e-300, ev_max);
    if (eff > 1.0) {
        int ev_raw = static_cast<int>(std::floor(std::log(eff) / kp.lambda_gapped));
        if (ev_raw > min_raw_needed) min_raw_needed = ev_raw;
    }

    // Fast L1-resident score-only precheck ONLY if ungapped score does not already guarantee passing min_raw_needed!
    if (!full_matrix && known_ungapped_score < min_raw_needed) {
        int quick_score = gotoh_sw_score_only_banded(qp, tp, center_diag, half_band, cfg, sc);
        if (quick_score < min_raw_needed) {
            hit.raw_score = quick_score;
            return hit;
        }
    }

    const uint8_t* q = qp.seq.data();
    const uint8_t* t = tp.seq.data();
    const int gap_open_ext = cfg.gap_open + cfg.gap_extend;
    const int gap_ext = cfg.gap_extend;
    constexpr int NEG_INF = -100000000;

    int best_score = 0, best_i = 0, best_j = 0;
    int matches = 0, mismatches = 0, aln_len = 0, q_cov = 0, t_cov = 0;
    auto& aligned_pairs = sc.aligned_pairs;
    aligned_pairs.clear();

    if (full_matrix || static_cast<int64_t>(m) * n <= 64000 || half_band >= std::max(m, n)) {
        const int stride = n + 1;
        // Clean full matrix Gotoh DP (sc.E stores vertical F[i-1,j], local e_left stores horizontal E[i,j-1])
        sc.H.assign(static_cast<size_t>(stride), 0);
        sc.E.assign(static_cast<size_t>(stride), NEG_INF); // vertical F array indexed by j
        sc.tb.assign(static_cast<size_t>(m + 1) * static_cast<size_t>(stride), 0);

        for (int i = 1; i <= m; ++i) {
            const int8_t* srow = BLOSUM62[q[i - 1]];
            int32_t h_diag = 0;   // H[i-1, j-1]
            int32_t h_left = 0;   // H[i, j-1]
            int32_t e_left = NEG_INF; // E[i, j-1]
            uint8_t* tbrow = sc.tb.data() + static_cast<size_t>(i) * stride;

            for (int j = 1; j <= n; ++j) {
                const int32_t h_up = sc.H[j]; // H[i-1, j]
                const int32_t f_up = sc.E[j]; // F[i-1, j]

                // Vertical gap F[i, j] (consumes q[i-1], gap in target)
                int32_t f_open = h_up - gap_open_ext;
                int32_t f_cont = f_up - gap_ext;
                uint8_t f_ext = 0;
                int32_t f_val = f_open;
                if (f_cont > f_open) { f_val = f_cont; f_ext = 1; }
                sc.E[j] = f_val;

                // Horizontal gap E[i, j] (consumes t[j-1], gap in query)
                int32_t e_open = h_left - gap_open_ext;
                int32_t e_cont = e_left - gap_ext;
                uint8_t e_ext = 0;
                int32_t e_val = e_open;
                if (e_cont > e_open) { e_val = e_cont; e_ext = 1; }
                e_left = e_val;

                int32_t d_val = h_diag + srow[t[j - 1]];
                int32_t h_val = 0;
                uint8_t h_src = 0;
                if (d_val > h_val) { h_val = d_val; h_src = 1; }
                if (e_val > h_val) { h_val = e_val; h_src = 2; }
                if (f_val > h_val) { h_val = f_val; h_src = 3; }

                tbrow[j] = static_cast<uint8_t>(h_src | (e_ext << 2) | (f_ext << 3));
                h_diag = h_up;
                h_left = h_val;
                sc.H[j] = h_val;

                if (h_val > best_score) {
                    best_score = h_val;
                    best_i = i;
                    best_j = j;
                }
            }
        }

        if (best_score >= min_raw_needed) {
            int i = best_i, j = best_j;
            int state = 0; // 0=H, 1=E(horiz), 2=F(vert)
            while (i > 0 && j > 0) {
                uint8_t code = sc.tb[static_cast<size_t>(i) * stride + j];
                if (state == 0) {
                    uint8_t h_src = code & 0x3;
                    if (h_src == 0) break;
                    if (h_src == 1) {
                        uint8_t a = q[i - 1], b = t[j - 1];
                        if (a < 20 && a == b) ++matches; else ++mismatches;
                        if (cfg.use_comp_bias) aligned_pairs.push_back({static_cast<uint16_t>(i - 1), static_cast<uint16_t>(j - 1)});
                        ++aln_len; ++q_cov; ++t_cov;
                        --i; --j;
                    } else if (h_src == 2) {
                        state = 1;
                    } else {
                        state = 2;
                    }
                } else if (state == 1) {
                    uint8_t e_ext = (code >> 2) & 0x1;
                    ++aln_len; ++t_cov;
                    --j;
                    if (!e_ext) state = 0;
                } else {
                    uint8_t f_ext = (code >> 3) & 0x1;
                    ++aln_len; ++q_cov;
                    --i;
                    if (!f_ext) state = 0;
                }
            }
        }
    } else {
        // Banded Gotoh SW: for row i in [1..m], j runs over [max(1, i+center_diag-W), min(n, i+center_diag+W)]
        const int W = half_band;
        const int bw = 2 * W + 1;
        sc.H.assign(static_cast<size_t>(n + 2), 0);
        sc.E.assign(static_cast<size_t>(n + 2), NEG_INF); // F[i-1, j]
        // Store compact band traceback: row i, offset b = j - (i + center_diag - W)
        sc.tb.assign(static_cast<size_t>(m + 1) * static_cast<size_t>(bw), 0);

        for (int i = 1; i <= m; ++i) {
            const int j_base = i + center_diag - W;
            const int j_lo = std::max(1, j_base);
            const int j_hi = std::min(n, i + center_diag + W);
            if (j_lo > j_hi) continue;

            const int prev_lo = std::max(1, (i - 1) + center_diag - W);
            const int prev_hi = std::min(n, (i - 1) + center_diag + W);
            const int8_t* srow = BLOSUM62[q[i - 1]];
            int32_t h_diag = (j_lo - 1 >= prev_lo && j_lo - 1 <= prev_hi) ? sc.H[j_lo - 1] : 0;
            int32_t h_left = 0;
            int32_t e_left = NEG_INF;
            uint8_t* tbrow = sc.tb.data() + static_cast<size_t>(i) * static_cast<size_t>(bw) - j_base;

            // Split off branch-free interior loop where j is guaranteed inside [prev_lo, prev_hi] and j > j_lo
            const int j_safe_lo = std::max(j_lo + 1, prev_lo);
            const int j_safe_hi = std::min(j_hi, prev_hi);

            auto step_guarded = [&](int j) {
                const bool up_valid = (j >= prev_lo && j <= prev_hi);
                const int32_t h_up = up_valid ? sc.H[j] : 0;
                const int32_t f_up = up_valid ? sc.E[j] : NEG_INF;
                int32_t f_open = h_up - gap_open_ext;
                int32_t f_cont = f_up - gap_ext;
                uint8_t f_ext = (f_cont > f_open) ? 1 : 0;
                int32_t f_val = f_ext ? f_cont : f_open;
                sc.E[j] = f_val;
                int32_t e_val = NEG_INF;
                uint8_t e_ext = 0;
                if (j > j_lo) {
                    int32_t e_open = h_left - gap_open_ext;
                    int32_t e_cont = e_left - gap_ext;
                    e_ext = (e_cont > e_open) ? 1 : 0;
                    e_val = e_ext ? e_cont : e_open;
                }
                e_left = e_val;
                int32_t d_val = h_diag + srow[t[j - 1]];
                int32_t h_val = 0;
                uint8_t h_src = 0;
                if (d_val > h_val) { h_val = d_val; h_src = 1; }
                if (e_val > h_val) { h_val = e_val; h_src = 2; }
                if (f_val > h_val) { h_val = f_val; h_src = 3; }
                tbrow[j] = static_cast<uint8_t>(h_src | (e_ext << 2) | (f_ext << 3));
                h_diag = h_up;
                h_left = h_val;
                sc.H[j] = h_val;
                if (h_val > best_score) { best_score = h_val; best_i = i; best_j = j; }
            };

            if (j_safe_lo <= j_safe_hi) {
                for (int j = j_lo; j < j_safe_lo; ++j) step_guarded(j);
                for (int j = j_safe_lo; j <= j_safe_hi; ++j) {
                    const int32_t h_up = sc.H[j];
                    const int32_t f_open = h_up - gap_open_ext;
                    const int32_t f_cont = sc.E[j] - gap_ext;
                    const uint8_t f_ext = (f_cont > f_open) ? 1 : 0;
                    const int32_t f_val = f_ext ? f_cont : f_open;
                    sc.E[j] = f_val;

                    const int32_t e_open = h_left - gap_open_ext;
                    const int32_t e_cont = e_left - gap_ext;
                    const uint8_t e_ext = (e_cont > e_open) ? 1 : 0;
                    const int32_t e_val = e_ext ? e_cont : e_open;
                    e_left = e_val;

                    const int32_t d_val = h_diag + srow[t[j - 1]];
                    int32_t h_val = 0;
                    uint8_t h_src = 0;
                    if (d_val > h_val) { h_val = d_val; h_src = 1; }
                    if (e_val > h_val) { h_val = e_val; h_src = 2; }
                    if (f_val > h_val) { h_val = f_val; h_src = 3; }

                    tbrow[j] = static_cast<uint8_t>(h_src | (e_ext << 2) | (f_ext << 3));
                    h_diag = h_up;
                    h_left = h_val;
                    sc.H[j] = h_val;
                    if (h_val > best_score) { best_score = h_val; best_i = i; best_j = j; }
                }
                for (int j = j_safe_hi + 1; j <= j_hi; ++j) step_guarded(j);
            } else {
                for (int j = j_lo; j <= j_hi; ++j) step_guarded(j);
            }
        }

        if (best_score >= min_raw_needed) {
            int i = best_i, j = best_j;
            int state = 0;
            while (i > 0 && j > 0) {
                int j_base = i + center_diag - W;
                int off = j - j_base;
                if (off < 0 || off >= bw) break;
                if (hit_band_edge && ((off == 0 && j > 1) || (off == bw - 1 && j < n))) {
                    *hit_band_edge = true;
                }
                uint8_t code = sc.tb[static_cast<size_t>(i) * static_cast<size_t>(bw) + off];
                if (state == 0) {
                    uint8_t h_src = code & 0x3;
                    if (h_src == 0) break;
                    if (h_src == 1) {
                        uint8_t a = q[i - 1], b = t[j - 1];
                        if (a < 20 && a == b) ++matches; else ++mismatches;
                        if (cfg.use_comp_bias) aligned_pairs.push_back({static_cast<uint16_t>(i - 1), static_cast<uint16_t>(j - 1)});
                        ++aln_len; ++q_cov; ++t_cov;
                        --i; --j;
                    } else if (h_src == 2) {
                        state = 1;
                    } else {
                        state = 2;
                    }
                } else if (state == 1) {
                    uint8_t e_ext = (code >> 2) & 0x1;
                    ++aln_len; ++t_cov;
                    --j;
                    if (!e_ext) state = 0;
                } else {
                    uint8_t f_ext = (code >> 3) & 0x1;
                    ++aln_len; ++q_cov;
                    --i;
                    if (!f_ext) state = 0;
                }
            }
        }
    }

    hit.raw_score = best_score;
    double adj = static_cast<double>(best_score);
    if (cfg.use_comp_bias && best_score >= min_raw_needed) {
        adj -= compute_comp_bias(q, t, aligned_pairs, kp, cfg);
        if (adj < 0.0) adj = 0.0;
    }
    hit.adj_score = static_cast<float>(adj);
    hit.bitscore = static_cast<float>(kp.bitscore(adj));
    hit.evalue = static_cast<float>(kp.evalue(adj, static_cast<double>(m), db_aa));
    hit.aln_len = static_cast<uint16_t>(std::min(aln_len, 65535));
    hit.q_cov_len = static_cast<uint16_t>(std::min(q_cov, 65535));
    hit.t_cov_len = static_cast<uint16_t>(std::min(t_cov, 65535));
    hit.matches = static_cast<uint16_t>(std::min(matches, 65535));
    hit.mismatches = static_cast<uint16_t>(std::min(mismatches, 65535));
    int non_gap = matches + mismatches;
    hit.pident = non_gap > 0 ? static_cast<float>(static_cast<double>(matches) / non_gap) : 0.0f;
    return hit;
}

inline bool hit_passes_filter(const Hit& h, const Protein& q, const Protein& t, const Config& cfg) {
    if (h.raw_score <= 0) return false;
    uint32_t min_len = std::min(q.length(), t.length());
    double bs_min = (min_len < cfg.short_len_thresh) ? cfg.short_bitscore_min : cfg.bitscore_min;
    if (h.bitscore < bs_min) return false;
    if (min_len >= cfg.short_len_thresh && h.evalue > cfg.evalue_cutoff) return false;
    if (min_len < cfg.short_len_thresh && h.evalue > std::max(cfg.evalue_cutoff, 1.0)) return false;
    double qcov = static_cast<double>(h.q_cov_len) / std::max<uint32_t>(1, q.length());
    double tcov = static_cast<double>(h.t_cov_len) / std::max<uint32_t>(1, t.length());
    if (std::max(qcov, tcov) < cfg.min_q_or_t_cov) return false;
    return true;
}

} // namespace

void mask_low_complexity_regions(Dataset& ds, const Config& cfg) {
    constexpr int W = 12;
    constexpr double LOW_H = 2.15; // bits (max log2(12) = 3.58)
    for (auto& p : ds.proteins) {
        const int len = static_cast<int>(p.length());
        p.masked.assign(static_cast<size_t>(len), 0);
        for (int i = 0; i < len; ++i) {
            if (p.seq[i] >= 20) p.masked[i] = 1;
        }
        if (!cfg.use_seg_mask || len < W) continue;

        std::array<int, 21> cnt{};
        for (int i = 0; i < W; ++i) ++cnt[p.seq[i]];

        auto entropy = [&]() -> double {
            double h = 0.0;
            const double inv = 1.0 / W;
            for (int a = 0; a < 20; ++a) {
                if (cnt[a] > 0) {
                    double pr = cnt[a] * inv;
                    h -= pr * std::log2(pr);
                }
            }
            return h;
        };

        for (int i = 0; i + W <= len; ++i) {
            if (i > 0) {
                --cnt[p.seq[i - 1]];
                ++cnt[p.seq[i + W - 1]];
            }
            if (entropy() < LOW_H) {
                for (int k = i; k < i + W; ++k) p.masked[k] = 1;
            }
        }
    }
}

Hit align_pair_exact(
    const Protein& q,
    const Protein& t,
    const KarlinParams& kp,
    const Config& cfg,
    double db_aa) {
    SWScratch sc;
    return gotoh_sw_banded(q, t, 0, std::max(q.length(), t.length()), true, 0, kp, cfg, db_aa, sc);
}

Hit align_pair_fast(
    const Protein& q,
    const Protein& t,
    const KarlinParams& kp,
    const Config& cfg,
    double db_aa) {
    SWScratch sc;
    int m = static_cast<int>(q.length()), n = static_cast<int>(t.length());
    if (static_cast<int64_t>(m) * n <= 100000) {
        return gotoh_sw_banded(q, t, 0, std::max(m, n), true, 0, kp, cfg, db_aa, sc);
    }
    int hb = std::min(128, std::max(48, std::abs(m - n) + 48));
    return gotoh_sw_banded(q, t, 0, hb, false, 0, kp, cfg, db_aa, sc);
}

std::vector<std::vector<Hit>> search_all_vs_all(
    Dataset& ds,
    const KarlinParams& kp,
    const Config& cfg,
    bool exact_mode) {

    const uint32_t N = ds.num_proteins();
    const uint32_t S = ds.num_species();
    std::vector<std::vector<Hit>> results(N);
    if (N == 0) return results;

    const int nthreads = std::max(1, std::min(cfg.threads, static_cast<int>(N)));
    const double db_aa = static_cast<double>(std::max<uint64_t>(1, ds.total_aa));

    if (exact_mode) {
        std::atomic<uint32_t> next_q{0};
        auto worker = [&]() {
            SWScratch sc;
            std::vector<std::vector<Hit>> by_sp(S);
            while (true) {
                uint32_t qi = next_q.fetch_add(1, std::memory_order_relaxed);
                if (qi >= N) break;
                const Protein& qp = ds.proteins[qi];
                for (auto& v : by_sp) v.clear();
                for (uint32_t ti = 0; ti < N; ++ti) {
                    if (ti == qi) continue;
                    const Protein& tp = ds.proteins[ti];
                    Hit h = gotoh_sw_banded(qp, tp, 0, std::max(qp.length(), tp.length()), true, 0, kp, cfg, db_aa, sc);
                    if (hit_passes_filter(h, qp, tp, cfg)) {
                        by_sp[tp.species_id].push_back(h);
                    }
                }
                auto& out = results[qi];
                for (uint32_t s = 0; s < S; ++s) {
                    auto& v = by_sp[s];
                    std::sort(v.begin(), v.end(), [](const Hit& a, const Hit& b) {
                        if (a.bitscore != b.bitscore) return a.bitscore > b.bitscore;
                        return a.target < b.target;
                    });
                    if (static_cast<int>(v.size()) > cfg.max_hits_per_sp) {
                        v.resize(static_cast<size_t>(cfg.max_hits_per_sp));
                    }
                    out.insert(out.end(), v.begin(), v.end());
                }
                std::sort(out.begin(), out.end(), [](const Hit& a, const Hit& b) {
                    return a.target < b.target;
                });
            }
        };
        std::vector<std::thread> pool;
        for (int t = 0; t < nthreads; ++t) pool.emplace_back(worker);
        for (auto& th : pool) th.join();
        return results;
    }

    // Build 4 complementary spaced-seed indices on RED12 or RED13 (weight 6 + extra_seed_wt sorted fp) + 3-mer index for short queries
    const int extra_wt = (cfg.extra_seed_wt < 0)
        ? ((ds.total_aa <= 2500000ULL) ? 0 : 1)
        : std::clamp(cfg.extra_seed_wt, 0, 2);
    const bool use_red13 = (cfg.seed_alpha == 13);
    const uint8_t* rmap = use_red13 ? RED13_MAP : RED12_MAP;
    const uint32_t seed_alpha = use_red13 ? RED13_ALPHA : RED12_ALPHA;
    const uint32_t num_buckets = use_red13 ? SEED_BUCKETS_13 : SEED_BUCKETS_12;
    const uint32_t max_posting = std::max<uint32_t>(2000u, std::min<uint32_t>(16000u, N / 10u));
    std::vector<CSRIndex> seed_idx(NUM_SEEDS);
    const uint32_t k3_max_posting = std::max<uint32_t>(4000u, std::min<uint32_t>(16000u, N / 4u));
    CSRIndex k3_idx;
    if (nthreads >= 4) {
        std::vector<std::thread> ithreads;
        for (int s = 0; s < NUM_SEEDS; ++s) {
            ithreads.emplace_back([&, s]() {
                seed_idx[s] = build_spaced_seed_index(ds, s, max_posting, extra_wt, rmap, seed_alpha, num_buckets);
            });
        }
        ithreads.emplace_back([&]() {
            k3_idx = build_k3_index(ds, k3_max_posting);
        });
        for (auto& th : ithreads) th.join();
    } else {
        for (int s = 0; s < NUM_SEEDS; ++s) {
            seed_idx[s] = build_spaced_seed_index(ds, s, max_posting, extra_wt, rmap, seed_alpha, num_buckets);
        }
        k3_idx = build_k3_index(ds, k3_max_posting);
    }
    const int k3_neighbor_thresh = 15; // tight BLASTP-style neighbor list for short queries (< 120 aa)

    struct CandPair {
        uint32_t u;
        uint32_t v;
        int32_t diag; // v - u
        int32_t uscore;
    };
    std::vector<std::vector<CandPair>> raw_cands(N);

    std::atomic<uint32_t> next_q{0};
    std::atomic<uint64_t> stat_postings{0}, stat_ext{0}, stat_u_pass{0}, stat_sw{0}, stat_sw_widen{0}, stat_k3_post{0};
    std::atomic<uint64_t> stat_seed_us{0}, stat_sw_us{0};

    // Phase 1: Parallel seed prefiltering & ungapped extension per query -> emit canonical undirected candidate pairs
    auto seed_worker = [&]() {
        // Per-thread sparse candidate table (O(hits) reset via touched list)
        std::vector<uint32_t> gen(N, 0);
        std::vector<int32_t> best_uscore(N, 0);
        std::vector<int32_t> best_diag(N, 0);
        std::vector<uint16_t> hit_count(N, 0);
        std::vector<uint32_t> touched;
        touched.reserve(4096);
        uint32_t cur_gen = 1;
        uint64_t l_post = 0, l_k3 = 0, l_ext = 0, l_upass = 0;
        uint64_t l_seed_us = 0;

        // Per-query diagonal dedup stamp via compact open-address hash table
        constexpr size_t DH_SIZE = 1 << 14; // 16384 slots
        constexpr size_t DH_MASK = DH_SIZE - 1;
        std::vector<uint64_t> dh_key(DH_SIZE, 0);
        std::vector<uint32_t> dh_gen(DH_SIZE, 0);

        SWScratch sc;
        std::vector<std::vector<std::pair<int32_t, uint32_t>>> cand_by_sp(S);
        std::vector<std::vector<Hit>> hits_by_sp(S);
        std::vector<uint16_t> k3_nbrs;
        k3_nbrs.reserve(256);

        auto record_seed_hit = [&](const Protein& qp, uint32_t ti, uint32_t qpos, uint32_t tpos, uint32_t dgen, int u_floor_norm) {
            if (ti == qp.id) return;
            int32_t diag = static_cast<int32_t>(tpos) - static_cast<int32_t>(qpos);
            // Bucket diagonal by 2 to avoid redundant extensions on overlapping seeds
            uint32_t dbin = static_cast<uint32_t>((diag + (1 << 20)) >> 1);
            uint64_t key = (static_cast<uint64_t>(ti) << 24) | (dbin & 0xFFFFFFULL);
            size_t slot = (key * 11400714819323198485ULL) >> (64 - 14);
            bool seen = false;
            for (int probe = 0; probe < 8; ++probe) {
                size_t idx = (slot + static_cast<size_t>(probe)) & DH_MASK;
                if (dh_gen[idx] != dgen) {
                    dh_gen[idx] = dgen;
                    dh_key[idx] = key;
                    break;
                }
                if (dh_key[idx] == key) {
                    seen = true;
                    break;
                }
            }
            if (seen) return;
            ++l_ext;

            const Protein& tp = ds.proteins[ti];
            UngappedResult ur = extend_ungapped(
                qp.seq.data(), static_cast<int>(qp.length()), static_cast<int>(qpos),
                tp.seq.data(), static_cast<int>(tp.length()), static_cast<int>(tpos),
                cfg.xdrop_ungapped);

            // Exact early exit matching downstream u2_thr (eliminates massive wasted DRAM writes!)
            int min_floor = (std::min(qp.length(), tp.length()) < cfg.short_len_thresh) ? 18 : u_floor_norm;
            if (ur.score < min_floor) return;
            ++l_upass;

            int diag_hit = ur.best_t - ur.best_q;
            if (gen[ti] != cur_gen) {
                gen[ti] = cur_gen;
                best_uscore[ti] = ur.score;
                best_diag[ti] = diag_hit;
                hit_count[ti] = 1;
                touched.push_back(ti);
            } else {
                if (std::abs(diag_hit - best_diag[ti]) <= 40) {
                    if (hit_count[ti] < 65535) ++hit_count[ti];
                }
                if (ur.score > best_uscore[ti]) {
                    best_uscore[ti] = ur.score;
                    best_diag[ti] = diag_hit;
                }
            }
        };

        while (true) {
            uint32_t qi = next_q.fetch_add(1, std::memory_order_relaxed);
            if (qi >= N) break;

            if (++cur_gen == 0) {
                std::fill(gen.begin(), gen.end(), 0);
                std::fill(dh_gen.begin(), dh_gen.end(), 0);
                cur_gen = 1;
            }
            touched.clear();

            const Protein& qp = ds.proteins[qi];
            const uint32_t qlen = qp.length();
            const uint8_t* qseq = qp.seq.data();
            const uint8_t* qmsk = qp.masked.empty() ? nullptr : qp.masked.data();

            auto tp0 = std::chrono::steady_clock::now();
            // Compute query-specific E-value-aware ungapped thresholds BEFORE scanning seeds
            int q_min_raw = std::max(1, static_cast<int>(std::floor((cfg.bitscore_min * kp.ln2 + std::log(kp.k_gapped)) / kp.lambda_gapped)));
            double q_eff = static_cast<double>(qlen) * db_aa * kp.k_gapped / std::max(1e-300, cfg.evalue_cutoff);
            if (q_eff > 1.0) {
                int ev_raw = static_cast<int>(std::floor(std::log(q_eff) / kp.lambda_gapped));
                if (ev_raw > q_min_raw) q_min_raw = ev_raw;
            }
            const int u1_thr = std::max(cfg.min_ungapped_score, q_min_raw - cfg.u_margin);
            const int u2_thr = std::max(26, q_min_raw - cfg.u2_margin);

            // 1. Spaced-seed hits (4 complementary weight-(6+extra_wt) patterns on RED12/RED13)
            for (int s = 0; s < NUM_SEEDS; ++s) {
                const int* off = SEED_OFFSETS[s];
                const int* eoff = SEED_EXTRA_OFF[s];
                const uint32_t span = static_cast<uint32_t>(off[SEED_WT - 1] + 1);
                if (qlen < span) continue;
                const auto& idx = seed_idx[s];
                uint32_t code = 0, qfp = 0;
                for (uint32_t pos = 0; pos + span <= qlen; ++pos) {
                    if (!encode_spaced_seed(qseq, qmsk, qlen, pos, off, rmap, seed_alpha, code)) continue;
                    if (extra_wt > 0 && !encode_extra_fp(qseq, qmsk, qlen, pos, eoff, extra_wt, rmap, seed_alpha, qfp)) continue;
                    uint32_t b = idx.offsets[code];
                    uint32_t e = idx.offsets[code + 1];
                    if (extra_wt > 0 && e - b > 16) {
                        // Binary search sorted bucket for exact extra_fp range in O(log B + hits)
                        auto begin_it = idx.postings.begin() + b;
                        auto end_it = idx.postings.begin() + e;
                        auto lo = std::lower_bound(begin_it, end_it, qfp,
                            [](const Posting& post, uint32_t fp) { return get_fp(post) < fp; });
                        auto hi = std::upper_bound(lo, end_it, qfp,
                            [](uint32_t fp, const Posting& post) { return fp < get_fp(post); });
                        l_post += static_cast<uint64_t>(hi - lo);
                        for (auto it = lo; it != hi; ++it) {
                            record_seed_hit(qp, it->seq_id, pos, get_pos(*it), cur_gen, u2_thr);
                        }
                    } else {
                        l_post += (e - b);
                        for (uint32_t p = b; p < e; ++p) {
                            const Posting& post = idx.postings[p];
                            if (extra_wt > 0 && get_fp(post) != qfp) continue;
                            record_seed_hit(qp, post.seq_id, pos, get_pos(post), cur_gen, u2_thr);
                        }
                    }
                }
            }

            // 2. BLASTP-style BLOSUM62-neighbor 3-mer fallback for short proteins (< 120 aa)
            if (qlen < 120 && qlen >= 3) {
                for (uint32_t pos = 0; pos + 3 <= qlen; ++pos) {
                    if (qmsk && (qmsk[pos] || qmsk[pos + 1] || qmsk[pos + 2])) continue;
                    // For very short proteins (< 60 aa), widen neighbor threshold slightly to rescue fragments
                    int thr = (qlen < 60) ? 14 : k3_neighbor_thresh;
                    collect_k3_neighbors(qseq[pos], qseq[pos + 1], qseq[pos + 2], thr, k3_nbrs);
                    for (uint16_t code : k3_nbrs) {
                        uint32_t b = k3_idx.offsets[code];
                        uint32_t e = k3_idx.offsets[code + 1];
                        l_k3 += (e - b);
                        for (uint32_t p = b; p < e; ++p) {
                            const Posting& post = k3_idx.postings[p];
                            record_seed_hit(qp, post.seq_id, pos, get_pos(post), cur_gen, u2_thr);
                        }
                    }
                }
            }

            // 3. Group candidates by species (single strong HSP OR 2+ supporting diagonal hits)
            for (auto& v : cand_by_sp) v.clear();
            for (uint32_t ti : touched) {
                uint32_t min_len_qt = std::min(qlen, ds.proteins[ti].length());
                bool pass = false;
                if (min_len_qt < cfg.short_len_thresh) {
                    pass = (best_uscore[ti] >= 24) || (hit_count[ti] >= 2 && best_uscore[ti] >= 18);
                } else {
                    pass = (best_uscore[ti] >= u1_thr) || (hit_count[ti] >= 2 && best_uscore[ti] >= u2_thr);
                }
                if (pass) {
                    cand_by_sp[ds.proteins[ti].species_id].emplace_back(best_uscore[ti] + 4 * std::min<int>(hit_count[ti] - 1, 5), ti);
                }
            }

            auto tp1 = std::chrono::steady_clock::now();
            l_seed_us += static_cast<uint64_t>(std::chrono::duration_cast<std::chrono::microseconds>(tp1 - tp0).count());

            auto& rc = raw_cands[qi];
            size_t total_c = 0;
            for (uint32_t s = 0; s < S; ++s) {
                auto& cands = cand_by_sp[s];
                if (cands.empty()) continue;
                int cap = cfg.max_cands_per_sp;
                if (static_cast<int>(cands.size()) > cap) {
                    std::partial_sort(
                        cands.begin(), cands.begin() + cap, cands.end(),
                        [](const auto& a, const auto& b) {
                            if (a.first != b.first) return a.first > b.first;
                            return a.second < b.second;
                        });
                    cands.resize(static_cast<size_t>(cap));
                }
                total_c += cands.size();
            }
            rc.reserve(total_c);
            for (uint32_t s = 0; s < S; ++s) {
                for (const auto& [rank_s, ti] : cand_by_sp[s]) {
                    (void)rank_s;
                    uint32_t u = qi, v = ti;
                    int32_t d = best_diag[ti];
                    if (u > v) {
                        std::swap(u, v);
                        d = -d;
                    }
                    rc.push_back(CandPair{u, v, d, best_uscore[ti]});
                }
            }
        }
        stat_postings.fetch_add(l_post, std::memory_order_relaxed);
        stat_k3_post.fetch_add(l_k3, std::memory_order_relaxed);
        stat_ext.fetch_add(l_ext, std::memory_order_relaxed);
        stat_u_pass.fetch_add(l_upass, std::memory_order_relaxed);
        stat_seed_us.fetch_add(l_seed_us, std::memory_order_relaxed);
    };

    {
        std::vector<std::thread> pool;
        pool.reserve(static_cast<size_t>(nthreads));
        for (int t = 0; t < nthreads; ++t) pool.emplace_back(seed_worker);
        for (auto& th : pool) th.join();
    }

    // Phase 2: Merge & deduplicate canonical undirected candidate pairs (u < v)
    size_t all_c_sz = 0;
    for (const auto& rc : raw_cands) all_c_sz += rc.size();
    std::vector<CandPair> uniq_pairs;
    uniq_pairs.reserve(all_c_sz);
    for (auto& rc : raw_cands) {
        uniq_pairs.insert(uniq_pairs.end(), rc.begin(), rc.end());
        std::vector<CandPair>().swap(rc);
    }
    std::sort(uniq_pairs.begin(), uniq_pairs.end(), [](const CandPair& a, const CandPair& b) {
        if (a.u != b.u) return a.u < b.u;
        if (a.v != b.v) return a.v < b.v;
        return a.uscore > b.uscore;
    });
    size_t wpos = 0;
    for (size_t i = 0; i < uniq_pairs.size(); ++i) {
        if (wpos > 0 && uniq_pairs[i].u == uniq_pairs[wpos - 1].u && uniq_pairs[i].v == uniq_pairs[wpos - 1].v) {
            continue; // keep highest uscore entry (deterministic!)
        }
        uniq_pairs[wpos++] = uniq_pairs[i];
    }
    uniq_pairs.resize(wpos);

    // Phase 3: Parallel symmetric banded Gotoh SW (computes each unique pair EXACTLY ONCE -> 2x exact speedup!)
    const size_t num_pairs = uniq_pairs.size();
    std::vector<std::vector<Hit>> hits_by_pair_thread(static_cast<size_t>(nthreads));
    // Store symmetric passing results indexed per thread as (u, Hit) so post-merge is lock-free and deterministic
    std::vector<std::vector<std::pair<uint32_t, Hit>>> sym_out(static_cast<size_t>(nthreads));
    std::atomic<size_t> next_p{0};

    auto sw_worker = [&](int tid) {
        SWScratch sc;
        uint64_t l_sw = 0, l_widen = 0, l_sw_us = 0;
        auto& local_out = sym_out[static_cast<size_t>(tid)];
        local_out.reserve(num_pairs / static_cast<size_t>(nthreads) + 64);

        while (true) {
            size_t start = next_p.fetch_add(64, std::memory_order_relaxed);
            if (start >= num_pairs) break;
            size_t end = std::min(num_pairs, start + 64);
            auto tp1 = std::chrono::steady_clock::now();
            for (size_t pi = start; pi < end; ++pi) {
                const auto& cp = uniq_pairs[pi];
                const Protein& qp = ds.proteins[cp.u];
                const Protein& tp = ds.proteins[cp.v];
                int min_len = static_cast<int>(std::min(qp.length(), tp.length()));
                int narrow_band = std::min(24, std::max(16, min_len / 6));
                bool hit_edge = false;
                Hit h = gotoh_sw_banded(qp, tp, cp.diag, narrow_band, false, cp.uscore, kp, cfg, db_aa, sc, &hit_edge);
                ++l_sw;
                if (hit_edge && min_len > narrow_band * 3) {
                    int wide_band = std::min(96, std::max(48, min_len / 5));
                    if (wide_band > narrow_band) {
                        h = gotoh_sw_banded(qp, tp, cp.diag, wide_band, false, cp.uscore, kp, cfg, db_aa, sc, nullptr);
                        ++l_widen;
                    }
                }
                if (h.raw_score <= 0) continue;
                Hit rev = h;
                rev.target = cp.u;
                std::swap(rev.q_cov_len, rev.t_cov_len);
                rev.evalue = static_cast<float>(kp.evalue(static_cast<double>(h.adj_score), static_cast<double>(tp.length()), db_aa));
                bool pass_f = hit_passes_filter(h, qp, tp, cfg);
                bool pass_r = hit_passes_filter(rev, tp, qp, cfg);
                if (pass_f) local_out.emplace_back(cp.u, h);
                if (pass_r) local_out.emplace_back(cp.v, rev);
            }
            auto tp2 = std::chrono::steady_clock::now();
            l_sw_us += static_cast<uint64_t>(std::chrono::duration_cast<std::chrono::microseconds>(tp2 - tp1).count());
        }
        stat_sw.fetch_add(l_sw, std::memory_order_relaxed);
        stat_sw_widen.fetch_add(l_widen, std::memory_order_relaxed);
        stat_sw_us.fetch_add(l_sw_us, std::memory_order_relaxed);
    };

    {
        std::vector<std::thread> pool;
        pool.reserve(static_cast<size_t>(nthreads));
        for (int t = 0; t < nthreads; ++t) pool.emplace_back(sw_worker, t);
        for (auto& th : pool) th.join();
    }

    // Gather symmetric hits back into results[q], cap top max_hits_per_sp per target species, sort by target id
    for (int tid = 0; tid < nthreads; ++tid) {
        for (const auto& [u, h] : sym_out[static_cast<size_t>(tid)]) {
            results[u].push_back(h);
        }
        std::vector<std::pair<uint32_t, Hit>>().swap(sym_out[static_cast<size_t>(tid)]);
    }

    std::atomic<uint32_t> next_post{0};
    auto trim_worker = [&]() {
        std::vector<std::vector<Hit>> by_sp(S);
        while (true) {
            uint32_t qi = next_post.fetch_add(64, std::memory_order_relaxed);
            if (qi >= N) break;
            uint32_t end = std::min(N, qi + 64);
            for (uint32_t u = qi; u < end; ++u) {
                auto& rv = results[u];
                if (rv.empty()) continue;
                for (auto& v : by_sp) v.clear();
                for (const auto& h : rv) {
                    by_sp[ds.proteins[h.target].species_id].push_back(h);
                }
                rv.clear();
                for (uint32_t s = 0; s < S; ++s) {
                    auto& v = by_sp[s];
                    if (v.empty()) continue;
                    if (static_cast<int>(v.size()) > cfg.max_hits_per_sp) {
                        std::partial_sort(v.begin(), v.begin() + cfg.max_hits_per_sp, v.end(),
                            [](const Hit& a, const Hit& b) {
                                if (a.bitscore != b.bitscore) return a.bitscore > b.bitscore;
                                return a.target < b.target;
                            });
                        v.resize(static_cast<size_t>(cfg.max_hits_per_sp));
                    }
                    rv.insert(rv.end(), v.begin(), v.end());
                }
                std::sort(rv.begin(), rv.end(), [](const Hit& a, const Hit& b) {
                    return a.target < b.target;
                });
            }
        }
    };
    {
        std::vector<std::thread> pool;
        pool.reserve(static_cast<size_t>(nthreads));
        for (int t = 0; t < nthreads; ++t) pool.emplace_back(trim_worker);
        for (auto& th : pool) th.join();
    }

    if (std::getenv("ORTHOLOOM_PROFILE")) {
        std::fprintf(stderr, "PROFILE: seed_post=%llu k3_post=%llu ext=%llu u_pass=%llu sw=%llu widen=%llu cpu_seed_s=%.3f cpu_sw_s=%.3f\n",
            (unsigned long long)stat_postings.load(),
            (unsigned long long)stat_k3_post.load(),
            (unsigned long long)stat_ext.load(),
            (unsigned long long)stat_u_pass.load(),
            (unsigned long long)stat_sw.load(),
            (unsigned long long)stat_sw_widen.load(),
            stat_seed_us.load() * 1e-6,
            stat_sw_us.load() * 1e-6);
    }

    return results;
}

} // namespace ortholoom
