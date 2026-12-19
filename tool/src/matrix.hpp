#pragma once

#include "common.hpp"
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

namespace ortholoom {

// NCBI BLOSUM62 order:
// 0:A 1:R 2:N 3:D 4:C 5:Q 6:E 7:G 8:H 9:I 10:L 11:K 12:M 13:F 14:P 15:S 16:T 17:W 18:Y 19:V 20:X
inline constexpr char AA_CHARS[21] = {
    'A','R','N','D','C','Q','E','G','H','I','L','K','M','F','P','S','T','W','Y','V','X'
};

inline constexpr int8_t BLOSUM62[21][21] = {
    //A   R   N   D   C   Q   E   G   H   I   L   K   M   F   P   S   T   W   Y   V   X
    { 4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0, -1}, // A
    {-1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3, -1}, // R
    {-2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3, -1}, // N
    {-2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3, -1}, // D
    { 0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -1}, // C
    {-1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2, -1}, // Q
    {-1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2, -1}, // E
    { 0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3, -1}, // G
    {-2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3, -1}, // H
    {-1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3, -1}, // I
    {-1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1, -1}, // L
    {-1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2, -1}, // K
    {-1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1, -1}, // M
    {-2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1, -1}, // F
    {-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2, -1}, // P
    { 1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2, -1}, // S
    { 0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0, -1}, // T
    {-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3, -1}, // W
    {-2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1, -1}, // Y
    { 0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4, -1}, // V
    {-1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1}, // X
};

inline uint8_t aa_to_code(char c) {
    if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
    switch (c) {
        case 'A': return 0;
        case 'R': return 1;
        case 'N': return 2;
        case 'D': return 3;
        case 'C': return 4;
        case 'Q': return 5;
        case 'E': return 6;
        case 'G': return 7;
        case 'H': return 8;
        case 'I': return 9;
        case 'L': return 10;
        case 'K': return 11;
        case 'M': return 12;
        case 'F': return 13;
        case 'P': return 14;
        case 'S': return 15;
        case 'T': return 16;
        case 'W': return 17;
        case 'Y': return 18;
        case 'V': return 19;
        default:  return 20; // B, Z, J, U, O, X, etc.
    }
}

// 11-letter reduced physicochemical alphabet inspired by Murphy et al. (2000):
// 0:{L,I,V,M} 1:{F,Y,W} 2:{A} 3:{G} 4:{P} 5:{C} 6:{S,T} 7:{N,Q} 8:{D,E} 9:{K,R} 10:{H}
// Index 20 (X) -> 11 (masked sentinel)
inline constexpr uint8_t RED11_MAP[21] = {
    //A R N D C Q E G H I L K M F P S T W Y V X
      2,9,7,8,5,7,8,3,10,0,0,9,0,1,4,6,6,1,1,0,11
};
inline constexpr uint32_t RED11_ALPHA = 11;

// 12-letter reduced alphabet (separating W from F,Y for higher specificity):
// 0:{L,I,V,M} 1:{F,Y} 2:{W} 3:{A} 4:{G} 5:{P} 6:{C} 7:{S,T} 8:{N,Q} 9:{D,E} 10:{K,R} 11:{H}
inline constexpr uint8_t RED12_MAP[21] = {
    //A R N D C Q E G H I L K M F P S T W Y V X
      3,10,8,9,6,8,9,4,11,0,0,10,0,1,5,7,7,2,1,0,12
};
inline constexpr uint32_t RED12_ALPHA = 12;

// 13-letter balanced reduced alphabet splitting high-frequency {L,I,V,M} into beta-branched {I,V}
// and unbranched {L,M} to eliminate hydrophobic bucket skew while preserving BLOSUM62 +3/+2 pairs:
// 0:{I,V} 1:{L,M} 2:{F,Y} 3:{W} 4:{A} 5:{G} 6:{P} 7:{C} 8:{S,T} 9:{N,Q} 10:{D,E} 11:{K,R} 12:{H}
inline constexpr uint8_t RED13_MAP[21] = {
    //A R N D C Q E G H I L K M F P S T W Y V X
      4,11,9,10,7,9,10,5,12,0,1,11,1,2,6,8,8,3,2,0,13
};
inline constexpr uint32_t RED13_ALPHA = 13;

struct KarlinParams {
    double lambda_ungapped = 0.3176;
    double lambda_gapped = 0.267;   // Altschul & Gish (1996) BLOSUM62 (11,1)
    double k_gapped = 0.041;        // Altschul & Gish (1996) BLOSUM62 (11,1)
    double ln2 = 0.6931471805599453;
    std::array<double, 20> bg_freq{};
    double bg_expected = -0.52;

    double bitscore(double s) const {
        return (lambda_gapped * s - std::log(k_gapped)) / ln2;
    }

    double evalue(double s, double q_len, double db_aa) const {
        double eff_space = q_len * db_aa;
        if (eff_space < 1.0) eff_space = 1.0;
        return eff_space * k_gapped * std::exp(-lambda_gapped * s);
    }
};

inline KarlinParams compute_karlin_params(const Dataset& ds) {
    KarlinParams kp;
    std::array<double, 20> counts{};
    counts.fill(1.0); // Laplace smoothing
    double total = 20.0;
    for (const auto& p : ds.proteins) {
        for (uint8_t c : p.seq) {
            if (c < 20) {
                counts[c] += 1.0;
                total += 1.0;
            }
        }
    }
    for (int i = 0; i < 20; ++i) kp.bg_freq[i] = counts[i] / total;

    // Solve sum_{i,j} p_i p_j exp(lambda * s_{ij}) = 1 by bisection for ungapped lambda
    double expected = 0.0;
    for (int i = 0; i < 20; ++i)
        for (int j = 0; j < 20; ++j)
            expected += kp.bg_freq[i] * kp.bg_freq[j] * BLOSUM62[i][j];

    if (expected < -1e-6) {
        double lo = 1e-4, hi = 2.0;
        auto f = [&](double lam) {
            double s = 0.0;
            for (int i = 0; i < 20; ++i) {
                double pi = kp.bg_freq[i];
                for (int j = 0; j < 20; ++j) {
                    s += pi * kp.bg_freq[j] * std::exp(lam * BLOSUM62[i][j]);
                }
            }
            return s - 1.0;
        };
        while (hi < 10.0 && f(hi) < 0.0) hi *= 1.5;
        for (int it = 0; it < 80; ++it) {
            double mid = 0.5 * (lo + hi);
            if (f(mid) > 0.0) hi = mid;
            else lo = mid;
        }
        kp.lambda_ungapped = 0.5 * (lo + hi);
    }

    // Standard Altschul & Gish (1996) affine-gap BLOSUM62 (11, 1) parameters.
    kp.bg_expected = expected;
    kp.lambda_gapped = 0.267;
    kp.k_gapped = 0.041;
    return kp;
}

} // namespace ortholoom
