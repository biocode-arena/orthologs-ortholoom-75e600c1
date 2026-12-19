#include "align.hpp"
#include "common.hpp"
#include "graph.hpp"
#include "io.hpp"
#include "matrix.hpp"
#include "mcl.hpp"
#include "phylo.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <string>

namespace {

double elapsed_s(
    std::chrono::steady_clock::time_point a,
    std::chrono::steady_clock::time_point b) {
    return std::chrono::duration<double>(b - a).count();
}

} // namespace

int main(int argc, char** argv) {
    try {
        if (argc < 4) {
            std::fprintf(stderr, "Usage: %s <proteomes.tar> <out.tsv> <threads> [options]\n", argv[0]);
            return 2;
        }
        std::string tar_path = argv[1];
        std::string out_path = argv[2];
        ortholoom::Config cfg;
        cfg.threads = std::max(1, std::atoi(argv[3]));
        bool exact_mode = false;
        bool verbose = false;

        // Optional tuning/ablation flags for development experiments
        for (int i = 4; i < argc; ++i) {
            std::string a = argv[i];
            auto next_d = [&]() -> double {
                if (i + 1 >= argc) throw std::runtime_error("Missing value for " + a);
                return std::atof(argv[++i]);
            };
            auto next_i = [&]() -> int {
                if (i + 1 >= argc) throw std::runtime_error("Missing value for " + a);
                return std::atoi(argv[++i]);
            };
            if (a == "--exact") exact_mode = true;
            else if (a == "--verbose") verbose = true;
            else if (a == "--no-phylo") cfg.enable_phylo = false;
            else if (a == "--no-phylo-merge") cfg.enable_phylo_merge = false;
            else if (a == "--no-disjoint-merge") cfg.enable_disjoint_merge = false;
            else if (a == "--no-comp-bias") cfg.use_comp_bias = false;
            else if (a == "--no-seg") cfg.use_seg_mask = false;
            else if (a == "--rescue") cfg.enable_rescue = true;
            else if (a == "--no-rescue") cfg.enable_rescue = false;
            else if (a == "--extra-wt") cfg.extra_seed_wt = next_i();
            else if (a == "--alpha") cfg.seed_alpha = next_i();
            else if (a == "--comp-scale") cfg.comp_bias_scale = next_d();
            else if (a == "--comp-slack") cfg.comp_bias_slack = next_d();
            else if (a == "--u-margin") cfg.u_margin = next_i();
            else if (a == "--u2-margin") cfg.u2_margin = next_i();
            else if (a == "--merge-ev") cfg.merge_min_evalue = next_d();
            else if (a == "--merge-clock") cfg.merge_max_clock_ratio = next_d();
            else if (a == "--merge-loss-adv") cfg.merge_min_loss_adv = next_i();
            else if (a == "--rescue-pident") cfg.rescue_min_pident = next_d();
            else if (a == "--rescue-qcov") cfg.rescue_min_qcov = next_d();
            else if (a == "--inflation") cfg.mcl_inflation = next_d();
            else if (a == "--evalue") cfg.evalue_cutoff = next_d();
            else if (a == "--rbnh-evalue") cfg.rbnh_min_evalue = next_d();
            else if (a == "--rbnh-min-norm") cfg.rbnh_min_norm = next_d();
            else if (a == "--inparalog-tol") cfg.inparalog_tie_tol = next_d();
            else if (a == "--best-hit-tol") cfg.best_hit_tol = next_d();
            else if (a == "--cross-ratio") cfg.cross_hit_keep_ratio = next_d();
            else if (a == "--sym-mode") cfg.sym_mode = next_i();
            else if (a == "--edge-min-norm") cfg.edge_min_norm = next_d();
            else if (a == "--min-cov") cfg.min_q_or_t_cov = next_d();
            else if (a == "--bitscore-min") cfg.bitscore_min = next_d();
            else if (a == "--phylo-no-basal") cfg.phylo_require_basal_both = false;
            else if (a == "--phylo-min-ov") cfg.phylo_min_overlap_frac = next_d();
            else if (a == "--phylo-min-sep") cfg.phylo_min_split_sep = next_d();
            else if (a == "--phylo-min-sp") cfg.phylo_min_overlap_species = next_i();
            else if (a == "--rescue-bs") cfg.rescue_min_bitscore = next_d();
            else if (a == "--rescue-margin") cfg.rescue_margin = next_d();
            else if (a == "--rescue-ev") cfg.rescue_min_evalue = next_d();
            else if (a == "--min-ungapped") cfg.min_ungapped_score = next_i();
            else if (a == "--max-cands") cfg.max_cands_per_sp = next_i();
            else if (a == "--max-hits") cfg.max_hits_per_sp = next_i();
            else throw std::runtime_error("Unknown flag: " + a);
        }

        auto t0 = std::chrono::steady_clock::now();
        ortholoom::Dataset ds = ortholoom::read_proteomes_tar(tar_path);
        auto t1 = std::chrono::steady_clock::now();

        ortholoom::KarlinParams kp = ortholoom::compute_karlin_params(ds);
        ortholoom::mask_low_complexity_regions(ds, cfg);
        auto t2 = std::chrono::steady_clock::now();

        auto hits = ortholoom::search_all_vs_all(ds, kp, cfg, exact_mode);
        auto t3 = std::chrono::steady_clock::now();

        auto gr = ortholoom::build_orthogroup_graph(ds, hits, cfg);
        auto t4 = std::chrono::steady_clock::now();

        auto groups = ortholoom::run_sparse_mcl(ds.num_proteins(), gr.edges, cfg);
        auto t5 = std::chrono::steady_clock::now();

        ortholoom::refine_orthogroups_phylo(ds, kp, hits, gr, groups, cfg);
        auto t6 = std::chrono::steady_clock::now();

        ortholoom::write_orthogroups_tsv(out_path, ds, groups);
        auto t7 = std::chrono::steady_clock::now();

        if (verbose) {
            size_t total_hits = 0;
            for (const auto& hv : hits) total_hits += hv.size();
            std::fprintf(stderr,
                "OrthoLoom: species=%u proteins=%u total_aa=%llu lambda_u=%.4f hits=%zu edges=%zu "
                "time_s(io=%.3f prep=%.3f search=%.3f graph=%.3f mcl=%.3f phylo=%.3f write=%.3f total=%.3f)\n",
                ds.num_species(), ds.num_proteins(), static_cast<unsigned long long>(ds.total_aa),
                kp.lambda_ungapped, total_hits, gr.edges.size(),
                elapsed_s(t0, t1), elapsed_s(t1, t2), elapsed_s(t2, t3),
                elapsed_s(t3, t4), elapsed_s(t4, t5), elapsed_s(t5, t6),
                elapsed_s(t6, t7), elapsed_s(t0, t7));
        }
        return 0;
    } catch (const std::exception& ex) {
        std::fprintf(stderr, "OrthoLoom error: %s\n", ex.what());
        return 1;
    }
}
