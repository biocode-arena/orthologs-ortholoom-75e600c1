# OrthoLoom

## Algorithm

OrthoLoom is a species-tree-free orthogroup inference engine written in original C++17 with no external biological libraries and no pretrained weights or externally fitted ML models. It assigns every input protein to a unique orthogroup (one unique group per singleton) using four sequential stages:

### 1. Low-Complexity Soft-Masking and Symmetric Banded Homology Search
- Input sequences are uppercased and mapped to the 20 standard amino acids (NCBI BLOSUM62 order) with non-standard/ambiguous residues (`B`, `Z`, `J`, `U`, `O`, `X`, etc.) mapped to `X` and stop/gap symbols (`*`, `-`, `.`) stripped.
- Dataset background amino acid frequencies are computed directly from the input proteomes (with Laplace smoothing of 1 count per amino acid), and the ungapped Karlin-Altschul parameter $\lambda_u$ is solved dynamically via bisection on $\sum_{i,j} p_i p_j e^{\lambda_u s_{ij}} = 1$. Affine-gap bitscores and E-values use standard BLOSUM62 (gap open 11, extend 1) parameters ($\lambda_g = 0.267$, $K_g = 0.041$; Altschul & Gish, 1996).
- A SEG-inspired sliding Shannon entropy mask (window 12, threshold 2.15 bits) soft-masks low-complexity tracts during seeding only so repetitive regions cannot trigger bucket explosions while genuine alignments spanning short masked regions remain intact.
- Seeding builds 4 complementary weight-6 spaced-seed CSR inverted indices (`{0,1,3,5,7,8}`, `{0,1,2,5,7,9}`, `{0,2,4,5,8,9}`, `{0,1,4,6,7,9}`) in parallel over a balanced 13-letter reduced physicochemical alphabet (`{I,V}`, `{L,M}`, `{F,Y}`, `{W}`, `{A}`, `{G}`, `{P}`, `{C}`, `{S,T}`, `{N,Q}`, `{D,E}`, `{K,R}`, `{H}`). Packing a flanking extra reduced-alphabet residue into the upper bits of each 32-bit posting (`pos` in lower 18 bits, fingerprint in upper 14 bits) and sorting buckets larger than 16 entries enables adaptive effective weight 6 when total input length is $\le 2.5\times 10^6$ aa and binary-searched effective weight 7 for larger datasets.
- For short queries ($< 120$ aa), an additional exact 20-letter 3-mer CSR index is queried with BLASTP-style BLOSUM62 substitution neighbors (threshold 15, relaxed to 14 for $< 60$ aa) to retain sensitivity on short genes and fragments.
- Distinct `(target, diagonal >> 1)` seed hits undergo ungapped X-drop extension ($X = 18$). E-value-aware query-specific ungapped thresholds (`u1_thr = max(34, min_raw - 10)` for single hits and `u2_thr = max(26, min_raw - 16)` for 2+ hits within 40 diagonals, with lower floors for $< 80$ aa) prune non-homologous pairs early.
- Candidate pairs are canonicalized and deduplicated to unique undirected pairs $(u < v)$ keeping the highest-scoring anchor diagonal, so each pair is aligned exactly once with symmetric results (only query-length-dependent E-values differ by direction).
- Pairwise affine-gap Gotoh Smith-Waterman alignment uses an L1-resident score-only precheck whenever the ungapped score does not already clear the minimum raw score threshold, a branch-free interior banded DP loop starting at `half_band = min(24, max(16, min_len / 6))` with exact traceback, and automatic widening to `min(96, max(48, min_len / 5))` whenever the optimal traceback touches a band edge.
- Excess alignment composition bias relative to dataset background expectation (`max(0, (e_aln - e_bg) - 0.25) * aligned_cols * 1.0`) is subtracted from the raw Smith-Waterman score to suppress false hits between unrelated hydrophobic/transmembrane or low-complexity proteins while leaving diverse ortholog alignments unpenalized.
- Hits are retained with `E <= 1e-2`, minimum bitscore 24 (20 for pairs with `min_len < 80` aa), `max(q_cov, t_cov) >= 0.20`, and top 40 hits per target species.

### 2. Species-Pair Length and Distance Normalization and Graph Construction
- Following Emms & Kelly (2015), bitscores for each distinct species pair $(A, B)$ are normalized against combined length product $L_q L_t$ via log-log OLS regression $\log_{10}(B) = a_{AB}\log_{10}(L_q L_t) + b_{AB}$, using equal-sized length bins (1,000 hits for $\ge 5{,}000$ hits; 200 hits for $\ge 1{,}000$ hits; top 5% per bin) when sufficient hits exist, and per-query top-1 hits shrunk toward the pooled global slope prior (clamped to $[0.15, 0.75]$) for smaller species pairs. Self-species $(A, A)$ uses the mean of species $A$'s inter-species fits.
- Reciprocal Best Length-Normalized Hits (RBNHs) across distinct species (requiring `E <= 1e-3`, or `bitscore >= 20` when `min_len < 80` aa, with `0.99` tie tolerance) form the cross-species backbone edges.
- Each gene with at least one RBNH defines an evolutionary cutoff $S_q$ equal to its lowest raw bitscore among its RBNHs (approximating divergence to the ancestral root). Intra-species in-paralog edges $(q, q_2)$ are added when the symmetrized raw bitscore is $\ge 0.98\,S_q$. Genes lacking any RBNH (typical of extra duplicated copies) add intra-species edges beating their best cross-species hit, plus their best cross-species hit if it satisfies `E <= 1e-3` and normalized score $\ge 0.35$. Pure RBNH + in-paralog edge construction (`sym_mode = 0`) avoids premature cross-clade fusion of out-paralogs and leaves asymmetric-rate co-ortholog attachment to phylogenetic refinement.

### 3. Deterministic Per-Component Sparse Markov Clustering (MCL)
- Connected components of the normalized undirected graph are extracted via disjoint-set union and clustered independently in parallel using sparse column-stochastic MCL (`inflation = 1.5`, self-loop weight equal to maximum incident edge weight, expansion power 2, threshold pruning `1e-4`, column cap `max_k = 200`, up to 100 iterations stopping at chaos `< 1e-4` or max diff `< 1e-5`).
- Attractors are extracted deterministically with smallest-ID tie-breaking.

### 4. Phylogenetic Out-Paralog Splitting, Co-Ortholog Merging, and Fragment Rescue
- When at least 3 species are present, pairwise species distances are computed as medians of Kimura-corrected protein distances $d = -\ln(1 - p - 0.2 p^2)$ (clamped at saturation) across inter-species RBNH pairs, and an unrooted species tree is inferred via deterministic Neighbor-Joining.
- The species tree is rooted by collecting STRIDE-inspired duplication clades from multi-copy initial clusters (subtrees of $\ge 4$ genes spanning a proper clade of $\ge 2$ species disjoint from outside species where two internal child subtrees share the same duplicated species set), selecting root edges that minimize duplication-clade conflicts and breaking ties with Minimal Ancestor Deviation (MAD). Arbitrary species counts are supported using multi-word bitsets.
- **Root duplication splitting**: For each multi-copy cluster (size 4–500, $\ge 2$ duplicated species), a pairwise Kimura distance matrix is built (reusing precomputed alignments and running banded Gotoh alignments for missing pairs when size $\le 120$), an unrooted NJ gene tree is inferred, and every edge is scored as a root via LCA duplication-loss reconciliation against the rooted species tree (tie-breaking by MAD). If the optimal root bipartition overlaps across $\ge 2$ species ($\ge 40\%$ of the smaller side), touches both basal clades of the rooted species tree on both sides, has edge length $\ge 0.05$, and has larger mean cross-side than within-side distance, the cluster is recursively split.
- **Post-LCA co-ortholog merge**: Small clusters (size 2–24) confined strictly within one basal clade of the rooted species tree with an unambiguous best cross-cluster hit (`E <= 1e-4`, bitscore $\ge 28$, $\ge 1.15\times$ margin over competing targets) to a larger overlapping cluster spanning both basal clades are tested via joint NJ gene tree reconciliation (up to combined size 80). They are merged only if the optimal root is a speciation node (zero species overlap across root), all small-cluster members stay on one side of the root, the larger cluster spans at least 2 species outside the small cluster, and the mean small-to-big in-clade distance does not exceed $2.2\times$ the larger cluster's own in-to-out clade distance (guarding against extreme-loss ancient out-paralogs).
- **Disjoint deep-ortholog merge**: Pairs of completely species-disjoint multi-gene clusters (each size $\ge 2$) that are reciprocal best cross-cluster hits (`E <= 1e-3`, bitscore $\ge 28$) are merged iteratively.
- **Conservative singleton fragment rescue**: Any remaining singleton with a high-confidence unambiguous match (`bitscore >= 32`, `E <= 1e-4`, `pident >= 0.35`, `query_cov >= 0.70`, and $\ge 1.25\times$ bitscore margin over the second-best cluster) is attached to that cluster.

Determinism is ensured across repeated runs and thread counts by canonical species/protein sorting, read-only shared indices, per-item independent worker tasks, canonicalized undirected pair ordering, deterministic tie-breaking in NJ, MCL, and merging, and canonical output labeling (`OG0000001`, ... ordered by each group's lexicographically smallest protein ID).

## Workflow

- **Input**: `orthologs/run.sh <proteomes.tar> <out.tsv> <threads>` where `<proteomes.tar>` is a flat uncompressed tar archive of regular `.faa` FASTA proteome files (one per genome), `<out.tsv>` is the destination path, and `<threads>` is the CPU thread count.
- **Build**: `orthologs/build.sh` compiles the C++17 source into `bin/ortholoom` inside the tool directory using `/opt/nbb-agent-env/bin/g++` (falling back to `g++` on `PATH`) with `-std=c++17 -O3 -DNDEBUG -Wall -Wextra -pthread`.
- **Execution stages and source files**:
  - `tool.json`: Declares tool name `OrthoLoom`, version `0.1.0`, and CPU protein execution profile.
  - `build.sh`, `run.sh`: Offline build script and runtime entrypoint invoking `bin/ortholoom`.
  - `src/common.hpp`: Core data structures (`Protein`, `Dataset`, `Hit`, `WeightedEdge`, `Config`) and default parameters.
  - `src/matrix.hpp`: Standard NCBI BLOSUM62 substitution matrix, `RED12`/`RED13` reduced alphabet mappings, amino acid encoding, and dynamic Karlin-Altschul parameter solver.
  - `src/io.hpp`, `src/io.cpp`: Uncompressed tar parser (with ustar prefix, GNU longname, and basic PAX path support), FASTA parser preserving opaque globally unique IDs, and deterministic headerless TSV writer.
  - `src/align.hpp`, `src/align.cpp`: SEG-inspired low-complexity masking, parallel CSR spaced-seed and 3-mer index construction, ungapped X-drop prefiltering, canonical symmetric deduplication, adaptive banded affine-gap Gotoh Smith-Waterman alignment, and composition-bias adjustment.
  - `src/graph.hpp`, `src/graph.cpp`: Per-species-pair length/distance bitscore normalization, RBNH detection, and sparse orthogroup graph assembly.
  - `src/mcl.hpp`, `src/mcl.cpp`: Parallel deterministic per-component sparse Markov clustering.
  - `src/phylo.hpp`, `src/phylo.cpp`: Pairwise Kimura distance computation, Neighbor-Joining species tree inference, STRIDE-inspired duplication-clade + MAD rooting, LCA duplication-loss root splitting, nested post-LCA co-ortholog merging, disjoint reciprocal cluster merging, and conservative fragment rescue.
  - `src/main.cpp`: CLI parsing, pipeline orchestration, and optional stderr stage profiling (`--verbose`).
- **Output**: Headerless UTF-8 tab-separated file with exactly one `group_id\tprotein_id` line per input protein and a unique group ID per singleton.

## References

- Altschul, S. F., & Gish, W. (1996). Local alignment statistics. *Methods in Enzymology*, 266, 460–480.
- Altschul, S. F., Madden, T. L., Schäffer, A. A., Zhang, J., Zhang, Z., Miller, W., & Lipman, D. J. (1997). Gapped BLAST and PSI-BLAST: a new generation of protein database search programs. *Nucleic Acids Research*, 25(17), 3389–3402.
- Buchfink, B., Xie, C., & Huson, D. H. (2015). Fast and sensitive protein alignment using DIAMOND. *Nature Methods*, 12, 59–60.
- Emms, D. M., & Kelly, S. (2015). OrthoFinder: solving fundamental biases in whole genome comparisons dramatically improves orthogroup inference accuracy. *Genome Biology*, 16, 157.
- Emms, D. M., & Kelly, S. (2017). STRIDE: Species Tree Root Inference from Gene Duplication Events. *Molecular Biology and Evolution*, 34(12), 3267–3278.
- Emms, D. M., & Kelly, S. (2019). OrthoFinder: phylogenetic orthology inference for comparative genomics. *Genome Biology*, 20, 238.
- Gotoh, O. (1982). An improved algorithm for matching biological sequences. *Journal of Molecular Biology*, 162(3), 705–708.
- Henikoff, S., & Henikoff, J. G. (1992). Amino acid substitution matrices from protein blocks. *Proceedings of the National Academy of Sciences*, 89(22), 10915–10919.
- Kimura, M. (1983). *The Neutral Theory of Molecular Evolution*. Cambridge University Press.
- Murphy, L. R., Wallqvist, A., & Levy, R. M. (2000). Simplified amino acid alphabets for protein fold recognition and implications for folding. *Protein Engineering*, 13(3), 149–152.
- Saitou, N., & Nei, M. (1987). The neighbor-joining method: a new method for reconstructing phylogenetic trees. *Molecular Biology and Evolution*, 4(4), 406–425.
- Steinegger, M., & Söding, J. (2017). MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. *Nature Biotechnology*, 35, 1026–1028.
- Tria, F. D. K., Landan, G., & Dagan, T. (2017). Phylogenetic rooting using minimal ancestor deviation. *Nature Microbiology*, 2, 17062.
- van Dongen, S. (2000). Graph clustering by flow simulation. PhD thesis, Utrecht University.
- Wootton, J. C., & Federhen, S. (1993). Statistics of local complexity in amino acid sequences and sequence databases. *Computers & Chemistry*, 17(2), 149–163.

## Development results

All development builds and checks ran from a fresh copy outside the submitted directory (`scratch/final_verify/orthologs`).

### Build and entrypoint commands

```bash
rm -rf scratch/final_verify && mkdir -p scratch/final_verify && cp -r orthologs scratch/final_verify/
scratch/final_verify/orthologs/build.sh
scratch/final_verify/orthologs/run.sh ../dev/mini/proteomes.tar scratch/out/final/dev_mini.tsv 8
/opt/nbb-agent-env/bin/python3 ../score.py ../dev/mini/ids.txt ../dev/mini/truth.tsv scratch/out/final/dev_mini.tsv
```

The fresh build compiled cleanly with zero warnings under GCC 15.3.0 (`-std=c++17 -O3 -DNDEBUG -Wall -Wextra -pthread`).

### Supplied development set (`../dev/mini/`, closed-world, 6 species, 626 proteins, 100 families)

| Run | Weighted Pair F1 | Precision | Recall | BCubed F1 | Macro F1 | Exact | Split-only | Fused | Wall (s) | Max RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `run.sh` (8 threads, final) | 0.98549 | 1.00000 | 0.97140 | 0.98767 | 0.98102 | 95/100 | 5 | 0 | 0.415 (0.282 isolated) | 235.6 |
| `--exact` SW ablation (8 threads) | 0.98612 | 1.00000 | 0.97262 | — | — | 95/100 | — | — | not timed | not measured |

- Determinism check on `../dev/mini/`: runs with 1 thread (1.024 s), 4 threads (0.509 s), and 8 threads (0.518 s, plus repeated 8-thread run) produced identical output (`sha256` prefix `ee6739edea405617`).
- During optimization on `../dev/mini/`, wall time improved from 11.688 s (early unoptimized 3-mer neighbor prefilter, Weighted Pair F1 0.96439, 87/100 exact) to 0.415 s (0.282 s isolated) at 0.98549 (95/100 exact, precision 1.00000). The `--exact` ablation scored 0.98612 (95/100 exact), within 0.00063 of the seeded prefilter.

### Synthetic stress tests (generated locally in `scratch/`, NOT real benchmark data)

Synthetic datasets (`scratch/make_synth.py`, `scratch/make_adversarial.py`, and an inline 14-species generator) were used solely to stress-test out-paralogs, asymmetric-rate WGD, gene loss, multi-domain bridges, fragments, low-complexity/hydrophobic decoys, species counts above 64, and scaling runtime/memory:

| Synthetic dataset | Species / Proteins / Families | Weighted Pair F1 | Precision | Recall | Exact | Background singletons | Wall (s) | Max RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `synth_mod` | 8 / 2,109 / 255 | 1.00000 | 1.00000 | 1.00000 | 255/255 | 40/40 | 1.141 | not measured |
| `synth_deep` | 8 / 2,114 / 255 | 0.99557 | 1.00000 | 0.99118 | 251/255 | 40/40 | 1.376 | not measured |
| `synth_adv` (3.5x asym WGD, extreme-loss out-paralogs, 4-way superfamilies, 740 decoys incl. 30 orphan pairs) | 10 / 2,804 / 210 | 1.00000 | 1.00000 | 1.00000 | 210/210 | 676/740 (`{"1": 676, "2": 32}`) | 1.263 | not measured |
| `synth_unseen` (held-out seed, high loss, 3-copy expansions) | 14 / 2,909 / 190 | 0.99513 | 0.99253 | 0.99775 | 188/190 | 540/540 | 1.903 | not measured |
| `synth_70sp` (tests >64-bit Bitset) | 70 / 5,836 / 80 | 1.00000 | 1.00000 | 1.00000 | 80/80 | 500/500 | 4.043 | not measured |
| `synth_scale` | 12 / 14,641 / 1,200 | 1.00000 | 1.00000 | 1.00000 | 1,200/1,200 | 500/500 | 3.813 (3.741 isolated) | 462.3 |
| `synth_huge` | 20 / 35,339 / 1,800 | 1.00000 | 1.00000 | 1.00000 | 1,800/1,800 | 500/500 | 12.283 (11.286 isolated) | 804.3 |

Key ablations on earlier v5 binary (prior to switching defaults to `sym_mode=0` and auto `extra_seed_wt`):
- Disabling phylogenetic refinement (`--no-phylo`) dropped mean Weighted Pair F1 across `dev/mini`, `synth_mod`, `synth_deep`, and `synth_adv` from 0.99235 to 0.92818 (`synth_mod`: 1.0000 to 0.8877; `synth_deep`: 0.9939 to 0.8666; `dev/mini`: 0.9862 to 0.9690).
- Disabling nested post-LCA co-ortholog merging (`--no-phylo-merge`) dropped `dev/mini` from 0.9862 (95/100) to 0.9690 (89/100) with no change on the other three sets.
- Switching from `sym_mode=1` to `sym_mode=0` raised `synth_unseen` Weighted Pair F1 from 0.98339 (184/190 exact) to 0.99513 (188/190 exact) and `synth_adv` from 0.9893 to 1.0000 while matching `dev/mini` at 95/100 exact.
- Disabling composition-bias correction (`--no-comp-bias`) on `synth_adv` produced false background clusters (`{"1": 651, "2": 35, "5": 1, "7": 2}` vs `{"1": 680, "2": 30}` with `rbnh_min_evalue=1e-3`, `sym_mode=1`); disabling SEG masking (`--no-seg`) produced `{"1": 664, "2": 33, "4": 1, "6": 1}`.
- On `synth_huge`, `extra_seed_wt=1` cut total wall time from 29.229 s (`extra_seed_wt=0`) to 14.629 s (v5 binary) while maintaining 1,800/1,800 exact.

### Edge-case checks

Verified via `scratch/test_edge_cases.py` on v5 binary: 1-species archive, 2-species archive (6/6 exact), 3-species archive with CRLF line endings, trailing `*`, lowercase sequences, ambiguous residues (`B`, `Z`, `J`, `U`, `O`, `X`), descriptions in FASTA headers, 8-aa micropeptide, 6,000-aa multidomain orthologs, byte-identical output across 1, 4, and 8 threads, and CLI execution of `../score.py --open-world` on `synth_adv` (F1 0.989348 on v5).

### Unmeasured quantities

- Accuracy, runtime, and memory on real multi-genome biological datasets beyond `../dev/mini/` (including very large eukaryotic sets with 100,000–500,000+ proteins, real open-world curated benchmarks, and datasets with masked uncertain assignments via `--uncertain`) were not measured because only `../dev/mini/` was supplied as real development data.
- Memory (max RSS) was measured only on `dev/mini`, `synth_scale`, and `synth_huge`; RSS for the remaining synthetic runs and the `--exact` ablation was not separately isolated.
- `--exact` SW wall time on `dev/mini` and multi-socket / non-x86 architectures were not measured.
- GPU execution is unsupported and was not measured.
- Re-running `scratch/test_edge_cases.py` after switching the two defaults (`sym_mode=0`, auto `extra_seed_wt`) was not repeated because neither change alters I/O, parsing, or sequence handling.

## Limits

- CPU-only protein orthogroup inference; GPU execution and nucleotide/read sequence inputs are not supported.
- No species tree is accepted as input; the inferred NJ species tree and duplication/MAD rooting may be inaccurate with fewer than 4 species, long-branch attraction, severe rate heterogeneity, incomplete lineage sorting, or frequent horizontal gene transfer.
- Pairwise homology search relies on fixed BLOSUM62 scoring and reduced-alphabet spaced seeds rather than profile HMMs or iterative sequence profiles, so extremely remote homologs below roughly 15–20% sequence identity or very short divergent fragments can be missed.
- Phylogenetic refinement caps root-duplication splitting at cluster size 500, pairwise realignment of missing pairs at size 120, and post-LCA co-ortholog merging at combined size 80; massive gene superfamilies above these limits rely primarily on RBNH graph construction and MCL.
- Sequences longer than 262,143 amino acids are skipped by the 18-bit packed spaced-seed posting index (though short-query 3-mer fallback and parsing remain safe).
- Large multi-hundred-thousand-protein datasets increase both inverted-index memory (four CSR indices of 8-byte postings plus 4.8M bucket offsets each) and quadratic candidate generation in dense superfamilies; posting caps mitigate worst-case bucket explosions but can suppress hits inside very large tandem arrays.
- The strict closed-world composition-bias penalty and `E <= 1e-3` RBNH cutoff favor high precision over joining weakly supported divergent orphans, which can leave fast-evolving single-copy orthologs as singletons (as seen on `../dev/mini/` where 5 families remain split with 0 false joins).
