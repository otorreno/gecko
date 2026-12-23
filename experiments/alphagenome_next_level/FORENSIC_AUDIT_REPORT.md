# Forensic Audit Report: Critical Verification of the Evo-AlphaGenome × GECKO 2 Proposals (Pilot A & Pilot B)

**Repository:** `/home/antigravity/otorreno/gecko` (branch `rust-rewrite`, HEAD `4ad4909`)  
**Primary Machine-Verified Receipt:** `experiments/alphagenome_next_level/results/forensic_audit_verified.json` (generated live with zero hardcoded metrics by `experiments/alphagenome_next_level/forensic_audit_repro.py`)  
**Scope:** Primary-source empirical, statistical, architectural, and live `gecko_py` audit of every claim in the prior agent swarm's Pilot A ("Evoformer Move" 2D Co-Synteny Pair-Track Adapter) and Pilot B ("0–1 bp Clinical SV Caller & 2D Contact-Map Warping Layer") proposals.

---

## 1. Executive Verdict (Pyramid Principle)

**DO NOT pitch Pilot A or Pilot B to Google DeepMind's AlphaGenome team as currently written.** While the underlying **GECKO 2 Rust/CUDA/PyO3 alignment engine** (`gecko-core`, `gecko-cuda`, `gecko-py`, `ZoonomiaShardedIndex`) and downloaded primary datasets (Ensembl 32-vertebrate FASTAs, UCSC Hi-C TADs, ENCODE-rE2G CRISPRi, UCSC `phyloP447way`, `encodeCcreCombined`, `gwasCatalog`) are **100% genuine**—and a **modest real within-locus biological signal** survives strict statistical control (locus-stratified Mantel-Haenszel `OR = 4.4341`, `p = 0.001026`; ultra-distal `≥100 kb` `evo_ring_z_cs` within-locus AUROC `0.6107` raw / `0.6335` per-locus OLS / `0.5972` equal-locus median slope; note that unguarded pair-weighted FE inflated this to `0.6764` by injecting `+0.1911` residual `-log_dist` correlation from the 4 dense `chr19`/`chrX` tiling loci)—**every headline breakthrough claim collapses under forensic verification on six blocking grounds**:

1. **Zero real AlphaGenome execution:** Across all `7` scripts in `experiments/evo_alphagenome/`, there are **`0`** external `alphagenome` imports or API calls (`forensic_audit_verified.json:pilot_b_bugs_and_proxy.zero_alphagenome_imports.n_alphagenome_imports = 0`); all `17` cells of `notebooks/evo_alphagenome_colab_t4.ipynb` have `execution_count: null` and empty `outputs: []` (`colab_receipts_check.cells_with_empty_outputs = 17`), with both optional AlphaGenome cells disabled/skipped by default. The model labeled `"Evo-AlphaGenome"` in Benchmarks 2B & 2C is a **24-hidden-unit 2-layer tabular MLP** on `16` scalar columns (`benchmark_2b_ablation.feature_counts.EvoAG_REPORTED = 16`).
2. **100% of Benchmark 2B's `+35.0%` / `+53.2%` pooled AUPRC lift is cross-locus base-rate confounding via leaked raw `co_synteny`:** Despite code comments claiming zero cross-locus leak (`experiments/evo_alphagenome/evo_pairformer.py:937-946`), raw `co_synteny` and raw `intervening_insul_drop` were left in `evo_2d_attn_cols`. Because four dense `chr19`/`chrX` tiling screens contribute `58.91%` of distal pairs (`1,349/2,290`) at a `0.74%` positive rate and low synteny while targeted autosomal screens have `25–100%` positive rates and high synteny (`Spearman(n_pairs, base_rate) = -0.9204`, `p = 6.11e-13`), removing those two leaked raw features **completely erases the pooled AUPRC gain** (`0.3397 → 0.2439`, locus-cluster `p = 0.738` vs `Epi_PhyloP447` at `≥50 kb`; `0.2526 → 0.1745`, `p = 0.502` at `≥100 kb`).
3. **Benchmark 2C's "Zero-Shot Unseen Cell Types (`+25.3%` to `+31.9%`)" is contaminated by `K562` and hides a within-locus collapse:** The held-out test set contains **`K562` (the training cell type!)** as **`37.78%`** (`249/659`) of all rows and **`46.67%`–`55.88%`** of positives (`38/68` all pairs [`55.88%`], `21/45` at `≥50 kb` [`46.67%`], `15/32` at `≥100 kb` [`46.88%`]), shares **`20/24` loci (`89.38%` of rows)** with training, has **`0` distal positives in `WTC11`**, performs *worse* than epigenomics on `K562` (`0.2946` vs `0.4109`), and actually **drops within-locus AUROC `0.8120 → 0.7407` and within-locus AUPRC `0.5755 → 0.4932`** at `≥100 kb` (`benchmark_2c_leakage.ultra_distal_ge_100kb.models`).
4. **Step 3's `"74.5% 1D-blind"` and `"OR = 7.40×"` reflect 848-bp mean dilution, distance/chromosome confounding, and region-wide saturation:** Averaging `phyloP447way` over enhancer intervals (mean `848.08 bp` across `920` unique enhancers; median `680.5 bp` across `106` distal positives) dilutes conserved TFBS peaks—**`94.34%` (`100/106`) of all distal causal enhancers** and **`92.41%` (`73/79`) of the 79 "1D-blind" enhancers actually have `phyloP447way_max > 2.0`** (`step3_dark_enhancers.phylop447_dilution`). In `IRX3_FTO_GRB`, **`98.15%` (`372/379`) of all dELS** (`98.01%`, `344/351` distal `≥50 kb`) receive `co_synteny == 1.0`, causing programmatic mis-assignment of an `RPN1` protein pQTL (`EH38E2236659`) to `GATA2` (`step3_dark_enhancers.rpn1_gata2_misassignment`).
5. **Step 1's `4.14×` lock-in ratio, `"monotonic"` TAD scaling, and `~1.5 h` H100 estimate are artifacts:** At 320 Mya (Sauropsida), live `gecko_py` execution proves **1D block-interpolated `synteny_coverage = 0.8065` already exceeds 2D `co_synteny = 0.7468`** (`step1_scaling_audit.sauropsida_320mya_live_gecko_py`) because HSPs are chained across `250 kb` gaps (`crates/gecko-core/src/synteny.rs:1025-1056`). The TAD curve omits `N=5` (`bp_sep wl = 0.5980`, `co_synteny pooled = 0.8101`, higher than `N=10`'s `0.5405` / `0.4797`), relies on `n=5` loci where `EPHA4_LIMB_TAD` (`51.78%` of pairs) is anti-correlated (`co_synteny = 0.3564`), hides McArthur boundary insulation failure (`p = 0.8758`), and extrapolates `"~1.5 h on 1× H100"` from **`1.79–6.42 Mb`** Ensembl Compara slices (`0.06%–0.21%` of a 3 Gb vertebrate genome!).
6. **Pilot B's `9.8×` / `13.60×` neo-TAD surge is a synthetic analytical power-law formula, and the core SV aligner has two live blocking bugs:** `experiments/evo_alphagenome/run_breakthrough_study.py:693-716` computes `ref_contact = co_synteny * (|i-j|+1)^(-0.75)` and `alt_contact = 0.85 * (|i-j|+1)^(-0.75)` (reproducing published `0.0033 → 0.0324 = 9.85×` analytically with zero AlphaGenome or Hi-C). Worse, live `gecko_py.compare_and_chain` execution proves that `crates/gecko-core/src/extend.rs:2750,2779,2811` (unbounded drop-to-zero extension) **silently deletes the entire `318.6 kb` right flank (`152/512 = 29.69%` bins unmapped, 2nd breakpoint missed)** of Colab Cell 14's own `450 kb` *EPHA4* inversion whenever `min(len(A), len(C)) > len(B)/2`, while `crates/gecko-core/src/synteny.rs:838-846` misclassifies patient tandem duplications (`A+B+B+C`) as `intra_chrom_translocation` (`0` `tandem_duplication` events) and emits `6` endogenous repeat false-positive duplications on clean self-rearranged `hg38` DNA (`pilot_b_bugs_and_proxy`).

---

## 2. Master Claim-by-Claim Forensic Verdict Table (All 15 Claims)

| # | Claim (from `ORIGINAL_REQUEST.md` / Report / One-Pager / Deck) | Verdict | Verified Empirical Reality | Primary Evidence (`file:line` & JSON Dot-Path) |
| :-: | :--- | :---: | :--- | :--- |
| **1** | GECKO 2 emits zero-copy `float32[512, 512, 6]` 2D + `[512, 8]` 1D tensors at 2,048 bp via Rust/CUDA/PyO3 | **VERIFIED** *(5-ch spec note)* | Zero-copy PyO3 NumPy export is genuine (`gecko_py` confirmed). However, `evo_alphagenome_bridge.py:60-66,88-97` stacks **5** `float32` 2D channels (`pair_species_support` is a separate `uint16` array, not stacked into `pair_2d`). | `crates/gecko-core/src/batch.rs:662-1019`; `experiments/evo_alphagenome/evo_alphagenome_bridge.py:60-66,88-97`; `forensic_audit_verified.json:pilot_b_bugs_and_proxy.zero_alphagenome_imports.bridge_pair_2d_channel_count` (`5`) |
| **2** | Sharded vs. monolithic merge parity `≤ 5.96e-8` (`ZoonomiaShardedIndex`) | **VERIFIED** | Exact algebraic reconstruction verified: `co_synteny = 5.96e-8`, `bp_sep = 7.45e-9`, `insulation = 5.96e-8` across 3 shards (10 species, `23.67 Mb`). | `experiments/evo_alphagenome/zoonomia_scale_builder.py:175-285`; `forensic_audit_verified.json:step1_scaling_audit.sharded_parity` |
| **3** | Step 1: 1D alignment decays to `0.181` at 320 Mya while 2D co-synteny locks at `0.747` (`4.14×`), vs `0.000` in `OR5` | **OVERCLAIMED** *(apples-to-oranges + 2/4 spp ctrl)* | Live `gecko_py` Sauropsida run confirms GRB-4 mean `1D_direct = 0.1806`, `2D_cs = 0.7468` (`4.14×`), `OR5 = 0.0` (only `2/4` sauropsids present). **HOWEVER**, **1D block-interpolated `synteny_coverage = 0.8065` ALREADY exceeds 2D `co_synteny = 0.7468`** (`ratio = 1.0799`) due to `250 kb` gap-chaining interpolation. | `crates/gecko-core/src/batch.rs:726-921`; `crates/gecko-core/src/synteny.rs:1025-1056`; `forensic_audit_verified.json:step1_scaling_audit.sauropsida_320mya_live_gecko_py` |
| **4** | Step 1: Monotonic phylogenetic scaling (`N=5→32`) lifts Hi-C TAD `bp_sep` AUROC `0.541 (N=10) → 0.730 (N=32)` ($p < 10^{-300}$) | **OVERCLAIMED / CHERRY-PICKED** | Non-monotonic: `N=5` was higher (`bp_sep wl = 0.5980`, `co_synteny wl = 0.6244`, `co_synteny pooled = 0.8101`) than `N=10` (`0.5405`, `0.5449`, `0.4797`). Evaluated on only **`n=5` multi-TAD loci** (`9,265` overlapping grid pairs = extreme pseudoreplication); `EPHA4_LIMB_TAD` (`51.78%` of pairs) is anti-correlated (`co_synteny = 0.3564`); McArthur boundary test failed (`p = 0.8758`). | `experiments/evo_alphagenome/zoonomia_scale_builder.py:314-414`; `forensic_audit_verified.json:step1_scaling_audit.{scaling_curve_non_monotonicity,per_locus_tad_auroc_10spp,omitted_study1_negative_results}` |
| **5** | Step 2: `"Evo-AlphaGenome"` / `EvoPairFormer` integrates AlphaGenome or a 2D Transformer on CRISPRi | **FALSE** | **`0`** external `alphagenome` imports across all `7` repo scripts. `EvoPairFormer2D` (a tiny 24-dim scratch net) ran ONLY in Benchmark 2A and failed (`0.4593` overall, `0.4360` dist-matched). Benchmarks 2B/2C use a **24-unit tabular MLP (`EvoEPAttentionNet`)** on `16` scalar features with a hardcoded non-learned softmax formula. | `experiments/evo_alphagenome/evo_pairformer.py:608-743,935-956`; `forensic_audit_verified.json:pilot_b_bugs_and_proxy.zero_alphagenome_imports` & `benchmark_2b_ablation.feature_counts` |
| **6** | Step 2B: Within-locus 2D GECKO 2 beats 447-mammal `phyloP447way` (`0.688` vs `0.548` AUROC at `≥50 kb`) | **CONFOUNDED** *(genomic distance)* | Raw monotonic **`-log_dist` ALONE achieves within-locus AUROC `0.6975` (`≥50 kb`) / `0.6855` (`≥100 kb`)**, beating every 2D feature (`intervening_insul_drop = 0.6880` has `wl_rho(dist) = +0.5076`; `co_synteny = 0.6257` has `wl_rho(dist) = -0.5104`). After distance residualization (`≥50 kb`), `intervening_insul_drop` drops to `0.5760` (per-locus OLS) / `0.5436` (equal-locus median slope), matching `phyloP447way_max` (`0.5677` / `0.5531`). | `forensic_audit_verified.json:benchmark_2b_ablation.{distal_ge_50kb,ultra_distal_ge_100kb}.univariate_distance_confounding` |
| **7** | Step 2B: Length-invariant 2D Evo-Attention lifts distal AUPRC `+35.0%` (`≥50 kb`) & `+53.2%` (`≥100 kb`, $p < 0.002$) over 5-assay epigenomics | **FALSE / CONFOUNDED** *(raw `co_synteny` leak)* | `evo_pairformer.py:939-946` leaks **raw `co_synteny` (`rho = +0.4788` vs locus base rate)** and **raw `intervening_insul_drop` (`rho = -0.6176`)**. Replacing raw cols (`EvoAG_STRICT_NORM`) collapses pooled AUPRC `0.3397 → 0.2439` (`≥50 kb`, cluster `p = 0.738` vs `Epi_PhyloP447`) and `0.2526 → 0.1745` (`≥100 kb`, `p = 0.502`). Adding ONLY raw `co_synteny` (`Epi_RawCS_Only`) reproduces `0.3465` / `0.2498` while *hurting* within-locus AUPRC (`0.5581 → 0.5231`, `p = 0.994`). | `experiments/evo_alphagenome/evo_pairformer.py:937-956`; `forensic_audit_verified.json:benchmark_2b_ablation.{cross_locus_confounding,distal_ge_50kb,ultra_distal_ge_100kb}` |
| **8** | Step 2C: `+25.3%` (`≥50 kb`) to `+31.9%` (`≥100 kb`) zero-shot lift on unseen cell types (`Train K562 → HCT116 / WTC11`) | **FALSE / LEAKED** | Test split contains **`K562`** (`37.78%` rows, `46.67%` `≥50 kb` pos, `46.88%` `≥100 kb` pos), **`20/24` shared loci (`89.38%` rows)**, **`0` distal positives in `WTC11`** (`66.18%` in `ADGRE2_chr19`), `0` `GM12878`/`Jurkat` rows. On `K562`, `EvoAG_REPORTED` loses (`0.2946` vs `0.4109`); `EvoAG_STRICT_NORM` loses to `Epi_PhyloP447` on both all (`0.4164` vs `0.4464`) and unseen `HCT116+WTC11` (`0.5093` vs `0.5246`). At `≥100 kb`, **within-locus AUROC collapsed `0.8120 → 0.7407`**. | `experiments/evo_alphagenome/evo_pairformer.py:1070-1128`; `forensic_audit_verified.json:benchmark_2c_leakage` |
| **9** | Step 2A: Honest limit — pure 10-spp synteny works on developmental GRBs (`0.70–0.95`) but fails on `chr19`/housekeeping (`0.24–0.30`) | **VERIFIED** *(overall model failed: `0.4360`)* | Confirmed verbatim from `step2_evo_pairformer_results.json`: `EvoPairFormer_2D_GECKO2` scored `auroc_overall = 0.4593`, `auroc_dist_matched = 0.4360`, `within_locus_dm_auroc = 0.4584` (worse than random `0.50` and below `Seq_1D_Transformer` `0.5045`). | `forensic_audit_verified.json:benchmark_2b_ablation.benchmark_2a_heldout_tad_from_step2_json` |
| **10** | Step 3: `74.5%` (`79/106`) of distal causal enhancers are "1D-blind" (`phyloP447way ≤ 0.50`) | **OVERCLAIMED** *(mean-dilution artifact)* | `79/106 (74.53%)` uses `phyloP447way_mean` averaged over ~`842 bp` (`median = 680.5 bp`, `max = 2,520 bp`). Under base-level peak conservation (`phyloP447way_max > 2.0`), **`94.34%` (`100/106`) of ALL distal causal enhancers** (`median max = 5.9511`) and **`92.41%` (`73/79`) of the 79 "1D-blind" enhancers** (`70.89%`, `56/79` have `max ≥ 4.0`) are strongly conserved! | `experiments/evo_alphagenome/dark_enhancer_discovery.py:207`; `forensic_audit_verified.json:step3_dark_enhancers.{phylop447_dilution,enhancer_widths_bp}` |
| **11** | Step 3: 2D co-synteny rescues 1D-blind enhancers at `OR = 7.40×` ($p = 4.27 \times 10^{-16}$) | **CONFOUNDED** *(real modest kernel `OR_MH = 4.43×`)* | Exact pooled Fisher `OR = 7.3951` (`p = 4.274e-16`), but `low1d_low2d` is `67.53%` (`805/1,192`; `802` in 4 tiling loci) `chr19+chrX` and `3.62×` farther (`367.6 kb` BG neg vs `101.6 kb` DARK pos). Locus-stratified Mantel-Haenszel (`16` strata) reduces OR to **`4.4341` (`p = 0.001026`)**, and `(locus × 50 kb)` MH stays significant (`p = 0.001467`, `10` strata), while within-locus `co_synteny` AUROC (`0.6482`) still trails `-log_dist` (`0.7076`). | `forensic_audit_verified.json:step3_dark_enhancers.{contingency_and_confounding,mantel_haenszel,within_locus_dark_auroc}` |
| **12** | Step 3: Autonomous recovery of 45 GWAS Dark Enhancers (`rs10949790`, `rs75582195`, `rs1370926`, `rs116026278`) | **CONFOUNDED / MISLEADING** *(programmatic, but saturated)* | The 4 named hits are programmatically extracted from real UCSC data (`dark_enhancer_discovery.py:62-186`). However, **`26/45` (`57.78%`) have `phyloP447way_max ≥ 2.0`**, **`98.15%` (`372/379`) of all dELS in `IRX3_FTO_GRB`** (`98.01%` distal) and **`97.69%` (`169/173`) in `PAX6_SIMO_GRB`** saturate at `co_synteny == 1.0`, and `EH38E2236659` (`"Serum levels of protein RPN1"`) was mis-assigned to **`GATA2`**. | `experiments/evo_alphagenome/dark_enhancer_discovery.py:95-164`; `forensic_audit_verified.json:step3_dark_enhancers.{region_saturation,rpn1_gata2_misassignment,named_gwas_dark_enhancers}` |
| **13** | Pilot B: *EPHA4* F-Syndrome 2.03 Mb inversion (`0–1 bp` err, `9.8×` / `13.60×` WNT6 neo-TAD surge, `-35.1%` / `-58%` EPHA4 loss) | **SYNTHETIC-PROXY** | Clean zero-noise `ref` slice (`ref[:bp1] + rc(ref[bp1:bp2]) + ref[bp2:]`). Contact map is an analytical formula `ref = co_synteny*(d+1)^-0.75` vs `alt = 0.85*(d+1)^-0.75`—exact analytical verification reproduces published `0.0033 → 0.0324` (`9.85×`) and `0.0096 → 0.0040` (`-57.9%`) with **zero AlphaGenome and zero patient Hi-C**. Also cannot fit in AlphaGenome's 1.048 Mb window (`3.74 Mb` `1,826×1,826` toy matrix). | `experiments/evo_alphagenome/run_breakthrough_study.py:691-738`; `forensic_audit_verified.json:pilot_b_bugs_and_proxy.toy_powerlaw_verification` |
| **14** | Pilot B: `compare_and_chain` + `CoordinateWarper` production-ready for clinical SVs | **FALSE / BUGGY** | Live `gecko_py` proves: (1) Bug #1 (`extend.rs:2750,2779,2811`) drops **152/512 (`29.69%`) bins** and misses the 2nd breakpoint on Colab Cell 14's own `450 kb` *EPHA4* inversion whenever `min(len(A), len(C)) > len(B)/2`; (2) Bug #2 (`synteny.rs:838-846`) misclassifies `A+B+B+C` tandem dup as **`intra_chrom_translocation`** (`0` `tandem_duplication` events); (3) **`6` endogenous false-positive `tandem_duplication` events** emitted on clean Study 3 `hg38` DNA; (4) single-`t_seq` warper drops translocation partner arms (`synteny.rs:1160`) and unswaps inverted `+`/`-` tracks (`synteny.rs:1178-1213`). | `crates/gecko-core/src/{extend.rs,synteny.rs}`; `forensic_audit_verified.json:pilot_b_bugs_and_proxy.{live_bug1_colab_450kb_inversion,live_bug1_theorem_tests_1a_1b_1c,live_bug2_tandem_duplication,endogenous_false_positive_duplications}` |
| **15** | Colab T4 receipts (`0.00e+00` parity, `120.14s → 19.76s`, `19.8 ms`, `10.92 ms/step`, LOLO `0.5949 → 0.6068`) & `~1.5 h` H100 whole-genome estimate | **UNVERIFIABLE IN REPO / FALSE EXTRAPOLATION** | Committed `notebooks/evo_alphagenome_colab_t4.ipynb` has **`17/17` cells with `execution_count: null` and `outputs: []`**; `RUN_LOCAL_ALPHAGENOME_PYTORCH = False` and Pillar 3 skips without `ALPHAGENOME_API_KEY`. Whole-genome `"~1.5 h on 1× H100"` extrapolates from **`1.79–6.42 Mb`** Ensembl Compara slices (`0.06%–0.21%` of 3 Gb genomes, ~`500–1,000×` extrapolation error). LOLO `+0.0119` runs on `N=2` training loci/fold (3 multi-TAD loci in `FAST_MODE`). | `notebooks/evo_alphagenome_colab_t4.ipynb`; `forensic_audit_verified.json:colab_receipts_check` & `step1_scaling_audit.compara_slice_sizes_mb` |

---

## 3. Cross-Document Contradictions & Code-vs-Narrative Discrepancies (All 10)

| # | Discrepancy | Claimed in Narrative / Pitch Docs | Verified Code / Data Reality |
| :-: | :--- | :--- | :--- |
| **1** | **GPU Execution Status** | `evo_alphagenome_breakthrough_report.md:199`, `alphagenome_pitch_one_pager.md:71`, `alphagenome_pitch_deck.html:472` state *"CPU-only VM today... native nvcc PTX execution awaits a GPU node."* | `scratch/alphagenome_pitch_one_pager_gdoc.md:86` & `ORIGINAL_REQUEST.md:29-33` claim measured Colab T4 CUDA receipts (`19.76 s`, `19.8 ms`), yet `notebooks/evo_alphagenome_colab_t4.ipynb` has **`17/17` empty outputs** (`colab_receipts_check.cells_with_empty_outputs = 17`). Local pitch files were never synced with GDoc/Slides. |
| **2** | **2D Tensor Channel Count (`6` vs `5`)** | Pitch docs uniformly claim **`float32[512, 512, 6]`** including `pair_species_support`. | `experiments/evo_alphagenome/evo_alphagenome_bridge.py:60-66,88-97` stacks **5** `float32` channels (`bridge_pair_2d_channel_count = 5`); `pair_species_support` is a separate `uint16` array. |
| **3** | **Rebased Git Commit Hashes** | `evo_alphagenome_breakthrough_report.md:9,31,206-208` cites `c45f9b0` and `dd72fc6`. | `git log` shows those commits do not exist; repository HEAD is `4ad4909` (commits `070b5de`, `fd2be8e`, `e4c9a1f`, `4ad4909`; `provenance.git_head_sha = "4ad4909"`). |
| **4** | **EPHA4 Surge & Breakpoint Error Drift** | Local docs claim `1 bp` error, **`9.8×` WNT6 surge**, **`-58%` EPHA4 loss**; GDoc/Slides claim `0 bp` error, **`13.60×`**, **`-35.1%`**; CPU dryrun got **`16.77×`**, **`-48.1%`**. | Formula is `0.85*(d_alt+1)^-0.75 / (co_synteny*(d_ref+1)^-0.75)` (`toy_powerlaw_verification.wnt6_enh_surge_analytical = 9.85`): changing species panel (10 vs 32 spp) shifts `co_synteny` in the denominator, changing the "clinical surge" arbitrarily. |
| **5** | **`16`-Feature Tabular MLP Called `"Evo-AlphaGenome"`** | Report & deck label the Benchmark 2B/2C winner **`Evo-AlphaGenome`** (`report.md:21,108`, `deck.html:718`). | `evo_pairformer.py:675-698,955` trains a **24-unit 2-layer tabular MLP** (`EvoEPAttentionNet`) on **`16` scalar columns** (`1` `log_dist` + `5` ENCODE RPM + `4` UCSC 1D + `6` GECKO scalars; `benchmark_2b_ablation.feature_counts.EvoAG_REPORTED = 16`). `0` AlphaGenome weights/APIs invoked. |
| **6** | **Claimed "Zero Cross-Locus Leak" vs Raw Columns** | `evo_pairformer.py:937-938` comments *"ZERO locus-window-length leak and ZERO cross-locus baseline leak!"* | Lines `944-945` put **raw `intervening_insul_drop`** (`rho = -0.6176`) and **raw `co_synteny`** (`rho = +0.4788`) directly into `evo_2d_attn_cols` (`contains_raw_co_synteny_in_reported = true`). |
| **7** | **Omitted Study 1 Negative Results** | `report.md:185` highlights `same_chrom_linked` AUROC `0.594` ($p < 10^{-300}$). | `evo_alphagenome_results.json` contains **failed `mcarthur_boundary_insulation`** (`boundary_z_mean = +0.0403 > interior_z_mean = -0.0105`, wrong sign, `mann_whitney_p = 0.8758`) and **inverted `distance_stability`** (`auroc_dist_matched = 0.4728`, `p = 1.0`) (`step1_scaling_audit.omitted_study1_negative_results`). |
| **8** | **Omitted Step 1 `N=5` Superiority & Pooled Failures** | Narrative claims *"Monotonic Phylogenetic Scaling (`N = 5 → 32`)"* citing `0.541 (N=10) → 0.730 (N=32)`. | `N=5` (`bp_sep wl = 0.5980`, `co_synteny wl = 0.6244`, `co_synteny pooled = 0.8101`) beat `N=10` (`0.5405`, `0.5449`, `0.4797`), and at `N=32` pooled `same_chrom_linked` is `0.4724` and `min_insul` is `0.3952` (`scaling_curve_non_monotonicity`). |
| **9** | **`SOX9` Zero-Fragment Reporting Bug** | `evo_alphagenome_results.json:329-345` reports `SOX9_DESERT_GRB` `mean_co_synteny_100_500kb = 0.7871` alongside `n_frags = 0` and empty `species_summary = {}`. | `run_breakthrough_study.py:126-136` only aggregated `n_frags` for 6 spotlight loci, omitting `SOX9_DESERT_GRB`. |
| **10** | **`RPN1` Protein pQTL Mis-Assigned to `GATA2`** | Step 3 claims autonomous recovery of causal dark GWAS enhancers linked to target disease genes. | `step3_dark_enhancers.json:978-998` assigns `EH38E2236659` (`"Serum levels of protein RPN1"`, `rs2811487`/`rs9841161`) to **`GATA2`** solely because both share `co_synteny = 1.0` (`step3_dark_enhancers.rpn1_gata2_misassignment`). |

---

## 4. Deep Technical Breakdown (All 6 Forensic Pillars)

### 4.1 Pillar 1 — Benchmark 2B: Cross-Locus Base-Rate Confounding & Distance Confounding

In `crispr_expanded_36loci_scored.parquet` (`2,572 × 58`, `30` loci, `15` chromosomes), the distal `≥50 kb` cohort (`n = 2,290`, `106` positives) pools massive low-hit-rate tiling screens on gene-dense/rapidly rearranging `chr19`/`chrX` with tiny targeted autosomal screens:
- **Extreme base-rate heterogeneity:** Across the `30` loci, `Spearman(n_pairs, base_rate) = -0.9204` (`p = 6.11e-13`; `benchmark_2b_ablation.cross_locus_confounding.spearman_n_pairs_vs_base_rate`).
- **Four dense `chr19`/`chrX` tiling loci** (`CRISPR_DHPS_chr19`, `CRISPR_CCDC22_chrX`, `CRISPR_ADGRE2_chr19`, `CRISPR_DAZAP1_chr19`) contribute **`1,349 / 2,290 (58.91%)`** of distal pairs with only `10` positives (`0.74%` base rate; including the 5th tiny `chrX` locus `CRISPR_MSN_chrX`, all `chr19+chrX` = **`1,353 / 2,290 = 59.08%`**, `13` positives, `0.96%` base rate — *Reconciliation D4*). Meanwhile `5` targeted loci (`CRISPR_FAM3C_chr7`, `CRISPR_GALM_chr2`, `CRISPR_KITLG_chr12`, `CRISPR_LSM3_chr3`, `CRISPR_MSN_chrX`) have **exact zero variance** (`std(co_synteny) == 0.0`).
- **Direct cross-locus leak:** Raw `co_synteny` correlates `+0.4788` (`p = 0.00743`) and raw `intervening_insul_drop` correlates `-0.6176` (`p = 0.000277`) with locus base rate.

#### Table 4.1A — Complete 8-Model Controlled Ablation (`GroupKFold(5)` by `chrom`, `seed=42`, `B=500`)
*(Source: `forensic_audit_verified.json:benchmark_2b_ablation.{distal_ge_50kb,ultra_distal_ge_100kb}`)*

| Regime | Model | Pooled AUPRC | Pooled AUROC | Within-Locus AUPRC | Within-Locus AUROC | i.i.d. $p$ vs `Epi_PhyloP447` (Pool AP) | Locus-Cluster $p$ vs `Epi_PhyloP447` (Pool AP / WL AP) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| **`≥50 kb`** (`n=2,290`, `106` pos, `29` WL loci) | `Epi_Dist` | `0.2520` | `0.8356` | `0.5488` | `0.8176` | — | — |
| | `Epi_PhyloP447` | `0.2663` | `0.8316` | `0.5581` | `0.8260` | — | — |
| | `EvoAG_REPORTED` *(leaks raw CS & insul)* | **`0.3397`** | `0.8748` | `0.5622` | `0.8200` | `0.0000` | `0.0280` / `0.3900` *(WL NS!)* |
| | `Epi_RawCS_Only` *(zero Evo-Attn)* | **`0.3465`** | `0.8495` | **`0.5231`** *(hurts!)* | **`0.7980`** *(hurts!)* | `0.0000` | `0.0480` / **`0.9940`** *(hurts WL!)* |
| | `Epi_NoRawCS` *(4 length-inv attn cols)* | **`0.2628`** | `0.8419` | `0.5331` | `0.8120` | `0.6340` | `0.5880` / `0.9820` |
| | **`EvoAG_STRICT_NORM`** *(within-locus z)* | **`0.2439`** | `0.8531` | **`0.5783`** | **`0.8388`** | `0.8620` | **`0.7380`** / `0.2200` *(NS)* |
| | `PureDNA_2D_REPORTED` → **`STRICT_NORM`** | `0.2674` → **`0.2148`** | `0.8276` → `0.8063` | `0.4472` → `0.4404` | `0.7154` → `0.7077` | — | Loses to `Epi_Dist` (`0.2520`) |
| **`≥100 kb`** (`n=1,996`, `67` pos, `25` WL loci) | `Epi_Dist` | `0.1649` | `0.7966` | `0.4983` | `0.7818` | — | — |
| | `Epi_PhyloP447` | `0.1746` | `0.7936` | `0.5172` | `0.7975` | — | — |
| | `EvoAG_REPORTED` *(leaks raw CS & insul)* | **`0.2526`** | `0.8422` | `0.5172` | **`0.7750`** *(drops!)* | `0.0000` | `0.0020` / `0.4920` *(WL NS!)* |
| | `Epi_RawCS_Only` *(zero Evo-Attn)* | **`0.2498`** | `0.8145` | `0.5003` | `0.7567` | `0.0000` | `0.0080` / `0.9480` |
| | `Epi_NoRawCS` *(4 length-inv attn cols)* | **`0.1914`** | `0.8095` | `0.4880` | `0.7697` | `0.1520` | `0.1480` / `0.9780` |
| | **`EvoAG_STRICT_NORM`** *(within-locus z)* | **`0.1745`** | `0.8270` | **`0.5290`** | `0.7879` | `0.4940` | **`0.5020`** / `0.3700` *(NS)* |
| | `PureDNA_2D_REPORTED` → **`STRICT_NORM`** | `0.2194` → **`0.1581`** | `0.7902` → `0.7582` | `0.4508` → `0.4383` | `0.7120` → `0.7110` | — | Loses to `Epi_Dist` (`0.1649`) |

**Univariate Distance Confounding (`Reconciliations D3 & D7`):**
- Raw monotonic **`-log_dist`** alone scores within-locus AUROC **`0.6975`** (`≥50 kb`, `29` loci) and **`0.6855`** (`≥100 kb`, `25` loci), with exact within-locus `Spearman(-log_dist, abs_dist) = -1.0000`, beating EVERY 2D feature (`intervening_insul_drop`: `0.6880` / `0.6703`; `evo_joint_enrich`: `0.6795` / `0.6509`; `co_synteny`: `0.6257` / `0.6094`). *(Note Reconciliation D3: the lower `0.6723` / `0.5759` printed in `step2_evo_pairformer_results.json` is the trained 2-layer `Distance_Only` MLP, whose nonlinear CV fit degrades monotonic distance ranking!)*
- Within loci (`≥50 kb`), `intervening_insul_drop` correlates `+0.5076` with `abs_dist` (because taking `min()` over a wider interval monotonically grows with span) and `co_synteny` correlates `-0.5104`. After residualizing `log_dist` (`Reconciliation D7`), `≥50 kb` within-locus AUROCs collapse under both **per-locus OLS** and **equal-locus median slope** (our primary common-slope estimator with zero-variance & collinearity guards):
  - `intervening_insul_drop`: `0.6880 → 0.5760` (per-locus OLS) / `0.5436` (equal-locus median slope) — tied with `phyloP447way_max` (`0.5677` / `0.5531`) and `phastCons100way_mean` (`0.5790` / `0.5452`).
  - `co_synteny`: `0.6257 → 0.5444` (per-locus OLS) / `0.4796` (equal-locus median slope).
  - `evo_joint_enrich`: `0.6795 → 0.5240` (per-locus OLS) / `0.4928` (equal-locus median slope).
  - By contrast, **`evo_ring_z_cs`** at `≥100 kb` (`wl_rho(dist) = +0.0181`) retains **`0.6107` raw / `0.6335` per-locus OLS / `0.5972` equal-locus median slope** (residual `Spearman(resid, -log_dist) = -0.0231`, completely free of distance leakage) — a genuine but modest distance-independent ultra-distal boundary signal (`benchmark_2b_ablation.ultra_distal_ge_100kb.univariate_distance_confounding.evo_ring_z_cs`).
- **Methodological disclosure — why unguarded pair-weighted FE (`0.6764`) was an artifact:** Under pair-weighted fixed-effects common-slope OLS, the four dense `chr19`/`chrX` tiling loci contribute **`49.51%`** of total within-locus `log_dist` $S_{xx}$ at `≥100 kb` (`50.19%` at `≥50 kb`) with an *opposite* slope (`+0.6312` vs `-0.2157` on the 26 non-tiling loci), pulling $\beta_{\text{FE}}$ to `+0.2036` and **injecting `+0.1911` residual `Spearman(resid, -log_dist)`** (`+0.2227` at `≥50 kb`) back into autosomal loci — artificially inflating `evo_ring_z_cs` to `0.6764` while simultaneously collapsing zero-variance `CRISPR_CITED2_chr6` on `phastCons100way_max` from `0.5000` (guarded equal-locus median slope) down to `0.0000` (`zero_var_locus_guard_check_CRISPR_CITED2_chr6`). Equal-locus median-slope residualization eliminates both artifacts cleanly.

---

### 4.2 Pillar 2 — Benchmark 2C: `K562` Contamination, Locus Overlap & Hidden Within-Locus Collapse

*(Source: `forensic_audit_verified.json:benchmark_2c_leakage`)*

1. **Test set cell-type contamination:** `step2_evo_pairformer_results.json:685-689` explicitly records `"heldout_cell_types": ["HCT116", "K562", "WTC11"]`—yet narratives called it *"Train K562 → Test Held-Out HCT116 / WTC11"*. Exact `split × cell_type` counts:
   - **All pairs (`659` pairs, `68` pos):** `K562 = 249 (37.78%, 38 pos = 55.88%)`, `HCT116 = 194 (28 pos)`, `WTC11 = 216 (2 pos)`, `GM12878 = 0`, `Jurkat = 0`.
   - **`≥50 kb` (`608` pairs, `45` pos):** `K562 = 223 (36.68%, 21 pos = 46.67%)`, `HCT116 = 181 (24 pos = 53.33%)`, **`WTC11 = 204 (0 pos!)`**, of which **`135/204 (66.18%)`** sit in low-synteny `CRISPR_ADGRE2_chr19`.
   - **`≥100 kb` (`526` pairs, `32` pos):** `K562 = 197 (37.45%, 15 pos = 46.88%)`, `HCT116 = 142 (17 pos)`, **`WTC11 = 187 (0 pos!)`**.
2. **Severe genomic overlap with `training_K562` (`1,913` pairs, `122` pos):** **`20 / 24` test loci (`589/659 = 89.38%` of rows)**, **`13 / 15` test chromosomes (`98.48%` of rows)**, and **`42 / 67` test genes** appear in training (`0` exact enhancer-interval duplicates).
3. **Model collapse on `K562`, strict-norm unseen cell types, and omitted `≥100 kb` within-locus metrics:**
   - At `≥50 kb`: `EvoAG_REPORTED` scores `all_ap = 0.5097` (driven by `HCT116+WTC11 = 0.6727`, where `WTC11` `chr19` negatives separate from `HCT116` autosomal positives via raw `co_synteny`), while on the **`K562` subset it degrades from `0.4109` (`Epi_Dist`) to `0.2946` (`-28.3%`)**. Removing the two raw columns (`EvoAG_STRICT_NORM`) drops `all_ap` from `0.5097 → 0.4164` (below `Epi_PhyloP447 = 0.4464`) and `HCT116+WTC11` from `0.6727 → 0.5093` (below `Epi_PhyloP447 = 0.5246`).
   - At `≥100 kb`: `EvoAG_REPORTED` suffered a major **within-locus regression omitted from the report table**: `wl_auprc` dropped **`0.5755 → 0.4932`** and `wl_auroc` dropped **`0.8120 → 0.7407`** vs `Epi_Dist` (`benchmark_2c_leakage.ultra_distal_ge_100kb.models`).

---

### 4.3 Pillar 3 — Step 3: "Dark Human Enhancers" Dilution, Stratified MH OR & Region Saturation

*(Source: `forensic_audit_verified.json:step3_dark_enhancers`)*

1. **Mean-vs-max dilution (`Reconciliations D1 & D2`):** `fetch_breakthrough_data.py:395-398` computes base-resolution `mean`, `p90`, and `max` across each enhancer interval, but `dark_enhancer_discovery.py:207` thresholds ONLY on `phyloP447way_mean <= 0.50`. Enhancer widths across the 4 subsets are:
   - `ucsc_920_unique` (`n = 920`): mean `848.08 bp`, median `520.5 bp`, max `3,140 bp`
   - `d50_all_2290` (`n = 2,290`): mean `706.70 bp`, median `520.0 bp`, max `3,140 bp`
   - `pos50_106` (`n = 106` distal positives): mean `842.11 bp`, median `680.5 bp`, max `2,520 bp`
   - `dark_pos50_79` (`n = 79` "1D-blind" distal positives): mean `920.22 bp`, median `811.0 bp`, max `2,520 bp`.
   Averaging over ~`850 bp` washes out 15–30 bp TFBS motifs: **`100 / 106 (94.34%)` of all distal causal enhancers** (`median max = 5.9511`, vs `median mean = 0.1037`; `phyloP100way_max > 2.0 = 99/106 = 93.40%`), **`73 / 79 (92.41%)` of the 79 "1D-blind" enhancers** (`56 / 79 = 70.89%` with `max ≥ 4.0`), and **`26 / 45 (57.78%)` of the 45 GWAS dark candidates** actually harbor strongly conserved peaks (`max > 2.0`). (Note also `86.03%` of distal CRISPRi negatives have `max > 2.0`, because negatives are also open-chromatin candidate enhancers.)
2. **Confounding vs. genuine residual Mantel-Haenszel rescue:** Inside `phyloP447way_mean <= 0.50` (`n = 1,791`), the pooled table `[[61, 538], [18, 1174]]` (`10.18%` vs `1.51%`) yields Fisher `OR = 7.3951` (`p = 4.274e-16`). Yet `low1d_low2d` is **`67.53%`** (`805/1,192`; `802/1,192 = 67.28%` in the 4 tiling loci) `chr19+chrX` vs `31.72%` (`190/599`) in `low1d_high2d`, and `BG neg` median distance is `367.6 kb` vs `101.6 kb` for `DARK pos` (`3.62×` closer!).
   - Excluding `chr19+chrX` drops Fisher `OR` to `4.8497` (`p = 1.787e-8`).
   - **Stratifying by locus** (Cochran-Mantel-Haenszel, `16` informative strata) yields **`OR_MH = 4.4341`** (`z = 3.2832`, **`p = 0.001026`**).
   - **Stratifying by 50 kb distance bin** (`14` strata) yields `OR_MH = 5.7948` (`p = 2.035e-8`).
   - **Stratifying jointly by `(locus × 50 kb bin)`** (`10` strata) stays significant (`z = 3.1810`, **`p = 0.001467`**).
   - Inside DARK (`25` loci), within-locus `co_synteny` AUROC drops from `0.7499` pooled to `0.6482`, trailing `-log_dist` (`0.7076`).
3. **Region-wide `co_synteny == 1.0` saturation & target mis-assignment (`Reconciliation D5`):**
   - `IRX3_FTO_GRB` (anchor `IRX3`): **`372 / 379 (98.15%)`** of all dELS (`378/379 = 99.74% >= 0.78`) and **`344 / 351 (98.01%)`** of distal `≥50 kb` dELS (`350/351 = 99.72% >= 0.78`) have `co_synteny == 1.0`.
   - `PAX6_SIMO_GRB` (anchor `PAX6`): **`169 / 173 (97.69%)`** of all dELS (`98.84% >= 0.78`) and **`121 / 125 (96.80%)`** of distal `≥50 kb` dELS (`98.40% >= 0.78`) have `co_synteny == 1.0`.
   - Consequently, `dark_enhancer_discovery.py:95-137` performed zero within-TAD enhancer prioritization—blindly assigning every GWAS SNP in the 1 Mb block to the pre-specified anchor gene, including **`EH38E2236659` (`"Serum levels of protein RPN1"`, `co_synteny = 1.0`) mis-assigned to `GATA2`**!

---

### 4.4 Pillar 4 — Step 1: 32-Species Gap Interpolation, Non-Monotonic TAD Scaling & 1,000× H100 Extrapolation

*(Source: `forensic_audit_verified.json:step1_scaling_audit`)*

1. **Live `gecko_py` Sauropsida (320 Mya) verification:** Running `gecko_py.PreparedReference.from_species_fastas` with exact `zoonomia_scale_builder.py:594-617` parameters (`w12s18, T=1, max_gap_x=250_000, max_gap_y=400_000`) proves the `4.14×` headline is an apples-to-oranges artifact of `250 kb` gap-chaining interpolation (`synteny.rs:1025-1056`):
   - `SHH_ZRS_GRB` (`4` spp): `1D_direct = 0.1305`, **`1D_synteny_cov = 0.7801`**, `2D_cs = 0.6923`
   - `PAX6_SIMO_GRB` (`4` spp): `1D_direct = 0.2007`, **`1D_synteny_cov = 0.9912`**, `2D_cs = 0.9877`
   - `IRX3_FTO_GRB` (`4` spp): `1D_direct = 0.2793`, **`1D_synteny_cov = 0.9941`**, `2D_cs = 0.9918`
   - `EPHA4_LIMB_TAD` (`4` spp): `1D_direct = 0.1117`, **`1D_synteny_cov = 0.4607`**, `2D_cs = 0.3155`
   - **GRB-4 mean:** `1D_direct = 0.1806`, **`1D_synteny_cov = 0.8065`**, **`2D_cs = 0.7468`** (`2D/1D_direct = 4.14×`, while **`1D_synteny_cov / 2D_cs = 1.0799`**!).
   - `OR5_CLUSTER_CTRL` (`2/4` spp present: `chicken`, `anole_lizard`): `1D_direct = 0.0518`, `1D_synteny_cov = 0.0176`, `2D_cs = 0.0000`.
2. **Non-monotonic TAD scaling (`n = 5` multi-TAD loci, `9,265` grid pairs):**
   - `N=5`: `bp_sep wl = 0.5980`, `co_synteny wl = 0.6244`, `co_synteny pooled = 0.8101`, `min_insul pooled = 0.7641`
   - `N=10`: `bp_sep wl = 0.5405`, `co_synteny wl = 0.5449`, `co_synteny pooled = 0.4797`, `min_insul pooled = 0.4286`
   - `N=20`: `bp_sep wl = 0.6906`, `co_synteny wl = 0.6056`, `co_synteny pooled = 0.5403`, `min_insul pooled = 0.3694`
   - `N=32`: `bp_sep wl = 0.7302`, `co_synteny wl = 0.6660`, `co_synteny pooled = 0.5245`, `same_chrom_linked pooled = 0.4724`, `min_insul pooled = 0.3952`.
   - Per-locus 10-spp cache check reveals `EPHA4_LIMB_TAD` supplies **`4,797 / 9,265 (51.78%)`** of pairs and is strongly **anti-correlated** with Dixon hESC TADs (`co_synteny = 0.3564`, `same_chrom_linked = 0.2790`, `min_insul = 0.2674`, `bp_sep = 0.4584`), and `SHH_ZRS_GRB` (`793` pairs) also scores `co_synteny = 0.2925` (`MYC`, `OR5`, `PAX6` had `1` TAD and were excluded).
   - Omitted Study 1 negative results: `mcarthur_boundary_insulation` (`2,921` boundary vs `11,158` interior bins) had `boundary_z_mean = +0.0403` vs `interior_z_mean = -0.0105` (`p = 0.8758`), and `distance_stability` scored `0.4728` (`p = 1.0`).
3. **~500–1,000× H100 whole-genome extrapolation error:** Across all 8 `loci_32spp/*/metadata_32spp.json` files (`831.7 Mb` grand total across 28–32 spp), mean Ensembl Compara pre-sliced reference size per species is **`1.79–6.42 Mb`** (overall mean `3.33 Mb`, i.e., **`0.06%–0.21%`** of a `3,000 Mb` vertebrate genome!). Extrapolating `~14 s/tile` from aligning against `~3 Mb` Compara slices to 3,000 tiles against 32–240 full `3 Gb` genomes ignores a `~1,000×` search-space factor.

---

### 4.5 Pillar 5 — Pilot B: Synthetic Power-Law Proxy, Core Rust Bugs & Empty Colab Notebook

*(Source: `forensic_audit_verified.json:pilot_b_bugs_and_proxy` & `colab_receipts_check`)*

1. **Exact analytical verification of the toy power-law proxy:** Using `tensor_cache_10spp/EPHA4_LIMB_TAD.npz` (`1,826 × 1,826`, `3.74 Mb`—3.6× larger than AlphaGenome's `1,048,576 bp` window!), `ref = co_synteny * (|i-j|+1)^(-0.75)` and `alt = 0.85 * (|i-j|+1)^(-0.75)` reproduce published Study 3 JSON numbers identically: `WNT6–Enh` `0.0033 → 0.0324` (`9.85×` analytical vs `0.0033 → 0.0324` JSON) and `EPHA4–Enh` `0.0096 → 0.0040` (`-57.9%` analytical vs `0.0096 → 0.0040` JSON).
2. **Live `gecko_py.compare_and_chain` Bug #1 — Drop-to-Zero Balanced-Inversion Right-Flank Deletion (`crates/gecko-core/src/extend.rs:2750,2779,2811`):**
   - Exact theorem (`min(len(A), len(C)) > len(B) / 2` under `+4/-4` scoring without an X-drop cap) verified live on Colab Cell 14's exact `1,048,576 bp` `.upper()` *EPHA4* window (`len(B) = 450,000`, `len(B)/2 = 225,000`):
     - **`Test 1A`** (`len(A)=398,576 > 225k`, `len(C)=200,000 < 225k`): `right_flank_C_survived = true`, `3` primary blocks, `0/512` unmapped bins, `2` inversion events.
     - **`Test 1B` (EXACT Colab Cell 14 `inv=[280k..730k]`)** (`len(A)=280,000 > 225k`, `len(C)=318,576 > 225k`): **`right_flank_C_survived = false`**, **`152 / 512 (29.69%)` bins unmapped**, **`n_inversion_events = 1`** (2nd breakpoint at `730,000` completely missed!), replaced by two tiny `4 kb` reverse repeat hits (`887770..891805`, `1008121..1012155`) plus spurious `intra_chrom_translocation`, `collinear_gap`, and `tandem_duplication` events!
     - **`Test 1C`** (`len(A)=100,000 < 225k`, `len(C)=498,576 > 225k`): `right_flank_C_survived = true`, `3` primary blocks, `0/512` unmapped bins, `2` inversion events.
3. **Live `gecko_py.compare_and_chain` Bug #2 — Tandem Duplication Misclassification (`crates/gecko-core/src/synteny.rs:318-343,838-846`):**
   - Synthetic `ref = A(50k)+B(20k)+C(50k)` vs `qry = A+B+B+C` (`120 kb` vs `140 kb`): primary blocks `[(0..70000, +), (70000..140000, +)]`, emitted event **`intra_chrom_translocation`** (`delta_t = -20,000`), **`n_tandem_duplication_events = 0`**.
4. **Endogenous repeat false positives (`synteny.rs:885-953`):** Even on clean self-rearranged `hg38` DNA in `evo_alphagenome_results.json`, Study 3 emitted **`6` false-positive `tandem_duplication` calls** (`EPHA4_F_syndrome_inv: 1`, `EPHA4_Brachydactyly_del: 1`, `PAX6_Aniridia_translocation: 4`).
5. **Colab notebook receipts:** `notebooks/evo_alphagenome_colab_t4.ipynb` (`97,063 B`, `17` cells) has `17/17` null `execution_count` and `17/17` empty `outputs`, with `RUN_LOCAL_ALPHAGENOME_PYTORCH = False` (`true`) and Pillar 3 skipping by default when `ALPHAGENOME_API_KEY` is absent (`true`).

---

### 4.6 Pillar 6 — Conceptual, Biological & ML-Systems Critique of Pilot A & Pilot B

Even apart from statistical leakage, Pilot A & Pilot B have five deep architectural mismatches with AlphaGenome 1 & 2:
1. **Broken AlphaFold2 Evoformer analogy:** AlphaFold2 MSA co-evolution captures site-specific epistatic couplings between residue pairs; GECKO 2 `co_synteny(i, j)` is a `250 kb`-interpolated Genomic Regulatory Block (GRB) step function with zero site-specific epistasis and zero within-TAD E–P specificity (`98.15%` saturation in `IRX3_FTO_GRB`).
2. **Variant-invariant & cell-state-blind:** A static `hg38` co-synteny lookup gives exact $\Delta Z_{\text{evo}} \equiv \mathbf{0}$ for every SNV/indel, zero cell-state signal for AlphaGenome 2's `2,799` human single-cell conditions, and is undefined on synthetic DNA or novel insertions.
3. **Shift-equivariance breakage & Zoonomia HAL redundancy:** Per-locus `InstanceNorm` (`evo_pairformer.py:307`) breaks AlphaGenome's random shift augmentation and causes tiling seams; moreover, DeepMind already has 447-mammal Zoonomia Progressive Cactus HAL whole-genome alignments, making a static offline 32-species lookup redundant with zero need for a GPU aligner inside training/inference.
4. **Pilot B is not a clinical SV caller:** Ungapped HSPs cannot replace read-level callers (`Sniffles2`/`Manta`/`pbsv`) or gapped diploid assembly callers (`minimap2 + PAV/dipcall`) on noisy reads or >98%-identity NAHR segmental duplications.
5. **Lossy `hg38` 2D contact warping breaks on duplications, translocations, insertions, and `>1 Mb` SVs:** `synteny.rs:1160,1252-1263` averages duplicated copies (destroying *SOX9*/*IHH* copy-specific neo-TADs), drops partner chromosomes on inter-chromosomal translocations (`t_seq` single-chromosome filter), drops novel insertions (`-1`), leaves `+`/`-` stranded 1D tracks unswapped on inverted blocks (`synteny.rs:1178-1213`), and cannot fit `2.03 Mb` F-Syndrome inversions into AlphaGenome's `1.048 Mb` context.

---

## 5. What Genuinely Survives (Clean Empirical Signal Check)

Recomputing strictly **full-`N×N`-matrix-normalized** 2D features directly from `tensor_cache_10spp/*.npz` (verified parity `max |Δ| ≤ 3.11e-7` vs stored columns; zero dependence on the tested CRISPRi pair set!) establishes the exact, honest surviving empirical signal (`forensic_audit_verified.json:clean_signal_check`):

#### Table 5A — Expanded 14-Feature Cross-Locus Base-Rate & Tiling-Separation Leak Audit (`≥50 kb`, `30` Loci, `n = 2,290`)
*(Source: `forensic_audit_verified.json:clean_signal_check.table_1a_cross_locus_leak_check`)*

| Feature | Model Set / Basis | Locus Mean $\rho$ vs Base Rate ($p$) | Pair-Level `TilingSep_AUC` (raw) | Mann-Whitney $p$ | Pair $\rho$ vs Locus Base Rate | Verdict |
| :--- | :--- | ---: | ---: | ---: | ---: | :---: |
| `co_synteny` | `REPORTED` (raw) | **`+0.4788`** (`7.43e-3`) | `0.6709` (`0.3291`) | `2.00e-45` | `+0.1430` | **LEAKED** |
| `intervening_insul_drop` | `REPORTED` (raw) | **`-0.6176`** (`2.77e-4`) | `0.5531` (`0.5531`) | `1.49e-5` | `-0.1124` | **HEAVILY LEAKED** |
| **`evo_joint_enrich`** | `STRICT_NORM` | **`+0.5569`** (`1.39e-3`) | `0.5021` (`0.4979`) | `0.8638` | `+0.0134` | **LEAKED (stronger than raw CS!)** |
| **`evo_row_enrich`** | `STRICT_NORM` | **`+0.4003`** (`0.0284`) | `0.5492` (`0.5492`) | `5.96e-5` | `-0.0631` | **LEAKED** |
| `co_synteny_z` | `STRICT_NORM` (pair-set z) | `+0.3217` (`0.0830`) | `0.5246` (`0.5246`) | `0.0447` | `-0.0561` | Borderline residual leak |
| **`intervening_insul_drop_z`** | `STRICT_NORM` (pair-set z) | `-0.1730` (`0.3605`) | `0.5045` (`0.5045`) | `0.7147` | `-0.0070` | **CLEAN** |
| `evo_ring_z_cs` | `STRICT_NORM` & `FullMat2D` | **`-0.0981`** (`0.6062`) | `0.6047` (`0.6047`) | `1.35e-17` | `-0.2041` | **CLEAN (locus mean)** |
| `evo_loc_z_cs` | `STRICT_NORM` & `FullMat2D` | **`-0.0366`** (`0.8479`) | **`0.7438`** (`0.7438`) | **`2.54e-88`** | **`-0.4602`** | **CLEAN mean / HIGH pair tiling sep** |
| `evo_ring_z_lk` | `FullMat2D_Rich` | **`-0.0154`** (`0.9357`) | `0.5891` (`0.5891`) | `3.75e-13` | `-0.1755` | **CLEAN** |
| `evo_ring_z_bp` | `FullMat2D_Rich` | **`-0.0020`** (`0.9916`) | `0.5806` (`0.4194`) | `3.38e-11` | `+0.1530` | **CLEAN** |
| `evo_ring_z_insul` | `FullMat2D_Rich` | **`-0.1215`** (`0.5226`) | `0.5888` (`0.4112`) | `4.53e-13` | `+0.1504` | **CLEAN** |
| `evo_diag_z_cs` | `FullMat2D_Rich` | **`-0.1453`** (`0.4436`) | **`0.7236`** (`0.7236`) | `2.96e-74` | `-0.3948` | Clean mean / high pair tiling sep |
| `phyloP447way_max` | `PhyloP447_max_p90` | `+0.0938` (`0.6219`) | `0.5069` (`0.5069`) | `0.5720` | `-0.0930` | **CLEAN** |
| `phyloP447way_p90` | `PhyloP447_max_p90` | `-0.0985` (`0.6045`) | `0.5278` (`0.5278`) | `0.0235` | `-0.1126` | **CLEAN** |

**Why `EvoAG_STRICT_NORM` retains a modest Pooled AUROC edge while `FullMat2D_Core` drops it:** Out-of-locus `StratifiedGroupKFold(4)` `LogisticRegression(alpha=2.0)` separating the 4 dense low-base-rate tiling loci from the 26 other loci achieves `TilingSep_AUC = 0.8301` (`REPORTED_6`), **`0.7992` (`STRICT_NORM_6`)**, `0.7829` (`NO_RAW_CS_4`), and `0.7043` (`FullMat2D_Core`, driven by `evo_loc_z_cs_only = 0.7229`) vs **`0.4697` (`evo_ring_z_cs_only`)** and **`0.5097` (`PhyloP447_max_p90`)** at `≥50 kb` (`0.8406 / 0.8409 / 0.8068 / 0.7393` vs `0.5218 / 0.5224` at `≥100 kb`). Because `EvoAG_STRICT_NORM` still retains `evo_joint_enrich` (`ρ = +0.5569, p = 0.00139`), `evo_row_enrich` (`ρ = +0.4003, p = 0.0284`), and `evo_loc_z_cs` (`TilingSep_AUC = 0.7438`), it preserves partial cross-locus tiling separation (`Pooled AUROC = 0.8531 / 0.8270`), whereas `Epi_FullMat2D_Core` (`0.8258 / 0.7883`) strips the leaked enrichment terms cleanly.

#### Table 5B — Clean 15-Chr 5-Fold CV (`B = 2,000` Locus-Cluster Bootstrap, Strictly Full-Matrix Normalized)
*(Source: `forensic_audit_verified.json:clean_signal_check.table_1c_full_matrix_clean_cv_b2000`)*

| Regime | Classifier | Feature Set | Pooled AP | Pooled AUC | WL AP | WL AUC | $\Delta$Pool AP vs `Epi_Dist` (loc-boot $p$) | $\Delta$WL AP vs `Epi_Dist` (loc-boot $p$) |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | :--- | :--- |
| **`≥50 kb`** (`29` WL loci) | `MLP` | `Epi_Dist` | `0.2520` | `0.8356` | `0.5488` | `0.8176` | — | — |
| | `MLP` | `+ PhyloP447_max_p90` | `0.2461` | `0.8367` | `0.5422` | `0.8058` | `-0.0059` (`p=0.6165`) | `-0.0066` (`p=0.6495`) |
| | `MLP` | `+ FullMat2D_Core` | `0.2461` | `0.8258` | `0.5245` | `0.7894` | `-0.0060` (`p=0.7185`) | `-0.0243` (`p=0.9875`) |
| | `MLP` | `+ PhyloP_max_p90 + FullMat2D_Core` | `0.2558` | `0.8355` | `0.5322` | `0.8237` | `+0.0038` (`p=0.4505`) | `-0.0166` (`p=0.8390`) |
| | `MLP` | `+ FullMat2D_Rich` | `0.2924` | `0.8469` | `0.5304` | `0.8175` | `+0.0404` (`p=0.1295`) | `-0.0184` (`p=0.8330`) |
| | `LogReg` | `Epi_Dist` | `0.2644` | `0.8346` | `0.5606` | `0.8297` | — | — |
| | `LogReg` | `+ PhyloP447_max_p90` | `0.2613` | `0.8360` | `0.5572` | `0.8305` | `-0.0032` (`p=0.7950`) | `-0.0034` (`p=0.6625`) |
| | `LogReg` | `+ FullMat2D_Core` | `0.2721` | `0.8427` | `0.5527` | `0.8231` | `+0.0077` (`p=0.3700`) | `-0.0079` (`p=0.8050`) |
| | `LogReg` | `+ PhyloP_max_p90 + FullMat2D_Core` | `0.2667` | `0.8440` | `0.5479` | `0.8374` | `+0.0023` (`p=0.5160`) | `-0.0127` (`p=0.8190`) |
| | `LogReg` | `+ FullMat2D_Rich` | `0.2805` | `0.8371` | `0.5391` | `0.8205` | `+0.0161` (`p=0.2405`) | `-0.0215` (`p=0.8845`) |
| **`≥100 kb`** (`25` WL loci) | `MLP` | `Epi_Dist` | `0.1649` | `0.7966` | `0.4983` | `0.7818` | — | — |
| | `MLP` | `+ PhyloP447_max_p90` | `0.1677` | `0.8016` | `0.5074` | `0.7916` | `+0.0028` (`p=0.3825`) | `+0.0091` (`p=0.2760`) |
| | `MLP` | `+ FullMat2D_Core` | `0.1785` | `0.7883` | `0.4856` | `0.7594` | `+0.0136` (`p=0.2005`) | `-0.0127` (`p=0.8060`) |
| | `MLP` | **`+ PhyloP_max_p90 + FullMat2D_Core`** | `0.1764` | `0.8006` | **`0.5320`** | **`0.8084`** | `+0.0115` (`p=0.1860`) | **`+0.0337`** (`p=0.0615`) |
| | `MLP` | `+ FullMat2D_Rich` | `0.1867` | `0.8186` | `0.4908` | `0.7651` | `+0.0217` (`p=0.2385`) | `-0.0075` (`p=0.6230`) |
| | `LogReg` | `Epi_Dist` | `0.2008` | `0.8101` | `0.5047` | `0.7593` | — | — |
| | `LogReg` | **`+ PhyloP447_max_p90`** | `0.1936` | `0.8146` | **`0.5235`** | `0.7886` | `-0.0072` (`p=0.7480`) | **`+0.0188` (`p=0.0035`)** |
| | `LogReg` | `+ FullMat2D_Core` | `0.2095` | `0.8201` | `0.5157` | `0.7735` | `+0.0087` (`p=0.2615`) | `+0.0110` (`p=0.3770`) |
| | `LogReg` | **`+ PhyloP_max_p90 + FullMat2D_Core`** | `0.2053` | `0.8266` | **`0.5352`** | **`0.8060`** | `+0.0045` (`p=0.3485`) | `+0.0305` (`p=0.1145`; **WL AUC `+0.0467`, `p=0.0315`**) |
| | `LogReg` | `+ FullMat2D_Rich` | `0.1789` | `0.8052` | `0.5049` | `0.7767` | `-0.0219` (`p=0.9330`) | `+0.0002` (`p=0.5355`) |

**Honest Surviving Biological Signal Summary:**
1. **Pooled AUPRC lifts are statistically null everywhere (`p ≥ 0.1295` across all models including `Epi_FullMat2D_Rich`, which degrades within-locus AP by `-0.0184, p = 0.8330`; `p ≥ 0.1860` across Core/PhyloP models)** once leaked raw columns are removed.
2. **At `≥100 kb`, non-diluted peak 1D conservation (`phyloP447way_max/p90`)** delivers the cleanest statistically significant within-locus boost (`LogReg ΔWL AP = +0.0188, p = 0.0035`; `ΔWL AUC = +0.0293, p = 0.0445`).
3. **A modest, complementary ultra-distal (`≥100 kb`) 2D boundary signal does exist**: `evo_ring_z_cs` retains within-locus AUROC `0.6107` raw / `0.6335` (per-locus OLS) / `0.5972` (equal-locus median slope, residual `Spearman(-log_dist) = -0.0231`); locus-stratified Mantel-Haenszel DARK rescue stays `OR_MH = 4.4341` (`p = 0.001026`); and combining `PhyloP447_max_p90 + FullMat2D_Core` reaches `LogReg ΔWL AUC = +0.0467 (p = 0.0315)` and `MLP ΔWL AP = +0.0337 (p = 0.0615)`.
4. **GECKO 2's core Rust/CUDA/PyO3 engineering (`PreparedReference`, `0.375 B/bp` GPU 2-bit VRAM, exact sharded merging, `1.74 s` HS×PT chr1 & `19.9 s`/`83.23 s` full 24-chr GPU HSPs)** is genuinely solid once Bugs #1–#4 are fixed—and is decisively better deployed on the **five GECKO 2-native breakthroughs (`G1–G5`)** in `NEXT_LEVEL_ALPHAGENOME_BLUEPRINT.md`: **`G1 OrthoHarvest-AG`**, **`G2 GeckoPileup-AG`**, **`G3 PanSV-AG`**, **`G4 HPRC-GraphProject-AG`**, and **`G5 GeckoGuard-AG`**!

---

## 6. Actionable Keep / Fix / Kill Decision Matrix

| Component | Decision | Concrete Action |
| :--- | :---: | :--- |
| **GECKO 2 Rust/CUDA/WGPU + `gecko_py` Zero-Copy Engine & `ZoonomiaShardedIndex`** | **KEEP** | Retain as primary systems engine (`≤5.96e-8` sharded parity; `9.5×–28.2×` faster than KegAlign on GPU; `0.375 B/bp` VRAM). |
| **GECKO 2 `extend.rs` / `synteny.rs` SV Chaining & Warping Layer** | **FIXED (LANDED)** | **4-bug Rust/CUDA/WGPU/PyO3 patch landed on `rust-rewrite`:** bounded `Scoring::xdrop = Some(400)` in `compare_and_chain` SV mode across scalar/AVX2/CUDA/WGPU (Colab Cell 14 `152/512 → 0/512` unmapped bins, `3` primary blocks, `2` inversion events), tandem-duplication classification + endogenous repeat filter (`0` clean `hg38` FPs), multi-contig `TargetWindowSpec` (`map_bins_multi` / `warp_2d_contact_map_multi`), and stranded `+`/`-` inversion swap + copy-multiplicity aggregation (`warp_stranded_1d_tracks`). Pivot from `hg38` contact warping to **patient-coordinate** scoring (`G3 PanSV-AG`) and HPRC2 diploid phasing (`G4 HPRC-GraphProject-AG`). |
| **Ultra-Distal (`≥100 kb`) Peak 1D Constraint + Cactus-Free Multi-Species Harvesting** | **FIX (Pivot)** | Replace static 2D reference lookup with **live Cactus-free ungapped HSP pileup → allele-sensitive LLR (`G2 GeckoPileup-AG`)**, **100–240-vertebrate GPU 1 Mb sequence harvesting (`G1 OrthoHarvest-AG`)**, and **whole-genome paralog/off-target auditing (`G5 GeckoGuard-AG`)**. |
| **Static `[512, 512, 6]` `InstanceNorm` Pair-Track Adapter ("The Evoformer Move")** | **KILL** | Retire completely: variant-invariant ($\Delta Z \equiv 0$), cell-state-blind, breaks shift equivariance, redundant with Zoonomia Cactus-447 HAL. |
| **Benchmark 2B/2C Tabular MLP Headlines (`+35%`, `+53%`, `+25–32%` "Evo-AlphaGenome")** | **KILL** | Retract all pooled AUPRC lifts and "zero-shot unseen cell type" claims; never label a 24-unit tabular MLP `"Evo-AlphaGenome"`. |
| **Step 3 `"74.5% 1D-Blind"`, `"OR = 7.40×"`, & `"45 Autonomous GWAS Dark Enhancers"`** | **KILL** | Retract mean-dilution and `CoSyn=1.0`-saturated GWAS target assignments (`RPN1→GATA2`). |
| **Step 1 `"4.14× Lock-In Law"`, `"Monotonic 0.541→0.730"`, & `"~1.5 h H100 Estimator"`** | **KILL** | Retract `250 kb` gap-interpolation comparison, cherry-picked `N=10` baseline, and `~1,000×` Compara-slice extrapolation. |
| **Pilot B `"0–1 bp Clinical SV Caller"` & Synthetic Power-Law Surges (`9.8×` / `13.60×`)** | **KILL** | Retract synthetic power-law contact ratios and clinical read-caller framing; re-benchmark strictly on real AlphaGenome 1/2 predictions in patient coordinates (`G3 PanSV-AG`). |

---

## 7. Immediate Remediation Checklist for Existing Pitch Artifacts

Before any sharing with Google DeepMind or external collaborators, execute these targeted edits/retractions across all 5 existing pitch artifacts:

1. **`evo_alphagenome_breakthrough_report.md` (local artifact):**
   - **Lines 9, 31, 206–208:** Replace stale pre-rebase commit hashes (`c45f9b0`, `dd72fc6`) with verified commits (`070b5de`, `fd2be8e`, `e4c9a1f`, `4ad4909`).
   - **Lines 13–27, 62–172:** Retract Step 1 `4.14×` / monotonic `0.541 → 0.730`, Step 2B `+35%`/`+53%` `"Evo-AlphaGenome"` AUPRC, Step 2C `+25.3%–31.9%` unseen cell types, and Step 3 `74.5%` / `OR = 7.40×` / GWAS target claims; replace with Table 4.1A & Table 5B clean baseline numbers and disclose `mcarthur_boundary_insulation` (`p = 0.8758`) and `EvoPairFormer_2D_GECKO2` Benchmark 2A (`0.4360`).
   - **Lines 193, 199–200:** Retract `9.8×` power-law surge as a clinical SV result and retract the `"~1.5 h on 1× H100"` whole-genome estimate (`3.33 Mb` Compara slices, not `3 Gb` genomes).
2. **`alphagenome_pitch_one_pager.md` & `scratch/alphagenome_pitch_one_pager_gdoc.md`:**
   - **Lines 11–15, 21–46, 55–63:** Correct `[512, 512, 6]` → `[512, 512, 5]` (plus `uint16` support); retract `+35%/+53%`, `OR = 7.40×`, `9.8×`/`13.60×`, `0–1 bp clinical SV caller`, and `~1.5 h H100`. Reframe around the verified **GECKO 2-Native Next-Level AlphaGenome Blueprint (`G1–G5`)**.
3. **`alphagenome_pitch_deck.html` (9 slides):**
   - **Slides 2–9 (`lines 71–903`):** Remove Slides 3–6 (`4.14×`, `+35%/+53%`, `HCT116/WTC11`, `74.5%` Dark Enhancers, `9.8×` toy surge) and replace with honest GECKO 2 systems benchmarks (`1.74 s` HS×PT chr1, `19.9 s` full 24-chr, `9.5×–28.2×` vs KegAlign) + GECKO 2-native breakthroughs **`G1–G5`**.
4. **Native Google Doc One-Pager (`https://docs.google.com/document/d/1lGB3hbM58cVXkvKuyHQD6PSKdP95NfQ0SVnDp_85caM/edit`):**
   - Immediately add a **DEPRECATED / SUPERSEDED BY FORENSIC AUDIT** banner or replace content verbatim with the audited findings and `NEXT_LEVEL_ALPHAGENOME_BLUEPRINT.md` executive pitch; remove the `13.60×`, `+53.2%`, `OR = 7.40×`, and `0.5949 → 0.6068` (`N=2` LOLO) bullets.
5. **Native Google Slides Deck (`https://docs.google.com/presentation/d/1JQvwRLi8aWRJaj0vZ6LOC_p9zhEd9VS3j22FqQc5SSo/edit`):**
   - Archive/unshare current deck until Slides 2–8 are rebuilt without leaked Benchmark 2B/2C charts, mean-diluted Step 3 charts, or unexecuted Colab T4 proxy numbers (`notebooks/evo_alphagenome_colab_t4.ipynb` must also be re-run with saved outputs *after* fixing `extend.rs` Bug #1 so Cell 14 does not drop `152/512` bins!).

---

## 8. Reproducible Verification Receipts & Reconciliation Notes (D1–D7)

Every single statistic in this report is reproduced deterministically (`seed=42`, `torch.set_num_threads(1)`) via:

```bash
# 1. Regenerate forensic_audit_verified.json live from primary cached datasets & gecko_py (~70s, 0 warnings)
/home/antigravity/otorreno/gecko/.venv/bin/python -W default \
    experiments/alphagenome_next_level/forensic_audit_repro.py \
    --output experiments/alphagenome_next_level/results/forensic_audit_verified.json

# 2. Run the full 46-test anti-cheating verification suite (<40s, 0 warnings)
/home/antigravity/otorreno/gecko/.venv/bin/python -m pytest \
    experiments/alphagenome_next_level/test_alphagenome_next_level.py -v -W default
```

**Explicit Definition Reconciliation Summary (D1–D7):**
- **D1 (`phyloP447way_max > 2.0`):** `100/106 (94.34%)` of *all* distal (`≥50 kb`) causal positives; `73/79 (92.41%)` of the `79` "1D-blind" (`mean <= 0.50`) distal positives (`56/79 = 70.89%` have `max >= 4.0`).
- **D2 (Enhancer widths):** `ucsc_920_unique` (`mean 848.08 / med 520.5`), `d50_all_2290` (`706.70 / 520.0`), `pos50_106` (`842.11 / 680.5`), `dark_pos50_79` (`920.22 / 811.0`).
- **D3 (Distance-only AUROC):** Raw monotonic `-log_dist` = `0.6975` (`≥50 kb`) / `0.6855` (`≥100 kb`, exact `wl_mean_spearman_abs_dist = -1.0`); trained 2-layer `Distance_Only` MLP = `0.6723` / `0.5759`.
- **D4 (`chr19+chrX` counts):** Four dense tiling loci = `1,349/2,290 (58.91%)` of `d50` & `802/1,192 (67.28%)` of `low1d_low2d`; all 5 `chr19+chrX` loci (incl. `CRISPR_MSN_chrX`) = `1,353/2,290 (59.08%)` & `805/1,192 (67.53%)`.
- **D5 (`CoSyn == 1.0` saturation):** All dELS = `372/379 (98.15%)` (`IRX3_FTO_GRB`) & `169/173 (97.69%)` (`PAX6_SIMO_GRB`); strictly distal (`≥50 kb` from primary anchor `IRX3`/`PAX6`) = `344/351 (98.01%)` & `121/125 (96.80%)`.
- **D6 (Feature count):** `EvoAG_REPORTED` has **`16`** scalar features (`1 + 5 + 4 + 6`).
- **D7 (Distance residualization):** Primary estimators are **per-locus OLS** (`evo_ring_z_cs ≥100 kb = 0.6335`) and **equal-locus median slope** (`0.5972`, residual `Spearman(-log_dist) = -0.0231`, with zero-variance guard keeping `CRISPR_CITED2_chr6` on `phastCons100way_max` at `0.5000`); unguarded pair-weighted FE (`0.6764`) is retained solely as a diagnostic exposing the `+0.1911` `-log_dist` injection artifact from the 4 dense `chr19`/`chrX` tiling loci (`49.51%` of $S_{xx}$).
