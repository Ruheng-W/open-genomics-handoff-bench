# Draft Evaluation Protocol v1.1.1 (Pre-Unblinding — Not Yet Preregistered): Real-Data Handoff & Cross-Release Stability Benchmark for Zero-Tuning Prokaryotic Genomics and Phylogeny Tools

- **Principal Investigator / Owner:** Ruheng Wang (`@Ruheng-W`)
- **Status:** **DRAFT v1.1.1 — PRE-UNBLINDING (NOT YET PREREGISTERED).** Zero blind holdout datasets have been downloaded or inspected. This document **completely supersedes** [PROTOCOL.md](PROTOCOL.md) (v1.0) and [PROTOCOL_v1.1.md](PROTOCOL_v1.1.md) (v1.1), both of which are preserved unmodified for full audit trail. Blind execution is enforced in code via `--approved-protocol-sha256` bound to the exact SHA-256 hash of this file after PI review and a dated public preregistration commit.
- **Transparency & AI-Assistance Disclosure:** Drafted and engineered by AI agents (Antigravity/Gemini, Codex, Claude Code) under Ruheng Wang's direction; Ruheng Wang reviews and approves this protocol prior to unblinding (date recorded in the public preregistration commit) and takes full scientific responsibility for its design, interpretation, and conclusions.
- **Competing-Interests & Prior-Interaction Disclosure:** Ruheng Wang (`@Ruheng-W`) is an active external open-source contributor to the OpenEvidence repositories evaluated here, including prior issues (`scansion#1`, `cladon#2`, the latter credited in `cladon v1.2.1`), 12 merged pull requests (including `cladon#1`), and open pull requests (`scansion#12`, `cladon#19`, `parallax#33`). Because `parallax#33` previously reported order-dependence bugs in `--fast` CPU kernels, Module 1 invariance checks are declared as **non-blind contract/regression audits**, not blind predictions. *(Financial / affiliation statement to be confirmed directly by the PI upon sign-off.)*

---

## Complete Pre-Unblinding Amendment Ledger (v1.0 → v1.1 → v1.1.1)

All threshold updates below were made **after non-blind pilot runs and strictly BEFORE downloading or inspecting any blind holdout dataset**:

1. **Module 1 Blind Cohort Changes (v1.0 → v1.1, carried forward in v1.1.1):**
   - Removed 5 v1.0 candidates and replaced via metadata-only NCBI Datasets v2 selection (zero hits in local files or pinned READMEs):
     - Removed `GCF_000006945.2` (*S. enterica* LT2): previously evaluated in `scansion v1.7.0` README and prior `scansion#12` logs → demoted to non-blind pilot control.
     - Removed `GCF_009734005.1` (*Enterococcus faecium*): present in prior local study logs.
     - Removed `GCF_006094295.1` (*Bacillus cereus*): genus overlap with prior *B. subtilis* benchmark.
     - Removed `GCF_002151505.1` (*Borreliella burgdorferi*): extreme low-GC small-chromosome outlier (28.5% GC, 0.9 Mb chromosome with >20 small replicons) that would dominate small-plasmid micro-counts.
     - Removed `GCF_000009485.1` (*Burkholderia cenocepacia*): replaced to rebalance GC and phyla across the 10 slots while adding *Shewanella oneidensis*, *Leuconostoc mesenteroides*, *Clostridium acetobutylicum*, *Rhodococcus erythropolis*, and *Cereibacter sphaeroides*.
   - **Invariance subset frozen deterministically (`cohort_spec_v1.1.1.json`):** `GCF_000218855.1` (31.0% GC), `GCF_000092025.1` (59.0% GC), and `GCF_020546685.1` (66.5% GC).
   - **Scope note on AMR:** The 10 blind genomes are environmental/food/industrial multi-replicon bacteria (convenience sample stratified across 6 clades and 31.0%–69.0% GC). Any dedicated AMR-plasmid recovery benchmark (e.g., AMRFinderPlus on clinical isolates) is left to PI decision as a separate cohort/protocol rather than an empty subgroup here.
2. **Module 2 Dryad `401` Log & Pre-Unblinding Zenodo Substitutions (v1.1 → v1.1.1):**
   - On `2026-12-25`, during the **non-blind** `Banksia_PosCtrl` dry-run, `curl -fsSL https://datadryad.org/api/v2/files/1812366/download` returned **HTTP `401`** (`{"error":"Unauthorized, must have current bearer token"}`). Zero blind Dryad URLs were requested or accessed.
   - To guarantee zero-API-key worldwide reproducibility, `Banksia_PosCtrl` and the 4 blind Dryad datasets with official Zenodo mirrors (`Orchid_ycf1`, `Vanilla_Plastome`, `Gentianinae_Plastid`, `Chloroplast47`) were pointed to their official unauthenticated Zenodo `/content` URLs with frozen MD5 checksums. The 3 Dryad-only v1.0 candidates lacking Zenodo mirrors (`Brachistus_Solanaceae`, `Stizophyllum_Bignoniaceae`, `Diatom_Plastomes`) were replaced pre-unblinding (subject to PI sign-off) via metadata-only Zenodo API search with `Rickettsia_CoreGenome` (`10.5061/dryad.6cn66`), `Halymeniaceae_RedAlgae_cpDNA` (`10.5281/zenodo.19481128`), and `Bromeliaceae_Plastome` (`10.5281/zenodo.3515784`).
3. **Executable Adjudication Engine & Statistical/Code Fixes (v1.1.1):**
   - Added frozen stdlib adjudication script `scripts/decide.py` emitting deterministic `SUPPORTED` / `NOT SUPPORTED` / `UNRESOLVED` / `NOT EVALUABLE` verdicts directly from saved JSONs.
   - **Module 1 code & statistical fixes:**
     - Fixed `F1 = 0.0` (never `NaN`) on nonempty reference strata (`n_ref > 0`) with `tp == 0` or `n_pred == 0`, and enforced `allow_nan=False` on all JSON writes.
     - Treated predictions overlapping excluded RefSeq/PGAP CDSs (`pseudo`, `partial`, `transl_except`, etc., `>= 50%` same-strand overlap or matching excluded stop) as **neutral** in primary scoring, retaining raw unmasked counts as sensitivity.
     - Logged GFF3 annotation pipeline provenance (`#!processor`, `WP_` vs `NP_` prefix counts) and expanded non-blind dry-run to **2 excluded-ledger genomes** (`GCF_000006945.2` LT2 + `GCF_000240185.1` *K. pneumoniae* MGH 78578) to rehearse real PGAP `WP_`/pseudogene parsing, `NC_016839.1` (README Limitation 4), and cross-genome `acc|id` `DB_{-g}` search.
     - Added the **three-input plasmid isolation arm** (`single_plasmid_standalone`, `all_plasmids_no_chr`, `full_assembly`), reporting Stage-0 zero-call exits separately from recall among non-exits.
     - Dropped the brittle `2.0 pp` cliff from P1; split into `P1_all_plasmids` (10/10 metadata-eligible), `P1a_small_plasmid` (`< 200 kb`, 8/10 metadata-eligible), and `P1b_plasmid_dgc_ge3` (`|ΔGC| >= 3.0 pp`, 3–5 metadata-eligible, pre-declared underpowered for `alpha = 0.05` sign test), evaluated separately for `scansion --model ab-initio` ("no pretrained weights") and `scansion universal` ("default pretrained") vs `pyrodigal single` (`meta=False`), with `min_n_ref = 20` CDS and `min_eligible_genomes = 6`.
     - Fixed P2 `censor_risk` to count **all `H_ref` loci** (called or missed) sharing `(best_target, contig)`, required **exact strand + reading frame** (`>= 50%` overlap) in `tblastn` recovery, raised `max_target_seqs` to `250` with cap logging, output full `2×2` paired discordant tables (`both`, `tiled_only`, `whole_only`, `neither`) across all strata, and replaced the tautological `>= 50%` criterion with a falsifiable exact McNemar test on `censor_risk` vs `non_censored` loci.
     - Fixed deterministic ordered iteration in `dinuc_shuffle_exact`, added `--threads` (default `2`), per-genome checkpointing, `1800s` subprocess timeouts, and `--approved-protocol-sha256` gating.
   - **Module 2 code & statistical fixes:**
     - Enforced declared NEXUS `NTAX`/`NCHAR` and PHYLIP `n_tax`/`n_col` validation, `n_taxa >= 8`, `retained_cols >= 1,000`, and rehearsed FASTA / interleaved+matchchar NEXUS / PHYLIP / extensionless parsing.
     - Fixed adjacent head-to-head self-palindromic RC repeat masking (`span >= 2 * min_run`) and qualified repeat scanner scope strictly to exact step=1 majority-ACGT consensus matches (not gapped/near-exact repeats).
     - Described `score_frozen_gtr_gamma_expm` strictly as a **numerically guarded `expm` scorer** (`P_mat >= 1e-15`, `root_p >= 1e-300`), added an independent unguarded site-by-site root-shifted reference check on held-out synthetic test sites, enforced finite `test_ll` and exact `var + inv == total` additivity (`< 1e-6` nats), and logged `tree_length` and `n_edges_at_floor_1e5`.
     - Standardized exact `int(i * L // K)` contiguous block partitions (reconciling with historical Banksia `+1271.97` / `+1419.65`), added direct `+1`-column boundary-shift held-out jitter measurement on `K=5`, and embedded script SHA-256 hashes + every fitted Newick in the JSON.
     - Refined **P3** (`effective_band = max(1e-4, jitter_a, jitter_b)`, requiring BOTH `K=5` and `K=10` agreement beyond `effective_band`, `min_short_branch_datasets = 3`) and **P4** (primary contrast `v1.11.0` vs `v1.2.1` on pruned deduplicated leaves, noise ceiling = `max(within_perturbation_dedup_nRF, K5_fold_to_fold_dedup_nRF)` across both arms, requiring BOTH `cross_dedup_nRF > noise_ceiling` AND `>= 1` column-displayed incompatible `4/5` block-stable split pair; reporting both uncollapsed and collapsed-0.95 quartets descriptively).
     - Removed unmeasured alignment-fixed `align_and_tree` replay from v1.0 (out of scope for v1.1.1; may be evaluated separately).

---

## 1. Pinned Software & Non-Blind Calibration Controls

- `scansion==1.7.0` (`--model ab-initio` [no pretrained weights] and `universal` [default pretrained]), `pyrodigal==3.7.1` (`meta=False` and `meta=True`), `parallax-align==0.21.0` (`--fast` CPU, `max_target_seqs=250`), `panbiota==0.3.0` (contract audit; cites known `openevidence/panbiota#15`), `cladon==1.2.0 / 1.2.1 / 1.11.0` (isolated venvs; untouched PyPI wheels verified bit-exact against read-only snapshot builds). Optional `IQ-TREE` logged in environment JSON (absent on local macOS host).
- **Module 1 Non-Blind 2-Genome Rehearsal:** `GCF_000006945.2` (*S. enterica* LT2) + `GCF_000240185.1` (*K. pneumoniae* MGH 78578, containing PGAP `WP_` annotations, pseudogenes, and 5 plasmids including `NC_016839.1` named in README Limitation 4). Explicitly labeled **software rehearsal / positive controls** (never blind evidence).
- **Module 2 Non-Blind Calibration Controls:** `Parser_Format_Rehearsal`, `Synthetic_RC_Ambig_Gap` (`12 × 12,000` bp), `Synthetic_Divergent_Timing` (`40 × 15,000` bp divergent alignment for honest runtime profiling), and `Banksia_PosCtrl` (`10.5061/dryad.69p8cz94x` / Zenodo `7075263`, SHA-256 `ca9e52f4ac9ea8af72fe650d0237a756f799162c2ee348e692cccd227fd3805a`).

---

## 2. Locked Blind Holdout Cohorts (ZERO Blind Files Downloaded)

### 2.1 Module 1 Blind Cohort (`n = 10` Multi-Replicon Bacterial Genomes, Metadata Eligibility Frozen Pre-Unblinding)
Convenience sample stratified across 6 clades and `31.0%–69.0%` GC; zero accession or genus overlap with prior studies or `scansion v1.7.0` README (`P1_all`: 10/10 metadata-eligible; `P1a` `< 200 kb`: 8/10 metadata-eligible; `P1b` `|ΔGC| >= 3 pp`: 3 definite + 2 borderline at `-3.0 pp`, pre-declared underpowered for `alpha = 0.05` sign test):

| # | Accession | Organism | Clade | Anchor GC% | Replicons | `P1_all` | `P1a` (`<200kb`) | `P1b` (`\|ΔGC\|≥3pp`) | Invariance |
|---|---|---|---|---:|---:|:---:|:---:|:---:|:---:|
| 1 | `GCF_000218855.1` | *Clostridium acetobutylicum* DSM 1731 | Firmicutes | 31.0 | 3 | Yes | Yes | No (`11 kb <20 CDS`) | Yes |
| 2 | `GCF_003176835.1` | *Lactococcus lactis* subsp. *lactis* | Firmicutes | 35.0 | 2 | Yes | Yes | No | — |
| 3 | `GCF_000014445.1` | *Leuconostoc mesenteroides* ATCC 8293 | Firmicutes | 37.5 | 2 | Yes | Yes | No | — |
| 4 | `GCF_000146165.2` | *Shewanella oneidensis* MR-1 | Gammaproteobacteria | 46.0 | 2 | Yes | Yes | No | — |
| 5 | `GCF_008369605.1` | *Vibrio cholerae* | Gammaproteobacteria | 47.5 | 3 | Yes | Yes | Yes (`-6.5 pp`) | — |
| 6 | `GCF_000092025.1` | *Agrobacterium fabrum* str. C58 | Alphaproteobacteria | 59.5 | 4 | Yes | No | Borderline (`-3.0 pp`) | Yes |
| 7 | `GCF_037023865.1` | *Ensifer meliloti* | Alphaproteobacteria | 63.0 | 3 | Yes | No | Borderline (`-3.0 pp`) | — |
| 8 | `GCF_000696675.2` | *Rhodococcus erythropolis* R138 | Actinomycetota | 62.5 | 3 | Yes | Yes | No | — |
| 9 | `GCF_020546685.1` | *Deinococcus radiodurans* R1 | Deinococcota | 67.0 | 4 | Yes | Yes | Yes (`-10.5, -4.0 pp`) | Yes |
| 10 | `GCF_003324715.1` | *Cereibacter sphaeroides* 2.4.1 | Alphaproteobacteria | 69.0 | 6 | Yes | Yes | Yes (`-5.0 pp`) | — |

### 2.2 Module 2 Blind Cohort (`n = 7` Zero-Auth Permanent-DOI Zenodo/Dryad DNA Alignments)
1. `Orchid_ycf1` (`10.5061/dryad.q2s7h` / Zenodo `4981765`, `Orchid 3'ycf1.nex`)
2. `Vanilla_Plastome` (`10.5061/dryad.m905qfv3q` / Zenodo `6612642`, `vanilla_haps_plastome.fasta`)
3. `Gentianinae_Plastid` (`10.5061/dryad.h70rxwdgw` / Zenodo `5620073`, `1_Phylogeny_64_genes_Original_alignments.fasta`)
4. `Chloroplast47` (`10.5061/dryad.33817` / Zenodo `4959327`, `total_134553`)
5. `Rickettsia_CoreGenome` (`10.5061/dryad.6cn66` / Zenodo `4979018`, `core genome alignment - 1st & 2nd codon positions.nex`)
6. `Halymeniaceae_RedAlgae_cpDNA` (`10.5281/zenodo.19481128`, `08_cpDNA_65taxa_170genes_partitionbygene.nex`)
7. `Bromeliaceae_Plastome` (`10.5281/zenodo.3515784`, `cp-dataset-1_readmapping.phy`)

---

## 3. Frozen Executable Predictions (`scripts/decide.py`)

All verdicts (`SUPPORTED` / `NOT SUPPORTED` / `UNRESOLVED` / `NOT EVALUABLE`) are computed solely by `scripts/decide.py`:

- **P1 (`P1_all_plasmids`, `P1a_small_plasmid`, `P1b_plasmid_dgc_ge3` — re-test of `scansion#1` on `v1.7.0`, evaluated separately for `--model ab-initio` [no pretrained weights] and `universal` [default pretrained] vs `Pyrodigal single`):**
  For each genome $g$ with `n_ref >= 20` CDS in both target stratum and `primary_chr`, compute $D_g = [\text{F1}_{\text{scansion}}(\text{stratum}) - \text{F1}_{\text{pyrodigal}}(\text{stratum})] - [\text{F1}_{\text{scansion}}(\text{chr}) - \text{F1}_{\text{pyrodigal}}(\text{chr})]$ on neutral-excluded exact-stop F1 (raw unmasked and `pyrodigal meta` reported as sensitivity). `SUPPORTED` iff `n_eligible >= 6`, `median(D_g) < 0`, `n_neg > n_pos`, and exact two-sided sign test `p < 0.05`. Three-input plasmid isolation (`single_plasmid`, `all_plasmids_no_chr`, `full_assembly`) is reported separately, decoupling Stage-0 zero-call exits from non-exit recall.
- **P2 (Falsifiable `PARALLAX --fast tblastn` 1-HSP censoring test):**
  Across all missed `H_ref` loci (strand+frame-exact, `>= 50%` overlap, `max_target_seqs=250`), pool `2×2` paired discordant counts (`tiled_only`, `whole_only`) in `censor_risk` (all `H_ref` loci sharing `(best_target, contig)` > 1) vs `non_censored` strata. `SUPPORTED` iff `n_disc_cr >= 6`, `tiled_only_cr > whole_only_cr`, exact two-sided McNemar `p_cr < 0.05`, and `non_censored` does NOT exhibit a significant (`p_nc < 0.05`) net tiled gain rate `>=` the `censor_risk` gain rate.
- **P3 (Replication & retention of `CLADON` short-branch predictive gains across `v1.2.0 → v1.2.1 → v1.11.0`):**
  On scorable alignments in the independent short-branch stratum (`median pairwise ACGT p-distance < 0.01`, requiring `n_short >= 3`), set `effective_band = max(1e-4, k5_shift1_jitter[arm_a], k5_shift1_jitter[arm_b])`. A dataset retains iff BOTH `K=5` and `K=10` (repeat-masked, `int(i*L//K)` boundaries) satisfy `(v1.11.0 - v1.2.0) > band` AND `(v1.11.0 - v1.2.1) >= -band`. `SUPPORTED` iff `n_retains >= 3`, `n_fails == 0`, and `n_retains > n_unresolved`.
- **P4 (Cross-release clade divergence exceeds within-release variability on primary contrast `v1.11.0` vs `v1.2.1`):**
  On pruned deduplicated unique-sequence leaves (`collapse_polytomies=False`), compute `noise_ceiling = max(within_perturbation_dedup_nRF, K5_fold_to_fold_dedup_nRF)` across both arms. A dataset qualifies iff `cross_dedup_nRF > noise_ceiling` AND `>= 1` incompatible `4/5` block-stable split pair has at least one split displayed by `>= 1` observed alignment column. `SUPPORTED` iff `n_scorable >= 3` and `>= 2` datasets qualify. Both uncollapsed and collapsed-0.95 quartets are reported descriptively.

---

## 4. Non-Blind Pilot Reconciliation (v1.1.1 — Exact Final Scripts Verified)

All blind holdout cohorts remain **strictly untouched (`0` blind files downloaded)**. Both v1.1.1 runners executed end-to-end via `repro/lo` at `2` threads (`results/m1_pilot_v111.json`, `results/m2_pilot_v111.json`) and were adjudicated by `scripts/decide.py` (`results/pilot_verdicts_v111.json`, emitting `NOT EVALUABLE` for all P1–P4 on non-blind controls):

- **Module 1 2-Genome Non-Blind Rehearsal (`GCF_000006945.2` LT2 + `GCF_000240185.1` *K. pneumoniae* MGH 78578, `3,141.41s` at `--threads 2`, cross-genome `DB_{-g}`, `allow_nan=False`):**
  - *Annotation provenance:* LT2 (`4,550` valid CDSs, `NP_` curated RefSeq, `5` excluded CDS intervals → `6` predictions treated as neutral on primary chromosome); MGH 78578 (`5,779` valid CDSs, `YP_` RefSeq, `0` exclusions, `6` small plasmids including `NC_016839.1` named in README Limitation 4). *(Note: both curated reference assemblies carry `NP_`/`YP_` IDs rather than modern PGAP `WP_` + pseudogene annotations; our strict pseudogene/partial/range exclusion rules will be additionally exercised on the PGAP-annotated blind genomes.)*
  - *Neutral-excluded exact-stop F1 (`D_g` vs `Pyrodigal single`):*
    - LT2 (`pSLT`, `102` CDS, `ΔGC +0.91 pp`): `universal` `D_g = -0.020532` (chr `0.9700` vs `0.9688`, plasmid `0.8614` vs `0.8807`); `ab-initio` `D_g = -0.018189` (chr `0.9528`, plasmid `0.8465`).
    - MGH 78578 (`6` plasmids, `463` CDS, `ΔGC -4.18` to `-14.66 pp`): `universal` `D_g = -0.021807` (chr `0.9544` vs `0.9578`, plasmid `0.8624` vs `0.8876`); `ab-initio` `D_g = -0.122561` (chr `0.9441`, plasmid `0.7513`).
  - *Three-input plasmid isolation arm:* On MGH 78578, `6/6` single plasmids (including `122.8 kb`, `111.2 kb`, and `106.0 kb NC_016839.1`) triggered **Stage-0 zero calls** standalone in both modes; running all 6 plasmids concatenated **without** the chromosome achieved `79.91%` recall (`universal`) and `76.03%` (`ab-initio`), exceeding `full_assembly` recall (`76.46%` and `62.63%`, `+3.45 pp` / `+13.40 pp`). On LT2 (1 plasmid, `93.9 kb`), standalone did not exit (`82.35%` / `71.57%`) and `full_assembly` improved recall (`85.29%` / `89.22%`).
  - *P2 rehearsal `2×2` paired tables (`max_target_seqs=250`, `0` queries at cap, strand+frame-exact):* Pooled across both non-blind cross-genome searches: `scansion_universal` `censor_risk` `tiled_only=9, whole_only=0` (`p = 0.00391`, net rate `+0.3103`) vs `non_censored` `3:0` (`p = 0.25`, `+0.0357`); `scansion_ab-initio` `censor_risk` `27:0` (`p = 1.49e-8`, `+0.4286`) vs `non_censored` `3:0` (`p = 0.25`, `+0.0319`). Reversed-protein decoy rates: `6/4,547` (`0.00132`, LT2) and `4/5,779` (`0.000692`, MGH 78578). `panbiota==0.3.0`: `pb.annotate` OK, `pb.index_proteins` reproduced `openevidence/panbiota#15`.
- **Module 2 Non-Blind Pilot (`807.47s` at `--omp-threads 2`, `allow_nan=False`):**
  - *Parser format rehearsal:* `FASTA`, interleaved+matchchar `NEXUS` (`NTAX`/`NCHAR`), interleaved `PHYLIP`, and extensionless sequential `PHYLIP` all passed exact match & QC (`all_passed=True`).
  - *`Synthetic_RC_Ambig_Gap` (`12 × 12,000` bp):* Stock vs snapshot wheels bit-exact (`0.00e+00`) across `1.2.0 / 1.2.1 / 1.11.0`; `v1.11.0` triggered `did_rc=True` with train parity `2.18e-11` nats (vs `4,548.3` nats wrong-strand); independent unguarded root-shifted site-by-site reference matched guarded `expm` on 500 held-out test sites to `<= 1.36e-12` nats across all 3 releases.
  - *`Synthetic_Divergent_Timing` (`40` taxa × `15,000` bp, `12,279` variable cols, `tree_length ≈ 3.84`, `0` floor edges):* single-fit wall time `21.96s` (`1.2.0`), `21.29s` (`1.2.1`), `0.74s` (`1.11.0`), train parity `<= 1.14e-9` nats.
  - *`Banksia_PosCtrl` (`91 × 129,427` bp, `45` unique sequence leaves, SHA-256 `ca9e52f4...`, exact `int(i*L//K)` boundaries):*
    - **100% scorable across all CV folds** (`max_train_parity <= 1.99e-8` nats, `max_var_inv_additivity <= 1.46e-11` nats).
    - **Exact reproduction of historical `v1.2.1 - v1.2.0` positive control:** `K=5` **`+1,271.97` nats** (`+0.009828`/site, var `+1,157.50`, inv `+114.47`, 5/5 folds); `K=10` **`+1,419.65` nats** (`+0.010969`/site, var `+1,302.70`, inv `+116.95`, 10/10 folds).
    - **`v1.11.0` vs `v1.2.0` and `v1.2.1`:** `v1.11.0 - v1.2.0` `K=5` `+1,258.31` (`+0.009722`/site, 5/5 folds) and `K=10` `+1,424.50` (`+0.011006`/site, 10/10 folds) — `WIN` beyond `band = 7.65e-4`; `v1.11.0 - v1.2.1` `K=5` `-13.66` (`-0.000106`/site, var `-181.38`, inv `+167.72`, 2/5 folds) vs `K=10` `+4.85` (`+0.000037`/site, var `-162.43`, inv `+167.28`, 6/10 folds) → `UNRESOLVED` under `±1e-4` band.
    - *Direct `+1`-col `K=5` held-out jitter:* `1.2.0` `7.65e-4` nats/site (~99 nats!), `1.2.1` `1.72e-6` nats/site, `1.11.0` `1.78e-6` nats/site.
    - *Clade stability (`45` pruned unique-sequence leaves):* `v1.11.0` vs `v1.2.1` `dedup_nRF = 0.5714 <= noise_ceiling 0.7857` (K=5 fold-to-fold `0.7619` / `0.7857`), with **`0` column-displayed incompatible `4/5` stable split pairs** (`qualifies=False`); descriptive quartets: uncollapsed `0.39915` discordance (`1.00` coverage) vs collapsed-0.95 `0.0000` discordance (`0.12` coverage). Full `Banksia` wall time: `8.94s` (`1.2.0`), `6.02s` (`1.2.1`), `0.85s` (`1.11.0`).

