# Local Pre-Unblinding Freeze v1.1.3: Real-Data Handoff & Cross-Release Stability Benchmark for Zero-Tuning Prokaryotic Genomics and Phylogeny Tools

- **Principal Investigator / Owner:** Ruheng Wang (`@Ruheng-W`)
- **Status:** **LOCAL PRE-UNBLINDING FREEZE v1.1.3 (NOT PUBLICLY PREREGISTERED; NO INDEPENDENT EXTERNAL TIMESTAMP; BLIND EXECUTION HELD PENDING STORAGE HEADROOM & PI RELEASE REVIEW).** Frozen locally at `2026-12-26T05:13:00Z` strictly before downloading or inspecting any blind holdout dataset (`0` blind files downloaded). This document **completely supersedes** archived [PROTOCOL.md](PROTOCOL.md) (v1.0), [PROTOCOL_v1.1.md](PROTOCOL_v1.1.md) (v1.1), [PROTOCOL_v1.1.1.md](PROTOCOL_v1.1.1.md) (v1.1.1), and [PROTOCOL_v1.1.2.md](PROTOCOL_v1.1.2.md) (v1.1.2), all retained unmodified for audit trail. Blind execution is code-gated via `--approved-protocol-sha256` matching the exact SHA-256 byte hash of this file (recorded separately from the local Git commit ID).
- **Governance & AI-Assistance Disclosure:** Drafted, audited, and frozen pre-unblinding by AI agents (Antigravity/Gemini and Codex, with earlier review input from Claude Code) under Ruheng Wang's delegated execution authorization (`2026-12-26T05:00:00Z`). Ruheng Wang did not perform a line-by-line pre-unblinding read of v1.1.3; all results remain local and unpublished pending his full review and release approval prior to any public repository push, SciBoard submission, or manuscript dissemination.
- **Competing-Interests & Prior-Interaction Disclosure:** Ruheng Wang (`@Ruheng-W`) is an active external open-source contributor to the OpenEvidence repositories evaluated here (`scansion#1`, `cladon#2` credited in `cladon v1.2.1`, 12 merged PRs including `cladon#1`, and open PRs `scansion#12`, `cladon#19`, `parallax#33`). Because `parallax#33` previously reported order-dependence bugs in `--fast` CPU kernels, Module 1 invariance checks are declared as **non-blind contract/regression audits**, not blind predictions.

---

## Complete Pre-Unblinding Amendment Ledger (v1.0 → v1.1 → v1.1.1 → v1.1.2 → v1.1.3)

All protocol and rule updates below were finalized **strictly BEFORE downloading or inspecting any blind holdout dataset**:

1. **Module 1 Blind Cohort Changes (v1.0 → v1.1, unchanged in v1.1.3):**
   - Removed 5 v1.0 candidates and replaced via metadata-only NCBI Datasets v2 selection (0 hits in local files or pinned READMEs):
     - `GCF_000006945.2` (*S. enterica* LT2): present in `scansion v1.7.0` README and prior `scansion#12` logs → demoted to non-blind pilot control.
     - `GCF_009734005.1` (*Enterococcus faecium*): present in prior local study logs.
     - `GCF_006094295.1` (*Bacillus cereus* ATCC 14579): genus overlap with prior *B. subtilis* benchmark.
     - `GCF_002151505.1` (*Borreliella burgdorferi*): extreme low-GC small-chromosome outlier (28.5% GC, 0.9 Mb chromosome with >10 small replicons) that would dominate small-plasmid micro-counts.
     - `GCF_001718895.1` (*Burkholderia cenocepacia*): replaced to rebalance GC and clades across the 10 slots while adding *Clostridium acetobutylicum*, *Leuconostoc mesenteroides*, *Shewanella oneidensis*, *Rhodococcus erythropolis*, and *Cereibacter sphaeroides*.
   - **Invariance subset frozen deterministically:** `GCF_000218855.1` (31.0% GC), `GCF_000092025.1` (59.0% GC), `GCF_020546685.1` (66.5% GC).
   - **AMR scope:** The 10 blind genomes are environmental/food/industrial multi-replicon bacteria (convenience sample stratified across 5 clades and `31.0%–69.0%` GC). Dedicated clinical AMR-plasmid evaluation (e.g., AMRFinderPlus on MDR clinical isolates) is deferred to a separate follow-up cohort/protocol after this study completes.
2. **Module 2 Dryad `401` Log & Pre-Unblinding Zenodo Substitutions:**
   - On `2026-12-25`, during the **non-blind** `Banksia_PosCtrl` dry-run, `curl -fsSL https://datadryad.org/api/v2/files/1812366/download` returned **HTTP `401`** (`{"error":"Unauthorized, must have current bearer token"}`). Zero blind Dryad URLs were ever requested.
   - `Banksia_PosCtrl` and the 4 blind Dryad deposits with official Zenodo mirrors (`Orchid_ycf1`, `Vanilla_Plastome`, `Gentianinae_Plastid`, `Chloroplast47`) use their unauthenticated Zenodo `/content` URLs with frozen MD5 checksums. The 3 Dryad-only v1.0 candidates lacking Zenodo mirrors (`Brachistus_Solanaceae`, `Stizophyllum_Bignoniaceae`, `Diatom_Plastomes`) were replaced pre-unblinding via metadata-only Zenodo API selection with `Rickettsia_CoreGenome` (`10.5061/dryad.6cn66`), `Halymeniaceae_RedAlgae_cpDNA` (`10.5281/zenodo.19481128`), and `Bromeliaceae_Plastome` (`10.5281/zenodo.3515784`).
3. **Statistical & Provenance Hardening (v1.1.1 → v1.1.2):**
   - Corrected `GCF_000240185.1` strain label to ***Klebsiella pneumoniae* subsp. *pneumoniae* HS11286** (`ASM24018v2`, `6` plasmids including `NC_016839.1`). Documented curated RefSeq `NP_`/`YP_` provenance of both pilot controls alongside offline PGAP unit tests.
   - Upgraded P2 primary inference to genome-level exact two-sided sign test on paired between-stratum difference $\Delta R_g = \text{rate}_{\text{cr}}(g) - \text{rate}_{\text{nc}}(g)$ (pooled `2×2` McNemar descriptive only).
   - Fixed P3 missing/non-finite jitter to mark contrast `UNSCORABLE` and required historical `v1.2.1 - v1.2.0` to be a `WIN` beyond `band` for retention eligibility.
   - Tightened P4 to require `>= 4` unique deduplicated sequence leaves and restricted column support to active repeat-masked CV columns.
   - Enforced full float64 precision in P1 adjudication, provenance-validated checkpoints, and `zero_predicted_calls` naming.
4. **Final Pre-Freeze Audit Fixes (v1.1.2 → v1.1.3, `2026-12-26T05:13:00Z`):**
   - **P4 true parsimony-informative column rule (`independent_scorer.py`):** Tightened `splits_displayed_by_alignment` from `>= 2` observed taxa per side (which wrongly accepted four-singleton `A,C | G,T` columns carrying zero parsimony information) to require **at least one repeated ACGT state (`count >= 2`) on EACH side** plus strictly disjoint base sets across sides. Added `A,C | G,T` and `A,A | G,T` negative tests in `scripts/test_v113_guards.py`.
   - **Enforced pre-blind synthetic parity gate (`m2_runner.py`):** Added `validate_synthetic_probe` immediately after `run_synthetic_probe` to hard-abort **before downloading any blind dataset** if stock-vs-instrumented wheel parity, 4-category model verification, training parity (`< 1e-6` nats), `v1.11.0` `did_rc=True` sensitivity, or 500-site unguarded held-out reference parity fails.
   - **P3 pair-specific `v1.11.0 - v1.2.0` all-short tally (`decide.py`):** Decoupled the unconditional `v1.11.0 - v1.2.0` short-branch win/loss tally from `v1.2.1` scorability so pair-specific eligibility applies cleanly even if `v1.2.1` lacks calibration on a dataset.
   - **Atomic provenance-checked checkpointing (`m1_runner.py`, `m2_runner.py`, `test_v113_guards.py`):** Promoted `load_valid_ckpt` and atomic `save_ckpt` to module-level helpers and added offline unit tests verifying exact provenance reuse alongside rejection on changed protocol SHA-256, changed script SHA-256, changed mode, missing provenance, or corrupt JSON.
   - **Disclosure, storage hold & table reconciliation:** Logged explicitly that `v1.1.2` previously stated PI/public sign-off in prose while the runners verified file SHA-256; `v1.1.3` reconciles the prose truthfully to a local-only delegated freeze at actual UTC time with no backdating and no public preregistration or independent external timestamp claim, and holds blind execution (`0` blind files downloaded) pending local disk headroom (`99%` full on the local data volume) or HPC execution. Also fixed clade count (`5` clades, not `6`), reconciled table metadata GC% rows 6/7/9 with `manifests/cohort_spec_v1.1.3.json` (`59.0`, `62.0`, `66.5`), and noted that shared cross-genome `DB_{-g}` targets make genome-level P2 sign-test independence a working assumption.

---

## 1. Pinned Software & Non-Blind Calibration Controls

- `scansion==1.7.0` (`--model ab-initio` [no pretrained weights] and `universal` [default pretrained]), `pyrodigal==3.7.1` (`meta=False` and `meta=True`), `parallax-align==0.21.0` (`--fast` CPU, `max_target_seqs=250`), `panbiota==0.3.0` (contract audit; cites known `openevidence/panbiota#15`), `cladon==1.2.0 / 1.2.1 / 1.11.0` (isolated venvs; untouched PyPI wheels verified bit-exact against read-only snapshot builds). Optional `IQ-TREE` logged if present (absent on local macOS host).
- **Module 1 Non-Blind 2-Genome Rehearsal:** `GCF_000006945.2` (*S. enterica* LT2, curated `NP_`) + `GCF_000240185.1` (*K. pneumoniae* HS11286, curated `YP_`, `6` plasmids including `NC_016839.1`).
- **Module 2 Non-Blind Calibration Controls:** `Parser_Format_Rehearsal`, `Synthetic_RC_Ambig_Gap` (`12 × 12,000` bp, enforced as a hard abort gate before blind downloads), `Synthetic_Divergent_Timing` (`40 × 15,000` bp), and `Banksia_PosCtrl` (`10.5061/dryad.69p8cz94x` / Zenodo `7075263`, SHA-256 `ca9e52f4ac9ea8af72fe650d0237a756f799162c2ee348e692cccd227fd3805a`).

---

## 2. Locked Blind Holdout Cohorts (ZERO Blind Files Downloaded Before Freeze)

### 2.1 Module 1 Blind Cohort (`n = 10` Multi-Replicon Bacterial Genomes, Metadata Eligibility Frozen Pre-Unblinding)
Convenience sample stratified across **5 clades** (`Firmicutes`, `Gammaproteobacteria`, `Alphaproteobacteria`, `Actinomycetota`, `Deinococcota`) and `31.0%–69.0%` metadata GC; zero accession or genus overlap with prior studies or `scansion v1.7.0` README (`P1_all`: 10/10 metadata-eligible; `P1a` `< 200 kb`: 8/10 metadata-eligible; `P1b` `|ΔGC| >= 3.0 pp`: at most 5/10 metadata-eligible — 3 definite plus 2 whose rounded NCBI metadata is `-3.0 pp` — so `P1b` is structurally **`DESCRIPTIVE_ONLY`** against `min_eligible_genomes = 6`, with exact runtime membership determined strictly from unrounded FASTA `|ΔGC| >= 3.0` pp):

| # | Accession | Organism | Clade | Meta GC% | Replicons | `P1_all` | `P1a` (`<200kb`) | `P1b` (`\|ΔGC\|≥3pp`) | Invariance |
|---|---|---|---|---:|---:|:---:|:---:|:---:|:---:|
| 1 | `GCF_000218855.1` | *Clostridium acetobutylicum* DSM 1731 | Firmicutes | 31.0 | 3 | Yes | Yes | No (`11 kb <20 CDS`) | Yes |
| 2 | `GCF_003176835.1` | *Lactococcus lactis* subsp. *lactis* | Firmicutes | 35.0 | 2 | Yes | Yes | No | — |
| 3 | `GCF_000014445.1` | *Leuconostoc mesenteroides* ATCC 8293 | Firmicutes | 37.5 | 2 | Yes | Yes | No | — |
| 4 | `GCF_000146165.2` | *Shewanella oneidensis* MR-1 | Gammaproteobacteria | 46.0 | 2 | Yes | Yes | No | — |
| 5 | `GCF_008369605.1` | *Vibrio cholerae* | Gammaproteobacteria | 47.5 | 3 | Yes | Yes | Yes (`-6.5 pp`) | — |
| 6 | `GCF_000092025.1` | *Agrobacterium fabrum* str. C58 | Alphaproteobacteria | 59.0 | 4 | Yes | No | Borderline (`-3.0 pp`) | Yes |
| 7 | `GCF_037023865.1` | *Ensifer meliloti* | Alphaproteobacteria | 62.0 | 3 | Yes | No | Borderline (`-3.0 pp`) | — |
| 8 | `GCF_000696675.2` | *Rhodococcus erythropolis* R138 | Actinomycetota | 62.5 | 3 | Yes | Yes | No | — |
| 9 | `GCF_020546685.1` | *Deinococcus radiodurans* R1 | Deinococcota | 66.5 | 4 | Yes | Yes | Yes (`-10.5, -4.0 pp`) | Yes |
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

- **P1 (`P1_all_plasmids`, `P1a_small_plasmid`, plus descriptive-only `P1b_plasmid_dgc_ge3` — re-test of `scansion#1` on `v1.7.0`, evaluated separately for `--model ab-initio` [no pretrained weights] and `universal` [default pretrained] vs `Pyrodigal single`):**
  For each genome $g$ with `n_ref >= 20` CDS in both target stratum and `primary_chr`, compute $D_g = [\text{F1}_{\text{scansion}}(\text{stratum}) - \text{F1}_{\text{pyrodigal}}(\text{stratum})] - [\text{F1}_{\text{scansion}}(\text{chr}) - \text{F1}_{\text{pyrodigal}}(\text{chr})]$ at full float64 precision on neutral-excluded exact-stop F1 (raw unmasked and `pyrodigal meta` reported as sensitivity). For confirmatory `P1_all_plasmids` and `P1a_small_plasmid`, `SUPPORTED` iff `n_eligible >= 6`, `median(D_g) < 0`, `n_neg > n_pos`, and exact two-sided sign test `p < 0.05`. *(Statistical power caveat: at `n = 6–10`, exact two-sided sign tests are conservative direction-only screens requiring near-unanimity — `6/6` at `n=6` gives `p=0.031`, `7/8` at `n=8` gives `p=0.070` [`UNRESOLVED`] — so per-genome `D_g`, medians, and ranges carry the primary descriptive evidence; `P1b` has at most 5 eligible genomes and is structurally `DESCRIPTIVE_ONLY`.)* Three-input plasmid isolation (`single_plasmid`, `all_plasmids_no_chr`, `full_assembly`) is reported separately, decoupling zero-predicted-call plasmids from non-zero recall.
- **P2 (Cluster-aware genome-level `PARALLAX --fast tblastn` 1-HSP censoring test):**
  Across missed `H_ref` loci (strand+frame-exact, `>= 50%` overlap, `max_target_seqs=250`), for each genome $g$ having `>= 1` missed locus in BOTH `censor_risk` (all `H_ref` loci sharing `(best_target, contig)` > 1) and `non_censored`, compute $\Delta R_g = [(\text{tiled\_only}_{\text{cr}} - \text{whole\_only}_{\text{cr}})/n_{\text{cr}}] - [(\text{tiled\_only}_{\text{nc}} - \text{whole\_only}_{\text{nc}})/n_{\text{nc}}]$. `SUPPORTED` iff `n_eligible_genomes >= 6`, `median(\Delta R_g) > 0`, `n_pos > n_neg`, and exact two-sided genome-level sign test `p < 0.05`. *(Independence caveat: because leave-one-genome-out `DB_{-g}` shares reference proteins across genomes in the cohort, cross-genome independence for the sign test is a working assumption rather than strict statistical independence.)* Pooled locus `2×2` counts and pooled McNemar p-values are reported strictly descriptively.
- **P3 (Replication & retention of `CLADON` short-branch predictive gains across `v1.2.0 → v1.2.1 → v1.11.0`):**
  On scorable alignments in the independent short-branch stratum (`median pairwise ACGT p-distance < 0.01`), set `effective_band = max(1e-4, k5_shift1_jitter[arm_a], k5_shift1_jitter[arm_b])` (missing jitter → `UNSCORABLE`). A dataset counts toward retention iff all three contrasts are scorable and `v1.2.1 - v1.2.0` is a `WIN` beyond `band` (otherwise `NO_BASELINE_GAIN_TO_RETAIN`), and **RETAINS** iff BOTH `K=5` and `K=10` (repeat-masked, `int(i*L//K)` boundaries) satisfy `(v1.11.0 - v1.2.0) > band` AND `(v1.11.0 - v1.2.1) >= -band`. `SUPPORTED` iff `n_short_with_baseline_gain >= 3`, `n_retains >= 3`, `n_fails == 0`, and `n_retains > n_unresolved`. The unconditional `v1.11.0 - v1.2.0` all-short tally uses **pair-specific eligibility** (scorable `1.11.0` vs `1.2.0`, independent of `1.2.1`).
- **P4 (Cross-release clade divergence exceeds within-release variability on primary contrast `v1.11.0` vs `v1.2.1`):**
  On pruned deduplicated unique-sequence leaves (`collapse_polytomies=False`, requiring `n_unique_leaves >= 4` for scorable eligibility), compute `noise_ceiling = max(within_perturbation_dedup_nRF, K5_fold_to_fold_dedup_nRF)` across both arms. A dataset qualifies iff `cross_dedup_nRF > noise_ceiling` AND `>= 1` incompatible `4/5` block-stable split pair has at least one split displayed by `>= 1` parsimony-informative column requiring **at least one repeated ACGT state (`count >= 2`) on EACH side AND strictly disjoint base sets across sides** in the **active repeat-masked CV column universe**. `SUPPORTED` iff `n_scorable >= 3` and `>= 2` datasets qualify. Both uncollapsed and collapsed-0.95 quartets are reported descriptively.

---

## 4. Non-Blind Pilot & Guard Verification Evidence (Separate From Blind Runs)

All blind holdout cohorts remain **strictly untouched (`0` blind files downloaded)** prior to the local freeze commit. All executable decision thresholds (`min_n_ref = 20` CDS, `min_eligible_genomes = 6` for `P1`/`P2`, `min_short_with_baseline_gain = 3` and `base_tol = 1e-4` nats/site for `P3`, `min_scorable = 3` and `n_unique_leaves >= 4` for `P4`) were fixed after the non-blind pilots and before any blind download. Historical numerical-engine pilot records are preserved intact in `results/m1_pilot_v111.json` and `results/m2_pilot_v111.json` (recording pre-Section-4 `protocol_sha256 = 8e01024f1adf...`, `2` threads via `repro/lo`), re-adjudicated cleanly under `v1.1.3` `scripts/decide.py` into `results/pilot_verdicts_v113.json` (kept strictly separate from blind verdicts, emitting `NOT EVALUABLE` / `DESCRIPTIVE_ONLY` across all P1–P4), and every `v1.1.3` guard is verified offline by `scripts/test_v113_guards.py`. *(Wall-clock caveat: pilot timings on a shared laptop under background QoS varied by ~3× across runs — e.g. full `Banksia` `v1.2.0` took `30.61s` vs `8.94s` at the same 2 threads — so laptop wall times are engineering diagnostics only, not reported performance benchmarks.)*

- **Module 1 2-Genome Non-Blind Rehearsal (`GCF_000006945.2` LT2 + `GCF_000240185.1` *K. pneumoniae* HS11286, `3,141.41s` at `2` threads, cross-genome `DB_{-g}`):**
  - *Neutral-excluded exact-stop F1 (`D_g` vs `Pyrodigal single`):* LT2 (`pSLT`, `102` CDS, `ΔGC +0.91 pp`) `universal` `D_g = -0.020532`, `ab-initio` `D_g = -0.018189`; HS11286 (`6` plasmids, `463` CDS, `ΔGC -4.18` to `-14.66 pp`) `universal` `D_g = -0.021807`, `ab-initio` `D_g = -0.122561`.
  - *Three-input plasmid isolation:* On HS11286, `6/6` single plasmids (including `106.0 kb NC_016839.1`) produced `0` predicted calls standalone in both modes; `all_plasmids_no_chr` achieved `79.91%` (`universal`) / `76.03%` (`ab-initio`) recall, exceeding `full_assembly` (`76.46%` / `62.63%`, `+3.45 pp` / `+13.40 pp`). On LT2 (`1` plasmid `93.9 kb`), standalone did not output `0` (`82.35%` / `71.57%`) and `full_assembly` was higher (`85.29%` / `89.22%`).
  - *P2 genome-level rehearsal contrast:* Both non-blind genomes had positive $\Delta R_g$: `universal` `+0.3944` (LT2) and `+0.1840` (HS11286), median `+0.2892`; `ab-initio` `+0.4942` (LT2) and `+0.3477` (HS11286), median `+0.4209`; `0` queries hit `max_target_seqs=250`. Reversed-protein decoy rates: `0.00132` (LT2) and `0.000692` (HS11286). `panbiota==0.3.0`: `pb.annotate` OK, `pb.index_proteins` reproduced `openevidence/panbiota#15`.
- **Module 2 Non-Blind Calibration (`807.47s` at `2` threads):**
  - *Parser rehearsal:* `FASTA`, interleaved+matchchar `NEXUS` (`NTAX`/`NCHAR`), interleaved `PHYLIP`, and extensionless sequential `PHYLIP` all exact (`all_passed=True`).
  - *`Synthetic_RC_Ambig_Gap`:* Stock vs snapshot wheels bit-exact (`0.00e+00`) on `1.2.0 / 1.2.1 / 1.11.0`; `v1.11.0` `did_rc=True` train parity `2.18e-11` nats (vs `4,548.3` wrong-strand); 500-site unguarded root-shifted held-out ref `<= 1.36e-12` nats.
  - *`Synthetic_Divergent_Timing` (`40 × 15,000` bp, `12,279` variable cols, `tree_length ≈ 3.84`):* single fit `21.96s` (`1.2.0`), `21.29s` (`1.2.1`), `0.74s` (`1.11.0`).
  - *`Banksia_PosCtrl` (`91 × 129,427` bp, `45` unique leaves, exact `int(i*L//K)` boundaries):* Exact reproduction of historical `v1.2.1 - v1.2.0` (`K=5: +1,271.97`, `K=10: +1,419.65`; `max_train_parity <= 1.99e-8` nats, `max_var_inv_additivity <= 1.46e-11` nats); `v1.11.0 - v1.2.0` `K=5: +1,258.31`, `K=10: +1,424.50` (`WIN` beyond `band = 7.65e-4`); `v1.11.0 - v1.2.1` `K=5: -13.66` (`-1.06e-4`/site) vs `K=10: +4.85` (`+3.7e-5`/site) → `UNRESOLVED`; direct `+1`-col `K=5` jitter `7.65e-4` (`1.2.0`), `1.72e-6` (`1.2.1`), `1.78e-6` (`1.11.0`); pruned-dedup `nRF = 0.5714 <= noise_ceiling 0.7857`, `0` column-displayed incompatible `4/5` stable pairs; descriptive quartets uncollapsed `0.39915` (`1.00` cov) vs collapsed-0.95 `0.0000` (`0.12` cov).
