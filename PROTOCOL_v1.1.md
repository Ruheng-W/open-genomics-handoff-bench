# Preregistered Evaluation Protocol v1.1 (Pre-Unblinding Amendment): Independent Real-Data Handoff Benchmark for Zero-Tuning Prokaryotic Genomics & Plant/Algal Phylogeny Tools

- **Principal Investigator / Owner:** Ruheng Wang (`Ruheng-W`)
- **Status:** **DRAFT v1.1 — PRE-UNBLINDING (Awaiting PI review, non-blind dry-run calibration, and dated public preregistration commit BEFORE any blind holdout dataset is downloaded or inspected).**
- **Prior Version Retained:** [PROTOCOL.md](PROTOCOL.md) (v1.0, 2026-12-25) is preserved unmodified for full audit trail.
- **Transparency & AI-Assistance Disclosure:** Drafted and engineered by AI agents (Antigravity/Gemini, Codex, Claude Code) under Ruheng Wang's direction; Ruheng Wang reviews and approves this protocol prior to unblinding (date recorded in the public preregistration commit) and takes full scientific responsibility for its design, interpretation, and conclusions.
- **Competing-Interests & Prior-Interaction Disclosure:** Ruheng Wang (`Ruheng-W`) is an active external open-source contributor to the OpenEvidence repositories evaluated here, including prior issues (`scansion#1`, `cladon#2`, the latter credited in the `cladon v1.2.1` release notes), 12 merged pull requests (including `cladon#1`), and open pull requests (`scansion#12`, `cladon#19`, `parallax#33`). In particular, `parallax#33` previously identified order-dependence bugs in `--fast` CPU kernels, so the Module 1 invariance checks are explicitly declared as **non-blind regression/contract audits**, not blind predictions.

---

## Amendment Decision Log (v1.0 → v1.1, All Frozen Pre-Unblinding)

1. **Title & Scope Alignment:** Retitled from "Microbial Genomics & Phylogeny" to "Prokaryotic Genomics & Plant/Algal Phylogeny" to reflect accurately that Module 1 evaluates multi-replicon bacterial genomes and Module 2 evaluates public plant/algal plastid & marker DNA alignments.
2. **Strict Cohort Overlap Removal (B1):** Removed `GCF_000006945.2` (*S. enterica* LT2, present in `scansion v1.7.0` README and prior `scansion#12` logs), `GCF_002151505.1` (*Borreliella burgdorferi*, mentioned in prior local logs and skewing small-replicon micro-counts), and `GCF_009734005.1` (*Enterococcus faecium*, mentioned in prior local logs). Replaced via metadata-only NCBI Datasets v2 selection (verifying 0 hits in local files and `scansion v1.7.0` README) with:
   - `GCF_000218855.1` (*Clostridium acetobutylicum* DSM 1731, Firmicutes, 31.0% GC, 3 replicons; also replaces *Bacillus cereus* so zero genera overlap the prior *B. subtilis* panel)
   - `GCF_000146165.2` (*Shewanella oneidensis* MR-1, Gammaproteobacteria, 46.0% GC, 2 replicons)
   - `GCF_000014445.1` (*Leuconostoc mesenteroides* ATCC 8293, Firmicutes, 37.5% GC, 2 replicons)
   - `GCF_000696675.2` (*Rhodococcus erythropolis* R138, Actinomycetota, 62.5% GC, 3 replicons)
   - `GCF_003324715.1` (*Cereibacter sphaeroides* 2.4.1, Alphaproteobacteria, 69.0% GC, 6 replicons)
   Demoted `GCF_000006945.2` (LT2) explicitly to **Module 1 Non-Blind Dry-Run / Positive Control ONLY** (never included in blind `n = 10` or blind target pools).
   Explicitly declare this 10-genome panel as a **multi-phylum GC-stratified convenience sample** (not a random sample of RefSeq), and explicitly note that because `scansion v1.7.0`'s 445-genome `universal` training manifest is unpublished, only `--model ab-initio` supports a strictly training-unseen claim.
3. **Exact CLI Flags & Known Limitations Acknowledged:** Corrected `scansion 1.7.0` flag to `--model ab-initio` (verified from release docs). Explicitly acknowledge documented upstream limitations in `scansion v1.7.0` README (Prodigal gap 0.2–2.9 gene F1 on internal bacterial panel, 4.16 pp on PAO1, 8.01 pp on standalone plasmid; short-contig Stage-0 exit on `< ~20` confident genes; `panbiota#15` known `pb.index_proteins` TypeError if encountered — cited properly, never claimed as newly discovered).
4. **Module 1 PGAP Agreement & Replicon Rules:** Reframed RefSeq PGAP strictly as **model-based PGAP reference agreement** (not absolute biological ground truth). Standardized strict GFF3 feature-`ID` aggregation (never per-row), explicit disposition of `pseudo=true`, parent `pseudogene`, `partial=true`, `start_range`/`end_range`, multi-interval/origin-crossing CDSs, non-zero phase, `transl_except`, and `transl_table != 11`. Defined ONE deterministic GC anchor per genome (the longest annotated chromosome) and separated **Primary chromosome**, **Secondary annotated chromosomes**, **Large plasmids (`>= 200 kb`)**, and **Small plasmids (`< 200 kb`)**, scored with **macro paired genome means** (each genome weighted equally, empty strata `NA`) alongside micro totals, with strict 1-to-1 `(contig, strand, endpoint)` matching and zero reuse.
5. **Module 1 Homology Propagation Semantics:** Renamed `H_ref(g)` strictly to **PARALLAX-conditioned retention of PGAP reference hits** (measuring upstream-to-downstream propagation, NOT independent homology accuracy). Separated **unmatched loci** (gene-caller miss) from **matched loci losing reference hits** (e.g., start-codon shift). Defined exact target equivalence (identical target protein accession or overlapping RefSeq locus in `DB_{-g}`), single reference-only identity bin per locus (`<35%`, `[35%, 60%)`, `>=60%` using best-E-value PGAP hit, tie-broken by bitscore then lexicographic target ID), and explicitly addressed `tblastn --fast` 1-HSP-per-pair censoring by scoring **both** whole-replicon AND 10 kb overlapping-tile `tblastn` while labeling multi-copy reference loci explicitly as `censor_risk` / `unassessable`.
6. **Module 1 Spiked Negative Controls & Separated Invariance:** Because `SCANSION` exits at Stage 0 (0 calls) on standalone short contigs, negative controls (dinucleotide-shuffled replicon segments and native real intergenic intervals `>= 1,000 bp`, never concatenated without `NNN` stop barriers) are evaluated **both standalone AND spiked into the real host assembly** (labeled **shuffled call density** and **unannotated-interval call density**, never "FPR"). Reversed-protein `PARALLAX` decoys are labeled **decoy hit rate** (never "FDR"). Invariance is separated into **contig-order-only**, **plasmid-RC-only**, and **combined** perturbations, comparing canonical mapped `(contig, strand, start, end)` call multisets (ignoring output order and generated IDs) separately from downstream hit sets on unchanged inputs.
7. **Module 2 CLADON v1.11.0 PathML Instrumentation & Canonicalization Guard:** Incorporated full source-level contract for `CLADON v1.11.0`:
   - `v1.11.0` returns early via `PathML` (`cladon_native.cpp:1521-1537`, `cladon_tree_search.hpp:969-1001`), requiring a dedicated full-precision snapshot at `cladon_tree_search.hpp:996` (float64 lengths/IDs, `pi`, `Q`, actual 4 Gamma rates, equal weights) validated separately against the untouched PyPI wheel.
   - `v1.11.0` (`engine.py:1435-1461`) canonicalizes strand (RC) and reorders taxa from training; every arm/fold records its training RC flag and taxon permutation and applies the EXACT training mapping to test sites (never recanonicalizing test).
   - Explicitly disable indel/C20/polytomy-collapse (`collapse_polytomies=0.0` / matched across arms), lock `seed`, `CLADON_SUPPORT_SEED`, threads, and record exact Gamma category count & rate floors. Label comparisons across `v1.2.0`, `v1.2.1`, and `v1.11.0` strictly as **release-native GTR+G4 fits in a common substitution model family** (explicitly disclosing `v1.11.0`'s unified PathML engine vs `1.2.x` engine!).
   - Require `< 1e-6` nats finite absolute training parity vs freshly scored stored tree on every fold (separately logging returned `result.log_likelihood` due to legacy `1.2.x` writeback drift); any failed paired fold marks that dataset/arm `unscorable` (no selective fold dropping).
   - Repeat masking: exhaustive step=1 direct + RC exact-match scan (`>= 100 bp`, no 2 kb blind spot) masks the union of both arms of all qualifying exact repeats **before** `K=5` and `K=10` contiguous blocking (unmasked retained as explicit sensitivity).
   - Empirical calibration & clade stability: calibrate tie band and within-release perturbation noise (`ΔLL/site` and `nRF` across support seeds, taxon-row permutations, and joint column-order permutations) on the **non-blind `Banksia` positive control + synthetic RC/ambiguous/gapped probe** BEFORE unblinding! Measure clade stability via unrooted nontrivial bipartition `nRF` (separating incompatible vs merely unresolved splits, and comparing **cross-release `nRF` vs within-release perturbation `nRF`**), quartet discordance among jointly resolved quartets plus resolved coverage (exact for `C(N,4) <= 20,000`, else deterministic `seed=42` sample of `20,000`), and `4/5` delete-one-block presence (labeled **block stability**, never bootstrap confidence). Unique taxon IDs are enforced on every alignment; identical-sequence groups are logged explicitly in QC (kept intact for likelihood fits, and flagged when interpreting zero-length internal splits).

---

## 1. Pinned Software & Dry-Run Environment

All versions are pinned in `manifests/cohort_spec_v1.1.json`:
- `scansion==1.7.0` (`universal` default AND `--model ab-initio`)
- `parallax-align==0.21.0` (`--fast` CPU `blastp` and `tblastn`)
- `cladon==1.2.0`, `cladon==1.2.1`, `cladon==1.11.0` (isolated virtualenvs; untouched wheels verified against full-precision snapshot builds on non-blind pilot)
- `pyrodigal==3.7.1` (`meta=False` whole-genome AND `meta=True` per-replicon)
- `panbiota==0.3.0` (wrapper contract smoke audit)
- Optional external phylogenetic comparator: `IQ-TREE` if available on execution host (logged in `environment.json`; absent on this local macOS host, noted transparently and ready to enable on HPC).

---

## 2. Non-Blind Pilot / Dry-Run Calibration Set (Used NOW Before Unblinding)

Used exclusively to debug harnesses, verify exact train-LL parity (`< 1e-6` nats), empirically derive within-release seed noise (`ΔLL/site` and `nRF`), and profile wall-clock runtime (Mac vs. HPC decision) **without touching any blind holdout dataset**:
1. **Module 1 Non-Blind Calibration Control:** `GCF_000006945.2` (*Salmonella enterica* subsp. *enterica* serovar Typhimurium str. LT2; 4.86 Mb chromosome + 94 kb virulence plasmid pSLT; previously published in `scansion v1.7.0` README).
   - *Pass criteria:* PGAP parser yields zero exceptions, matches README approximate chromosome/plasmid call regime, spiked shuffled/intergenic controls execute without Stage-0 short-contig collapse, and `SCANSION → PARALLAX` handoff produces finite retention & decoy metrics.
2. **Module 2 Non-Blind Calibration Controls:**
   - **Synthetic RC / Ambiguous / Gapped Control** (12 taxa, 12,000 bp, known branch lengths & planted RC canonicalization trigger): proves exact `< 1e-6` nats train parity AND proves training RC/permutation mapping matches exact `scipy.linalg.expm` test-site likelihood across `v1.2.0`, `v1.2.1`, and `v1.11.0`!
   - **`Banksia_PosCtrl`** (`10.5061/dryad.69p8cz94x`, `Wilson_2022_chloroplast_HairpinBanksia_alignment.nex`, SHA-256 `ca9e52f4ac9ea8af72fe650d0237a756f799162c2ee348e692cccd227fd3805a`, `(91, 129427)`): verifies `v1.2.1 - v1.2.0` positive control reproduction (`+1271.97` nats total at `K=5` on unmasked blocks) AND measures `v1.11.0` engine parity, within-release perturbation noise (row/column permutations + `CLADON_SUPPORT_SEED`), and wall-clock runtime!

---

## 3. Blind Holdout Cohorts (LOCKED — NOT DOWNLOADED UNTIL PI SIGNS OFF & HASHES PROTOCOL)

### 3.1 Module 1 Blind Cohort (`n = 10` Independent Multi-Replicon RefSeq Bacterial Genomes)
0% genus or accession overlap with prior 11 accessions, prior local study logs, and `scansion v1.7.0` README prokaryotic tables (`convenience sample` stratified across 6 bacterial phyla/classes and 31.0%–69.0% GC):

| # | Accession | Organism | Clade | Meta GC% | Meta Replicons |
|---|---|---|---|---:|---:|
| 1 | `GCF_000218855.1` | *Clostridium acetobutylicum* DSM 1731 | Firmicutes | 31.0% | 3 |
| 2 | `GCF_003176835.1` | *Lactococcus lactis* subsp. *lactis* | Firmicutes | 35.0% | 2 |
| 3 | `GCF_000014445.1` | *Leuconostoc mesenteroides* ATCC 8293 | Firmicutes | 37.5% | 2 |
| 4 | `GCF_000146165.2` | *Shewanella oneidensis* MR-1 | Gammaproteobacteria | 46.0% | 2 |
| 5 | `GCF_008369605.1` | *Vibrio cholerae* | Gammaproteobacteria | 47.5% | 3 |
| 6 | `GCF_000092025.1` | *Agrobacterium fabrum* str. C58 | Alphaproteobacteria | 59.0% | 4 |
| 7 | `GCF_037023865.1` | *Ensifer meliloti* | Alphaproteobacteria | 62.0% | 3 |
| 8 | `GCF_000696675.2` | *Rhodococcus erythropolis* R138 | Actinomycetota | 62.5% | 3 |
| 9 | `GCF_020546685.1` | *Deinococcus radiodurans* R1 | Deinococcota | 66.5% | 4 |
| 10 | `GCF_003324715.1` | *Cereibacter sphaeroides* 2.4.1 | Alphaproteobacteria | 69.0% | 6 |

### 3.2 Module 2 Blind Cohort (`n = 7` Candidate Public Zenodo/Dryad DNA Alignments)
All 7 candidate files are unauthenticated, permanent-DOI Zenodo records (including official Zenodo mirrors of Dryad deposits; during pre-unblinding dry-run calibration, Dryad API v2 returned `401 Unauthorized, must have current bearer token` on direct programmatic `/download`, so the 3 Dryad-only deposits lacking Zenodo mirrors — `Brachistus_Solanaceae`, `Stizophyllum_Bignoniaceae`, `Diatom_Plastomes` — were replaced pre-unblinding via metadata-only Zenodo API selection so external reproduction requires zero API keys, and a bacterial core-genome alignment was included to bridge Modules 1–2):
1. `Orchid_ycf1` (`10.5061/dryad.q2s7h` / Zenodo `4981765`, `Orchid 3'ycf1.nex`)
2. `Vanilla_Plastome` (`10.5061/dryad.m905qfv3q` / Zenodo `6612642`, `vanilla_haps_plastome.fasta`)
3. `Gentianinae_Plastid` (`10.5061/dryad.h70rxwdgw` / Zenodo `5620073`, `1_Phylogeny_64_genes_Original_alignments.fasta`)
4. `Chloroplast47` (`10.5061/dryad.33817` / Zenodo `4959327`, `total_134553`)
5. `Rickettsia_CoreGenome` (`10.5061/dryad.6cn66` / Zenodo `4979018`, `core genome alignment - 1st & 2nd codon positions.nex` — bacterial core genome)
6. `Halymeniaceae_RedAlgae_cpDNA` (`10.5281/zenodo.19481128`, `08_cpDNA_65taxa_170genes_partitionbygene.nex` — red algal plastome)
7. `Bromeliaceae_Plastome` (`10.5281/zenodo.3515784`, `cp-dataset-1_readmapping.phy` — monocot plastome)

All candidate files are audited upon unblinding for shared taxa/loci (reporting effective independent `n`), valid rectangular DNA format (`>= 8` unique taxa, `>= 1,000` columns with observed ACGT bases, retaining invariant sites), NEXUS `matchchar`/gap/IUPAC ambiguity (`→ missing`), and step=1 direct+RC repeat masks (`>= 100 bp`).

---

## 4. Revised Frozen Predictions (v1.1)

- **P1 (Re-test of `scansion#1` on fresh multi-replicon cohort & `v1.7.0`):** On macro genome-averaged exact-stop PGAP agreement, `SCANSION v1.7.0` (`universal` and `--model ab-initio`) vs. `Pyrodigal 3.7.1` (`meta=False`) will show a **larger negative F1 gap (by `>= 2.0` percentage points)** on small accessory plasmids (`< 200 kb`) and GC-shifted plasmids (`|ΔGC| >= 3.0` pp from the primary chromosome anchor) than on primary chromosomes (evaluating the claim in README limitation 4 that joint host annotation recovers plasmids).
- **P2 (Propagation into downstream `PARALLAX` search & translated recovery):** Unmatched accessory-plasmid CDS loci cause direct loss in `PARALLAX --fast blastp` reference-hit retention (separate from matched-locus start-shift losses, both reported explicitly); tiled `PARALLAX --fast tblastn` recovers `>= 50%` of non-censored unmatched `H_ref` accessory loci at `evalue <= 1e-3`, while whole-replicon `tblastn` reveals multi-copy 1-HSP censoring where paralogs coexist on a replicon.
- **P3 (Replication & retention of `CLADON` short-branch predictive gains across `v1.2.0 → v1.2.1 → v1.11.0`):** Primary contrast `v1.11.0 - v1.2.0` and retention contrast `v1.11.0 - v1.2.1` on `K=5` repeat-masked site-weighted held-out `ΔLL/site` (with empirically calibrated tie band **`|ΔLL/site| <= 1e-4` nats/site** locked pre-unblinding from the non-blind `Banksia_PosCtrl` calibration pilot, where `v1.2.1`/`v1.11.0` within-release noise is `<= 1.3e-10` nats/site and the `v1.2.1 - v1.2.0` short-branch signal is `+1.06e-2` nats/site): `v1.11.0` retains or improves upon `v1.2.1`'s predictive gains over `v1.2.0` on datasets whose median pairwise `p`-distance (`< 0.01`, independent of any CLADON version!) places them in the short-branch regime. All subgroup contrasts are reported descriptively alongside exact dataset-level win/tie/loss and exact two-sided sign test (`p`-values interpreted candidly given `n <= 7`).
- **P4 (Cross-release clade divergence exceeds within-release perturbation noise):** Across the blind alignments with fixed polytomy-collapse disabled (`collapse_polytomies=False`), pairwise cross-release `nRF` (`v1.2.0` vs `v1.11.0`, `v1.2.1` vs `v1.11.0`) exceeds the median within-release perturbation `nRF` (`row_perm`, `col_perm`, `CLADON_SUPPORT_SEED`) on `>= 2` datasets, and changes at least one `4/5` block-stable split on `>= 1` dataset.

---

## 5. Non-Blind Pre-Unblinding Dry-Run Calibration Summary (2026-12-25)

All blind holdout cohorts remain **strictly untouched** (`0` blind files downloaded). Both harnesses passed end-to-end non-blind calibration:
- **Module 1 (`GCF_000006945.2` *S. enterica* LT2, `results/m1_dryrun_lt2.json`, `1,178.6s` on macOS arm64 under `lo`):**
  - PGAP strict GFF3-ID parser: `4,550` valid CDSs (`4,448` primary chromosome, `102` pSLT plasmid), `3` `transl_except_or_exception` + `1` `multipart_or_origin_crossing` cleanly logged.
  - Exact-Stop F1: Primary chromosome `SCANSION universal` `0.9694` vs `Pyrodigal single` `0.9682` (`+0.12 pp`); small plasmid pSLT (`93.9 kb`, `ΔGC = +0.91 pp`) `SCANSION universal` `0.8614` vs `Pyrodigal single` `0.8807` (`-1.93 pp`, Recall `85.3%` vs `94.1%`); `SCANSION --model ab-initio` plasmid F1 `0.8465` (`-3.42 pp`).
  - Spiked negative controls resolved Stage-0 short-contig collapse cleanly: standalone shuffled/intergenic = `0` calls; spiked shuffled = `0 / Mb` (`SCANSION` both modes) vs `280.0 / Mb` (`Pyrodigal`); spiked unannotated intergenic `>= 1 kb` = `116.6 / Mb` (`universal`), `544.2 / Mb` (`ab-initio`), `816.3 / Mb` (`Pyrodigal`).
  - Canonical multiset invariance (`order_only`, `plasmid_rc_only`, `combined`): `Jaccard = 1.0000` (`0` symmetric diff) in both modes.
  - `PARALLAX v0.21.0` propagation: reversed-protein decoy hit rate `0.0011` (`5/4,547`); 10 kb overlapping-tile `tblastn --fast` recovered `107/112` (`95.5%`) unmatched `scansion_universal` `H_ref` loci vs `93/112` (`83.0%`) for whole-replicon `tblastn --fast` (`+14` loci rescued from 1-HSP-per-pair censoring). `panbiota==0.3.0` contract: `pb.annotate` OK, `pb.index_proteins` reproduced known upstream `openevidence/panbiota#15`.
- **Module 2 (`Synthetic_RC_Ambig_Gap` + `Banksia_PosCtrl`, `results/m2_dryrun_pilot.json`, `871.4s` on macOS arm64 under `lo`):**
  - Untouched PyPI wheel vs read-only snapshot build parity: **bit-exact (`0.00e+00` LL/alpha diff, identical Newick)** across all three releases (`1.2.0`, `1.2.1`, `1.11.0`).
  - `Synthetic_RC_Ambig_Gap` (`12 × 12,000` bp, gaps + IUPAC ambiguities): `v1.11.0` triggered `did_rc=True`; training-derived mapping achieved **`2.55e-11` nats** train parity (`1.2.0`: `8.73e-11`, `1.2.1`: `1.09e-10`), vs `3,973.16` nats error if `did_rc` is omitted.
  - `Banksia_PosCtrl` (`91 × 129,427` bp, SHA-256 `ca9e52f4...` verified via Zenodo mirror `7075263`, `0` exact repeats `>= 100 bp`, `16` identical-sequence groups covering `62/91` taxa):
    - **100% scorable across all 90 CV folds** (`max |expm - fresh_ll| = 1.79e-08` nats, `< 1e-6` PASS; legacy writeback drift `<= 1.46e-10` nats).
    - `K=5` held-out `ΔLL`: `v1.2.1 - v1.2.0 = +1,379.81` nats (`+0.010661`/site, 5/5 folds); `v1.11.0 - v1.2.0 = +1,366.16` nats (`+0.010555`/site, 5/5 folds); `v1.11.0 - v1.2.1 = -13.65` nats (`-0.000105`/site, 2/5 folds; variable `-181.37`, invariant `+167.72`, `alpha = 0.0419` vs `0.1267`). `K=10`: `v1.2.1 - v1.2.0 = +1,302.18`, `v1.11.0 - v1.2.0 = +1,307.06` (10/10 folds), `v1.11.0 - v1.2.1 = +4.88` (`+0.000038`/site, 6/10 folds).
    - Within-release perturbation noise (`Banksia`): `v1.11.0` achieved exact `0.0000` `nRF` & `0.0` `ΔLL/site` under both row and column permutations (vs `v1.2.0` `col_perm nRF = 0.80–0.84`, `max ΔLL/site = 5.60e-3`; `v1.2.1` `col_perm nRF = 0.48–0.50`, `max ΔLL/site = 1.30e-10`). `4/5` delete-one-block stable splits rose `14` (`v1.2.0`) → `36` (`v1.2.1`) → `44` (`v1.11.0`), with `0.0000` collapsed-0.95 quartet discordance between `v1.11.0` and `v1.2.1` (`12.0%` resolved coverage) vs `1.29%` against `v1.2.0`.
    - Wall-clock speed on full `Banksia`: `30.61s` (`v1.2.0`) → `7.26s` (`v1.2.1`) → `1.05s` (`v1.11.0`). Projected full blind runtime (10 genomes + 7 alignments): `~2.5–3.0 h` total on macOS arm64 under `lo` or `~25–35 min` on Linux HPC.
