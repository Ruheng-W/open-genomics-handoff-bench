# Preregistered Evaluation Protocol: Independent Real-Data Handoff Benchmark for Zero-Tuning Microbial Genomics & Phylogeny Tools

- **Principal Investigator / Owner:** Ruheng Wang (`Ruheng-W`)
- **Protocol Status:** FROZEN PRE-UNBLINDING (2026-12-25) — written *before* downloading or inspecting sequence contents of any blind holdout dataset.
- **Transparency & AI-Assistance Disclosure:** This benchmark protocol, evaluation harness, and independent verification pipeline are designed and directed by Ruheng Wang with AI-assisted coding and verification tooling. All data accessions, SHA-256 digests, pinned package versions, raw JSON outputs, negative controls, and reproduction scripts will be released publicly so any unaffiliated researcher can reproduce every number from scratch.

---

## 1. Scientific Motivation

Single-tool benchmarks evaluate gene callers, sequence/structure homology searchers, and phylogenetic engines in isolation on curated benchmarks. Real microbial and evolutionary analyses chain these tools across heterogeneous replicons and alignments. This benchmark evaluates **two concrete, independent real-data handoffs** on pinned PyPI releases of OpenEvidence's zero-tuning genomics stack (`scansion==1.7.0`, `parallax-align==0.21.0`, `cladon==1.11.0`, `panbiota==0.3.0`) against standard baselines (`pyrodigal==3.7.1` and an independent exact matrix-exponential likelihood evaluator):

1. **Module 1 (Multi-Replicon Prokaryotic Genome → Proteome → Cross-Phylum Homology Handoff):**
   - *Primary question:* Across diverse complete multi-replicon prokaryotic genomes (primary chromosomes vs. secondary chromids/megaplasmids/small plasmids with GC and size heterogeneity), how does `SCANSION v1.7.0` compare to `Pyrodigal 3.7.1` on replicon-stratified CDS recovery, and how much upstream gene-calling divergence propagates into downstream `PARALLAX v0.21.0` protein homology (`--fast blastp`) vs. direct translated search (`--fast tblastn`)?
2. **Module 2 (Short-Branch DNA Alignment → Phylogeny Predictive Fit & Clade Stability across Releases):**
   - *Primary question:* Across independent public multi-taxon real DNA alignments (distinct from prior Banksia/Eperua studies), does `CLADON v1.11.0` preserve held-out site predictive log-likelihood gains relative to `v1.2.0` and `v1.2.1` under matched substitution models, and how often do release transitions alter supported phylogenetic splits/clades?

---

## 2. Pinned Software Versions

- `scansion == 1.7.0` (default universal backbone mode AND `--ab-initio` mode)
- `parallax-align == 0.21.0` (`--fast` sequence-only CPU `blastp` and `tblastn`; also checks `panbiota==0.3.0` wrapper contract)
- `cladon == 1.2.0`, `cladon == 1.2.1`, `cladon == 1.11.0` (installed in isolated virtual environments, CPU native backend, `use_indel_model=False` for exact substitution-only frozen likelihood parity)
- `pyrodigal == 3.7.1` (`meta=False` whole-genome trained AND `meta=True` single-replicon mode)
- `panbiota == 0.3.0` (end-to-end interface contract check on `pb.annotate`, `pb.search`, and `pb.run_genomics("genome_to_tree")`)

All installed wheel versions, platform info, and compiler versions are recorded in `results/environment.json`.

---

## 3. Blind Cohorts & Pre-Specified Exclusion Rules

### 3.1 Module 1 Cohort — 10 Independent Complete Multi-Replicon RefSeq Bacterial Genomes
Strictly disjoint from all 11 accessions previously analyzed in earlier SCANSION studies (`GCF_000002945.2`, `GCF_000005845.2`, `GCF_000006765.1`, `GCF_000009045.1`, `GCF_000013465.1`, `GCF_000018445.1`, `GCF_000174395.2`, `GCF_000195955.2`, `GCF_000240185.1`, `GCF_000285655.3`, `GCF_000364385.3`). Selected solely from NCBI Datasets v2 metadata (`reference_only=true`, `assembly_level=complete_genome`, `assembly_source=refseq`, `number_of_component_sequences >= 2`) to span 28.5%–67.5% GC and 6+ bacterial phyla/classes:

| # | Accession | Organism | GC% (meta) | Replicons (meta) |
|---|---|---|---|---|
| 1 | `GCF_002151505.1` | *Borreliella burgdorferi* | 28.5% | 13 |
| 2 | `GCF_003176835.1` | *Lactococcus lactis* subsp. *lactis* | 35.0% | 2 |
| 3 | `GCF_006094295.1` | *Bacillus cereus* ATCC 14579 | 35.5% | 2 |
| 4 | `GCF_009734005.1` | *Enterococcus faecium* | 38.0% | 2 |
| 5 | `GCF_008369605.1` | *Vibrio cholerae* | 47.5% | 3 |
| 6 | `GCF_000006945.2` | *Salmonella enterica* LT2 | 52.0% | 2 |
| 7 | `GCF_000092025.1` | *Agrobacterium fabrum* C58 | 59.0% | 4 |
| 8 | `GCF_037023865.1` | *Ensifer meliloti* | 62.0% | 3 |
| 9 | `GCF_020546685.1` | *Deinococcus radiodurans* R1 | 66.5% | 4 |
| 10 | `GCF_001718895.1` | *Burkholderia cenocepacia* | 67.5% | 3 |

**Replicon stratification rule (frozen before download):**
- **Primary chromosome:** longest sequence per assembly (and any sequence annotated as `chromosome` in the RefSeq assembly report / FASTA header).
- **Large accessory replicon (chromid / megaplasmid):** non-primary replicon with length `>= 200,000 bp`.
- **Small accessory replicon (plasmid):** non-primary replicon with length `< 200,000 bp`.
- **RefSeq PGAP reference CDS filter:** all `CDS` features in `genomic.gff` excluding `pseudo=true` and partial/frameshifted join records with non-multiple-of-3 single-interval span (logged explicitly per genome).
- **Inclusion rule:** all 10 genomes are reported; none may be dropped after seeing scores.

### 3.2 Module 1 Negative Controls & Invariance Audits
1. **Dinucleotide-preserving shuffled real replicons** (uShuffle / Altschul-Erickson exact dinucleotide Eulerian shuffle, 1 per genome, deterministic seed `20261225 + i`): measures false-positive CDS rate per Mb for `SCANSION v1.7.0` (default & `--ab-initio`) and `Pyrodigal 3.7.1`.
2. **Real intergenic-only concatenated controls** (true non-coding sequences from each genome, >= 20 kb per genome where available): measures non-coding false-positive rate on real biological sequence composition.
3. **Contig-order & reverse-complement invariance** on 3 representative multi-replicon assemblies (`GCF_002151505.1`, `GCF_000092025.1`, `GCF_020546685.1`): reversing contig order and reverse-complementing plasmids must yield equivalent CDS calls (mapped back to forward coordinates) and identical downstream `PARALLAX` hit sets.
4. **Handoff null control (`PARALLAX`):** reversed predicted proteins (non-homologous decoys matching exact length and AA composition) searched against the cross-genome RefSeq target DB at `evalue=1e-3` to measure empirical false discovery rate.

### 3.3 Module 2 Cohort — 7 Fresh Independent Public Dryad Real DNA Alignments (+ 1 Positive Control)
Selected solely from Dryad API v2 file metadata (names & sizes only, zero sequence inspection before protocol freeze):

| # | Dataset ID | Dryad DOI | File | Clade | Role |
|---|---|---|---|---|---|
| 1 | `Brachistus_Solanaceae` | `10.5061/dryad.83bk3jb0n` | `align_39combined.nex` | Solanaceae | Blind holdout |
| 2 | `Stizophyllum_Bignoniaceae` | `10.5061/dryad.vx0k6dk13` | `Seq_alignment_cpDNA.nex` | Bignoniaceae | Blind holdout |
| 3 | `Orchid_ycf1` | `10.5061/dryad.q2s7h` | `Orchid 3'ycf1.nex` | Orchidaceae | Blind holdout |
| 4 | `Vanilla_Plastome` | `10.5061/dryad.m905qfv3q` | `vanilla_haps_plastome.fasta` | *Vanilla* plastome | Blind holdout |
| 5 | `Gentianinae_Plastid` | `10.5061/dryad.h70rxwdgw` | `1_Phylogeny_64_genes_Original_alignments.fasta` | Gentianaceae | Blind holdout |
| 6 | `Chloroplast47` | `10.5061/dryad.33817` | `total_134553` | 47 angiosperms | Blind holdout |
| 7 | `Diatom_Plastomes` | `10.5061/dryad.76hdr7t5j` | `CP125Align.fasta` | Diatoms (Stramenopiles) | Blind holdout |
| PC | `Banksia_PosCtrl` | `10.5061/dryad.69p8cz94x` | (positive control only) | *Banksia* | Positive control (never pooled in blind `n`) |

**Pre-specified alignment QC & repeat-leakage rules (frozen before download):**
- Retain all invariant ACGT columns (never pre-filter to parsimony-informative sites).
- Run exhaustive **step=1 consensus repeat scan** (both forward and reverse-complement matches `>= 100 bp` with `>= 2,000 bp` start spacing) on every alignment *before* splitting folds. Any dataset with long exact/near-exact duplicated regions (`>= 500 bp` cross-fold repeat matches) is explicitly flagged and evaluated BOTH unmasked and with repeated regions grouped/masked so cross-fold repeat leakage is never confounded with predictive fit.
- Deterministic parsing rule: if a downloaded file is not a valid rectangular DNA alignment with `>= 8` distinct taxa and `>= 1,000` ACGT-informative/valid columns (after removing all-gap columns), log the exact failure reason in `results/module2_qc.json` and report transparently without replacing or cherry-picking.
- **No-refit frozen scoring protocol:** Partition columns into `K = 5` contiguous blocks (plus `K = 10` block-size sensitivity). On each training split `(K-1)/K` columns, fit topology, branch lengths, `Q`, `pi`, and Gamma rates/weights on training columns ONLY (`use_indel_model=False`, fixed seed, matched GTR+G4 model across `v1.2.0`, `v1.2.1`, `v1.11.0`). Snapshot full-precision tree/model parameters (never rounded 6-decimal Newick!) and score held-out blocks with **one independent `scipy.linalg.expm` Felsenstein pruning evaluator**, after verifying train-set parity (`max |LL_frozen - LL_native| < 1e-6`).
- **Topology/clade stability metric:** Normalized Robinson-Foulds (`nRF`) and Quartet distance between full-alignment trees across `v1.2.0`, `v1.2.1`, and `v1.11.0`, plus fraction of splits differing between releases (reported separately from predictive log-likelihood; no "true tree" is assumed).
- **Unit of inference:** **Independent datasets (`n = 7` blind datasets)**, NEVER treating folds or sites as independent replicates. Report per-dataset mean held-out delta LL/site (`± block range`), win/tie/loss across datasets (`±1e-5 nats/site` tie band), and sign-test p-value over `n` independent datasets.

---

## 4. Primary & Secondary Endpoints

### Module 1 Endpoints (Unit: `n = 10` independent genomes; stratified by replicon class)
1. **Gene Calling Accuracy (vs. RefSeq PGAP):** Exact-stop F1 (primary), exact-start+stop F1 (secondary), sensitivity & precision, reported separately for (a) primary chromosomes, (b) large accessory replicons (`>= 200 kb`), and (c) small accessory plasmids (`< 200 kb`), and stratified by `|ΔGC| >= 3%` vs. `< 3%` relative to the host primary chromosome.
2. **Downstream Homology Handoff Recovery (Leave-One-Genome-Out Cross-Phylum Target DB):**
   - For each genome `g`, build the reference target proteome `DB_{-g}` from the RefSeq PGAP proteomes of the **other 9 genomes**.
   - Define the ground-truth detectable cross-genome homologs `H_ref(g)` as RefSeq PGAP CDSs of genome `g` that hit `DB_{-g}` using `PARALLAX v0.21.0 --fast blastp` (`evalue=1e-3`).
   - Evaluate `SCANSION v1.7.0` (default & `--ab-initio`) and `Pyrodigal 3.7.1` predicted proteomes queried against `DB_{-g}` via `PARALLAX v0.21.0 --fast blastp`:
     - **Handoff Recall:** fraction of `H_ref(g)` loci (matched by exact stop coordinate on genome `g`) recovered with at least one hit to the same target protein family (`evalue <= 1e-3`), stratified by primary chromosome vs. accessory replicons and by target sequence identity bin (`< 35%` remote, `35–60%` moderate, `>= 60%` close).
     - **Translated Rescue:** fraction of `H_ref(g)` loci *missed* by `SCANSION` / `Pyrodigal` that are recovered by direct translated `PARALLAX v0.21.0 --fast tblastn` (querying `DB_{-g}` against genome `g` DNA at `evalue=1e-3`).
3. **Negative-Control Specificity & Invariance:** FP CDS/Mb on dinucleotide-shuffled and real intergenic controls; empirical FDR on reversed-protein decoys in `PARALLAX`; exact coordinate parity under contig permutation and plasmid reverse-complementation.
4. **PANBIOTA Interface Contract Audit:** Smoke test of `panbiota==0.3.0` `pb.annotate`, `pb.search`, and `pb.run_genomics("genome_to_tree")` on real outputs from `GCF_003176835.1` (reporting any concrete version/API drift cleanly).

### Module 2 Endpoints (Unit: `n = 7` blind independent alignments; Banksia separate as positive control)
1. **Held-Out Predictive Log-Likelihood per Site (`ΔLL/site`):** `v1.2.1 - v1.2.0` and `v1.11.0 - v1.2.1` and `v1.11.0 - v1.2.0` via independent frozen `expm` scorer (train-only fitting, contiguous blocks, `K=5` primary, `K=10` sensitivity).
2. **Alignment-Fixed Replay Separation:** For `CLADON v1.11.0`, compare tree inference on the *pre-aligned* input directly vs. full de-novo `align_and_tree` (where applicable) to isolate substitution/branch-length changes from alignment changes.
3. **Clade Stability (`nRF` & split changes):** Pairwise `nRF` across `v1.2.0`, `v1.2.1`, `v1.11.0` on full alignments and across bootstrap/block jackknife replicates.

---

## 5. Frozen Pre-Unblinding Predictions

Before inspecting any data, we freeze four falsifiable predictions:
1. **P1 (Replicon-size & GC-shift vulnerability in Module 1):** `SCANSION v1.7.0` default universal backbone will remain competitive with `Pyrodigal 3.7.1` on primary chromosomes (within `±0.015` exact-stop F1), but will show measurable sensitivity loss relative to `Pyrodigal` on small (`< 200 kb`) or GC-shifted (`|ΔGC| >= 3%`) accessory plasmids when annotated jointly with a large host chromosome.
2. **P2 (Downstream homology attenuation & translated rescue):** Missed accessory-replicon CDSs will propagate directly into missed `PARALLAX blastp` homolog calls, and direct translated `PARALLAX tblastn` will rescue a substantial fraction (`> 50%`) of missed conserved loci — demonstrating a concrete architectural benefit of translated fallback in `panbiota` genomics handoffs.
3. **P3 (CLADON short-branch predictive gains hold across independent plastid datasets):** Across the 7 independent blind plant/plastome alignments, `v1.2.1` and `v1.11.0` will improve held-out predictive log-likelihood over `v1.2.0` on datasets with short median branch lengths (`< 0.005`), while remaining within tie-band or slightly varying on deeper-divergence alignments (`Diatom_Plastomes`, `Chloroplast47`).
4. **P4 (Non-zero split changes across releases):** Transitioning from `v1.2.0` → `v1.2.1` → `v1.11.0` will induce non-zero `nRF` split changes on a subset of short-branch clades even when predictive log-likelihood improves, underscoring why release notes should track both predictive fit and clade stability.
