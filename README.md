# Open Genomics Handoff Benchmark (`open-genomics-handoff-bench`)

- **Principal Investigator / Owner:** Ruheng Wang (`@Ruheng-W`)
- **Public release v1.1.3** · [Read the report](REPORT_v1.1.3.md) or [download the derived summary](results/report_summary_v113.json). Module 1 covers ten bacterial assemblies with SCANSION 1.7.0 and PARALLAX 0.21.0. Module 2 compares three historical CLADON releases on seven alignments.
- **Frozen Protocol:** [PROTOCOL_v1.1.3.md](PROTOCOL_v1.1.3.md) (supersedes archived v1.0, v1.1, v1.1.1, and v1.1.2)
- **Frozen Cohort Manifest:** [manifests/cohort_spec_v1.1.3.json](manifests/cohort_spec_v1.1.3.json)
- **Executable Adjudication Engine:** [scripts/decide.py](scripts/decide.py)

## Follow-up · SCANSION 1.7.0, 1.7.1 and 1.7.3

[Non-blind three-release comparison](FOLLOWUP_SCANSION_v1.7.3.md) · [Figure 5](figures/fig5_m1_scansion_v170_v171_v173.png) · [Recomputed summary](results/retest_v173_summary.json)

## Follow-up · SCANSION 1.7.0 to 1.7.1

[Non-blind comparison and Figure 4](FOLLOWUP_SCANSION_v1.7.1.md) · [Recomputed summary](results/retest_v171_summary.json)

On the same ten assemblies, standalone plasmids with zero calls fell from 8/18 to 0/18 in both modes. Universal recall on full assemblies declined among loci with at least four identical protein translations. The [original v1.1.3 release](https://github.com/Ruheng-W/open-genomics-handoff-bench/releases/tag/v1.1.3) remains unchanged.

## Reproduce the report offline

The [reporting script](scripts/render_report.py) uses only the frozen cohort manifest and four results files. No sequence downloads or original pipeline installations are needed. See the [report](REPORT_v1.1.3.md#reproduction-and-disclosures) for the rendering environment and limitations.

```sh
python3.12 -B scripts/render_report.py --audit-only
python3.12 -B scripts/render_report.py
python3.12 -B scripts/render_report.py --check
```

## Scope & Scientific Question

Evaluates **tool-to-tool handoffs** and **cross-release stability** across pinned zero-tuning bioinformatics releases (`scansion==1.7.0`, `parallax-align==0.21.0`, `panbiota==0.3.0`, `cladon==1.2.0/1.2.1/1.11.0`, `pyrodigal==3.7.1`) using independent public genomes and DNA alignments:

1. **Module 1 (Prokaryotic Gene Calling → Protein Homology Search Handoff):** 10-genome multi-replicon RefSeq bacterial convenience cohort (**5 clades**, `31.0%–69.0%` metadata GC, 0% genus/accession overlap with prior studies or pinned READMEs), comparing `scansion 1.7.0` (`--model ab-initio` [no pretrained weights] and `universal` [default pretrained]) vs `pyrodigal 3.7.1` (`meta=False`/`meta=True`), neutral-excluded primary RefSeq/PGAP scoring (`F1=0.0` on zero-TP/zero-pred strata), three-input plasmid isolation (`single_plasmid`, `all_plasmids_no_chr`, `full_assembly`), spiked/standalone negative controls, separated invariance audits, and cluster-aware genome-level `PARALLAX 0.21.0` whole vs 10 kb-tiled `tblastn` 1-HSP censoring inference (`max_target_seqs=250`, strand+frame-exact; cross-genome independence under shared `DB_{-g}` treated explicitly as a working assumption).
2. **Module 2 (Cross-Release DNA Phylogeny Predictive Fit & Clade Stability):** 7 unauthenticated permanent-DOI Zenodo/Dryad DNA alignments (plant plastomes, red algal plastome, and *Rickettsia* bacterial core genome), comparing `cladon 1.2.0`, `1.2.1`, and `1.11.0` (`PathML`) via a numerically guarded `scipy.linalg.expm` scorer (`<1e-6` nats train parity + finite test + `var+inv` additivity; hard pre-blind synthetic parity abort gate), training-only RC/taxon-order mapping, step=1 direct+RC exact repeat masking (`>=100 bp`, including adjacent self-palindromes `>=200 bp`), exact `int(i*L//K)` blocking (`K=5` primary, `K=10` sensitivity, `+1`-col shift jitter check; missing jitter → `UNSCORABLE`, pair-specific eligibility for all-short `v1.11.0 - v1.2.0` tallies), pruned deduplicated `nRF` (`>=4` unique leaves), parsimony-informative active-column-displayed incompatible `4/5` block-stable splits (requiring `>=1` repeated ACGT state `count>=2` on EACH side plus disjoint base sets), and descriptive uncollapsed + collapsed-0.95 quartets.

## Non-Blind Pilot Calibration Summary (Kept Separate From Blind Runs)

Historical non-blind numerical-engine pilot runs ([results/m1_pilot_v111.json](results/m1_pilot_v111.json), [results/m2_pilot_v111.json](results/m2_pilot_v111.json)) are preserved unmodified and re-adjudicated under `v1.1.3` ([results/pilot_verdicts_v113.json](results/pilot_verdicts_v113.json)), emitting `NOT EVALUABLE` / `DESCRIPTIVE_ONLY` across all P1–P4:

### Module 1 Rehearsal: 2 Non-Blind Ledger Genomes (Cross-Genome `DB_{-g}`, `2` Threads, `3,141.4s`)
| Genome (Non-Blind Control) | Caller | Primary Chr F1 | Plasmid All F1 | `D_g` vs `Pyrodigal single` | Single-Plasmid Zero-Call Exits | All-Plasmids-No-Chr vs Full Recall |
|---|---|---:|---:|---:|---:|---:|
| *S. enterica* LT2 (`GCF_000006945.2`, `1` plasmid `94 kb`) | `scansion ab-initio` | `0.9528` | `0.8465` | `-0.0182` | `0/1` | `71.6%` vs `89.2%` |
| *S. enterica* LT2 (`GCF_000006945.2`, `1` plasmid `94 kb`) | `scansion universal` | `0.9700` | `0.8614` | `-0.0205` | `0/1` | `82.4%` vs `85.3%` |
| *K. pneumoniae* HS11286 (`GCF_000240185.1`, `6` plasmids incl. `NC_016839.1`) | `scansion ab-initio` | `0.9441` | `0.7513` | `-0.1226` | `6/6` | `76.0%` vs `62.6%` |
| *K. pneumoniae* HS11286 (`GCF_000240185.1`, `6` plasmids incl. `NC_016839.1`) | `scansion universal` | `0.9544` | `0.8624` | `-0.0218` | `6/6` | `79.9%` vs `76.5%` |

- Rehearsal `P2` cluster-aware genome-level contrast $\Delta R_g = \text{rate}_{\text{cr}} - \text{rate}_{\text{nc}}$ (`0` queries at `max_target_seqs=250`): `universal` `+0.3944` (LT2) / `+0.1840` (HS11286); `ab-initio` `+0.4942` (LT2) / `+0.3477` (HS11286). Rehearsal only — not blind evidence. *(Note: pilot laptop wall times under shared background QoS are engineering diagnostics only and vary ~3× across runs; not reported as speed benchmarks.)*
- `panbiota==0.3.0`: `pb.annotate` OK; `pb.index_proteins` reproduced known upstream `openevidence/panbiota#15`.

### Module 2 Calibration: Parser Rehearsal, Synthetic Controls & `Banksia_PosCtrl` (`2` Threads, `807.5s`)
| CLADON Release | Stock vs Snapshot Wheel Parity | Synthetic Train (`did_rc`) / 500-Site Unguarded Held-Out Diff | Divergent `40×15kb` Single Fit | `Banksia` `K=5` Shift+1 Jitter (`/site`) | `Banksia` `K=5` / `K=10` `ΔLL` vs `v1.2.0` | `Banksia` `4/5` Stable Splits (Dedup `45` Leaves) |
|---|---|---|---:|---:|---:|---:|
| `1.2.0` (`v12x`) | Bit-exact (`0.00e+00`) | `1.60e-10` (`False`) / `6.82e-13` | `21.96s` | `7.65e-4` | baseline | `1` |
| `1.2.1` (`v12x`) | Bit-exact (`0.00e+00`) | `6.18e-11` (`False`) / `1.14e-12` | `21.29s` | `1.72e-6` | `+1,271.97` / `+1,419.65` | `19` |
| `1.11.0` (`PathML`) | Bit-exact (`0.00e+00`) | `2.18e-11` (`True`) / `1.36e-12` | `0.74s` | `1.78e-6` | `+1,258.31` / `+1,424.50` | `18` |

## Reproduction Commands

Requires Python 3.11 or 3.12 (`onnxruntime` wheel support), `curl`, and a C++20 compiler:

```bash
# Offline unit tests for all v1.1.3 statistical/parsing/adjudication/synthetic-gate guards:
python3.12 scripts/test_v113_guards.py

# Non-blind pilot rehearsal (safe pre-unblinding):
python3.12 scripts/m1_runner.py --mode dryrun --threads 2 --work-dir ./work_m1 --out-json results/m1_pilot_v113.json
python3.12 scripts/m2_runner.py --mode dryrun --omp-threads 2 --work-dir ./work_m2 --out-json results/m2_pilot_v113.json
python3.12 scripts/decide.py --m1-json results/m1_pilot_v113.json --m2-json results/m2_pilot_v113.json --out-json results/pilot_verdicts_v113.json

# Blind holdout execution (requires pasting the frozen PROTOCOL_v1.1.3.md SHA-256 recorded in the local freeze commit):
FROZEN_SHA="<PASTE_FROZEN_PROTOCOL_V1_1_3_SHA256>"
python3.12 scripts/m1_runner.py --mode blind --approved-protocol-sha256 "$FROZEN_SHA" --threads 2 --work-dir ./work_m1 --out-json results/m1_blind_v113.json
python3.12 scripts/m2_runner.py --mode blind --approved-protocol-sha256 "$FROZEN_SHA" --omp-threads 2 --work-dir ./work_m2 --out-json results/m2_blind_v113.json
python3.12 scripts/decide.py --m1-json results/m1_blind_v113.json --m2-json results/m2_blind_v113.json --out-json results/blind_verdicts_v113.json
```

## Disclosures

- **Delegation and AI assistance** · Ruheng Wang authorized this delegated public release on 2026-12-27. Under his direction, AI assistants prepared and audited the protocol, executed the benchmark, and drafted and checked the report and release package. The team froze the protocol locally under delegated authorization before accessing the holdout data, without public preregistration or an independent timestamp. The investigator did not conduct a line-by-line review before unblinding or before release. The local freeze at `2026-12-26T05:13:00Z` records the earlier review plan. This disclosure describes the release as carried out. The original protocol and results remain unchanged.
- **Competing-Interests Disclosure:** Ruheng Wang (`@Ruheng-W`) is an active external open-source contributor to the OpenEvidence repositories evaluated here (`scansion#1`, `cladon#2` credited in `cladon v1.2.1`, 12 merged PRs including `cladon#1`, and open PRs `scansion#12`, `cladon#19`, `parallax#33`). Because `parallax#33` previously identified order-dependence bugs in `--fast` kernels, Module 1 invariance checks are declared as non-blind contract audits.

## License and data sources

The original code and scripts in this repository are available under the [MIT License](LICENSE). The [cohort manifest](manifests/cohort_spec_v1.1.3.json) and results summarize public records identified by RefSeq accessions and Zenodo or Dryad identifiers. The repository contains no raw external sequence files. Please cite the original data deposits when using those data. The software license does not relicense third-party datasets or tools.
