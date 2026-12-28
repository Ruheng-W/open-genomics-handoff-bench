# SCANSION 1.7.1 called genes on all 18 standalone plasmids

**Non-Blind Longitudinal Release Re-Test** · 1.7.0 → 1.7.1 · 28 December 2026

On the same ten RefSeq assemblies, **both modes went from 8/18 standalone plasmids with no calls to 0/18**. Pooled exact-stop recall rose by 9.56 percentage points (pp) in universal and 10.71 pp in ab initio. Standalone recall improved in all ten assemblies in each mode.

The result depended on the input. With full assemblies, universal plasmid recall changed by only −0.08 pp. That small net change combines **13 more matches** among single-copy loci and **17 fewer** among loci with repeated protein translations.

[Archived retest](results/m1_retest_v171.json) · [Recomputed summary](results/retest_v171_summary.json) · [Original v1.1.3 report](https://github.com/Ruheng-W/open-genomics-handoff-bench/blob/08018c2501014c91123485d190fa81f400c868a0/REPORT_v1.1.3.md)

![Paired SCANSION results for three plasmid inputs, ten assembly-specific F1 gaps and six copy-count groups.](figures/fig4_m1_scansion_v170_vs_v171.png)

**Figure 4.** Circles show 1.7.0 and diamonds show 1.7.1. Panels A and C weight each reference coding sequence (CDS) equally. Panel B pairs releases within each assembly, with different horizontal scales by mode. The release order is the same throughout.

## A · Standalone recovery and input context

All rows use the same 5,137 plasmid reference CDS. “Alone” pools the scores from 18 separate runs. “Together” supplies all plasmids from one assembly in a single input without chromosomes. “Full” scores only the plasmid calls in a complete assembly. Changes use unrounded rates.

| Mode | Input | 1.7.0 matches (recall) | 1.7.1 matches (recall) | Change, pp |
|---|---|---:|---:|---:|
| Universal | Alone | 4,340 (84.49%) | 4,831 (94.04%) | +9.56 |
| Universal | Together | 4,569 (88.94%) | 4,842 (94.26%) | +5.31 |
| Universal | Full | 4,741 (92.29%) | 4,737 (92.21%) | −0.08 |
| Ab initio | Alone | 4,218 (82.11%) | 4,768 (92.82%) | +10.71 |
| Ab initio | Together | 4,466 (86.94%) | 4,772 (92.89%) | +5.96 |
| Ab initio | Full | 4,472 (87.05%) | 4,514 (87.87%) | +0.82 |

**Together versus full, by assembly.** On 1.7.1, universal recall was higher without chromosomes in 8/10 assemblies, lower in none and tied in two. The median paired difference was +3.99 pp. Ab initio had eight higher, two lower and no ties (median +5.50 pp). These comparisons cannot isolate a mechanism.

On 1.7.0, the corresponding higher-recall counts were 6/10 and 4/10 overall, or 6/6 and 4/6 conditional on nonzero output without chromosomes. Those six were exactly the multi-plasmid assemblies. On 1.7.1, all ten had nonzero output. Within the original six, the corresponding counts were 5/6 in each mode.

## B · Relative F1 on full assemblies

For each assembly, `D_g` is the SCANSION minus Pyrodigal 3.7.1 single exact-stop F1 difference on all plasmids, minus that same difference on the primary chromosome. Negative values favor the relative comparison on the chromosome. The [summary](results/retest_v171_summary.json) includes the archived Pyrodigal meta comparison and the smaller plasmid and GC-difference strata.

| Mode | Median 1.7.0, pp | Median 1.7.1, pp | Negative assemblies | Median within-assembly change, pp |
|---|---:|---:|---:|---:|
| Universal | −1.35 | −1.01 | 8/10 → 8/10 | −0.04 |
| Ab initio | −6.01 | −2.98 | 8/10 → 7/10 | +0.38 |

The median of the paired changes can differ from the change in medians. Universal `D_g` declined in six assemblies even as its cross-sectional median moved closer to zero. Reusing the panel makes this a descriptive comparison. The original unresolved P1 decision stands.

## C · Full-assembly recall by protein copy count

We counted identical translations of retained PGAP CDS across all replicons **within each assembly** before separating chromosome and plasmid loci. The copy count includes the locus itself. Chromosomes include secondary chromosomes. The ≥4 rows are subsets of ≥2. Only five assemblies contribute to each ≥4 row.

| Location | Copies | Reference CDS | Universal matches, 1.7.0 → 1.7.1 | Ab initio matches, 1.7.0 → 1.7.1 |
|---|---:|---:|---:|---:|
| Chromosomes | 1 | 35,998 | 35,085 → 35,071 | 34,792 → 34,760 |
| Chromosomes | ≥2 | 194 | 175 → 89 | 76 → 67 |
| Chromosomes | ≥4 | 94 | 90 → 10 | 9 → 9 |
| Plasmids | 1 | 5,016 | 4,628 → 4,641 | 4,382 → 4,422 |
| Plasmids | ≥2 | 121 | 113 → 96 | 90 → 92 |
| Plasmids | ≥4 | 32 | 29 → 13 | 12 → 12 |

At ≥4 copies, universal recall fell from **95.7% to 10.6%** on chromosomes and **90.6% to 40.6%** on plasmids. Single-copy plasmid recall rose from 92.3% to 92.5%. Ab initio recall was already low in the ≥4 groups and stayed at 9/94 and 12/32.

The [SCANSION 1.7.1 release notes](https://github.com/openevidence/scansion/releases/tag/v1.7.1) describe a trade-off from applying `dispersed_rep_mask` in universal mode. The pattern here is consistent with that account. Protein identity does not measure mask exposure, and the versions differ in several ways. We did not ablate the mask or determine why any individual call changed. Three translations containing an ambiguous residue or internal stop were compared literally.

**Post hoc sensitivity.** One assembly (`GCF_000146165.2`) supplied 65 of 94 chromosomal loci at ≥4 copies. Omitting it leaves a decrease in universal matches on chromosomes (26/29 → 4/29) and plasmids (18/21 → 10/21). Loci from the same assembly share context.

## Checks and limits

- **Controls.** With spiked native intergenic regions (124 regions, 158,818 bp), calls changed from 24 to 4 in ab initio and stayed at 1 in universal. On spiked dinucleotide shuffles (481,983 bp), the counts were 5 → 4 and 0 → 0, respectively. Both standalone controls returned zero calls in both modes and releases. Intergenic regions may contain unannotated genes.
- **Invariance.** Each release preserved exact call multisets in 18/18 comparisons across three assemblies, two modes and three transformations (record order, plasmid reverse complementation and both).
- **Threshold nesting.** For each mode, 0/3 assemblies passed in 1.7.0 and 3/3 passed in 1.7.1. We checked multiset inclusion of CDS coordinates and strand as `--fdr` increased from 0.01 to 0.05 to 0.10. Equality counts as nested. Universal 1.7.1 returned identical multisets across all three thresholds on each checked assembly. Neither nesting nor these controls establishes false discovery rate calibration.
- **Reference and replay.** All ten recorded sequence and annotation SHA-256 pairs match the [original archive](results/m1_blind_v113.json). The 1.7.0 replay matched the archived scores and isolation checks with maximum absolute difference **0.0**. The same [scoring rules](manifests/cohort_spec_v1.1.3.json) retained 41,329 CDS after excluding 835 groups spanning 908 intervals. Exact stops match one-to-one, with neutral predictions excluded. PGAP annotation is an imperfect reference. This comparison does not evaluate resistance genes or clinical performance.

## Reproduce the summary and figure offline

From the repository root, use Python 3.12. The first command needs only the standard library. Rendering used Matplotlib 3.10.8, NumPy 2.4.4 and Pillow 12.2.0. Fonts and graphics libraries can affect PNG bytes. Run the byte check before rewriting outputs.

```sh
python3.12 -B scripts/render_v171_followup.py --audit-only
python3.12 -B scripts/render_v171_followup.py --check
python3.12 -B scripts/test_render_v171_followup.py
python3.12 -B scripts/render_v171_followup.py
```

The [renderer](scripts/render_v171_followup.py) verifies five file digests and reconstructs counts, contrasts and threshold checks from the saved records independently of the [retest runner](scripts/m1_retest_v171.py). The archive contains per-assembly statistics and multiset differences. The offline audit cannot independently reconstruct individual calls, protein assignments or input file bytes.

**Disclosure.** Ruheng Wang authorized the delegated re-test and publication. Under his direction, AI assistants prepared and executed the comparison, audited the results and drafted this report. The investigator has contributed to SCANSION. The original benchmark was frozen locally without public preregistration or an independent timestamp. This follow-up reused known results and did not revise the original protocol or its decisions.
