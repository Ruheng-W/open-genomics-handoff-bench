# SCANSION 1.7.3 · Non-blind longitudinal follow-up

**Universal mode regained some of the high-copy matches lost in 1.7.1.** On full assemblies, exact-stop matches among plasmid coding sequences (CDS) with at least four identical protein translations went from **29/32 → 13/32 → 25/32** across 1.7.0, 1.7.1 and 1.7.3. Chromosomal matches in the same copy group went from **90/94 → 10/94 → 49/94**. Five assemblies contributed to each of these two groups.

Both modes retained the improvement on standalone plasmids. **Zero-call runs stayed at 0/18** in 1.7.3. Input context still mattered. In universal mode, pooling each assembly’s plasmids without its chromosomes gave higher plasmid recall than the full assembly in 8/10 cases and tied in two.

[Figure 5](figures/fig5_m1_scansion_v170_v171_v173.png) · [Run record](results/m1_retest_v173.json) · [Recomputed summary](results/retest_v173_summary.json) · [Earlier re-test](FOLLOWUP_SCANSION_v1.7.1.md) · [Frozen benchmark](https://github.com/Ruheng-W/open-genomics-handoff-bench/tree/v1.1.3)

We reused the original ten bacterial RefSeq/PGAP assemblies. Only 1.7.3 ran in this follow-up. The two earlier arms come from [the archived comparison](results/m1_retest_v171.json). All comparisons are descriptive. We did not run 1.7.2, isolate a code change or identify individual loci regained between 1.7.1 and 1.7.3.

![Figure 5. Universal high-copy recall rebounded in 1.7.3. Standalone zero-call counts remained zero in both modes. The median relative plasmid F1 gap was −0.84 pp in universal mode and −4.33 pp in ab initio mode.](figures/fig5_m1_scansion_v170_v171_v173.png)

**Reading Figure 5.** Within each row, circles, squares and diamonds show 1.7.0, 1.7.1 and 1.7.3. Horizontal position gives the value. Vertical offsets separate overlapping dots. Axes differ by metric and the P1 scale differs between modes. Panels A and B pool CDS for recall. The gap in B and the summaries in C weight assemblies equally. All differences use unrounded values. “pp” means percentage points.

## A · Copy count within each assembly

We counted identical translations among all retained reference CDS within an assembly before separating chromosomes and plasmids. The count includes the locus itself. Chromosomes include secondary chromosomes. The 2–3 group uses the earlier ≥2 counts minus the ≥4 counts for both matches and reference totals. The three groups are disjoint.

| Full assembly | Copies | Reference CDS | Universal matches, 1.7.0 → 1.7.1 → 1.7.3 | Ab initio matches, same order |
|---|---:|---:|---:|---:|
| Chromosomes | 1 | 35,998 | 35,085 → 35,071 → 35,078 | 34,792 → 34,760 → 34,757 |
| Chromosomes | 2–3 | 100 | 85 → 79 → 83 | 67 → 58 → 57 |
| Chromosomes | ≥4 | 94 | 90 → 10 → 49 | 9 → 9 → 9 |
| Plasmids | 1 | 5,016 | 4,628 → 4,641 → 4,643 | 4,382 → 4,422 → 4,422 |
| Plasmids | 2–3 | 89 | 84 → 83 → 84 | 78 → 80 → 78 |
| Plasmids | ≥4 | 32 | 29 → 13 → 25 | 12 → 12 → 12 |

**Post hoc sensitivity.** One assembly, `GCF_000146165.2`, supplied 65/94 high-copy chromosomal loci and 11/32 high-copy plasmid loci. Its universal chromosomal matches were 64 → 6 → 24. Removing that assembly leaves nine assemblies, four contributing loci to each high-copy group.

| Remaining ≥4-copy loci | Universal matches | Ab initio matches |
|---|---:|---:|
| Chromosomes | 26/29 → 4/29 → 25/29 | 3/29 → 3/29 → 3/29 |
| Plasmids | 18/21 → 10/21 → 19/21 | 9/21 → 9/21 → 9/21 |

The universal rebound persists in this subset. The remaining 1.7.3 shortfall versus 1.7.0 on chromosomes is concentrated in the omitted assembly. On plasmids the comparison with 1.7.0 changes direction after omission. Loci share assembly context. Identical protein translations are a descriptive proxy for copy number and do not identify which loci an internal repeat filter acted on.

## B · Standalone plasmids and chromosome presence

“Alone” pools 18 separate plasmid runs. “Together” uses each assembly’s plasmids in one input without chromosomes. “Full” scores the plasmid portion of the complete assembly. For four assemblies with a single plasmid, “together” reuses the standalone result. Every recall cell below has **5,137** reference CDS.

| Mode and input | 1.7.0 matches (recall) | 1.7.1 matches (recall) | 1.7.3 matches (recall) |
|---|---:|---:|---:|
| Universal · alone | 4,340 (84.49%) | 4,831 (94.04%) | 4,836 (94.14%) |
| Universal · together | 4,569 (88.94%) | 4,842 (94.26%) | 4,848 (94.37%) |
| Universal · full | 4,741 (92.29%) | 4,737 (92.21%) | 4,752 (92.51%) |
| Ab initio · alone | 4,218 (82.11%) | 4,768 (92.82%) | 4,768 (92.82%) |
| Ab initio · together | 4,466 (86.94%) | 4,772 (92.89%) | 4,772 (92.89%) |
| Ab initio · full | 4,472 (87.05%) | 4,514 (87.87%) | 4,512 (87.83%) |

Standalone zero-call counts were 8/18 → 0/18 → 0/18 in both modes. For each assembly we subtracted full-input plasmid recall from together-input recall. Each cell gives **higher / tied / lower** for together, followed by the median paired difference.

| Mode and subset | 1.7.0 | 1.7.1 | 1.7.3 |
|---|---:|---:|---:|
| Universal · all 10 | 6 / 0 / 4 · +0.50 pp | 8 / 2 / 0 · +3.99 pp | 8 / 2 / 0 · +3.67 pp |
| Universal · 6 multi-plasmid | 6 / 0 / 0 · +2.51 pp | 5 / 1 / 0 · +2.54 pp | 5 / 1 / 0 · +2.54 pp |
| Ab initio · all 10 | 4 / 0 / 6 · −0.38 pp | 8 / 0 / 2 · +5.50 pp | 8 / 0 / 2 · +7.68 pp |
| Ab initio · 6 multi-plasmid | 4 / 0 / 2 · +3.50 pp | 5 / 0 / 1 · +3.43 pp | 5 / 0 / 1 · +3.43 pp |

In 1.7.0, conditioning on nonzero together output selects exactly the six multi-plasmid assemblies. In both later releases all ten had nonzero output. These contrasts describe input dependence. They cannot establish its cause.

## C · Full assemblies and relative F1

For each assembly, P1 uses **D<sub>g</sub> = (plasmid F1 − primary chromosome F1) for SCANSION minus the same difference for Pyrodigal single**. A negative value means SCANSION has a less favorable plasmid-to-chromosome contrast than that comparator. The primary comparison uses the same archived Pyrodigal 3.7.1 scores in every release. These are exact-stop F1 scores, with one-to-one matching and the original neutral exclusions.

| Metric | Universal, 1.7.0 → 1.7.1 → 1.7.3 | Ab initio, same order |
|---|---:|---:|
| Median all-plasmid F1, 10 assemblies | 93.14% → 93.55% → 93.96% | 87.70% → 89.09% → 89.09% |
| Median plasmid F1 at absolute GC difference ≥3 pp, 4 assemblies | 89.27% → 90.06% → 90.40% | 81.33% → 85.25% → 85.25% |
| Median P1 D<sub>g</sub>, 10 assemblies | −1.35 → −1.01 → −0.84 pp | −6.01 → −2.98 → −4.33 pp |
| Negative P1 gaps | 8/10 → 8/10 → 9/10 | 8/10 → 7/10 → 7/10 |
| Median P1b D<sub>g</sub>, 3 eligible assemblies | −4.65 → −3.00 → −2.33 pp | −13.78 → −12.92 → −12.92 pp |

The GC row in Figure 5 uses all four assemblies with qualifying plasmid CDS (487 loci). The ≥3 pp threshold compares each plasmid with its assembly’s primary chromosome. P1b requires at least 20 reference CDS on both sides. The 10 qualifying loci in `GCF_000218855.1` fall below that minimum, leaving 477 across three assemblies. The eligible-only F1 medians are 89.66% → 90.64% → 91.33% in universal mode and 80.84% → 82.03% → 82.03% in ab initio mode.

### Why the medians and signs moved differently

From 1.7.1 to 1.7.3 the **median within-assembly change was 0.00 pp in both modes**. Universal had three increases, five ties and two decreases. Ab initio had two increases, seven ties and one decrease. Each release median averages sorted ranks five and six. Those ranks explain the different changes in the release medians.

- **Ab initio.** `GCF_000014445.1` stayed fifth. Among its 46 plasmid references, matches changed from 36 to 34 and effective predictions from 43 to 41. Plasmid F1 fell from 80.899% to 78.161%, while primary chromosome F1 fell just 0.026 pp. Its D<sub>g</sub> went from −3.587 to −6.299 pp. The sixth value, `GCF_003324715.1`, stayed at −2.365 pp. Half of the fifth value’s change accounts for the −1.356 pp change in the median.
- **Universal.** The fifth value, `GCF_003324715.1`, rose from −1.453 to −1.114 pp. The sixth, `GCF_003176835.1`, stayed at −0.566 pp. This moved the median up 0.170 pp. Separately, `GCF_037023865.1` crossed from +0.116 to −0.004 pp. Its plasmid F1 rose 0.110 pp, while its primary chromosome F1 rose 0.230 pp. That small crossing added the ninth negative value.

## Checks and limits

**Threshold nesting.** We compared CDS coordinate-and-strand multisets on three prespecified assemblies in each mode. Each mode passed on 0/3 → 3/3 → 3/3 assemblies. The 1.7.3 counts below are in ascending order of `--fdr`, from 0.01 through 0.05 to 0.10. Neither adjacent transition lost a call on any checked assembly. Thus the universal multisets were equal across thresholds, and ab initio had strict inclusion at each step. Nesting alone cannot establish FDR calibration.

| Assembly | Universal | Ab initio |
|---|---:|---:|
| GCF_000218855.1 | 3,803 → 3,803 → 3,803 | 3,810 → 3,854 → 3,890 |
| GCF_000092025.1 | 5,105 → 5,105 → 5,105 | 4,967 → 5,043 → 5,079 |
| GCF_020546685.1 | 3,099 → 3,099 → 3,099 | 3,030 → 3,043 → 3,045 |

- **Control calls.** On spiked dinucleotide shuffles (481,983 bp), counts were 0 → 0 → 0 in universal mode and 5 → 4 → 4 in ab initio. On 124 spiked native intergenic intervals (158,818 bp), counts were 1 → 1 → 1 and 24 → 4 → 4, respectively. Standalone controls yielded zero calls throughout. Intergenic annotation is incomplete, so those counts are descriptive.
- **Invariance.** All 18 comparisons per release preserved the call multiset exactly (Jaccard 1.0). We checked both modes on three assemblies under order reversal, plasmid reverse complementation and their combination.
- **Input and format checks.** All 20 recorded FASTA and GFF SHA-256 values agree across the two archives and the 1.7.3 receipt. There were zero lowercase bases among 45,447,312 input bases. This panel cannot test mixed-case masking. Across 138 new GFF3 file receipts, 302,280 CDS rows corresponded to 302,280 transcripts, with no split transcripts. The historical row-based parser therefore counted one row per transcript on these outputs.
- **Replay and scope.** The earlier 1.7.0 replay had maximum absolute drift 0.0 against the frozen scores and isolation measures. The saved 1.7.0 and 1.7.1 arms agree exactly with the prior archive, including reconstructed disjoint copy counts. The same 41,329 reference CDS remain after excluding 835 groups spanning 908 intervals. PGAP is an annotation reference, and this selected panel has no clinical or resistance-specific endpoint. The original P1 verdict remains unresolved.

## Reproduce the audit offline

From the repository root, use Python 3.12. The first command uses only the standard library. Rendering used Matplotlib 3.10.8, NumPy 2.4.4 and Pillow 12.2.0. Font and graphics library differences can change PNG bytes.

```sh
python3.12 -B scripts/render_v173_followup.py --audit-only
python3.12 -B scripts/render_v173_followup.py --check
python3.12 -B scripts/test_render_v173_followup.py
python3.12 -B scripts/render_v173_followup.py
```

The [offline verifier](scripts/render_v173_followup.py) checks eight file digests, including both archived input records and the new receipt. It reconstructs the summaries and checks the paired arithmetic without importing the [experiment runner](scripts/m1_retest_v173.py). The archive contains counts and multiset differences. Independent recovery of raw calls, individual protein assignments or sequence-file hashes from source bytes would require those original files.

**Disclosure.** Ruheng Wang authorized the delegated re-test and public release. Under his direction, AI assistants prepared and executed the comparison, audited the results and drafted the report. The investigator has contributed to SCANSION. The original protocol was frozen locally without public preregistration or an independent timestamp. This non-blind follow-up used known results and leaves the frozen protocol and its decisions unchanged.
