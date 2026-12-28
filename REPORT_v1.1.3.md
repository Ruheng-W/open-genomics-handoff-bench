# Plasmid gene calls and downstream recovery in ten bacterial assemblies

**Open Genomics Handoff Benchmark · v1.1.3 · Public release authorized 2026-12-27**

SCANSION 1.7.0 universal made **zero calls on spiked shuffled controls and one call on spiked intergenic controls**. Both modes preserved the complete call multiset in three assembly checks. Input context still mattered. When run separately, the same **8 of 18 plasmids** received no calls in either mode. The comparative plasmid F1 result remained unresolved.

Among missed reference loci, PARALLAX 0.21.0 showed a larger net recovery gain from tiling when loci on a replicon shared the same best target. The median difference was **+32.24 percentage points** for universal and **+29.10** for ab initio. Both passed the frozen P2 rule. Removing any one genome preserved the direction, while eight of ten omissions raised the universal p-value above 0.05.

## Module 1 · Genome-level evidence

The holdout is a convenience sample of ten public multi-replicon RefSeq assemblies spanning five clades. The genome is the unit of inference. Exact two-sided sign tests omit ties and use a nominal 0.05 cutoff per frozen comparison. The two modes use the same assemblies. Their tests are correlated and have no family-wise error adjustment. Results describe these pinned releases and this sample. They do not establish clinical utility or antimicrobial resistance performance.

### Reference, controls and invariance

The reference contained **41,329** retained coding sequences (CDS) with `WP_` identifiers across all ten assemblies. The scorer excluded 835 annotation groups covering 908 intervals. RefSeq/PGAP annotation supplies a reference with its own errors and ascertainment biases. The primary score uses one-to-one exact-stop matches and excludes predictions assigned to neutral intervals under the [frozen matching rules](manifests/cohort_spec_v1.1.3.json). A zero-call result on a nonempty reference scores zero F1.

| Control calls across ten assemblies | SCANSION universal | SCANSION ab initio | Pyrodigal single |
|---|---:|---:|---:|
| Spiked dinucleotide shuffles · 481,983 bp | 0 | 5 | 100 |
| Spiked native intergenic regions · 124 regions, 158,818 bp | 1 | 24 | 85 |
| Standalone shuffles | 0 | 0 | — |
| Standalone intergenic regions | 0 | 0 | — |

Pyrodigal 3.7.1 single was evaluated only in host context for these controls. Intergenic regions can contain unannotated genes. These are **control calls**, and the counts cannot establish false discovery rate calibration. The separate reversed-protein check returned hits for 37 of 41,327 queries.

The **non-blind contract audit** covered three prespecified assemblies. Changing record order, reverse-complementing plasmids, and combining both transformations preserved call multisets in both modes (18/18 comparisons, each Jaccard 1). This evidence covers those transformations and inputs only. All ten primary genome records were scorable. A separate panbiota 0.3.0 annotation check passed while its protein-index check returned the known `chunk_size` TypeError recorded in [the run](results/m1_blind_v113.json).

### P1 · Relative plasmid F1

For each genome, subtract Pyrodigal single exact-stop F1 from SCANSION F1 on plasmids. Subtract the corresponding difference on the primary chromosome to obtain *D*<sub>g</sub>. A negative value means the relative comparison was less favorable on plasmids. It can occur even when both absolute F1 values are high. Each included stratum and its chromosome needed at least 20 reference CDS.

| Stratum | Universal median, pp | Ab initio median, pp | Negative per mode | Exact p per mode | Frozen decision |
|---|---:|---:|---:|---:|---|
| P1 · All plasmids | −1.35 | −6.01 | 8/10 | 0.1094 | Unresolved |
| P1a · Plasmids under 200 kb | −2.31 | −6.01 | 6/8 | 0.2891 | Unresolved |
| P1b · Absolute GC difference ≥3 pp | −4.65 | −13.78 | 3/3 | — | Descriptive only |

The two 8/10 counts include different sets of genomes. With ten non-tied observations, nine matching signs are needed to pass the two-sided threshold. The data leave both the population frequency and magnitude uncertain. For P1, retaining neutral predictions yielded medians of −0.19 and −5.86 pp. Using Pyrodigal meta instead gave −1.43 and −6.80 pp, respectively. P1b could never reach the required six eligible genomes under the frozen cohort design.

![Per-assembly relative F1 differences and matched plasmid recall under three inputs.](figures/fig1_m1_plasmid_handoff.png)

**Figure 1.** Panel A shows the difference of F1 differences. Panel B uses exact-stop recall on the same reference plasmids for all three inputs. Single pools the detected and reference counts across individual plasmid runs within each genome.

Without chromosomes, combined plasmid recall exceeded full-assembly recall in **6/10 universal** and **4/10 ab initio** comparisons. Restricting to nonzero combined output gives **6/6** and **4/6**. Those six assemblies are exactly the multi-plasmid assemblies. Each of the four single-plasmid assemblies returned zero calls without the chromosome. Conditioning on output therefore changes sample composition. This comparison alone cannot attribute the change to one biological or software mechanism.

### P2 · Paired recovery among missed loci

The reference set `H_ref` comprises 32,286 annotated loci with a PARALLAX protein hit against the other nine genomes. The same search system defines eligibility and contributes to recovery, so this is an internal handoff comparison with ascertainment bias. Independent homology truth remains unmeasured. The primary comparison spans **all replicons**, including chromosomes. It is specific to [PARALLAX 0.21.0](https://github.com/openevidence/parallax/releases/tag/v0.21.0). The later [1.3.0 release](https://github.com/openevidence/parallax/releases/tag/v1.3.0) was outside the study.

A locus is in the prespecified risk group when more than one `H_ref` locus on its replicon shares the same best target. Classification uses the full reference set before restricting to missed loci. Recovery required matching strand and reading frame with at least 50% reference overlap. Within each group, net gain equals (tiled only − whole only) divided by all missed loci. The per-genome contrast ΔR<sub>g</sub> subtracts the other group's gain from the risk group's gain.

| Mode | Positive / negative / tied genomes | Median ΔR, pp | Two-sided p | Frozen decision |
|---|---:|---:|---:|---|
| Universal | 8 / 1 / 1 | +32.24 | 0.03906 | Supported |
| Ab initio | 9 / 1 / 0 | +29.10 | 0.02148 | Supported |

![Paired recovery differences, both ten-omission sign-test series and four descriptive two-by-two tables.](figures/fig2_m1_p2_parallax_tiling.png)

**Figure 2.** Each row in B omits the genome at left. C lists all four cells of each paired 2×2 table. Universal had 57 risk and 280 other missed loci, compared with 215 and 545 for ab initio. Each mode conditions on its own missed set. Pooled counts and McNemar tests are descriptive only. Reference databases overlap across genomes, so independence for the sign tests is a working assumption.

**Post hoc sensitivity.** All ten leave-one-out medians remained positive, ranging from +27.50 to +36.97 pp for universal and +23.60 to +34.61 pp for ab initio. Universal p-values were 0.07031 eight times, 0.03906 once and 0.00781 once. Ab initio yielded 0.03906 nine times and 0.00391 once. The single negative genome in both modes had just one missed risk-group locus.

Only `GCF_037023865.1` had tiled queries reaching the 250-target cap (seven, with zero whole queries at cap throughout). Omitting it gave p = 0.07031 and 0.03906, respectively. Seven other omissions produced the same universal p-value. Separately, every genome had reference protein queries at cap (1,122 total). These counts cannot identify which recoveries would change without truncation. P2 supports an association under the frozen rule. A causal effect of a particular search limit remains unestablished.

## Module 2 · Historical CLADON comparisons

This separate analysis covers 1.2.0, 1.2.1 and 1.11.0 only. [CLADON 1.17.0](https://github.com/openevidence/cladon/releases/tag/v1.17.0) was available at report preparation and was never tested here. These results cannot determine the behavior of current software.

### P3 · Predictive retention was not evaluable

Seven alignments passed scoring. Only **two** met the frozen median pairwise ACGT p-distance criterion **<0.01**. Both showed a 1.2.1 gain over 1.2.0. Retention required at least three such datasets. Vanilla plastome (0.004832) failed retention. Chloroplast47 (0.000857) remained unresolved. Comparing 1.11.0 directly against 1.2.0 gave one loss and one win. Outside the short stratum, 1.11.0 won against both earlier releases on three of five alignments. That count is descriptive.

We used contiguous held-out blocks, including invariant sites, with five folds primary and ten as sensitivity. Training folds determined the fit and orientation. A win requires a positive per-site difference beyond the pair-specific band at both block counts. The band is the larger of 0.0001 nats/site and the two absolute per-site changes after shifting internal five-fold boundaries by one column. Comparisons use total test log likelihood divided by total tested sites. Folds share training data and supply no independent dataset replicates.

![All three historical contrasts on seven alignments and the Vanilla block profile under masking and without masking.](figures/fig3_m2_cladon_historical.png)

**Figure 3.** A reports 1,000 times the per-site log-likelihood difference. B gives raw differences in nats for each held-out block in order. Shade groups correspond to the joint K=5 and K=10 decision in A and the sign of each block difference in B.

**Vanilla has a repeat-mask-sensitive terminal-block loss.** The frozen exact consensus scan marked 62,640 of 161,656 retained columns (38.75%) across direct and reverse-complement repeat runs, leaving 99,016. The scan does not establish genomic region boundaries or repeat origin. The final masked block accounts for the net loss, with a small positive sum over the other blocks.

| 1.11.0 minus 1.2.1, nats | All blocks | Final block | Other blocks combined |
|---|---:|---:|---:|
| Masked K=5 | −14,991.44 | −15,002.51 | +11.07 |
| Masked K=10 | −14,952.97 | −14,970.72 | +17.75 |
| Unmasked K=5 | +778.07 | +9.57 | +768.50 |

The two masked terminal blocks overlap. The unmasked analysis changes both site membership and block boundaries. A one-column shift changed the 1.2.1 score by 0.03533 nats/site. The stored Newicks also show 19 lengths printed at 10⁻⁷ in the final 1.11.0 fits and in some earlier folds. That observation cannot establish branch-floor causality. The study did not map the final block to the small single-copy region or isolate a branch-length effect.

### P4 · Divergence above the within-release ceiling was not supported

The 1.11.0 versus 1.2.1 normalized Robinson–Foulds distance (nRF) exceeded the within-release ceiling in **0/7 datasets**. On each dataset, the ceiling was the maximum across perturbations and five-fold pairwise differences in both releases, on deduplicated leaves. A qualifying dataset also required incompatible splits stable in at least four of five blocks with informative column evidence for at least one side of the pair. The rule required two qualifying datasets. The maximum can be conservative. On Vanilla it reached 1.0, making a strict exceedance impossible.

For the Rickettsia alignment, three of four incompatible stable split pairs had recorded column support. Cross-release nRF was 0.0625 versus a 0.125 ceiling. With the 0.95 support collapse, **668/19,694 jointly resolved quartets** disagreed (3.39%, 98.47% coverage of 20,000 sampled quartets). Quartet summaries use all common leaves. Neither the ceiling nor the quartet counts identify a true tree.

### Numerical checks

The single-thread synthetic probe gave exactly matching Newicks, reported likelihoods and alpha values between stock wheels and instrumented builds for all three releases. Stored-tree versus independent matrix-exponential training scores differed by at most **3.2131 × 10⁻⁸ nats** across 21 full and 435 cross-validation fits after excluding duplicate summaries. Variable and invariant held-out scores added to the total within 5.83 × 10⁻¹¹ nats. The largest separate difference between a native reported score and a fresh evaluation of its stored tree was **0.122635 nats** (rounded, Vanilla 1.2.1 full fit). The parity result applies to the fresh evaluation.

## Reproduction and disclosures

[Protocol](PROTOCOL_v1.1.3.md) · [Cohort and sources](manifests/cohort_spec_v1.1.3.json) · [Preflight](results/m2_preflight_v113.json) · [Module 1](results/m1_blind_v113.json) · [Module 2](results/m2_blind_v113.json) · [Frozen verdicts](results/blind_verdicts_v113.json) · [Derived summary](results/report_summary_v113.json)

Ruheng Wang authorized this delegated public release on 2026-12-27. Under his direction, AI assistants prepared and audited the protocol, executed the benchmark, and drafted and checked the report and release package. The team froze the protocol locally under delegated authorization before accessing the holdout data, without public preregistration or an independent timestamp. The investigator did not conduct a line-by-line review before unblinding or before release.

The investigator has contributed to several evaluated projects. The assembly invariance checks are non-blind contract checks. The leave-one-out analysis is post hoc. Neither changes the frozen decisions. The archived protocol records the review plan in effect at the freeze. This disclosure describes the actual release authorization.

The [renderer](scripts/render_report.py) verifies the five input digests at results commit `07ae0a7`. It recomputes contrasts, exact sign tests, omissions, fold totals and pruned tree comparisons, then checks the frozen decisions. It relies on archived annotations, recorded perturbation maxima, column-support counts and quartet counts. It cannot re-establish raw-data provenance, verify cluster execution or independently reconstruct those observations from summaries alone.

Run from the standalone repository with Python 3.12. The first command uses the standard library. The figures were rendered with Matplotlib 3.10.8, NumPy 2.4.4 and Pillow 12.2.0. The final check compares all four output files byte for byte in the same rendering environment. Fonts and graphics library versions can affect PNG bytes across systems.

```sh
python3.12 -B scripts/render_report.py --audit-only
python3.12 -B scripts/render_report.py
python3.12 -B scripts/render_report.py --check
```
