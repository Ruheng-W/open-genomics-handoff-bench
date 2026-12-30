# Open Genomics Handoff Benchmark

**Did gene calling improve on plasmids?** Ruheng Wang tracked 18 plasmids in ten bacterial assemblies across three SCANSION releases. Both modes went from **8/18 standalone plasmids with no calls to 0/18**. In full assemblies, universal mode’s exact-stop matches for high-copy plasmid genes fell from **29/32 to 13/32**, then recovered to **25/32**.

[Read the case study](CASE_STUDY.md) · [Check the numbers offline](#five-minute-offline-check) · [Frozen benchmark v1.1.3](https://github.com/Ruheng-W/open-genomics-handoff-bench/tree/v1.1.3)

![Figure 5. SCANSION 1.7.0, 1.7.1 and 1.7.3 compared by copy count, plasmid input and relative gene-calling accuracy.](figures/fig5_m1_scansion_v170_v171_v173.png)

[Open Figure 5 at full size](figures/fig5_m1_scansion_v170_v171_v173.png) · Read circles, squares and diamonds in release order **1.7.0 → 1.7.1 → 1.7.3**. High-copy means at least four identical protein translations within an assembly. The two non-blind follow-ups used the same panel.

## Results and evidence

| Question | Result | Evidence |
| --- | --- | --- |
| Why check copy counts? | One assembly contributed 65/94 high-copy chromosomal loci. We repeated the comparison without it. | [Case study and sensitivity analysis](CASE_STUDY.md) |
| Did input composition matter in 1.7.3? | Without chromosomes, pooled plasmid recall was higher in 8/10 assemblies per mode. Median gains were 3.67 percentage points in universal and 7.68 in ab initio. | [Three-release follow-up](FOLLOWUP_SCANSION_v1.7.3.md) · [SciBoard](https://sciboard.openevidence.com/methods/m_scansion#r_A6f285r_GWQ8I9oW) |
| What changed in 1.7.1? | Standalone universal recall rose from 84.49% to 94.04% across 5,137 plasmid coding sequences. | [First follow-up and Figure 4](FOLLOWUP_SCANSION_v1.7.1.md) |
| What did the original holdout establish? | Relative plasmid F1 remained unresolved. With PARALLAX 0.21.0, gains from tiling differed between groups of missed loci. Eight of ten universal leave-one-out tests had p > 0.05. | [v1.1.3 report](REPORT_v1.1.3.md) · [SciBoard](https://sciboard.openevidence.com/methods/m_scansion#r_zc65GrNT-urLjIfV) |
| What else was tested? | Seven DNA alignments across three historical CLADON versions. Too few met the short-distance criterion. None exceeded the tree-disagreement threshold. | [Historical analysis](REPORT_v1.1.3.md#module-2--historical-cladon-comparisons) |

## Five-minute offline check

From the repository root, run this in a POSIX shell. Python 3.12 with `-S` uses no third-party packages.

```sh
python3.12 -B -S scripts/render_report.py --audit-only
python3.12 -B -S scripts/render_v171_followup.py --audit-only
python3.12 -B -S - <<'PY'
from scripts.render_v173_followup import VERSIONS, summarise
m = summarise()["modes"]
for v in VERSIONS:
    u, a = m["universal"][v], m["ab-initio"][v]
    zeros = [x["isolation"]["zero_singles"] for x in (u, a)]
    counts = [u["copy_recall"][g]["copy_ge_4"] for g in ("all_plasmids", "chromosome")]
    print(v, *zeros, *(f"{x['tp']}/{x['n_ref']}" for x in counts))
PY
```

Expect the release, universal and ab initio zero-call counts (each out of 18), then universal high-copy plasmid and chromosome matches.

```text
Verified five frozen inputs and P1–P4 verdicts.
Verified the archive, 20 reference hash records and both releases across ten assemblies.
1.7.0 8 8 29/32 90/94
1.7.1 0 0 13/32 10/94
1.7.3 0 0 25/32 49/94
```

The verifiers check hashes and recompute summaries from archived counts. They do not rerun gene callers or download sequence data. For figure rendering, see the [original environment](REPORT_v1.1.3.md#reproduction-and-disclosures) and [three-release instructions](FOLLOWUP_SCANSION_v1.7.3.md#reproduce-the-audit-offline).

## Study record

- **Frozen v1.1.3** · [Release](https://github.com/Ruheng-W/open-genomics-handoff-bench/releases/tag/v1.1.3) · [Protocol](PROTOCOL_v1.1.3.md) · [Cohort and sources](manifests/cohort_spec_v1.1.3.json) · [Decision rules](scripts/decide.py) · [Verdicts](results/blind_verdicts_v113.json) · [Original reproduction commands and pilots](https://github.com/Ruheng-W/open-genomics-handoff-bench/blob/v1.1.3/README.md)
- **Machine-readable summaries** · [Original benchmark](results/report_summary_v113.json) · [1.7.1 re-test](results/retest_v171_summary.json) · [1.7.3 re-test](results/retest_v173_summary.json)
- **Citation and license** · [CITATION.cff](CITATION.cff) identifies the [analysis snapshot](https://github.com/Ruheng-W/open-genomics-handoff-bench/tree/056eb9d49e3e43e7b5a1dc3294ca46568fced772). The [MIT license](LICENSE) covers the original code and scripts. Cite external datasets separately. No raw sequence files are redistributed.

**Scope.** Public RefSeq/PGAP annotations serve as a reference. These results do not measure clinical performance or antimicrobial resistance phenotypes. The non-blind comparisons leave the original decisions unchanged.

**Disclosure.** Ruheng Wang has contributed to evaluated projects. Under his direction, AI assistants prepared and audited the protocol, ran the benchmark and drafted and checked the reports. The team froze the protocol locally before holdout access without public preregistration or an independent timestamp. Wang delegated release without line-by-line review before unblinding or publication. [Full disclosure](REPORT_v1.1.3.md#reproduction-and-disclosures)
