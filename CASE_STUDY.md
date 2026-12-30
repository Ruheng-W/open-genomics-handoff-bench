# What a zero-call count misses

**Ruheng Wang · Microbial genomics · [Three-release analysis](FOLLOWUP_SCANSION_v1.7.3.md) · [Verify the counts](#five-minute-offline-check)**

SCANSION returned no gene calls for **8 of 18** standalone plasmids in 1.7.0. Both later releases called genes on **all 18** in both modes. On complete assemblies, universal mode matched **29, then 13, then 25** of 32 high-copy plasmid coding sequences. Counting empty outputs alone would have missed the drop and partial recovery.

![Figure 5. Three SCANSION releases compared by copy count, input composition and assembly-level F1.](figures/fig5_m1_scansion_v170_v171_v173.png)

| What changed? | 1.7.0 | 1.7.1 | 1.7.3 |
| --- | ---: | ---: | ---: |
| Standalone plasmids with zero calls, each mode | 8/18 | 0/18 | 0/18 |
| Universal standalone recall, 5,137 reference CDS | 84.49% | 94.04% | 94.14% |
| Universal high-copy matches on plasmids, full input | 29/32 | 13/32 | 25/32 |
| Universal high-copy matches on chromosomes, full input | 90/94 | 10/94 | 49/94 |

## Which results depend on the sample?

Ruheng Wang directed this study of ten public bacterial assemblies across five clades. We matched predictions to annotated coding sequences (CDS) one-to-one by contig, strand and exact stop. High-copy means ≥4 identical protein translations in the assembly, counting the locus itself. Five assemblies contributed to each high-copy row.

One assembly, `GCF_000146165.2`, supplied 65 of 94 high-copy chromosomal loci. Omitting it after inspection left **26/29 → 4/29 → 25/29** chromosomal and **18/21 → 10/21 → 19/21** plasmid matches. The rebound persisted. The plasmid comparison between 1.7.0 and 1.7.3 changed direction. These counts cannot identify a filtering mechanism.

**Input composition mattered.** In 1.7.3, pooling plasmids without chromosomes gave higher plasmid recall than full input in **8/10 assemblies per mode**. The median paired gain was **3.67 percentage points** in universal mode (two ties) and **7.68** in ab initio mode (two losses).

## How we checked the comparison

All 20 recorded FASTA and annotation hashes agreed. The 1.7.0 replay matched the frozen scores and isolation results exactly. Each release preserved call multisets in **18/18** order and strand checks. On **3/3** assemblies tested at `--fdr` 0.01, 0.05 and 0.10, 1.7.3 universal calls stayed identical and ab initio calls were strictly nested. Nesting does not establish calibration.

## What the frozen study supports

[The original report](REPORT_v1.1.3.md) keeps four decisions separate.

- **P1 · UNRESOLVED.** We subtracted primary chromosome F1 from plasmid F1. SCANSION 1.7.0 scored lower on this contrast than Pyrodigal single in 8/10 assemblies per mode (two-sided sign test, p = 0.1094).
- **P2 · SUPPORTED.** Among missed loci across all replicons, how much more did tiling help when loci shared a best target on the same replicon? With PARALLAX 0.21.0, the median difference in net recovery gain over whole-input search was **+32.24 percentage points** for universal (p = 0.03906) and **+29.10** for ab initio (p = 0.02148). All ten leave-one-out medians stayed positive in each mode. Eight universal omissions raised p above 0.05, including the only assembly with capped tiled queries. All ten ab initio p-values stayed below 0.05. Overlapping search databases and use of PARALLAX to define eligibility limit inference.
- **P3 · NOT EVALUABLE.** Only two of seven alignments met the short-distance criterion. Three were required.
- **P4 · NOT SUPPORTED.** Tree disagreement exceeded the within-release threshold on 0/7 alignments. P3 and P4 concern historical CLADON 1.2.0, 1.2.1 and 1.11.0 only.

## What upstream releases credited

Two release titles explicitly credit issue reports from Wang’s AI-assisted source reviews. [LITTORAL 1.0.1](https://github.com/openevidence/littoral/releases/tag/v1.0.1) addressed [#34](https://github.com/openevidence/littoral/issues/34) on AMR q-value reporting **8 h 39 min** after filing. [SCANSION 1.7.3](https://github.com/openevidence/scansion/releases/tag/v1.7.3) addressed [#19](https://github.com/openevidence/scansion/issues/19) on stale PBX annotations **19 h 52 min** after filing.

Separately, [SCANSION 1.7.2](https://github.com/openevidence/scansion/releases/tag/v1.7.2) changed repeat weighting **16 h 39 min** after [our 1.7.1 note](https://github.com/openevidence/scansion/issues/1#issuecomment-8165581448). This records timing only. We did not test 1.7.2 or establish what prompted the change.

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

**Scope and disclosure.** PGAP is an annotation reference. No clinical outcome or antimicrobial resistance phenotype was measured. We froze the v1.1.3 protocol locally before holdout access without public preregistration or an independent timestamp. Both follow-ups were non-blind and reused the panel. Wang has contributed to evaluated projects. Under his direction, AI assistants prepared the protocol, ran and audited the analyses, and drafted the reports. Wang delegated release without line-by-line review before unblinding or publication.
