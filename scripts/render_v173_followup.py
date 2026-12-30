#!/usr/bin/env python3
"""Recompute the non-blind three-release SCANSION comparison from saved counts.

Only the standard library and the prior offline verifier are needed to audit.
Neither experiment runner is imported. --check compares bytes without rewriting.
"""
import argparse
import hashlib
import io
import json
import os
import tempfile
from pathlib import Path
from statistics import median

if __package__:
    from . import render_v171_followup as prev
else:
    import render_v171_followup as prev

ROOT = Path(__file__).resolve().parents[1]
DATA = "results/m1_retest_v173.json"
SUMMARY = "results/retest_v173_summary.json"
FIGURE = "figures/fig5_m1_scansion_v170_v171_v173.png"
PIN = {
    **prev.INPUTS,
    "scripts/render_v171_followup.py": "a8e8b091626d7b2e1552cdfac89d83da461a9b2afe7d948a7f82b31fdf648bd6",
    "scripts/m1_retest_v173.py": "ac380a686d6c4e6c42d8f54c56b15881882d80b54d9236b94611b738cfa6c33e",
    DATA: "c5b9b6c9f51748835180f4139e5583bd90f1d4e727f8e33520a30811dc0c2c27",
}
MODE = "non_blind_longitudinal_retest_scansion_1.7.0_vs_1.7.1_vs_1.7.3"
VERSIONS = ("1.7.0", "1.7.1", "1.7.3")
MODES = ("universal", "ab-initio")
BINS = ("copy_eq_1", "copy_2_3", "copy_ge_4")
LEVELS = ("0.01", "0.05", "0.10")
SINGLE = "pyrodigal_single"
PL, CH, GC = "plasmid_all", "primary_chr", "plasmid_dgc_ge3"
COUNT_KEYS = ("n_ref", "tp", "n_pred_eff", "neutral", "n_pred_raw")
require, check = prev.require, prev.check


def load_inputs():
    def verified(name):
        blob = (ROOT / name).read_bytes()
        require(hashlib.sha256(blob).hexdigest() == PIN[name], "Digest mismatch " + name)
        return blob
    verified("scripts/render_v171_followup.py")
    verified("scripts/m1_retest_v173.py")
    return (*prev.load_inputs(), json.loads(verified(DATA)))


def audit_provenance(old, run):
    p = run["provenance"]
    require(run["mode"] == p["mode"] == MODE and run["status"] == "ok" and
            run["n_ok"] == len(run["genomes"]) == 10, "Incomplete receipt")
    for name in ("cohort_sha256", "runner_sha256", "archive_sha256", "pyrodigal"):
        require(p[name] == old["provenance"][name], "Baseline drift")
    require(p["v171_sha256"] == PIN["results/m1_retest_v171.json"] and
            p["v171_runner_sha256"] == PIN["scripts/m1_retest_v171.py"] and
            p["audit_sha256"] == PIN["scripts/render_v171_followup.py"] and
            p["retest_sha256"] == PIN["scripts/m1_retest_v173.py"], "Script provenance")
    require(p["archived_v170_max_abs_diff"] == old["max_abs_diff"] == 0 and
            p["archived"] == list(VERSIONS[:2]) and p["executed"] == VERSIONS[2] and
            p["check_fdr"] is True and p["threads"] == p["archived_threads"] ==
            old["provenance"]["threads"] == 8, "Run settings")
    for v in VERSIONS[:2]:
        require(p["versions"][v] == old["provenance"]["versions"][v], "Archived runtime")
    latest = p["versions"][VERSIONS[2]]
    require(latest["scansion"] == VERSIONS[2] and all(
        latest[k] == p["versions"][VERSIONS[1]][k] for k in ("numpy", "onnxruntime")), "Runtime")


def audit_inputs(ref, old, row):
    require(row["status"] == "ok" and row["accession"] == ref["accession"] == old["accession"],
            "Assembly inventory")
    for ext in ("fna", "gff"):
        h = row["hashes"][ext]
        require(h["match"] is True and h["actual"] == h["expected"] == h["v171_actual"] ==
                old["hashes"][ext]["actual"] == ref["sha256_" + ext], "Reference bytes")
    for k in ("control_sizes", "shuffle_seed", "baseline_f1", "translations_with_X_or_internal_stop"):
        require(row[k] == old[k], "Input drift " + k)
    case = row["fasta_case"]
    require(case["total_bp"] == sum(c["length"] for c in ref["replicons"].values()) and
            case["lowercase_bp"] == case["lowercase_acgtu_bp"] == case["lowercase_fraction"] == 0 and
            0 < case["uppercase_acgtu_bp"] <= case["total_bp"] and
            case["mixed_case_mask_input"] is False, "Case or length")
    require(set(row["versions"]) == set(VERSIONS), "Release inventory")
    for v in VERSIONS:
        require(set(row["versions"][v]) == set(MODES), "Mode inventory")


def audit_gff(row):
    # Tie every receipt to its own independent count or, for spiked inputs, lower bound.
    observed = row["gff_checks"]
    expected, spiked = {}, {}
    for m in MODES:
        arm = row["versions"][VERSIONS[2]][m]
        iso = arm["isolated"]
        expected["scansion_" + m] = arm["full"]["all"]["n_pred_raw"]
        for pc, pair in iso["per_plasmid"].items():
            expected[f"single_{m}_{pc}"] = pair["single"]["n_pred_raw"]
        if len(iso["per_plasmid"]) > 1:
            expected["all_plasmids_" + m] = iso["all_plasmids_no_chr"]["n_pred_raw"]
        controls = arm["controls"]
        expected["neg_st_" + m] = sum(controls[k] for k in prev.CONTROLS if k.startswith("standalone"))
        spiked["neg_sp_" + m] = sum(controls[k] for k in prev.CONTROLS if k.startswith("spiked"))
        if arm["invariance"]:
            for key, test in arm["invariance"].items():
                expected[f"inv_{m}_{key}"] = test["n_pert"]
            for level in (LEVELS[0], LEVELS[-1]):
                expected[f"fdr_{m}_{level}"] = arm["fdr"]["n_calls"][level]
    require(set(observed) == set(expected) | set(spiked), "GFF inventory")
    for name, entry in observed.items():
        n = entry["cds_rows"]
        require(type(n) is int and n >= 0 and n == entry["transcripts"] and
                entry["split_transcripts"] == 0, "GFF segments")
        require(n == expected[name] if name in expected else n >= spiked[name], "GFF row count")


def f1(score):
    return 2 * score["tp"] / (score["n_ref"] + score["n_pred_eff"])


def pool(scores):
    d = prev.total(scores)
    n = d["n_ref"]
    return {**d, "recall": d["tp"]/n if n else None}


def same_counts(scores, target):
    for k in COUNT_KEYS:
        require(sum(x[k] for x in scores if x) == target[k], "Count partition " + k)


def audit_isolation(arm, previous):
    full, iso = arm["full"], arm["isolated"]
    for k, score in full.items():
        prev.audit_score(score)
        prev.score_change(previous["full"][k], score)
    require(set(full) == set(previous["full"]), "Missing stratum")
    for name, members in (("all", (CH, "secondary_chr", PL)), (PL, ("small_plasmid", "large_plasmid")),
                          (PL, (GC, "plasmid_dgc_lt3"))):
        same_counts([full[k] for k in members], full[name])
    rows = iso["per_plasmid"]
    require(rows.keys() == previous["isolated"]["per_plasmid"].keys(), "Plasmid inventory")
    for name, r in rows.items():
        earlier = previous["isolated"]["per_plasmid"][name]
        require(r["length"] == earlier["length"], "Replicon length")
        for side in ("full", "single"):
            prev.audit_score(r[side])
            prev.score_change(earlier[side], r[side])
        require(r["zero"] is (r["single"]["n_pred_raw"] == 0), "Zero-call flag")
    singles, together = (iso[k] for k in prev.CONTEXTS[:2])
    prev.audit_score(singles)
    prev.audit_score(together)
    same_counts([r["full"] for r in rows.values()], full[PL])
    same_counts([r["single"] for r in rows.values()], singles)
    require(singles["n_ref"] == together["n_ref"] == full[PL]["n_ref"] and
            (len(rows) > 1 or singles == together), "Isolation reference")
    require(iso["zero_singles"] == sum(r["zero"] for r in rows.values()) and
            iso["zero_pooled"] is (together["n_pred_raw"] == 0), "Isolation output")
    require(set(arm["controls"]) == set(prev.CONTROLS) and
            all(type(n) is int and n >= 0 for n in arm["controls"].values()), "Control totals")


def audit_copies(arm, prior, v):
    require(arm["copy_recall"].keys() == prev.GROUPS.keys(), "Copy compartments")
    for compartment, keys in prev.GROUPS.items():
        bins, nested = arm["copy_recall"][compartment], prior[compartment]
        require(set(bins) == set(BINS), "Copy strata")
        for b, obs in bins.items():
            # The earlier archive stored >=2 and >=4. Subtraction must precede division.
            def original(k):
                if b == "copy_2_3":
                    return nested["copy_ge_2"][k] - nested["copy_ge_4"][k]
                return nested[b][k]
            n, t = obs["n_ref"], obs["tp"]
            require(type(t) is int and 0 <= t <= n == original("n_ref"), "Copy denominator")
            if v != VERSIONS[-1]:
                require(t == original("tp_" + v.replace(".", "")), "Archived copy counts")
            check(obs["recall"], t/n if n else None, "Copy recall")
        require(prev.total(bins.values()) == prev.total([arm["full"][k] for k in keys]),
                "Copy totals")


def fdr_detail(arm):
    if not arm["invariance"]:
        return None
    f = arm["fdr"]
    n = [f["n_calls"][level] for level in LEVELS]
    require(n[1] == arm["full"]["all"]["n_pred_raw"], "Default threshold count")
    lost = [f["lost"][a + "_to_" + b] for a, b in zip(LEVELS, LEVELS[1:])]
    if any(lost):
        state = "not_nested"
    elif n[0] == n[1] == n[2]:
        state = "equal"
    elif n[0] < n[1] < n[2]:
        state = "strict_inclusion"
    else:
        state = "partly_equal"
    return dict(counts=n, losses=lost, relation=state)


def audit_pair(before, after, reported):
    def differences(a, b):
        return {k: b[k] - x for k, x in a.items()}
    a, b = before["isolated"], after["isolated"]
    iso = {k: prev.score_change(a[k], b[k]) for k in prev.CONTEXTS[:2]}
    iso["zero_singles"] = b["zero_singles"] - a["zero_singles"]
    iso["per_plasmid"] = {pc: {k: prev.score_change(r[k], b["per_plasmid"][pc][k])
                               for k in ("single", "full")} for pc, r in a["per_plasmid"].items()}
    copies = {g: {k: after["copy_recall"][g][k]["recall"] - x["recall"] if x["n_ref"] else None
                  for k, x in group.items()} for g, group in before["copy_recall"].items()}
    dg = {s: differences(x, after["D_g"][s]) if x else None for s, x in before["D_g"].items()}
    changes = {s: prev.score_change(x, after["full"][s]) for s, x in before["full"].items()}
    check(reported, dict(isolated=iso, full=changes, copy_recall=copies, D_g=dg,
                         controls=differences(before["controls"], after["controls"])), "Paired change")


def aggregate(arms):
    d = prev.aggregate_arm(arms)
    d["invariance"] = {k: d["invariance"][k] for k in ("comparisons", "equal")}
    d["full_f1"] = {k: prev.distribution(f1(a["full"][k]) for a in arms if a["full"][k])
                    for k in arms[0]["full"]}
    d["D_g"] = {s: {c: prev.distribution(a["D_g"][s][c] for a in arms if a["D_g"][s])
                    for c in prev.BASELINES} for s in prev.CONTRASTS}
    d["copy_recall"] = {g: {b: pool([a["copy_recall"][g][b] for a in arms]) for b in BINS}
                        for g in prev.GROUPS}
    return d


def shifts(rows, m):
    def key(z, v):
        return z[m][v]["D_g"]
    prev_v, new_v = VERSIONS[1:]
    center = {}
    for v in VERSIONS:
        mid = sorted(rows, key=lambda z: key(z, v))[4:6]
        center[v] = [{"accession": z["accession"], "D_g": key(z, v)} for z in mid]
    changes = []
    for z in rows:
        a, b = (z[m][v] for v in (prev_v, new_v))
        dp, dc = (b[k] - a[k] for k in ("plasmid_f1", "primary_f1"))
        check(b["D_g"] - a["D_g"], dp - dc, "P1 decomposition")
        changes.append(dict(accession=z["accession"], delta_plasmid_f1=dp, delta_primary_f1=dc,
                            delta_D_g=dp-dc, negative_switch=(b["D_g"] < 0) != (a["D_g"] < 0)))
    return dict(middle_two=center, per_assembly_change=changes,
                paired=prev.distribution(z["delta_D_g"] for z in changes),
                difference_of_medians=median(key(z, new_v) for z in rows) -
                median(key(z, prev_v) for z in rows))


def omit_largest(rows):
    def size(row):
        arm = row["versions"][VERSIONS[0]]["universal"]
        return arm["copy_recall"]["chromosome"]["copy_ge_4"]["n_ref"]
    omit = max(rows, key=size)
    require(sum(size(r) == size(omit) for r in rows) == 1, "Nonunique largest assembly")
    def subset(m, v):
        return {group: pool([r["versions"][v][m]["copy_recall"][group]["copy_ge_4"]
                             for r in rows if r is not omit]) for group in prev.GROUPS}
    return {"omitted": omit["accession"], "n_assemblies": len(rows)-1,
            "by_mode": {m: {v: subset(m, v) for v in VERSIONS} for m in MODES}}


def summarise(inputs=None):
    spec, frozen, prior, run = load_inputs() if inputs is None else inputs
    prev.summarise((spec, frozen, prior))  # recompute both historical arms from the archives
    audit_provenance(prior, run)
    rules = spec["module1_rules"]
    minimum = rules["min_stratum_ref_cds"]
    records, rows = [], run["genomes"]
    for ref, old, r in zip(frozen["genomes"], prior["genomes"], rows, strict=True):
        audit_inputs(ref, old, r)
        audit_gff(r)
        expected = r["accession"] in rules["invariance_accessions"]
        record = dict(accession=r["accession"])
        for m in MODES:
            record[m] = {}
            for v in VERSIONS:
                arm = r["versions"][v][m]
                if v in prev.VERSIONS:
                    replay = {k: val for k, val in arm.items() if k != "copy_recall"}
                    require(replay == old["versions"][v][m], "Archived arm drift")
                full = arm["full"]
                audit_isolation(arm, old["versions"][prev.NEW][m])
                audit_copies(arm, old["paired"][m]["copy_recall"], v)
                prev.audit_checks(arm, expected)
                gaps = prev.gaps(full, r["baseline_f1"], minimum)
                check(arm["D_g"], gaps, "D_g")
                record[m][v] = dict(
                    D_g=gaps["P1"][SINGLE], plasmid_f1=f1(full[PL]), primary_f1=f1(full[CH]),
                    gc_f1=f1(full[GC]) if full[GC] else None,
                    pooled_minus_full=prev.rate(arm["isolated"]["all_plasmids_no_chr"])-prev.rate(full[PL]),
                    fdr=fdr_detail(arm))
            audit_pair(r["versions"][prev.NEW][m], r["versions"][VERSIONS[-1]][m], r["paired"][m])
        records.append(record)
    def arms(m, v):
        return [r["versions"][v][m] for r in rows]
    modes = {m: {v: aggregate(arms(m, v)) for v in VERSIONS} for m in MODES}
    inv = {v: {k: sum(modes[m][v]["invariance"][k] for m in MODES)
               for k in ("comparisons", "equal")} for v in VERSIONS}
    checks = [x for r in rows for x in r["gff_checks"].values()]
    require(len(checks) == 138 and all(d["comparisons"] == 18 for d in inv.values()),
            "Check inventory")
    result = dict(
        modes=modes, invariance=inv, gff_files_checked=len(checks),
        control_sizes={k: sum(r["control_sizes"][k] for r in rows) for k in prev.SIZES},
        lowercase_bp=sum(r["fasta_case"]["lowercase_bp"] for r in rows),
        mixed_case_mask_inputs=sum(r["fasta_case"]["mixed_case_mask_input"] for r in rows),
        split_transcripts_across_runs=sum(x["split_transcripts"] for x in checks))
    check(run["summary"], result, "Stored summary")
    core = arms(MODES[0], VERSIONS[0])
    gc = [a["full"][GC] for a in core if a["full"][GC]]
    eligible = [x for x in gc if x["n_ref"] >= minimum]
    inventory = dict(
        reference_hashes=len(rows)*2, archived_max_abs_diff=prior["max_abs_diff"],
        input_bp=sum(r["fasta_case"]["total_bp"] for r in rows),
        gff_cds_rows=sum(x["cds_rows"] for x in checks),
        retained=sum(a["full"]["all"]["n_ref"] for a in core),
        excluded_groups=sum(sum(r["pgap_exclusions"].values()) for r in frozen["genomes"]),
        excluded_intervals=sum(r["annotation_provenance"]["n_excluded_cds_intervals"]
                               for r in frozen["genomes"]),
        gc_all=dict(n=len(gc), n_ref=sum(x["n_ref"] for x in gc)),
        gc_eligible=dict(n=len(eligible), n_ref=sum(x["n_ref"] for x in eligible), minimum=minimum),
        ge4_assemblies={g: sum(a["copy_recall"][g][BINS[-1]]["n_ref"] > 0 for a in core)
                        for g in prev.GROUPS})
    extra = {}
    for m in MODES:
        extra[m] = {}
        for v in VERSIONS:
            group = arms(m, v)
            extra[m][v] = dict(
                gc_f1_eligible=prev.distribution(f1(a["full"][GC]) for a in group if a["D_g"]["P1b"]),
                fdr_relations=[z[m][v]["fdr"]["relation"] for z in records if z[m][v]["fdr"]])
    return dict(result, input_sha256=PIN, mode=MODE, version_order=list(VERSIONS),
                inventory=inventory, per_genome=records, fdr_thresholds=list(LEVELS),
                units="rates_and_differences_in_fractions", diagnostics=extra,
                p1_change_173_minus_171={m: shifts(records, m) for m in MODES},
                post_hoc_ge4_omit_largest=omit_largest(rows))


def figure(data, dpi=200):
    """Paired dot plots with aligned numerical columns, ordered by the fixed manifest."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.patches import Rectangle

    width, height = 1600, 1656
    fig = Figure(figsize=(width/100, height/100), dpi=dpi, facecolor="white")
    FigureCanvasAgg(fig)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(height, 0))
    ax.set_axis_off()
    ink, muted, hair = "#122C3D", "#435D6D", "#D7E1E6"
    colors = ("#4B60A3", "#BF511A", "#00766D")
    markers = ("o", "s", "D")
    lefts = (375, 988)
    col = (302, 407, 513)
    span = 228

    def box(x, y, w, h, color):
        ax.add_patch(Rectangle((x, y), w, h, facecolor=color, edgecolor="none", zorder=0))

    def line(x1, x2, y1, y2, color=hair, lw=0.8):
        ax.plot([x1, x2], [y1, y2], color=color, linewidth=lw, zorder=1)

    def txt(x, y, label, size=20, color=ink, bold=False, ha="left", mono=False):
        ax.text(x, y, label, ha=ha, va="center", fontsize=.72*size, color=color,
                weight="bold" if bold else "normal", zorder=4,
                family="DejaVu Sans Mono" if mono else "DejaVu Sans")

    def marker(x, y, j):
        ax.plot(x, y, marker=markers[j], markersize=6.5 if j == 0 else 5.8, color=colors[j],
                mec="white", mew=.5, ls="none", zorder=3)

    def heading(y, label, title, note):
        line(36, 1564, y-29, y-29, ink, 1.1)
        box(36, y-17, 34, 34, ink)
        txt(53, y, label, 22, "white", True, "center")
        txt(84, y, title, 25, bold=True)
        txt(1563, y, note, 18, muted, ha="right")

    def head(y, label, ticks, first, last):
        txt(42, y, label, 18, muted, True)
        for i, x in enumerate(lefts):
            nums = ticks[i]
            for a in nums:
                pos = x + span*(a-nums[0])/(nums[-1]-nums[0])
                line(pos, pos, first-16, last+16, "#77939F" if a == 0 else hair)
                txt(pos, y, f"{a:g}".replace("-", "−"), 17, muted, ha="center")
            for j, v in enumerate(VERSIONS):
                marker(x+col[j]-34, y, j)
                txt(x+col[j]+8, y, v, 18, colors[j], True, "center")

    def cells(i, y, vals, fmt, scale=None):
        x = lefts[i]
        if scale:
            def offset(val):
                require(scale[0] <= val <= scale[-1], "Figure range")
                return x + span * (val-scale[0]) / (scale[-1]-scale[0])
            positions = [offset(v) for v in vals]
            line(min(positions), max(positions), y, y, "#94A7B3", 1.4)
        for j, value in enumerate(vals):
            if scale:
                marker(positions[j], y+(j-1)*9, j)
            txt(x+col[j], y, fmt(value), 21, ink if j < 2 else colors[2], j == 2, "center")

    def signed(v):
        return (f"{v:+.3f}" if 0 < abs(v) < .005 else f"{v:+.2f}").replace("-", "−")

    def pct(x):
        return f"{x:.2f}"

    def shade(y, accent=False):
        box(36, y-21, 1528, 42, "#E6F4F1" if accent else "#F2F6F8")

    def values(m):
        return [data["modes"][m][v] for v in VERSIONS]

    txt(36, 34, "FIGURE 5     /     SCANSION     •     NON-BLIND RELEASE COMPARISON", 18, colors[2], True)
    txt(1564, 34, "10 PGAP assemblies     /     18 plasmids     /     41,329 reference CDS", 18, muted, ha="right")
    txt(34, 86, "High-copy recall partially recovered in universal mode", 41, ink, True)
    for x, name in zip(lefts, ("Universal", "Ab initio"), strict=True):
        txt(x+262, 157, name, 28, ink, True, "center")
    txt(42, 141, "Release order in each row", 18, muted, True)
    for j, v in enumerate(VERSIONS):
        marker(68+j*98, 180, j)
        txt(81+j*98, 180, v, 18, colors[j], True)
    heading(235, "A", "Exact-stop recall by protein copy count (%)",
            "Identical translations within each assembly  ·  Full input")
    scales = [(0, 25, 50, 75, 100)]*2
    head(278, "Replicon", scales, 317, 537)
    txt(226, 278, "Copies", 18, muted, True, "center")
    txt(328, 278, "CDS", 18, muted, True, "right")
    for k, (g, label) in enumerate(zip(prev.GROUPS, ("Chromosome", "Plasmid"), strict=True)):
        for j, key in enumerate(BINS):
            y = 317 + k*136 + j*42
            if j == 2:
                shade(y, True)
            elif j == 0:
                shade(y)
            n = values(MODES[0])[0]["copy_recall"][g][key]["n_ref"]
            txt(42, y, label, 19, bold=(j == 2))
            txt(226, y, ("1", "2–3", "≥4")[j], 20, ink, j == 2, "center")
            txt(328, y, f"{n:,}", 19, muted, ha="right")
            for i, m in enumerate(MODES):
                cells(i, y, [100*r["copy_recall"][g][key]["recall"] for r in values(m)], pct, scales[i])

    heading(602, "B", "Plasmid recall by input (%)", "5,137 plasmid CDS  ·  Each locus weighted equally")
    scales = [(80, 85, 90, 95, 100)]*2
    head(646, "Input", scales, 686, 770)
    for k, name in enumerate(("One plasmid at a time", "Plasmids together", "Full assembly")):
        y = 686 + k*42
        if k != 1:
            shade(y)
        txt(42, y, name)
        for i, m in enumerate(MODES):
            vals = [100*r["isolation"][prev.CONTEXTS[k]]["recall"] for r in values(m)]
            cells(i, y, vals, pct, scales[i])
    txt(42, 814, "Zero calls when alone")
    txt(42, 856, "Together − full", bold=True)
    shade(856, True)
    for i, m in enumerate(MODES):
        series = [r["isolation"] for r in values(m)]
        txt(lefts[i]+span/2, 814, "Plasmids", 18, muted, ha="center")
        cells(i, 814, [r["zero_singles"] for r in series], lambda z: f"{z}/18")
        txt(lefts[i]+span/2, 856, "Median of 10 gaps, pp", 18, muted, ha="center")
        cells(i, 856, [100*r["pooled_minus_full_all"]["median"] for r in series], signed)

    heading(919, "C", "Full-assembly F1 and the relative plasmid gap",
            "Median F1 above  ·  Individual assembly gaps below")
    head(962, "Plasmid F1 (%)", scales, 1002, 1044)
    for j, (s, label) in enumerate(((PL, "All plasmids  (n = 10)"), (GC, "|ΔGC| ≥ 3 pp  (n = 4)"))):
        y = 1002+j*42
        if not j:
            shade(y)
        txt(42, y, label)
        for i, m in enumerate(MODES):
            cells(i, y, [100*r["full_f1"][s]["median"] for r in values(m)], pct, scales[i])
    line(36, 1564, 1075, 1075)
    scales = [(-6, -4, -2, 0, 1), (-50, -35, -20, 0, 5)]
    head(1103, "Accession  ·  P1 gap D$_g$ (pp)", scales, 1142, 1550)
    for k, z in enumerate(data["per_genome"]):
        y = 1142+k*40
        if not k % 2:
            box(36, y-20, 1528, 40, "#F2F6F8")
        txt(42, y, z["accession"], 19, mono=True)
        for i, m in enumerate(MODES):
            cells(i, y, [100*z[m][v]["D_g"] for v in VERSIONS], signed, scales[i])
    shade(1550, True)
    txt(42, 1550, "Median P1 gap", 20, ink, True)
    for i, m in enumerate(MODES):
        cells(i, 1550, [100*r["D_g"]["P1"][SINGLE]["median"] for r in values(m)], signed, scales[i])
    line(36, 1564, 1588, 1588)
    txt(42, 1612, "P1 gap = (plasmid F1 − primary chromosome F1) for SCANSION minus the same difference for Pyrodigal single.", 18, ink)
    txt(42, 1640, "pp = percentage points. Dot scales differ by metric and, for P1, by mode. Copy groups are descriptive. A stricter P1b analysis uses three assemblies.", 17, muted)
    for y1, y2 in ((126, 198), (264, 558), (635, 878), (945, 1570)):
        line(950, 950, y1, y2)
    return fig


def render(data, dpi=200):
    # Explicit defaults, fixed canvas and bundled font. Do not embed user paths or timestamps.
    import matplotlib as mpl
    with mpl.rc_context(rc={**mpl.rcParamsDefault, "backend": "Agg", "font.family": "DejaVu Sans"}):
        fig = figure(data, dpi)
        buf = io.BytesIO()
        fig.savefig(buf, format="png", metadata={"Software": None}, pil_kwargs={"compress_level": 9})
        fig.clear()
    summary = json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + "\n"
    return {SUMMARY: summary.encode(), FIGURE: buf.getvalue()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    flags = parser.add_mutually_exclusive_group()
    flags.add_argument("--audit-only", action="store_true")
    flags.add_argument("--check", action="store_true")
    args = parser.parse_args()
    data = summarise()
    print("Verified the historical arms, 20 input hash records, 138 GFF receipts and three releases.")
    if args.audit_only:
        return
    with tempfile.TemporaryDirectory() as tmp:
        os.environ.setdefault("MPLCONFIGDIR", tmp)
        for name, blob in render(data).items():
            path = ROOT / name
            if args.check:
                require(path.read_bytes() == blob, "Different bytes in " + name)
            else:
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(blob)
            print(hashlib.sha256(blob).hexdigest(), name)


if __name__ == "__main__":
    main()
