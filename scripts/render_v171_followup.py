#!/usr/bin/env python3
"""Audit and render the non-blind 1.7.0 to 1.7.1 comparison offline.

Uses archived counts only. The retest runner is hashed but never imported.
--audit-only uses the standard library. --check never writes tracked files.
"""
import argparse
import hashlib
import io
import json
import math
import os
import tempfile
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[1]
INPUTS = {
    "manifests/cohort_spec_v1.1.3.json": "ec0a8e473c8431e0bccff95b18f2014d83ec6630f86c2e73707d677f1a8b5a7f",
    "results/m1_blind_v113.json": "ecac2f1a63ffd752f966652b950e06ce49767d95de48100111d32df3b491b396",
    "results/m1_retest_v171.json": "282dbdf43bbea285abf8836b5be73002509fe2da26533abc91f103a43d37473f",
    "scripts/m1_runner.py": "7ca6b3a588d508764e6b53dd4eb70622606648718679f15ce4df9276218379a2",
    "scripts/m1_retest_v171.py": "f7880de7bcc2d2ae60f9b2b021d8c1c8e1bb75f5046bcd507107a6e3059d2311",
}
SUMMARY = "results/retest_v171_summary.json"
FIGURE = "figures/fig4_m1_scansion_v170_vs_v171.png"
MODE = "non_blind_longitudinal_retest_scansion_1.7.0_vs_1.7.1"
VERSIONS = ("1.7.0", "1.7.1")
OLD, NEW = VERSIONS
MODES = ("universal", "ab-initio")
BASELINES = ("pyrodigal_single", "pyrodigal_meta")
CONTRASTS = {"P1": "plasmid_all", "P1a": "small_plasmid", "P1b": "plasmid_dgc_ge3"}
CONTEXTS = ("single_plasmid_pooled", "all_plasmids_no_chr", "full_assembly")
BINS = ("copy_eq_1", "copy_ge_2", "copy_ge_4")
GROUPS = {"chromosome": ("primary_chr", "secondary_chr"), "all_plasmids": ("plasmid_all",)}
CONTROLS = ("spiked_shuf_calls", "spiked_intergenic_calls", "standalone_shuf_calls",
            "standalone_intergenic_calls")
SIZES = ("dinuc_shuffle_bp", "native_intergenic_bp", "native_intergenic_count")
TRANSFORMS = {"order_only", "plasmid_rc_only", "combined_order_and_rc"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def load_inputs():
    records = []
    for name, digest in INPUTS.items():
        raw = (ROOT / name).read_bytes()
        require(hashlib.sha256(raw).hexdigest() == digest, "Digest mismatch " + name)
        if name.endswith(".json"):
            records.append(json.loads(raw))
    return records


def check(actual, expected, name):
    """Compare recomputed fields with the run's saved aggregates."""
    if isinstance(expected, dict):
        require(actual.keys() == expected.keys(), name + " keys")
        for k, value in expected.items():
            check(actual[k], value, name + "." + k)
    elif isinstance(expected, float):
        require(math.isfinite(actual) and abs(actual - expected) <= 1e-12, name)
    else:
        require(type(actual) is type(expected) and actual == expected, name)


def audit_score(score, archive=None):
    if score is None:
        require(archive is None, "Missing stratum")
        return
    t, n, p = score["tp"], score["n_ref"], score["n_pred_eff"]
    require(n > 0 and 0 <= t <= min(n, p) and 0 <= score["neutral"] == score["n_pred_raw"] - p,
            "Score denominator")
    for key, expected in (("recall", t/n), ("precision", t/p if p else 0.), ("f1", 2*t/(n+p))):
        check(score[key], expected, key)
    if archive is not None:
        ref = dict(archive["exact_stop"], n_ref=archive["n_ref"], n_pred_raw=archive["n_pred_raw"],
                   neutral=archive["n_pred_neutral_excluded_stop"])
        require(score == ref, "1.7.0 replay mismatch")


def score_change(before, after):
    if before is None:
        require(after is None, "Unpaired stratum")
        return None
    require(before["n_ref"] == after["n_ref"], "Unpaired references")
    return {k: after[k] - before[k] for k in ("tp", "f1", "recall")}


def total(scores):
    return {k: sum(d[k] for d in scores if d) for k in ("tp", "n_ref")}


def rate(score):
    return score["tp"] / score["n_ref"]


def distribution(xs):
    vals = [v for v in xs if v is not None]
    return dict(n=len(vals), positive=sum(x > 0 for x in vals), negative=sum(x < 0 for x in vals),
                tied=vals.count(0), median=median(vals) if vals else None)


def audit_inputs(spec, old, run):
    p = run["provenance"]
    require(run["mode"] == p["mode"] == MODE and run["status"] == "ok" and
            run["n_ok"] == 10 and run["max_abs_diff"] == 0 and p["check_fdr"] is True, "Run status")
    for k, path in zip(("cohort_sha256", "archive_sha256", "runner_sha256", "retest_sha256"),
                       (name for name in INPUTS if name != "results/m1_retest_v171.json"), strict=True):
        require(p[k] == INPUTS[path], "Provenance " + k)
    require(p["pyrodigal"] == "3.7.1" and all(p["versions"][v]["scansion"] == v for v in VERSIONS),
            "Pinned versions")
    require(all(p["versions"][OLD][k] == p["versions"][NEW][k] for k in ("numpy", "onnxruntime")),
            "Runtime drift")
    ids = [x["accession"] for x in spec["module1_blind_genomes"]]
    require(len(set(ids)) == len(ids) == 10 and
            all([g["accession"] for g in d["genomes"]] == ids for d in (old, run)), "Cohort")
    for i, (a, g) in enumerate(zip(old["genomes"], run["genomes"], strict=True)):
        require(a["status"] == g["status"] == "ok", "Missing genome")
        par = g["parity"]
        require(par["exact"] and not par["shape_mismatch"] and par["compared"] > 0 and
                par["mismatches"] == par["max_abs_diff"] == par["max_abs_f1_diff"] ==
                par["max_abs_recall_diff"] == 0, "Reported parity")
        for key in ("fna", "gff"):
            h = g["hashes"][key]
            require(h["match"] is True and h["expected"] == h["actual"] == a["sha256_" + key],
                    "Reference hash " + key)
        require(g["shuffle_seed"] == spec["deterministic_seeds"]["module1_dinuc_shuffle_base"] + i
                and all(g["control_sizes"][k] == a["negative_controls"][k] for k in SIZES),
                "Control inputs")
        for caller in BASELINES:
            source = a["callers"][caller]["strata"]
            for s in ("primary_chr", *CONTRASTS.values()):
                audit_score(None if not source[s] else
                            dict(source[s]["exact_stop"], n_ref=source[s]["n_ref"],
                                 neutral=source[s]["n_pred_neutral_excluded_stop"],
                                 n_pred_raw=source[s]["n_pred_raw"]))
                require(g["baseline_f1"][caller][s] == (source[s]["exact_stop"]["f1"] if source[s] else None),
                        "Comparator drift")


def gaps(full, baseline, min_ref):
    # Compute the difference between replicons first, then subtract the comparator gap.
    result = {}
    primary = full["primary_chr"]
    for key, s in CONTRASTS.items():
        item = full[s]
        if item is None or min(item["n_ref"], primary["n_ref"]) < min_ref:
            result[key] = None
        else:
            diff = 2*item["tp"]/(item["n_ref"]+item["n_pred_eff"]) - (
                2*primary["tp"]/(primary["n_ref"]+primary["n_pred_eff"]))
            result[key] = {c: diff - (vals[s] - vals["primary_chr"]) for c, vals in baseline.items()}
    return result


def audit_checks(x, expected):
    inv = x["invariance"]
    require(bool(inv) == expected == ("fdr" in x), "Unexpected checks")
    if not expected:
        return
    require(set(inv) == TRANSFORMS, "Missing transformation")
    f = x["fdr"]
    counts = f["n_calls"]
    require(set(counts) == {"0.01", "0.05", "0.10"} and
            set(f["lost"]) == {"0.01_to_0.05", "0.05_to_0.10"}, "FDR grid")
    for pair, lost in f["lost"].items():
        lo, hi = pair.split("_to_")
        require(0 <= lost <= counts[lo] and counts[lo] - lost <= counts[hi], "Lost calls")
    require(f["nested"] is (sum(f["lost"].values()) == 0), "Nesting flag")
    for t in inv.values():
        n, m, d = t["n_base"], t["n_pert"], t["n_symmetric_diff"]
        require(n == counts["0.05"] and abs(n-m) <= d <= n+m and (n+m-d) % 2 == 0, "Multiset counts")
        check(t["jaccard"], (n+m-d)/(n+m+d) if n+m else 1., "Multiset Jaccard")
        require(t["exact_multiset_equal"] is (d == 0), "Multiset equality")


def audit_genome(a, g, mode, rules):
    caller = "scansion_" + mode
    original = a["callers"][caller]["strata"]
    isolation = a["plasmid_isolation"]["modes"][caller]
    delta = g["paired"][mode]
    old, new = (g["versions"][v][mode] for v in VERSIONS)
    for v, x in zip(VERSIONS, (old, new), strict=True):
        full, iso = x["full"], x["isolated"]
        pooled = iso["all_plasmids_no_chr"]
        require(set(full) == set(original), "Full strata")
        for s, item in full.items():
            require(bool(item) == bool(original[s]), "Stratum eligibility")
            audit_score(item, original[s] if v == OLD else None)
        require(set(iso["per_plasmid"]) == set(isolation["per_plasmid"]), "Plasmid inventory")
        for pc, single in iso["per_plasmid"].items():
            ref = isolation["per_plasmid"][pc]
            require(single["length"] == ref["length"], "Plasmid length")
            for side, name in (("full", "full_assembly"), ("single", "single_plasmid")):
                audit_score(single[side], ref[name] if v == OLD else None)
            require(single["zero"] is (single["single"]["n_pred_raw"] == 0), "Single zero flag")
        for s, ref in (("single_plasmid_pooled", isolation["single_plasmid_pooled"]),
                       ("all_plasmids_no_chr", isolation["all_plasmids_no_chr"]["plasmid_all"])):
            audit_score(iso[s], ref if v == OLD else None)
            require(iso[s]["n_ref"] == full["plasmid_all"]["n_ref"], "Input denominators")
        for side, joint in (("full", full["plasmid_all"]), ("single", iso["single_plasmid_pooled"])):
            require(total([p[side] for p in iso["per_plasmid"].values()]) ==
                    total([joint]), "Individual plasmid totals")
        require(sum(p["zero"] for p in iso["per_plasmid"].values()) == iso["zero_singles"] and
                iso["zero_pooled"] is (pooled["n_pred_raw"] == 0), "Zero counts")
        if len(iso["per_plasmid"]) == 1:
            require(pooled == iso["single_plasmid_pooled"], "Single-plasmid alias")
        if v == OLD:
            require(iso["zero_singles"] == isolation["n_single_plasmid_zero_predicted_calls"] and
                    iso["zero_pooled"] == isolation["all_plasmids_no_chr"]["zero_predicted_calls"]
                    and all(p["zero"] == isolation["per_plasmid"][pc]["zero_predicted_calls"]
                            for pc, p in iso["per_plasmid"].items()), "Archived isolation flags")
            require(all(x["controls"][k] == a["negative_controls"][caller][k] for k in CONTROLS),
                    "Archived controls")
            require(x["invariance"] == (a["invariance"] or {}).get(mode), "Archived invariance")
        audit_checks(x, g["accession"] in rules["invariance_accessions"])
        check(x["D_g"], gaps(full, g["baseline_f1"], rules["min_stratum_ref_cds"]), "Relative F1")
    check(delta["full"], {s: score_change(value, new["full"][s]) for s, value in old["full"].items()},
          "Full change")
    check(delta["D_g"], {key: {k: new["D_g"][key][k] - val for k, val in vals.items()} if vals else None
                         for key, vals in old["D_g"].items()}, "Relative F1 change")
    check(delta["controls"], {k: new["controls"][k]-old["controls"][k] for k in CONTROLS}, "Controls")
    if old["invariance"]:
        for tag in TRANSFORMS:
            check(delta["invariance"][tag], {k: new["invariance"][tag][k] - old["invariance"][tag][k]
                                            for k in ("jaccard", "n_symmetric_diff", "exact_multiset_equal")},
                  "Invariance change")
    left, right = old["isolated"], new["isolated"]
    changes = {s: score_change(left[s], right[s]) for s in CONTEXTS[:2]}
    changes["zero_singles"] = right["zero_singles"] - left["zero_singles"]
    changes["per_plasmid"] = {pc: {k: score_change(p[k], right["per_plasmid"][pc][k])
                                  for k in ("single", "full")} for pc, p in left["per_plasmid"].items()}
    check(delta["isolated"], changes, "Isolation change")


def audit_copies(g):
    for compartment, keys in GROUPS.items():
        bins = [g["paired"][mode]["copy_recall"][compartment] for mode in MODES]
        require(all(bins[0][b]["n_ref"] == bins[1][b]["n_ref"] for b in BINS),
                "Copy bins differ by mode")
        for mode, counts in zip(MODES, bins, strict=True):
            for b in BINS:
                rec = counts[b]
                n, pre, post = (rec[k] for k in ("n_ref", "tp_170", "tp_171"))
                common = pre - rec["lost"]
                require(common == post - rec["gained"] and 0 <= common <= min(pre, post)
                        and pre + post - common <= n, "Invalid paired transitions")
                for metric, numerator in (("recall_170", pre), ("recall_171", post),
                                          ("delta_recall", post-pre)):
                    check(rec[metric], numerator/n if n else None, "Copy recall")
            broad, subset = counts[BINS[1]], counts[BINS[2]]
            for k in ("n_ref", "tp_170", "tp_171", "lost", "gained"):
                require(subset[k] <= broad[k], "Non-nested copy counts")
            for v, k in zip(VERSIONS, ("tp_170", "tp_171"), strict=True):
                scores = g["versions"][v][mode]["full"]
                baseline = total([scores[s] for s in keys])
                require(sum(counts[b]["n_ref"] for b in BINS[:2]) == baseline["n_ref"]
                        and sum(counts[b][k] for b in BINS[:2]) == baseline["tp"],
                        "Copy partition does not recover full score")


def pool_copies(rows):
    d = {k: sum(r[k] for r in rows) for k in ("tp_170", "tp_171", "n_ref", "gained", "lost")}
    n = d["n_ref"]
    return dict(d, recall_170=d["tp_170"]/n, recall_171=d["tp_171"]/n,
                pooled_delta=(d["gained"]-d["lost"])/n,
                genome_deltas=distribution((r["tp_171"]-r["tp_170"])/r["n_ref"]
                                           for r in rows if r["n_ref"]))


def aggregate_arm(group):
    plasmids = [r["isolated"] for r in group]
    single = [p["single"] for row in plasmids for p in row["per_plasmid"].values()]
    pooled = [row["all_plasmids_no_chr"] for row in plasmids]
    joint = [r["full"]["plasmid_all"] for r in group]
    wins = [rate(a)-rate(b) for a, b in zip(pooled, joint, strict=True)]
    isolation = {name: dict(total(scores), recall=rate(total(scores)))
                 for name, scores in zip(CONTEXTS, (single, pooled, joint), strict=True)}
    isolation.update(n_singles=len(single), zero_singles=sum(not p["n_pred_raw"] for p in single),
                     pooled_minus_full_all=distribution(wins),
                     pooled_minus_full_nonzero=distribution(
                         d for d, p in zip(wins, pooled, strict=True) if p["n_pred_raw"]),
                     pooled_minus_full_multi=distribution(
                         d for d, r in zip(wins, plasmids, strict=True) if len(r["per_plasmid"]) > 1))
    inv = [x["invariance"] for x in group if x["invariance"]]
    checks = [[t["n_symmetric_diff"] == 0 for t in d.values()] for d in inv]
    losses = [x["fdr"]["lost"] for x in group if "fdr" in x]
    require(len(single) == 18 and len(inv) == len(losses) == 3, "Check counts")
    return dict(
        isolation=isolation, controls={k: sum(x["controls"][k] for x in group) for k in CONTROLS},
        full_f1={k: distribution(x["full"][k]["f1"] for x in group if x["full"][k])
                 for k in ("primary_chr", "secondary_chr", *CONTRASTS.values())},
        invariance=dict(assemblies_checked=len(checks), assemblies_all_equal=sum(map(all, checks)),
                        comparisons=sum(map(len, checks)), equal=sum(map(sum, checks))),
        fdr=dict(checked=len(losses), nested=sum(not any(d.values()) for d in losses)))


def aggregate_mode(rows, mode):
    arms = {v: [g["versions"][v][mode] for g in rows] for v in VERSIONS}
    out = {v: aggregate_arm(group) for v, group in arms.items()}
    pairs = list(zip(arms[OLD], arms[NEW], strict=True))
    out["control_deltas"] = {k: out[NEW]["controls"][k]-out[OLD]["controls"][k] for k in CONTROLS}
    out["full_deltas"] = {
        s: {k: distribution(b["full"][s][k] - a["full"][s][k] for a, b in pairs if a["full"][s])
            for k in ("f1", "recall")} for s in out[OLD]["full_f1"]}
    iso = {v: out[v]["isolation"] for v in VERSIONS}
    flags = [(p["zero"], b["isolated"]["per_plasmid"][pc]["zero"])
             for a, b in pairs for pc, p in a["isolated"]["per_plasmid"].items()]
    out["isolation_deltas"] = dict(
        both_zero=flags.count((True, True)), both_nonzero=flags.count((False, False)),
        zero_to_nonzero=flags.count((True, False)), nonzero_to_zero=flags.count((False, True)),
        zero_singles=iso[NEW]["zero_singles"] - iso[OLD]["zero_singles"],
        pooled_recall={k: rate(iso[NEW][k]) - rate(iso[OLD][k]) for k in CONTEXTS},
        genome_recall={k: distribution(rate(b["isolated"][k])-rate(a["isolated"][k])
                                       for a, b in pairs) for k in CONTEXTS[:2]})
    out["copy_recall"] = {
        group: {b: pool_copies([g["paired"][mode]["copy_recall"][group][b] for g in rows])
                for b in BINS} for group in GROUPS}
    out["D_g"] = {}
    for key in CONTRASTS:
        out["D_g"][key] = {}
        for comp in BASELINES:
            vals = {v: [r["D_g"][key][comp] for r in arms[v] if r["D_g"][key]] for v in VERSIONS}
            out["D_g"][key][comp] = {v: distribution(vals[v]) for v in VERSIONS}
            out["D_g"][key][comp]["paired_delta"] = distribution(
                b-a for a, b in zip(vals[OLD], vals[NEW], strict=True))
    return out


def summarise(inputs=None):
    spec, archive, run = load_inputs() if inputs is None else inputs
    audit_inputs(spec, archive, run)
    rows = run["genomes"]
    per_genome = []
    for a, g in zip(archive["genomes"], rows, strict=True):
        audit_copies(g)
        record = {"accession": g["accession"]}
        for mode in MODES:
            audit_genome(a, g, mode, spec["module1_rules"])
            by_v = {v: g["versions"][v][mode] for v in VERSIONS}
            record[mode] = {
                "D_g": [r["D_g"]["P1"][BASELINES[0]] for r in by_v.values()],
                "pooled_minus_full": [rate(r["isolated"][CONTEXTS[1]]) - rate(r["full"]["plasmid_all"])
                                      for r in by_v.values()],
                "fdr": {v: r.get("fdr") for v, r in by_v.items()}}
        per_genome.append(record)
    out = {"control_sizes": {s: sum(g["control_sizes"][s] for g in rows) for s in SIZES},
           "modes": {m: aggregate_mode(rows, m) for m in MODES}, "invariance": {}}
    for v in VERSIONS:
        checks = [[t["n_symmetric_diff"] == 0 for m in MODES
                   for t in r["versions"][v][m]["invariance"].values()]
                  for r in rows if r["versions"][v]["universal"]["invariance"]]
        out["invariance"][v] = dict(assemblies_checked=len(checks), assemblies_all_equal=sum(map(all, checks)),
                                    comparisons=sum(map(len, checks)), equal=sum(map(sum, checks)))
    check(run["summary"], out, "Reconstructed summary")
    # One deliberately labeled, descriptive influence check. Select by reference count.
    def size(g):
        return g["paired"]["universal"]["copy_recall"]["chromosome"][BINS[2]]["n_ref"]

    largest = max(rows, key=size)
    without = {c: pool_copies([r["paired"]["universal"]["copy_recall"][c][BINS[2]] for r in rows
                               if r is not largest]) for c in GROUPS}
    return dict(out, mode=MODE, input_sha256=INPUTS, version_order=VERSIONS, per_genome=per_genome,
                audit=dict(assemblies=len(rows), reference_locks=2*len(rows),
                           max_abs_diff=run["max_abs_diff"],
                           ambiguous_translations=sum(g["translations_with_X_or_internal_stop"] for g in rows)),
                post_hoc_universal_ge4=dict(omitted_largest_chromosome_bin=largest["accession"],
                                            n_reference_omitted=size(largest), remaining=without))


# Coordinates in points, with the origin in the upper left.
INK, MUTED, GRID = "#142f42", "#455f71", "#ccd9df"
BLUE, RUST, TINT = "#006990", "#b74212", "#edf5f7"


def figure(data, dpi=200):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.patches import Rectangle

    width, height = 1000, 1140
    fig = Figure(figsize=(width/72, height/72), dpi=dpi, facecolor="white")
    FigureCanvasAgg(fig)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(height, 0))
    ax.set_axis_off()

    def text(x, y, s, size=12, color=INK, bold=False, ha="left", mono=False):
        ax.text(x, y, s, fontsize=size, color=color, fontweight="bold" if bold else "normal",
                ha=ha, va="center", fontfamily="DejaVu Sans Mono" if mono else "DejaVu Sans",
                parse_math=False)

    def line(a, b, y, color=GRID, lw=1):
        ax.plot([a, b], [y, y], lw=lw, color=color, zorder=1)

    def band(y, h, color):
        ax.add_patch(Rectangle((30, y), 940, h, fc=color, lw=0, zorder=0))

    def symbol(x, y, new):
        ax.plot(x, y, marker="D" if new else "o", markersize=5.9 if new else 10,
                markeredgewidth=0.55 if new else 1.65,
                markeredgecolor="white" if new else BLUE,
                markerfacecolor=RUST if new else "white", zorder=5 if new else 4)

    def heading(y, letter, name):
        line(30, 970, y-20)
        text(36, y+5, letter, 15, BLUE, True)
        text(66, y+5, name, 15, INK, True)

    def columns(y, left):
        text(39, y, left, 11, MUTED, True)
        for offset, mode in zip((0, 390), ("Universal", "Ab initio"), strict=True):
            text(214+offset, y, mode, 12, INK, True)
            text(572+offset, y, "1.7.0    /    1.7.1", 10.5, MUTED, True, "right")

    def scale(offset, y, last, limits, ticks):
        low, high = limits

        def coord(value):
            require(low <= value <= high, "Plot value outside scale")
            return 219 + offset + 203 * (value-low) / (high-low)

        for tick in ticks:
            x = coord(tick)
            text(x, y, str(tick).replace("-", "−"), 10, MUTED, ha="center")
            central = (tick == 0 and low < 0)
            ax.plot([x, x], [y+10, last+11], lw=1.3 if central else 0.65,
                    color=MUTED if central else GRID, zorder=1)
        return coord

    def pair(offset, coord, y, two, fmt):
        x1, x2 = [coord(x) for x in two]
        line(x1, x2, y, "#7797a6", 2.1)
        symbol(x1, y, False)
        symbol(x2, y, True)
        for x, val, color in zip((492, 572), two, (BLUE, RUST), strict=True):
            text(x+offset, y, format(val, fmt), 11.5, color, True, "right", True)

    text(35, 27, "FIG. 4    /    OPEN GENOMICS HANDOFF", 11, BLUE, True)
    text(964, 27, "SCANSION    /    NON-BLIND RELEASE RE-TEST", 10, MUTED, True, "right")
    text(34, 63, "Higher standalone plasmid recall, lower high-copy recall in universal mode",
         20.5, INK, True)
    text(36, 93, "10 RefSeq assemblies    /    18 plasmids    /    PGAP exact-stop matching", 12, MUTED)
    for x, v in zip((754, 870), VERSIONS, strict=True):
        symbol(x, 93, v == NEW)
        text(x+14, 93, v, 12, RUST if v == NEW else BLUE, True)

    heading(134, "A", "Plasmid recall by input context")
    text(963, 139, "No calls on individual plasmids", 11.5, MUTED, ha="right")
    counts = [data["modes"][m][v]["isolation"] for m in MODES for v in VERSIONS]
    require(all((x["zero_singles"], x["n_singles"]) == (y["zero_singles"], y["n_singles"])
                for x, y in zip(counts[:2], counts[2:], strict=True)), "Different zero counts")
    text(963, 159, " → ".join(f"{x['zero_singles']}/{x['n_singles']}" for x in counts[:2])
         + "  in each mode", 12, INK, True, "right")
    n = counts[0][CONTEXTS[0]]["n_ref"]
    text(36, 161, f"Pooled over {n:,} plasmid CDS   ·   % recalled", 11, MUTED)
    columns(193, "Input")
    band(222, 29, TINT)
    for j, name in enumerate(("Each plasmid alone", "Plasmids together", "Full assembly")):
        text(39, 237+28*j, name, 11.5, INK, j == 0)
    for offset, m in zip((0, 390), MODES, strict=True):
        coord = scale(offset, 212, 293, (80, 100), (80, 85, 90, 95, 100))
        for j, k in enumerate(CONTEXTS):
            pair(offset, coord, 237+28*j,
                 [100*data["modes"][m][v]["isolation"][k]["recall"] for v in VERSIONS], ".2f")
    u = data["modes"]["universal"][NEW]["isolation"]["pooled_minus_full_all"]
    text(36, 323, f"Universal 1.7.1 had higher recall without chromosomes in {u['positive']}/{u['n']} assemblies"
         f" ({u['tied']} ties, {u['negative']} losses). Median difference {u['median']*100:+.2f} pp.", 11, MUTED)

    heading(365, "B", "Full-assembly relative F1 gap (Dg) by genome")
    text(36, 393, "SCANSION minus Pyrodigal single on plasmids, less the same difference on the primary chromosome"
         "   ·   pp", 11, MUTED)
    columns(425, "RefSeq assembly")
    for j, record in enumerate(data["per_genome"]):
        if not j % 2:
            band(457+j*24, 24, "#f4f7f9")
        text(39, 469+j*24, record["accession"], 11, INK, mono=True)
    for offset, m, limits, ticks in ((0, "universal", (-6.5, 1), (-6, -4, -2, 0)),
                                      (390, "ab-initio", (-52, 5), (-50, -40, -30, -20, -10, 0))):
        coord = scale(offset, 444, 685, limits, ticks)
        for j, record in enumerate(data["per_genome"]):
            pair(offset, coord, 469+j*24, [x*100 for x in record[m]["D_g"]], "+.2f")
    text(36, 716, "The axes differ by mode. Negative values indicate a less favorable comparison on plasmids."
         "   ·   pp = percentage points", 11, MUTED)

    heading(758, "C", "Full-assembly recall by within-genome protein copy count")
    text(36, 785, "Reference CDS grouped by identical translation across the assembly   ·   % recalled", 11, MUTED)
    columns(816, "Copies")
    text(186, 816, "CDS", 10.5, MUTED, True, "right")
    for i, name in enumerate(("Chromosomes", "Plasmids")):
        text(39, 844+114*i, name, 11.5, INK, True)
        band(910+i*114, 25, "#fff2e9")
    for offset, mode in zip((0, 390), MODES, strict=True):
        for i, group in enumerate(GROUPS):
            coord = scale(offset, 844+114*i, 922+114*i, (0, 100), (0, 25, 50, 75, 100))
            for j, b in enumerate(BINS):
                y = 870 + 114*i + 26*j
                row = data["modes"][mode]["copy_recall"][group][b]
                if not offset:
                    text(52, y, ("1", "≥2", "≥4")[j], 11.5, INK, j == 2)
                    text(186, y, f"{row['n_ref']:,}", 11.5, MUTED, ha="right", mono=True)
                pair(offset, coord, y, [100*row["recall_170"], 100*row["recall_171"]], ".2f")
    line(30, 970, 1065)
    text(36, 1087, "The ≥4 group is a subset of ≥2. Chromosome totals include secondary chromosomes."
         " Only five assemblies contribute to each ≥4 group.", 10.5, MUTED)
    text(36, 1109, "Each CDS has equal weight in A and C. Protein copy count is descriptive."
         " It does not identify which calls a repeat mask affected.", 10.5, MUTED)
    return fig


def render(data):
    with tempfile.TemporaryDirectory() as tmp:
        os.environ["MPLCONFIGDIR"] = tmp
        import matplotlib as mpl
        mpl.use("Agg")
        style = {**mpl.rcParamsDefault, "backend": "Agg", "font.family": "DejaVu Sans"}
        with mpl.rc_context(rc=style):
            fig = figure(data)
            buf = io.BytesIO()
            fig.savefig(buf, format="png", metadata={"Software": None})
            fig.clear()
    return {SUMMARY: (json.dumps(data, allow_nan=False, sort_keys=True, indent=2) + "\n").encode(),
            FIGURE: buf.getvalue()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    flags = parser.add_mutually_exclusive_group()
    flags.add_argument("--audit-only", action="store_true")
    flags.add_argument("--check", action="store_true")
    args = parser.parse_args()
    data = summarise()
    print("Verified the archive, 20 reference hash records and both releases across ten assemblies.")
    if args.audit_only:
        return
    for name, blob in render(data).items():
        path = ROOT / name
        if args.check:
            require(path.read_bytes() == blob, "Different bytes in " + name)
        else:
            path.parent.mkdir(exist_ok=True, parents=True)
            path.write_bytes(blob)
        print(hashlib.sha256(blob).hexdigest(), name)


if __name__ == "__main__":
    main()
