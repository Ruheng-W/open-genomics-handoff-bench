#!/usr/bin/env python3
"""Paired, non-blind SCANSION retest on the already evaluated v1.1.3 cohort.

All metrics are descriptive. The immutable single-genome runner supplies the
primary comparison. External input files stay in temporary storage. Only
aggregate counts, scalar contrasts and public record identifiers are saved.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import re
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path
from statistics import median

if __package__:
    from . import m1_runner as m1
else:
    import m1_runner as m1

ROOT = Path(__file__).resolve().parents[1]
MODE = "non_blind_longitudinal_retest_scansion_1.7.0_vs_1.7.1"
OLD, NEW = "1.7.0", "1.7.1"
MODES = ("universal", "ab-initio")
BASELINES = ("pyrodigal_single", "pyrodigal_meta")
STRATA = {"P1": "plasmid_all", "P1a": "small_plasmid", "P1b": "plasmid_dgc_ge3"}
GROUPS = ("chromosome", "all_plasmids")
BINS = ("copy_eq_1", "copy_ge_2", "copy_ge_4")
TRANSFORMS = ("order_only", "plasmid_rc_only", "combined_order_and_rc")
CONTROL_KEYS = ("spiked_shuf_calls", "spiked_intergenic_calls",
                "standalone_shuf_calls", "standalone_intergenic_calls")
MANIFEST = ROOT / "manifests/cohort_spec_v1.1.3.json"
ARCHIVE = ROOT / "results/m1_blind_v113.json"
PINS = {
    MANIFEST: "ec0a8e473c8431e0bccff95b18f2014d83ec6630f86c2e73707d677f1a8b5a7f",
    ARCHIVE: "ecac2f1a63ffd752f966652b950e06ce49767d95de48100111d32df3b491b396",
    ROOT / "scripts/m1_runner.py": "7ca6b3a588d508764e6b53dd4eb70622606648718679f15ce4df9276218379a2",
}
DEFAULT_OUT = ROOT / "results/m1_retest_v171.json"


def require(condition, code):
    if not condition:
        raise ValueError(code)


def load_cohort():
    for path, expected in PINS.items():
        require(m1.sha256_file(path) == expected, "changed_frozen_input")
    spec, archive = (json.loads(path.read_bytes()) for path in (MANIFEST, ARCHIVE))
    ids = [r["accession"] for r in spec["module1_blind_genomes"]]
    rows = archive["genomes"]
    require(len(set(ids)) == len(ids) == 10 and [r["accession"] for r in rows] == ids,
            "cohort_mismatch")
    require(all(r["status"] == "ok" for r in rows), "archive_incomplete")
    require(sum(r["plasmid_isolation"]["n_accessory_plasmids"] for r in rows) == 18,
            "plasmid_count")
    rules = spec["module1_rules"]
    inv = set(rules["invariance_accessions"])
    require(len(inv) == 3 and inv == {r["accession"] for r in rows if r["invariance"]},
            "invariance_cohort")
    return spec, rows


def verify_download(record, files):
    # Hash the extracted files ourselves. Never trust downloader metadata alone.
    checks = {}
    for name in ("fna", "gff"):
        expected = record["sha256_" + name]
        actual = m1.sha256_file(Path(files[name]))
        checks[name] = dict(expected=expected, actual=actual, match=(actual == expected))
    return checks


def verify_cli(binary, expected):
    """Check the executable and its venv. Ignore path-dependent launcher bytes."""
    binary = binary.resolve(strict=True)
    prefix = binary.parent.parent
    require((prefix / "pyvenv.cfg").is_file(), "scansion_venv_required")
    version = subprocess.check_output([str(binary), "--version"], text=True,
                                      stderr=subprocess.PIPE, timeout=60).strip()
    require(version == "scansion " + expected, "wrong_cli_version")
    probe = """
from importlib.metadata import distribution, version
import hashlib, json
pkg = distribution("scansion")
h = hashlib.sha256()
for p in sorted(pkg.files or [], key=str):
    if str(p).startswith("scansion/") and p.suffix != ".pyc":
        h.update(str(p).encode() + bytes(1))
        h.update(hashlib.sha256(p.locate().read_bytes()).digest())
print(json.dumps(dict(scansion=pkg.version, package_sha256=h.hexdigest(),
                      numpy=version("numpy"), onnxruntime=version("onnxruntime"))))
"""
    stamp = json.loads(subprocess.check_output(
        [str(binary.parent / "python"), "-I", "-B", "-c", probe],
        text=True, stderr=subprocess.PIPE, timeout=90))
    require(stamp["scansion"] == expected, "wrong_package_version")
    return stamp


def safe_json(value):
    """Allow token-only strings. Paths, URLs, email and free-form logs fail closed."""
    local_names = {s.casefold() for s in (os.getenv("USER", ""), Path.home().name) if len(s) > 3}

    def check(item):
        if isinstance(item, dict):
            for k, v in item.items():
                require(isinstance(k, str), "invalid_json_key")
                check(k)
                check(v)
        elif isinstance(item, (list, tuple)):
            for v in item:
                check(v)
        elif isinstance(item, str):
            require(item.casefold() not in local_names and re.fullmatch(r"[a-zA-Z0-9_.+-]+", item) and
                    not re.search(r"(?i)(?:^s[0-9]{6,}$|^nucleus[a-z]|_lab$|^t2[qrs]$|^gh[pousr]_)", item),
                    "private_or_free_text")
        elif isinstance(item, float):
            require(math.isfinite(item), "nonfinite")
        else:
            require(item is None or isinstance(item, (int, bool)), "invalid_json_type")
    check(value)
    return json.dumps(value, allow_nan=False, sort_keys=True, indent=2) + "\n"


def write_json(path, data):
    text = safe_json(data)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, encoding="utf-8",
                                     prefix="." + path.name, delete=False) as stream:
        tmp = Path(stream.name)
        try:
            stream.write(text)
            stream.flush()
            os.fsync(stream.fileno())
            stream.close()
            os.replace(tmp, path)
        finally:
            tmp.unlink(missing_ok=True)


def cache_key(provenance, record):
    return dict(provenance, accession=record["accession"], sha256_fna=record["sha256_fna"],
                sha256_gff=record["sha256_gff"])


def store_ok(path, key, row):
    require(row["status"] == "ok" and row["accession"] == key["accession"] and
            row["parity"]["exact"], "bad_checkpoint")
    digest = hashlib.sha256(safe_json(row).encode()).hexdigest()
    write_json(path, dict(key=key, result_sha256=digest, result=row))


def reuse_ok(path, key):
    if not path.is_file():
        return None
    try:
        entry = json.loads(path.read_bytes())
        row = entry["result"]
        if (entry["key"] == key and row["status"] == "ok" and
                row["accession"] == key["accession"] and row["parity"]["exact"] is True and
                hashlib.sha256(safe_json(row).encode()).hexdigest() == entry["result_sha256"]):
            return row
    except (KeyError, ValueError, TypeError, OSError):
        pass
    return None


def exact_stop(score):
    if score is None:
        return None
    return {"n_ref": score["n_ref"], "n_pred_raw": score["n_pred_raw"],
            "neutral": score["n_pred_neutral_excluded_stop"], **score["exact_stop"]}


def snapshot(row, mode):
    """Identical projection of archive and replay, excluding wall time."""
    caller = "scansion_" + mode
    iso = row["plasmid_isolation"]["modes"][caller]
    merged = iso["all_plasmids_no_chr"]
    return {
        "full": {k: exact_stop(v) for k, v in row["callers"][caller]["strata"].items()},
        "isolated": {
            "per_plasmid": {
                k: {"length": v["length"], "zero": v["zero_predicted_calls"],
                    "single": exact_stop(v["single_plasmid"]), "full": exact_stop(v["full_assembly"])}
                for k, v in iso["per_plasmid"].items()},
            "zero_singles": iso["n_single_plasmid_zero_predicted_calls"],
            "single_plasmid_pooled": exact_stop(iso["single_plasmid_pooled"]),
            "all_plasmids_no_chr": exact_stop(merged["plasmid_all"]),
            "zero_pooled": merged["zero_predicted_calls"],
        },
        "controls": {k: row["negative_controls"][caller][k] for k in CONTROL_KEYS},
        "invariance": row["invariance"][mode] if row["invariance"] else None,
    }


def parity(expected, actual):
    """Exact typed comparison, including missing strata and zero-call flags."""
    result = dict(exact=True, compared=0, mismatches=0, max_abs_diff=0.0,
                  max_abs_f1_diff=0.0, max_abs_recall_diff=0.0, shape_mismatch=False)

    def compare(a, b, key=""):
        if isinstance(a, dict) and isinstance(b, dict):
            if a.keys() != b.keys():
                result["shape_mismatch"] = True
            for k in a.keys() & b.keys():
                compare(a[k], b[k], k)
            return
        result["compared"] += 1
        if type(a) is not type(b) or a != b:
            result["mismatches"] += 1
        if isinstance(a, (float, int)) and isinstance(b, (float, int)):
            require(math.isfinite(a) and math.isfinite(b), "nonfinite")
            delta = abs(a - b)
            result["max_abs_diff"] = max(result["max_abs_diff"], delta)
            if key in ("f1", "recall"):
                name = "max_abs_" + key + "_diff"
                result[name] = max(result[name], delta)

    compare(expected, actual)
    result["exact"] = not (result["shape_mismatch"] or result["mismatches"])
    return result


def baseline_f1(archive):
    return {name: {s: score["exact_stop"]["f1"] if score else None
                   for s, score in archive["callers"][name]["strata"].items()
                   if s in ("primary_chr", *STRATA.values())}
            for name in BASELINES}


def relative_gaps(scores, baseline, minimum):
    primary = scores["primary_chr"]
    gaps = {}
    for arm, s in STRATA.items():
        out = scores[s]
        if not out or min(out["n_ref"], primary["n_ref"]) < minimum:
            gaps[arm] = None
            continue
        gaps[arm] = {name: (out["f1"] - null[s]) - (primary["f1"] - null["primary_chr"])
                     for name, null in baseline.items()}
    return gaps


def protein_counts(refs, seqs):
    """Count identical translations within one assembly, before splitting replicons."""
    proteins = {}
    for ref in refs:
        dna = seqs[ref["contig"]][ref["start"] - 1:ref["end"]]
        if ref["strand"] == "-":
            dna = m1.revcomp(dna)
        proteins[ref["id"]] = m1.translate_cds_11(dna)
    require(len(proteins) == len(refs) and all(proteins.values()), "invalid_reference_id_or_length")
    counts = Counter(proteins.values())
    ambiguous = sum("X" in p or "*" in p for p in proteins.values())
    return {k: counts[p] for k, p in proteins.items()}, ambiguous


def copy_strata(refs, plasmids, copies):
    # No protein length threshold and no post-hoc filtering of missed genes.
    strata = {g: {b: set() for b in BINS} for g in GROUPS}
    for ref in refs:
        rid = ref["id"]
        bins = strata["all_plasmids" if ref["contig"] in plasmids else "chromosome"]
        bins["copy_eq_1" if copies[rid] == 1 else "copy_ge_2"].add(rid)
        if copies[rid] >= 4:
            bins["copy_ge_4"].add(rid)
    return strata


def paired_recall(ids, matched_old, matched_new):
    before, after = ids & matched_old, ids & matched_new
    n = len(ids)
    return {"n_ref": n, "tp_170": len(before), "tp_171": len(after),
            "gained": len(after - before), "lost": len(before - after),
            "recall_170": len(before) / n if n else None,
            "recall_171": len(after) / n if n else None,
            "delta_recall": (len(after) - len(before)) / n if n else None}


def read_calls(path):
    # A missing GFF must never become a zero-call result.
    require(path.is_file() and path.stat().st_size > 0, "missing_gff")
    calls = []
    lines = path.read_text().splitlines()
    require(lines and lines[0].startswith("##gff-version 3"), "invalid_gff")
    for line in lines:
        if line and not line.startswith("#"):
            f = line.split("\t")
            require(len(f) >= 9, "invalid_gff")
            if f[2] == "CDS":
                calls.append((f[0], int(f[3]), int(f[4]), f[6]))
    return calls


def nesting(calls):
    """Multiplicity-sensitive subset checks on CDS coordinates including strand."""
    counts = {k: Counter(v) for k, v in calls.items()}
    pairs = (("0.01", "0.05"), ("0.05", "0.10"))
    losses = {lo + "_to_" + hi: sum((counts[lo] - counts[hi]).values()) for lo, hi in pairs}
    return {"n_calls": {k: sum(c.values()) for k, c in counts.items()},
            "lost": losses, "nested": not any(losses.values())}


def check_nesting(binary, fasta, directory, mode, threads, base):
    # Both CLIs default to 0.05. Reuse that same full-assembly output.
    calls = {"0.05": base}
    for level in ("0.01", "0.10"):
        dest = directory / f"fdr_{mode}_{level}.gff3"
        args = [str(binary), "predict", str(fasta), "-o", str(dest), "-t", str(threads),
                "--model", mode, "--fdr", level]
        subprocess.run(args, timeout=m1.SUBPROCESS_TIMEOUT_S, capture_output=True, check=True)
        calls[level] = read_calls(dest)
    return nesting(calls)


def validate_outputs(directory, mode, plasmids, inv):
    paths = [f"single_{mode}_{pc}" for pc in plasmids] + [f"neg_st_{mode}", f"neg_sp_{mode}"]
    if len(plasmids) > 1:
        paths.append(f"all_plasmids_{mode}")
    if inv:
        paths.extend(f"inv_{mode}_{key}" for key in TRANSFORMS)
    for name in paths:
        read_calls(directory / (name + ".gff3"))


def control_lengths(row):
    return {k: row["negative_controls"][k] for k in
            ("dinuc_shuffle_bp", "native_intergenic_bp", "native_intergenic_count")}


def run_arm(binary, files, root, record, seed, inv, threads, do_fdr, refs, excluded, plasmids):
    accession = record["accession"]
    # This reuses the frozen slices, strict parser, standalone and pooled inputs,
    # and perturbation maps verbatim. Its incidental Pyrodigal reruns never
    # supply the comparators. No search database or downstream stage is built.
    replay = m1.evaluate_single_genome(
        accession, files, binary, root, target_db_dir=None, target_faa=None,
        seed_shuffle=seed, run_invariance=inv, threads=threads)
    for key in ("primary_chr", "replicons", "pgap_valid_cds", "pgap_exclusions"):
        require(replay[key] == record[key], "annotation_or_stratum_drift")
    require(control_lengths(replay) == control_lengths(record), "control_drift")

    directory = root / accession
    modes, matched = {}, {}
    for mode in MODES:
        validate_outputs(directory, mode, plasmids, inv)
        calls = read_calls(directory / f"scansion_{mode}.gff3")
        modes[mode] = snapshot(replay, mode)
        # Match once per whole assembly. Re-matching subsets could reuse a prediction.
        sc = m1.score_strict_1to1(refs, calls, set(record["replicons"]), excluded_cds=excluded)
        require(exact_stop(sc) == modes[mode]["full"]["all"], "full_score_mismatch")
        matched[mode] = set(sc["matched_stop_ref_ids"])
        require(len(matched[mode]) == sc["exact_stop"]["tp"], "nonunique_match")
        if do_fdr and inv:
            modes[mode]["fdr"] = check_nesting(binary, files["fna"], directory, mode, threads, calls)
    return modes, matched


def compare_modes(old, new, strata, old_hits, new_hits):
    def diff(a, b):
        if a is None or b is None:
            require(a is b, "stratum_mismatch")
            return None
        require(a["n_ref"] == b["n_ref"], "denominator_mismatch")
        return {k: b[k] - a[k] for k in ("f1", "recall", "tp")}

    x, y = old["isolated"], new["isolated"]
    deltas = {
        "full": {s: diff(v, new["full"][s]) for s, v in old["full"].items()},
        "D_g": {arm: {name: new["D_g"][arm][name] - val for name, val in vals.items()}
                if vals else None for arm, vals in old["D_g"].items()},
        "controls": {k: new["controls"][k] - old["controls"][k] for k in CONTROL_KEYS},
        "isolated": {k: diff(x[k], y[k]) for k in ("single_plasmid_pooled", "all_plasmids_no_chr")},
        "copy_recall": {g: {b: paired_recall(ids, old_hits, new_hits) for b, ids in bins.items()}
                        for g, bins in strata.items()},
    }
    deltas["isolated"]["zero_singles"] = y["zero_singles"] - x["zero_singles"]
    deltas["isolated"]["per_plasmid"] = {
        pc: {k: diff(row[k], y["per_plasmid"][pc][k]) for k in ("single", "full")}
        for pc, row in x["per_plasmid"].items()}
    if old["invariance"]:
        deltas["invariance"] = {
            t: {k: new["invariance"][t][k] - old["invariance"][t][k]
                for k in ("jaccard", "n_symmetric_diff", "exact_multiset_equal")}
            for t in TRANSFORMS}
    return deltas


def evaluate(row, files, scratch, binaries, seed, rules, threads, do_fdr):
    order, seqs, _ = m1.read_fasta(Path(files["fna"]))
    refs, _, _, excluded, _ = m1.parse_pgap_gff3_strict(
        Path(files["gff"]), {c: len(seqs[c]) for c in order})
    plasmids = [c for c in order if row["replicons"][c]["is_accessory_plasmid"]]
    copies, ambiguous = protein_counts(refs, seqs)
    strata = copy_strata(refs, set(plasmids), copies)
    require(sum(len(s[BINS[0]]) + len(s[BINS[1]]) for s in strata.values())
            == row["pgap_valid_cds"], "copy_partition")
    inv = row["accession"] in rules["invariance_accessions"]
    baseline = baseline_f1(row)
    result = dict(baseline_f1=baseline, control_sizes=control_lengths(row),
                  translations_with_X_or_internal_stop=ambiguous, versions={})
    hits = {}
    for version in (OLD, NEW):
        modes, hits[version] = run_arm(binaries[version], files, scratch / version, row,
                                      seed, inv, threads, do_fdr, refs, excluded, plasmids)
        if version == OLD:
            expected = {mode: snapshot(row, mode) for mode in MODES}
            observed = {mode: {k: v for k, v in modes[mode].items() if k != "fdr"}
                        for mode in MODES}
            result["parity"] = parity(expected, observed)
            if not result["parity"]["exact"]:
                return dict(status="replay_mismatch", parity=result["parity"])
        for detail in modes.values():
            detail["D_g"] = relative_gaps(detail["full"], baseline, rules["min_stratum_ref_cds"])
        result["versions"][version] = modes
    result["paired"] = {
        mode: compare_modes(result["versions"][OLD][mode], result["versions"][NEW][mode],
                            strata, hits[OLD][mode], hits[NEW][mode]) for mode in MODES}
    result["status"] = "ok"
    return result


def describe(values):
    vals = [v for v in values if v is not None]
    return dict(n=len(vals), median=median(vals) if vals else None,
                positive=sum(v > 0 for v in vals), negative=sum(v < 0 for v in vals),
                tied=vals.count(0))


def pooled_recall(scores):
    n = sum(s["n_ref"] for s in scores if s)
    tp = sum(s["tp"] for s in scores if s)
    return {"tp": tp, "n_ref": n, "recall": tp / n if n else None}


def isolation_summary(arms):
    singles = [v for a in arms for v in a["isolated"]["per_plasmid"].values()]
    merged = [a["isolated"]["all_plasmids_no_chr"] for a in arms]
    full = [a["full"]["plasmid_all"] for a in arms]
    gains = [m["recall"] - f["recall"] for m, f in zip(merged, full, strict=True)]
    present = [d for d, a in zip(gains, arms, strict=True) if not a["isolated"]["zero_pooled"]]
    multi = [d for d, a in zip(gains, arms, strict=True) if len(a["isolated"]["per_plasmid"]) > 1]
    return {
        "n_singles": len(singles), "zero_singles": sum(x["zero"] for x in singles),
        "single_plasmid_pooled": pooled_recall([x["single"] for x in singles]),
        "all_plasmids_no_chr": pooled_recall(merged),
        "full_assembly": pooled_recall(full),
        "pooled_minus_full_all": describe(gains),
        "pooled_minus_full_nonzero": describe(present),
        "pooled_minus_full_multi": describe(multi),
    }


def aggregate_copies(rows):
    n = sum(r["n_ref"] for r in rows)
    totals = {k: sum(r[k] for r in rows) for k in ("tp_170", "tp_171", "gained", "lost")}
    require(totals["tp_171"] - totals["tp_170"] == totals["gained"] - totals["lost"],
            "inconsistent_recall_transition")
    return dict(totals, n_ref=n, recall_170=totals["tp_170"] / n if n else None,
                recall_171=totals["tp_171"] / n if n else None,
                pooled_delta=(totals["gained"] - totals["lost"]) / n if n else None,
                genome_deltas=describe(r["delta_recall"] for r in rows))


def summarise_mode(rows, mode, do_fdr):
    def arm(version):
        return [r["versions"][version][mode] for r in rows]

    before, after = arm(OLD), arm(NEW)
    paired = [r["paired"][mode] for r in rows]
    result = {}
    for version, group in ((OLD, before), (NEW, after)):
        inv = [a["invariance"] for a in group if a["invariance"]]
        require(len(inv) == 3 and all(set(i) == set(TRANSFORMS) for i in inv), "incomplete_checks")
        result[version] = {
            "isolation": isolation_summary(group),
            "controls": {k: sum(a["controls"][k] for a in group) for k in CONTROL_KEYS},
            "full_f1": {s: describe(a["full"][s]["f1"] for a in group if a["full"][s])
                        for s in ("primary_chr", "secondary_chr", *STRATA.values())},
            "invariance": {
                "comparisons": sum(len(i) for i in inv),
                "equal": sum(x["exact_multiset_equal"] for i in inv for x in i.values()),
                "assemblies_all_equal": sum(all(x["exact_multiset_equal"] for x in i.values())
                                            for i in inv),
                "assemblies_checked": len(inv),
            },
        }
        if do_fdr:
            tests = [a["fdr"] for a in group if a["invariance"]]
            result[version]["fdr"] = dict(checked=len(tests), nested=sum(t["nested"] for t in tests))
    result["D_g"] = {}
    for arm_name in STRATA:
        result["D_g"][arm_name] = {}
        for comparator in BASELINES:
            result["D_g"][arm_name][comparator] = {
                k: describe(item["D_g"][arm_name][comparator] for item in group
                            if item["D_g"][arm_name] is not None)
                for k, group in ((OLD, before), (NEW, after), ("paired_delta", paired))}
    result["full_deltas"] = {
        stratum: {key: describe(p["full"][stratum][key] for p in paired if p["full"][stratum])
                  for key in ("f1", "recall")}
        for stratum in ("primary_chr", "secondary_chr", *STRATA.values())}
    result["copy_recall"] = {
        g: {b: aggregate_copies([p["copy_recall"][g][b] for p in paired]) for b in BINS}
        for g in GROUPS}
    result["control_deltas"] = {k: sum(p["controls"][k] for p in paired) for k in CONTROL_KEYS}
    transitions = Counter()
    for a, b in zip(before, after, strict=True):
        old, new = (item["isolated"]["per_plasmid"] for item in (a, b))
        require(old.keys() == new.keys(), "unpaired_plasmids")
        for pc in old:
            transitions[old[pc]["zero"], new[pc]["zero"]] += 1
    result["isolation_deltas"] = {
        "zero_to_nonzero": transitions[True, False],
        "nonzero_to_zero": transitions[False, True],
        "both_zero": transitions[True, True],
        "both_nonzero": transitions[False, False],
        "zero_singles": sum(p["isolated"]["zero_singles"] for p in paired),
        "pooled_recall": {k: result[NEW]["isolation"][k]["recall"] -
                          result[OLD]["isolation"][k]["recall"]
                          for k in ("single_plasmid_pooled", "all_plasmids_no_chr", "full_assembly")},
        "genome_recall": {k: describe(p["isolated"][k]["recall"] for p in paired)
                          for k in ("single_plasmid_pooled", "all_plasmids_no_chr")},
    }
    return result


def summarise(rows, do_fdr):
    require(len({r["accession"] for r in rows}) == len(rows) == 10 and
            all(r["status"] == "ok" and r["parity"]["exact"] for r in rows), "incomplete")
    modes = {m: summarise_mode(rows, m, do_fdr) for m in MODES}
    invariance = {}
    for v in (OLD, NEW):
        checks = [modes[m][v]["invariance"] for m in MODES]
        invariance[v] = {
            "comparisons": sum(c["comparisons"] for c in checks),
            "equal": sum(c["equal"] for c in checks),
            "assemblies_checked": 3,
            "assemblies_all_equal": sum(
                all(test["exact_multiset_equal"] for m in MODES
                    for test in r["versions"][v][m]["invariance"].values())
                for r in rows if r["versions"][v][MODES[0]]["invariance"]),
        }
        require(invariance[v]["comparisons"] == 18 and
                all(modes[m][v]["isolation"]["n_singles"] == 18 for m in MODES), "denominators")
    return {"modes": modes, "invariance": invariance,
            "control_sizes": {k: sum(r["control_sizes"][k] for r in rows)
                              for k in rows[0]["control_sizes"]}}


def process(record, index, spec, args, binaries, key):
    acc = record["accession"]
    ckpt = args.checkpoint_dir / (acc + ".json")
    cached = reuse_ok(ckpt, key)
    if cached:
        return cached
    seed = spec["deterministic_seeds"]["module1_dinuc_shuffle_base"] + index
    output = dict(accession=acc, shuffle_seed=seed)
    stage = "download"
    try:
        with tempfile.TemporaryDirectory(dir=args.work_dir) as tmp:
            scratch = Path(tmp)
            files = m1.download_ncbi_assembly(acc, scratch / "downloads", [])
            stage = "input_check"
            output["hashes"] = verify_download(record, files)
            if not all(x["match"] for x in output["hashes"].values()):
                return dict(output, status="hash_mismatch")
            stage = "evaluate"
            output.update(evaluate(record, files, scratch, binaries, seed, spec["module1_rules"],
                                   args.threads, args.check_fdr))
        if output["status"] == "ok":
            stage = "checkpoint"
            store_ok(ckpt, key, output)
        return output
    except Exception as exc:
        # Never serialize exception text, commands, URLs, stderr or host paths.
        reason = error_code(exc)
        return {"accession": acc, "status": "error", "stage": stage,
                "hashes": output.get("hashes"), "reason": reason}


ERRORS = {"missing_gff", "invalid_gff", "annotation_or_stratum_drift", "control_drift",
          "invalid_reference_id_or_length", "copy_partition", "full_score_mismatch",
          "nonunique_match", "stratum_mismatch", "denominator_mismatch", "private_or_free_text",
          "changed_frozen_input", "same_program", "scansion_venv_required", "wrong_cli_version",
          "wrong_package_version", "different_runtime_versions", "driver_version", "threads"}


def error_code(exc):
    if type(exc) is ValueError and str(exc) in ERRORS:
        return str(exc)
    if isinstance(exc, subprocess.CalledProcessError):
        return "process_exit_" + str(exc.returncode)
    return type(exc).__name__


def run(args):
    spec, records = load_cohort()
    require(args.threads >= 1, "threads")
    binaries = {OLD: args.scansion_170_bin.absolute(), NEW: args.scansion_171_bin.absolute()}
    require(not binaries[OLD].samefile(binaries[NEW]), "same_program")
    versions = {v: verify_cli(binary, v) for v, binary in binaries.items()}
    for dep in ("numpy", "onnxruntime"):
        require(versions[OLD][dep] == versions[NEW][dep], "different_runtime_versions")
    from importlib.metadata import version
    require(version("pyrodigal") == "3.7.1", "driver_version")
    provenance = {
        "mode": MODE, "cohort_sha256": PINS[MANIFEST], "archive_sha256": PINS[ARCHIVE],
        "runner_sha256": PINS[ROOT / "scripts/m1_runner.py"],
        "retest_sha256": m1.sha256_file(Path(__file__)), "python": platform.python_version(),
        "pyrodigal": "3.7.1", "versions": versions, "threads": args.threads,
        "check_fdr": args.check_fdr,
    }
    args.work_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    data = {
        "mode": MODE, "status": "running", "provenance": provenance, "genomes": rows,
        "interpretation": {
            "inference": "descriptive_only_reused_cohort",
            "D_g": "plasmid_minus_primary_chromosome_relative_to_archived_pyrodigal",
            "delta": "1.7.1_minus_1.7.0",
            "rate_units": "fractions",
            "P1": "all_plasmids",
            "P1a": "plasmids_under_200kb",
            "P1b": "absolute_GC_delta_at_least_3pp",
            "min_stratum_ref_cds": spec["module1_rules"]["min_stratum_ref_cds"],
            "copy_basis": "literal_table11_translation_all_retained_CDS_within_one_assembly",
            "copy_scope": "chromosome_includes_secondary_ge4_subset_of_ge2",
            "copy_limit": "protein_identity_is_a_proxy_no_mask_causal_attribution",
            "fdr": "full_CDS_coordinate_strand_multiset_inclusion_not_calibration",
        },
    }
    write_json(args.out_json, data)
    for index, record in enumerate(records):
        row = process(record, index, spec, args, binaries, cache_key(provenance, record))
        rows.append(row)
        print(row["accession"], row["status"], flush=True)
        write_json(args.out_json, data)
    data["n_ok"] = sum(r["status"] == "ok" for r in rows)
    data["max_abs_diff"] = max((r["parity"]["max_abs_diff"] for r in rows if "parity" in r),
                               default=None)
    data["status"] = "incomplete"
    if data["n_ok"] == 10:
        data["summary"] = summarise(rows, args.check_fdr)
        data["status"] = "ok"
    write_json(args.out_json, data)
    return 0 if data["status"] == "ok" else 1


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scansion-170-bin", required=True, type=Path)
    p.add_argument("--scansion-171-bin", required=True, type=Path)
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--check-fdr", action="store_true")
    p.add_argument("--work-dir", required=True, type=Path)
    p.add_argument("--checkpoint-dir", type=Path, default=ROOT / "work_v171/checkpoints")
    p.add_argument("--out-json", type=Path, default=DEFAULT_OUT)
    args = p.parse_args()
    if args.out_json.name != DEFAULT_OUT.name or args.out_json.is_symlink():
        p.error("expected a dedicated m1_retest_v171.json output")
    try:
        return run(args)
    except Exception as exc:
        print("Retest aborted", error_code(exc), file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
