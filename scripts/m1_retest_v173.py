#!/usr/bin/env python3
"""Non-blind SCANSION release comparison on the fixed ten-assembly panel.

Only 1.7.3 executes. Both earlier arms are immutable aggregate observations.
No raw data, coordinates, paths, subprocess output or sequences enter receipts.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import sys
import tempfile
from collections import Counter
from importlib.metadata import version
from pathlib import Path

if __package__:
    from . import m1_retest_v171 as prior, render_v171_followup as audit
else:
    import m1_retest_v171 as prior
    import render_v171_followup as audit

m1 = prior.m1
ROOT, MODES, GROUPS = prior.ROOT, prior.MODES, prior.GROUPS
require = prior.require
NEW = "1.7.3"
VERSIONS = (*audit.VERSIONS, NEW)
MODE = "non_blind_longitudinal_retest_scansion_1.7.0_vs_1.7.1_vs_1.7.3"
BINS = ("copy_eq_1", "copy_2_3", "copy_ge_4")
DEFAULT_OUT = ROOT / "results/m1_retest_v173.json"
AUDIT_SHA = "a8e8b091626d7b2e1552cdfac89d83da461a9b2afe7d948a7f82b31fdf648bd6"
V171_SHA = "282dbdf43bbea285abf8836b5be73002509fe2da26533abc91f103a43d37473f"


def load_history():
    require(m1.sha256_file(Path(audit.__file__)) == AUDIT_SHA and
            audit.INPUTS["results/m1_retest_v171.json"] == V171_SHA, "history_pin")
    inputs = audit.load_inputs()  # verifies both runners, both archives and the cohort
    audit.summarise(inputs)  # recompute archived arithmetic and require exact replay
    spec, archive, previous = inputs
    return spec, archive["genomes"], previous


def verify_download(record, history, files):
    require(record["accession"] == history["accession"] == files["accession"], "accession")
    checks = prior.verify_download(record, files)  # hash the extracted bytes again
    for kind, check in checks.items():
        old = history["hashes"][kind]
        check["v171_actual"] = old["actual"]
        check["match"] = (check["match"] and old["match"] is True and
                          check["actual"] == old["actual"] == old["expected"])
    return checks


def fasta_case(path):
    """Read original bytes before the historical reader uppercases derived records."""
    lengths = {}
    name = None
    lower = soft = upper = 0
    with Path(path).open("rb") as stream:
        for line in stream:
            if line.startswith(b">"):
                name = line[1:].split()[0].decode("ascii")
                require(name not in lengths, "duplicate_contig")
                lengths[name] = 0
                continue
            bases = line.strip()
            if not bases:
                continue
            require(name is not None and len(bases.split()) == 1, "bad_fasta")
            lengths[name] += len(bases)
            lower += len(bases) - len(bases.translate(None, b"abcdefghijklmnopqrstuvwxyz"))
            soft += len(bases) - len(bases.translate(None, b"acgtu"))
            upper += len(bases) - len(bases.translate(None, b"ACGTU"))
    require(lengths and min(lengths.values()) > 0, "bad_fasta")
    total = sum(lengths.values())
    return lengths, dict(total_bp=total, lowercase_bp=lower, lowercase_fraction=lower / total,
                         lowercase_acgtu_bp=soft, uppercase_acgtu_bp=upper,
                         mixed_case_mask_input=bool(soft and upper))


def check_gff(path, lengths):
    """Audit the 1.7.3 native layout independently of the historical row parser."""
    lines = path.read_text(encoding="utf-8").splitlines()
    require(lines and lines[0] == "##gff-version 3", "gff_header")
    regions, genes, transcripts, chains = {}, {}, {}, {}
    exons, segments = Counter(), Counter()
    calls = []
    for line in lines:
        if line.startswith("##sequence-region "):
            _, name, start, end = line.split()
            require(start == "1" and name not in regions, "gff_regions")
            regions[name] = int(end)
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        require(len(fields) == 9, "gff_columns")
        name, source, kind, start, end, _, strand, phase, text = fields
        lo, hi = int(start), int(end)
        require(source == "SCANSION" and strand in "+-" and len(strand) == 1 and
                1 <= lo <= hi <= lengths.get(name, 0), "gff_coordinates")
        attr = dict(token.split("=", 1) for token in text.split(";") if token)
        fid, parent = attr.get("ID"), attr.get("Parent")
        require(fid and kind in ("gene", "mRNA", "exon", "CDS"), "gff_feature")
        span = (name, lo, hi, strand)
        if kind == "gene":
            require(fid not in genes, "gff_gene")
            genes[fid] = span
        elif kind == "mRNA":
            require(fid not in transcripts and genes.get(parent) == span, "gff_transcript")
            transcripts[fid] = parent
        else:
            require(parent in transcripts, "gff_parent")
            c, a, b, st = genes[transcripts[parent]]
            require((c, st) == (name, strand) and a <= lo <= hi <= b, "gff_span")
            if kind == "exon":
                exons[parent, lo, hi] += 1
            else:
                require(fid == parent + ".cds" and phase in {"0", "1", "2"}, "gff_cds")
                segments[parent, lo, hi] += 1
                chains.setdefault(parent, []).append((lo, hi, int(phase)))
                calls.append(span)
    require(regions == lengths, "gff_regions")
    require(Counter(transcripts.values()) == Counter(genes.keys()) and
            chains.keys() == transcripts.keys() and segments == exons, "gff_incomplete")
    for tid, parts in chains.items():
        _, start, end, strand = genes[transcripts[tid]]
        require(min(x[0] for x in parts) == start and max(x[1] for x in parts) == end,
                "gff_span")
        used = 0
        for a, b, phase in sorted(parts, reverse=strand == "-"):
            require(phase == (-used) % 3, "gff_phase")
            used += b - a + 1
    require(calls == prior.read_calls(path), "gff_parser_drift")
    return dict(cds_rows=len(calls), transcripts=len(chains),
                split_transcripts=sum(len(v) > 1 for v in chains.values()))


def check_outputs(directory, lengths, plasmids, arms, inv):
    """Every full, single, pooled, control, perturbation and threshold output."""
    reports = {}
    for mode, arm in arms.items():
        targets = {"scansion_" + mode: None, "neg_st_" + mode: "neg_standalone",
                   "neg_sp_" + mode: "neg_spiked"}
        derived = [f"single_{mode}_{pc}" for pc in plasmids]
        if len(plasmids) > 1:
            derived.append("all_plasmids_" + mode)
        if inv:
            derived.extend(f"inv_{mode}_{t}" for t in prior.TRANSFORMS)
            for threshold in ("0.01", "0.10"):
                targets[f"fdr_{mode}_{threshold}"] = None
        targets.update({name: name for name in derived})
        for key, fasta in targets.items():
            sizes = lengths
            if fasta is not None:
                sizes, info = fasta_case(directory / (fasta + ".fna"))
                require(info["lowercase_bp"] == 0, "derived_case_drift")
            reports[key] = check_gff(directory / (key + ".gff3"), sizes)
        require(reports["scansion_" + mode]["cds_rows"] == arm["full"]["all"]["n_pred_raw"],
                "gff_full_count")
    require(set(reports) == {p.stem for p in directory.glob("*.gff3")}, "gff_inventory")
    return reports


def counts(n, tp):
    require(0 <= tp <= n, "copy_counts")
    return dict(n_ref=n, tp=tp, recall=tp / n if n else None)


def old_bins(bins, v):
    """Subtract the nested >=4 bin from >=2 on counts, never on rates."""
    key = {"1.7.0": "tp_170", "1.7.1": "tp_171"}[v]
    one, two, four = (bins[b] for b in prior.BINS)
    return {BINS[0]: counts(one["n_ref"], one[key]),
            BINS[1]: counts(two["n_ref"] - four["n_ref"], two[key] - four[key]),
            BINS[2]: counts(four["n_ref"], four[key])}


def new_bins(strata, hits):
    one, two, four = (strata[b] for b in prior.BINS)
    require(four <= two and one.isdisjoint(two), "copy_partition")
    return {b: counts(len(ids), len(ids & hits))
            for b, ids in zip(BINS, (one, two - four, four), strict=True)}


def check_bins(current, baseline, full, group):
    require(all(current[b]["n_ref"] == baseline[b]["n_ref"] for b in BINS), "copy_denominators")
    require(audit.total(current.values()) == audit.total([full[s] for s in audit.GROUPS[group]]),
            "copy_total")


def evaluate(record, history, files, scratch, binary, rules, threads):
    sizes, case = fasta_case(files["fna"])
    order, seqs, _ = m1.read_fasta(Path(files["fna"]))
    require(order == list(sizes) and {k: len(v) for k, v in seqs.items()} == sizes, "fasta_drift")
    refs, _, _, excluded, _ = m1.parse_pgap_gff3_strict(Path(files["gff"]), sizes)
    plasmids = [c for c in order if record["replicons"][c]["is_accessory_plasmid"]]
    copies, ambiguous = prior.protein_counts(refs, seqs)
    require(ambiguous == history["translations_with_X_or_internal_stop"], "translation_drift")
    strata = prior.copy_strata(refs, set(plasmids), copies)
    inv = record["accession"] in rules["invariance_accessions"]
    # The original full FASTA goes directly to the CLI. Derived inputs use the
    # same uppercase record construction, transformations and seeds as before.
    arms, hits = prior.run_arm(binary, files, scratch, record, history["shuffle_seed"], inv,
                               threads, True, refs, excluded, plasmids)
    reports = check_outputs(scratch / record["accession"], sizes, plasmids, arms, inv)
    require(all(v["match"] for v in verify_download(record, history, files).values()),
            "input_changed")
    baseline = prior.baseline_f1(record)
    versions = {v: {} for v in VERSIONS}
    for mode in MODES:
        arm = arms[mode]
        audit.audit_checks(arm, inv)
        arm["D_g"] = prior.relative_gaps(arm["full"], baseline, rules["min_stratum_ref_cds"])
        audit.check(arm["D_g"], audit.gaps(arm["full"], baseline, rules["min_stratum_ref_cds"]),
                    "relative_gap")
        for score in arm["full"].values():
            audit.audit_score(score)
        ref = history["paired"][mode]["copy_recall"]
        for v in audit.VERSIONS:
            old = {g: old_bins(ref[g], v) for g in GROUPS}
            versions[v][mode] = dict(history["versions"][v][mode], copy_recall=old)
        arm["copy_recall"] = {g: new_bins(strata[g], hits[mode]) for g in GROUPS}
        for g in GROUPS:
            check_bins(arm["copy_recall"][g], versions[prior.NEW][mode]["copy_recall"][g],
                       arm["full"], g)
        versions[NEW][mode] = arm
    return dict(fasta_case=case, gff_checks=reports, versions=versions, baseline_f1=baseline,
                control_sizes=prior.control_lengths(record), shuffle_seed=history["shuffle_seed"],
                translations_with_X_or_internal_stop=ambiguous)


def contrast(old, new):
    # Version-specific matched IDs were not archived. Only net changes are identifiable.
    change = audit.score_change
    a, b = old["isolated"], new["isolated"]
    require(a["per_plasmid"].keys() == b["per_plasmid"].keys(), "unpaired_plasmids")
    isolation = {s: change(a[s], b[s]) for s in audit.CONTEXTS[:2]}
    isolation["zero_singles"] = b["zero_singles"] - a["zero_singles"]
    isolation["per_plasmid"] = {
        pc: {s: change(v[s], b["per_plasmid"][pc][s]) for s in ("single", "full")}
        for pc, v in a["per_plasmid"].items()}
    require(all(bool(old["D_g"][s]) == bool(new["D_g"][s]) for s in prior.STRATA),
            "gap_eligibility")
    return {
        "full": {s: change(v, new["full"][s]) for s, v in old["full"].items()},
        "D_g": {s: {k: new["D_g"][s][k] - x for k, x in d.items()} if d else None
                for s, d in old["D_g"].items()},
        "controls": {k: new["controls"][k] - old["controls"][k] for k in prior.CONTROL_KEYS},
        "isolated": isolation,
        "copy_recall": {g: {k: new["copy_recall"][g][k]["recall"] - v["recall"]
                            if v["n_ref"] else None for k, v in old["copy_recall"][g].items()}
                        for g in GROUPS}}


def summarise_arm(arms):
    checks = [a for a in arms if a["invariance"]]
    tests = [t for a in checks for t in a["invariance"].values()]
    require(len(checks) == 3 and len(tests) == 9, "invariance_cohort")
    isolation = prior.isolation_summary(arms)
    require(isolation["n_singles"] == 18, "plasmid_count")
    return {
        "isolation": isolation,
        "controls": {k: sum(a["controls"][k] for a in arms) for k in prior.CONTROL_KEYS},
        "fdr": dict(checked=len(checks), nested=sum(a["fdr"]["nested"] for a in checks)),
        "invariance": dict(comparisons=len(tests), equal=sum(t["exact_multiset_equal"] for t in tests)),
        "full_f1": {s: prior.describe(a["full"][s]["f1"] for a in arms if a["full"][s])
                    for s in arms[0]["full"]},
        "D_g": {s: {k: prior.describe(a["D_g"][s][k] for a in arms if a["D_g"][s])
                    for k in prior.BASELINES} for s in prior.STRATA},
        "copy_recall": {g: {b: prior.pooled_recall([a["copy_recall"][g][b] for a in arms])
                            for b in BINS} for g in GROUPS}}


def summarise(rows):
    require(len({r["accession"] for r in rows}) == len(rows) == 10 and
            all(r["status"] == "ok" for r in rows), "incomplete")
    modes, inv = {}, {}
    for mode in MODES:
        modes[mode] = {v: summarise_arm([r["versions"][v][mode] for r in rows]) for v in VERSIONS}
    for v in VERSIONS:
        inv[v] = {k: sum(modes[m][v]["invariance"][k] for m in MODES)
                  for k in ("comparisons", "equal")}
    checks = [g for r in rows for g in r["gff_checks"].values()]
    require(len(checks) == 138, "gff_inventory")
    return dict(modes=modes, invariance=inv,
                control_sizes={k: sum(r["control_sizes"][k] for r in rows) for k in audit.SIZES},
                lowercase_bp=sum(r["fasta_case"]["lowercase_bp"] for r in rows),
                mixed_case_mask_inputs=sum(r["fasta_case"]["mixed_case_mask_input"] for r in rows),
                gff_files_checked=len(checks),
                split_transcripts_across_runs=sum(g["split_transcripts"] for g in checks))


def digest(row):
    return hashlib.sha256(prior.safe_json(row).encode("utf-8")).hexdigest()


def valid(row, key):
    return (row["status"] == "ok" and row["accession"] == key["accession"] and
            set(row["versions"]) == set(VERSIONS) and bool(row["gff_checks"]) and
            all(row["hashes"][kind]["match"] is True and
                row["hashes"][kind]["actual"] == row["hashes"][kind]["expected"] ==
                row["hashes"][kind]["v171_actual"] == key["sha256_" + kind]
                for kind in ("fna", "gff")))


def store_ok(path, key, row):
    require(valid(row, key), "bad_checkpoint")
    prior.write_json(path, dict(key=key, result_sha256=digest(row), result=row))


def reuse_ok(path, key):
    try:
        entry = json.loads(path.read_bytes())
        if (entry["key"] == key and valid(entry["result"], key)
                and entry["result_sha256"] == digest(entry["result"])):
            return entry["result"]
    except (KeyError, OSError, TypeError, ValueError):
        pass
    return None


def reason(exc):
    # Never export untrusted exception text. Preserve a few stable failure codes.
    if type(exc) is ValueError and str(exc) in {
        "gff_header", "gff_regions", "gff_columns", "gff_coordinates", "gff_feature",
        "gff_gene", "gff_parent", "gff_cds", "gff_incomplete", "gff_transcript", "gff_phase",
        "gff_span", "gff_parser_drift", "gff_full_count", "gff_inventory", "input_changed",
        "bad_fasta", "duplicate_contig", "derived_case_drift", "runtime_drift", "history_pin",
        "copy_denominators", "copy_counts", "copy_total", "bad_checkpoint", "accession"
    }:
        return str(exc)
    return prior.error_code(exc)


def process(record, history, rules, args, key):
    acc = record["accession"]
    checkpoint = args.checkpoint_dir / (acc + ".json")
    cached = reuse_ok(checkpoint, key)
    if cached:
        return cached
    hashes = None
    stage = "download"
    try:
        with tempfile.TemporaryDirectory(dir=args.work_dir) as tmp:
            scratch = Path(tmp)
            files = m1.download_ncbi_assembly(acc, scratch / "downloads", [])
            stage = "input_check"
            hashes = verify_download(record, history, files)
            if not all(x["match"] for x in hashes.values()):
                return dict(accession=acc, status="hash_mismatch", hashes=hashes)
            stage = "evaluate"
            scored = evaluate(record, history, files, scratch, args.scansion_173_bin,
                              rules, args.threads)
            paired = {m: contrast(scored["versions"][prior.NEW][m], scored["versions"][NEW][m])
                      for m in MODES}
            row = dict(accession=acc, status="ok", hashes=hashes, paired=paired, **scored)
        stage = "checkpoint"
        store_ok(checkpoint, key, row)
        return row
    except Exception as exc:
        return dict(accession=acc, status="error", stage=stage, reason=reason(exc), hashes=hashes)


def run(args):
    spec, records, history = load_history()
    require(args.threads > 0, "threads")
    args.scansion_173_bin = args.scansion_173_bin.resolve(strict=True)
    stamp = prior.verify_cli(args.scansion_173_bin, NEW)
    previous = history["provenance"]
    require(all(stamp[k] == previous["versions"][prior.NEW][k] for k in ("numpy", "onnxruntime")),
            "runtime_drift")
    require(version("pyrodigal") == previous["pyrodigal"], "driver_version")
    provenance = dict(
        mode=MODE, executed=NEW, archived=list(audit.VERSIONS), check_fdr=True,
        cohort_sha256=previous["cohort_sha256"], archive_sha256=previous["archive_sha256"],
        v171_sha256=V171_SHA, v171_runner_sha256=previous["retest_sha256"], audit_sha256=AUDIT_SHA,
        runner_sha256=previous["runner_sha256"], retest_sha256=m1.sha256_file(Path(__file__)),
        archived_v170_max_abs_diff=history["max_abs_diff"], threads=args.threads,
        archived_threads=previous["threads"], python=platform.python_version(),
        pyrodigal=previous["pyrodigal"], versions={**previous["versions"], NEW: stamp})
    args.work_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    data = dict(mode=MODE, provenance=provenance, status="running", genomes=rows, n_ok=0,
                interpretation=dict(
                    inference="descriptive_only_reused_cohort", rate_units="fractions",
                    paired="1.7.3_minus_1.7.1", copy_bins=list(BINS),
                    copy_basis="identical_retained_table11_translations_within_assembly",
                    copy_limit="aggregate_counts_only_no_locus_transitions_or_mask_attribution",
                    case="original_full_and_fdr_uppercase_derived_inputs_as_archived",
                    case_limit="mixed_case_may_confound_isolation_and_invariance",
                    scoring="historical_exact_stop_per_CDS_row_neutral_exclusions",
                    fdr="non_strict_coordinate_strand_multiset_inclusion_only"))
    prior.write_json(args.out_json, data)
    for record, old in zip(records, history["genomes"], strict=True):
        key = prior.cache_key(provenance, record)
        row = process(record, old, spec["module1_rules"], args, key)
        rows.append(row)
        data["n_ok"] += int(row["status"] == "ok")
        prior.write_json(args.out_json, data)
        print(row["accession"], row["status"], row.get("reason", ""), flush=True)
    data["status"] = "incomplete"
    if data["n_ok"] == len(records):
        data["summary"] = summarise(rows)
        data["status"] = "ok"
    prior.write_json(args.out_json, data)
    return 0 if data["status"] == "ok" else 1


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scansion-173-bin", type=Path, required=True)
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--work-dir", type=Path, required=True)
    p.add_argument("--checkpoint-dir", type=Path, default=ROOT / "work_v173/checkpoints")
    p.add_argument("--out-json", type=Path, default=DEFAULT_OUT)
    args = p.parse_args()
    if args.out_json.name != DEFAULT_OUT.name or args.out_json.is_symlink():
        p.error("expected a dedicated m1_retest_v173.json output")
    try:
        return run(args)
    except Exception as exc:
        print("Retest aborted", reason(exc), file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
