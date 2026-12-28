#!/usr/bin/env python3
"""Reproduce v1.1.3 from five frozen inputs. No sequences, network or pipeline imports.

Run with Python 3.12 and Matplotlib 3.10.8. Use --check for byte comparisons,
or --audit-only for a standard-library check of the inputs and adjudications.
"""
import argparse
import hashlib
import io
import json
import math
import os
import re
import tempfile
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[1]
PROTOCOL = "5ca6430c59edffcef58b6337d414d4ffe3efa9e99033d9bb9665d613ebac1377"
INPUTS = {
    "manifests/cohort_spec_v1.1.3.json": "ec0a8e473c8431e0bccff95b18f2014d83ec6630f86c2e73707d677f1a8b5a7f",
    "results/m2_preflight_v113.json": "f5c20ae2414ee1d375f8323522d46293c21e649ee6c5a2c0fe1c7996447a3598",
    "results/m1_blind_v113.json": "ecac2f1a63ffd752f966652b950e06ce49767d95de48100111d32df3b491b396",
    "results/m2_blind_v113.json": "ce9d8f92cd13f5ce525540b152c4c3d6bba644c14e6dd3b0e01b134f3ba61d70",
    "results/blind_verdicts_v113.json": "51c21641a6efb083752ce5eb3bd45d9bc4674666bbd45de623cc8884bea8bf62",
}
SUMMARY = "results/report_summary_v113.json"
MODES = ("universal", "ab-initio")
ARMS = ("1.2.0", "1.2.1", "1.11.0")
STRATA = {"P1_all_plasmids": "plasmid_all", "P1a_small_plasmid": "small_plasmid",
          "P1b_plasmid_dgc_ge3": "plasmid_dgc_ge3"}
CV = ("cv_k5_masked_primary", "cv_k10_masked_sensitivity",
      "cv_k5_shift1_jitter_check", "cv_k5_unmasked_sensitivity")
CONTRASTS = {"v121_minus_v120": (1, 0), "v111_minus_v120": (2, 0), "v111_minus_v121": (2, 1)}


def require(ok, context):
    if not ok:
        raise ValueError(context)


def same(x, y, context, tol=1e-12):
    require(math.isfinite(x) and abs(x - y) <= tol, f"{context} difference: {x} vs {y}")


def load_inputs():
    loaded = []
    for name, digest in INPUTS.items():
        data = (ROOT / name).read_bytes()
        require(hashlib.sha256(data).hexdigest() == digest, f"Frozen input changed: {name}")
        loaded.append(json.loads(data))
    spec, pre, m1, m2, verdicts = loaded
    for run in (pre, m1, m2):
        require(run["protocol_sha256"] == PROTOCOL, "Protocol identity")
        require(run["script_hashes"]["cohort_spec_v1.1.3.json"] == next(iter(INPUTS.values())),
                "Manifest identity")
    for key, run in (("m1", m1), ("m2", m2)):
        require(verdicts["inputs"][key + "_sha256"] == INPUTS[f"results/{key}_blind_v113.json"]
                and run["mode"] == "blind_holdout_v1.1.3", "Verdict provenance")
    ids = [r["accession"] for r in spec["module1_blind_genomes"]]
    require(ids == [g["accession"] for g in m1["genomes"]] ==
            [r["accession"] for r in m1["download_log"]], "Genome ledger")
    require(len(set(ids)) == 10 and all(g["status"] == "ok" and
            set(g["target_db_source_genomes"]) == set(ids) - {g["accession"]}
            for g in m1["genomes"]), "Genome completeness")
    require(not pre["datasets"] and not pre["download_log"], "Preflight scope")
    require(len(m2["download_log"]) == len(m2["datasets"]) == 7, "Alignment coverage")
    for row, log in zip(spec["module2_blind_alignments"], m2["download_log"], strict=True):
        d = m2["datasets"][row["id"]]
        require(d["status"] == "ok" and log["dataset_id"] == row["id"]
                and log["md5"] == row["expected_md5"] and log["url"] == row["download_url"]
                and log["sha256"] == d["qc"]["sha256"], "Alignment ledger")
    return spec, pre, m1, m2, verdicts


def sign_p(positive, negative):
    n = positive + negative
    if n == 0:
        return None
    tail = sum(math.comb(n, i) for i in range(min(positive, negative) + 1))
    return min(1.0, 2 * tail / 2**n)


def describe(values):
    xs = list(values)
    pos = sum(x > 0 for x in xs)
    neg = sum(x < 0 for x in xs)
    return dict(n=len(xs), positive=pos, negative=neg, ties=len(xs)-pos-neg,
                median=float(median(xs)), exact_p=sign_p(pos, neg))


def adjudicate(s, direction, minimum):
    if s["n"] < minimum:
        return "NOT EVALUABLE"
    if s["median"] * direction <= 0 or (s["positive"] - s["negative"]) * direction <= 0:
        return "NOT SUPPORTED"
    return "SUPPORTED" if s["exact_p"] < 0.05 else "UNRESOLVED"


def verify_stats(s, target, median_key):
    for k in ("positive", "negative", "ties"):
        require(s[k] == target["n_" + k], median_key + " " + k)
    same(s["median"], target[median_key], median_key)
    same(s["exact_p"], target["exact_two_sided_sign_p"], median_key + " sign test")


def stop_f1(obs, raw=False):
    n = obs["n_ref"]
    m = obs["n_pred_raw"] - (0 if raw else obs["n_pred_neutral_excluded_stop"])
    obs_stop = obs["exact_stop_raw_sensitivity" if raw else "exact_stop"]
    tp = obs_stop["tp"]
    require(0 <= tp <= min(n, m) and m == obs_stop["n_pred_eff"], "Stop counts")
    val = Fraction(2 * tp, n + m) if n + m else Fraction(0)
    same(float(val), obs_stop["f1"], "Stop F1")
    return val


def p1(genomes, key, rules, expected):
    results = {}
    for claim, st in STRATA.items():
        target = expected[claim]
        deltas, rows = [], []
        for g in genomes:
            def obs(model, group):
                return g["callers"][model]["strata"][group] or {}

            if min(obs(key, j).get("n_ref", 0) for j in (st, "primary_chr")) < rules["min_stratum_ref_cds"]:
                continue

            def contrast(model="pyrodigal_single", raw=False):
                def gap(j):
                    return stop_f1(obs(key, j), raw) - stop_f1(obs(model, j), raw)
                return gap(st) - gap("primary_chr")

            delta = contrast()
            deltas.append(delta)
            rows.append(dict(accession=g["accession"], n_ref=obs(key, st)["n_ref"],
                             D_g=float(delta), raw=float(contrast(raw=True)),
                             meta=float(contrast("pyrodigal_meta"))))
        stats = describe(deltas)
        stats["verdict"] = ("DESCRIPTIVE_ONLY" if claim.startswith("P1b") else
                            adjudicate(stats, -1, rules["min_eligible_genomes_for_sign_test"]))
        require(stats["verdict"] == target["verdict"], claim)
        verify_stats(stats, target, "median_D_g")
        for r, t in zip(rows, target["per_genome"], strict=True):
            require(r["accession"] == t["accession"], claim + " accession")
            for k, f in (("D_g", "single"), ("raw", "single_raw_sensitivity"),
                         ("meta", "meta_sensitivity")):
                same(r[k], t["D_g_vs_" + f], claim)
        results[claim] = dict(**stats, per_genome=rows)
    return results


def isolation(genomes, key, target):
    rows = []
    for g in genomes:
        isolated = g["plasmid_isolation"]["modes"][key]
        singles = [r["single_plasmid"] for r in isolated["per_plasmid"].values()]
        combined = isolated["all_plasmids_no_chr"]["plasmid_all"]
        full = g["callers"][key]["strata"]["plasmid_all"]
        n = sum(r["n_ref"] for r in singles)
        require(n == full["n_ref"] == combined["n_ref"] and n > 0, "Plasmid denominator")
        joint_tp, full_tp = combined["exact_stop"]["tp"], full["exact_stop"]["tp"]
        rows.append(dict(accession=g["accession"], n_plasmids=len(singles), n_ref=n,
                         zero_singles=sum(r["n_pred_raw"] == 0 for r in singles),
                         pooled_single_recall=sum(r["exact_stop"]["tp"] for r in singles)/n,
                         all_no_chr_recall=joint_tp/n, full_recall=full_tp/n,
                         higher=joint_tp > full_tp, nonzero=combined["n_pred_raw"] > 0))
    subset = [r for r in rows if r["nonzero"]]
    require(all(r["nonzero"] == (r["n_plasmids"] > 1) for r in rows), "Subset label")
    for r, t in zip(rows, target["all_plasmids_no_chr_vs_full_assembly"], strict=True):
        same(r["all_no_chr_recall"], t["all_plasmids_no_chr_recall"], "Joint recall")
        same(r["full_recall"], t["full_assembly_recall"], "Full recall")
    total = sum(r["n_plasmids"] for r in rows)
    zero = sum(r["zero_singles"] for r in rows)
    require(total == target["n_plasmids_total"] and zero == target["n_single_plasmid_zero_predicted_calls"],
            "Standalone counts")
    return dict(total=total, zero=zero, all_n=len(rows), all_higher=sum(r["higher"] for r in rows),
                multi_n=len(subset), multi_higher=sum(r["higher"] for r in subset), per_genome=rows)


def controls(genomes, rules):
    tests = []
    for g in genomes:
        if not g["invariance"]:
            continue
        for mode in MODES:
            for variant in rules["invariance_perturbations"]:
                r = g["invariance"][mode][variant]
                require(r["exact_multiset_equal"] and r["jaccard"] == 1 and
                        r["n_base"] == r["n_pert"] and not r["n_symmetric_diff"], "Invariance")
                tests.append(g["accession"])
    require(set(tests) == set(rules["invariance_accessions"]), "Invariance coverage")
    ctrls = [g["negative_controls"] for g in genomes]
    totals = {k: sum(r[k] for r in ctrls) for k in
              ("dinuc_shuffle_bp", "native_intergenic_bp", "native_intergenic_count")}
    for key in ("scansion_universal", "scansion_ab-initio", "pyrodigal_single_spiked"):
        totals[key] = {k: sum(r[key][k] for r in ctrls) for k in ctrls[0][key] if k.endswith("_calls")}
    for key in ("decoy_reversed_hits", "n_pgap_translated_ge20aa", "n_href_total"):
        totals[key] = sum(g["propagation"][key] for g in genomes)
    return dict(invariant_genomes=sorted(set(tests)), identical_multisets=len(tests), controls=totals,
                valid_cds=sum(g["pgap_valid_cds"] for g in genomes),
                excluded_groups=sum(sum(g["pgap_exclusions"].values()) for g in genomes),
                excluded_intervals=sum(g["annotation_provenance"]["n_excluded_cds_intervals"] for g in genomes))


def net(table):
    return Fraction(table["tiled_only"] - table["whole_only"], table["n_missed"])


def p2(genomes, key, rules, expected):
    buckets = ("censor_risk", "non_censored")
    pools = {k: Counter() for k in buckets}
    deltas, rows = {}, []
    for g in genomes:
        acc = g["accession"]
        h = g["propagation"]
        tr = h["tblastn_translated_recovery"]
        tabs = tr["callers"][key]
        require(tr["max_target_seqs"] == h["max_target_seqs"] == rules["parallax_max_target_seqs"],
                "Cap changed")
        for bucket, pool in pools.items():
            t = tabs[bucket]
            require(t["n_missed"] == sum(t[s] for s in ("neither", "whole_only", "tiled_only", "both"))
                    and t["n_missed"] > 0, "Paired counts or eligibility")
            pool.update(t)
        require(all(tabs["all"][k] == sum(tabs[s][k] for s in buckets) for k in tabs["all"]),
                "Strata partition")
        cr, nc = (net(tabs[s]) for s in buckets)
        deltas[acc] = cr - nc
        rows.append(dict(accession=acc, risk_n=tabs[buckets[0]]["n_missed"],
                         other_n=tabs[buckets[1]]["n_missed"], risk_rate=float(cr),
                         other_rate=float(nc), delta_R_g=float(cr - nc),
                         tiled_cap=tr["tiled_queries_at_cap"], whole_cap=tr["whole_queries_at_cap"],
                         ref_cap=h["ref_blastp_queries_at_cap"],
                         caller_cap=h["callers"][key]["blastp_queries_at_cap"]))
    stats = describe(deltas.values())
    stats["verdict"] = adjudicate(stats, 1, rules["min_eligible_genomes_for_sign_test"])
    target = expected["cluster_aware_genome_inference"]
    verify_stats(stats, target, "median_delta_R_g")
    require(stats["verdict"] == expected["verdict"], "P2 verdict")
    for row, t in zip(rows, target["per_genome"], strict=True):
        require(row["accession"] == t["accession"], "P2 accession")
        same(row["delta_R_g"], t["delta_R_g"], "P2 contrast")
    frozen = expected["descriptive_pooled_loci_only"]
    for bucket, pool in pools.items():
        require(dict(pool) == frozen["pooled_2x2_tables"][bucket], "Pooled cells")
        same(float(net(pool)), frozen[bucket + "_pooled_net_gain_rate"], "Pooled rate")
    loo = [dict(omitted=acc, **describe(d for k, d in deltas.items() if k != acc)) for acc in deltas]
    pooled = {k: dict(**counts, paired_net_rate=float(net(counts)),
                      mcnemar_p=sign_p(counts["tiled_only"], counts["whole_only"]))
              for k, counts in pools.items()}
    for k, table in pooled.items():
        require(math.isclose(table["mcnemar_p"], frozen[k + "_mcnemar_p_descriptive"], rel_tol=1e-12),
                "Descriptive paired p")
    return dict(**stats, per_genome=rows, pooled_descriptive=pooled, leave_one_out_post_hoc=loo)


def parity_checks(pre, m2, rules):
    probes, errors, drifts, adds = [], [], [], []
    for run in (pre, m2):
        probe = run["synthetic_rc_ambig_gap_probe"]["arms"]
        require(run["parser_format_rehearsal"]["all_passed"] and probe[ARMS[2]]["did_rc"]
                and probe[ARMS[2]]["wrong_strand_abs_nats"] > 10, "Orientation probe")
        for arm in ARMS:
            p = probe[arm]
            require(p["wheel_vs_inst_newick_exact"] and p["wheel_vs_inst_ll_abs_diff"] == 0
                    and p["wheel_vs_inst_alpha_abs_diff"] == 0 and p["n_cats"] == 4
                    and p["train_parity_abs_nats"] < rules["train_parity_max_abs_nats"], "Wheel probe")
            probes.append(p["heldout_500_guarded_vs_unguarded_ref_abs_nats"])

    def register(f, ll):
        require(f["n_cats"] == 4 and f["min_cat_rate"] > 0, "Model categories")
        errors.append(abs(f["fresh_ll"] - f[ll]))
        drifts.append(abs(f["reported_ll"] - f["fresh_ll"]))

    for d in m2["datasets"].values():
        for arm in ARMS:
            register(d["full_alignment_fits"][arm], "expm_full_ll")
        for k in CV:
            cv = d[k]
            if cv.get("identical_to_masked_zero_repeats"):
                require(cv["arms"] == d[CV[0]]["arms"] and not d["repeat_scan_step1"]["masked_cols"],
                        "Unmasked reuse")
                continue
            length = d["qc"]["retained_cols"] - (0 if k == CV[3] else d["repeat_scan_step1"]["masked_cols"])
            count = 10 if k == CV[1] else 5
            cuts = [0] + [i * length // count + int(k == CV[2]) for i in range(1, count)] + [length]
            sizes = [j - i for i, j in zip(cuts, cuts[1:])]
            require(cv["fold_sizes"] == sizes and cv["total_sites"] == length, "Fold boundaries")
            for arm in ARMS:
                result = cv["arms"][arm]
                require(result["scorable"] and len(result["folds"]) == count, "Complete folds")
                for i, f in enumerate(result["folds"]):
                    require(f["parity_pass"] and f["fold"] == i and math.isfinite(f["test_ll"])
                            and f["test_sites"] == sizes[i] == length - f["train_sites"]
                            and f["test_var_sites"] + f["test_inv_sites"] == sizes[i], "Fold identity")
                    register(f, "expm_train_ll")
                    adds.append(abs(f["test_ll"] - (f["test_var_ll"] + f["test_inv_ll"])))
    require(max(errors + probes) < rules["train_parity_max_abs_nats"]
            and max(adds) < rules["var_inv_additivity_max_abs_nats"], "Parity tolerance")
    return dict(full_fits=len(errors)-len(adds), cv_fits_excluding_copies=len(adds),
                max_stored_tree_error_nats=max(errors), max_writeback_drift_nats=max(drifts),
                max_additivity_error_nats=max(adds), synthetic_max_500_site_error_nats=max(probes),
                synthetic_single_thread_wheel_exact=True)


def comparison(cv, hi, lo):
    folds = cv["arms"]
    diffs = [a["test_ll"] - b["test_ll"] for a, b in
             zip(folds[hi]["folds"], folds[lo]["folds"], strict=True)]
    total = math.fsum(diffs)
    same(total, cv["contrasts"][hi + "_minus_" + lo]["delta_total_nats"], "CV sum", 2e-8)
    return dict(folds_nats=diffs, total_nats=total, sites=cv["total_sites"],
                delta_per_site=total / cv["total_sites"])


def predictions(d, target, rules):
    def avg(tag, arm):
        cv = d[tag]
        return math.fsum(f["test_ll"] for f in cv["arms"][arm]["folds"]) / cv["total_sites"]

    jitter = {v: abs(avg(CV[0], v) - avg(CV[2], v)) for v in ARMS}
    contrasts = {}
    for name, (i, j) in CONTRASTS.items():
        hi, lo = ARMS[i], ARMS[j]
        band = max(rules["p3_base_practical_tolerance_per_site"], jitter[hi], jitter[lo])
        k5, k10 = (comparison(d[tag], hi, lo) for tag in CV[:2])
        x, y = k5["delta_per_site"], k10["delta_per_site"]
        label = ("WIN" if min(x, y) > band else "LOSS" if max(x, y) < -band
                 else "TIE" if max(abs(x), abs(y)) <= band else "UNRESOLVED")
        contrasts[name] = {"class": label, "band": band, "k5": k5, "k10": k10}
        same(x, target[name]["k5_delta_per_site"], "K5")
        same(y, target[name]["k10_delta_per_site"], "K10")
        same(band, target[name]["band"], "Band")
        require(label == target[name]["class"], "Release class")
    baseline, original, prior = (contrasts[k] for k in CONTRASTS)
    if baseline["class"] != "WIN":
        status = "NO_BASELINE_GAIN_TO_RETAIN"
    elif original["class"] == "WIN" and all(prior[k]["delta_per_site"] >= -prior["band"] for k in ("k5", "k10")):
        status = "RETAINS"
    elif "LOSS" in (original["class"], prior["class"]):
        status = "FAILS_RETENTION"
    else:
        status = "UNRESOLVED"
    pd = d["qc"]["p_dist_quantiles"]["median"]
    require((pd < 0.01) == target["short_branch"] and status == target["retention_status"],
            "P3 eligibility and retention")
    return dict(dataset_id=d["dataset_id"], median_p_dist=pd, short=pd < 0.01,
                retained=d["qc"]["retained_cols"], masked=d["repeat_scan_step1"]["masked_cols"],
                jitter=jitter, retention=status, contrasts=contrasts)


def splits(tree, keep):
    """Extract unrooted splits from these numeric-support Newicks, pruning first."""
    # One side per edge, always excluding the same reference leaf.
    anchor = min(keep)
    stack, result = [set()], set()
    for token in re.findall(r"[()]|(?<=[(,])[^():,;]+", tree):
        if token == "(":
            stack.append(set())
        elif token == ")":
            child = stack.pop()
            stack[-1].update(child)
            if 1 < len(child) < len(keep) - 1:
                result.add(frozenset(keep - child if anchor in child else child))
        elif token in keep:
            stack[-1].add(token)
    require(stack == [keep], "Tree leaf set")
    return result


def nrf(a, b):
    return len(a ^ b) / max(1, len(a) + len(b))


def topology(d, target):
    keep = set(d["qc"]["dedup_keep_leaves"])
    require(len(keep) >= 4, "P4 eligibility")
    cv = d[CV[0]]
    noise, full, stable = {}, {}, {}
    for v in ARMS[1:]:
        full[v] = splits(d["full_alignment_fits"][v]["newick_uncollapsed"], keep)
        seq = [splits(f["newick"], keep) for f in cv["arms"][v]["folds"]]
        freq = Counter(x for tree in seq for x in tree)
        stable[v] = {x for x in freq if freq[x] >= 4}
        max_fold = max(nrf(x, y) for x, y in combinations(seq, 2))
        same(max_fold, cv["arms"][v]["fold_to_fold_nRF_dedup_max"], "Fold nRF")
        noise[v] = max(max_fold, d["within_release_noise"][v]["max_within_dedup_nRF"])
    b, c = ARMS[1:]
    cross = nrf(full[b], full[c])
    ceiling = max(noise.values())
    inc = sum(1 for x in stable[b] for y in stable[c] if x & y and x-y and y-x and keep-(x|y))
    paired = cv["contrasts"][c + "_minus_" + b]["block_stable_dedup"]
    shown = paired["incompatible_pairs_ge1_col_displayed"]
    require(shown <= inc == paired["incompatible_pairs_total"], "Stable pair count")
    qualifies = cross > ceiling and shown >= 1
    same(cross, target["primary_v111_vs_v121_dedup_nRF"], "Cross-release nRF")
    same(ceiling, target["within_noise_ceil_dedup_nRF"], "Noise ceiling")
    require(qualifies == target["qualifies"], "P4 decision")
    counts = {}
    for tag in ("uncollapsed", "collapsed095"):
        q = d["cross_release_quartets"][c + "_vs_" + b + "_" + tag]
        joint, discord = q["jointly_resolved"], q["discordant_among_jointly_resolved"]
        counts[tag] = dict(evaluated=q["n_evaluated"], joint=joint, discordant=discord,
                           coverage=joint/q["n_evaluated"], discordance=discord/joint)
        for metric in ("coverage", "discordance"):
            same(counts[tag][metric], target["quartets_" + tag + "_desc"][metric], metric)
    return dict(dataset_id=d["dataset_id"], unique_leaves=len(keep), nrf=cross,
                noise_ceiling=ceiling, incompatible=inc, displayed=shown,
                qualifies=qualifies, quartets_all_leaves=counts)


def summarise():
    spec, pre, m1, m2, ref = load_inputs()
    genomes = m1["genomes"]
    r1, r2 = spec["module1_rules"], spec["module2_rules"]
    out = dict(protocol_version="1.1.3", protocol_sha256=PROTOCOL, inputs=INPUTS,
               versions=spec["pinned_packages"], units="Fractions unless marked as counts, sites or nats",
               genome_order=[g["accession"] for g in genomes],
               audit=controls(genomes, r1), P1={}, isolation={}, P2={})
    out["audit"]["panbiota_index_contract"] = m1["panbiota_contract"]["pb_index_proteins"]["status"]
    for mode in MODES:
        key = "scansion_" + mode
        out["P1"][mode] = p1(genomes, key, r1, ref["P1"]["arms"][key])
        out["isolation"][mode] = isolation(genomes, key, ref["P1"]["plasmid_isolation_summary"][key])
        out["P2"][mode] = p2(genomes, key, r1, ref["P2"]["callers"][key])
    out["parity"] = parity_checks(pre, m2, r2)
    datasets = m2["datasets"]
    p3, p4 = [], []
    t3 = {t["dataset_id"]: t for t in ref["P3"]["per_dataset"]}
    t4 = {t["dataset_id"]: t for t in ref["P4"]["per_dataset"]}
    for row in spec["module2_blind_alignments"]:
        sid = row["id"]
        p3.append(predictions(datasets[sid], t3[sid], r2))
        p4.append(topology(datasets[sid], t4[sid]))
    short = [t for t in p3 if t["short"]]
    elig = [t for t in short if t["contrasts"]["v121_minus_v120"]["class"] == "WIN"]
    n = Counter(t["retention"] for t in elig)
    minimum = r2["p3_min_scorable_short_branch_datasets"]
    if len(elig) < minimum:
        p3_result = "NOT EVALUABLE"
    elif n["RETAINS"] >= minimum and not n["FAILS_RETENTION"] and n["RETAINS"] > n["UNRESOLVED"]:
        p3_result = "SUPPORTED"
    elif n["FAILS_RETENTION"] and n["FAILS_RETENTION"] >= n["RETAINS"]:
        p3_result = "NOT SUPPORTED"
    else:
        p3_result = "UNRESOLVED"
    out["P3"] = dict(verdict=p3_result, n_short=len(short), eligible=len(elig),
                     retains=n["RETAINS"], fails=n["FAILS_RETENTION"], unresolved=n["UNRESOLVED"],
                     all_short_vs_v120=Counter(t["contrasts"]["v111_minus_v120"]["class"] for t in short),
                     datasets=p3)
    hits = sum(t["qualifies"] for t in p4)
    p4_result = ("NOT EVALUABLE" if len(p4) < 3 else "SUPPORTED" if hits >= 2 else
                 "NOT SUPPORTED" if hits == 0 else "UNRESOLVED")
    out["P4"] = dict(verdict=p4_result, scorable=len(p4), qualifying=hits, datasets=p4)
    require(p3_result == ref["P3"]["verdict"] and p4_result == ref["P4"]["verdict"], "M2 verdicts")
    require(len(elig) == ref["P3"]["n_short_branch_with_baseline_gain"]
            and hits == ref["P4"]["n_qualifying"] and len(p4) == ref["P4"]["n_scorable"],
            "M2 eligibility")
    out["vanilla_sensitivity"] = {
        tag: comparison(datasets["Vanilla_Plastome"][tag], ARMS[2], ARMS[1]) for tag in CV
    }
    return out


# All figures use the same row order. Hue and marker shape both encode the arm.
INK, SUB, RULE = "#142f42", "#476070", "#ccd9df"
BLUE, ORANGE, GREEN, RED = "#006990", "#b94815", "#07654e", "#a33c2e"
COLOURS = (BLUE, ORANGE)
STYLE = {"font.family": "DejaVu Sans", "text.color": INK, "text.parse_math": False}


def page(n, topic, title, subtitle):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    fig = Figure(figsize=(13.6, 8.1), dpi=240, facecolor="white")
    FigureCanvasAgg(fig)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 1), ylim=(0, 1))
    ax.set_axis_off()
    label(ax, .033, .96, f"FIG. {n}    /    {topic.upper()}", 10, BLUE, True)
    label(ax, .968, .96, "OPEN GENOMICS HANDOFF     /     v1.1.3", 9, SUB, True, "right")
    label(ax, .033, .903, title, 20, INK, True)
    label(ax, .033, .852, subtitle, 11, SUB)
    line(ax, .033, .968, .817)
    return fig, ax


def label(ax, x, y, s, size=10, col=INK, bold=False, ha="left", mono=False):
    ax.text(x, y, s, va="center", ha=ha, fontsize=size, color=col,
            weight="bold" if bold else "normal", family="DejaVu Sans Mono" if mono else "DejaVu Sans")


def line(ax, left, right, y, col=RULE):
    ax.plot([left, right], [y, y], color=col, linewidth=.8, zorder=1)


def rect(ax, x, y, w, h, col):
    from matplotlib.patches import Rectangle
    ax.add_patch(Rectangle((x, y), w, h, color=col, linewidth=0, zorder=0))


def point(ax, x, y, i):
    ax.plot(x, y, marker=("o", "D")[i], markersize=(6.5, 5.5)[i], color=COLOURS[i],
            markeredgecolor="white", markeredgewidth=.7, zorder=4)


def genome_rows(ax, data, first, dy, cap=None):
    for i, name in enumerate(data["genome_order"]):
        y = first-i*dy
        if i % 2 == 0 or name == cap:
            rect(ax, .029, y-dy/2, .942, dy, "#ffefd5" if name == cap else "#f3f7f9")
        label(ax, .036, y, name, 10, INK, name == cap, mono=True)


def paired_axis(ax, rows, first, dy, left, right, xlim, ticks, nums, fmt, ref=0):
    def coord(v):
        return left + (v-xlim[0])/(xlim[1]-xlim[0])*(right-left)
    for t in ticks:
        x = coord(t)
        ax.plot([x, x], [first+.49*dy, first-9.49*dy], color=SUB if t == ref else RULE,
                linewidth=.85 if t == ref else .45, zorder=1, linestyle="--" if t == ref else "-")
        label(ax, x, first+.95*dy, f"{t:g}", 9, SUB, t == ref, "center")
    for i, tx in enumerate(nums):
        point(ax, tx-.019, first+.95*dy, i)
        label(ax, tx+.006, first+.95*dy, ("Univ.", "Ab init.")[i], 9, COLOURS[i], True, "center")
    for j, vals in enumerate(zip(*rows, strict=True)):
        y = first-j*dy
        pts = [coord(v) for v in vals]
        ax.plot(pts, [y+dy*.118, y-dy*.118], color="#839ba7", linewidth=1)
        for i, val in enumerate(vals):
            point(ax, pts[i], y+dy*(.118 if i == 0 else -.118), i)
            label(ax, nums[i], y, fmt.format(val), 9.5, COLOURS[i], False, "center", True)


def fig1(data):
    from matplotlib.colors import to_rgb
    title = "Relative plasmid F1 gaps were negative in 8 of 10 genomes per mode"
    med = [100*data["P1"][m]["P1_all_plasmids"]["median"] for m in MODES]
    fig, ax = page(1, "Module 1   •   SCANSION 1.7.0 and Pyrodigal 3.7.1", title,
                   f"Median gaps were {med[0]:.2f} pp (universal) and {med[1]:.2f} pp (ab initio). "
                   "Both tests were unresolved (two-sided p = 0.1094).")
    left, right, y0, dy = .183, .374, .662, .048
    label(ax, .033, .775, "A    Relative exact-stop F1 gap  /  percentage points", 11, INK, True)
    label(ax, .532, .775, "B    Plasmid exact-stop recall  /  % of reference CDS", 11, INK, True)
    genome_rows(ax, data, y0, dy)
    label(ax, .036, y0+.95*dy, "Assembly", 9, SUB, True)
    vals = [[100*r["D_g"] for r in data["P1"][m]["P1_all_plasmids"]["per_genome"]] for m in MODES]
    paired_axis(ax, vals, y0, dy, left, right, (-30, 5), [-30, -20, -10, 0, 5],
                (.417, .485), "{:+.2f}")
    for i, m in enumerate(MODES):
        start = .53 + i*.225
        label(ax, start+.106, .73, ("Universal", "Ab initio")[i], 10, COLOURS[i], True, "center")
        for col, (k, title) in enumerate(zip(("pooled_single_recall", "all_no_chr_recall", "full_recall"),
                                             ("Single", "All", "Full"))):
            x = start + .071*col
            label(ax, x+.035, .693, title, 9, SUB, True, "center")
            for j, r in enumerate(data["isolation"][m]["per_genome"]):
                y = y0-j*dy
                val = r[k]
                fill = tuple(1-(1-rgb)*val**.5 for rgb in to_rgb("#03415c"))
                rect(ax, x, y-.0223, .069, .0446, fill if val else "#ffe7da")
                label(ax, x+.0345, y, f"{100*val:.1f}", 10,
                      ("white" if val > .35 else INK) if val else RED, val == 0, "center", True)
    line(ax, .033, .968, .196)
    u, a = (data["isolation"][m] for m in MODES)
    label(ax, .033, .158, f"All exceeded Full in {u['all_higher']}/{u['all_n']} genomes (universal) and "
          f"{a['all_higher']}/{a['all_n']} (ab initio). Among the six multi-plasmid genomes with calls, "
          f"the counts were {u['multi_higher']}/{u['multi_n']} and {a['multi_higher']}/{a['multi_n']}.", 10.3, INK, True)
    label(ax, .033, .114, "A     Dg = (SCANSION − Pyrodigal single) on plasmids minus the same difference on the primary chromosome.", 10, SUB)
    label(ax, .033, .077, "B     Single pools counts across separate plasmid runs. All uses plasmids together. Full uses the entire assembly.", 10, SUB)
    label(ax, .033, .04, f"       Each mode returned zero calls on {u['zero']}/{u['total']} individual plasmids. "
          "The four single-plasmid assemblies also had zero calls under All.", 10, SUB)
    return fig


def fig2(data):
    arms = [data["P2"][m] for m in MODES]
    fig, ax = page(2, "Module 1   •   PARALLAX 0.21.0   /   SCANSION 1.7.0",
                   "Tiling showed a larger net gain in the shared-target group",
                   f"Median ΔR was {arms[0]['median']*100:+.2f} pp (universal, p = {arms[0]['exact_p']:.4f}) "
                   f"and {arms[1]['median']*100:+.2f} pp (ab initio, p = {arms[1]['exact_p']:.4f}). All omission medians stayed positive.")
    y0, dy = .675, .038
    label(ax, .033, .778, "A    Genome contrast ΔR  /  percentage points", 11, INK, True)
    label(ax, .554, .778, "B    Post hoc omission of each genome  /  exact p", 11, INK, True)
    cap, = [r["accession"] for r in arms[0]["per_genome"] if r["tiled_cap"]]
    genome_rows(ax, data, y0, dy, cap)
    label(ax, .036, y0+.95*dy, "Assembly", 9, SUB, True)
    paired_axis(ax, [[r["delta_R_g"]*100 for r in a["per_genome"]] for a in arms],
                y0, dy, .187, .38, (-20, 80), [-20, 0, 20, 40, 60, 80], (.435, .503), "{:+.2f}")
    paired_axis(ax, [[r["exact_p"] for r in a["leave_one_out_post_hoc"]] for a in arms],
                y0, dy, .568, .787, (0, .08), [0, .02, .04, .05, .06, .08], (.846, .93), "{:.5f}", .05)
    label(ax, .035, .282, "ΔR = (tiled only − whole only) / missed loci in the risk group minus that rate elsewhere. The highlighted genome had 7 tiled queries at cap.", 9.6, SUB)
    line(ax, .033, .968, .255)
    label(ax, .035, .223, "C    Pooled paired recovery counts", 11, INK, True)
    label(ax, .035, .174, "Risk = shared best target on a replicon.", 9.7, SUB)
    label(ax, .035, .138, "Each cell counts missed reference loci.", 9.7, SUB)
    label(ax, .035, .102, "Pooled tables are descriptive.", 9.7, SUB)
    label(ax, .035, .066, "Universal p exceeded 0.05 in 8/10 omissions.", 9.7, SUB)
    xs = [.414, .529, .617, .701, .795, .875, .944]
    for x, title in zip(xs, ("Mode", "Group", "Both", "Tiled only", "Whole only", "Neither", "Total")):
        label(ax, x, .22, title, 9.5, SUB, True, "center")
    for idx, arm in enumerate(arms):
        for j, (k, name) in enumerate((("censor_risk", "Risk"), ("non_censored", "Other"))):
            y = .177-(2*idx+j)*.041
            p = arm["pooled_descriptive"][k]
            if j == 0:
                rect(ax, .361, y-.02, .611, .04, "#eff5f7")
            label(ax, xs[0], y, ("Universal", "Ab initio")[idx], 10, COLOURS[idx], True, "center")
            label(ax, xs[1], y, name, 10, INK, False, "center")
            for x, key in zip(xs[2:], ("both", "tiled_only", "whole_only", "neither", "n_missed")):
                label(ax, x, y, str(p[key]), 10, INK, key == "tiled_only", "center", True)
    return fig


def fig3(data):
    fig, ax = page(3, "Module 2   •   Historical CLADON releases",
                   "Only two alignments met the short-branch criterion",
                   "Pinned comparisons of 1.2.0, 1.2.1 and 1.11.0. Upstream 1.17.0 was outside this benchmark. Retention required at least three eligible alignments.")
    label(ax, .033, .779, "A    Held-out log-likelihood difference  /  nats per 1,000 sites", 11, INK, True)
    label(ax, .966, .779, "Positive values favor the first release", 10, SUB, False, "right")
    colors = {"WIN": ("#d6eee9", GREEN), "LOSS": ("#fae0d5", RED), "TIE": ("#edf1f5", SUB),
              "UNRESOLVED": ("#fff0cf", "#795113")}
    names = ("Orchid ycf1", "Vanilla plastome", "Gentianinae plastid", "Chloroplast47",
             "Rickettsia core genome", "Halymeniaceae cpDNA", "Bromeliaceae plastome")
    for i, (name, row) in enumerate(zip(names, data["P3"]["datasets"], strict=True)):
        y = .641-.046*i
        if i % 2 == 0:
            rect(ax, .029, y-.022, .308, .044, "#f1f5f8")
        label(ax, .035, y, name, 10, INK, row["short"])
        label(ax, .326, y, f"{row['median_p_dist']:.5f}", 9.6, BLUE if row["short"] else SUB,
              row["short"], "right", True)
        for col, (k, (ii, jj)) in enumerate(CONTRASTS.items()):
            val = row["contrasts"][k]
            x0 = .346+.212*col
            if i == 0:
                label(ax, x0+.1, .727, ARMS[ii]+" − "+ARMS[jj], 10.5, INK, True, "center")
            bg, fg = colors[val["class"]]
            rect(ax, x0, y-.0215, .2, .043, bg)
            for shift, key in zip((.05, .15), ("k5", "k10")):
                if i == 0:
                    label(ax, x0+shift, .687, key.upper(), 9.5, SUB, True, "center")
                label(ax, x0+shift, y, f"{val[key]['delta_per_site']*1000:+.3f}", 10, fg, True, "center", True)
    label(ax, .035, .689, "Alignment", 9.5, SUB, True)
    label(ax, .326, .689, "Median p", 9.5, SUB, True, "right")
    label(ax, .035, .315, "Bold names have median p-distance < 0.01. Joint K5/K10 classification", 9.6, SUB)
    for col, key in enumerate(colors):
        x = .561+(.102*col)
        bg, fg = colors[key]
        rect(ax, x, .296, .1, .037, bg)
        label(ax, x+.05, .314, key.title(), 9.2, fg, True, "center")
    line(ax, .033, .968, .269)
    label(ax, .033, .235, "B    Vanilla plastome  /  1.11.0 − 1.2.1 by held-out block, in nats", 11, INK, True)
    label(ax, .954, .235, "Total", 10, SUB, True, "right")
    for i, (key, caption) in enumerate(zip((CV[0], CV[1], CV[3]), ("Masked K5", "Masked K10", "Unmasked K5"))):
        t = data["vanilla_sensitivity"][key]
        y = .187-.049*i
        label(ax, .034, y, caption, 9.8, INK, True)
        w = .686 / len(t["folds_nats"])
        for j, val in enumerate(t["folds_nats"]):
            x = .157 + j*w
            box, fg = ("#dcedf4", BLUE) if val > 0 else ("#fbe4d9", RED)
            rect(ax, x, y-.022, w-.002, .044, box)
            label(ax, x+w/2-.001, y, f"{val:+,.1f}", 9.1, fg, j == len(t["folds_nats"])-1, "center", True)
        label(ax, .956, y, f"{t['total_nats']:+,.1f}", 10.3, INK, True, "right", True)
    label(ax, .034, .031, "Blocks run left to right in alignment order. Masked K5 and K10 terminal blocks overlap. Unmasked blocks cover a different set of sites.", 9.6, SUB)
    return fig


def render(data):
    import matplotlib as mpl
    mpl.use("Agg")
    outputs = {SUMMARY: (json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()}
    with mpl.rc_context(rc={**mpl.rcParamsDefault, **STYLE, "backend": "Agg"}):
        for name, draw in (("fig1_m1_plasmid_handoff", fig1), ("fig2_m1_p2_parallax_tiling", fig2),
                           ("fig3_m2_cladon_historical", fig3)):
            buf = io.BytesIO()
            fig = draw(data)
            fig.savefig(buf, format="png", metadata={"Software": None})
            outputs["figures/" + name + ".png"] = buf.getvalue()
            fig.clear()
    return outputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--audit-only", action="store_true", help="check frozen results without rendering")
    mode.add_argument("--check", action="store_true", help="compare regenerated bytes with existing outputs")
    args = parser.parse_args()
    data = summarise()
    print("Verified five frozen inputs and P1–P4 verdicts.")
    if args.audit_only:
        return
    with tempfile.TemporaryDirectory() as config:
        os.environ["MPLCONFIGDIR"] = config
        outputs = render(data)
    for name, blob in outputs.items():
        path = ROOT / name
        if args.check:
            require(path.read_bytes() == blob, f"Output differs: {name}")
        else:
            path.parent.mkdir(exist_ok=True)
            path.write_bytes(blob)
        print(hashlib.sha256(blob).hexdigest(), name)


if __name__ == "__main__":
    main()
