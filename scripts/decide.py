"""Executable Adjudication Engine (v1.1.3): Deterministic P1-P4 Verdicts from Module 1 & Module 2 JSON Outputs.

Zero external dependencies (Python standard library only). Reads saved Module 1 and Module 2 JSON files
and emits deterministic SUPPORTED / NOT SUPPORTED / UNRESOLVED / NOT EVALUABLE verdicts using full float64
precision, cluster-aware genome-level P2 inference, strict missing-jitter UNSCORABLE handling in P3,
baseline v1.2.1-gain verification for P3 retention, pair-specific eligibility for all-short v1.11.0-v1.2.0
tallies, and >=4 unique-leaf eligibility gating in P4.
Frozen and SHA-256 hashed locally BEFORE unblinding per PROTOCOL_v1.1.3.md.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import statistics
from pathlib import Path
from typing import Any, Dict, List, Optional


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def exact_binom_two_sided(k: int, n: int) -> Optional[float]:
    """Exact two-sided binomial / sign / McNemar p-value for H0: p = 0.5."""
    if n <= 0:
        return None
    m = min(k, n - k)
    tail = sum(math.comb(n, i) for i in range(0, m + 1))
    return min(1.0, (2.0 * tail) / (2**n))


def adjudicate_p1(m1: Dict[str, Any], min_n_ref: int = 20, min_eligible_genomes: int = 6) -> Dict[str, Any]:
    """P1_all_plasmids, P1a_small_plasmid (<200kb), P1b_plasmid_dgc_ge3 (|dGC|>=3pp), full float64 precision."""
    genomes = m1.get("genomes", [])
    is_dryrun = str(m1.get("mode", "")).startswith("dryrun")
    out: Dict[str, Any] = {
        "is_dryrun_rehearsal_only": is_dryrun,
        "rule": {
            "metric": "D_g = (F1_scansion(stratum) - F1_pyrodigal_single(stratum)) - (F1_scansion(primary_chr) - F1_pyrodigal_single(primary_chr))",
            "precision_rule": "full_float64_before_display_rounding",
            "primary_score_mode": "exact_stop_neutral_excluded",
            "min_n_ref_cds": min_n_ref,
            "min_eligible_genomes_for_verdict": min_eligible_genomes,
            "supported_rule": "n_eligible >= 6 AND median(D_g) < 0 AND n_neg > n_pos AND exact_two_sided_sign_p < 0.05",
        },
        "arms": {},
        "plasmid_isolation_summary": {},
    }

    for sc_mode in ("scansion_ab-initio", "scansion_universal"):
        mode_res: Dict[str, Any] = {}
        for sub_id, stratum in (
            ("P1_all_plasmids", "plasmid_all"),
            ("P1a_small_plasmid", "small_plasmid"),
            ("P1b_plasmid_dgc_ge3", "plasmid_dgc_ge3"),
        ):
            rows: List[Dict[str, Any]] = []
            raw_vals: List[float] = []
            for g in genomes:
                if g.get("status") != "ok":
                    continue
                acc = g["accession"]
                c_sc = g["callers"][sc_mode]["strata"]
                c_pr = g["callers"]["pyrodigal_single"]["strata"]
                c_pm = g["callers"]["pyrodigal_meta"]["strata"]
                st_sc, ch_sc = c_sc.get(stratum), c_sc.get("primary_chr")
                st_pr, ch_pr = c_pr.get(stratum), c_pr.get("primary_chr")
                st_pm, ch_pm = c_pm.get(stratum), c_pm.get("primary_chr")
                if not (st_sc and ch_sc and st_pr and ch_pr):
                    continue
                if st_sc["n_ref"] < min_n_ref or ch_sc["n_ref"] < min_n_ref:
                    continue
                d_single = float(
                    (st_sc["exact_stop"]["f1"] - st_pr["exact_stop"]["f1"])
                    - (ch_sc["exact_stop"]["f1"] - ch_pr["exact_stop"]["f1"])
                )
                d_single_raw = float(
                    (st_sc["exact_stop_raw_sensitivity"]["f1"] - st_pr["exact_stop_raw_sensitivity"]["f1"])
                    - (ch_sc["exact_stop_raw_sensitivity"]["f1"] - ch_pr["exact_stop_raw_sensitivity"]["f1"])
                )
                d_meta = None
                if st_pm and ch_pm:
                    d_meta = float(
                        (st_sc["exact_stop"]["f1"] - st_pm["exact_stop"]["f1"])
                        - (ch_sc["exact_stop"]["f1"] - ch_pm["exact_stop"]["f1"])
                    )
                raw_vals.append(d_single)
                rows.append({
                    "accession": acc,
                    "n_ref_stratum": st_sc["n_ref"],
                    "f1_scansion_stratum": float(st_sc["exact_stop"]["f1"]),
                    "f1_pyrodigal_single_stratum": float(st_pr["exact_stop"]["f1"]),
                    "f1_scansion_chr": float(ch_sc["exact_stop"]["f1"]),
                    "f1_pyrodigal_single_chr": float(ch_pr["exact_stop"]["f1"]),
                    "D_g_vs_single": d_single,
                    "D_g_vs_single_raw_sensitivity": d_single_raw,
                    "D_g_vs_meta_sensitivity": d_meta,
                })

            n_el = len(raw_vals)
            n_neg = sum(1 for v in raw_vals if v < 0.0)
            n_pos = sum(1 for v in raw_vals if v > 0.0)
            n_tie = sum(1 for v in raw_vals if v == 0.0)
            p_sign = exact_binom_two_sided(n_neg, n_neg + n_pos)
            med = float(statistics.median(raw_vals)) if raw_vals else None
            rng = [float(min(raw_vals)), float(max(raw_vals))] if raw_vals else None

            if sub_id == "P1b_plasmid_dgc_ge3":
                verdict = "DESCRIPTIVE_ONLY"
                reason = f"structurally_descriptive_only (cohort max metadata-eligible <= 5 < {min_eligible_genomes}; observed n_eligible={n_el})"
            elif is_dryrun:
                verdict = "NOT EVALUABLE"
                reason = f"dryrun_rehearsal_only (n_eligible={n_el})"
            elif n_el < min_eligible_genomes:
                verdict = "NOT EVALUABLE"
                reason = f"n_eligible={n_el} < {min_eligible_genomes}"
            elif med is not None and med < 0.0 and n_neg > n_pos and p_sign is not None and p_sign < 0.05:
                verdict = "SUPPORTED"
                reason = f"median D_g={med:+.6f}, {n_neg}/{n_el} negative, exact sign p={p_sign:.4g}"
            elif med is not None and (med >= 0.0 or n_pos >= n_neg):
                verdict = "NOT SUPPORTED"
                reason = f"median D_g={med:+.6f}, {n_neg}/{n_el} negative, exact sign p={p_sign}"
            else:
                verdict = "UNRESOLVED"
                reason = f"median D_g={med:+.6f}, {n_neg}/{n_el} negative, exact sign p={p_sign:.4g} >= 0.05"

            mode_res[sub_id] = {
                "verdict": verdict,
                "reason": reason,
                "n_eligible": n_el,
                "n_negative": n_neg,
                "n_positive": n_pos,
                "n_ties": n_tie,
                "median_D_g": med,
                "range_D_g": rng,
                "exact_two_sided_sign_p": float(p_sign) if p_sign is not None else None,
                "per_genome": rows,
            }
        out["arms"][sc_mode] = mode_res

        # Summarize 3-input plasmid isolation arm
        n_pl_total, n_zero = 0, 0
        non_zero_single_rec, non_zero_joint_rec = [], []
        allpl_vs_joint = []
        for g in genomes:
            if g.get("status") != "ok":
                continue
            pi = (g.get("plasmid_isolation") or {}).get("modes", {}).get(sc_mode)
            if not pi:
                continue
            for pc, pd in pi.get("per_plasmid", {}).items():
                n_pl_total += 1
                is_zero = bool(pd.get("zero_predicted_calls", pd.get("stage0_zero_calls", False)))
                if is_zero:
                    n_zero += 1
                elif pd["single_plasmid"] and pd["full_assembly"]:
                    non_zero_single_rec.append(float(pd["single_plasmid"]["exact_stop"]["recall"]))
                    non_zero_joint_rec.append(float(pd["full_assembly"]["exact_stop"]["recall"]))
            ap = pi.get("all_plasmids_no_chr", {})
            joint_all = g["callers"][sc_mode]["strata"].get("plasmid_all")
            if ap.get("plasmid_all") and joint_all:
                allpl_vs_joint.append({
                    "accession": g["accession"],
                    "same_as_single": ap.get("same_as_single_plasmid"),
                    "all_plasmids_no_chr_recall": float(ap["plasmid_all"]["exact_stop"]["recall"]),
                    "full_assembly_recall": float(joint_all["exact_stop"]["recall"]),
                })
        out["plasmid_isolation_summary"][sc_mode] = {
            "n_plasmids_total": n_pl_total,
            "n_single_plasmid_zero_predicted_calls": n_zero,
            "n_nonzero_plasmids": len(non_zero_single_rec),
            "mean_nonzero_single_recall": float(statistics.mean(non_zero_single_rec)) if non_zero_single_rec else None,
            "mean_nonzero_joint_recall": float(statistics.mean(non_zero_joint_rec)) if non_zero_joint_rec else None,
            "all_plasmids_no_chr_vs_full_assembly": allpl_vs_joint,
        }
    return out


def adjudicate_p2(m1: Dict[str, Any], min_eligible_genomes: int = 6) -> Dict[str, Any]:
    """P2: Cluster-aware genome-level paired between-stratum contrast Delta_R_g = rate_cr(g) - rate_nc(g).

    Genomes are independent experimental units (eliminating within-replicon/shared-target locus correlation
    and avoiding the 'difference in significance' fallacy). Pooled locus 2x2 counts and pooled McNemar p-values
    are retained strictly as descriptive summaries.
    """
    genomes = m1.get("genomes", [])
    is_dryrun = str(m1.get("mode", "")).startswith("dryrun")
    out: Dict[str, Any] = {
        "is_dryrun_rehearsal_only": is_dryrun,
        "rule": {
            "primary_confirmatory_test": "exact two-sided sign test across independent genomes on Delta_R_g = ((tiled_only_cr - whole_only_cr)/n_cr) - ((tiled_only_nc - whole_only_nc)/n_nc)",
            "eligibility": "genome status == ok AND n_missed_censor_risk >= 1 AND n_missed_non_censored >= 1",
            "min_eligible_genomes": min_eligible_genomes,
            "supported_rule": "n_eligible >= 6 AND median(Delta_R_g) > 0 AND n_pos > n_neg AND exact_two_sided_sign_p < 0.05",
            "pooled_locus_mcnemar_role": "descriptive_only_loci_clustered_by_target_and_replicon",
        },
        "callers": {},
    }

    strata_keys = [
        "all",
        "censor_risk",
        "non_censored",
        "accessory_plasmid",
        "accessory_censor_risk",
        "accessory_non_censored",
        "chromosome_censor_risk",
        "chromosome_non_censored",
    ]
    for cname in ("scansion_universal", "scansion_ab-initio"):
        agg: Dict[str, Dict[str, int]] = {
            k: {"n_missed": 0, "both": 0, "tiled_only": 0, "whole_only": 0, "neither": 0, "whole_total": 0, "tiled_total": 0}
            for k in strata_keys
        }
        per_genome_rows: List[Dict[str, Any]] = []
        delta_vals: List[float] = []

        for g in genomes:
            if g.get("status") != "ok":
                continue
            tb = ((g.get("propagation") or {}).get("tblastn_translated_recovery") or {}).get("callers", {}).get(cname)
            if not tb:
                continue
            for k in strata_keys:
                if k in tb:
                    for field in agg[k]:
                        agg[k][field] += int(tb[k].get(field, 0))
            cr_g = tb.get("censor_risk", {})
            nc_g = tb.get("non_censored", {})
            n_cr = int(cr_g.get("n_missed", 0))
            n_nc = int(nc_g.get("n_missed", 0))
            if n_cr >= 1 and n_nc >= 1:
                r_cr = (int(cr_g["tiled_only"]) - int(cr_g["whole_only"])) / float(n_cr)
                r_nc = (int(nc_g["tiled_only"]) - int(nc_g["whole_only"])) / float(n_nc)
                d_rg = r_cr - r_nc
                delta_vals.append(d_rg)
                per_genome_rows.append({
                    "accession": g["accession"],
                    "n_missed_cr": n_cr,
                    "cr_tiled_vs_whole": [int(cr_g["tiled_only"]), int(cr_g["whole_only"])],
                    "rate_cr": r_cr,
                    "n_missed_nc": n_nc,
                    "nc_tiled_vs_whole": [int(nc_g["tiled_only"]), int(nc_g["whole_only"])],
                    "rate_nc": r_nc,
                    "delta_R_g": d_rg,
                })

        n_el = len(delta_vals)
        n_pos = sum(1 for v in delta_vals if v > 0.0)
        n_neg = sum(1 for v in delta_vals if v < 0.0)
        n_tie = sum(1 for v in delta_vals if v == 0.0)
        p_genome_sign = exact_binom_two_sided(n_pos, n_pos + n_neg)
        med_dr = float(statistics.median(delta_vals)) if delta_vals else None

        # Descriptive pooled locus stats
        cr = agg["censor_risk"]
        nc = agg["non_censored"]
        p_cr_desc = exact_binom_two_sided(cr["tiled_only"], cr["tiled_only"] + cr["whole_only"])
        p_nc_desc = exact_binom_two_sided(nc["tiled_only"], nc["tiled_only"] + nc["whole_only"])
        rate_cr_pool = (cr["tiled_only"] - cr["whole_only"]) / cr["n_missed"] if cr["n_missed"] > 0 else 0.0
        rate_nc_pool = (nc["tiled_only"] - nc["whole_only"]) / nc["n_missed"] if nc["n_missed"] > 0 else 0.0

        if is_dryrun:
            verdict = "NOT EVALUABLE"
            reason = f"dryrun_rehearsal_only (n_eligible_genomes={n_el}, median_delta_R_g={med_dr})"
        elif n_el < min_eligible_genomes:
            verdict = "NOT EVALUABLE"
            reason = f"n_eligible_genomes={n_el} < {min_eligible_genomes}"
        elif med_dr is not None and med_dr > 0.0 and n_pos > n_neg and p_genome_sign is not None and p_genome_sign < 0.05:
            verdict = "SUPPORTED"
            reason = f"cluster-aware genome median Delta_R_g={med_dr:+.4f}, {n_pos}/{n_el} positive, exact sign p={p_genome_sign:.4g}"
        elif med_dr is not None and (med_dr <= 0.0 or n_neg >= n_pos):
            verdict = "NOT SUPPORTED"
            reason = f"cluster-aware genome median Delta_R_g={med_dr:+.4f}, {n_pos}/{n_el} positive, exact sign p={p_genome_sign}"
        else:
            verdict = "UNRESOLVED"
            reason = f"cluster-aware genome median Delta_R_g={med_dr:+.4f}, {n_pos}/{n_el} positive, exact sign p={p_genome_sign:.4g} >= 0.05"

        out["callers"][cname] = {
            "verdict": verdict,
            "reason": reason,
            "cluster_aware_genome_inference": {
                "n_eligible_genomes": n_el,
                "n_positive": n_pos,
                "n_negative": n_neg,
                "n_ties": n_tie,
                "median_delta_R_g": med_dr,
                "exact_two_sided_sign_p": float(p_genome_sign) if p_genome_sign is not None else None,
                "per_genome": per_genome_rows,
            },
            "descriptive_pooled_loci_only": {
                "censor_risk_mcnemar_p_descriptive": float(p_cr_desc) if p_cr_desc is not None else None,
                "non_censored_mcnemar_p_descriptive": float(p_nc_desc) if p_nc_desc is not None else None,
                "censor_risk_pooled_net_gain_rate": rate_cr_pool,
                "non_censored_pooled_net_gain_rate": rate_nc_pool,
                "pooled_2x2_tables": agg,
            },
        }
    return out


def adjudicate_p3(m2: Dict[str, Any], base_tol: float = 1e-4, min_short_datasets: int = 3) -> Dict[str, Any]:
    """P3: CLADON v1.11.0 retains v1.2.1 predictive gain over v1.2.0 on short-branch alignments.

    - Missing shifted-boundary jitter for either arm marks that contrast UNSCORABLE (never substitutes 0.0).
    - Retention explicitly requires the baseline v1.2.1 - v1.2.0 gain itself to be a WIN beyond band (otherwise
      classified separately as NO_BASELINE_GAIN_TO_RETAIN, while still reporting v1.11.0 - v1.2.0).
    """
    datasets = m2.get("datasets", {})
    is_dryrun = str(m2.get("mode", "")).startswith("dryrun")
    per_ds: List[Dict[str, Any]] = []

    def classify_contrast(d5: float, d10: float, band: float) -> str:
        if d5 > band and d10 > band:
            return "WIN"
        if d5 < -band and d10 < -band:
            return "LOSS"
        if abs(d5) <= band and abs(d10) <= band:
            return "TIE"
        return "UNRESOLVED"

    for ds_id, ds in datasets.items():
        if ds.get("status") != "ok":
            per_ds.append({"dataset_id": ds_id, "status": ds.get("status", "unscorable"), "short_branch": False})
            continue
        is_short = bool(ds["qc"]["short_branch_regime"])
        jit = ds.get("k5_boundary_shift1_heldout_jitter_per_site", {})
        c5 = ds["cv_k5_masked_primary"]["contrasts"]
        c10 = ds["cv_k10_masked_sensitivity"]["contrasts"]

        def eval_pair(a: str, b: str) -> Dict[str, Any]:
            key = f"{a}_minus_{b}"
            x5, x10 = c5.get(key, {}), c10.get(key, {})
            if not (x5.get("scorable") and x10.get("scorable")):
                return {"scorable": False, "class": "UNSCORABLE", "reason": "cv_fold_unscorable"}
            ja = jit.get(a)
            jb = jit.get(b)
            if ja is None or jb is None or not (math.isfinite(float(ja)) and math.isfinite(float(jb))):
                return {"scorable": False, "class": "UNSCORABLE", "reason": "missing_shift1_jitter_calibration"}
            band = max(base_tol, float(ja), float(jb))
            d5 = float(x5["delta_ll_per_site"])
            d10 = float(x10["delta_ll_per_site"])
            return {
                "scorable": True,
                "band": band,
                "k5_delta_per_site": d5,
                "k10_delta_per_site": d10,
                "k5_delta_total": float(x5["delta_total_nats"]),
                "k10_delta_total": float(x10["delta_total_nats"]),
                "class": classify_contrast(d5, d10, band),
            }

        c_11_vs_20 = eval_pair("1.11.0", "1.2.0")
        c_11_vs_21 = eval_pair("1.11.0", "1.2.1")
        c_21_vs_20 = eval_pair("1.2.1", "1.2.0")

        if not (c_11_vs_20["scorable"] and c_11_vs_21["scorable"] and c_21_vs_20["scorable"]):
            retains = "UNSCORABLE"
        elif c_21_vs_20["class"] != "WIN":
            retains = "NO_BASELINE_GAIN_TO_RETAIN"
        else:
            b_ret = float(c_11_vs_21["band"])
            ok_imp = c_11_vs_20["class"] == "WIN"
            ok_ret = (c_11_vs_21["k5_delta_per_site"] >= -b_ret) and (c_11_vs_21["k10_delta_per_site"] >= -b_ret)
            if ok_imp and ok_ret:
                retains = "RETAINS"
            elif c_11_vs_20["class"] == "LOSS" or c_11_vs_21["class"] == "LOSS":
                retains = "FAILS_RETENTION"
            else:
                retains = "UNRESOLVED"

        per_ds.append({
            "dataset_id": ds_id,
            "status": "ok",
            "short_branch": is_short,
            "median_p_dist": ds["qc"]["p_dist_quantiles"]["median"],
            "k5_shift1_jitter": jit,
            "v111_minus_v120": c_11_vs_20,
            "v111_minus_v121": c_11_vs_21,
            "v121_minus_v120": c_21_vs_20,
            "retention_status": retains,
        })

    short_scorable = [
        r for r in per_ds if r.get("status") == "ok" and r.get("short_branch") and r.get("retention_status") != "UNSCORABLE"
    ]
    short_with_baseline_gain = [r for r in short_scorable if r["retention_status"] != "NO_BASELINE_GAIN_TO_RETAIN"]
    n_short = len(short_with_baseline_gain)
    n_no_base = sum(1 for r in short_scorable if r["retention_status"] == "NO_BASELINE_GAIN_TO_RETAIN")
    n_ret = sum(1 for r in short_with_baseline_gain if r["retention_status"] == "RETAINS")
    n_fail = sum(1 for r in short_with_baseline_gain if r["retention_status"] == "FAILS_RETENTION")
    n_unres = sum(1 for r in short_with_baseline_gain if r["retention_status"] == "UNRESOLVED")
    # Pair-specific eligibility for the unconditional v1.11.0 - v1.2.0 short-branch tally (independent of v1.2.1 scorability)
    short_scorable_11_vs_20 = [
        r for r in per_ds if r.get("status") == "ok" and r.get("short_branch") and r["v111_minus_v120"].get("scorable")
    ]
    n_wins_20 = sum(1 for r in short_scorable_11_vs_20 if r["v111_minus_v120"]["class"] == "WIN")
    n_loss_20 = sum(1 for r in short_scorable_11_vs_20 if r["v111_minus_v120"]["class"] == "LOSS")
    p_sign_20 = exact_binom_two_sided(n_wins_20, n_wins_20 + n_loss_20)

    if is_dryrun:
        verdict = "NOT EVALUABLE"
        reason = f"dryrun_rehearsal_only (scorable short-branch with baseline gain={n_short})"
    elif n_short < min_short_datasets:
        verdict = "NOT EVALUABLE"
        reason = f"short-branch datasets with baseline v1.2.1 gain={n_short} < {min_short_datasets} (no_baseline_gain={n_no_base})"
    elif n_ret >= min_short_datasets and n_fail == 0 and n_ret > n_unres:
        verdict = "SUPPORTED"
        reason = f"{n_ret}/{n_short} retaining (0 fails, {n_unres} unresolved; v1.11-v1.2.0 wins/losses={n_wins_20}/{n_loss_20}, p={p_sign_20})"
    elif n_fail >= n_ret and n_fail > 0:
        verdict = "NOT SUPPORTED"
        reason = f"{n_fail}/{n_short} fail retention vs {n_ret} retaining"
    else:
        verdict = "UNRESOLVED"
        reason = f"retain={n_ret}, fail={n_fail}, unresolved={n_unres} out of {n_short} short-branch datasets with baseline gain"

    return {
        "verdict": verdict,
        "reason": reason,
        "is_dryrun_rehearsal_only": is_dryrun,
        "rule": {
            "base_practical_tol_per_site": base_tol,
            "band_definition": "max(1e-4, k5_shift1_jitter[arm_a], k5_shift1_jitter[arm_b]); missing jitter -> UNSCORABLE",
            "retains_definition": "v1.2.1-v1.2.0 == WIN AND BOTH K=5 and K=10 satisfy (v1.11.0-v1.2.0 > band) AND (v1.11.0-v1.2.1 >= -band)",
            "v111_vs_v120_eligibility": "pair-specific (short-branch datasets where 1.11.0 vs 1.2.0 is scorable, independent of 1.2.1)",
            "min_scorable_short_branch_datasets_with_baseline_gain": min_short_datasets,
        },
        "n_short_branch_with_baseline_gain": n_short,
        "n_short_branch_no_baseline_gain": n_no_base,
        "n_retains": n_ret,
        "n_fails_retention": n_fail,
        "n_unresolved": n_unres,
        "n_short_branch_v111_vs_v120_scorable": len(short_scorable_11_vs_20),
        "v111_minus_v120_wins_losses_all_short": [n_wins_20, n_loss_20],
        "v111_minus_v120_exact_sign_p": float(p_sign_20) if p_sign_20 is not None else None,
        "per_dataset": per_ds,
    }


def adjudicate_p4(m2: Dict[str, Any], min_scorable: int = 3) -> Dict[str, Any]:
    """P4: Primary contrast v1.11.0 vs v1.2.1 pruned-dedup nRF > within-release ceiling AND >=1 col-displayed incompatible 4/5 stable pair.

    Requires len(dedup_keep_leaves) >= 4 for eligibility (prevents degenerate nRF=0 from entering denominator).
    """
    datasets = m2.get("datasets", {})
    is_dryrun = str(m2.get("mode", "")).startswith("dryrun")
    rows: List[Dict[str, Any]] = []
    for ds_id, ds in datasets.items():
        if ds.get("status") != "ok":
            rows.append({"dataset_id": ds_id, "status": ds.get("status", "unscorable")})
            continue
        n_unique_leaves = len(ds["qc"].get("dedup_keep_leaves", []))
        if n_unique_leaves < 4:
            rows.append({"dataset_id": ds_id, "status": "unscorable_lt4_unique_leaves", "n_unique_seq_leaves": n_unique_leaves})
            continue
        wn = ds["within_release_noise"]
        cv5 = ds["cv_k5_masked_primary"]
        if not (cv5["arms"]["1.11.0"]["scorable"] and cv5["arms"]["1.2.1"]["scorable"]):
            rows.append({"dataset_id": ds_id, "status": "unscorable_cv5"})
            continue

        noise_111 = max(
            float(wn["1.11.0"]["max_within_dedup_nRF"]),
            float(cv5["arms"]["1.11.0"]["fold_to_fold_nRF_dedup_max"]),
        )
        noise_121 = max(
            float(wn["1.2.1"]["max_within_dedup_nRF"]),
            float(cv5["arms"]["1.2.1"]["fold_to_fold_nRF_dedup_max"]),
        )
        noise_ceil = max(noise_111, noise_121)
        cross_dedup_nrf = float(ds["cross_release_nRF"]["1.11.0_vs_1.2.1_uncollapsed_dedup"]["nRF"])
        bs_dedup = cv5["contrasts"]["1.11.0_minus_1.2.1"]["block_stable_dedup"]
        incomp_disp = int(bs_dedup["incompatible_pairs_ge1_col_displayed"])
        qualifies = bool((cross_dedup_nrf > noise_ceil) and (incomp_disp >= 1))

        q_uncol = ds["cross_release_quartets"]["1.11.0_vs_1.2.1_uncollapsed"]
        q_col95 = ds["cross_release_quartets"]["1.11.0_vs_1.2.1_collapsed095"]
        rows.append({
            "dataset_id": ds_id,
            "status": "ok",
            "n_unique_seq_leaves": n_unique_leaves,
            "primary_v111_vs_v121_dedup_nRF": cross_dedup_nrf,
            "within_noise_ceil_dedup_nRF": noise_ceil,
            "within_111_dedup_ceil": noise_111,
            "within_121_dedup_ceil": noise_121,
            "incomp_4of5_stable_pairs_dedup_col_displayed": incomp_disp,
            "v111_incomp_displayed_splits": int(bs_dedup["a_incompatible_splits_col_displayed"]),
            "v121_incomp_displayed_splits": int(bs_dedup["b_incompatible_splits_col_displayed"]),
            "qualifies": qualifies,
            "quartets_uncollapsed_desc": {
                "coverage": float(q_uncol["resolved_coverage"]),
                "discordance": float(q_uncol["quartet_discordance"]) if q_uncol["quartet_discordance"] is not None else None,
            },
            "quartets_collapsed095_desc": {
                "coverage": float(q_col95["resolved_coverage"]),
                "discordance": float(q_col95["quartet_discordance"]) if q_col95["quartet_discordance"] is not None else None,
            },
        })

    ok_rows = [r for r in rows if r.get("status") == "ok"]
    n_ok = len(ok_rows)
    n_qual = sum(1 for r in ok_rows if r["qualifies"])
    if is_dryrun:
        verdict = "NOT EVALUABLE"
        reason = f"dryrun_rehearsal_only (scorable={n_ok}, qualifying={n_qual})"
    elif n_ok < min_scorable:
        verdict = "NOT EVALUABLE"
        reason = f"scorable datasets (unique_leaves>=4)={n_ok} < {min_scorable}"
    elif n_qual >= 2:
        verdict = "SUPPORTED"
        reason = f"{n_qual}/{n_ok} datasets exceed dedup within-release noise ceiling AND show >=1 parsimony-informative column-displayed incompatible 4/5 stable split pair"
    elif n_qual == 0:
        verdict = "NOT SUPPORTED"
        reason = f"0/{n_ok} datasets qualify on primary contrast v1.11.0 vs v1.2.1"
    else:
        verdict = "UNRESOLVED"
        reason = f"only 1/{n_ok} dataset qualifies (threshold >= 2)"

    return {
        "verdict": verdict,
        "reason": reason,
        "is_dryrun_rehearsal_only": is_dryrun,
        "rule": {
            "primary_contrast": "v1.11.0 vs v1.2.1 on pruned deduplicated leaves (collapse_polytomies=False, n_unique_leaves >= 4)",
            "column_evidence_universe": "active_repeat_masked_cv_columns_with_repeated_acgt_state_per_side_and_disjoint_bases",
            "noise_ceiling": "max(within_perturbation_dedup_nRF, K5_fold_to_fold_dedup_nRF) across both arms",
            "dataset_qualifies": "cross_dedup_nRF > noise_ceiling AND incompatible_4of5_stable_pairs_ge1_col_displayed >= 1",
            "cohort_supported": "n_scorable >= 3 AND n_qualifying >= 2",
        },
        "n_scorable": n_ok,
        "n_qualifying": n_qual,
        "per_dataset": rows,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description="Compute deterministic P1-P4 benchmark verdicts (v1.1.3).")
    ap.add_argument("--m1-json", type=Path, required=True)
    ap.add_argument("--m2-json", type=Path, required=True)
    ap.add_argument("--out-json", type=Path, required=True)
    args = ap.parse_args()

    m1 = json.loads(args.m1_json.read_text(encoding="utf-8"))
    m2 = json.loads(args.m2_json.read_text(encoding="utf-8"))

    verdicts = {
        "protocol_version": "1.1.3",
        "decide_py_sha256": sha256_file(Path(__file__).resolve()),
        "inputs": {
            "m1_mode": m1.get("mode"),
            "m1_sha256": sha256_file(args.m1_json),
            "m2_mode": m2.get("mode"),
            "m2_sha256": sha256_file(args.m2_json),
        },
        "P1": adjudicate_p1(m1),
        "P2": adjudicate_p2(m1),
        "P3": adjudicate_p3(m2),
        "P4": adjudicate_p4(m2),
    }
    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(verdicts, indent=2, allow_nan=False), encoding="utf-8")

    print("=== DETERMINISTIC P1-P4 VERDICTS (v1.1.3) ===")
    for mode in ("scansion_ab-initio", "scansion_universal"):
        for sub in ("P1_all_plasmids", "P1a_small_plasmid", "P1b_plasmid_dgc_ge3"):
            x = verdicts["P1"]["arms"][mode][sub]
            print(f"  P1 ({mode}, {sub}): {x['verdict']} — {x['reason']}")
    for cname in ("scansion_universal", "scansion_ab-initio"):
        x = verdicts["P2"]["callers"][cname]
        print(f"  P2 ({cname}): {x['verdict']} — {x['reason']}")
    print(f"  P3 (CLADON short-branch retention): {verdicts['P3']['verdict']} — {verdicts['P3']['reason']}")
    print(f"  P4 (CLADON clade stability): {verdicts['P4']['verdict']} — {verdicts['P4']['reason']}")


if __name__ == "__main__":
    main()
