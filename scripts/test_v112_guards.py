"""Offline unit tests for all v1.1.2 statistical, parsing, and adjudication guards (<1s, zero network)."""
from __future__ import annotations

import json
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

import decide  # noqa: E402
import independent_scorer as isc  # noqa: E402
import m1_runner  # noqa: E402


def test_pgap_exclusions_and_neutral_scoring() -> None:
    gff_text = """##gff-version 3
#!processor NCBI annotwriter
#!annotation-source NCBI RefSeq PGAP
ctg1\tProtein Homology\tgene\t1\t300\t.\t+\t.\tID=gene-1
ctg1\tProtein Homology\tCDS\t1\t300\t.\t+\t0\tID=cds-WP_0001.1;Parent=gene-1;protein_id=WP_0001.1;transl_table=11
ctg1\tProtein Homology\tpseudogene\t401\t700\t.\t+\t.\tID=gene-pseudo;pseudo=true
ctg1\tProtein Homology\tCDS\t401\t700\t.\t+\t0\tID=cds-pseudo;Parent=gene-pseudo
ctg1\tProtein Homology\tCDS\t801\t1100\t.\t+\t0\tID=cds-partial;partial=true;start_range=.,801
ctg1\tProtein Homology\tCDS\t1201\t1500\t.\t+\t0\tID=cds-tt4;transl_table=4
ctg1\tProtein Homology\tCDS\t1601\t1900\t.\t+\t1\tID=cds-phase1
ctg1\tProtein Homology\tCDS\t2001\t2200\t.\t+\t0\tID=cds-multi
ctg1\tProtein Homology\tCDS\t2201\t2400\t.\t+\t0\tID=cds-multi
"""
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "test.gff"
        p.write_text(gff_text, encoding="utf-8")
        refs, excl, _, excl_cds, prov = m1_runner.parse_pgap_gff3_strict(p, {"ctg1": 5000})
    assert len(refs) == 1 and refs[0]["protein_id"] == "WP_0001.1"
    assert excl["pseudo_or_parent_pseudogene"] == 1
    assert excl["partial_or_range"] == 1
    assert excl["transl_table_4"] == 1
    assert excl["nonzero_phase"] == 1
    assert excl["multipart_or_origin_crossing"] == 1
    assert prov["protein_id_prefixes"] == {"WP_": 1}

    # Prediction matching valid CDS + prediction hitting excluded pseudogene -> neutral excluded gives prec=1.0, raw=0.5!
    preds = [("ctg1", 1, 300, "+"), ("ctg1", 401, 700, "+")]
    sc = m1_runner.score_strict_1to1(refs, preds, {"ctg1"}, excluded_cds=excl_cds)
    assert sc is not None
    assert sc["n_pred_neutral_excluded_stop"] == 1
    assert sc["exact_stop"]["precision"] == 1.0 and sc["exact_stop"]["f1"] == 1.0
    assert sc["exact_stop_raw_sensitivity"]["precision"] == 0.5

    # Zero predictions / zero TP on nonempty stratum -> F1 = 0.0 (never NaN)
    sc0 = m1_runner.score_strict_1to1(refs, [], {"ctg1"}, excluded_cds=excl_cds)
    assert sc0 is not None and sc0["exact_stop"]["f1"] == 0.0 and sc0["exact_gene"]["f1"] == 0.0
    assert m1_runner.score_strict_1to1(refs, preds, {"empty_ctg"}, excluded_cds=excl_cds) is None


def test_dinuc_shuffle_determinism() -> None:
    seq = ("ACGTACGTTTGCAACGTA" * 50)
    a = m1_runner.dinuc_shuffle_exact(seq, seed=20261225)
    b = m1_runner.dinuc_shuffle_exact(seq, seed=20261225)
    assert a == b and len(a) == len(seq)


def test_p2_cluster_aware_inference() -> None:
    # 6 independent genomes where every genome has higher net tiled gain in censor_risk than non_censored -> SUPPORTED (p=0.03125)
    genomes = []
    for i in range(6):
        genomes.append({
            "accession": f"G{i}",
            "status": "ok",
            "propagation": {
                "tblastn_translated_recovery": {
                    "callers": {
                        "scansion_universal": {
                            "censor_risk": {"n_missed": 10, "both": 2, "tiled_only": 5, "whole_only": 0, "neither": 3, "whole_total": 2, "tiled_total": 7},
                            "non_censored": {"n_missed": 10, "both": 8, "tiled_only": 0, "whole_only": 0, "neither": 2, "whole_total": 8, "tiled_total": 8},
                        },
                        "scansion_ab-initio": {
                            "censor_risk": {"n_missed": 10, "both": 2, "tiled_only": 1, "whole_only": 0, "neither": 7, "whole_total": 2, "tiled_total": 3},
                            "non_censored": {"n_missed": 10, "both": 2, "tiled_only": 2, "whole_only": 0, "neither": 6, "whole_total": 2, "tiled_total": 4},
                        },
                    }
                }
            },
        })
    p2 = decide.adjudicate_p2({"mode": "blind_holdout_v1.1.2", "genomes": genomes})
    assert p2["callers"]["scansion_universal"]["verdict"] == "SUPPORTED"
    assert abs(p2["callers"]["scansion_universal"]["cluster_aware_genome_inference"]["exact_two_sided_sign_p"] - 0.03125) < 1e-12
    assert p2["callers"]["scansion_ab-initio"]["verdict"] == "NOT SUPPORTED"


def test_p3_missing_jitter_and_no_baseline_gain() -> None:
    def make_ds(jit_120, d21_20, d11_20, d11_21):
        return {
            "status": "ok",
            "qc": {"short_branch_regime": True, "p_dist_quantiles": {"median": 0.001}},
            "k5_boundary_shift1_heldout_jitter_per_site": {"1.2.0": jit_120, "1.2.1": 1e-6, "1.11.0": 1e-6},
            "cv_k5_masked_primary": {
                "contrasts": {
                    "1.2.1_minus_1.2.0": {"scorable": True, "delta_ll_per_site": d21_20, "delta_total_nats": d21_20 * 1000},
                    "1.11.0_minus_1.2.0": {"scorable": True, "delta_ll_per_site": d11_20, "delta_total_nats": d11_20 * 1000},
                    "1.11.0_minus_1.2.1": {"scorable": True, "delta_ll_per_site": d11_21, "delta_total_nats": d11_21 * 1000},
                }
            },
            "cv_k10_masked_sensitivity": {
                "contrasts": {
                    "1.2.1_minus_1.2.0": {"scorable": True, "delta_ll_per_site": d21_20, "delta_total_nats": d21_20 * 1000},
                    "1.11.0_minus_1.2.0": {"scorable": True, "delta_ll_per_site": d11_20, "delta_total_nats": d11_20 * 1000},
                    "1.11.0_minus_1.2.1": {"scorable": True, "delta_ll_per_site": d11_21, "delta_total_nats": d11_21 * 1000},
                }
            },
        }

    m2 = {
        "mode": "blind_holdout_v1.1.2",
        "datasets": {
            "ds_missing_jit": make_ds(None, 0.01, 0.01, 0.0),
            "ds_no_base_gain": make_ds(1e-5, 0.0, 0.01, 0.01),
        },
    }
    p3 = decide.adjudicate_p3(m2)
    by_id = {r["dataset_id"]: r for r in p3["per_dataset"]}
    assert by_id["ds_missing_jit"]["retention_status"] == "UNSCORABLE"
    assert by_id["ds_no_base_gain"]["retention_status"] == "NO_BASELINE_GAIN_TO_RETAIN"
    assert p3["verdict"] == "NOT EVALUABLE"


def test_p4_parsimony_informative_display_and_lt4_leaves() -> None:
    # Sparse 2-taxon column (only A and C observed, rest missing) MUST NOT display split {t0,t1}|{t2,t3,t4,t5}!
    leaves = frozenset(["t0", "t1", "t2", "t3", "t4", "t5"])
    sp = frozenset(["t0", "t1"])
    sparse_recs = [("t0", "A"), ("t1", "-"), ("t2", "C"), ("t3", "-"), ("t4", "-"), ("t5", "-")]
    assert sp not in isc.splits_displayed_by_alignment([sp], leaves, sparse_recs)

    # Parsimony-informative column (>=2 observed on EACH side, disjoint base sets) MUST display split!
    good_recs = [("t0", "A"), ("t1", "A"), ("t2", "C"), ("t3", "C"), ("t4", "-"), ("t5", "-")]
    assert sp in isc.splits_displayed_by_alignment([sp], leaves, good_recs)

    # Adjacent self-palindrome repeat arm >= 2*min_run must be masked
    arm = "ACGTACGTAA" * 10  # 100 bp
    pal = arm + isc.revcomp_dna(arm)  # 200 bp adjacent palindrome
    pad = "AAAACCCCGGGGTTTT" * 10
    mask, st = isc.scan_exact_repeats_step1([("t0", pad + pal + pad), ("t1", pad + pal + pad)], min_run=100, kmer=25)
    assert st["n_adjacent_palindrome_runs"] >= 1 and st["masked_cols"] >= 200

    # P4 must mark <4 unique deduplicated leaves unscorable
    m2_lt4 = {
        "mode": "blind_holdout_v1.1.2",
        "datasets": {"tiny": {"status": "ok", "qc": {"dedup_keep_leaves": ["a", "b", "c"]}}},
    }
    p4 = decide.adjudicate_p4(m2_lt4)
    assert p4["n_scorable"] == 0 and p4["per_dataset"][0]["status"] == "unscorable_lt4_unique_leaves"


def test_blind_sha256_refusal() -> None:
    with tempfile.TemporaryDirectory() as td:
        for script in ("m1_runner.py", "m2_runner.py"):
            r = subprocess.run(
                [sys.executable, str(ROOT / "scripts" / script), "--mode", "blind", "--approved-protocol-sha256", "deadbeef", "--work-dir", str(Path(td) / "work"), "--out-json", str(Path(td) / "out.json")],
                capture_output=True,
                text=True,
            )
            assert r.returncode != 0 and "REFUSED" in (r.stderr + r.stdout)


if __name__ == "__main__":
    test_pgap_exclusions_and_neutral_scoring()
    test_dinuc_shuffle_determinism()
    test_p2_cluster_aware_inference()
    test_p3_missing_jitter_and_no_baseline_gain()
    test_p4_parsimony_informative_display_and_lt4_leaves()
    test_blind_sha256_refusal()
    print("ALL_V112_GUARD_UNIT_TESTS_PASSED")
