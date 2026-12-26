"""Offline unit tests for all v1.1.3 statistical, parsing, synthetic-gate, and adjudication guards (<1s, zero network)."""
from __future__ import annotations

import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

import decide  # noqa: E402
import independent_scorer as isc  # noqa: E402
import m1_runner  # noqa: E402
import m2_runner  # noqa: E402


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

    preds = [("ctg1", 1, 300, "+"), ("ctg1", 401, 700, "+")]
    sc = m1_runner.score_strict_1to1(refs, preds, {"ctg1"}, excluded_cds=excl_cds)
    assert sc is not None
    assert sc["n_pred_neutral_excluded_stop"] == 1
    assert sc["exact_stop"]["precision"] == 1.0 and sc["exact_stop"]["f1"] == 1.0
    assert sc["exact_stop_raw_sensitivity"]["precision"] == 0.5

    sc0 = m1_runner.score_strict_1to1(refs, [], {"ctg1"}, excluded_cds=excl_cds)
    assert sc0 is not None and sc0["exact_stop"]["f1"] == 0.0 and sc0["exact_gene"]["f1"] == 0.0
    assert m1_runner.score_strict_1to1(refs, preds, {"empty_ctg"}, excluded_cds=excl_cds) is None


def test_dinuc_shuffle_determinism() -> None:
    seq = ("ACGTACGTTTGCAACGTA" * 50)
    a = m1_runner.dinuc_shuffle_exact(seq, seed=20261225)
    b = m1_runner.dinuc_shuffle_exact(seq, seed=20261225)
    assert a == b and len(a) == len(seq)


def test_p2_cluster_aware_inference() -> None:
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
    p2 = decide.adjudicate_p2({"mode": "blind_holdout_v1.1.3", "genomes": genomes})
    assert p2["callers"]["scansion_universal"]["verdict"] == "SUPPORTED"
    assert abs(p2["callers"]["scansion_universal"]["cluster_aware_genome_inference"]["exact_two_sided_sign_p"] - 0.03125) < 1e-12
    assert p2["callers"]["scansion_ab-initio"]["verdict"] == "NOT SUPPORTED"


def test_p3_missing_jitter_no_baseline_gain_and_pair_specific_all_short() -> None:
    def make_ds(jit_120, jit_121, d21_20, d11_20, d11_21):
        return {
            "status": "ok",
            "qc": {"short_branch_regime": True, "p_dist_quantiles": {"median": 0.001}},
            "k5_boundary_shift1_heldout_jitter_per_site": {"1.2.0": jit_120, "1.2.1": jit_121, "1.11.0": 1e-6},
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
        "mode": "blind_holdout_v1.1.3",
        "datasets": {
            "ds_missing_120_jit": make_ds(None, 1e-6, 0.01, 0.01, 0.0),
            "ds_missing_121_jit_only": make_ds(1e-5, None, 0.01, 0.01, 0.0),
            "ds_no_base_gain": make_ds(1e-5, 1e-6, 0.0, 0.01, 0.01),
        },
    }
    p3 = decide.adjudicate_p3(m2)
    by_id = {r["dataset_id"]: r for r in p3["per_dataset"]}
    assert by_id["ds_missing_120_jit"]["retention_status"] == "UNSCORABLE"
    assert by_id["ds_missing_121_jit_only"]["retention_status"] == "UNSCORABLE"
    assert by_id["ds_no_base_gain"]["retention_status"] == "NO_BASELINE_GAIN_TO_RETAIN"
    # Pair-specific all-short v1.11.0-v1.2.0 tally MUST include ds_missing_121_jit_only AND ds_no_base_gain (= 2 wins)
    assert p3["n_short_branch_v111_vs_v120_scorable"] == 2
    assert p3["v111_minus_v120_wins_losses_all_short"] == [2, 0]
    assert p3["verdict"] == "NOT EVALUABLE"


def test_p4_parsimony_informative_display_and_lt4_leaves() -> None:
    leaves = frozenset(["t0", "t1", "t2", "t3", "t4", "t5"])
    sp = frozenset(["t0", "t1"])

    # 1) Sparse 2-taxon column MUST NOT display split
    sparse_recs = [("t0", "A"), ("t1", "-"), ("t2", "C"), ("t3", "-"), ("t4", "-"), ("t5", "-")]
    assert sp not in isc.splits_displayed_by_alignment([sp], leaves, sparse_recs)

    # 2) Four-singleton column A,C | G,T has zero parsimony information -> MUST NOT display split
    four_singletons = [("t0", "A"), ("t1", "C"), ("t2", "G"), ("t3", "T"), ("t4", "-"), ("t5", "-")]
    assert sp not in isc.splits_displayed_by_alignment([sp], leaves, four_singletons)

    # 3) Repeated on one side only A,A | G,T is also parsimony-uninformative -> MUST NOT display split
    one_side_rep = [("t0", "A"), ("t1", "A"), ("t2", "G"), ("t3", "T"), ("t4", "-"), ("t5", "-")]
    assert sp not in isc.splits_displayed_by_alignment([sp], leaves, one_side_rep)

    # 4) Overlapping state across sides A,A,C | C,C,G -> MUST NOT display split
    overlap_recs = [("t0", "A"), ("t1", "A"), ("t2", "C"), ("t3", "C"), ("t4", "G"), ("t5", "G")]
    sp3 = frozenset(["t0", "t1", "t2"])
    assert sp3 not in isc.splits_displayed_by_alignment([sp3], leaves, overlap_recs)

    # 5) True parsimony-informative column: repeated state on EACH side + disjoint sets -> MUST display split
    good_recs = [("t0", "A"), ("t1", "A"), ("t2", "C"), ("t3", "C"), ("t4", "-"), ("t5", "-")]
    assert sp in isc.splits_displayed_by_alignment([sp], leaves, good_recs)

    # 6) Adjacent self-palindrome repeat arm >= 2*min_run must be masked
    arm = "ACGTACGTAA" * 10  # 100 bp
    pal = arm + isc.revcomp_dna(arm)  # 200 bp adjacent palindrome
    pad = "AAAACCCCGGGGTTTT" * 10
    _, st = isc.scan_exact_repeats_step1([("t0", pad + pal + pad), ("t1", pad + pal + pad)], min_run=100, kmer=25)
    assert st["n_adjacent_palindrome_runs"] >= 1 and st["masked_cols"] >= 200

    # 7) P4 must mark <4 unique deduplicated leaves unscorable
    m2_lt4 = {
        "mode": "blind_holdout_v1.1.3",
        "datasets": {"tiny": {"status": "ok", "qc": {"dedup_keep_leaves": ["a", "b", "c"]}}},
    }
    p4 = decide.adjudicate_p4(m2_lt4)
    assert p4["n_scorable"] == 0 and p4["per_dataset"][0]["status"] == "unscorable_lt4_unique_leaves"


def test_m2_synthetic_parity_pre_blind_gate() -> None:
    def good_arm(ver: str):
        return {
            "n_cats": 4,
            "did_rc": ver == "1.11.0",
            "wheel_vs_inst_newick_exact": True,
            "wheel_vs_inst_ll_abs_diff": 0.0,
            "wheel_vs_inst_alpha_abs_diff": 0.0,
            "train_parity_abs_nats": 1e-10,
            "train_parity_pass": True,
            "wrong_strand_abs_nats": 4500.0 if ver == "1.11.0" else 0.0,
            "expm_test_ll": -5000.0,
            "heldout_500_guarded_vs_unguarded_ref_abs_nats": 1e-12,
        }

    arms = ["1.2.0", "1.2.1", "1.11.0"]
    ok_payload = {"arms": {v: good_arm(v) for v in arms}}
    m2_runner.validate_synthetic_probe(ok_payload, arms)

    # Each failure mode MUST raise RuntimeError before blind download
    for field, bad_val in (
        ("wheel_vs_inst_newick_exact", False),
        ("wheel_vs_inst_ll_abs_diff", 1e-4),
        ("train_parity_abs_nats", 1e-5),
        ("did_rc", False),
        ("heldout_500_guarded_vs_unguarded_ref_abs_nats", 1e-4),
    ):
        bad = {"arms": {v: good_arm(v) for v in arms}}
        bad["arms"]["1.11.0"][field] = bad_val
        try:
            m2_runner.validate_synthetic_probe(bad, arms)
            raise AssertionError(f"Expected RuntimeError for {field}={bad_val}")
        except RuntimeError as exc:
            assert "REFUSED" in str(exc)


def test_protocol_manifest_table_consistency() -> None:
    spec = json.loads((ROOT / "manifests" / "cohort_spec_v1.1.3.json").read_text(encoding="utf-8"))
    proto = (ROOT / "PROTOCOL_v1.1.3.md").read_text(encoding="utf-8")
    clades = {g["clade"] for g in spec["module1_blind_genomes"]}
    assert len(clades) == 5, f"Expected 5 clades, got {clades}"
    assert "5 clades" in proto and "6 clades" not in proto
    for g in spec["module1_blind_genomes"]:
        acc = g["accession"]
        gc = f"{g['meta_gc']:.1f}"
        pat = rf"\|\s*\d+\s*\|\s*`{re.escape(acc)}`\s*\|[^|]+\|\s*{re.escape(g['clade'])}\s*\|\s*{re.escape(gc)}\s*\|"
        assert re.search(pat, proto), f"Table row mismatch for {acc} (expected clade={g['clade']}, gc={gc})"


def test_checkpoint_provenance_reuse_and_rejection() -> None:
    prov = {
        "protocol_sha256": "aaaa1111",
        "script_hashes": {"runner.py": "bbbb2222", "cohort.json": "cccc3333"},
        "mode": "blind",
    }
    sample = {"status": "ok", "value": 42}
    with tempfile.TemporaryDirectory() as td:
        for mod_name, mod in (("m1_runner", m1_runner), ("m2_runner", m2_runner)):
            p = Path(td) / f"{mod_name}_ckpt.json"
            mod.save_ckpt(p, sample, prov)
            # 1) Exact provenance match -> reuse and strip internal provenance field
            got = mod.load_valid_ckpt(p, prov)
            assert got == sample and "_checkpoint_provenance" not in got
            # 2) Changed protocol SHA -> reject
            assert mod.load_valid_ckpt(p, dict(prov, protocol_sha256="dddd9999")) is None
            # 3) Changed script SHA -> reject
            assert mod.load_valid_ckpt(p, dict(prov, script_hashes={"runner.py": "eeee0000", "cohort.json": "cccc3333"})) is None
            # 4) Changed mode (dryrun vs blind) -> reject
            assert mod.load_valid_ckpt(p, dict(prov, mode="dryrun")) is None
            # 5) Missing provenance key -> reject
            p_noprov = Path(td) / f"{mod_name}_noprov.json"
            p_noprov.write_text(json.dumps(sample), encoding="utf-8")
            assert mod.load_valid_ckpt(p_noprov, prov) is None
            # 6) Corrupt JSON -> reject cleanly (no crash)
            p_bad = Path(td) / f"{mod_name}_bad.json"
            p_bad.write_text("{corrupt", encoding="utf-8")
            assert mod.load_valid_ckpt(p_bad, prov) is None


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
    test_p3_missing_jitter_no_baseline_gain_and_pair_specific_all_short()
    test_p4_parsimony_informative_display_and_lt4_leaves()
    test_m2_synthetic_parity_pre_blind_gate()
    test_protocol_manifest_table_consistency()
    test_checkpoint_provenance_reuse_and_rejection()
    test_blind_sha256_refusal()
    print("ALL_V113_GUARD_UNIT_TESTS_PASSED")
