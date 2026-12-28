"""Offline exercise of the longitudinal reporting path. No external CLI or downloads."""
import argparse
import copy
import hashlib
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

if __package__:
    from . import m1_retest_v171 as rt
else:
    import m1_retest_v171 as rt


class Retest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.spec, cls.archive = rt.load_cohort()

    def test_archive_guard(self):
        with patch.object(rt.m1, "sha256_file", return_value="0" * 64):
            with self.assertRaisesRegex(ValueError, "changed_frozen_input"):
                rt.load_cohort()
        self.assertEqual(rt.MODE, "non_blind_longitudinal_retest_scansion_1.7.0_vs_1.7.1")
        self.assertEqual([x["accession"] for x in self.archive],
                         [x["accession"] for x in self.spec["module1_blind_genomes"]])

    def test_all_archived_relative_gaps(self):
        verdicts = json.loads((rt.ROOT / "results/blind_verdicts_v113.json").read_bytes())
        checked = 0
        for mode in rt.MODES:
            frozen = verdicts["P1"]["arms"]["scansion_" + mode]
            for row in self.archive:
                observed = rt.relative_gaps(rt.snapshot(row, mode)["full"], rt.baseline_f1(row), 20)
                for name, stratum in frozen.items():
                    arm = name.split("_")[0]
                    ref = next((v for v in stratum["per_genome"]
                                if v["accession"] == row["accession"]), None)
                    if ref is None:
                        self.assertIsNone(observed[arm])
                    else:
                        self.assertEqual(observed[arm]["pyrodigal_single"], ref["D_g_vs_single"])
                        self.assertEqual(observed[arm]["pyrodigal_meta"], ref["D_g_vs_meta_sensitivity"])
                        checked += 2
        self.assertEqual(checked, 84)

    def test_cli_rejects_wrong_binary(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "bin").mkdir()
            (root / "pyvenv.cfg").touch()
            binary = root / "bin/scansion"
            binary.touch()
            with patch.object(rt.subprocess, "check_output", return_value="scansion 1.7.0\n"):
                with self.assertRaisesRegex(ValueError, "wrong_cli_version"):
                    rt.verify_cli(binary, rt.NEW)

    def test_byte_locks_and_failure_isolation(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            row = {"accession": "test"}
            files = {}
            for ext in ("fna", "gff"):
                p = root / ext
                p.write_bytes(b"one\ntwo\n")
                row["sha256_" + ext] = hashlib.sha256(p.read_bytes()).hexdigest()
                files[ext] = str(p)
            self.assertTrue(all(r["match"] for r in rt.verify_download(row, files).values()))
            args = argparse.Namespace(checkpoint_dir=root / "cp", work_dir=root)
            for ext in files:
                p = Path(files[ext])
                p.write_bytes(b"one\r\ntwo\r\n")
                with patch.object(rt.m1, "download_ncbi_assembly", return_value=files), \
                        patch.object(rt, "evaluate") as run:
                    out = rt.process(row, 0, self.spec, args, {}, {})
                self.assertEqual(out["status"], "hash_mismatch")
                self.assertFalse(out["hashes"][ext]["match"])
                run.assert_not_called()
                self.assertFalse(args.checkpoint_dir.exists())
                p.write_bytes(b"one\ntwo\n")

    def test_copy_counts_cross_replicons_and_nested_bins(self):
        # Neutral symbolic translations. Protein IDs alone do not determine copy count.
        refs = [dict(id=str(i), protein_id="one", contig=c, start=1, end=3,
                     strand="-" if i == 1 else "+")
                for i, c in enumerate(["chr", "secondary", "p", "p", "chr", "p", "chr"])]
        seqs = dict(chr="AAA", secondary="TTT", p="CCC")
        with patch.object(rt.m1, "translate_cds_11", side_effect=["A"] * 4 + ["B", "B", "C"]) as tr:
            copies, ambiguous = rt.protein_counts(refs, seqs)
            self.assertEqual(tr.call_args_list[1].args, ("AAA",))
        self.assertEqual(ambiguous, 0)
        self.assertEqual(list(copies.values()), [4, 4, 4, 4, 2, 2, 1])
        s = rt.copy_strata(refs, {"p"}, copies)
        self.assertEqual(s["chromosome"]["copy_eq_1"], {"6"})
        self.assertEqual(s["chromosome"]["copy_ge_4"], {"0", "1"})
        self.assertEqual(s["all_plasmids"]["copy_ge_2"], {"2", "3", "5"})
        self.assertEqual(s["all_plasmids"]["copy_ge_4"], {"2", "3"})
        change = rt.paired_recall({"2", "3", "5"}, {"2", "5"}, {"3", "5"})
        self.assertEqual((change["gained"], change["lost"], change["delta_recall"]), (1, 1, 0))
        empty = rt.paired_recall(set(), {"1"}, set())
        self.assertIsNone(empty["recall_170"])
        self.assertIsNone(rt.aggregate_copies([empty])["pooled_delta"])
        self.assertEqual(rt.aggregate_copies([empty, change])["genome_deltas"]["n"], 1)

    def test_match_only_once_across_copy_bins(self):
        refs = [dict(id=i, contig="q", start=b, end=12, stop_pos=12, strand="+")
                for i, b in [("one", 1), ("many", 4)]]
        score = rt.m1.score_strict_1to1(refs, [("q", 4, 12, "+")], {"q"})
        hits = set(score["matched_stop_ref_ids"])
        self.assertEqual(hits, {"one"})
        bins = rt.copy_strata(refs, set(), {"one": 1, "many": 4})["chromosome"]
        self.assertEqual(sum(len(bins[b] & hits) for b in rt.BINS[:2]), 1)

    def test_parity_detects_numeric_boolean_and_shape_changes(self):
        truth = rt.snapshot(self.archive[0], "universal")
        replay = copy.deepcopy(truth)
        self.assertTrue(rt.parity(truth, replay)["exact"])
        replay["full"]["primary_chr"]["f1"] -= 0.01
        replay["isolated"]["all_plasmids_no_chr"]["recall"] -= 0.2
        diff = rt.parity(truth, replay)
        self.assertFalse(diff["exact"])
        self.assertAlmostEqual(diff["max_abs_diff"], 0.2)
        self.assertAlmostEqual(diff["max_abs_f1_diff"], 0.01)
        self.assertAlmostEqual(diff["max_abs_recall_diff"], 0.2)
        replay = copy.deepcopy(truth)
        replay["isolated"]["zero_pooled"] = 0
        self.assertFalse(rt.parity(truth, replay)["exact"])
        del replay["full"]["secondary_chr"]
        self.assertTrue(rt.parity(truth, replay)["shape_mismatch"])

    def test_checkpoints_reject_invalid_and_wrong_versions(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "a.json"
            row = dict(accession="a", status="ok", parity={"exact": True})
            key = dict(accession="a", threads=1)
            rt.store_ok(path, key, row)
            self.assertEqual(rt.reuse_ok(path, key), row)
            self.assertIsNone(rt.reuse_ok(path, dict(key, threads=2)))
            with self.assertRaises(ValueError):
                rt.store_ok(path, key, dict(row, status="error"))
            self.assertEqual(rt.reuse_ok(path, key), row)
            path.write_text(path.read_text().replace('"ok"', '"error"'))
            self.assertIsNone(rt.reuse_ok(path, key))
            path.write_text("{")
            self.assertIsNone(rt.reuse_ok(path, key))
            self.assertEqual(list(Path(tmp).iterdir()), [path])

    def test_privacy_and_nonfinite(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out.json"
            rt.write_json(out, {"ok": True})
            for leak in (str(out), "bad@invalid", r"C:\data", "s" + "654321",
                         "free text", float("nan"), float("inf")):
                with self.assertRaises(ValueError):
                    rt.write_json(out, {"nested": [{"value": leak}]})
            with self.assertRaises(ValueError):
                rt.safe_json({str(out): 0})
            self.assertEqual(json.loads(out.read_text()), {"ok": True})
            args = argparse.Namespace(checkpoint_dir=Path(tmp), work_dir=Path(tmp))
            with patch.object(rt.m1, "download_ncbi_assembly", side_effect=RuntimeError(str(out))):
                row = rt.process(self.archive[0], 0, self.spec, args, {}, {})
            self.assertEqual(row["status"], "error")
            self.assertNotIn(str(out), rt.safe_json(row))

    def test_nested_counts_need_identity_and_multiplicity(self):
        a, b = ("q", 1, 9, "+"), ("q", 4, 9, "+")
        self.assertTrue(rt.nesting({"0.01": [], "0.05": [a], "0.10": [b, a]})["nested"])
        res = rt.nesting({"0.01": [a, a], "0.05": [a, b], "0.10": [b, b, b]})
        self.assertFalse(res["nested"])
        self.assertEqual(list(res["lost"].values()), [1, 1])
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "no_calls.gff3"
            with self.assertRaises(ValueError):
                rt.read_calls(out)
            out.write_text("truncated\n")
            with self.assertRaises(ValueError):
                rt.read_calls(out)
            out.write_text("##gff-version 3\n")
            self.assertEqual(rt.read_calls(out), [])

    def test_archive_recomputed_no_caller_install(self):
        # A self-comparison, never a prediction about the newer release.
        rows = []
        for row in self.archive:
            modes, paired = {}, {}
            for mode in rt.MODES:
                arm = rt.snapshot(row, mode)
                arm["D_g"] = rt.relative_gaps(arm["full"], rt.baseline_f1(row), 20)
                modes[mode] = arm
                empty = {g: {b: set() for b in rt.BINS} for g in rt.GROUPS}
                paired[mode] = rt.compare_modes(arm, arm, empty, set(), set())
            rows.append(dict(accession=row["accession"], control_sizes=rt.control_lengths(row),
                             versions={rt.OLD: modes, rt.NEW: modes}, paired=paired,
                             status="ok", parity={"exact": True}))
        result = rt.summarise(rows, False)
        rt.safe_json(result)
        self.assertEqual(result["invariance"][rt.OLD]["equal"], 18)
        self.assertEqual(result["control_sizes"]["dinuc_shuffle_bp"], 481983)
        self.assertEqual(result["control_sizes"]["native_intergenic_bp"], 158818)
        for mode, wins, median, controls in [
            ("universal", 6, -0.013546163820840007, (0, 1)),
            ("ab-initio", 4, -0.06010511738345958, (5, 24)),
        ]:
            d = result["modes"][mode]
            iso = d[rt.OLD]["isolation"]
            self.assertEqual((iso["zero_singles"], iso["n_singles"]), (8, 18))
            self.assertEqual(d["isolation_deltas"]["both_zero"], 8)
            for suffix, n in [("all", 10), ("nonzero", 6), ("multi", 6)]:
                v = iso["pooled_minus_full_" + suffix]
                self.assertEqual((v["positive"], v["n"]), (wins, n))
            self.assertEqual(tuple(d[rt.OLD]["controls"][k] for k in rt.CONTROL_KEYS[:2]), controls)
            self.assertAlmostEqual(d["D_g"]["P1"]["pyrodigal_single"][rt.OLD]["median"], median)
            for name in rt.BASELINES:
                for k, n in [("P1", 10), ("P1a", 8), ("P1b", 3)]:
                    self.assertEqual(d["D_g"][k][name]["paired_delta"]["tied"], n)
        changed = [copy.deepcopy(row["versions"][rt.OLD]["universal"]) for row in rows]
        for a in changed:
            a["isolated"]["zero_pooled"] = False
        new_iso = rt.isolation_summary(changed)
        self.assertEqual(new_iso["pooled_minus_full_nonzero"]["n"], 10)
        self.assertEqual(new_iso["pooled_minus_full_multi"]["n"], 6)

    def test_offline_driver_with_synthetic_io(self):
        # Exercise real v1.1.3 slicing, annotation parsing, matching and remapping.
        # Both executables and the download are test doubles. No model inference.
        def fake_predict(cmd, **kwargs):
            self.assertEqual(cmd[1], "predict")
            dest = Path(cmd[cmd.index("-o") + 1])
            _, seqs, _ = rt.m1.read_fasta(Path(cmd[2]))
            lines = ["##gff-version 3"]
            for c, seq in seqs.items():
                if c == "chrom" or (cmd[0] == "new" and c in ("p1", "p2")):
                    strand = "+" if seq[0] == "A" else "-"
                    lines.append(f"{c}\ttest\tCDS\t1\t12\t.\t{strand}\t0\tID={c}")
            dest.write_text("\n".join(lines) + "\n")
            return subprocess.CompletedProcess(cmd, 0, stderr="")

        with tempfile.TemporaryDirectory() as tmp, \
                patch.object(rt.m1, "run_pyrodigal_calls", return_value=([], 0.0)), \
                patch.object(rt.subprocess, "run", side_effect=fake_predict):
            root = Path(tmp)
            fa, gff = root / "mock.fna", root / "mock.gff"
            rt.m1.write_fasta(fa, [("chrom chromosome", "A" * 12 + "C" * 1100),
                                   ("p1 plasmid", "A" * 12), ("p2 plasmid", "A" * 12)])
            gff.write_text("".join(f"{c}\tPGAP\tCDS\t1\t12\t.\t+\t0\tID={c}\n"
                                   for c in ("chrom", "p1", "p2")))
            files = dict(fna=str(fa), gff=str(gff), sha256_fna=rt.m1.sha256_file(fa),
                         sha256_gff=rt.m1.sha256_file(gff))
            spec = {"module1_rules": {"invariance_accessions": ["demo"], "min_stratum_ref_cds": 1},
                    "deterministic_seeds": {"module1_dinuc_shuffle_base": 17}}
            record = rt.m1.evaluate_single_genome("demo", files, Path("old"), root / "control",
                                                   None, None, 17, True, 1)
            args = argparse.Namespace(work_dir=root, checkpoint_dir=root / "checkpoints",
                                      threads=1, check_fdr=True)
            key = rt.cache_key({"check_fdr": True}, record)
            binaries = {rt.OLD: Path("old"), rt.NEW: Path("new")}
            with patch.object(rt.m1, "download_ncbi_assembly", return_value=files) as download:
                out = rt.process(record, 0, spec, args, binaries, key)
                self.assertEqual(out["status"], "ok", out)
                self.assertEqual(out["parity"]["max_abs_diff"], 0)
                for m in rt.MODES:
                    self.assertTrue(out["versions"][rt.NEW][m]["fdr"]["nested"])
                    self.assertTrue(out["versions"][rt.NEW][m]["invariance"]
                                    ["combined_order_and_rc"]["exact_multiset_equal"])
                    paired = out["paired"][m]
                    self.assertEqual(paired["isolated"]["zero_singles"], -2)
                    self.assertEqual(paired["full"]["plasmid_all"]["f1"], 1)
                    self.assertEqual(paired["copy_recall"]["all_plasmids"]["copy_ge_2"]["gained"], 2)
                self.assertEqual(out, rt.process(record, 0, spec, args, binaries, key))
                download.assert_called_once()
                record["callers"]["scansion_universal"]["strata"]["primary_chr"]["exact_stop"]["f1"] = 0
                failure = rt.process(record, 0, spec, args, binaries, dict(key, new_provenance=True))
                self.assertEqual(failure["status"], "replay_mismatch")
                self.assertEqual(failure["parity"]["max_abs_diff"], 1)
                self.assertEqual(rt.reuse_ok(root / "checkpoints/demo.json", key), out)

    def test_v113_artifacts_untouched(self):
        for flag in ("--audit-only", "--check"):
            with self.subTest(flag=flag):
                out = subprocess.run([sys.executable, "-B", "scripts/render_report.py", flag],
                                     cwd=rt.ROOT, capture_output=True, text=True, timeout=120)
                self.assertEqual(out.returncode, 0, out.stderr)
                self.assertIn("Verified five frozen inputs", out.stdout)

    def test_shell_syntax(self):
        for name in ("run_v171_retest_biohpc.sh", "submit_biohpc_v171.sbatch"):
            subprocess.run(["bash", "-n", str(rt.ROOT / "scripts" / name)], check=True)


if __name__ == "__main__":
    unittest.main(verbosity=2)
