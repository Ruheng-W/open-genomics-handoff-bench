#!/usr/bin/env python3
"""Hermetic tests. No remote samples, native predictors or scheduler required."""
import argparse
import copy
import json
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

if __package__:
    from . import m1_retest_v173 as rt
else:
    import m1_retest_v173 as rt


def header(sizes):
    return "##gff-version 3\n" + "".join(f"##sequence-region {c} 1 {n}\n" for c, n in sizes.items())


def features(c, gid, start=1, end=6, strand="+"):
    return "".join(f"{c}\tSCANSION\t{k}\t{start}\t{end}\t1.00\t{strand}\t{ph}\t{attrs}\n"
                   for k, ph, attrs in (
                       ("gene", ".", f"ID={gid}"),
                       ("mRNA", ".", f"ID={gid}.t1;Parent={gid}"),
                       ("exon", ".", f"ID={gid}.t1.exon1;Parent={gid}.t1"),
                       ("CDS", "0", f"ID={gid}.t1.cds;Parent={gid}.t1")))


class TestRetest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.spec, cls.archive, cls.history = rt.load_history()

    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.args = argparse.Namespace(scansion_173_bin=self.root / "stub", threads=8,
                                       work_dir=self.root, checkpoint_dir=self.root / "cp",
                                       out_json=self.root / rt.DEFAULT_OUT.name)
        self.args.scansion_173_bin.touch()

    def test_archive_integrity_and_disjoint_counts(self):
        self.assertEqual(self.history["n_ok"], 10)
        self.assertEqual(self.history["max_abs_diff"], 0)
        for v in rt.audit.VERSIONS:
            for mode in rt.MODES:
                all_bins = []
                for row in self.history["genomes"]:
                    for g in rt.GROUPS:
                        old = row["paired"][mode]["copy_recall"][g]
                        bins = rt.old_bins(old, v)
                        rt.check_bins(bins, bins, row["versions"][v][mode]["full"], g)
                        if g == "all_plasmids":
                            all_bins.append(bins)
                if mode == "universal":
                    pooled = [rt.prior.pooled_recall([r[b] for r in all_bins]) for b in rt.BINS]
                    self.assertEqual([r["n_ref"] for r in pooled], [5016, 89, 32])
                    self.assertEqual([r["tp"] for r in pooled],
                                     [4628, 84, 29] if v == "1.7.0" else [4641, 83, 13])
        with patch.object(rt, "V171_SHA", "0" * 64), self.assertRaisesRegex(ValueError, "history_pin"):
            rt.load_history()

    def test_sets_and_empty_denominators(self):
        nested = dict(copy_eq_1={1}, copy_ge_2={2, 3, 4}, copy_ge_4={4})
        b = rt.new_bins(nested, {1, 2, 4})
        self.assertEqual([v["recall"] for v in b.values()], [1., .5, 1.])
        nested["copy_ge_4"] = {2, 3, 4}
        self.assertIsNone(rt.new_bins(nested, set())["copy_2_3"]["recall"])
        nested["copy_ge_4"] = {1}
        with self.assertRaisesRegex(ValueError, "copy_partition"):
            rt.new_bins(nested, set())

    def test_case_counts_exclude_headers_and_distinguish_mask_bits(self):
        path = self.root / "source.fna"
        for bases, lower, acgtu, active in [
            (b"ACGTnn", 2, 0, False), (b"acgtuN", 5, 5, False), (b"Tacgtn", 5, 4, True)]:
            data = b">header MixedCase\r\n" + bases + b"\r\n"
            path.write_bytes(data)
            lengths, stats = rt.fasta_case(path)
            self.assertEqual(lengths, {"header": 6})
            self.assertEqual(stats["lowercase_bp"], lower)
            self.assertEqual(stats["lowercase_fraction"], lower / 6)
            self.assertEqual(stats["lowercase_acgtu_bp"], acgtu)
            self.assertIs(stats["mixed_case_mask_input"], active)
            self.assertEqual(path.read_bytes(), data)
        path.write_text(">a\nA\n>b\nac\n")
        self.assertTrue(rt.fasta_case(path)[1]["mixed_case_mask_input"])

    def test_gff_counts_partial_split_reverse_and_zero(self):
        p = self.root / "test.gff3"
        lengths = {"c": 12}
        base = header(lengths)
        p.write_text(base)
        self.assertEqual(rt.check_gff(p, lengths)["cds_rows"], 0)
        body = features("c", "g", 1, 12, "-").splitlines(True)
        rows = (body[0].rstrip() + ";partial=true;end_range=12,.\n" + body[1] +
                "".join(features("c", "g", 1, 5, "-").splitlines(True)[2:]).replace(
                    "\t-\t0\t", "\t-\t2\t") +
                "".join(features("c", "g", 9, 12, "-").splitlines(True)[2:]).replace(
                    "exon1", "exon2"))
        p.write_text(base + rows)
        self.assertEqual(rt.check_gff(p, lengths),
                         dict(cds_rows=2, transcripts=1, split_transcripts=1))
        for bad in [rows, base + body[0], base + rows.replace("Parent=g.t1", "Parent=missing"),
                    base + rows.replace(".cds;", ".cds1;"), base + rows.replace("\t-\t2", "\t-\t0"),
                    base + rows.replace("\t12\t", "\t13\t"), base.replace("1 12", "1 11") + rows]:
            p.write_text(bad)
            with self.assertRaises(ValueError):
                rt.check_gff(p, lengths)

    def test_dual_byte_locks_before_scoring(self):
        files = dict(accession="sample", fna=self.root / "a", gff=self.root / "b")
        record, history = dict(accession="sample"), dict(accession="sample", hashes={})
        for key in ("fna", "gff"):
            files[key].write_bytes(b"data\n")
            digest = rt.m1.sha256_file(files[key])
            record["sha256_" + key] = digest
            history["hashes"][key] = dict(expected=digest, actual=digest, match=True)
        self.assertTrue(all(c["match"] for c in rt.verify_download(record, history, files).values()))
        with patch.object(rt.m1, "download_ncbi_assembly", return_value=files), \
                patch.object(rt, "evaluate") as evaluate:
            for key in ("fna", "gff"):
                for why in ("bytes", "v113", "v171"):
                    a, h = copy.deepcopy(record), copy.deepcopy(history)
                    if why == "bytes":
                        files[key].write_bytes(b"data\r\n")
                    elif why == "v113":
                        a["sha256_" + key] = "0"*64
                    else:
                        h["hashes"][key]["actual"] = "0"*64
                    result = rt.process(a, h, {}, self.args, {})
                    self.assertEqual(result["status"], "hash_mismatch")
                    self.assertFalse(result["hashes"][key]["match"])
                    files[key].write_bytes(b"data\n")
            evaluate.assert_not_called()
        self.assertFalse(self.args.checkpoint_dir.exists())

    def test_wrong_cli_or_dependency_before_any_download(self):
        binary = self.root / "bin/scansion"
        binary.parent.mkdir()
        binary.touch()
        (self.root / "pyvenv.cfg").touch()
        self.args.scansion_173_bin = binary
        with patch.object(rt.m1, "download_ncbi_assembly") as fetch:
            for responses, reason in [
                (["scansion 1.7.1"], "wrong_cli_version"),
                (["scansion 1.7.3", '{"scansion":"1.7.1"}'], "wrong_package_version"),
                (["scansion 1.7.3", '{"scansion":"1.7.3","numpy":"other"}'], "runtime_drift")]:
                with patch.object(subprocess, "check_output", side_effect=responses), \
                        self.assertRaisesRegex(ValueError, reason):
                    rt.run(self.args)
            fetch.assert_not_called()

    def test_frozen_pipeline_with_intercepted_commands(self):
        # Very short, artificial rows test only I/O, joins and exact-stop accounting.
        src, ref = self.root / "fixture.fna", self.root / "fixture.gff"
        src.write_bytes(b">c chromosome\nAaAAAA\n>p plasmid\nAAAAAA\n>q plasmid\nAAAAAA\n")
        ref.write_text("".join(f"{c}\tref\tCDS\t1\t6\t.\t+\t0\tID={c}\n" for c in "cpq"))
        files = dict(accession="fixture", fna=str(src), gff=str(ref),
                     sha256_fna=rt.m1.sha256_file(src), sha256_gff=rt.m1.sha256_file(ref))
        commands = []

        def intercept(cmd, **kwargs):
            self.assertEqual(cmd[:2], [str(self.args.scansion_173_bin), "predict"])
            commands.append(cmd)
            sizes, _ = rt.fasta_case(cmd[2])
            dest = Path(cmd[cmd.index("-o") + 1])
            dest.write_text(header(sizes) + "".join(features(c, str(i)) for i, c in enumerate(sizes)))
            return subprocess.CompletedProcess(cmd, 0, "", "")

        with patch.object(subprocess, "run", side_effect=intercept), \
                patch.object(rt.m1, "run_pyrodigal_calls", return_value=([], 0.)), \
                patch.object(rt.m1, "download_ncbi_assembly", return_value=files):
            record = rt.m1.evaluate_single_genome("fixture", files, self.args.scansion_173_bin,
                                                   self.root, None, None, 42, True, 8)
            commands.clear()
            history = dict(accession="fixture", shuffle_seed=42, translations_with_X_or_internal_stop=0,
                           hashes=rt.prior.verify_download(record, files), paired={}, versions={})
            for m in rt.MODES:
                history["paired"][m] = {"copy_recall": {}}
                for group, ids in zip(rt.GROUPS, ({"c"}, {"p", "q"}), strict=True):
                    history["paired"][m]["copy_recall"][group] = {
                        b: rt.prior.paired_recall(ids if b == "copy_ge_2" else set(), set(ids), set(ids))
                        for b in rt.prior.BINS}
            rules = dict(invariance_accessions=["fixture"], min_stratum_ref_cds=1)
            for v in rt.audit.VERSIONS:
                history["versions"][v] = {}
                for mode in rt.MODES:
                    detail = rt.prior.snapshot(record, mode)
                    detail["D_g"] = rt.prior.relative_gaps(detail["full"], rt.prior.baseline_f1(record), 1)
                    history["versions"][v][mode] = detail
            key = rt.prior.cache_key({"mode": rt.MODE}, record)
            result = rt.process(record, history, rules, self.args, key)
            self.assertEqual(result["status"], "ok", result)
            self.assertEqual(len(commands), 22)
            self.assertEqual(sum(c[2] == str(src) for c in commands), 6)
            self.assertEqual(len(result["gff_checks"]), 22)
            self.assertEqual(result["fasta_case"]["lowercase_bp"], 1)
            for m, arm in result["versions"][rt.NEW].items():
                self.assertTrue(arm["fdr"]["nested"])
                self.assertEqual(arm["copy_recall"]["all_plasmids"]["copy_2_3"]["tp"], 2)
                self.assertEqual(result["paired"][m]["full"]["all"]["tp"], 0)
            cp = self.args.checkpoint_dir / "fixture.json"
            self.assertEqual(rt.reuse_ok(cp, key), result)
            self.assertIsNone(rt.reuse_ok(cp, dict(key, threads=1)))
            self.assertEqual(rt.process(record, history, rules, self.args, key), result)
            self.assertEqual(len(commands), 22)
            with self.assertRaisesRegex(ValueError, "bad_checkpoint"):
                rt.store_ok(cp, key, dict(result, status="error"))
            self.assertEqual(rt.reuse_ok(cp, key), result)
            altered = json.loads(cp.read_bytes())
            altered["result"]["shuffle_seed"] += 1
            cp.write_text(json.dumps(altered))
            self.assertIsNone(rt.reuse_ok(cp, key))
            cp.write_text("{")
            self.assertIsNone(rt.reuse_ok(cp, key))

    def test_ten_record_driver_and_incomplete_run(self):
        # Feed the earlier arm back as an identity control in a temporary directory.
        # No mocked results can enter a real run or the repository's results folder.
        def stand_in(record, old, rules, args, key):
            versions = copy.deepcopy(old["versions"])
            for v in rt.audit.VERSIONS:
                for mode in rt.MODES:
                    source = old["paired"][mode]["copy_recall"]
                    versions[v][mode]["copy_recall"] = {g: rt.old_bins(source[g], v) for g in rt.GROUPS}
            versions[rt.NEW] = versions[rt.prior.NEW]
            pairs = {m: rt.contrast(versions[rt.prior.NEW][m], versions[rt.NEW][m]) for m in rt.MODES}
            n = record["plasmid_isolation"]["n_accessory_plasmids"]
            n_files = 2 * (3 + n + (n > 1) + 5 * bool(record["invariance"]))
            return dict(accession=record["accession"], status="ok", versions=versions,
                        control_sizes=old["control_sizes"], paired=pairs,
                        fasta_case=dict(lowercase_bp=0, mixed_case_mask_input=False),
                        gff_checks={str(i): dict(split_transcripts=0) for i in range(n_files)})

        def fail_last(*args):
            if args[0]["accession"] == self.archive[-1]["accession"]:
                return dict(accession=args[0]["accession"], status="hash_mismatch")
            return stand_in(*args)

        runtime = self.history["provenance"]["versions"][rt.prior.NEW]
        with patch.object(rt.prior, "verify_cli", return_value=dict(runtime, scansion=rt.NEW)) as cli, \
                patch.object(rt, "version", return_value="3.7.1"), patch("builtins.print"), \
                patch.object(rt.m1, "download_ncbi_assembly", side_effect=AssertionError), \
                patch.object(rt, "process", side_effect=stand_in) as step:
            self.assertEqual(rt.run(self.args), 0)
            cli.assert_called_once_with(self.args.scansion_173_bin.resolve(), "1.7.3")
            result = json.loads(self.args.out_json.read_bytes())
            self.assertEqual(result["mode"], rt.MODE)
            self.assertEqual((result["status"], result["n_ok"]), ("ok", 10))
            self.assertEqual(result["summary"]["gff_files_checked"], 138)
            for mode in rt.MODES:
                arms = result["summary"]["modes"][mode]
                self.assertEqual(arms[rt.prior.NEW], arms[rt.NEW])
                self.assertEqual(arms[rt.NEW]["isolation"]["n_singles"], 18)
                self.assertEqual([arms[v]["fdr"]["nested"] for v in rt.VERSIONS], [0, 3, 3])
                self.assertEqual(result["summary"]["invariance"][rt.NEW]["equal"], 18)
                self.assertTrue(all(row["paired"][mode]["full"]["all"]["f1"] == 0
                                    for row in result["genomes"]))
            step.side_effect = fail_last
            self.assertEqual(rt.run(self.args), 1)
            partial = json.loads(self.args.out_json.read_bytes())
            self.assertEqual((partial["status"], partial["n_ok"]), ("incomplete", 9))
            self.assertNotIn("summary", partial)

    def test_private_or_nonfinite_values_never_replace_receipt(self):
        p = self.args.out_json
        rt.prior.write_json(p, {"status": "running"})
        for value in [str(self.root), "x" + "@" + "example.invalid", float("nan"), float("inf")]:
            with self.assertRaises(ValueError):
                rt.prior.write_json(p, {"detail": value})
            self.assertEqual(json.loads(p.read_bytes()), {"status": "running"})
        self.assertEqual(rt.reason(ValueError(str(self.root))), "ValueError")


if __name__ == "__main__":
    unittest.main(verbosity=2)
