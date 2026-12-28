"""Offline numerical and negative controls for the longitudinal follow-up."""
import copy
import json
import unittest
from pathlib import Path
from unittest.mock import patch

if __package__:
    from . import render_v171_followup as report
else:
    import render_v171_followup as report


class FollowUp(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.inputs = report.load_inputs()
        cls.data = report.summarise(cls.inputs)

    def test_pins_include_runners(self):
        read = Path.read_bytes
        for name in report.INPUTS:
            target = report.ROOT / name

            def change(path):
                return read(path) + (b" " if path == target else b"")

            with self.subTest(name=name), patch.object(Path, "read_bytes", change):
                with self.assertRaisesRegex(ValueError, "Digest mismatch"):
                    report.load_inputs()

    def reject(self, path, value, message):
        spec, old, run = self.inputs
        changed = copy.deepcopy(run)
        node = changed
        for key in path[:-1]:
            node = node[key]
        node[path[-1]] = value
        with self.assertRaisesRegex(ValueError, message):
            report.summarise((spec, old, changed))

    def test_replay_and_input_guards(self):
        self.reject(["mode"], "different", "Run status")
        self.reject(["n_ok"], 9, "Run status")
        self.reject(["max_abs_diff"], 1e-15, "Run status")
        for k in ("fna", "gff"):
            self.reject(["genomes", 0, "hashes", k, "actual"], "0"*64, "Reference hash")
        self.reject(["genomes", 0, "versions", report.OLD, "universal", "controls",
                     "spiked_shuf_calls"], 7, "Archived controls")
        self.reject(["genomes", 0, "parity", "max_abs_f1_diff"], 0.003, "Reported parity")

    def test_independent_reconstruction(self):
        first = ["genomes", 0, "versions", report.NEW, "universal"]
        self.reject(first + ["full", "primary_chr", "f1"], 0.02, "f1")
        self.reject(first + ["D_g", "P1", "pyrodigal_single"], 0.5, "Relative F1")
        self.reject(first + ["isolated", "zero_singles"], 2, "Zero counts")
        self.reject(first + ["invariance", "order_only", "jaccard"], 0.0, "Jaccard")
        self.reject(first + ["fdr", "lost", "0.01_to_0.05"], 1, "Nesting flag")
        self.reject(["summary", "modes", "universal", report.NEW, "isolation",
                     "pooled_minus_full_all", "positive"], 7, "positive")

    def test_copy_checks(self):
        root = ["genomes", 3, "paired", "universal", "copy_recall", "chromosome", "copy_ge_4"]
        self.reject(root + ["lost"], 0, "paired transitions")
        self.reject(root + ["n_ref"], 42, "Copy bins differ")
        for group, den, hits in (("chromosome", 94, (90, 10)), ("all_plasmids", 32, (29, 13))):
            r = self.data["modes"]["universal"]["copy_recall"][group]["copy_ge_4"]
            self.assertEqual((r["tp_170"], r["tp_171"]), hits)
            self.assertEqual((r["n_ref"], r["genome_deltas"]["n"]), (den, 5))
        outside = self.data["post_hoc_universal_ge4"]["remaining"]
        self.assertEqual(outside["chromosome"]["recall_171"], 4/29)
        self.assertEqual(outside["all_plasmids"]["recall_171"], 10/21)

    def test_assembly_and_locus_denominators(self):
        for mode, before, after, gain in (("universal", 4340, 4831, 491), ("ab-initio", 4218, 4768, 550)):
            t = self.data["modes"][mode]
            for v, expected, zeros, eligible in ((report.OLD, before, 8, 6), (report.NEW, after, 0, 10)):
                x = t[v]["isolation"]
                self.assertEqual((x["zero_singles"], x["n_singles"]), (zeros, 18))
                self.assertEqual(x["single_plasmid_pooled"]["recall"], expected/5137)
                self.assertEqual(x["pooled_minus_full_all"]["n"], 10)
                self.assertEqual(x["pooled_minus_full_nonzero"]["n"], eligible)
                self.assertEqual(x["pooled_minus_full_multi"]["n"], 6)
            self.assertAlmostEqual(t["isolation_deltas"]["pooled_recall"]["single_plasmid_pooled"],
                                   gain / 5137)
        delta = self.data["modes"]["universal"]["D_g"]["P1"]["pyrodigal_single"]
        self.assertLess(delta["paired_delta"]["median"], 0)
        self.assertGreater(delta[report.NEW]["median"] - delta[report.OLD]["median"], 0)

    def test_diagnostics(self):
        for v, count in ((report.OLD, 0), (report.NEW, 3)):
            inv = self.data["invariance"][v]
            self.assertEqual((inv["equal"], inv["comparisons"]), (18, 18))
            for t in self.data["modes"].values():
                self.assertEqual(t[v]["fdr"], dict(checked=3, nested=count))
        values = [g["universal"]["fdr"][report.NEW] for g in self.data["per_genome"]
                  if g["universal"]["fdr"][report.NEW]]
        self.assertEqual(len(values), 3)
        self.assertTrue(all(len(set(f["n_calls"].values())) == 1 for f in values))
        self.assertEqual(self.data["modes"]["ab-initio"]["control_deltas"]["spiked_intergenic_calls"], -20)

    def test_archived_outputs(self):
        # A fresh process can also run the same byte check with --check.
        rendered = report.render(self.data)
        self.assertEqual(set(rendered), {report.SUMMARY, report.FIGURE})
        for name, blob in rendered.items():
            self.assertTrue(blob == (report.ROOT / name).read_bytes(), name)
        self.assertEqual(json.loads(rendered[report.SUMMARY])["mode"], report.MODE)


if __name__ == "__main__":
    unittest.main(verbosity=2)
