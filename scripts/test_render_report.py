"""Fast offline regression tests for the archived reporting layer only."""
import unittest
from collections import Counter
from pathlib import Path
from unittest.mock import patch

if __package__:
    from . import render_report as report
else:
    import render_report as report


class ArchivedReport(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.s = report.summarise()

    def test_exact_sign_reference(self):
        self.assertEqual(report.sign_p(8, 2), 112 / 1024)
        self.assertEqual(report.sign_p(1, 8), 20 / 512)
        self.assertIsNone(report.sign_p(0, 0))
        self.assertEqual(report.describe([1, -1, 0, 0])["exact_p"], 1)

    def test_every_input_pinned(self):
        read = Path.read_bytes
        for rel in report.INPUTS:
            target = report.ROOT / rel

            def corrupt(path):
                return read(path) + (b" " if path == target else b"")

            with self.subTest(rel=rel), patch.object(Path, "read_bytes", corrupt):
                with self.assertRaisesRegex(ValueError, "Frozen input changed"):
                    report.load_inputs()

    def test_verdict_is_checked(self):
        inputs = report.load_inputs()
        inputs[-1]["P2"]["callers"]["scansion_universal"]["verdict"] = "UNRESOLVED"
        with patch.object(report, "load_inputs", return_value=inputs):
            with self.assertRaisesRegex(ValueError, "P2 verdict"):
                report.summarise()

    def test_different_denominators(self):
        for mode, higher in zip(report.MODES, (6, 4)):
            d = self.s["isolation"][mode]
            self.assertEqual((d["zero"], d["total"]), (8, 18))
            self.assertEqual((d["all_higher"], d["all_n"]), (higher, 10))
            self.assertEqual((d["multi_higher"], d["multi_n"]), (higher, 6))
        self.assertEqual(self.s["audit"]["identical_multisets"], 18)

    def test_all_omissions(self):
        for mode, frequencies in (
            ("universal", {0.0703125: 8, 0.0390625: 1, 0.0078125: 1}),
            ("ab-initio", {0.0390625: 9, 0.00390625: 1}),
        ):
            rows = self.s["P2"][mode]["leave_one_out_post_hoc"]
            self.assertEqual([r["omitted"] for r in rows], self.s["genome_order"])
            self.assertTrue(all(r["median"] > 0 and r["n"] == 9 for r in rows))
            self.assertEqual(Counter(r["exact_p"] for r in rows), frequencies)

    def test_scoring_and_decisions(self):
        p3, p4 = self.s["P3"], self.s["P4"]
        self.assertEqual((p3["eligible"], p3["verdict"]), (2, "NOT EVALUABLE"))
        self.assertEqual((p4["qualifying"], p4["scorable"], p4["verdict"]), (0, 7, "NOT SUPPORTED"))
        self.assertEqual(self.s["parity"]["cv_fits_excluding_copies"], 435)
        s = self.s["vanilla_sensitivity"]
        for key, total in zip(report.CV[:2], (-14991.44, -14952.97)):
            self.assertAlmostEqual(s[key]["total_nats"], total, places=2)
            self.assertGreater(sum(s[key]["folds_nats"][:-1]), 0)
        self.assertAlmostEqual(s[report.CV[3]]["total_nats"], 778.07, places=2)
        r = next(t for t in p4["datasets"] if t["dataset_id"] == "Rickettsia_CoreGenome")
        col = r["quartets_all_leaves"]["collapsed095"]
        self.assertEqual((col["discordant"], col["joint"], col["evaluated"]), (668, 19694, 20000))


if __name__ == "__main__":
    unittest.main()
