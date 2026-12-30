"""Offline tests for the separate SCANSION 1.7.3 receipt and Figure 5."""
import copy
import json
import unittest
from pathlib import Path
from unittest.mock import patch

if __package__:
    from . import render_v173_followup as r
else:
    import render_v173_followup as r


class ThreeReleases(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.inputs = r.load_inputs()
        cls.data = r.summarise(cls.inputs)

    def reject(self, path, value, message):
        changed = copy.deepcopy(self.inputs[-1])
        node = changed
        for key in path[:-1]:
            node = node[key]
        node[path[-1]] = value
        with self.subTest(path=path), self.assertRaisesRegex(ValueError, message):
            r.summarise((*self.inputs[:-1], changed))

    def test_eight_pinned_inputs(self):
        read = Path.read_bytes
        self.assertEqual(len(r.PIN), 8)
        for name in r.PIN:
            target = r.ROOT / name

            def altered(path):
                return read(path) + (b"\n" if path == target else b"")

            with self.subTest(file=name), patch.object(Path, "read_bytes", altered), \
                    self.assertRaisesRegex(ValueError, "Digest mismatch"):
                r.load_inputs()

    def test_history_and_hash_records(self):
        self.reject(["provenance", "archived_v170_max_abs_diff"], 1e-15, "Run settings")
        self.reject(["n_ok"], 9, "Incomplete")
        for kind in ("gff", "fna"):
            self.reject(["genomes", 0, "hashes", kind, "v171_actual"], "0"*64, "Reference bytes")
        for v in r.VERSIONS[:2]:
            self.reject(["genomes", 0, "versions", v, "universal", "full", r.CH, "f1"],
                        .1, "Archived arm")
        d = self.data["inventory"]
        self.assertEqual([d["reference_hashes"], d["input_bp"], d["gff_cds_rows"]],
                         [20, 45447312, 302280])
        self.assertEqual([d["retained"], d["excluded_groups"], d["excluded_intervals"]],
                         [41329, 835, 908])

    def test_case_and_gff_inventory(self):
        self.reject(["genomes", 1, "fasta_case", "lowercase_bp"], 1, "Case")
        self.reject(["genomes", 1, "gff_checks"], {}, "GFF inventory")
        self.reject(["genomes", 0, "gff_checks", "scansion_universal", "split_transcripts"],
                    1, "GFF segments")
        self.reject(["genomes", 0, "versions", "1.7.3", "universal", "fdr", "n_calls", "0.10"],
                    0, "GFF row count")
        self.assertEqual([self.data[k] for k in ("gff_files_checked", "lowercase_bp",
                                                "split_transcripts_across_runs")], [138, 0, 0])

    def test_fdr_needs_multiset_differences(self):
        for m, label in zip(r.MODES, ("equal", "strict_inclusion"), strict=True):
            for v in r.VERSIONS:
                want = "not_nested" if v == "1.7.0" else label
                self.assertEqual(self.data["diagnostics"][m][v]["fdr_relations"], [want]*3)
                self.assertEqual(self.data["invariance"][v], {"comparisons": 18, "equal": 18})
        # Equal cardinalities can hide coordinate replacements.
        self.assertEqual(self.data["per_genome"][8]["universal"]["1.7.0"]["fdr"],
                         {"counts": [3088]*3, "losses": [2, 0], "relation": "not_nested"})
        self.reject(["genomes", 0, "versions", "1.7.3", "ab-initio", "fdr", "lost",
                     "0.01_to_0.05"], 1, "Nesting flag")
        self.reject(["genomes", 0, "versions", "1.7.3", "universal", "invariance",
                     "order_only", "jaccard"], .999, "Jaccard")

    def test_partition_and_influence(self):
        z = self.data["post_hoc_ge4_omit_largest"]
        self.assertEqual(z["omitted"], "GCF_000146165.2")
        for g, n, before, rem, after in (
                ("chromosome", 94, [90, 10, 49], 29, [26, 4, 25]),
                ("all_plasmids", 32, [29, 13, 25], 21, [18, 10, 19])):
            for v, t, left in zip(r.VERSIONS, before, after, strict=True):
                raw = self.data["modes"]["universal"][v]["copy_recall"][g]["copy_ge_4"]
                sub = z["by_mode"]["universal"][v][g]
                self.assertEqual((raw["n_ref"], raw["tp"], sub["n_ref"], sub["tp"]),
                                 (n, t, rem, left))
        c = self.data["modes"]["universal"]["1.7.3"]["copy_recall"]["all_plasmids"]
        self.assertEqual([c[b]["n_ref"] for b in r.BINS], [5016, 89, 32])
        self.assertEqual([c[b]["tp"] for b in r.BINS], [4643, 84, 25])
        self.reject(["genomes", 3, "versions", "1.7.3", "universal", "copy_recall",
                     "chromosome", "copy_ge_4", "n_ref"], 66, "Copy denominator")

    def test_p1_medians_and_eligibility(self):
        d = self.data["p1_change_173_minus_171"]
        for mode, acc, pp in [("ab-initio", "GCF_000014445.1", -1.35594),
                              ("universal", "GCF_003324715.1", .16967)]:
            self.assertEqual(d[mode]["paired"]["median"], 0)
            self.assertAlmostEqual(d[mode]["difference_of_medians"] * 100, pp, places=5)
            for v in r.VERSIONS[1:]:
                self.assertEqual(d[mode]["middle_two"][v][0]["accession"], acc)
        crosses = [x["accession"] for x in d["universal"]["per_assembly_change"]
                   if x["negative_switch"]]
        self.assertEqual(crosses, ["GCF_037023865.1"])
        inv = self.data["inventory"]
        self.assertEqual(inv["gc_all"], dict(n=4, n_ref=487))
        self.assertEqual(inv["gc_eligible"], dict(n=3, n_ref=477, minimum=20))
        self.reject(["genomes", 2, "paired", "ab-initio", "D_g", "P1", r.SINGLE],
                    0., "Paired change")
        self.reject(["genomes", 2, "versions", "1.7.3", "universal", "D_g", "P1", r.SINGLE],
                    0., "D_g")

    def test_contexts_and_controls(self):
        for mode, totals in (("universal", [4836, 4848, 4752]), ("ab-initio", [4768, 4772, 4512])):
            a = self.data["modes"][mode]
            self.assertEqual([a[v]["isolation"]["zero_singles"] for v in r.VERSIONS], [8, 0, 0])
            x = a["1.7.3"]["isolation"]
            self.assertEqual([x[k]["tp"] for k in r.prev.CONTEXTS], totals)
            self.assertEqual([x[k]["n_ref"] for k in r.prev.CONTEXTS], [5137]*3)
            self.assertEqual(x["pooled_minus_full_all"]["positive"], 8)
            self.assertEqual(x["pooled_minus_full_multi"]["n"], 6)
            self.assertEqual(a["1.7.1"]["controls"], a["1.7.3"]["controls"])
        self.reject(["genomes", 0, "versions", "1.7.3", "universal", "isolated",
                     "zero_singles"], 5, "Isolation output")
        self.reject(["summary", "modes", "ab-initio", "1.7.3", "controls",
                     "spiked_shuf_calls"], 0, "Stored summary")

    def test_offline_bytes(self):
        docs = r.render(self.data)
        self.assertEqual(set(docs), {r.SUMMARY, r.FIGURE})
        self.assertEqual(json.loads(docs[r.SUMMARY]), self.data)
        for name, blob in docs.items():
            self.assertTrue(blob == (r.ROOT / name).read_bytes(), name)


if __name__ == "__main__":
    unittest.main(verbosity=2)
