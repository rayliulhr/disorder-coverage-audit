"""Offline checks, including independent reconstruction of both headline endpoints."""

import csv, json, unittest
import numpy as np
from analyze import components, OUT
from prepare import DATA, mask, matches, counts


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f))


class Audit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = json.loads((DATA / "snapshot.json").read_text())["proteins"]
        cls.by = {r["acc"]: r for r in cls.rows}

    def test_boundaries_and_union(self):
        a = dict(start=1, end=2, region_sequence="AB")
        b = dict(start=2, end=4)
        self.assertTrue(matches("ABCD", a))
        self.assertFalse(matches("ZBCD", a))
        self.assertEqual(mask(4, [a, a, b]).tolist(), [True] * 4)
        with self.assertRaises(ValueError):
            mask(4, [dict(start=0, end=2)])
        self.assertEqual(counts(np.array([69.9, 70]), np.ones(2, bool))[14], 1)

    def test_transitive(self):
        rows = [
            dict(acc="a", group="X", references=["p"]),
            dict(acc="b", group="Y", references=["p"]),
            dict(acc="c", group="Y", references=[]),
            dict(acc="d", group="Z", references=[]),
        ]
        g = components(rows)
        self.assertEqual(g[0], g[2])
        self.assertNotEqual(g[2], g[3])

    def test_snapshot(self):
        ledger = table(DATA / "sources.csv")
        self.assertEqual(len(ledger), 467)
        self.assertEqual(
            {r["acc"] for r in ledger if r["status"] == "included"}, set(self.by)
        )
        self.assertEqual(len(self.by), 440)
        for r in self.rows:
            c = r["counts"]
            for v in c.values():
                self.assertEqual(len(v), 20)
                self.assertTrue(
                    v[0] > 0 and min(v) >= 0 and v == sorted(v, reverse=True)
                )
            self.assertEqual(c["All"][0] + c.get("Rest", [0])[0], r["disorder"])
            self.assertEqual(c["Whole"][0], r["length"])
            self.assertTrue(all(a <= b for a, b in zip(c["All"], c["Whole"])))

    def test_results(self):
        for row in table(OUT / "curves.csv"):
            k = row["cohort"]
            selection = self.rows
            if k == "FUS":
                selection = [self.by["P35637"]]
                k = "All"
            arrays = [r["counts"][k] for r in selection if k in r["counts"]]
            j = int(row["threshold"]) // 5
            self.assertEqual(len(arrays), int(row["n"]))
            self.assertAlmostEqual(
                float(row["mean"]), sum(a[j] / a[0] for a in arrays) / len(arrays)
            )
            self.assertAlmostEqual(
                float(row["zero"]), sum(a[j] == 0 for a in arrays) / len(arrays)
            )
        fus = self.by["P35637"]["counts"]
        self.assertEqual([fus["All"][0], fus["All"][14]], [507, 120])

    def test_holdouts(self):
        seen = {}
        held = table(OUT / "held_out.csv")
        self.assertEqual(len(held), len(self.by))
        for h in held:
            r = self.by[h["acc"]]
            for key in [r["group"], *r["references"]]:
                self.assertEqual(seen.setdefault(key, h["fold"]), h["fold"])
        for m in table(OUT / "models.csv"):
            self.assertAlmostEqual(
                float(m["mae"]),
                np.mean(
                    [abs(float(r["observed"]) - float(r[m["model"]])) for r in held]
                ),
            )

    def test_matched_ablation(self):
        a, b = [table(OUT / ("subset_" + s + ".csv")) for s in ("whole", "outside")]
        self.assertEqual(len(a), 411)
        self.assertEqual(
            [(r["acc"], r["fold"], r["observed"]) for r in a],
            [(r["acc"], r["fold"], r["observed"]) for r in b],
        )
        for h in b:
            c = self.by[h["acc"]]["counts"]
            self.assertAlmostEqual(
                float(h["Outside fraction"]),
                (c["Whole"][14] - c["All"][14]) / (c["Whole"][0] - c["All"][0]),
            )


if __name__ == "__main__":
    unittest.main()
