"""Regression checks for the frozen results. No job, account or network required."""
from pathlib import Path
import json
import tempfile
import unittest
from check import read, total, run
from verify_exports import match, windows


class Checks(unittest.TestCase):
    def test_coverage(self):
        run()
        rows = read("coverage.csv")
        self.assertEqual([total(rows, k) for k in ("length","returned","target","target_returned")],
                         [259749, 233649, 41785, 39031])
        short = [x for x in rows if x["length"] == x["returned"]]
        self.assertEqual([total(short, k + s) for k in ("ge70","lt70")
                          for s in ("","_dr","_iup","_both")],
                         [8445,2331,2373,1295,25033,11813,16371,9740])
        self.assertEqual([total(rows, k) for k in ("ge70_dr", "lt70_dr")], [2339, 12073])
        self.assertEqual(read("overlap.csv"), [dict(prefix_pairs=61320, prefix_changed_call=0,
                                                    max_prefix_delta=0, overlap=45508, crossed=571)])

    def test_matched(self):
        rows = read("context.csv")
        for w, count in zip((256, 512, 768, 1022), (3235, 1324, 401, 250)):
            sub = [r for r in rows if r["context"] == w]
            self.assertEqual((total(sub, "n"), total(sub, "gt50")), (7680, count))
            self.assertEqual(total(sub, "lost_vs_1022"), 0)
        self.assertEqual(sum(x["gained_vs_1022"] > 0 for x in rows if x["context"] == 256), 35)

    def test_offsets(self):
        for size in (1022,1023,1822,1823,2442):
            spans = list(windows("x" * size))
            if size <= 1022:
                self.assertEqual(spans, [])
            else:
                self.assertEqual(set().union(*(set(range(i, i + len(s))) for i,s in spans)),
                                 set(range(size)))

    def test_export_integrity(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "input.json"
            good = dict(sequence="abc", score=[.1, .5, .7])
            for bad in ([], [good, good], [dict(good, score=[.2])], [dict(good, sequence="xyz")],
                        [dict(good, score=[.2, .3, 1.01])], [dict(good, score=[.2, None, .3])]):
                path.write_text(json.dumps(bad))
                with self.assertRaises(ValueError):
                    match({"A":"abc"}, [path])
            path.write_text(json.dumps([good]))
            self.assertEqual(match({"A":"abc"}, [path]), {"A":[.1,.5,.7]})


if __name__ == "__main__":
    unittest.main()
