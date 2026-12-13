"""Offline readback of the released counts, including paired cluster intervals."""
from collections import defaultdict
from pathlib import Path
import csv
import json
from statistics import mean
import numpy as np

from verify_exports import DATA, require

HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE / name).open() as stream:
        return [{k: v if k == "acc" else float(v) if k.startswith("mean") else int(v)
                 for k, v in row.items()} for row in csv.DictReader(stream)]


def clusters(rows):
    parent = {}

    def root(k):
        parent.setdefault(k, k)
        while k != parent[k]:
            k = parent[k]
        return k

    for r in rows:
        for k in [r["group"], *r["references"]]:
            parent[root(k)] = root(r["acc"])
    return {r["acc"]: root(r["acc"]) for r in rows}


def paired(delta, group):
    ids = [group[k] for k in delta]
    _, idx = np.unique(ids, return_inverse=True)
    sums = np.bincount(idx, weights=list(delta.values()))
    counts = np.bincount(idx)
    draw = np.random.default_rng(413).integers(len(counts), size=(4000, len(counts)))
    lo, hi = np.quantile(sums[draw].sum(1) / counts[draw].sum(1), [.025, .975])
    print(f"n={len(ids)} groups={len(sums)} difference={100*mean(delta.values()):.3f} pp "
          f"95% interval [{100*lo:.3f}, {100*hi:.3f}]")


def total(rows, key):
    return sum(x[key] for x in rows)


def run():
    original = json.loads((DATA / "snapshot.json").read_text())["proteins"]
    groups = clusters(original)
    require(len(set(groups.values())) == 405, "groups")
    cover = read("coverage.csv")
    require([x["acc"] for x in cover] == [x["acc"] for x in original], "accessions")
    for x, orig in zip(cover, original):
        require(x["ge70"] == orig["counts"]["All"][14] and
                x["target"] == orig["counts"]["All"][0] == x["ge70"] + x["lt70"], "target")
        require(x["length"] == orig["length"] and x["returned"] == min(1022, x["length"]), "length")
        require(0 <= x["rest_dr"] <= x["rest"] == orig["disorder"] - x["target"], "other disorder")
        for k in ("ge70", "lt70"):
            a, b, both = [x[k + suffix] for suffix in ("_dr", "_iup", "_both")]
            require(0 <= both <= min(a, b) and a + b - both <= x[k], "intersection")
    short = [x for x in cover if x["length"] <= 1022]
    long = [x for x in cover if x["length"] > 1022]
    require(len(short) == 380 and len(long) == 60, "length strata")
    for subset in (short, long, cover):
        print("Proteins", len(subset), "native scores", total(subset, "returned"),
              "target scored", total(subset, "target_returned"), "/", total(subset, "target"))
        for k in ("ge70", "lt70"):
            print(k, "total / DR / IUPred / both",
                  *[total(subset, k + s) for s in ("", "_dr", "_iup", "_both")])
        print("Target DR by earliest and latest window", total(subset, "left_dr"), total(subset, "right_dr"))
        use = [x for x in subset if x["rest"]]
        paired({x["acc"]: (x["ge70_dr"] + x["lt70_dr"]) / x["target"] -
                x["rest_dr"] / x["rest"] for x in use}, groups)
    records = read("context.csv")
    require(len(records) == 240, "context rows")
    by_size = defaultdict(dict)
    for r in records:
        require(r["n"] == 128 and 0 <= r["gt60"] <= r["gt50"] <= r["gt40"] <= 128, "thresholds")
        by_size[r["context"]][r["acc"]] = r
    require(set(by_size) == {256, 512, 768, 1022}, "input sizes")
    ref = by_size[1022]
    for n, d in sorted(by_size.items()):
        require(set(d) == {r["acc"] for r in long}, "context identity")
        for k, x in d.items():
            require(x["gt50"] - ref[k]["gt50"] == x["gained_vs_1022"] - x["lost_vs_1022"], "switches")
        print(n, "counts at .4 .5 .6, middle 64, gains, losses",
              *[total(d.values(), field) for field in ("gt40", "gt50", "gt60", "middle64",
                                                       "gained_vs_1022", "lost_vs_1022")],
              "mean", round(mean(v["mean_score"] for v in d.values()), 5))
    delta = {k: (v["gt50"] - ref[k]["gt50"]) / 128 for k, v in by_size[256].items()}
    print("More / same / fewer", *[sum(np.sign(v) == i for v in delta.values()) for i in (1, 0, -1)])
    print("Higher mean score", sum(v["mean_score"] > ref[k]["mean_score"] for k, v in by_size[256].items()))
    paired(delta, groups)
    print("Independent rerun of first 1022 and window overlaps", read("overlap.csv"))


if __name__ == "__main__":
    run()
