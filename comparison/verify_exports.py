"""Validate private Neurosnap DR-BERT exports against this public human snapshot.

Use the frozen cohort only. Never write raw scores or sequences to the repository.
"""
from collections import defaultdict
from pathlib import Path
from hashlib import sha256
import csv
import json
import math
import sys

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
CAP = 1022


def require(ok, what):
    if not ok:
        raise ValueError(what)


def load_cohort(cache):
    rows = json.loads((DATA / "snapshot.json").read_text())["proteins"]
    with (DATA / "sources.csv").open() as stream:
        checks = {r["acc"]: r["sha256"] for r in csv.DictReader(stream) if r["status"] == "included"}
    require(len(rows) == len(checks) == 440, "cohort")
    out = {}
    for row in rows:
        acc = row["acc"]
        raw = (cache / (acc + ".json")).read_bytes()
        require(sha256(raw).hexdigest() == checks[acc], acc + " source drift")
        entry = json.loads(raw)
        require(entry["acc"] == acc and str(entry["ncbi_taxon_id"]) == "9606"
                and len(entry["sequence"]) == row["length"], acc + " identity")
        out[acc] = entry
    require(len(out) == len({x["sequence"] for x in out.values()}) == 440, "duplicate")
    return out


def windows(seq):
    n = math.ceil((len(seq) - CAP) / 800)
    if n <= 0:
        return
    for i in range(n + 1):
        start = i * (len(seq) - CAP) // n
        yield start, seq[start:start + CAP]


def match(expected, paths):
    by_sequence = {seq: key for key, seq in expected.items()}
    require(len(by_sequence) == len(expected), "ambiguous sequence")
    seen = {}
    for path in paths:
        for r in json.loads(path.read_text()):
            key = by_sequence.get(r["sequence"])
            require(key is not None and key not in seen, "unmapped or duplicate input")
            v = r["score"]
            require(len(v) == min(len(expected[key]), CAP), "unexpected returned length")
            require(all(type(t) in (int, float) and 0 <= t <= 1 for t in v), "invalid score")
            seen[key] = v
    require(seen.keys() == expected.keys(), "incomplete export")
    return seen


def reconstruct(cohort, folder):
    original = {k: v["sequence"] for k, v in cohort.items()}
    first = match(original, [folder / (name + ".json") for name in ("pilot", "a", "b", "c")])
    pieces = {(k, i): part for k, seq in original.items() for i, part in windows(seq)}
    require(len(pieces) == 131, "window count")
    segmented = match(pieces, [folder / "windows.json"])
    merged, left, right = {}, {}, {}
    stats = defaultdict(int)
    for acc, seq in original.items():
        if len(seq) <= CAP:
            merged[acc] = left[acc] = right[acc] = first[acc]
            continue
        obs = [[] for _ in seq]
        for i, part in windows(seq):
            for j, val in enumerate(segmented[acc, i]):
                obs[i + j].append(val)
        require(all(obs), "gap")
        left[acc] = [v[0] for v in obs]
        right[acc] = [v[-1] for v in obs]
        merged[acc] = [math.fsum(v) / len(v) for v in obs]
        for x, y in zip(first[acc], segmented[acc, 0]):
            stats["prefix_pairs"] += 1
            stats["prefix_changed_call"] += (x > .5) != (y > .5)
            stats["max_prefix_delta"] = max(stats["max_prefix_delta"], abs(x - y))
        for v in obs:
            if len(v) > 1:
                stats["overlap"] += 1
                stats["crossed"] += min(v) <= .5 < max(v)
    return first, merged, left, right, dict(stats)


if __name__ == "__main__":
    c = load_cohort(Path(sys.argv[1]))
    native, combined, _, _, stats = reconstruct(c, Path(sys.argv[2]))
    print("Native scores", sum(map(len, native.values())), "combined", sum(map(len, combined.values())))
    print(stats)
