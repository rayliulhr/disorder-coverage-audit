"""Reduce matched private scores to counts for the locked human audit."""
from collections import defaultdict
from pathlib import Path
import csv
import json
import sys

from verify_exports import DATA, CAP, load_cohort, match, reconstruct, require, sha256

SIZES = (256, 512, 768, CAP)


def read_annotations(cache):
    raw = (cache / "all.tsv").read_bytes()
    require(sha256(raw).hexdigest() == (DATA / "disprot.sha256").read_text().split()[0], "release")
    grouped = defaultdict(list)
    for r in csv.DictReader(raw.decode().splitlines(), delimiter="\t"):
        if r["ncbi_taxon_id"] == "9606" and (
            r["term"] == "IDPO:0000002" or r["term_namespace"] == "Molecular function"
        ):
            grouped[r["acc"]].append(r)
    return grouped


def extract(entry, rows, locked):
    seq = entry["sequence"]
    d, f, iup = set(), set(), set()
    for r in rows:
        start, end = int(r["start"]) - 1, int(r["end"])
        require(0 <= start < end <= len(seq) and seq[start:end] == r["region_sequence"], "coordinates")
        if r["term"] == "IDPO:0000002":
            d.update(range(start, end))
        if r["term_namespace"] == "Molecular function":
            f.update(range(start, end))
    target = d & f
    track = entry["prediction-disorder-iups"]
    for a, b in track["regions"]:
        require(1 <= a <= b <= len(seq), "IUPred coordinates")
        iup.update(range(a - 1, b))
    require(len(iup) == track["content_count"], "IUPred count")
    p = [round(v * 100, 6) for v in entry["prediction-plddt-alphafold"]["scores"]]
    require(len(p) == len(seq) and all(0 <= x <= 100 for x in p), "confidence")
    for key, subset in [("All", target), ("Rest", d - f)]:
        require([sum(p[i] >= t for i in subset) for t in range(0, 100, 5)]
                == locked["counts"].get(key, [0] * 20), "annotation drift")
    return target, d - f, iup, p


def counts(acc, entry, masks, scores):
    target, rest, iup, p = masks
    native, merged, left, right = (x[acc] for x in scores)
    row = dict(acc=acc, length=len(p), returned=len(native),
               target=len(target), target_returned=sum(i < len(native) for i in target),
               rest=len(rest), rest_dr=sum(merged[i] > .5 for i in rest))
    for key, high in (("ge70", True), ("lt70", False)):
        select = [i for i in target if (p[i] >= 70) == high]
        row[key] = len(select)
        row[key + "_dr"] = sum(merged[i] > .5 for i in select)
        row[key + "_iup"] = sum(i in iup for i in select)
        row[key + "_both"] = sum(i in iup and merged[i] > .5 for i in select)
    for name, v in (("left", left), ("right", right)):
        row[name + "_dr"] = sum(v[i] > .5 for i in target)
    return row


def contexts(cohort, native, path):
    slices = {(k, n): e["sequence"][511 - n // 2:511 + n // 2]
              for k, e in cohort.items() if e["length"] > CAP for n in SIZES[:-1]}
    scores = match(slices, [path])
    for acc, e in cohort.items():
        if e["length"] <= CAP:
            continue
        cores = {}
        for n in SIZES:
            v = native[acc] if n == CAP else scores[acc, n]
            cores[n] = v[n // 2 - 64:n // 2 + 64]
            require(len(cores[n]) == 128, "core length")
        for n, v in cores.items():
            ref = cores[CAP]
            yield dict(acc=acc, context=n, n=len(v), mean_score=f"{sum(v) / len(v):.10f}",
                       gt40=sum(x > .4 for x in v), gt50=sum(x > .5 for x in v),
                       gt60=sum(x > .6 for x in v), middle64=sum(x > .5 for x in v[32:96]),
                       gained_vs_1022=sum(x > .5 >= y for x, y in zip(v, ref)),
                       lost_vs_1022=sum(x <= .5 < y for x, y in zip(v, ref)))


def save(path, rows):
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(cache, folder, dest):
    data = load_cohort(cache)
    annotations = read_annotations(cache)
    rows = json.loads((DATA / "snapshot.json").read_text())["proteins"]
    native, merged, left, right, stats = reconstruct(data, folder)
    require(stats["max_prefix_delta"] == 0, "prefix differs, review version and alignment")
    records = []
    for r in rows:
        k = r["acc"]
        masks = extract(data[k], annotations[k], r)
        records.append(counts(k, data[k], masks, (native, merged, left, right)))
    checks = list(contexts(data, native, folder / "context.json"))
    dest.mkdir(exist_ok=True)
    save(dest / "coverage.csv", records)
    save(dest / "context.csv", checks)
    save(dest / "overlap.csv", [stats])


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
