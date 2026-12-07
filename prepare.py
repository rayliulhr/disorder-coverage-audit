"""Reduce public source records to coverage counts. No sequences in the snapshot."""

import csv
import hashlib
import json
from collections import Counter

import numpy as np

from fetch import CACHE, ROOT, records

TERMS = {
    "GO:0005515": "Protein binding",
    "GO:0003723": "RNA binding",
    "GO:0140693": "Condensate scaffold",
}
CUTS = list(range(0, 100, 5))
DATA = ROOT / "data"


def write(path, rows):
    with path.open("w", newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def mask(length, rows):
    m = np.zeros(length, bool)
    for r in rows:
        a, b = int(r["start"]), int(r["end"])
        if not 1 <= a <= b <= length:
            raise ValueError("coordinate range")
        m[a - 1 : b] = True
    return m


def matches(seq, r):
    a, b = int(r["start"]), int(r["end"])
    return 1 <= a <= b <= len(seq) and seq[a - 1 : b] == r["region_sequence"]


def counts(scores, m):
    return [int(np.count_nonzero(scores[m] >= c)) for c in CUTS]


def reduce_one(acc, rows, entry):
    if entry.get("acc") != acc or str(entry.get("ncbi_taxon_id")) != "9606":
        return "identity"
    seq = entry["sequence"]
    n = len(seq)
    if not all(matches(seq, r) for r in rows):
        return "interval sequence mismatch"
    values = entry.get("prediction-plddt-alphafold", {}).get("scores", [])
    if not values or len(values) != n or None in values:
        return "no complete scores"
    s = np.asarray(values, float)
    if not np.all((0 <= s) & (s <= 1)):
        return "invalid scores"
    if not entry.get("uniref50"):
        return "missing group"
    s = np.round(100 * s, 6)
    dr = [r for r in rows if r["term"] == "IDPO:0000002"]
    mf = [r for r in rows if r["term_namespace"] == "Molecular function"]
    d = mask(n, dr)
    f = mask(n, mf)
    both = d & f
    if not both.any():
        return "no overlapping annotations"
    # Restrict the disorder evidence and function span separately.
    direct = mask(n, [r for r in dr if r["ec"] not in {"ECO:0006220", "ECO:0006224"}])
    short = mask(n, [r for r in mf if int(r["end"]) - int(r["start"]) < 50])
    independent = np.zeros(n, bool)
    for r in mf:
        independent |= mask(n, [r]) & mask(
            n,
            [
                q
                for q in dr
                if q["reference"].startswith("pmid:")
                and r["reference"].startswith("pmid:")
                and q["reference"] != r["reference"]
            ],
        )
    masks = {
        "All": both,
        "Rest": d & ~f,
        "Whole": np.ones(n, bool),
        "Alternative disorder evidence": direct & f,
        "Short": short & d,
        "Broad only": both & ~short,
        "Distinct references": independent,
    }
    for width in [25, 100]:
        local = mask(n, [r for r in mf if int(r["end"]) - int(r["start"]) < width])
        masks[f"Short {width}"] = local & d
        masks[f"Broad only {width}"] = both & ~local
    for term, label in TERMS.items():
        masks[label] = d & mask(n, [r for r in mf if r["term"] == term])
    if "Condensate scaffold" in masks:
        masks["Other than scaffold"] = both & ~masks["Condensate scaffold"]
    ix = np.flatnonzero(both)
    return dict(
        acc=acc,
        group=entry["uniref50"],
        length=n,
        disorder=int(d.sum()),
        runs=int(np.count_nonzero(np.diff(ix) > 1) + 1),
        terminal=float(np.minimum(ix, n - 1 - ix).mean() / n),
        references=sorted(set(r["reference"] for r in rows if r["reference"])),
        records=len(mf),
        mean_score=float(s.mean()),
        outside_mean=float(s[~both].mean()) if (~both).any() else None,
        counts={k: counts(s, m) for k, m in masks.items() if m.any()},
    )


def main():
    DATA.mkdir(exist_ok=True)
    snapshot = []
    ledger = []
    for acc, rows in records().items():
        path = CACHE / (acc + ".json")
        raw = path.read_bytes() if path.exists() else b""
        result = (
            reduce_one(acc, rows, json.loads(raw)) if raw else "unavailable response"
        )
        status = result if isinstance(result, str) else "included"
        ledger.append(
            dict(
                acc=acc,
                disprot=rows[0]["disprot_id"],
                status=status,
                sha256=hashlib.sha256(raw).hexdigest() if raw else "",
            )
        )
        if status == "included":
            snapshot.append(result)
    write(DATA / "sources.csv", ledger)
    (DATA / "snapshot.json").write_text(
        json.dumps(dict(thresholds=CUTS, proteins=snapshot), separators=(",", ":"))
        + "\n"
    )
    (DATA / "disprot.sha256").write_text(
        hashlib.sha256((CACHE / "all.tsv").read_bytes()).hexdigest() + "  all.tsv\n"
    )
    print(Counter(r["status"] for r in ledger))


if __name__ == "__main__":
    main()
