"""Cross-check FUS against a pinned public experimental-coordinate atlas."""

import csv, json, hashlib
import numpy as np
from fetch import CACHE, ROOT, records, get
from prepare import mask, write

REV = "8a86bbb35aaed818aa43433cc2d8e69fe251e96b"
URL = f"https://raw.githubusercontent.com/rayliulhr/fus-structure-atlas/{REV}/results/residues.csv"


def main():
    raw = get(URL, CACHE / "atlas.csv")
    print("Atlas SHA256", hashlib.sha256(raw).hexdigest())
    rows = [
        r
        for r in csv.DictReader(raw.decode().splitlines())
        if r["accession"] == "P35637"
    ]
    assert [int(r["position"]) for r in rows] == list(range(1, 527))
    observed = np.array([int(r["observed"]) == 1 for r in rows])
    atlas = np.array([float(r["plddt"]) for r in rows])
    scores = (
        np.array(
            json.loads((CACHE / "P35637.json").read_text())[
                "prediction-plddt-alphafold"
            ]["scores"]
        )
        * 100
    )
    assert np.max(abs(atlas - scores)) < 0.051
    high = scores >= 70
    assert np.array_equal(high, atlas >= 70)
    ann = records()["P35637"]
    dr = [r for r in ann if r["term"] == "IDPO:0000002"]
    mf = [r for r in ann if r["term_namespace"] == "Molecular function"]
    short = [r for r in mf if int(r["end"]) - int(r["start"]) < 50]
    alt = [r for r in dr if r["ec"] not in {"ECO:0006220", "ECO:0006224"}]
    out = []
    for label, a, b in [
        ("All", dr, mf),
        ("Short", dr, short),
        ("Alternative disorder evidence", alt, mf),
    ]:
        span = mask(526, a) & mask(526, b)
        out.append(
            dict(
                scope=label,
                positions=span.sum(),
                high_observed=(span & high & observed).sum(),
                high_unobserved=(span & high & ~observed).sum(),
                low_observed=(span & ~high & observed).sum(),
                low_unobserved=(span & ~high & ~observed).sum(),
            )
        )
    write(ROOT / "results/fus.csv", out)


if __name__ == "__main__":
    main()
