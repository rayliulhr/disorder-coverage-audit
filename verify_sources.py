"""Check fresh downloads against the published receipt before rebuilding."""

import csv, hashlib
from fetch import CACHE, ROOT


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else ""


if __name__ == "__main__":
    d = ROOT / "data"
    if digest(CACHE / "all.tsv") != (d / "disprot.sha256").read_text().split()[0]:
        raise SystemExit("DisProt source changed or missing")
    with (d / "sources.csv").open() as stream:
        changed = [
            r["acc"]
            for r in csv.DictReader(stream)
            if digest(CACHE / (r["acc"] + ".json")) != r["sha256"]
        ]
    if changed:
        raise SystemExit(
            f"{len(changed)} responses differ or are missing. First ten: {changed[:10]}"
        )
    print("Source bytes and availability match the snapshot.")
