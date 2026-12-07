"""Fetch public annotation records. Cache stays outside the published snapshot."""

import csv
import json
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / ".cache"
URL = "https://www.disprot.org/api/search?release=2026_06&show_ambiguous=false&show_obsolete=false&format=tsv&namespace=all&get_consensus=false"
MOBI = "https://mobidb.org/api/download?acc={}&format=json"


def get(url, path):
    if path.exists():
        return path.read_bytes()
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=45) as stream:
                data = stream.read()
            if path.suffix == ".json":
                json.loads(data)
            path.write_bytes(data)
            return data
        except (OSError, ValueError):
            if attempt == 3:
                raise
            time.sleep(2**attempt)


def records():
    CACHE.mkdir(exist_ok=True)
    data = get(URL, CACHE / "all.tsv")
    groups = {}
    for r in csv.DictReader(data.decode().splitlines(), delimiter="\t"):
        if r["ncbi_taxon_id"] == "9606" and (
            r["term_namespace"] == "Molecular function" or r["term"] == "IDPO:0000002"
        ):
            groups.setdefault(r["acc"], []).append(r)
    return {
        k: v
        for k, v in sorted(groups.items())
        if any(r["term_namespace"] == "Molecular function" for r in v)
    }


def download(acc):
    try:
        get(MOBI.format(acc), CACHE / (acc + ".json"))
    except (OSError, ValueError) as exc:
        print(acc, exc, flush=True)


if __name__ == "__main__":
    cohort = records()
    print(len(cohort), flush=True)
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(download, cohort))
