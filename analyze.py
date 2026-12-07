"""Offline coverage audit. One observation per protein in every comparison."""

import json

import numpy as np
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from prepare import DATA, ROOT, write

OUT = ROOT / "results"
SEED = 413
BOOT = 4000


def components(rows):
    """Transitive closure over shared references OR UniRef50 membership."""
    parent = {}

    def root(x):
        parent.setdefault(x, x)
        while x != parent[x]:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for r in rows:
        for key in [r["group"], *r["references"]]:
            parent[root(key)] = root(r["acc"])
    return np.array([root(r["acc"]) for r in rows])


def interval(values, groups):
    """Cluster percentile interval for a protein-weighted mean, retaining cluster sizes."""
    _, g = np.unique(groups, return_inverse=True)
    counts = np.bincount(g)
    sums = np.bincount(g, weights=values)
    sample = np.random.default_rng(SEED).integers(len(counts), size=(BOOT, len(counts)))
    return np.quantile(sums[sample].sum(1) / counts[sample].sum(1), [0.025, 0.975])


def share(r, k, j):
    c = r["counts"][k]
    return c[j] / c[0]


def curves(rows, groups, cuts):
    output = []
    for key in [
        "All",
        "Protein binding",
        "RNA binding",
        "Condensate scaffold",
        "FUS",
        "Whole",
        "Short",
        "Alternative disorder evidence",
        "Distinct references",
    ]:
        use = [
            i
            for i, r in enumerate(rows)
            if (r["acc"] == "P35637" if key == "FUS" else key in r["counts"])
        ]
        k = "All" if key == "FUS" else key
        for j, t in enumerate(cuts):
            vals = np.array([share(rows[i], k, j) for i in use])
            lo, hi = interval(vals, groups[use])
            pooled = sum(rows[i]["counts"][k][j] for i in use) / sum(
                rows[i]["counts"][k][0] for i in use
            )
            output.append(
                dict(
                    cohort=key,
                    threshold=t,
                    n=len(use),
                    mean=vals.mean(),
                    lo=lo if len(use) > 1 else "",
                    hi=hi if len(use) > 1 else "",
                    zero=(vals == 0).mean(),
                    pooled=pooled,
                    clusters=len(set(groups[use])),
                )
            )
    return output


def paired(rows, groups, j):
    out = []
    for a, b in [
        ("All", "Whole"),
        ("All", "Rest"),
        ("Short", "Broad only"),
        ("Short 25", "Broad only 25"),
        ("Short 100", "Broad only 100"),
        ("Condensate scaffold", "Other than scaffold"),
        ("Alternative disorder evidence", "All"),
        ("Distinct references", "All"),
    ]:
        use = [i for i, r in enumerate(rows) if {a, b} <= r["counts"].keys()]
        x, y = [np.array([share(rows[i], k, j) for i in use]) for k in (a, b)]
        lo, hi = interval(x - y, groups[use])
        out.append(
            dict(
                first=a,
                second=b,
                n=len(use),
                first_mean=x.mean(),
                second_mean=y.mean(),
                difference=(x - y).mean(),
                lo=lo,
                hi=hi,
            )
        )
    return out


def models(rows, groups, j, outside=False):
    # The task estimates coverage when only coarse summaries are available.
    # Whole-chain summaries include the target span. This is a proxy audit.
    y = np.array([share(r, "All", j) for r in rows])
    whole = np.array([share(r, "Whole", j) for r in rows])
    meta = np.array(
        [
            [
                np.log(r["length"]),
                r["disorder"] / r["length"],
                r["counts"]["All"][0] / r["length"],
                r["terminal"],
                r["runs"],
                np.log1p(r["records"]),
            ]
            for r in rows
        ]
    )
    coarse = np.column_stack([whole, [r["mean_score"] / 100 for r in rows]])
    if outside:
        # Exclude every target position from both confidence summaries.
        coarse = np.array(
            [
                [
                    (r["counts"]["Whole"][j] - r["counts"]["All"][j])
                    / (r["length"] - r["counts"]["All"][0]),
                    r["outside_mean"] / 100,
                ]
                for r in rows
            ]
        )
    full = np.column_stack([meta, coarse])
    pred = (
        {"Whole fraction": whole.copy()}
        if not outside
        else {"Outside fraction": coarse[:, 0].copy()}
    )
    fold = np.full(len(y), -1)
    for i, (tr, te) in enumerate(GroupKFold(5).split(meta, y, groups)):
        assert set(groups[tr]).isdisjoint(groups[te])
        fold[te] = i
        for name, v in [
            ("Train mean", y[tr].mean()),
            ("Train median", np.median(y[tr])),
        ]:
            pred.setdefault(name, np.empty(len(y)))[te] = v
        for name, x in [
            ("Metadata", meta),
            ("Outside summaries" if outside else "Whole summaries", coarse),
            ("Combined", full),
        ]:
            algorithms = {
                "Ridge": make_pipeline(StandardScaler(), Ridge(alpha=5)),
                "Forest": RandomForestRegressor(
                    n_estimators=250, min_samples_leaf=8, random_state=SEED, n_jobs=1
                ),
            }
            for model, est in algorithms.items():
                z = est.fit(x[tr], y[tr]).predict(x[te]).clip(0, 1)
                pred.setdefault(name + " / " + model, np.empty(len(y)))[te] = z
    assert min(fold) >= 0
    metrics = []
    ref = abs(pred["Metadata / Forest"] - y)
    for name, z in pred.items():
        err = abs(z - y)
        lo, hi = interval(err - ref, groups)
        metrics.append(
            dict(
                model=name,
                mae=err.mean(),
                rmse=np.mean((z - y) ** 2) ** 0.5,
                bias=(z - y).mean(),
                mae_delta=(err - ref).mean(),
                lo=lo,
                hi=hi,
            )
        )
    held = [
        dict(
            acc=r["acc"],
            component=groups[i],
            fold=fold[i],
            observed=y[i],
            **{name: z[i] for name, z in pred.items()},
        )
        for i, r in enumerate(rows)
    ]
    return metrics, held


def main():
    OUT.mkdir(exist_ok=True)
    data = json.loads((DATA / "snapshot.json").read_text())
    rows, cuts = data["proteins"], data["thresholds"]
    groups = components(rows)
    j = cuts.index(70)
    write(OUT / "curves.csv", curves(rows, groups, cuts))
    write(OUT / "paired.csv", paired(rows, groups, j))
    metrics, held = models(rows, groups, j)
    write(OUT / "models.csv", metrics)
    write(OUT / "held_out.csv", held)
    # Compare both feature sets on exactly the same subset and splits.
    use = [i for i, r in enumerate(rows) if r["outside_mean"] is not None]
    subset = [rows[i] for i in use]
    checks = []
    for outside in (False, True):
        report, preds = models(subset, groups[use], j, outside)
        checks.extend(
            dict(scope="outside" if outside else "whole", n=len(use), **r)
            for r in report
        )
        write(OUT / ("subset_outside.csv" if outside else "subset_whole.csv"), preds)
    write(OUT / "ablation.csv", checks)
    print(len(rows), "proteins in", len(set(groups)), "components")


if __name__ == "__main__":
    main()
