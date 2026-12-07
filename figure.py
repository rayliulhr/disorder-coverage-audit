"""Render the benchmark figure from summary statistics, without network access."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

RESULTS = Path(__file__).resolve().parent / "results"
INK = "#142d41"
MUTED = "#465e6b"
RULE = "#dce5e8"
STYLES = {
    "All": (INK, "-", "All proteins"),
    "Protein binding": ("#007f78", (0, (6, 2)), "Protein binding"),
    "RNA binding": ("#80519d", (0, (3, 1)), "RNA binding"),
    "Condensate scaffold": ("#bc5719", (0, (6, 2, 1, 2)), "Condensate scaffold"),
    "FUS": ("#4265b1", (0, (1, 1)), "FUS"),
}


def read_curves(path):
    curves = {name: {} for name in STYLES}
    with path.open(encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            if row["cohort"] not in curves:
                continue
            series = curves[row["cohort"]]
            threshold = float(row["threshold"])
            if threshold in series:
                raise ValueError(f"Repeated cutoff in {row['cohort']}")
            series[threshold] = row
    for name, series in curves.items():
        if 70 not in series:
            raise ValueError(f"Missing cutoff 70 for {name}")
    return curves


def render(curves, path):
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
            "axes.edgecolor": RULE,
        }
    )
    fig = plt.figure(figsize=(12, 6.5), facecolor="white")
    fig.text(
        0.047,
        0.924,
        "What survives an AlphaFold confidence cutoff?",
        size=21,
        weight="bold",
    )
    fig.text(
        0.048,
        0.869,
        "Coverage measures how much of each functionally annotated disordered span passes the cutoff. Each protein counts equally.",
        size=11,
        color=MUTED,
    )
    fig.text(0.048, 0.767, "Mean coverage across cutoffs", size=14, weight="bold")
    fig.text(0.551, 0.767, "At a pLDDT cutoff of 70", size=14, weight="bold")

    ax = fig.add_axes([0.092, 0.335, 0.398, 0.375])
    ax.set(xlim=(0, 100), ylim=(-0.015, 1.015), xlabel="Minimum pLDDT")
    ax.set_xticks([0, 20, 40, 60, 70, 80, 100])
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
    ax.grid(axis="y", color=RULE, lw=0.8)
    ax.tick_params(length=0, pad=7)
    ax.axvline(70, color=MUTED, lw=1.1, ls=(0, (3, 3)))
    for name, (color, style, label) in STYLES.items():
        series = curves[name]
        x = sorted(series)
        y = [float(series[t]["mean"]) for t in x]
        if name == "All":
            ax.fill_between(
                x,
                [float(series[t]["lo"]) for t in x],
                [float(series[t]["hi"]) for t in x],
                color="#bccdd5",
                alpha=0.58,
                lw=0,
            )
        ax.plot(
            x,
            y,
            color=color,
            ls=style,
            lw=2.6 if name == "All" else 2,
            label=label,
            zorder=4 if name == "All" else 3,
        )
        ax.scatter(
            70,
            float(series[70]["mean"]),
            color=color,
            s=32,
            edgecolors="white",
            zorder=5,
        )
    ax.legend(
        loc="upper left",
        bbox_to_anchor=(-0.105, -0.28),
        frameon=False,
        borderaxespad=0,
        ncol=2,
        handlelength=3,
        columnspacing=1.5,
    )

    # Independent bars keep the two denominators visible, even when they coincide.
    table = fig.add_axes([0.55, 0.15, 0.42, 0.57])
    table.set(xlim=(0, 1), ylim=(-0.65, 5.25))
    table.axis("off")
    for x, label in [
        (0, "Group"),
        (0.46, "Mean\ncoverage"),
        (0.76, "Proteins with\nzero coverage"),
    ]:
        table.text(x, 4.82, label, color=MUTED, va="bottom", size=10)
    table.axhline(4.66, color=RULE)
    for i, (name, (color, _, label)) in enumerate(STYLES.items()):
        row = curves[name][70]
        y = 4 - i
        if name == "FUS":
            table.axhline(0.54, color=RULE)
        table.text(0, y + 0.13, label, weight="bold", color=color, va="center")
        table.text(
            0,
            y - 0.20,
            "Single example" if name == "FUS" else f"{int(row['n']):,} proteins",
            size=9,
            color=MUTED,
            va="center",
        )
        for x, field in [(0.46, "mean"), (0.76, "zero")]:
            value = float(row[field])
            display = f"{value:.1%}"
            if name == "FUS" and field == "zero":
                display = "Yes" if value == 1 else "No"
            table.text(x, y + 0.13, display, va="center", weight="bold")
            table.barh(y - 0.19, 0.215, left=x, height=0.115, color="#e9eff1")
            table.barh(y - 0.19, 0.215 * value, left=x, height=0.115, color=color)
    fig.text(
        0.048,
        0.055,
        "Shading shows the uncertainty interval for all proteins. Function groups can overlap. A single annotation can span many residues.",
        color=MUTED,
        size=9.5,
    )
    fig.savefig(path, dpi=140, pil_kwargs={"optimize": True})
    plt.close(fig)


if __name__ == "__main__":
    render(read_curves(RESULTS / "curves.csv"), RESULTS / "coverage.png")
