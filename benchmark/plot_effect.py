"""Draw the paired SCAW minus RVNE estimates from an existing results table."""

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with args.table.open() as file:
        rows = [r for r in csv.DictReader(file, delimiter="\t") if r["metric"] == "spearman"]
    fig, ax = plt.subplots(figsize=(7.6, 3.5), layout="constrained")
    labels = []
    for i, row in enumerate(rows):
        x, low, high = [float(row[k]) for k in ("scaw_minus_rvne", "bootstrap_low", "bootstrap_high")]
        color = "#246758" if row["layout"] == "blocks" else "#913f3a"
        ax.errorbar(x, i, xerr=[[x-low], [high-x]], fmt="o", color=color, capsize=4, lw=2)
        ax.annotate(f"{x:+.3f}", (high, i), xytext=(8, 0), textcoords="offset points",
                    va="center", fontsize=10)
        labels.append(f"{row['layout'].capitalize()} / {row['gap']}")
    ax.axvline(0, lw=1, color="#777777", linestyle="--")
    ax.set_yticks(range(len(labels)), labels)
    ax.set_ylim(len(labels) - 0.5, -0.6)
    ax.margins(x=0.18)
    ax.set_xlabel("Difference in Spearman correlation (SCAW-RVNE minus RVNE)")
    ax.set_title("Effect of neighbouring columns on site ranking", loc="left", weight="bold")
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    fig.savefig(args.output, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
