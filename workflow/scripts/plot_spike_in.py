"""The spike-in QC of the Ribo-seq libraries: per library the footprints ribokit
counted (stats.tsv `reads_assigned`: reads in the read length window assigned
to a CDS), human and spike-in, and the spike-in % of their sum. The spike-in
footprints are those the yeastnorm size factors come from.

Writes a table (experiment, sample, condition, rep, human, spike_in,
spike_in_percent) and a figure of two plots side by side, a row per library,
the libraries grouped by experiment:

  1. footprints, human and spike-in (log scale)
  2. spike-in footprints, % of human + spike-in

The figure is also written as a PNG next to the PDF (<out>.png).

Usage: plot_spike_in.py <out.tsv> <out.pdf>
           --lib <experiment> <sample> <condition> <rep> <human stats.tsv> <spike-in stats.tsv> ...
"""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

SPECIES_COLORS = {"human": "#2a78d6", "spike-in": "#eb6834"}
MUTED, GRID = "#52514e", "#e6e6e3"


def reads_assigned(path):
    stats = pd.read_csv(path, sep="\t", index_col="stat")["value"]
    return int(stats["reads_assigned"])


def read_libraries(libs):
    rows = [dict(experiment=exp, sample=sample, condition=condition, rep=rep,
                 human=reads_assigned(human), spike_in=reads_assigned(spike_in))
            for exp, sample, condition, rep, human, spike_in in libs]
    table = pd.DataFrame(rows)
    table["spike_in_percent"] = 100 * table["spike_in"] / (table["human"] + table["spike_in"])
    return table


def row_positions(table):
    """Top to bottom: per experiment a heading row, then its libraries. Returns
    the libraries' y and the headings' (y, experiment)."""
    y, library_y, headings = 0, [], []
    for exp in table["experiment"].unique():
        headings.append((y, exp))
        y += 1
        for _ in range((table["experiment"] == exp).sum()):
            library_y.append(y)
            y += 1
        y += 0.5
    return library_y, headings


def style(ax, xlabel):
    ax.set_xlabel(xlabel, color=MUTED, fontsize=9)
    ax.tick_params(colors=MUTED, labelsize=7)
    ax.tick_params(axis="y", length=0)
    ax.set_axisbelow(True)
    ax.xaxis.grid(True, which="both", color=GRID, linewidth=0.6)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)


def plot(table, out):
    library_y, headings = row_positions(table)
    height = 0.6 + 0.13 * (library_y[-1] + 1)
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, height), sharey=True, constrained_layout=True,
                                      gridspec_kw=dict(width_ratios=[3, 2]))

    for species, column in (("human", "human"), ("spike-in", "spike_in")):
        left.scatter(table[column], library_y, s=18, color=SPECIES_COLORS[species], linewidths=0, label=species,
                     zorder=3)
    left.set_xscale("log")
    style(left, "footprints (reads in the window, on a CDS)")
    left.legend(frameon=False, fontsize=8, loc="lower left", bbox_to_anchor=(0, 1), ncol=2)

    right.barh(library_y, table["spike_in_percent"], height=0.6, color=SPECIES_COLORS["spike-in"], zorder=3)
    right.set_xlim(0, max(10, 1.1 * table["spike_in_percent"].max()))
    style(right, "spike-in footprints, % of human + spike-in")

    # libraries by sample id; each experiment's heading row in bold
    ticks = list(library_y) + [y for y, _ in headings]
    labels = list(table["sample"]) + [exp for _, exp in headings]
    left.set_yticks(ticks, labels)
    for label in left.get_yticklabels()[len(library_y):]:
        label.set_fontweight("bold")
        label.set_color("black")
    left.set_ylim(library_y[-1] + 1, -1)
    fig.savefig(out)
    fig.savefig(Path(out).with_suffix(".png"), dpi=200)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("out_tsv")
    parser.add_argument("out_pdf")
    parser.add_argument("--lib", nargs=6, action="append", required=True,
                        metavar=("EXPERIMENT", "SAMPLE", "CONDITION", "REP", "HUMAN_STATS", "SPIKE_IN_STATS"))
    args = parser.parse_args()

    table = read_libraries(args.lib)
    table.to_csv(args.out_tsv, sep="\t", index=False, float_format="%.3f")
    plot(table, args.out_pdf)


if __name__ == "__main__":
    main()
