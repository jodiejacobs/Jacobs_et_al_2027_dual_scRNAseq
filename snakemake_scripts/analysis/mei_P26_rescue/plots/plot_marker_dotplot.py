#!/usr/bin/env python
"""bam and orb per cell type and group, as a dot plot.

Reads marker_expression_long.tsv (19_marker_expression.py). Dot area is the
fraction of cells with a nonzero count, colour is log2(pseudobulk CPM + 1).
A dash marks a cell type with too few cells in that group to be reported.
Descriptive only; tests are in de/host_de_all.tsv.gz.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figstyle import COL, GROUP_ORDER, WIDE, apply_style, ct_short, save
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

CMAP = LinearSegmentedColormap.from_list(
    "expr", ["#E8E8E8", "#BFD9EC", "#56B4E9", "#0072B2", "#08306B"])
NICE = ["OreR", "OreR + wMel", "mei-P26", "mei-P26 + wMel"]
FIRST = ["young germ cell",
         "16-cell germline cyst in germarium region 2a and 2b", "escort cell"]
SIZE_MAX = 110.0


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--stem", default="fig_marker_dotplot")
    p.add_argument("--genes", default="bam,orb")
    p.add_argument("--min_groups", type=int, default=2,
                   help="groups a cell type must be reported in to be drawn")
    args = p.parse_args()
    apply_style()

    genes = args.genes.split(",")
    d = pd.read_csv(args.input, sep="\t")
    d = d[d["gene"].isin(genes)].copy()
    d["colour"] = np.log2(d["cpm"] + 1)
    n = d[d["gene"] == genes[0]]
    present = n.groupby("tissue")["group"].nunique()
    size = n.groupby("tissue")["n_cells"].sum()
    keep = [t for t in present.index if present[t] >= args.min_groups]
    rest = sorted((t for t in keep if t not in FIRST + ["all cells"]),
                  key=lambda t: -size[t])
    order = [t for t in FIRST if t in keep] + rest + ["all cells"]
    y = {t: i for i, t in enumerate(order)}
    print("not drawn:", sorted(set(present.index) - set(order)))

    vmax = d.loc[d["tissue"].isin(order), "colour"].max()
    fmax = d.loc[d["tissue"].isin(order), "frac_expressing"].max()
    fig, axes = plt.subplots(1, len(genes), sharey=True,
                             figsize=(WIDE * 0.7, 0.23 * len(order) + 1.0))
    axes = np.atleast_1d(axes)
    for ax, gene in zip(axes, genes):
        g = d[(d["gene"] == gene) & d["tissue"].isin(order)]
        sc = ax.scatter([GROUP_ORDER.index(v) for v in g["group"]],
                        [y[t] for t in g["tissue"]],
                        s=g["frac_expressing"] / fmax * SIZE_MAX,
                        c=g["colour"], cmap=CMAP, vmin=0, vmax=vmax,
                        edgecolors="#555555", linewidths=0.4)
        have = set(zip(g["tissue"], g["group"]))
        for t in order:
            for j, grp in enumerate(GROUP_ORDER):
                if (t, grp) not in have:
                    ax.text(j, y[t], "–", ha="center", va="center",
                            color=COL["grey"])
        ax.set_title(gene, style="italic")
        ax.set_xticks(range(4), NICE, rotation=45, ha="right",
                      rotation_mode="anchor")
        ax.set_xlim(-0.6, 3.6)
        ax.axhline(len(order) - 1.5, color=COL["lightgrey"], lw=0.6)
    axes[0].set_yticks(range(len(order)), ct_short(order))
    axes[0].set_ylim(len(order) - 0.5, -0.5)

    fig.subplots_adjust(wspace=0.08, right=0.78)
    cax = fig.add_axes([0.82, 0.55, 0.025, 0.30])
    cb = fig.colorbar(sc, cax=cax)
    cb.set_label("log2(CPM + 1)", fontsize=7)
    cb.outline.set_visible(False)
    steps = [f for f in (0.01, 0.1, 0.25, 0.5) if f <= fmax * 1.05]
    handles = [plt.scatter([], [], s=f / fmax * SIZE_MAX, color="white",
                           edgecolors="#555555", linewidths=0.4)
               for f in steps]
    fig.legend(handles, [f"{f:.0%}" for f in steps], title="cells expressing",
               loc="upper left", bbox_to_anchor=(0.80, 0.45),
               title_fontsize=7, labelspacing=0.9)
    save(fig, args.outdir, args.stem)


if __name__ == "__main__":
    main()
