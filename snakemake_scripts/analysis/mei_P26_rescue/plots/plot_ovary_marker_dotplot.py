#!/usr/bin/env python
"""Canonical ovary markers per cell type and group, as a dot plot.

Reads counts_labeled.h5ad. Dot area is the fraction of cells with a nonzero
count; colour is log2(pseudobulk CPM + 1) scaled to each gene's maximum, so
compare colour down a column, not between genes. Replicates are pooled.
Cell types need --min_cells in at least two groups; a group below that is
marked with a dash. Descriptive only.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figstyle import COL, GROUP_ORDER, apply_style, ct_short, save
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

CMAP = LinearSegmentedColormap.from_list(
    "expr", ["#E8E8E8", "#BFD9EC", "#56B4E9", "#0072B2", "#08306B"])
NICE = ["OreR", "OreR + wMel", "mei-P26", "mei-P26 + wMel"]
# same genes as the label QC heatmap (06_label_qc.py), minus abd-A and Abd-B
GENES = {
    "germline": ["vas", "aub", "bam", "Dad", "bgcn", "mei-P26", "orb", "osk",
                 "grk"],
    "somatic / follicle": ["tj", "Fas3", "upd1", "eya", "cas", "ptc", "hh"],
    "late follicle": ["Vm26Aa", "Cp36", "br"],
    "muscle": ["Mhc", "Act57B"],
    "trachea": ["btl", "Gasp"],
    "hemocyte": ["Hml", "Pxn"],
}
FIRST = ["young germ cell",
         "16-cell germline cyst in germarium region 2a and 2b", "escort cell"]
DROP = ("artefact", "unannotated", "adult tracheal cell", "oviduct")
SIZE_MAX = 42.0


def gene_ids(path, symbols):
    """symbol -> FBgn, from a DE table or the FlyBase annotation ID file."""
    head = pd.read_csv(path, sep="\t", nrows=0).columns
    if {"gene_id", "symbol"} <= set(head):
        t = pd.read_csv(path, sep="\t", usecols=["gene_id", "symbol"])
    else:
        t = pd.read_csv(path, sep="\t", comment="#", header=None,
                        usecols=[0, 2], names=["symbol", "gene_id"])
    m = dict(zip(t["symbol"], t["gene_id"]))
    return {s: m[s] for s in symbols if s in m}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True, help="counts_labeled.h5ad")
    p.add_argument("--annotation", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--stem", default="fig_ovary_marker_dotplot")
    p.add_argument("--min_cells", type=int, default=20)
    args = p.parse_args()
    import anndata as ad
    import scipy.sparse as sp
    apply_style()

    ids = gene_ids(args.annotation, [g for v in GENES.values() for g in v])
    a = ad.read_h5ad(args.input, backed="r")
    ids = {s: i for s, i in ids.items() if i in a.var_names}
    genes = [g for v in GENES.values() for g in v if g in ids]
    print("missing:", [g for v in GENES.values() for g in v if g not in ids])
    col = a.var_names.get_indexer([ids[g] for g in genes])
    srt = np.argsort(col)
    X = a[:, col[srt]].X
    X = X.toarray() if sp.issparse(X) else np.asarray(X)
    X = X[:, np.argsort(srt)]

    obs = a.obs
    tissue = obs["tissue"].astype(str).to_numpy()
    group = (obs["genotype"].astype(str).str.replace("-", "", regex=False)
             + "_" + obs["infection_status"].astype(str)).to_numpy()
    host = pd.to_numeric(obs["host_umis"], errors="coerce").fillna(0).to_numpy()
    rows = []
    for t in sorted(set(tissue) - set(DROP)):
        for g in GROUP_ORDER:
            m = (tissue == t) & (group == g)
            if m.sum() < args.min_cells:
                continue
            x = X[m]
            for k, gene in enumerate(genes):
                rows.append((t, g, gene, int(m.sum()),
                             float((x[:, k] > 0).mean()),
                             float(x[:, k].sum() / host[m].sum() * 1e6)))
    d = pd.DataFrame(rows, columns=["tissue", "group", "gene", "n_cells",
                                    "frac_expressing", "cpm"])
    present = d.groupby("tissue")["group"].nunique()
    size = d.drop_duplicates(["tissue", "group"]).groupby("tissue")["n_cells"].sum()
    keep = present[present >= 2].index
    order = [t for t in FIRST if t in keep] + sorted(
        (t for t in keep if t not in FIRST), key=lambda t: -size[t])
    d = d[d["tissue"].isin(order)].copy()
    log = np.log2(d["cpm"] + 1)
    d["scaled"] = log / log.groupby(d["gene"]).transform("max").replace(0, 1)
    os.makedirs(args.outdir, exist_ok=True)
    d.to_csv(os.path.join(args.outdir, args.stem + ".tsv"), sep="\t",
             index=False, float_format="%.4g")

    # one block of four rows per cell type, with a gap between blocks
    y = {(t, g): i * 4.7 + j for i, t in enumerate(order)
         for j, g in enumerate(GROUP_ORDER)}
    xpos, spans, x0 = {}, [], 0.0
    for name, members in GENES.items():
        members = [g for g in members if g in ids]
        for k, g in enumerate(members):
            xpos[g] = x0 + k
        spans.append((name, x0, x0 + len(members) - 1))
        x0 += len(members) + 0.6

    fig, ax = plt.subplots(figsize=(7.0, 0.125 * 4.7 * len(order) + 1.3))
    fmax = d["frac_expressing"].max()
    sc = ax.scatter(d["gene"].map(xpos),
                    [y[k] for k in zip(d["tissue"], d["group"])],
                    s=d["frac_expressing"] / fmax * SIZE_MAX, c=d["scaled"],
                    cmap=CMAP, vmin=0, vmax=1, edgecolors="#555555",
                    linewidths=0.3)
    have = set(zip(d["tissue"], d["group"]))
    for t, g in y:
        if (t, g) not in have:
            ax.text(-0.9, y[(t, g)], "–", ha="center", va="center",
                    color=COL["grey"])
    ax.set_xticks([xpos[g] for g in genes], genes, rotation=90, style="italic")
    ax.set_yticks(list(y.values()),
                  [NICE[GROUP_ORDER.index(g)] for _, g in y], fontsize=6)
    ax.set_ylim(max(y.values()) + 0.8, -0.8)
    ax.set_xlim(-1.3, x0 - 0.9)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    trans = ax.get_yaxis_transform()
    for i, t in enumerate(order):
        ax.text(-0.17, i * 4.7 + 1.5, ct_short([t])[0], transform=trans,
                ha="right", va="center", fontweight="bold")
        if i:
            ax.axhline(i * 4.7 - 0.85, color=COL["lightgrey"], lw=0.5)
    top = ax.get_xaxis_transform()
    for name, lo, hi in spans:
        ax.plot([lo - 0.3, hi + 0.3], [1.004, 1.004], transform=top,
                color="black", lw=0.8, clip_on=False)
        ax.text((lo + hi) / 2, 1.01, name.replace(" / ", " /\n").replace(
            "late ", "late\n"), transform=top, ha="left", va="bottom",
            rotation=45, rotation_mode="anchor", fontsize=6.5)

    cax = fig.add_axes([0.93, 0.62, 0.015, 0.14])
    cb = fig.colorbar(sc, cax=cax)
    cb.set_label("expression\n(scaled per gene)")
    cb.outline.set_visible(False)
    handles = [plt.scatter([], [], s=f / fmax * SIZE_MAX, color="white",
                           edgecolors="#555555", linewidths=0.4)
               for f in (0.05, 0.25, 0.5) if f <= fmax]
    labels = [f"{f:.0%}" for f in (0.05, 0.25, 0.5) if f <= fmax]
    fig.legend(handles, labels, title="cells\nexpressing", loc="upper left",
               bbox_to_anchor=(0.91, 0.56), title_fontsize=7)
    save(fig, args.outdir, args.stem)


if __name__ == "__main__":
    main()
