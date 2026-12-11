#!/usr/bin/env python3
from pathlib import Path
import argparse
import re

import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

parser = argparse.ArgumentParser(description="Plot Fig. S8C from human gene counts and DetI.")
parser.add_argument("deti_table", type=Path)
parser.add_argument("gene_counts", type=Path)
parser.add_argument("output_dir", type=Path)
args = parser.parse_args()
COUNT_FILE, DI_FILE, OUTDIR = args.gene_counts, args.deti_table, args.output_dir

PAIRS = [
    ("NLS vs. NES", "NLS", "NES", "delta_DI_NLS_NES", "padj_NLS", "padj_NES", "#EF817E"),
    (r"NLS vs. NLS$^{kd}$", "NLS", "KD", "delta_DI_NLS_KD", "padj_NLS", "padj_KD", "#F5A623"),
    (r"NES vs. NLS$^{kd}$", "NES", "KD", "delta_DI_NES_KD", "padj_NES", "padj_KD", "#6875C1"),
]


def sample_meta(column):
    name = Path(column).name
    match = re.match(r"^(KD|NES|NLS)([1-4])_(CHR|CYT|CYTO|NUC)_", name)
    if not match:
        return None
    cond, rep, frac = match.groups()
    return cond, int(rep), "CYTO" if frac in {"CYT", "CYTO"} else frac


def rank_corr(x, y):
    return pd.Series(x).rank().corr(pd.Series(y).rank())


OUTDIR.mkdir(parents=True, exist_ok=True)
mpl.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.linewidth": 0.8,
    "svg.fonttype": "none",
})

# Gene-level exon counts. Build a CHR+CYTO pseudo-total for each biological replicate,
# then calculate TPM so expression comparisons are gene-length and library-size adjusted.
counts = pd.read_csv(COUNT_FILE, sep="\t", comment="#")
sample_cols = [c for c in counts.columns[6:] if sample_meta(c) is not None]
meta = {sample_meta(c): c for c in sample_cols}
length_kb = counts["Length"].astype(float) / 1000.0

tpm = pd.DataFrame({"gene_id": counts["Geneid"].astype(str)})
for cond in ["NLS", "NES", "KD"]:
    rep_tpms = []
    for rep in range(1, 5):
        chr_col = meta[(cond, rep, "CHR")]
        cyto_col = meta[(cond, rep, "CYTO")]
        rpk = (counts[chr_col].astype(float) + counts[cyto_col].astype(float)) / length_kb
        rep_tpms.append(rpk / rpk.sum() * 1e6)
    tpm[cond] = pd.concat(rep_tpms, axis=1).mean(axis=1)

di = pd.read_csv(DI_FILE)
di["gene_id"] = di["intron"].astype(str).str.split("/").str[1]

fig, axes = plt.subplots(1, 3, figsize=(8.0, 2.75), sharey=True)
summary_rows = []

for ax, (label, cond1, cond2, delta_col, p1, p2, color) in zip(axes, PAIRS):
    eligible = di[(di[p1] < 0.01) & (di[p2] < 0.01)].copy()
    # Keep one observation per intron locus. The corresponding gene-expression
    # change is mapped onto every locus belonging to that gene.
    locus_di = eligible[["intron", "gene_id", delta_col]].copy()
    locus_di["abs_delta_di"] = locus_di[delta_col].abs()
    dat = locus_di.merge(tpm[["gene_id", cond1, cond2]], on="gene_id", how="inner")
    dat["mean_tpm"] = (dat[cond1] + dat[cond2]) / 2
    dat["abs_expr_log2fc"] = np.abs(np.log2((dat[cond1] + 0.1) / (dat[cond2] + 0.1)))
    dat = dat.replace([np.inf, -np.inf], np.nan).dropna()
    dat = dat[dat["mean_tpm"] >= 1].copy()
    dat["comparison"] = label.replace("$^{kd}$", "kd")

    rho = rank_corr(dat["abs_expr_log2fc"], dat["abs_delta_di"])
    # Equal-frequency bins make the trend legible without allowing dense regions to dominate visually.
    dat["expr_bin"] = pd.qcut(dat["abs_expr_log2fc"], 10, duplicates="drop")
    trend = dat.groupby("expr_bin", observed=True).agg(
        x=("abs_expr_log2fc", "median"), y=("abs_delta_di", "median")
    )

    ax.scatter(dat["abs_expr_log2fc"], dat["abs_delta_di"], s=5.5,
               color="#8D8D8D", alpha=0.22, edgecolors="none", rasterized=False)
    ax.plot(trend["x"], trend["y"], color=color, lw=1.8, marker="o", ms=3.0)
    ax.set_title(label, fontsize=11, pad=6)
    ax.text(0.96, 0.94, f"Correlation = {rho:.2f}" + f"\nn = {len(dat):,}",
            transform=ax.transAxes, ha="right", va="top", fontsize=9)
    ax.set_xlabel(r"$|\log_2$ expression fold change$|$")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(direction="out", length=3, width=0.8)

    summary_rows.append({"comparison": dat["comparison"].iloc[0], "intron_loci": len(dat),
                         "spearman_rho": rho, "expression_filter": "mean TPM >= 1",
                         "DetI_summary": "absolute delta-DetI per intron locus",
                         "DetI_eligibility": "both component CHR-vs-CYTO padj < 0.01"})

axes[0].set_ylabel(r"$|\Delta$DetI$|$ per intron locus")
fig.subplots_adjust(left=0.085, right=0.99, bottom=0.22, top=0.86, wspace=0.22)
fig.savefig(OUTDIR / "FigS8C.svg")
plt.close(fig)
pd.DataFrame(summary_rows).to_csv(OUTDIR / "FigS8C_summary.tsv", sep="\t", index=False)
