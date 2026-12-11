#!/usr/bin/env python3
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import argparse

parser = argparse.ArgumentParser(description="Plot the Fig. S8D DetI concordance panel.")
parser.add_argument("deti_table", type=Path)
parser.add_argument("output_dir", type=Path)
args = parser.parse_args()
OUTDIR = args.output_dir
OUTDIR.mkdir(parents=True, exist_ok=True)
matplotlib.rcParams.update({"svg.fonttype": "none", "axes.linewidth": 0.8})
d = pd.read_csv(args.deti_table)
x = d["delta_DI_NLS_NES"]
y = d["delta_DI_NLS_KD"]
finite = np.isfinite(x) & np.isfinite(y)
eligible = finite & (d["padj_NLS"] < 0.01) & (d["padj_NES"] < 0.01) & (d["padj_KD"] < 0.01)
cut = 0.05
effect = eligible & (x.abs() >= cut) & (y.abs() >= cut)
q1 = effect & (x > 0) & (y > 0)
q2 = effect & (x < 0) & (y > 0)
q3 = effect & (x < 0) & (y < 0)
q4 = effect & (x > 0) & (y < 0)
gray = eligible & ~(q1 | q3)

fig, ax = plt.subplots(figsize=(4.15, 3.85))
ax.scatter(x[gray], y[gray], s=7.5, c="#9A9A9A", alpha=0.13,
           linewidths=0, rasterized=False, zorder=1)
ax.scatter(x[q3], y[q3], s=10, c="#315EAA", alpha=0.45,
           linewidths=0, rasterized=False, zorder=3)
ax.scatter(x[q1], y[q1], s=10, c="#E87368", alpha=0.45,
           linewidths=0, rasterized=False, zorder=3)
for t in (-cut, cut):
    ax.axhline(t, color="#B0B0B0", lw=0.65, ls=(0, (4, 5)), zorder=0)
    ax.axvline(t, color="#B0B0B0", lw=0.65, ls=(0, (4, 5)), zorder=0)

vals = np.r_[x[eligible], y[eligible]]
limit = max(0.62, float(np.nanquantile(np.abs(vals), 0.999)))
limit = min(1.0, np.ceil(limit * 20) / 20)
ax.set_xlim(-limit, limit)
ax.set_ylim(-limit, limit)
ax.set_aspect("equal", adjustable="box")
ax.set_xlabel(r"$\Delta$DetI (NLS $-$ NES)", fontsize=11.5, labelpad=3)
ax.set_ylabel(r"$\Delta$DetI (NLS $-$ NLS$^{kd}$)", fontsize=11.5, labelpad=3)

labels = [
    (0.035, 0.965, int(q2.sum()), "left", "top"),
    (0.965, 0.965, int(q1.sum()), "right", "top"),
    (0.035, 0.035, int(q3.sum()), "left", "bottom"),
    (0.965, 0.035, int(q4.sum()), "right", "bottom"),
]
for xx, yy, n, ha, va in labels:
    ax.text(xx, yy, f"{n:,}", transform=ax.transAxes, ha=ha, va=va, fontsize=10.5,
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.82, "pad": 1.6})
ax.spines[["top", "right"]].set_visible(False)
ax.tick_params(direction="out", length=2.8, width=0.8, labelsize=10, pad=2)
fig.tight_layout(pad=0.15)
fig.savefig(OUTDIR / "FigS8D.svg", bbox_inches="tight")
plt.close(fig)

pd.DataFrame([{
    "padj_cutoff_each_condition": 0.01, "abs_delta_DetI_each_axis": cut,
    "total_points_plotted": int(eligible.sum()), "QI": int(q1.sum()),
    "QII": int(q2.sum()), "QIII": int(q3.sum()), "QIV": int(q4.sum()),
    "threshold_passing_total": int(effect.sum())
}]).to_csv(OUTDIR / "FigS8D_counts.tsv", sep="\t", index=False)
