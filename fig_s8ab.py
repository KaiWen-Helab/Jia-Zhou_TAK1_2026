"""Build Fig. S8A (CHR) and S8B (CYTO) from per-sample IRFinder IR ratios."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, to_rgb
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
import seaborn as sns

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("quant_dir", type=Path, help="IRFinder_out/quant with 24 human sample folders")
parser.add_argument("output_dir", type=Path)
args = parser.parse_args()
args.output_dir.mkdir(parents=True, exist_ok=True)
colors = {"NLS": "#ee8580", "KD": "#f5a623", "NES": "#6879c8"}
labels = {"NLS": "nlsTAK1", "KD": r"nlsTAK1$^{kd}$", "NES": "nesTAK1"}
ids = ["Chr", "Start", "End", "Strand", "Name"]
plt.rcParams.update({"svg.fonttype": "none", "font.size": 9})

for fraction, panel in [("CHR", "FigS8A"), ("CYTO", "FigS8B")]:
    series = []
    display = []
    bar_colors = []
    for condition in ["NLS", "KD", "NES"]:
        for rep in range(1, 5):
            sample = f"{condition}{rep}_{fraction}"
            path = args.quant_dir / sample / "IRFinder-IR-dir.txt"
            if fraction == "CYTO" and not path.exists():
                path = args.quant_dir / f"{condition}{rep}_CYT" / "IRFinder-IR-dir.txt"
            frame = pd.read_csv(path, sep="\t", usecols=ids + ["IRratio", "Warnings"])
            clean = frame["Warnings"].fillna("").astype(str).str.strip().isin(["", "-", "None", "NA", "nan"])
            valid = frame.loc[clean & np.isfinite(frame["IRratio"])].drop_duplicates(ids)
            series.append(valid.set_index(ids)["IRratio"].rename(sample))
            display.append(f"{labels[condition]}-{rep}")
            bar_colors.append(to_rgb(colors[condition]))
    matrix = pd.concat(series, axis=1)
    observed = matrix.notna().astype(np.int32)
    shared = observed.T.dot(observed)
    if shared.to_numpy().min() < 1000:
        raise ValueError(f"{fraction}: a sample pair shares fewer than 1,000 valid introns")
    corr = matrix.corr(method="pearson", min_periods=1000)
    corr.to_csv(args.output_dir / f"{panel}_pearson.tsv", sep="\t")
    offdiag = corr.to_numpy()[~np.eye(len(corr), dtype=bool)]
    if fraction == "CHR":
        limits = {"vmin": max(0.80, np.floor(offdiag.min() * 100) / 100), "vmax": 1.0}
    else:
        limits = {"norm": TwoSlopeNorm(vmin=0.88, vcenter=0.93, vmax=1.0)}
    fig, ax = plt.subplots(figsize=(5.4, 4.9))
    sns.heatmap(corr, cmap="RdYlBu_r", square=True, linewidths=0.45, linecolor="white",
                xticklabels=display, yticklabels=display, cbar_kws={"label": "Pearson r", "shrink": 0.72},
                ax=ax, **limits)
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right", fontsize=8)
    ax.set_yticklabels(ax.get_yticklabels(), rotation=0, fontsize=8)
    strip = ax.inset_axes([0, 1.012, 1, 0.025], transform=ax.transAxes)
    strip.imshow(np.array(bar_colors)[None, :, :], aspect="auto", interpolation="nearest")
    strip.set_axis_off()
    ax.legend(handles=[Patch(facecolor=colors[k], label=labels[k]) for k in labels],
              loc="lower center", bbox_to_anchor=(0.5, 1.055), ncol=3, frameon=False, fontsize=8)
    fig.savefig(args.output_dir / f"{panel}.svg", bbox_inches="tight")
    plt.close(fig)
