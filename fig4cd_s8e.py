"""Plot the between-condition DetI panels from a single human CHR–CYTO locus table."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np
import pandas as pd

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("deti_table", type=Path)
parser.add_argument("output_dir", type=Path)
args = parser.parse_args()
args.output_dir.mkdir(parents=True, exist_ok=True)
table = pd.read_csv(args.deti_table).set_index("intron", verify_integrity=True)
pairs = [("NLS", "NES", "NLS vs. NES", "#ee817c"),
         ("NLS", "KD", r"NLS vs. NLS$^{kd}$", "#6774c0"),
         ("NES", "KD", r"NES vs. NLS$^{kd}$", "#969696")]
plt.rcParams.update({"svg.fonttype": "none", "axes.spines.top": False, "axes.spines.right": False})
fig_c, axes = plt.subplots(1, 3, figsize=(8.4, 3), sharey=True, constrained_layout=True)
fig_d, ecdf = plt.subplots(figsize=(3.7, 3.2), constrained_layout=True)
counts = []
decreased = {}

for ax, (first, second, title, color) in zip(axes, pairs):
    delta_col = f"delta_DI_{first}_{second}"
    valid = (table[f"padj_{first}"].lt(0.01) & table[f"padj_{second}"].lt(0.01)
             & np.isfinite(table[delta_col]))
    delta = table.loc[valid, delta_col]
    if delta.empty:
        raise ValueError(f"No eligible loci for {title}")
    padj = table.loc[valid, f"padj_{first}"]
    # A reported zero is limited to the smallest positive floating-point value for display.
    height = -np.log10(padj.clip(lower=np.nextafter(0.0, 1.0)))
    down, up = delta < -0.20, delta > 0.20
    decreased[(first, second)] = set(delta.index[down])
    ax.scatter(delta, height, s=3, color="#bbbbbb", alpha=0.35, linewidths=0, rasterized=True)
    for mask, point_color in [(down, "#315eaa"), (up, "#e87368")]:
        ax.scatter(delta[mask], height[mask], s=9, color=point_color, linewidths=0, alpha=0.8)
    ax.axvline(0, color="gray", ls="--", lw=0.8)
    ax.set(title=title, xlabel="ΔDetI")
    ax.text(0.02, 0.98, f"Decreased ({int(down.sum())})", transform=ax.transAxes,
            ha="left", va="top", fontsize=8, color="#315eaa")
    ax.text(0.02, 0.91, f"Increased ({int(up.sum())})", transform=ax.transAxes,
            ha="left", va="top", fontsize=8, color="#b83e38")
    ise = -delta
    pct = 100 * (ise > 0).mean()
    sorted_ise = np.sort(ise.to_numpy())
    ecdf.step(sorted_ise, np.arange(1, len(ise) + 1) / len(ise), where="post", color=color,
              lw=1.4, label=f"{title}: {pct:.0f}%")
    counts.append({"comparison": f"{first}-{second}", "eligible": len(delta),
                   "decreased": int(down.sum()), "increased": int(up.sum()),
                   "positive_delta_ISE": int((ise > 0).sum()), "percent_positive_delta_ISE": pct})

axes[0].set_ylabel("−log₁₀(within-condition adjusted P)")
fig_c.savefig(args.output_dir / "Fig4C.svg", dpi=300)
ecdf.axvline(0, color="#555555", linestyle="--", linewidth=0.8)
ecdf.set(xlim=(-0.15, 0.15), ylim=(0, 1.01), xlabel="ΔISE (−ΔDetI)", ylabel="Cumulative fraction of introns")
ecdf.legend(fontsize=7, frameon=False)
fig_d.savefig(args.output_dir / "Fig4D.svg")
pd.DataFrame(counts).to_csv(args.output_dir / "Fig4C_4D_counts.tsv", sep="\t", index=False)
plt.close(fig_c)
plt.close(fig_d)

# Gene sets must be obtained within each comparison before intersection.
left, right = decreased[("NLS", "NES")], decreased[("NLS", "KD")]
def genes(loci):
    return {locus.split("/", 1)[0] for locus in loci}

fig_e, venn_axes = plt.subplots(2, 1, figsize=(4.0, 4.2), constrained_layout=True)
regions = []
for ax, (unit, first, second) in zip(venn_axes, [("Intron loci", left, right),
                                                ("Genes", genes(left), genes(right))]):
    sizes = [len(first - second), len(first & second), len(second - first)]
    for center, color in [(-0.46, "#ee817c"), (0.46, "#6774c0")]:
        ax.add_patch(Circle((center, 0), 0.90, facecolor=color, alpha=0.6, edgecolor="none"))
    for x, count in zip((-0.85, 0, 0.85), sizes):
        ax.text(x, 0, str(count), ha="center", va="center")
    ax.text(-0.64, 0.94, "NLS vs. NES", ha="center", fontsize=8)
    ax.text(0.64, 0.94, r"NLS vs. NLS$^{kd}$", ha="center", fontsize=8)
    ax.set(xlim=(-1.5, 1.5), ylim=(-1.03, 1.22), aspect="equal", title=unit)
    ax.axis("off")
    regions.append([unit] + sizes)
fig_e.savefig(args.output_dir / "FigS8E_DetI_sets.svg")
plt.close(fig_e)
pd.DataFrame(regions, columns=["unit", "NLS_NES_only", "shared", "NLS_KD_only"]).to_csv(
    args.output_dir / "FigS8E_counts.tsv", sep="\t", index=False)
