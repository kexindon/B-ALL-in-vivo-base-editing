"""Hit-calling overlap: Empirical vs BEAN (survival), ABE OG.

Two figures:
  venn_comparison_ABE_OG_4way  -- 4-set Venn per tissue (Empirical / MAGeCK /
                                  MAGeCK-NC / BEAN). Set structure only.
  bean_overlap_quality         -- the part a Venn cannot show: for each overlap
                                  category, the independent quality metrics
                                  (replicate concordance, sensor editing rate,
                                  |LFC|, input coverage). This is what reveals
                                  that BEAN-only hits resemble non-hits.

    python venn_bean.py              # all guides
    python venn_bean.py --input100   # median raw input count >= 100
"""
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib_venn import venn3

from old.bean.scripts.bean_calls import bean_table
from calls import EMP, TITLES, CTRL, REPO

INPUT100 = "--input100" in sys.argv
TAG = "_input100" if INPUT100 else ""

mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Helvetica", "Arial", "DejaVu Sans"]

# Empirical / MAGeCK / BEAN -- first two match venn3.py, BEAN gets the violet
# used for its (uncorrected) threshold line in the volcano figure.
COLORS = ("#457b9d", "#f4a261", "#b07aa1")
CAT_COLORS = {"both": "#6a994e", "Empirical only": "#457b9d",
              "BEAN only": "#b07aa1", "neither": "lightgrey"}

REPS = {"d15": ["d15_rep1", "d15_rep2", "d15_rep3"],
        "spleen": ["spleen1", "spleen2", "spleen3", "spleen4"],
        "bm": [f"bonemarrow{i}" for i in range(1, 6)],
        "men": [f"meninges{i}" for i in range(1, 6)]}


def annotated(input100):
    """bean_table + per-guide replicate concordance and input coverage."""
    cnt = pd.read_csv(REPO + "counts/og/OG_ABE_COUNTS.txt", sep="\t")
    cnt = cnt.rename(columns={"sgRNA": "gRNA_id"})
    cnt["input_med"] = cnt[["input_rep1", "input_rep2", "input_rep3"]].median(1)
    out = {}
    for e, d in bean_table(input100).items():
        m = d.merge(cnt[["gRNA_id", "input_med"] + REPS[e]], on="gRNA_id")
        lf = np.log2((m[REPS[e]] + 1).div(m["input_med"] + 1, axis=0))
        m["rep_concord"] = np.sign(lf).eq(np.sign(m.emp_LFC), axis=0).mean(1)
        m["cat"] = np.select(
            [m.emp_hit & m.bean_hit, m.emp_hit & ~m.bean_hit, ~m.emp_hit & m.bean_hit],
            ["both", "Empirical only", "BEAN only"], "neither")
        out[e] = m
    return out


def fig_venn(T):
    fig, axes = plt.subplots(2, 2, figsize=(10, 10))
    for ax, (e, title) in zip(axes.flat, zip(EMP, TITLES)):
        d = T[e]
        tg = d[d.classification == "targeting guide"]
        ct = d[d.classification.isin(CTRL)]
        names = ("Empirical", "MAGeCK", "BEAN")
        sets = [set(tg.gRNA_id[tg[h]]) for h in ("emp_hit", "default_hit", "bean_hit")]
        v = venn3(sets, set_labels=[f"{n} ({len(x)})" for n, x in zip(names, sets)],
                  set_colors=COLORS, alpha=.55, ax=ax)
        for t, x in zip(v.set_labels, sets):
            if t:
                t.set_fontsize(12)
                t.set_visible(len(x) > 0)
        for t in v.subset_labels:
            if t:
                t.set_fontsize(11)
        # control false positives per method -- the comparison the Venn omits
        fp = " | ".join(f"{n} {int(ct[h].sum())}/{len(ct)}"
                        for n, h in zip(names, ("emp_hit", "default_hit", "bean_hit")))
        ax.text(.5, -.08, f"controls called: {fp}", transform=ax.transAxes,
                ha="center", va="top", fontsize=9.5, color="dimgrey")
        ax.set_title(title, fontsize=14)
    fig.suptitle(
        f"ABE OG hit-calling overlap ({'median input count ≥100, ' if INPUT100 else ''}"
        "no editing cut-off)\n"
        "Empirical & MAGeCK: FDR < 0.1 and |LFC| > 1.   "
        "BEAN: |z| > 1.96, no multiple-testing correction.",
        fontsize=13, y=1.01)
    fig.tight_layout(h_pad=4)
    for ext in ["pdf", "png"]:
        fig.savefig(f"{REPO}bean/figures/venn_comparison_ABE_OG_4way{TAG}.{ext}",
                    bbox_inches="tight", dpi=300)
    print(f"wrote {REPO}bean/figures/venn_comparison_ABE_OG_4way{TAG}.pdf")


def fig_quality(T):
    """Per-category quality metrics. If BEAN-only hits were real, they should
    look like 'both'; if they are threshold artefacts, they look like 'neither'."""
    METRICS = [("rep_concord", "Replicate sign concordance", (0, 1.05)),
               ("ec_rate", "Sensor editing rate", (0, 1.05)),
               ("abs_emp_LFC", "|Median LFC| (vs. Input)", None),
               ("input_med", "Median input count (log scale)", None)]
    order = ["both", "Empirical only", "BEAN only", "neither"]
    fig, axes = plt.subplots(len(METRICS), 4, figsize=(18, 14))
    for j, (e, title) in enumerate(zip(EMP, TITLES)):
        tg = T[e][T[e].classification == "targeting guide"].copy()
        tg["abs_emp_LFC"] = tg.emp_LFC.abs()
        for i, (col, lab, ylim) in enumerate(METRICS):
            ax = axes[i][j]
            data = [tg.loc[tg.cat == c, col].dropna() for c in order]
            bp = ax.boxplot(data, widths=.6, patch_artist=True, showfliers=False,
                            medianprops=dict(color="black", lw=1.4))
            for patch, c in zip(bp["boxes"], order):
                patch.set_facecolor(CAT_COLORS[c])
                patch.set_alpha(.75)
                patch.set_edgecolor("black")
                patch.set_linewidth(.6)
            for k, (c, s) in enumerate(zip(order, data), start=1):
                if len(s):
                    x = np.random.default_rng(0).normal(k, .07, len(s))
                    ax.scatter(x, s, s=5, color="black", alpha=.18, zorder=3,
                               linewidths=0)
            ax.set_xticks(range(1, len(order) + 1))
            ax.set_xticklabels([f"{c}\n(n={len(s)})" for c, s in zip(order, data)],
                               fontsize=9)
            if col == "input_med":
                ax.set_yscale("log")
            if ylim:
                ax.set_ylim(*ylim)
            ax.spines[["top", "right"]].set_visible(False)
            ax.tick_params(labelsize=10)
            if j == 0:
                ax.set_ylabel(lab, fontsize=11)
            if i == 0:
                ax.set_title(title, fontsize=14)
    fig.suptitle(
        "Are BEAN-only hits real? Independent quality metrics by overlap category, ABE OG\n"
        "A real hit should resemble 'both'. A threshold artefact resembles 'neither'.",
        fontsize=13, y=1.005)
    fig.tight_layout()
    for ext in ["pdf", "png"]:
        fig.savefig(f"{REPO}bean/figures/bean_overlap_quality{TAG}.{ext}",
                    bbox_inches="tight", dpi=300)
    print(f"wrote {REPO}bean/figures/bean_overlap_quality{TAG}.pdf")


if __name__ == "__main__":
    T = annotated(INPUT100)
    fig_venn(T)
    fig_quality(T)
