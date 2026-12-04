"""BEAN with vs without sensor editing data, ABE OG.

Three figures:
  volcano_comparison_ABE_OG_sensor  -- Empirical / MAGeCK / BEAN-Uniform /
      BEAN-sensor volcanoes. Rows 3 and 4 differ only in whether CRISPResso
      editing rates were supplied, so the row pair isolates what the sensor buys.
  bean_sensor_effect  -- why it changes: posterior SD vs editing rate, and
      which guides lose significance once editing is known.
  bean_sensor_quality -- the overlap-category quality panel, recomputed for
      BEAN-sensor (compare with bean_overlap_quality.pdf for BEAN-Uniform).

    python plot_sensor.py [--input100]
"""
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import norm

from old.bean.scripts.bean_calls import bean_table, BEAN_Z, Z_THRESH
from calls import EMP, TITLES, CTRL, REPO, FDR, LFC

INPUT100 = "--input100" in sys.argv
TAG = "_input100" if INPUT100 else ""

mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Helvetica", "Arial", "DejaVu Sans"]
DIR = {"Enriched": "#e63946", "Depleted": "#457b9d", "Not significant": "lightgrey"}
CAT_COLORS = {"both": "#6a994e", "Empirical only": "#457b9d",
              "BEAN only": "#b07aa1", "neither": "lightgrey"}

nl = lambda s: -np.log10(np.clip(s, 1e-300, None))
nomp = lambda z: nl(2 * norm.sf(np.abs(z)))


def sensor_table(input100=False):
    """bean_table + the BEAN-sensor (MixtureNormal) result columns."""
    out = {}
    for e, d in bean_table(input100).items():
        p = (f"{REPO}bean/results_sensor/{e}/bean_run_result.ABE_OG_{e}/"
             f"bean_element_result.MixtureNormal.csv")
        s = pd.read_csv(p).rename(columns={"target": "gRNA_id"})
        s = s[["gRNA_id", "mu", "mu_sd", "mu_z_adj", "edit_rate_mean"]]
        s.columns = ["gRNA_id", "smu", "smu_sd", "smu_z", "s_edit"]
        m = d.merge(s, on="gRNA_id", how="inner")
        m["sbean_hit"] = m.smu_z.abs() > Z_THRESH
        out[e] = m
    return out


def fig_volcano(T):
    ROWS = [
        ("emp", "emp_LFC", "emp_FDR", "emp_hit",
         "Empirical\n-log10(FDR)", "Median LFC (vs. Input)", True),
        ("mag", "default_LFC", "default_fdr_dir", "default_hit",
         "MAGeCK\n-log10(FDR)", "MAGeCK LFC", True),
        ("bean", "mu", BEAN_Z, "bean_hit",
         "BEAN-Uniform\n-log10(nominal P)", "BEAN effect size (mu)", False),
        ("sbean", "smu", "smu_z", "sbean_hit",
         "BEAN + sensor\n-log10(nominal P)", "BEAN effect size (mu)", False),
    ]
    fig, axes = plt.subplots(4, 4, figsize=(20, 18.5), sharey="row")
    for k, (e, title) in enumerate(zip(EMP, TITLES)):
        d = T[e]
        tg = d[d.classification == "targeting guide"]
        ct = d[d.classification.isin(CTRL)]
        for i, (key, x, y, hit, yl, xl, is_fdr) in enumerate(ROWS):
            ax = axes[i][k]
            if is_fdr:
                yv_tg, yv_ct = nl(tg[y]), nl(ct[y])
            else:
                yv_tg, yv_ct = nomp(tg[y]), nomp(ct[y])
            signed = tg[y] if not is_fdr else tg[x]
            groups = {"Not significant": ~tg[hit],
                      "Enriched": tg[hit] & (signed > 0),
                      "Depleted": tg[hit] & (signed < 0)}
            for name, m in groups.items():
                ns = name == "Not significant"
                ax.scatter(tg[x][m], yv_tg[m], color=DIR[name],
                           edgecolor="none" if ns else "black", linewidth=.3,
                           s=20 if ns else 50, alpha=.5, zorder=2 if ns else 4,
                           label=f"{name} (n={int(m.sum())})")
            ax.scatter(ct[x], yv_ct, color="white", edgecolor="black",
                       linewidth=.5, s=20, zorder=5,
                       label=f"Controls ({int(ct[hit].sum())}/{len(ct)} called)")
            if is_fdr:
                ax.axhline(1, color="grey", ls="--", lw=.8)
                for v in (-LFC, LFC):
                    ax.axvline(v, color="grey", ls="--", lw=.8)
            else:
                ax.axhline(nomp(Z_THRESH), color="#b07aa1", ls=":", lw=1.2)
                ax.axvline(ct[x].median(), color="#b07aa1", ls=":", lw=1.2)
            ax.set_title(title, fontsize=15)
            ax.spines[["top", "right"]].set_visible(False)
            ax.tick_params(labelsize=13)
            ax.set_xlabel(xl, fontsize=13)
            if k == 0:
                ax.set_ylabel(yl, fontsize=13)
            ax.legend(fontsize=9, frameon=False, loc="upper left")
    fig.suptitle(
        f"ABE OG ({'median input count ≥100, ' if INPUT100 else ''}no editing cut-off): "
        "does supplying sensor editing data change BEAN's calls?\n"
        "Rows 1–2: FDR < 0.1 and |LFC| > 1.   Rows 3–4 (BEAN): |z| > 1.96, "
        "no multiple-testing correction — hit counts not comparable across rows.\n"
        "Rows 3 and 4 differ ONLY in whether per-guide editing rates from CRISPResso2 "
        "were supplied (row 3 --uniform-edit; row 4 measured rates, MixtureNormal model).",
        fontsize=12.5, y=1.004)
    fig.tight_layout()
    for ext in ["pdf", "png"]:
        fig.savefig(f"{REPO}bean/figures/volcano_comparison_ABE_OG_sensor{TAG}.{ext}",
                    bbox_inches="tight", dpi=300)
    print(f"wrote volcano_comparison_ABE_OG_sensor{TAG}.pdf")


def fig_effect(T):
    """Mechanism: low-editing guides get wider posteriors, so they drop out."""
    fig, axes = plt.subplots(2, 4, figsize=(19, 9))
    for k, (e, title) in enumerate(zip(EMP, TITLES)):
        d = T[e]
        tg = d[d.classification == "targeting guide"].copy()

        # (a) posterior SD vs editing rate, uniform vs sensor
        ax = axes[0][k]
        ax.scatter(tg.s_edit, tg.mu_sd, s=12, alpha=.35, color="#b07aa1",
                   linewidths=0, label="BEAN-Uniform")
        ax.scatter(tg.s_edit, tg.smu_sd, s=12, alpha=.35, color="#2a9d8f",
                   linewidths=0, label="BEAN + sensor")
        for col, c in [("mu_sd", "#b07aa1"), ("smu_sd", "#2a9d8f")]:
            bins = pd.cut(tg.s_edit, np.linspace(0, 1, 11))
            med = tg.groupby(bins, observed=True)[col].median()
            ctr = [iv.mid for iv in med.index]
            ax.plot(ctr, med.values, color=c, lw=2, zorder=5)
        ax.set_xlabel("Sensor editing rate", fontsize=12)
        if k == 0:
            ax.set_ylabel("Posterior SD of effect (mu_sd)", fontsize=12)
        ax.set_title(title, fontsize=14)
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(fontsize=9, frameon=False)
        ax.tick_params(labelsize=11)

        # (b) which guides lose significance, by editing rate
        ax = axes[1][k]
        lost = tg.bean_hit & ~tg.sbean_hit
        kept = tg.bean_hit & tg.sbean_hit
        gained = ~tg.bean_hit & tg.sbean_hit
        sets = [("Lost\n(Unif only)", tg.s_edit[lost], "#b07aa1"),
                ("Kept\n(both)", tg.s_edit[kept], "#6a994e"),
                ("Gained\n(sensor only)", tg.s_edit[gained], "#2a9d8f")]
        bp = ax.boxplot([s.dropna() for _, s, _ in sets], widths=.6,
                        patch_artist=True, showfliers=False,
                        medianprops=dict(color="black", lw=1.4))
        for patch, (_, _, c) in zip(bp["boxes"], sets):
            patch.set_facecolor(c)
            patch.set_alpha(.75)
            patch.set_edgecolor("black")
            patch.set_linewidth(.6)
        for i, (_, s, _) in enumerate(sets, start=1):
            s = s.dropna()
            if len(s):
                ax.scatter(np.random.default_rng(0).normal(i, .07, len(s)), s,
                           s=6, color="black", alpha=.25, zorder=3, linewidths=0)
        ax.set_xticks(range(1, len(sets) + 1))
        ax.set_xticklabels([f"{n}\nn={len(s.dropna())}" for n, s, _ in sets], fontsize=10)
        ax.set_ylim(0, 1.05)
        if k == 0:
            ax.set_ylabel("Sensor editing rate", fontsize=12)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=11)
    fig.suptitle(
        "How sensor data changes BEAN's calls, ABE OG\n"
        "Top: supplying measured editing rates widens the posterior for "
        "poorly edited guides (lines = binned medians).   "
        "Bottom: the guides that lose significance are the poorly edited ones.",
        fontsize=13, y=1.01)
    fig.tight_layout()
    for ext in ["pdf", "png"]:
        fig.savefig(f"{REPO}bean/figures/bean_sensor_effect{TAG}.{ext}",
                    bbox_inches="tight", dpi=300)
    print(f"wrote bean_sensor_effect{TAG}.pdf")


def fig_quality(T):
    """Same quality panel as bean_overlap_quality, now for BEAN-sensor."""
    cnt = pd.read_csv(REPO + "counts/og/OG_ABE_COUNTS.txt", sep="\t")
    cnt = cnt.rename(columns={"sgRNA": "gRNA_id"})
    cnt["input_med"] = cnt[["input_rep1", "input_rep2", "input_rep3"]].median(1)
    REPS = {"d15": ["d15_rep1", "d15_rep2", "d15_rep3"],
            "spleen": ["spleen1", "spleen2", "spleen3", "spleen4"],
            "bm": [f"bonemarrow{i}" for i in range(1, 6)],
            "men": [f"meninges{i}" for i in range(1, 6)]}
    METRICS = [("rep_concord", "Replicate sign concordance", (0, 1.05)),
               ("s_edit", "Sensor editing rate", (0, 1.05)),
               ("abs_emp_LFC", "|Median LFC| (vs. Input)", None)]
    order = ["both", "Empirical only", "BEAN only", "neither"]
    fig, axes = plt.subplots(len(METRICS), 4, figsize=(18, 11))
    for j, (e, title) in enumerate(zip(EMP, TITLES)):
        d = T[e].merge(cnt[["gRNA_id", "input_med"] + REPS[e]], on="gRNA_id")
        tg = d[d.classification == "targeting guide"].copy()
        lf = np.log2((tg[REPS[e]] + 1).div(tg["input_med"] + 1, axis=0))
        tg["rep_concord"] = np.sign(lf).eq(np.sign(tg.emp_LFC), axis=0).mean(1)
        tg["abs_emp_LFC"] = tg.emp_LFC.abs()
        tg["cat"] = np.select(
            [tg.emp_hit & tg.sbean_hit, tg.emp_hit & ~tg.sbean_hit,
             ~tg.emp_hit & tg.sbean_hit], order[:3], "neither")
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
            for m, s in enumerate(data, start=1):
                if len(s):
                    ax.scatter(np.random.default_rng(0).normal(m, .07, len(s)), s,
                               s=5, color="black", alpha=.18, zorder=3, linewidths=0)
            ax.set_xticks(range(1, len(order) + 1))
            ax.set_xticklabels([f"{c.replace('BEAN only', 'BEAN-sensor only')}\n(n={len(s)})"
                                for c, s in zip(order, data)], fontsize=8.5)
            if ylim:
                ax.set_ylim(*ylim)
            ax.spines[["top", "right"]].set_visible(False)
            ax.tick_params(labelsize=10)
            if j == 0:
                ax.set_ylabel(lab, fontsize=11)
            if i == 0:
                ax.set_title(title, fontsize=14)
    fig.suptitle(
        "Are BEAN-sensor hits real? Quality metrics by overlap category, ABE OG\n"
        "Compare with bean_overlap_quality (BEAN-Uniform): the 'BEAN only' column "
        "is what changes when editing data is supplied.",
        fontsize=13, y=1.005)
    fig.tight_layout()
    for ext in ["pdf", "png"]:
        fig.savefig(f"{REPO}bean/figures/bean_sensor_quality{TAG}.{ext}",
                    bbox_inches="tight", dpi=300)
    print(f"wrote bean_sensor_quality{TAG}.pdf")


if __name__ == "__main__":
    T = sensor_table(INPUT100)
    fig_volcano(T)
    fig_effect(T)
    fig_quality(T)
