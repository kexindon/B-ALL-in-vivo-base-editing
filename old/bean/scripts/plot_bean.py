"""5-row volcano: Empirical / MAGeCK / MAGeCK-NC / EC-LFC / BEAN, ABE OG.

Rows 1-3 reproduce mageck/scripts/plot3.py. Row 4 (EC-LFC) and row 5 (BEAN
survival mode) are added. Each row is coloured by its own hit calls.

Row 5's y-axis is a NOMINAL two-sided p from BEAN's z, not an FDR -- BEAN
applies no multiple-testing correction. The axis label and threshold line are
drawn differently to make that visible. See bean_calls.py for the full caveats.

    python plot_bean.py              # all guides, 5 rows
    python plot_bean.py --input100   # median raw input count >= 100
    python plot_bean.py --no-ec      # drop the EC-LFC row (4 rows)
"""
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns
from scipy.stats import norm

from old.bean.scripts.bean_calls import bean_table, BEAN_MU, BEAN_Z, Z_THRESH
from calls import EMP, TITLES, CTRL, REPO

INPUT100 = "--input100" in sys.argv
NO_EC = "--no-ec" in sys.argv
TAG = ("_input100" if INPUT100 else "") + ("_noEC" if NO_EC else "")

mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Helvetica", "Arial", "DejaVu Sans"]
DIR = {"Enriched": "#e63946", "Depleted": "#457b9d", "Not significant": "lightgrey"}

nl = lambda s: -np.log10(np.clip(s, 1e-300, None))

# (key, x col, y col, hit col, ylabel, xlabel, y is FDR?)
ROWS = [
    ("emp", "emp_LFC", "emp_FDR", "emp_hit",
     "Empirical\n-log10(FDR)", "Median LFC (vs. Input)", True),
    ("mag", "default_LFC", "default_fdr_dir", "default_hit",
     "MAGeCK\n-log10(FDR)", "MAGeCK LFC", True),
    ("nc", "nc_LFC", "nc_fdr_dir", "nc_hit",
     "MAGeCK-NC\n-log10(FDR)", "MAGeCK-NC LFC", True),
    ("ec", "ec_LFC", "ec_FDR", "ec_hit",
     "EC-LFC\n-log10(FDR)", "LFC / sensor editing rate", True),
    ("bean", BEAN_MU, None, "bean_hit",
     "BEAN (survival)\n-log10(nominal P)", "BEAN effect size (mu, per-unit-time)", False),
]


def main():
    T = bean_table(INPUT100)
    rows = [r for r in ROWS if not (NO_EC and r[0] == "ec")]
    nrow = len(rows)
    fig, axes = plt.subplots(nrow, 4, figsize=(20, 4.6 * nrow), sharey="row")
    for k, (e, title) in enumerate(zip(EMP, TITLES)):
        d = T[e]
        tg = d[d.classification == "targeting guide"]
        ct = d[d.classification.isin(CTRL)]
        for i, (key, x, y, hit, yl, xl, is_fdr) in enumerate(rows):
            ax = axes[i][k]
            if is_fdr:
                yv_tg, yv_ct = nl(tg[y]), nl(ct[y])
            else:  # BEAN: nominal two-sided p from z
                yv_tg = nl(2 * norm.sf(np.abs(tg[BEAN_Z])))
                yv_ct = nl(2 * norm.sf(np.abs(ct[BEAN_Z])))
            # Direction must come from the signed statistic the hit call used,
            # not from the plotted x. For BEAN, mu_scaled is negctrl-centred and
            # its zero is offset from the axis zero, so splitting on x would
            # mis-colour points; z carries the sign the call was made on.
            signed = tg[BEAN_Z] if key == "bean" else tg[x]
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
                ax.axhline(1, color="grey", ls="--", lw=.8)       # FDR 0.1
                for v in (-1, 1):
                    ax.axvline(v, color="grey", ls="--", lw=.8)   # |LFC| > 1
            else:
                # |z| > 1.96, uncorrected -- dotted + different colour on purpose
                ax.axhline(nl(2 * norm.sf(Z_THRESH)), color="#b07aa1",
                           ls=":", lw=1.2)
                # negative controls are not centred at mu=0; show where they sit
                ax.axvline(ct[x].median(), color="#b07aa1", ls=":", lw=1.2)
            ax.set_title(title, fontsize=16)
            ax.spines[["top", "right"]].set_visible(False)
            ax.tick_params(axis="both", which="major", labelsize=14, direction="out")
            ax.set_xlabel(xl, fontsize=14)
            if k == 0:
                ax.set_ylabel(yl, fontsize=14)
            ax.legend(fontsize=9, frameon=False,
                      loc="center" if key == "nc" else "upper left")

    sub = "median input count ≥100, " if INPUT100 else ""
    fig.suptitle(
        f"ABE OG ({sub}no editing cut-off)\n"
        f"Rows 1–{nrow - 1}: FDR < 0.1 and |LFC| > 1.  "
        f"Row {nrow} (BEAN): |z| > 1.96, NO multiple-testing correction — "
        "hit counts are not comparable across rows.\n"
        "BEAN = survival mode, BEAN-Uniform (sensor rates cannot enter survival "
        "mode in crispr-bean 1.2.2). All four panels built identically: "
        "3 replicates, 2 conditions (input to selected), t = 0/1. "
        "t = 1 is a placeholder, so mu is per-experiment, not per-day.",
        fontsize=12, y=1.005)
    fig.tight_layout()
    for ext in ["pdf", "png"]:
        fig.savefig(f"{REPO}bean/figures/volcano_comparison_ABE_OG_{nrow}way{TAG}.{ext}",
                    bbox_inches="tight", dpi=300)
    print(f"wrote {REPO}bean/figures/volcano_comparison_ABE_OG_{nrow}way{TAG}.pdf")


if __name__ == "__main__":
    main()
