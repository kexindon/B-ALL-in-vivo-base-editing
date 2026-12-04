"""Figure 4 panel: control-guide offset under T0 vs barcoding normalisation.

This panel carries the ROBUST barcoding claim and nothing else. Earlier drafts
annotated SD and an SD-based signal-to-noise ratio; both were dominated by a
small number of extreme control guides and reversed sign under MAD/IQR, so
they are deliberately absent here. What survives re-analysis is the offset:
control guides carry no phenotype and must sit at LFC 0, and against the input
library they do not.

Per-guide control LFC, T0 vs BC, paired by guide, with the median marked and
an arrow joining the paired medians. The whole distribution is shown rather
than a summary, because the summary is what misled us: see below.

All statistics are median-based (two-sided Wilcoxon signed-rank vs zero);
means and s.d. are not used anywhere in this panel.

NOTE ON RASTERISATION: the points are drawn as true vectors with no alpha.
`rasterized=True` plus `alpha` embeds the scatter as a flattened RGB image,
which Illustrator composites against white on import -- the semi-transparent
blue and orange both resolve toward a single muddy orange and the two series
become indistinguishable. Keep points vector; use small markers and white
edges for overplotting instead of transparency.

ABE focused library v1. Writes barcoding_control_bias.pdf / .png, 89 mm.
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy import stats

sys.path.insert(0, os.path.expanduser('~/.claude/skills/sci-plot/scripts'))
import kdplot as kp

BASE = '/Users/kexindong/Documents/GitHub/B-ALL-in-vivo-base-editing/'
OUT = os.environ.get('OUTDIR', os.path.dirname(os.path.abspath(__file__)))

kp.setup()
MM = 1 / 25.4

CTRL = ['non-targeting control', 'safe-targeting control']
CONDS = [('d15', 'In vitro\n(D15)'), ('spleen', 'Spleen'), ('bm', 'Bone\nmarrow')]
LFC_CUT = -1.0

C_T0, C_BC = kp.categorical(2, 'nature')

T0 = pd.read_csv(BASE + 'LFC-FDR/ABE_FC_EPO_T0_LFC_FDR.csv', low_memory=False)
BC = pd.read_csv(BASE + 'LFC-FDR/ABE_FC_EPO_TO_BC_LFC_FDR.csv', low_memory=False)


def ctrl_lfc(df, cond):
    return (df[df['classification'].isin(CTRL)]
            .set_index('gRNA_id')[f'LFC_median_{cond}'].dropna())


rows = []
for cond, lab in CONDS:
    a, b = ctrl_lfc(T0, cond), ctrl_lfc(BC, cond)
    idx = a.index.intersection(b.index)
    a, b = a.loc[idx], b.loc[idx]
    rows.append(dict(
        tissue=lab.replace('\n', ' '), n=len(idx),
        med_T0=a.median(), med_BC=b.median(),
        p_T0=stats.wilcoxon(a).pvalue, p_BC=stats.wilcoxon(b).pvalue,
        mad_T0=stats.median_abs_deviation(a, scale='normal'),
        mad_BC=stats.median_abs_deviation(b, scale='normal'),
        pct_T0=100 * (a <= LFC_CUT).mean(), pct_BC=100 * (b <= LFC_CUT).mean(),
        n_T0=int((a <= LFC_CUT).sum()), n_BC=int((b <= LFC_CUT).sum())))
st = pd.DataFrame(rows)

fig, axA = plt.subplots(figsize=(89 * MM, 62 * MM))

x = np.arange(len(CONDS))
w = .34

# ── a: distribution of control LFC, paired by guide ───────────────────────
for off, (df, col) in enumerate([(T0, C_T0), (BC, C_BC)]):
    data = [ctrl_lfc(df, c).values for c, _ in CONDS]
    pos = x + (off - .5) * w
    for xi, d in zip(pos, data):
        jit = np.random.default_rng(0).normal(0, w * .105, len(d))
        axA.scatter(np.full(len(d), xi) + jit, d, s=2.4, facecolor=col,
                    edgecolors='white', linewidths=.15, zorder=2)
        m = np.median(d)
        axA.plot([xi - w * .40, xi + w * .40], [m, m], color='black',
                 lw=1.1, zorder=4, solid_capstyle='butt')

# Join the paired medians: the shift toward zero is the point of the panel.
for i, (cond, _) in enumerate(CONDS):
    m0 = np.median(ctrl_lfc(T0, cond).values)
    m1 = np.median(ctrl_lfc(BC, cond).values)
    axA.annotate('', xy=(i + .5 * w - w * .40, m1), xytext=(i - .5 * w + w * .40, m0),
                 arrowprops=dict(arrowstyle='->', color='black', lw=.7,
                                 shrinkA=1, shrinkB=1))

axA.axhline(0, color='black', lw=.7, ls='--', zorder=1)
axA.set_xticks(x)
axA.set_xticklabels([l for _, l in CONDS], fontsize=6)
axA.set_ylabel('Control guide LFC')
axA.set_ylim(-3.2, 1.9)
axA.spines[['top', 'right']].set_visible(False)
axA.tick_params(labelsize=6, direction='out', length=3, width=.6)

# Median shift per tissue, on a headroom strip so nothing sits on the points.
for i, r in st.iterrows():
    axA.text(i, 1.86, f'{r.med_T0:+.2f} > {r.med_BC:+.2f}', ha='center',
             va='top', fontsize=5.5, color='black')
axA.text(.5, 1.015, 'Median control LFC', transform=axA.transAxes,
         ha='center', va='bottom', fontsize=5.5, color='dimgrey')

axA.legend(handles=[Patch(facecolor=C_T0, label='Input (T0) baseline'),
                    Patch(facecolor=C_BC, label='Barcoding baseline')],
           loc='lower left', fontsize=5.5, frameon=False, handlelength=1.1,
           borderpad=.2, labelspacing=.3)

fig.tight_layout()
fig.savefig(os.path.join(OUT, 'barcoding_control_bias.pdf'), bbox_inches='tight')
fig.savefig(os.path.join(OUT, 'barcoding_control_bias.png'), dpi=150,
            bbox_inches='tight')

st.to_csv(os.path.join(OUT, 'barcoding_control_bias_source_data.csv'), index=False)
print(st.to_string(index=False))
print('wrote barcoding_control_bias.pdf to', OUT)
