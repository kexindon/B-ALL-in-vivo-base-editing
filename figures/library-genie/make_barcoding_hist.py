"""Barcoding benefit (sub-panels a + b) redrawn as LFC histograms.

Same visual grammar as Extended Data Fig. 13b: density histograms over a fixed
bin grid, grey controls beneath coloured targeting guides, open axes with no
y-ticks, summary statistic annotated inside the panel.

Rows are the two normalisation baselines (input/T0 vs barcoding), columns are
the three compartments. Reading DOWN a column shows what barcoding does: the
grey control distribution tightens onto zero while the coloured targeting
distribution holds its width. That is the same claim panels a and b made with
boxplots and a bar chart, in one set of axes.

Annotated per panel:
  DR    95th - 5th percentile of targeting LFC (as in Ext. Fig. 13b)
  SD    s.d. of control guides -- the noise floor
  S/N   SD(targeting) / SD(controls); must exceed 1 for signal to be resolvable

Writes barcoding_hist.pdf / .png at 183 mm double-column width.
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.expanduser('~/.claude/skills/sci-plot/scripts'))
import kdplot as kp

BASE = '/Users/kexindong/Documents/GitHub/B-ALL-in-vivo-base-editing/'
OUT = os.environ.get('OUTDIR', os.path.dirname(os.path.abspath(__file__)))

kp.setup()
MM = 1 / 25.4

CTRL = ['non-targeting control', 'safe-targeting control']
CONDS = [('d15', 'Day 15 In Vitro'), ('spleen', 'Spleen'), ('bm', 'Bone Marrow')]

# Tissue colours exactly as Ext. Fig. 13b assigns them, so the two figures
# can sit in the same supplement without recolouring.
yellows = kp.sns.color_palette('Oranges').as_hex()
greens = kp.sns.color_palette('Greens').as_hex()
blues = kp.sns.color_palette('Blues').as_hex()
TCOL = {'d15': yellows[3], 'spleen': greens[3], 'bm': blues[3]}

T0 = pd.read_csv(BASE + 'LFC-FDR/ABE_FC_EPO_T0_LFC_FDR.csv', low_memory=False)
BC = pd.read_csv(BASE + 'LFC-FDR/ABE_FC_EPO_TO_BC_LFC_FDR.csv', low_memory=False)
ROWS = [(T0, 'Input (T0)\nbaseline'), (BC, 'Barcoding\nbaseline')]

bins = np.linspace(-5, 5, 100)

fig, axes = plt.subplots(2, 3, figsize=(183 * MM, 85 * MM),
                         sharex=True, sharey=False)

rec = []
for col, (cond, cname) in enumerate(CONDS):
    lfc = f'LFC_median_{cond}'
    color = TCOL[cond]
    for row, (df, rname) in enumerate(ROWS):
        ax = axes[row][col]
        targ = df[df['classification'] == 'targeting guide'][lfc].dropna()
        ctrl = df[df['classification'].isin(CTRL)][lfc].dropna()

        ax.hist(ctrl, density=True, bins=bins, alpha=.6, color='grey',
                label='Controls')
        ax.hist(targ, density=True, bins=bins, alpha=.7, color=color,
                label='Targeting guides')
        ax.axvline(0, color='black', lw=.6, ls='--', zorder=0)

        dr = np.percentile(targ, 95) - np.percentile(targ, 5)
        sd_c, sd_t = ctrl.std(), targ.std()
        sn = sd_t / sd_c
        ax.text(.97, .97,
                f'DR = {dr:.2f}\nSD$_{{ctrl}}$ = {sd_c:.2f}\nS/N = {sn:.2f}',
                transform=ax.transAxes, fontsize=5.5, ha='right', va='top',
                linespacing=1.45, color='black')
        rec.append(dict(tissue=cname, baseline=rname.split('\n')[0], DR=dr,
                        ctrl_sd=sd_c, ctrl_mean=ctrl.mean(), targ_sd=sd_t,
                        sn=sn, n_targ=len(targ), n_ctrl=len(ctrl)))

        if row == 0:
            ax.set_title(cname, fontsize=7)
        ax.set_xlim(-5, 5)
        ax.spines[['top', 'right', 'left']].set_visible(False)
        ax.set_yticks([])
        ax.tick_params(axis='x', which='major', labelsize=6, direction='out',
                       length=3, width=.6)

for row, (_, rname) in enumerate(ROWS):
    axes[row][0].set_ylabel(rname, fontsize=7, linespacing=1.3)

axes[0][0].legend(fontsize=5.5, loc='upper left', frameon=False,
                  handlelength=1.0, borderpad=.1, labelspacing=.3)
axes[1][1].set_xlabel('LFC', fontsize=7)

fig.tight_layout()
fig.savefig(os.path.join(OUT, 'barcoding_hist.pdf'), bbox_inches='tight')
fig.savefig(os.path.join(OUT, 'barcoding_hist.png'), dpi=150, bbox_inches='tight')

st = pd.DataFrame(rec)
st.to_csv(os.path.join(OUT, 'barcoding_hist_source_data.csv'), index=False)
print(st.to_string(index=False))
print('wrote barcoding_hist.pdf to', OUT)
