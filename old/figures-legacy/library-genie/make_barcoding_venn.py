"""Replacement sub-panel c for barcoding_benefit.pdf, drawn as Venns.

The stacked-bar version showed only the hit TOTAL per baseline, which hides
that the two baselines disagree in both directions. The Venn shows the actual
set relationship: BC does not simply add hits on top of T0, it also discards
T0 calls (10 per tissue) that the barcoding control shows were engraftment
noise, while recovering hits T0 missed.

One Venn per tissue, targeting guides only. Control-guide (false-positive)
counts are printed under each Venn rather than drawn, since 1-7 guides out of
206 make unreadable circles.

Writes barcoding_venn.pdf / .png at 183 mm double-column width.
"""
import os
import sys

import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib_venn import venn2, venn2_circles

sys.path.insert(0, os.path.expanduser('~/.claude/skills/sci-plot/scripts'))
import kdplot as kp

BASE = '/Users/kexindong/Documents/GitHub/B-ALL-in-vivo-base-editing/'
OUT = os.environ.get('OUTDIR', os.path.dirname(os.path.abspath(__file__)))

kp.setup()
MM = 1 / 25.4

CTRL = ['non-targeting control', 'safe-targeting control']
TISSUES = [('d15', 'In vitro (D15)'), ('spleen', 'Spleen'), ('bm', 'Bone marrow')]
FDR_CUT, LFC_CUT = 0.1, 1.0

T0 = pd.read_csv(BASE + 'LFC-FDR/ABE_FC_EPO_T0_LFC_FDR.csv', low_memory=False)
BC = pd.read_csv(BASE + 'LFC-FDR/ABE_FC_EPO_TO_BC_LFC_FDR.csv', low_memory=False)

C_T0, C_BC = kp.categorical(2, 'nature')


def hits(df, cond, classes):
    lfc, fdr = f'LFC_median_{cond}', f'FDR_{cond}_fishers'
    d = df[df['classification'].isin(classes)].dropna(subset=[lfc, fdr])
    return set(d[(d[fdr] <= FDR_CUT) & (d[lfc].abs() >= LFC_CUT)]['gRNA_id'])


fig, axs = plt.subplots(1, 3, figsize=(183 * MM, 58 * MM))
fig.subplots_adjust(top=.74, bottom=.14, wspace=.05)

rows = []
for ax, (cond, lab) in zip(axs, TISSUES):
    a = hits(T0, cond, ['targeting guide'])
    b = hits(BC, cond, ['targeting guide'])
    ca = hits(T0, cond, CTRL)
    cb = hits(BC, cond, CTRL)
    rows.append(dict(tissue=lab, targ_T0_only=len(a - b), targ_both=len(a & b),
                     targ_BC_only=len(b - a), targ_T0=len(a), targ_BC=len(b),
                     ctrl_T0=len(ca), ctrl_BC=len(cb)))

    vd = venn2([a, b], set_labels=('', ''), ax=ax,
               set_colors=(C_T0, C_BC), alpha=.6)
    venn2_circles([a, b], ax=ax, linewidth=.6, color='black')
    for pid in ('10', '11', '01'):
        lb = vd.get_label_by_id(pid)
        if lb is not None:
            lb.set_fontsize(7.5)
            lb.set_fontweight('bold')

    ax.set_title(lab, fontsize=7, pad=4)
    # False positives spelled out, not drawn: 1-7 of 206 makes no readable circle.
    ax.text(.5, -.02, f'Control guides called  {len(ca)} > {len(cb)}  (of 206)',
            transform=ax.transAxes, ha='center', va='top', fontsize=5.5,
            color='dimgrey')

fig.legend(handles=[Patch(facecolor=C_T0, edgecolor='black', lw=.5, alpha=.6,
                          label='Input (T0) baseline'),
                    Patch(facecolor=C_BC, edgecolor='black', lw=.5, alpha=.6,
                          label='Barcoding baseline')],
           loc='upper center', bbox_to_anchor=(.5, .90), ncol=2,
           fontsize=6, frameon=False, handlelength=1.2, columnspacing=1.6)

fig.suptitle(f'Targeting guides called at FDR $\\leq$ {FDR_CUT} and '
             f'|LFC| $\\geq$ {int(LFC_CUT)}', fontsize=7, y=.99)
fig.savefig(os.path.join(OUT, 'barcoding_venn.pdf'), bbox_inches='tight')
fig.savefig(os.path.join(OUT, 'barcoding_venn.png'), dpi=150, bbox_inches='tight')

st = pd.DataFrame(rows)
st.to_csv(os.path.join(OUT, 'barcoding_venn_source_data.csv'), index=False)
print(st.to_string(index=False))
print('wrote barcoding_venn.pdf to', OUT)
