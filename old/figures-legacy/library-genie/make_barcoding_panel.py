"""Figure 4 panel: what the paired barcoding screen buys you.

Three sub-panels, left to right:
  a  Control-guide LFC spread, T0 vs BC baseline, per tissue. Controls should
     sit at 0; their spread IS the noise floor. BC normalisation narrows it
     and removes the negative bias.
  b  Signal-to-noise: SD(targeting) / SD(controls). >1 means the targeting
     distribution is wider than the noise floor, i.e. real signal is resolvable.
  c  Consequence for hit calling: guides passing FDR <= 0.1 and |LFC| >= 1,
     split into targeting (recovered signal) and controls (false positives).

Run from the repo root or anywhere; paths are absolute.
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import seaborn as sns

sys.path.insert(0, os.path.expanduser('~/.claude/skills/sci-plot/scripts'))
import kdplot as kp

BASE = '/Users/kexindong/Documents/GitHub/B-ALL-in-vivo-base-editing/'
OUT = os.environ.get('OUTDIR', os.path.dirname(os.path.abspath(__file__)))

kp.setup()
MM = 1 / 25.4

CTRL = ['non-targeting control', 'safe-targeting control']
TISSUES = [('d15', 'In vitro\n(D15)'), ('spleen', 'Spleen'), ('bm', 'Bone\nmarrow')]
FDR_CUT, LFC_CUT = 0.1, 1.0

T0 = pd.read_csv(BASE + 'LFC-FDR/ABE_FC_EPO_T0_LFC_FDR.csv', low_memory=False)
BC = pd.read_csv(BASE + 'LFC-FDR/ABE_FC_EPO_TO_BC_LFC_FDR.csv', low_memory=False)

C_T0, C_BC = kp.categorical(2, 'nature')          # baseline colours
C_TARG = kp.GUIDE_COLORS.get('targeting', '#539ecd')

# ── Gather stats ──────────────────────────────────────────────────────────
rows = []
for cond, lab in TISSUES:
    lfc, fdr = f'LFC_median_{cond}', f'FDR_{cond}_fishers'
    for df, base in [(T0, 'T0'), (BC, 'BC')]:
        c = df[df['classification'].isin(CTRL)].dropna(subset=[lfc])
        t = df[df['classification'] == 'targeting guide'].dropna(subset=[lfc])
        ch = df[df['classification'].isin(CTRL)].dropna(subset=[lfc, fdr])
        th = df[df['classification'] == 'targeting guide'].dropna(subset=[lfc, fdr])
        rows.append(dict(
            tissue=lab, base=base,
            ctrl_sd=c[lfc].std(), ctrl_mean=c[lfc].mean(),
            targ_sd=t[lfc].std(), sn=t[lfc].std() / c[lfc].std(),
            n_ctrl_hit=int(((ch[fdr] <= FDR_CUT) & (ch[lfc].abs() >= LFC_CUT)).sum()),
            n_ctrl=len(ch),
            n_targ_hit=int(((th[fdr] <= FDR_CUT) & (th[lfc].abs() >= LFC_CUT)).sum()),
            n_targ=len(th)))
st = pd.DataFrame(rows)
st.to_csv(os.path.join(OUT, 'barcoding_panel_source_data.csv'), index=False)
print(st.to_string(index=False))

# ══ Figure ════════════════════════════════════════════════════════════════
fig = plt.figure(figsize=(183 * MM, 58 * MM))
gs = fig.add_gridspec(1, 3, width_ratios=[1.25, .9, 1.15], wspace=.48)
axA, axB, axC = (fig.add_subplot(gs[0, i]) for i in range(3))

x = np.arange(len(TISSUES))
w = .36

# ── a: control-guide LFC distributions ────────────────────────────────────
for off, (df, base, col) in enumerate([(T0, 'T0', C_T0), (BC, 'BC', C_BC)]):
    data = [df[df['classification'].isin(CTRL)][f'LFC_median_{c}'].dropna()
            for c, _ in TISSUES]
    bp = axA.boxplot(data, positions=x + (off - .5) * w, widths=w * .85,
                     patch_artist=True, showfliers=False,
                     medianprops=dict(color='black', lw=.8),
                     whiskerprops=dict(lw=.6), capprops=dict(lw=.6),
                     boxprops=dict(lw=.5))
    for patch in bp['boxes']:
        patch.set_facecolor(col)
        patch.set_alpha(.85)
        patch.set_edgecolor('black')

axA.axhline(0, color='black', lw=.8, ls='--', zorder=0)
axA.set_xticks(x)
axA.set_xticklabels([l for _, l in TISSUES], fontsize=6)
axA.set_ylabel('Control guide LFC')
axA.spines[['top', 'right']].set_visible(False)
axA.tick_params(labelsize=6, direction='out', length=3, width=.6)
axA.set_title('Noise floor: control guides\nshould sit at zero', fontsize=7)
axA.legend(handles=[Patch(facecolor=C_T0, edgecolor='black', lw=.5, label='Input (T0) baseline'),
                    Patch(facecolor=C_BC, edgecolor='black', lw=.5, label='Barcoding baseline')],
           loc='lower left', fontsize=5.5, frameon=False, handlelength=1.1,
           borderpad=.2, labelspacing=.3)

# annotate the SD shrinkage, on its own headroom strip above the boxes
lo, hi = axA.get_ylim()
axA.set_ylim(lo, hi + (hi - lo) * .22)
for i, (_, lab) in enumerate(TISSUES):
    s0 = st[(st.tissue == lab) & (st.base == 'T0')]['ctrl_sd'].iloc[0]
    s1 = st[(st.tissue == lab) & (st.base == 'BC')]['ctrl_sd'].iloc[0]
    axA.text(i, axA.get_ylim()[1] * .98, f'SD\n{s0:.2f}>{s1:.2f}',
             ha='center', va='top', fontsize=4.8, linespacing=1.1)

# ── b: signal-to-noise ────────────────────────────────────────────────────
for off, (base, col) in enumerate([('T0', C_T0), ('BC', C_BC)]):
    vals = [st[(st.tissue == l) & (st.base == base)]['sn'].iloc[0] for _, l in TISSUES]
    axB.bar(x + (off - .5) * w, vals, width=w * .85, color=col,
            edgecolor='black', linewidth=.5, alpha=.85)
    for xi, v in zip(x + (off - .5) * w, vals):
        axB.text(xi, v + .03, f'{v:.2f}', ha='center', va='bottom', fontsize=5)

axB.axhline(1, color='grey', lw=.8, ls=':', zorder=0)
axB.set_xticks(x)
axB.set_xticklabels([l for _, l in TISSUES], fontsize=6)
axB.set_ylabel('SD(targeting) / SD(controls)')
axB.set_ylim(0, 1.75)
axB.spines[['top', 'right']].set_visible(False)
axB.tick_params(labelsize=6, direction='out', length=3, width=.6)
axB.set_title('Signal resolvable above noise\n(>1, dotted line)', fontsize=7)
# The gain is in vivo; in vitro needs no barcoding reference.
axB.annotate('', xy=(1 + .5 * w, 1.52), xytext=(2 + .5 * w, 1.52),
             arrowprops=dict(arrowstyle='-', color='black', lw=.6))
axB.text(1.5 + .5 * w, 1.55, 'in vivo', ha='center', va='bottom', fontsize=5.5)

# ── c: hit calling consequence ────────────────────────────────────────────
for off, (base, hatch) in enumerate([('T0', ''), ('BC', '///')]):
    targ = [st[(st.tissue == l) & (st.base == base)]['n_targ_hit'].iloc[0] for _, l in TISSUES]
    ctrl = [st[(st.tissue == l) & (st.base == base)]['n_ctrl_hit'].iloc[0] for _, l in TISSUES]
    pos = x + (off - .5) * w
    axC.bar(pos, targ, width=w * .85, color=C_TARG, edgecolor='black',
            linewidth=.5, alpha=.9, hatch=hatch)
    axC.bar(pos, ctrl, bottom=targ, width=w * .85, color='lightgrey',
            edgecolor='black', linewidth=.5, hatch=hatch)
    for xi, tv in zip(pos, targ):
        axC.text(xi, tv / 2, str(tv), ha='center', va='center', fontsize=5.5,
                 color='white')

axC.set_xticks(x)
axC.set_xticklabels([l for _, l in TISSUES], fontsize=6)
axC.set_ylabel('Guides called')
axC.spines[['top', 'right']].set_visible(False)
axC.tick_params(labelsize=6, direction='out', length=3, width=.6)
axC.set_title(f'Hits at FDR ≤ {FDR_CUT}, |LFC| ≥ {int(LFC_CUT)}\n'
              'T0 (plain) vs BC (hatched)', fontsize=7)
axC.set_ylim(0, 62)
axC.legend(handles=[Patch(facecolor=C_TARG, edgecolor='black', lw=.5, label='Targeting'),
                    Patch(facecolor='lightgrey', edgecolor='black', lw=.5, label='Controls (false +)')],
           loc='upper center', ncol=2, fontsize=5.5, frameon=False,
           handlelength=1.1, borderpad=.2, labelspacing=.3,
           columnspacing=.8, bbox_to_anchor=(.5, 1.02))

kp.panel_labels([[axA, axB, axC]])

os.makedirs(OUT, exist_ok=True)
fig.savefig(os.path.join(OUT, 'barcoding_benefit.pdf'), bbox_inches='tight')
fig.savefig(os.path.join(OUT, 'barcoding_benefit.png'), dpi=150, bbox_inches='tight')
print('wrote barcoding_benefit.pdf to', OUT)
