"""Focused library vs AACR GENIE v17.0 haematologic malignancies.

Supports: the library is small but covers genes recurrently mutated in real
blood-cancer patients, including well-characterised drivers.

a  Library coverage of the most frequently mutated heme driver genes
   (top 25 GENIE heme genes; bar = % of heme patients mutated; coloured by
   whether the gene is in the focused library; library variant count annotated)
b  Library genes ranked by B-ALL patient frequency (the disease modelled here)
c  Variants designed per gene vs patient frequency in GENIE heme
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import seaborn as sns
from adjustText import adjust_text

sys.path.insert(0, os.path.expanduser('~/.claude/skills/sci-plot/scripts'))
import kdplot as kp

BASE = '/Users/kexindong/Documents/GitHub/B-ALL-in-vivo-base-editing/'
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.environ.get('OUTDIR', HERE)

kp.setup()
MM = 1 / 25.4

# ── Library, variant level, targeting guides only ─────────────────────────
df = pd.read_csv(BASE + 'MBESv2_focused.csv', index_col=0, low_memory=False)
v = df[df['classification'] == 'targeting guide'].drop_duplicates('mutation_idx').copy()
v['gene_h'] = v['gene_name_h'].fillna(v['gene_name_m_corrected']).map(kp.human_symbol)
lib = v.groupby('gene_h')['mutation_idx'].nunique().rename('n_var')

# ── GENIE heme frequencies ────────────────────────────────────────────────
freq = pd.read_csv(os.path.join(HERE, 'genie_heme_gene_freq.csv'), index_col=0)
meta = pd.read_csv(os.path.join(HERE, 'genie_heme_meta.csv')).iloc[0]
N_HEME, N_BALL = int(meta['n_pts_heme']), int(meta['n_pts_ball'])

j = freq.join(lib, how='left')
j['in_lib'] = j['n_var'].notna()
j['n_var'] = j['n_var'].fillna(0).astype(int)

TOP = 25
top = j.head(TOP).iloc[::-1]
n_cap = int(j.head(TOP)['in_lib'].sum())

LIB_C, OTH_C = kp.GUIDE_COLORS.get('targeting', '#539ecd'), 'lightgrey'

# ══ Figure ════════════════════════════════════════════════════════════════
fig = plt.figure(figsize=(183 * MM, 95 * MM))
gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.15], wspace=.55)
axA = fig.add_subplot(gs[0, 0])
axB = fig.add_subplot(gs[0, 1])
axC = fig.add_subplot(gs[0, 2])

# ── a: top heme genes, library coverage ───────────────────────────────────
yy = np.arange(len(top))
axA.barh(yy, top['pct_heme'],
         color=[LIB_C if b else OTH_C for b in top['in_lib']],
         edgecolor='black', linewidth=.4, alpha=.9)
axA.set_yticks(yy)
axA.set_yticklabels([f'$\\mathit{{{s}}}$' for s in top.index])
axA.set_xlabel(f'Heme patients mutated (%)\n(n = {N_HEME:,})')
axA.set_ylabel('')
axA.spines[['top', 'right']].set_visible(False)
axA.tick_params(labelsize=6, direction='out', length=3, width=.6)
axA.set_xlim(0, top['pct_heme'].max() * 1.26)
for i, (p, nv) in enumerate(zip(top['pct_heme'], top['n_var'])):
    if nv:
        axA.text(p + top['pct_heme'].max() * .02, i, str(nv), va='center',
                 fontsize=5, color='black')
axA.set_title(f'Top {TOP} mutated genes\n{n_cap}/{TOP} in library', fontsize=7)
axA.legend(handles=[Patch(facecolor=LIB_C, edgecolor='black', lw=.4, label='In library'),
                    Patch(facecolor=OTH_C, edgecolor='black', lw=.4, label='Not in library')],
           loc='lower right', fontsize=6, frameon=False, handlelength=1.1,
           borderpad=.2, labelspacing=.3)

# ── b: library genes by B-ALL frequency ───────────────────────────────────
inlib = j[j['in_lib']].sort_values('pct_ball', ascending=False).head(TOP).iloc[::-1]
yy2 = np.arange(len(inlib))
axB.barh(yy2, inlib['pct_ball'], color=kp.COSMIC_COLORS['Oncogene/TSG'],
         edgecolor='black', linewidth=.4, alpha=.85)
axB.set_yticks(yy2)
axB.set_yticklabels([f'$\\mathit{{{s}}}$' for s in inlib.index])
axB.set_xlabel(f'B-ALL patients mutated (%)\n(n = {N_BALL:,})')
axB.set_ylabel('')
axB.spines[['top', 'right']].set_visible(False)
axB.tick_params(labelsize=6, direction='out', length=3, width=.6)
axB.set_title(f'Library genes most mutated\nin B-ALL', fontsize=7)

# ── c: variants designed vs patient frequency ─────────────────────────────
s = j[j['in_lib']].copy()
s['x'] = s['pct_heme'].clip(lower=.03)
axC.scatter(s['x'], s['n_var'], s=14, color=LIB_C, edgecolors='black',
            linewidths=.3, alpha=.75, zorder=3)
axC.set_xscale('log')
axC.set_yscale('log')
axC.set_xlabel('Heme patients mutated (%)')
axC.set_ylabel('Variants in library')
axC.spines[['top', 'right']].set_visible(False)
axC.tick_params(labelsize=6, direction='out', length=3, width=.6)

LABELS = ['TP53', 'KRAS', 'NRAS', 'FLT3', 'TET2', 'DNMT3A', 'KMT2D',
          'PAX5', 'SYK', 'SMO', 'IKZF1', 'CREBBP']
texts = []
for gname in LABELS:
    if gname in s.index:
        r = s.loc[gname]
        texts.append(axC.text(r['x'], r['n_var'], f'$\\mathit{{{gname}}}$',
                              fontsize=5.5))
adjust_text(texts, ax=axC, expand_points=(1.6, 1.8), force_text=(.4, .6),
            arrowprops=dict(arrowstyle='-', color='black', lw=.4))
axC.set_yticks([1, 2, 5, 10, 20, 50, 100])
axC.get_yaxis().set_major_formatter(mpl.ticker.ScalarFormatter())
axC.set_ylim(.7, 150)

rho = s['pct_heme'].corr(s['n_var'], method='spearman')
r_p = np.log10(s['x']).corr(np.log10(s['n_var']), method='pearson')
axC.set_title(f'$\\rho$ = {rho:.2f} and R = {r_p:.2f}', fontsize=7)

kp.panel_labels([[axA, axB, axC]])

os.makedirs(OUT, exist_ok=True)
fig.savefig(os.path.join(OUT, 'genie_heme_coverage.pdf'), bbox_inches='tight')
fig.savefig(os.path.join(OUT, 'genie_heme_coverage.png'), dpi=150, bbox_inches='tight')

# ── Source data ───────────────────────────────────────────────────────────
(j.reset_index().rename(columns={'index': 'gene', 'Hugo_Symbol': 'gene'})
  .to_csv(os.path.join(OUT, 'genie_heme_coverage_source_data.csv'), index=False))

print(f'heme patients {N_HEME} | B-ALL {N_BALL}')
print(f'library genes in GENIE heme: {int(j["in_lib"].sum())} of {len(lib)}')
print(f'top{TOP} captured: {n_cap}')
print(f'spearman rho {rho:.3f} | pearson(log) {r_p:.3f}')
print('wrote', OUT)
