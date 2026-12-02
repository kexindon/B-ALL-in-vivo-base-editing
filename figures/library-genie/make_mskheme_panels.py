"""Focused library vs the MSK-IMPACT Heme cohort (MSK, 2022).

2,383 myeloid and lymphoid neoplasms sequenced on the IMPACT-HEME-400 panel.
Every sample used the same panel, so per-gene denominators are uniform and
frequencies are directly comparable between genes.

Writes two standalone panels:
  mskheme_topgenes.pdf   library coverage of the most-mutated heme genes
  mskheme_scatter.pdf    variants designed per gene vs patient frequency

Gene labels are dual human/mouse (FLT3/Flt3). Mouse symbols come from the
library's own gene_name_m_corrected column, not from title-casing: TP53 maps
to Trp53, EIF1AX to Eif1ad19.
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

# Mouse symbol per human symbol, taken from the library itself.
mouse = (v.dropna(subset=['gene_name_m_corrected'])
          .groupby('gene_h')['gene_name_m_corrected']
          .agg(lambda s: s.mode().iloc[0]))


def dual(h):
    """'FLT3/Flt3' for library genes; plain human symbol otherwise.

    Genes absent from the library (shown in the top-gene panel as not
    covered) have no mouse ortholog in our data, so they stay human-only
    rather than getting a guessed title-case symbol.
    """
    m = mouse.get(h)
    return f'{h}/{m}' if isinstance(m, str) else h


def ital(s):
    return f'$\\mathit{{{s}}}$'


# ── GENIE heme frequencies ────────────────────────────────────────────────
freq = pd.read_csv(os.path.join(HERE, 'mskheme_gene_freq.csv'), index_col=0)
meta = pd.read_csv(os.path.join(HERE, 'mskheme_meta.csv')).iloc[0]
N_HEME, N_BALL = int(meta['n_pts_heme']), int(meta['n_pts_ball'])

j = freq.join(lib, how='left')
j['in_lib'] = j['n_var'].notna()
j['n_var'] = j['n_var'].fillna(0).astype(int)

# Library genes assayed on the panel. A library gene missing from `freq` was
# either not on the panel at all, or on it but never found mutated -- very
# different statements, so keep them apart.
panel = set(pd.read_csv(os.path.join(HERE, 'mskheme_panel_genes.csv'))['gene'])
lib_on_panel = [g for g in lib.index if g in panel]
lib_off_panel = [g for g in lib.index if g not in panel]
lib_zero = [g for g in lib_on_panel if g not in freq.index]
print(f'library genes: {len(lib)} | on panel: {len(lib_on_panel)} | '
      f'off panel: {len(lib_off_panel)} | on panel but never mutated: {len(lib_zero)}')

LIB_C, OTH_C = kp.GUIDE_COLORS.get('targeting', '#539ecd'), 'lightgrey'
TOP = 25

# ══ Panel A: top heme genes, library coverage ═════════════════════════════
top = j.head(TOP).iloc[::-1]
n_cap = int(j.head(TOP)['in_lib'].sum())

figA, axA = plt.subplots(figsize=(89 * MM, 95 * MM))
yy = np.arange(len(top))
axA.barh(yy, top['pct_heme'],
         color=[LIB_C if b else OTH_C for b in top['in_lib']],
         edgecolor='black', linewidth=.4, alpha=.9)
axA.set_yticks(yy)
axA.set_yticklabels([ital(dual(s)) for s in top.index])
axA.set_xlabel(f'Heme patients mutated (%)   (n = {N_HEME:,})')
axA.set_ylabel('')
axA.spines[['top', 'right']].set_visible(False)
axA.tick_params(labelsize=6, direction='out', length=3, width=.6)
axA.set_xlim(0, top['pct_heme'].max() * 1.22)
for i, (p, nv) in enumerate(zip(top['pct_heme'], top['n_var'])):
    if nv:
        axA.text(p + top['pct_heme'].max() * .015, i, str(nv), va='center',
                 fontsize=5, color='black')
axA.set_title(f'Top {TOP} mutated genes, MSK-IMPACT Heme\n'
              f'{n_cap}/{TOP} represented in the focused library', fontsize=7)
axA.legend(handles=[Patch(facecolor=LIB_C, edgecolor='black', lw=.4, label='In library'),
                    Patch(facecolor=OTH_C, edgecolor='black', lw=.4, label='Not in library')],
           loc='lower right', fontsize=6, frameon=False, handlelength=1.1,
           borderpad=.2, labelspacing=.3)
figA.tight_layout()
figA.savefig(os.path.join(OUT, 'mskheme_topgenes.pdf'), bbox_inches='tight')
figA.savefig(os.path.join(OUT, 'mskheme_topgenes.png'), dpi=150, bbox_inches='tight')

# ══ Panel C: variants designed vs patient frequency ═══════════════════════
s = j[j['in_lib']].copy()
s['x'] = s['pct_heme'].clip(lower=.03)

figC, axC = plt.subplots(figsize=(89 * MM, 80 * MM))
axC.scatter(s['x'], s['n_var'], s=14, color=LIB_C, edgecolors='black',
            linewidths=.3, alpha=.75, zorder=3)
axC.set_xscale('log')
axC.set_yscale('log')
axC.set_xlabel(f'Heme patients mutated (%)   (n = {N_HEME:,})')
axC.set_ylabel('Variants in library')
axC.spines[['top', 'right']].set_visible(False)
axC.tick_params(labelsize=6, direction='out', length=3, width=.6)
axC.set_yticks([1, 2, 5, 10, 20, 50, 100])
axC.get_yaxis().set_major_formatter(mpl.ticker.ScalarFormatter())
axC.set_ylim(.7, 160)

LABELS = ['TP53', 'KRAS', 'NRAS', 'FLT3', 'TET2', 'DNMT3A', 'KMT2D',
          'PAX5', 'SYK', 'SMO', 'IKZF1', 'CREBBP']
pts = [(s.loc[g, 'x'], s.loc[g, 'n_var']) for g in LABELS if g in s.index]
texts = [axC.text(x, y, ital(dual(g)), fontsize=5.5)
         for (x, y), g in zip(pts, [g for g in LABELS if g in s.index])]
adjust_text(texts, x=[p[0] for p in pts], y=[p[1] for p in pts], ax=axC,
            expand_points=(2.0, 2.2), force_text=(.6, .9),
            arrowprops=dict(arrowstyle='-', color='black', lw=.4,
                            shrinkA=3, shrinkB=2))

rho = s['pct_heme'].corr(s['n_var'], method='spearman')
r_p = np.log10(s['x']).corr(np.log10(s['n_var']), method='pearson')
axC.set_title(f'Library depth tracks clinical frequency\n'
              f'$\\rho$ = {rho:.2f} and R = {r_p:.2f}', fontsize=7)
figC.tight_layout()
figC.savefig(os.path.join(OUT, 'mskheme_scatter.pdf'), bbox_inches='tight')
figC.savefig(os.path.join(OUT, 'mskheme_scatter.png'), dpi=150, bbox_inches='tight')

# ── Source data, with both symbols ────────────────────────────────────────
src = j.reset_index().rename(columns={'Hugo_Symbol': 'gene_human'})
src['gene_mouse'] = src['gene_human'].map(mouse)
src['on_heme_panel'] = src['gene_human'].isin(panel)
src.to_csv(os.path.join(OUT, 'mskheme_coverage_source_data.csv'), index=False)

print(f'heme {N_HEME} | B-ALL {N_BALL} | top{TOP} captured {n_cap} | rho {rho:.3f}')
print(f'scatter n = {len(s)} library genes mutated in >=1 patient')
print('wrote mskheme_topgenes.pdf and mskheme_scatter.pdf to', OUT)
