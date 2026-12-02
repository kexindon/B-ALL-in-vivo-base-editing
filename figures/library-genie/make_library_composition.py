"""Focused library composition panel.

Claim supported: "the collection of mutations in this library, while small, was
diverse, containing variants in well-characterized drivers of blood cancer
progression and therapy resistance (e.g. Syk, Flt3, Smo)".

a: every gene in the library, rank-ordered by variant count, coloured by COSMIC
   role -- the long tail is the evidence for breadth. Named examples annotated
   where they actually sit.
b: composition of the library by guide class and, for targeting guides, by
   COSMIC role.
"""
import os
import sys
import re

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
CGC = BASE + 'source-data/Census_allSun Nov 17 02_26_47 2024.csv'

kp.setup()
MM = 1 / 25.4

# ── Load library, variant level, targeting guides only ────────────────────
df = pd.read_csv(BASE + 'MBESv2_focused.csv', index_col=0, low_memory=False)
v = df[df['classification'] == 'targeting guide'].drop_duplicates('mutation_idx').copy()

# Human symbol where annotated; the mouse-designed truncation variants carry
# only a mouse symbol, so map those up. human_symbol handles Trp53 -> TP53.
v['gene_h'] = v['gene_name_h'].fillna(v['gene_name_m_corrected']).map(kp.human_symbol)
assert v['gene_h'].notna().all(), 'unmapped gene symbol'

# ── COSMIC Cancer Gene Census annotation ──────────────────────────────────
cgc = pd.read_csv(CGC)
cgc['G'] = cgc['Gene Symbol'].str.upper()
cgc = cgc.drop_duplicates('G').set_index('G')

HEME = re.compile(r'leukaem|leukem|lymphom|myelo|myeloid|ALL|AML|CLL|CML|MDS|MPN', re.I)


def simplify_role(r):
    r = str(r)
    on, ts = 'oncogene' in r, 'TSG' in r
    if on and ts:
        return 'Oncogene/TSG'
    if on:
        return 'Oncogene'
    if ts:
        return 'TSG'
    return 'Undefined'


v['role'] = v['gene_h'].map(cgc['Role in Cancer']).map(simplify_role)
v['tier'] = v['gene_h'].map(cgc['Tier'])
v['heme'] = (v['gene_h'].map(cgc['Tumour Types(Somatic)']).fillna('')
             .str.contains(HEME))

# ── Per-gene table ────────────────────────────────────────────────────────
g = (v.groupby('gene_h')
      .agg(n=('mutation_idx', 'nunique'),
           role=('role', 'first'),
           heme=('heme', 'first'))
      .sort_values('n', ascending=False))

n_var, n_gene = int(g['n'].sum()), len(g)
n_cgc = int(g.index.isin(cgc.index).sum())
n_heme = int(g['heme'].sum())
med = int(g['n'].median())

print(f'{n_var} variants | {n_gene} genes | {n_cgc} in CGC | {n_heme} heme | median {med}/gene')

EXAMPLES = ['SYK', 'FLT3', 'SMO']
ROLES = ['Oncogene', 'Oncogene/TSG', 'TSG', 'Undefined']

# ══ Figure ════════════════════════════════════════════════════════════════
fig = plt.figure(figsize=(183 * MM, 62 * MM))
gs = fig.add_gridspec(1, 2, width_ratios=[3.1, 1], wspace=.3)
ax = fig.add_subplot(gs[0, 0])
ax2 = fig.add_subplot(gs[0, 1])

# ── a: every gene, rank-ordered ───────────────────────────────────────────
xx = np.arange(len(g))
colors = [kp.COSMIC_COLORS[r] for r in g['role']]
ax.bar(xx, g['n'], color=colors, edgecolor='none', width=.85)

ax.set_xlabel(f'Genes, ranked by no. of variants (n = {n_gene})')
ax.set_ylabel('No. of variants')
ax.spines[['top', 'right']].set_visible(False)
ax.tick_params(axis='both', which='major', labelsize=6, direction='out',
               length=3, width=.6)
ax.set_xlim(-1.5, len(g) + .5)
ax.set_ylim(0, g['n'].max() * 1.22)

# annotate the named driver examples where they actually sit; stagger the
# text so neighbouring ranks (SYK at 91, SMO at 95) do not collide
_stagger = {'FLT3': .46, 'SYK': .30, 'SMO': .62}
for name in EXAMPLES:
    if name not in g.index:
        continue
    i = g.index.get_loc(name)
    ax.annotate(f'$\\mathit{{{name.capitalize()}}}$',
                xy=(i, g['n'].iloc[i]),
                xytext=(i, g['n'].max() * _stagger.get(name, .40)),
                ha='center', va='bottom', fontsize=6,
                arrowprops=dict(arrowstyle='-', color='black', lw=.5,
                                shrinkA=1, shrinkB=1))

# the most-represented gene, for orientation
ax.text(0, g['n'].iloc[0] + g['n'].max() * .025,
        f'$\\mathit{{{g.index[0]}}}$', ha='center', va='bottom', fontsize=5.5)

ax.axhline(med, color='grey', ls='--', lw=.8, zorder=0)
ax.text(len(g), med, f' median {med}', fontsize=5.5, color='grey',
        va='center', ha='left')

handles = [Patch(facecolor=kp.COSMIC_COLORS[r], label=r) for r in ROLES]
ax.legend(handles=handles, loc='upper right', fontsize=6, frameon=False,
          handlelength=1.1, borderpad=.2, labelspacing=.3,
          title='COSMIC role', title_fontsize=6)

# ── b: library composition ────────────────────────────────────────────────
cls = df['classification'].value_counts()
comp = {
    'Targeting': int(cls.get('targeting guide', 0)),
    'Essential\ntruncation': int(cls.get('essential truncation guide', 0)),
    'Safe-\ntargeting': int(cls.get('safe-targeting control', 0)),
    'Non-\ntargeting': int(cls.get('non-targeting control', 0)),
}
cc = [kp.GUIDE_COLORS.get('targeting', '#539ecd'), 'grey', 'grey', 'grey']
bx = np.arange(len(comp))
ax2.bar(bx, list(comp.values()), width=.7, color=cc,
        edgecolor='black', linewidth=.5, alpha=.85)
for i, val in enumerate(comp.values()):
    ax2.text(i, val + 18, str(val), ha='center', va='bottom', fontsize=5.5)

ax2.set_xticks(bx)
ax2.set_xticklabels([k.replace('\n', ' ') for k in comp],
                    fontsize=5.5, rotation=45, ha='right',
                    rotation_mode='anchor')
ax2.set_ylabel('No. of sgRNAs')
ax2.set_ylim(0, max(comp.values()) * 1.18)
ax2.spines[['top', 'right']].set_visible(False)
ax2.tick_params(axis='both', which='major', labelsize=6, direction='out',
                length=3, width=.6)
ax2.set_title(f'{int(cls.sum())} sgRNAs', fontsize=7)

kp.panel_labels([[ax, ax2]])

os.makedirs(OUT, exist_ok=True)
fig.savefig(os.path.join(OUT, 'library_composition.pdf'), bbox_inches='tight')
fig.savefig(os.path.join(OUT, 'library_composition.png'), dpi=150, bbox_inches='tight')
print('wrote', OUT)

# ── Source data ───────────────────────────────────────────────────────────
(g.reset_index()
  .rename(columns={'gene_h': 'gene', 'n': 'n_variants', 'role': 'cosmic_role',
                   'heme': 'heme_associated'})
  .to_csv(os.path.join(OUT, 'library_composition_source_data.csv'), index=False))
