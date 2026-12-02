"""Focused library gene set vs recurrently mutated genes in MSK-IMPACT Heme.

Alternative rendering of the library-composition panel as a Venn diagram.
Both sets are gene sets, so the areas mean something:

  left   genes with variants designed into the focused library (n = 127)
  right  genes mutated in >= 1% of heme patients in the cohort (n = 133)

The threshold matters and is stated in the figure: EVERY library gene on the
IMPACT-HEME-400 panel is mutated in at least one patient, so an unthresholded
Venn has an empty "library only" lobe and says nothing. At >= 1% the lobes
carry real meaning -- the intersection is the clinically recurrent core the
library was built on, the library-only lobe is rarer drivers kept on purpose
(ABL1, KIT, CTNNB1), and the cohort-only lobe is what a 127-gene library
cannot cover.

Writes mskheme_venn.pdf / .png at 89 mm single-column width.
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib_venn import venn2, venn2_circles

sys.path.insert(0, os.path.expanduser('~/.claude/skills/sci-plot/scripts'))
import kdplot as kp

BASE = '/Users/kexindong/Documents/GitHub/B-ALL-in-vivo-base-editing/'
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.environ.get('OUTDIR', HERE)

kp.setup()
MM = 1 / 25.4
PCT_CUT = 1.0

# ── Library gene set ──────────────────────────────────────────────────────
df = pd.read_csv(BASE + 'MBESv2_focused.csv', index_col=0, low_memory=False)
v = df[df['classification'] == 'targeting guide'].drop_duplicates('mutation_idx').copy()
v['gene_h'] = v['gene_name_h'].fillna(v['gene_name_m_corrected']).map(kp.human_symbol)
lib = set(v['gene_h'])
n_var = v.groupby('gene_h')['mutation_idx'].nunique()

mouse = (v.dropna(subset=['gene_name_m_corrected'])
          .groupby('gene_h')['gene_name_m_corrected']
          .agg(lambda s: s.mode().iloc[0]))


def dual(h):
    m = mouse.get(h)
    return f'{h}/{m}' if isinstance(m, str) else h


def ital(s):
    return f'$\\mathit{{{s}}}$'


# ── Cohort gene set ───────────────────────────────────────────────────────
freq = pd.read_csv(os.path.join(HERE, 'mskheme_gene_freq.csv'), index_col=0)
meta = pd.read_csv(os.path.join(HERE, 'mskheme_meta.csv')).iloc[0]
N_HEME = int(meta['n_pts_heme'])
rec = set(freq[freq['pct_heme'] >= PCT_CUT].index)

only_lib, both, only_rec = lib - rec, lib & rec, rec - lib
print(f'library {len(lib)} | recurrent {len(rec)} | '
      f'lib-only {len(only_lib)} both {len(both)} cohort-only {len(only_rec)}')

# ── Figure ════════════════════════════════════════════════════════════════
LIB_C = kp.GUIDE_COLORS.get('targeting', '#539ecd')
REC_C = '#d86c3c'

fig, ax = plt.subplots(figsize=(89 * MM, 78 * MM))
vd = venn2([lib, rec], set_labels=('', ''), ax=ax,
           set_colors=(LIB_C, REC_C), alpha=.55)
venn2_circles([lib, rec], ax=ax, linewidth=.6, color='black')

for pid in ('10', '11', '01'):
    lbl = vd.get_label_by_id(pid)
    if lbl is not None:
        lbl.set_fontsize(8)
        lbl.set_fontweight('bold')

# Set names as captions under each lobe, so the circles stay uncluttered.
ax.text(-.62, .60, f'Focused library\n{len(lib)} genes', ha='center', va='bottom',
        fontsize=6.5, color=LIB_C, fontweight='bold', linespacing=1.3)
ax.text(.62, .60, f'Mutated in $\\geq${PCT_CUT:.0f}% of\nheme patients\n{len(rec)} genes',
        ha='center', va='bottom', fontsize=6.5, color=REC_C, fontweight='bold',
        linespacing=1.3)

# Exemplars: the genes the manuscript names, plus the B-ALL workhorses.
EX_BOTH = ['FLT3', 'TP53', 'KRAS', 'NRAS', 'KMT2D', 'PAX5']
EX_LIB = ['SYK', 'SMO', 'ABL1', 'KIT']
EX_REC = ['SRSF2', 'PIM1', 'B2M']

for genes, pid, col in [(EX_BOTH, '11', 'black'),
                        (EX_LIB, '10', 'black'),
                        (EX_REC, '01', 'black')]:
    present = [g for g in genes if g in (only_lib if pid == '10'
                                         else both if pid == '11' else only_rec)]
    lbl = vd.get_label_by_id(pid)
    if lbl is None or not present:
        continue
    x, y = lbl.get_position()
    txt = '\n'.join(ital(dual(g)) if pid != '01' else ital(g) for g in present)
    ax.text(x, y - .09, txt, ha='center', va='top', fontsize=5.2, color=col,
            linespacing=1.35)

ax.set_title('Library genes are the recurrently mutated core\n'
             f'of haematologic malignancy (MSK-IMPACT Heme, n = {N_HEME:,})',
             fontsize=7)
fig.tight_layout()
fig.savefig(os.path.join(OUT, 'mskheme_venn.pdf'), bbox_inches='tight')
fig.savefig(os.path.join(OUT, 'mskheme_venn.png'), dpi=150, bbox_inches='tight')

# ── Source data ───────────────────────────────────────────────────────────
rows = []
for g in sorted(lib | rec):
    rows.append(dict(gene_human=g, gene_mouse=mouse.get(g),
                     n_variants_in_library=int(n_var.get(g, 0)),
                     pct_heme=float(freq['pct_heme'].get(g, np.nan)),
                     set=('both' if g in both else
                          'library_only' if g in only_lib else 'cohort_only')))
pd.DataFrame(rows).to_csv(os.path.join(OUT, 'mskheme_venn_source_data.csv'),
                          index=False)
print('wrote mskheme_venn.pdf to', OUT)
