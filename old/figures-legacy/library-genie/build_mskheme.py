"""Per-gene mutation frequencies in the MSK-IMPACT Heme cohort (MSK, 2022).

Cheng et al., targeted sequencing of 2,383 myeloid and lymphoid neoplasms on
the IMPACT-HEME-400 panel. Unlike the main AACR GENIE release, every sample
here was assayed on the SAME panel, so per-gene denominators are uniform and
frequencies are directly comparable between genes.
"""
import os
import pandas as pd

ROOT = os.environ.get('LAB_DATA_ROOT',
                      os.path.expanduser('~/Documents/GitHub/Database'))
H = os.path.join(ROOT, 'PublicDatabase/MSK-HEME/heme_msk_impact_2022')
OUT = os.path.dirname(os.path.abspath(__file__))

# Two samples carry a non-haematologic CANCER_TYPE; drop them.
NON_HEME = ['Cancer of Unknown Primary', 'Soft Tissue Sarcoma']
# B-ALL subset, for the disease modelled in this study.
BALL_TYPES = ['B-Lymphoblastic Leukemia/Lymphoma']

samp = pd.read_csv(os.path.join(H, 'data_clinical_sample.txt'), sep='\t',
                   comment='#', low_memory=False)
samp = samp[~samp['CANCER_TYPE'].isin(NON_HEME)]
# Keep only samples on the standard heme panel, so the denominator is uniform.
samp = samp[samp['GENE_PANEL'] == 'IMPACT-HEME-400']

n_pts = samp['PATIENT_ID'].nunique()
n_ball = samp[samp['CANCER_TYPE'].isin(BALL_TYPES)]['PATIENT_ID'].nunique()
print(f'samples {len(samp)} | patients {n_pts} | B-ALL patients {n_ball}')

samp2pt = dict(zip(samp['SAMPLE_ID'], samp['PATIENT_ID']))
samp2ct = dict(zip(samp['SAMPLE_ID'], samp['CANCER_TYPE']))

mut = pd.read_csv(os.path.join(H, 'data_mutations.txt'), sep='\t',
                  comment='#', low_memory=False)
mut = mut[mut['Tumor_Sample_Barcode'].isin(samp2pt)]
mut['PATIENT_ID'] = mut['Tumor_Sample_Barcode'].map(samp2pt)
mut['CANCER_TYPE'] = mut['Tumor_Sample_Barcode'].map(samp2ct)
print('mutation rows:', len(mut))

CODING = ['Missense_Mutation', 'Nonsense_Mutation', 'Splice_Site',
          'Frame_Shift_Del', 'Frame_Shift_Ins', 'In_Frame_Del',
          'In_Frame_Ins', 'Translation_Start_Site', 'Nonstop_Mutation']
coding = mut[mut['Variant_Classification'].isin(CODING)]

per_gene = (coding.groupby('Hugo_Symbol')['PATIENT_ID'].nunique()
            .rename('n_pts_heme').to_frame())
per_gene['pct_heme'] = 100 * per_gene['n_pts_heme'] / n_pts

ball = coding[coding['CANCER_TYPE'].isin(BALL_TYPES)]
per_gene['n_pts_ball'] = (ball.groupby('Hugo_Symbol')['PATIENT_ID'].nunique()
                          .reindex(per_gene.index).fillna(0).astype(int))
per_gene['pct_ball'] = 100 * per_gene['n_pts_ball'] / n_ball

per_gene = per_gene.sort_values('n_pts_heme', ascending=False)
per_gene.to_csv(os.path.join(OUT, 'mskheme_gene_freq.csv'))

# Genes on the panel: anything observed mutated at least once. Used to mark
# library genes that were assayed but never found mutated (0%), which is a
# different statement from "not assayed".
panel = sorted(mut['Hugo_Symbol'].dropna().unique())
pd.Series(panel, name='gene').to_csv(os.path.join(OUT, 'mskheme_panel_genes.csv'),
                                     index=False)

pd.DataFrame([{'n_pts_heme': n_pts, 'n_pts_ball': n_ball,
               'n_samples': len(samp), 'cohort': 'MSK-IMPACT Heme 2022',
               'panel': 'IMPACT-HEME-400', 'n_panel_genes': len(panel)}]) \
  .to_csv(os.path.join(OUT, 'mskheme_meta.csv'), index=False)

print(per_gene.head(25).to_string())
