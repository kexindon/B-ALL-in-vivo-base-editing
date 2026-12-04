"""Extract a GENIE v17.0 haematologic-malignancy mutation cohort and compute
per-gene patient-level frequencies. Caches a small derived table so the 737 MB
source file is read only once.
"""
import os
import pandas as pd

ROOT = os.environ.get('LAB_DATA_ROOT',
                      os.path.expanduser('~/Documents/GitHub/Database'))
G = os.path.join(ROOT, 'PublicDatabase/AACR-GENIE/v17.0')
OUT = os.path.dirname(os.path.abspath(__file__))

# Haematologic cancer types. Explicit list, not a regex: the regex sweep also
# catches Gestational Trophoblastic Disease and Angiomatoid Fibrous
# Histiocytoma, which are not haematologic.
HEME_TYPES = [
    'Leukemia',
    'B-Lymphoblastic Leukemia/Lymphoma',
    'T-Lymphoblastic Leukemia/Lymphoma',
    'Myeloproliferative Neoplasms',
    'Myelodysplastic Syndromes',
    'Myelodysplastic/Myeloproliferative Neoplasms',
    'Hodgkin Lymphoma',
    'Non-Hodgkin Lymphoma',
    'Mastocytosis',
    'Blastic Plasmacytoid Dendritic Cell Neoplasm',
    'Myeloid Neoplasms with Germ Line Predisposition',
]
# The B-ALL-relevant subset, used for the second frequency column.
BALL_TYPES = ['B-Lymphoblastic Leukemia/Lymphoma']

samp = pd.read_csv(os.path.join(G, 'data_clinical_sample.txt'), sep='\t',
                   comment='#', low_memory=False)
heme = samp[samp['CANCER_TYPE'].isin(HEME_TYPES)]
n_pts_heme = heme['PATIENT_ID'].nunique()
n_pts_ball = heme[heme['CANCER_TYPE'].isin(BALL_TYPES)]['PATIENT_ID'].nunique()
print(f'heme samples {len(heme)} | patients {n_pts_heme} | B-ALL patients {n_pts_ball}')

samp2pt = dict(zip(heme['SAMPLE_ID'], heme['PATIENT_ID']))
samp2ct = dict(zip(heme['SAMPLE_ID'], heme['CANCER_TYPE']))
keep = set(heme['SAMPLE_ID'])

usecols = ['Hugo_Symbol', 'Tumor_Sample_Barcode', 'Variant_Classification',
           'Variant_Type', 'HGVSp_Short']
chunks = []
for ch in pd.read_csv(os.path.join(G, 'data_mutations_extended.txt'), sep='\t',
                      comment='#', usecols=usecols, low_memory=False,
                      chunksize=1_000_000, na_values='Not Applicable'):
    chunks.append(ch[ch['Tumor_Sample_Barcode'].isin(keep)])
mut = pd.concat(chunks, ignore_index=True)
mut['PATIENT_ID'] = mut['Tumor_Sample_Barcode'].map(samp2pt)
mut['CANCER_TYPE'] = mut['Tumor_Sample_Barcode'].map(samp2ct)
print('heme mutation rows:', len(mut))

mut.to_csv(os.path.join(OUT, 'genie_heme_mutations.csv.gz'), index=False)

# ── Per-gene patient-level frequency ──────────────────────────────────────
# Count distinct PATIENTS per gene, so a patient with several samples or
# several mutations in one gene is counted once.
CODING = ['Missense_Mutation', 'Nonsense_Mutation', 'Splice_Site',
          'Frame_Shift_Del', 'Frame_Shift_Ins', 'In_Frame_Del',
          'In_Frame_Ins', 'Translation_Start_Site', 'Nonstop_Mutation']
coding = mut[mut['Variant_Classification'].isin(CODING)]

per_gene = (coding.groupby('Hugo_Symbol')['PATIENT_ID'].nunique()
            .rename('n_pts_heme').to_frame())
per_gene['pct_heme'] = 100 * per_gene['n_pts_heme'] / n_pts_heme

ball = coding[coding['CANCER_TYPE'].isin(BALL_TYPES)]
per_gene['n_pts_ball'] = (ball.groupby('Hugo_Symbol')['PATIENT_ID'].nunique()
                          .reindex(per_gene.index).fillna(0).astype(int))
per_gene['pct_ball'] = 100 * per_gene['n_pts_ball'] / n_pts_ball

per_gene = per_gene.sort_values('n_pts_heme', ascending=False)
per_gene.to_csv(os.path.join(OUT, 'genie_heme_gene_freq.csv'))

meta = pd.DataFrame([{'n_pts_heme': n_pts_heme, 'n_pts_ball': n_pts_ball,
                      'n_samples_heme': len(heme), 'genie_version': 'v17.0'}])
meta.to_csv(os.path.join(OUT, 'genie_heme_meta.csv'), index=False)

print(per_gene.head(25).to_string())
