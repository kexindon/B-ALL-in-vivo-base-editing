# B-ALL-in-vivo-base-editing

Code associated with Acosta, Johnson, Gould, Dong et al.

## Layout

```
F1–F4.ipynb              main figure notebooks
FS1–FS14*.ipynb          supplementary figure notebooks
LFC_FDR_calculation.ipynb   LFC + empirical-null FDR pipeline (writes LFC-FDR/)
figures/main/F<n>/       main figure panels, one folder per figure
figures/supplemental/FS<n>/  supplementary figure panels
validation/              source data for F4 (z-ratio, MEC017, MEC021, logos)
source-data/             shared reference tables (GENIE, COSMIC census, whitelist)
LFC-FDR/ counts/ crispresso/ mageck/ bean/ MLE/ NGS-scripts/   screen data + pipelines
old/                     superseded notebooks, legacy figure outputs
old/cas9-KO/             Cas9/KO material cut from the manuscript
```

Figure numbering follows the current manuscript, in which the Cas9/KO
figure was removed and every later supplementary figure shifted down by one.

## Notebook → figure

| Figure | Notebook |
|---|---|
| F1 | `F1.ipynb` — library generation |
| F2 | `F2.ipynb` — ABE screen QC, waterfall, volcano |
| F3 | `F3.ipynb` — focused library, barcoding |
| F4 | `F4.ipynb` — z-ratio, validation, in vivo |
| FS1 | `FS1.ipynb` — MBESv2 library description |
| FS6 | `FS6.ipynb` — ABE bottleneck analysis |
| FS7 | `FS7.ipynb` — MAGeCK benchmark (A,B) + LFC summarization (C,D) |
| FS8 | `FS8.ipynb` — analytical framework, sensor |
| FS9 | `FS9.ipynb` — sensor editing (A–C,E) + LFC vs editing (D) |
| FS10 | `FS10.ipynb` — CBE QC (A–F,H) + waterfall cutoffs (G) |
| FS11 | `FS11.ipynb` — focused library design |
| FS12 | `FS12.ipynb` — dynamic range |
| FS13 | `FS13.ipynb` — barcoding screen |
| FS14 | `FS14.ipynb` — focused EPO/BC QC |

FS2–FS5 are immunoblots and flow-cytometry gating, produced outside this
repository.

Cut from the manuscript but kept: `cut_CBE_focused_screen.ipynb` (CBE focused
screen) and `old/cas9-KO/` (Cas9/KO comparison notebook, sensor indel tables and
its figure script).

## Running the notebooks

Each figure notebook is self-contained and writes into its own folder under
`figures/`. Two environment variables point at large reference data kept
outside the repository:

- `LAB_DATA_ROOT` — AACR GENIE (default `~/Documents/GitHub/Database`)
- `LAB_OUTPUT_ROOT` — H2M database (default `~/Documents/GitHub/Output`)

**Do not re-run `LFC_FDR_calculation.ipynb` casually.** It regenerates every
table in `LFC-FDR/`, which all other notebooks read.
