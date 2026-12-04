"""BEAN hit calls for ABE OG, merged onto the existing Empirical/MAGeCK table.

Extends mageck/scripts/calls.py with a 4th method: BEAN survival-mode
(BEAN-Uniform, i.e. --uniform-edit).

IMPORTANT CAVEATS, recorded here so the figure is reproducible:

1. BEAN-Uniform, not full BEAN. The released crispr-bean 1.2.2 cannot take
   per-guide editing rates for *survival* screens:
     - `--guide-activity-col` is never read (it appears only in two validation
       checks in bean/model/run.py, lines 223 and 234; no model consumes it).
     - `--const-pi` has an inverted check (raises when the column IS given) and
       `MixtureNormalConstPiModel` exists only in the sorting module; there is
       no survival ConstPi model.
   Editing rates in survival mode can only come from per-allele count tables in
   `screen.uns`, which this screen does not have. Sensor information therefore
   enters the comparison via the separate EC-LFC column, not via BEAN.

2. Timepoints. input=0 is the control condition (T=0) in all four panels.
     - d15 panel: input/d5/d15 at t=0/5/15 (a real time series).
     - tissue panels: input -> tissue at t=0/1. There is no time axis for a
       terminal organ harvest, so t=1 is a placeholder. `mu` is then
       per-experiment, NOT per-day, and is not on the same scale as the d15
       panel's `mu`. Recorded because `mu` scales with the chosen t.

3. The d15 panel violates the model's core assumption. Under exponential
   growth LFC(d15) should be ~3x LFC(d5); the observed median ratio is 0.87,
   i.e. effects plateau after d5. BEAN's single constant growth rate cannot
   fit that, and d15 `mu` correlates ~0 with the empirical LFC (rho=-0.08 at
   t=0/5/15, +0.02 at t=0/1/2). Treat the d15 BEAN row as a negative result
   about the model's fit, not as a variant ranking.

4. BEAN significance is |z|>1.96 with NO multiple-testing correction, while
   the other three rows are FDR-based. Control false-positive counts are
   reported in the figure legend for this reason.

    python bean_calls.py
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "..", "mageck", "scripts"))
from calls import table, EMP, TITLES, CTRL, FDR, LFC, REPO, bh  # noqa: E402

BEAN_DIR = REPO + "bean/results/"
Z_THRESH = 1.96
BEAN_Z = "mu_z_adj"      # docs' precedence: mu_z_adj > mu_z_scaled > mu_z
BEAN_MU = "mu"           # raw posterior mean. NOT mu_scaled: mu_scaled and mu_z_adj
                         # do not share a zero (ctrl median sits at +0.43 in spleen)
                         # and their signs disagree for up to 339/1034 guides, so
                         # mu_scaled cannot be paired with mu_z_adj on one plot.

# per-guide sensor editing rate column used for EC-LFC, per tissue
SENSOR = {"d15": "target_base_edit_perc_d15", "spleen": "target_base_edit_perc_spleen",
          "bm": "target_base_edit_perc_bm", "men": "target_base_edit_perc_men"}
MIN_RATE = 0.05  # floor for EC-LFC; below this the division is meaningless


def load_bean(e):
    p = (f"{BEAN_DIR}{e}_uniform/bean_run_result.ABE_OG_{e}/"
         f"bean_element_result.Normal.csv")
    b = pd.read_csv(p).rename(columns={"target": "gRNA_id"})
    b["bean_hit"] = b[BEAN_Z].abs() > Z_THRESH
    keep = ["gRNA_id", "mu", "mu_sd", "mu_z", "mu_scaled", "mu_z_scaled",
            BEAN_Z, "bean_hit", "edit_rate_mean"]
    return b[[c for c in keep if c in b.columns]]


def add_ec_lfc(d, e, emp_full):
    """Editing-corrected LFC: empirical LFC / sensor editing rate.

    This is BEAN's own EC-LFC comparator (their ref 23) and the closest thing
    to 'use the sensor quantitatively' available without allele tables. It
    propagates no uncertainty -- a guide at 5% editing is amplified 20x -- so
    its p-values are the empirical ones, unchanged; only the effect size moves.
    """
    rate = pd.to_numeric(emp_full[SENSOR[e]], errors="coerce") / 100.0
    rate = rate.where(rate >= MIN_RATE)
    ec = pd.DataFrame({"gRNA_id": emp_full["gRNA_id"],
                       "ec_rate": rate})
    d = d.merge(ec, on="gRNA_id", how="left")
    d["ec_LFC"] = d["emp_LFC"] / d["ec_rate"]
    d["ec_FDR"] = d["emp_FDR"]
    d["ec_hit"] = (d.ec_FDR < FDR) & (d.ec_LFC.abs() > LFC) & d.ec_rate.notna()
    return d


def bean_table(input100=False):
    T = table(input100)
    emp_full = pd.read_csv(REPO + "LFC-FDR/ABE_OG_LFC_FDR.csv", low_memory=False)
    emp_full = emp_full.loc[:, ~emp_full.columns.duplicated()]
    out = {}
    for e in EMP:
        d = T[e].merge(load_bean(e), on="gRNA_id", how="inner")
        out[e] = add_ec_lfc(d, e, emp_full)
    return out


if __name__ == "__main__":
    input100 = "--input100" in sys.argv
    rows = []
    for (e, d), t in zip(bean_table(input100).items(), TITLES):
        tg = d[d.classification == "targeting guide"]
        c = d[d.classification.isin(CTRL)]
        r = {"tissue": t, "n targeting": len(tg)}
        for k, lab in [("emp_hit", "Empirical"), ("default_hit", "MAGeCK"),
                       ("nc_hit", "MAGeCK-NC"), ("ec_hit", "EC-LFC"),
                       ("bean_hit", "BEAN")]:
            r[f"{lab} hits"] = int(tg[k].sum())
            r[f"{lab} ctrlFP"] = f"{int(c[k].sum())}/{len(c)}"
        r["rho(emp,BEAN)"] = round(tg["emp_LFC"].corr(tg[BEAN_MU], method="spearman"), 3)
        r["rho(emp,EC)"] = round(tg["emp_LFC"].corr(tg["ec_LFC"], method="spearman"), 3)
        r["emp&BEAN"] = int((tg.emp_hit & tg.bean_hit).sum())
        rows.append(r)
    pd.set_option("display.width", 260)
    print(pd.DataFrame(rows).set_index("tissue").T.to_string())
