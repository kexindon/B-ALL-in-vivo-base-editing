"""Build BEAN ReporterScreen objects for the ABE OG screen.

One screen per comparison, each with input (T=0) as the control condition:
  d15     : input(0) -> d5(5) -> d15(15)   true time series
  spleen  : input(0) -> spleen(1)          terminal organ, t=1 (no time axis)
  bm      : input(0) -> bonemarrow(1)      terminal organ, t=1
  men     : input(0) -> meninges(1)        terminal organ, t=1

Sensor editing rates (target_base_edit_perc_*) are attached per guide as
`edit_rate` and fed to BEAN via --guide-activity-col / --const-pi, since we
have per-guide rates but no per-allele count tables.

    python build_screen.py
"""
import os
import numpy as np
import pandas as pd
import bean as be

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")) + "/"
OUT = REPO + "bean/screens/"
os.makedirs(OUT, exist_ok=True)

COUNTS = REPO + "counts/og/OG_ABE_COUNTS.txt"
EMP = REPO + "LFC-FDR/ABE_OG_LFC_FDR.csv"

CTRL = ["non-targeting control", "safe-targeting control"]
NEGCTRL = "non-targeting control"  # BEAN's negctrl set, matching calls.py

# comparison -> {condition: (count columns, timepoint, sensor suffix)}
# input is always the control condition at T=0.
DESIGNS = {
    # d15 is built the SAME way as the tissue panels: two conditions, t=0/1,
    # d5 dropped. Using input/d5/d15 at t=0/5/15 instead makes this panel
    # non-comparable to the tissues (mu becomes per-day rather than
    # per-experiment) and the extra timepoint constrains the trajectory, which
    # the data violate (LFC(d15)/LFC(d5) median 0.87 vs 3.0 expected under
    # exponential growth). See git history for the 3-timepoint version.
    "d15": {
        "input": (["input_rep1", "input_rep2", "input_rep3"], 0, "input"),
        "d15":   (["d15_rep1", "d15_rep2", "d15_rep3"], 1, "d15"),
    },
    "spleen": {
        "input":  (["input_rep1", "input_rep2", "input_rep3"], 0, "input"),
        "spleen": (["spleen1", "spleen2", "spleen3", "spleen4"], 1, "spleen"),
    },
    "bm": {
        "input": (["input_rep1", "input_rep2", "input_rep3"], 0, "input"),
        "bm":    (["bonemarrow1", "bonemarrow2", "bonemarrow3",
                   "bonemarrow4", "bonemarrow5"], 1, "bm"),
    },
    "men": {
        "input": (["input_rep1", "input_rep2", "input_rep3"], 0, "input"),
        "men":   (["meninges1", "meninges2", "meninges3",
                   "meninges4", "meninges5"], 1, "men"),
    },
}


def load():
    cnt = pd.read_csv(COUNTS, sep="\t")
    emp = pd.read_csv(EMP, low_memory=False)
    emp = emp.loc[:, ~emp.columns.duplicated()]
    emp = emp.rename(columns={"gRNA_id": "sgRNA"})
    keep = ["sgRNA", "classification", "Gene"] + [
        c for c in emp.columns if c.startswith("target_base_edit_perc_")
    ]
    return cnt, emp[keep]


def build(name, design, cnt, emp):
    """Build one ReporterScreen. Replicates are balanced across conditions by
    position; BEAN's survival model needs the same replicate set in every
    condition, so we take min(n_rep) across conditions and index 1..n."""
    n_rep = min(len(v[0]) for v in design.values())

    guides = cnt[["sgRNA", "gene"]].copy().rename(columns={"gene": "gene_symbol"})
    guides = guides.merge(emp, on="sgRNA", how="left")
    guides["target"] = guides["sgRNA"]            # variant mode: 1 guide = 1 target
    guides["target_group"] = np.where(
        guides["classification"] == NEGCTRL, "negctrl", "variant"
    )

    # per-guide editing rate from the sensor, taken in the *selected* condition
    # (the non-input arm). fraction in [0,1]; floored off exact 0 so BEAN's
    # Dirichlet concentration stays positive.
    sel_suffix = [v[2] for k, v in design.items() if k != "input"][0]
    rate = pd.to_numeric(
        guides[f"target_base_edit_perc_{sel_suffix}"], errors="coerce"
    ) / 100.0
    rate = rate.clip(lower=1e-4, upper=1 - 1e-4).fillna(1e-4)
    guides["edit_rate"] = rate

    mats, samples = [], []
    for cond, (cols, tp, _) in design.items():
        for i in range(n_rep):
            mats.append(cnt[cols[i]].values)
            samples.append({"condition": cond, "time": tp, "replicate": f"rep{i+1}"})
    X = np.vstack(mats).T
    samples = pd.DataFrame(samples)
    samples.index = samples["condition"] + "_" + samples["replicate"]

    guides = guides.set_index("sgRNA")
    # X_bcmatch: BEAN expects barcode-matched counts as a separate layer. We have
    # a single count matrix (no separate bcmatch read-out), so X_bcmatch == X and
    # we pass --ignore-bcmatch at run time so it is not used as independent data.
    screen = be.ReporterScreen(
        X=X.astype(float),
        X_bcmatch=X.astype(float),
        guides=guides,
        samples=samples,
    )
    path = f"{OUT}ABE_OG_{name}.h5ad"
    screen.write(path)
    nz = int((guides["edit_rate"] <= 1e-3).sum())
    print(f"{name:7s} {X.shape[0]} guides x {X.shape[1]} samples "
          f"({n_rep} reps x {len(design)} conds)  "
          f"median edit_rate={guides['edit_rate'].median():.3f}  "
          f"near-zero={nz}  -> {path}")
    return path


if __name__ == "__main__":
    cnt, emp = load()
    print(f"counts: {cnt.shape}, empirical table: {emp.shape}")
    print(f"negctrl guides: {(emp.classification == NEGCTRL).sum()} "
          f"(BEAN --negctrl-col-value negctrl)")
    print()
    for name, design in DESIGNS.items():
        build(name, design, cnt, emp)
