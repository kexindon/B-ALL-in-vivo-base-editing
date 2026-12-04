"""Build BEAN ReporterScreen objects WITH sensor editing data, from CRISPResso2 output.

This is the full-BEAN version of build_screen.py. BEAN's survival model does not
need a full per-allele table: data_class.py builds a 2-allele (edited /
non-edited) structure itself from

    edited_control    = screen_control.layers["edits"]
    nonedited_control = X_bcmatch_control - edited_control

so the only inputs required are, per guide per sample:
    layers["edits"]      -> CRISPResso `target_base_edit`  (edited read count)
    layers["X_bcmatch"]  -> CRISPResso `Reads_aligned_all_amplicons` (total)

Both are direct measurements in crispresso/og/ABE/*.csv -- nothing is
reconstructed or synthesised.

X (the selection readout) stays the guide count matrix from counts/og/, exactly
as in build_screen.py. The sensor amplicon and the guide library are sequenced
separately, so X and X_bcmatch have different depths; BEAN fits its own size
factors per layer, which is why --ignore-bcmatch is NOT passed here.

    python build_screen_sensor.py
"""
import os

import numpy as np
import pandas as pd
import bean as be

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")) + "/"
OUT = REPO + "bean/screens_sensor/"
os.makedirs(OUT, exist_ok=True)

COUNTS = REPO + "counts/og/OG_ABE_COUNTS.txt"
EMP = REPO + "LFC-FDR/ABE_OG_LFC_FDR.csv"
CRISPR = REPO + "crispresso/og/ABE/"

NEGCTRL = "non-targeting control"

# comparison -> {condition: (count cols, crispresso files, timepoint)}
# Count columns and CRISPResso files are matched by replicate position.
DESIGNS = {
    "d15": {
        "input": (["input_rep1", "input_rep2", "input_rep3"],
                  ["input_rep1", "input_rep2", "input_rep3"], 0),
        "d15":   (["d15_rep1", "d15_rep2", "d15_rep3"],
                  ["d15_rep1", "d15_rep2", "d15_rep3"], 1),
    },
    "spleen": {
        "input":  (["input_rep1", "input_rep2", "input_rep3"],
                   ["input_rep1", "input_rep2", "input_rep3"], 0),
        "spleen": (["spleen1", "spleen2", "spleen3", "spleen4"],
                   ["spleen_rep1", "spleen_rep2", "spleen_rep3", "spleen_rep4"], 1),
    },
    "bm": {
        "input": (["input_rep1", "input_rep2", "input_rep3"],
                  ["input_rep1", "input_rep2", "input_rep3"], 0),
        "bm":    ([f"bonemarrow{i}" for i in range(1, 6)],
                  [f"bonemarrow_rep{i}" for i in range(1, 6)], 1),
    },
    "men": {
        "input": (["input_rep1", "input_rep2", "input_rep3"],
                  ["input_rep1", "input_rep2", "input_rep3"], 0),
        "men":   ([f"meninges{i}" for i in range(1, 6)],
                  [f"meninges_rep{i}" for i in range(1, 6)], 1),
    },
}

# CRISPResso columns. target_base_edit counts reads carrying the intended base
# change; correct_edit is the stricter "intended edit and nothing else". We use
# target_base_edit so that bystander-containing reads still count as edited,
# matching how BEAN's 2-allele split is meant to partition reads.
EDIT_COL = "target_base_edit"
TOTAL_COL = "Reads_aligned_all_amplicons"


def crispresso(fname, order):
    """Per-guide edited and total sensor reads, reindexed to the guide order."""
    d = pd.read_csv(f"{CRISPR}{fname}_ABE.csv")
    d = d.drop_duplicates("Guide_ID").set_index("Guide_ID")
    e = d[EDIT_COL].reindex(order).fillna(0).to_numpy(float)
    n = d[TOTAL_COL].reindex(order).fillna(0).to_numpy(float)
    e = np.minimum(e, n)          # edited can never exceed aligned
    return e, n


def build(name, design, cnt, emp):
    n_rep = min(len(v[0]) for v in design.values())
    order = cnt["sgRNA"].tolist()

    guides = cnt[["sgRNA", "gene"]].rename(columns={"gene": "gene_symbol"})
    guides = guides.merge(emp, on="sgRNA", how="left")
    guides["target"] = guides["sgRNA"]
    guides["target_group"] = np.where(
        guides["classification"] == NEGCTRL, "negctrl", "variant")
    # cli/run.py:121 only falls back to the allele-table route when guides has
    # no "edit_rate" column, so supplying it here is the supported way to pass
    # measured per-guide editing rates in variant mode. Rate is taken from the
    # SELECTED condition's CRISPResso output (input is ~0% by design).

    sel = [c for c in design if c != "input"][0]
    se, sn = crispresso(design[sel][1][0], order)
    with np.errstate(divide="ignore", invalid="ignore"):
        guides["edit_rate"] = np.where(sn > 0, se / sn, np.nan)

    Xs, Es, Ns, samples = [], [], [], []
    for cond, (cols, cfiles, tp) in design.items():
        for i in range(n_rep):
            e, n = crispresso(cfiles[i], order)
            Xs.append(cnt[cols[i]].to_numpy(float))
            Es.append(e)
            Ns.append(n)
            samples.append({"condition": cond, "time": tp, "replicate": f"rep{i+1}"})

    X = np.vstack(Xs).T
    X_edit = np.vstack(Es).T
    X_bcmatch = np.vstack(Ns).T
    samples = pd.DataFrame(samples)
    samples.index = samples["condition"] + "_" + samples["replicate"]

    screen = be.ReporterScreen(
        X=X, X_edit=X_edit, X_bcmatch=X_bcmatch,
        guides=guides.set_index("sgRNA"), samples=samples,
    )
    path = f"{OUT}ABE_OG_{name}.h5ad"
    screen.write(path)

    # report per-condition: input is ~0% by design, so a pooled median is
    # meaningless (half the samples are the T=0 control)
    with np.errstate(divide="ignore", invalid="ignore"):
        rate = np.where(X_bcmatch > 0, X_edit / X_bcmatch, np.nan)
    conds = samples["condition"].to_numpy()
    parts = []
    for c in dict.fromkeys(conds):
        m = conds == c
        parts.append(f"{c}={np.nanmedian(rate[:, m]) * 100:.0f}%")
    print(f"{name:7s} {X.shape[0]}g x {X.shape[1]}s  "
          f"sensor median total={np.median(X_bcmatch):6.0f}  "
          f"edit rate [{', '.join(parts)}]  "
          f"guides w/o sensor reads={int((X_bcmatch.sum(1) == 0).sum()):4d}")


if __name__ == "__main__":
    cnt = pd.read_csv(COUNTS, sep="\t")
    emp = pd.read_csv(EMP, low_memory=False)
    emp = emp.loc[:, ~emp.columns.duplicated()].rename(columns={"gRNA_id": "sgRNA"})
    emp = emp[["sgRNA", "classification", "Gene"]]
    print(f"counts {cnt.shape}, {int((emp.classification == NEGCTRL).sum())} negctrl guides")
    print()
    for name, design in DESIGNS.items():
        build(name, design, cnt, emp)
