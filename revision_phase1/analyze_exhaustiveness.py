import pandas as pd
import numpy as np
from scipy.stats import spearmanr

d = pd.read_csv("/workspace/abr-fabi-q1/revision_phase1/exhaustiveness_runs.csv")
sub = pd.read_csv("/workspace/abr-fabi-q1/revision_phase1/exhaustiveness_subset.csv")
print("rows", len(d), "ligands", d.ligand_id.nunique(), "expected", 24 * 4 * 3)
print(d.groupby(["pdb", "state", "exhaustiveness"]).size().to_string())
rows = []
for (pdb, state), g in d.groupby(["pdb", "state"]):
    base = g[g.exhaustiveness == 4].set_index("ligand_id").top1_score
    for ex in (8, 16):
        cur = g[g.exhaustiveness == ex].set_index("ligand_id").top1_score
        common = base.index.intersection(cur.index)
        rho = spearmanr(base.loc[common], cur.loc[common]).statistic
        shift = (cur.loc[common] - base.loc[common])
        rows.append({
            "receptor": pdb,
            "state": "R-" if state == "Rminus" else "R+",
            "exhaustiveness": ex,
            "n": len(common),
            "spearman_rho": rho,
            "median_shift": float(shift.median()),
            "mean_shift": float(shift.mean()),
            "median_abs_shift": float(shift.abs().median()),
            "max_abs_shift": float(shift.abs().max()),
            "n_improved_by_gt_0.5": int((shift < -0.5).sum()),
        })
out = pd.DataFrame(rows)
out.to_csv("/workspace/abr-fabi-q1/revision_phase1/exhaustiveness_summary.csv", index=False)
print(out.round(3).to_string(index=False))

# stratum breakdown
m = d.merge(sub[["ligand_id", "stratum"]], on="ligand_id", how="left")
srows = []
for (stratum, pdb, state), g in m.groupby(["stratum", "pdb", "state"]):
    base = g[g.exhaustiveness == 4].set_index("ligand_id").top1_score
    for ex in (8, 16):
        cur = g[g.exhaustiveness == ex].set_index("ligand_id").top1_score
        common = base.index.intersection(cur.index)
        if len(common) < 3:
            continue
        shift = cur.loc[common] - base.loc[common]
        srows.append({"stratum": stratum, "receptor": pdb, "state": "R-" if state == "Rminus" else "R+", "exhaustiveness": ex, "n": len(common), "spearman_rho": spearmanr(base.loc[common], cur.loc[common]).statistic, "median_shift": float(shift.median())})
sout = pd.DataFrame(srows)
sout.to_csv("/workspace/abr-fabi-q1/revision_phase1/exhaustiveness_by_stratum.csv", index=False)
print(sout.round(3).to_string(index=False))
print("poses returned", d.groupby("exhaustiveness").n_poses_returned.value_counts().to_string())
