"""Extension #1 analysis: paired native R+ vs redox-swapped R+ comparisons."""
import json
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, spearmanr

B = "/workspace/abr-fabi-q1"
OUT = f"{B}/novelty_extensions/redox_swap"
PDBS = ["4D44", "4ALK", "4CV1", "6YUR", "4ALI", "4CV0"]
COF = {"4D44": "NAP", "4ALK": "NAP", "6YUR": "NAP", "4ALI": "NAP", "4CV1": "NDP", "4CV0": "NDP"}
NB = 5000; SEED = 42

nat = pd.read_csv(f"{B}/gate1_docking/outputs_holo/gate1_holo_all_1134_poses.csv")
sw = pd.read_csv(f"{OUT}/redoxswap_all_1134_poses.csv")
holo_ens = pd.read_csv(f"{B}/gate1_docking/outputs_holo/gate1_holo_ensemble_scores.csv")
paired = pd.read_csv(f"{B}/chembl_fabi_paired_ic50_mic.csv")
feat134 = pd.read_csv(f"{B}/gate2_abr/gate2_chembl134_abr_features.csv")
ext = pd.read_csv(f"{B}/acs_omega_2026_external_test.csv")

m = nat.merge(sw, on=["ligand_id", "pdb_id"], suffixes=("_native", "_swap"))
assert len(m) == 1134
m = m.merge(holo_ens[["ligand_id", "ligand_name", "dataset"]], on="ligand_id")
m["native_cofactor"] = m.pdb_id.map(COF)
m["swapped_cofactor"] = m.native_cofactor.map({"NAP": "NDP", "NDP": "NAP"})
m["delta_swap_minus_native"] = (m.vina_aff_swap - m.vina_aff_native).round(4)
m["pose_file_identical"] = [
    open(f"{B}/gate1_docking/outputs_holo/poses/{l}_{p}.pdbqt").read() == open(f"{OUT}/poses_swap/{l}_{p}.pdbqt").read()
    for l, p in zip(m.ligand_id, m.pdb_id)]
m.to_csv(f"{OUT}/paired_native_vs_redoxswap_1134.csv", index=False)

summary = dict(
    n_pairs=int(len(m)),
    n_nan_native=int(m.vina_aff_native.isna().sum()), n_nan_swap=int(m.vina_aff_swap.isna().sum()),
    n_score_identical=int((m.vina_aff_native == m.vina_aff_swap).sum()),
    max_abs_score_diff=float(m.delta_swap_minus_native.abs().max()),
    n_pose_files_identical=int(m.pose_file_identical.sum()),
    n_distance_identical=int(((m.d_cofactor_A_native == m.d_cofactor_A_swap) & (m.d_tyr157_A_native == m.d_tyr157_A_swap)).sum()),
)

def wil(a, b):
    diff = np.asarray(a) - np.asarray(b)
    if np.allclose(diff, 0):
        return dict(statistic=None, p=None, note="all paired differences are exactly zero; Wilcoxon undefined",
                    n_nonzero=0, median_diff=0.0, max_abs_diff=float(np.max(np.abs(diff))))
    s, p = wilcoxon(a, b)
    return dict(statistic=float(s), p=float(p), n_nonzero=int(np.sum(diff != 0)),
                median_diff=float(np.median(diff)), max_abs_diff=float(np.max(np.abs(diff))))

rows = []
for p in PDBS:
    d = m[m.pdb_id == p]
    r = wil(d.vina_aff_swap, d.vina_aff_native)
    rows.append(dict(comparison=f"{p}: R+_swap ({d.swapped_cofactor.iloc[0]}) vs R+_native ({COF[p]})", n=len(d),
                     mean_native=round(float(d.vina_aff_native.mean()), 3), mean_swap=round(float(d.vina_aff_swap.mean()), 3),
                     spearman_native_vs_swap=float(spearmanr(d.vina_aff_native, d.vina_aff_swap)[0]) if d.vina_aff_swap.std() > 0 else np.nan, **r))

# pooled by cofactor redox state across the same 6 backbones:
# NAP state score = native score on NAP structures, swapped score on NDP structures
piv_n = m.pivot(index="ligand_id", columns="pdb_id", values="vina_aff_native")
piv_s = m.pivot(index="ligand_id", columns="pdb_id", values="vina_aff_swap")
nap_structs = ["4D44", "4ALK", "6YUR", "4ALI"]; ndp_structs = ["4CV1", "4CV0"]
state = pd.DataFrame(index=piv_n.index)
state["NAP_state_native_on_NAP_structs"] = piv_n[nap_structs].mean(axis=1)
state["NAP_state_swapped_on_NDP_structs"] = piv_s[ndp_structs].mean(axis=1)
state["NDP_state_native_on_NDP_structs"] = piv_n[ndp_structs].mean(axis=1)
state["NDP_state_swapped_on_NAP_structs"] = piv_s[nap_structs].mean(axis=1)
state["NAP_state_mean_all6"] = pd.concat([piv_n[nap_structs], piv_s[ndp_structs]], axis=1).mean(axis=1)
state["NDP_state_mean_all6"] = pd.concat([piv_n[ndp_structs], piv_s[nap_structs]], axis=1).mean(axis=1)
# long format paired: each ligand x backbone, score when cofactor is NAP vs when NDP
long = []
for p in PDBS:
    for l in piv_n.index:
        if COF[p] == "NAP":
            long.append((l, p, piv_n.loc[l, p], piv_s.loc[l, p]))
        else:
            long.append((l, p, piv_s.loc[l, p], piv_n.loc[l, p]))
long = pd.DataFrame(long, columns=["ligand_id", "pdb_id", "score_NAP_state", "score_NDP_state"])
r = wil(long.score_NDP_state, long.score_NAP_state)
rows.append(dict(comparison="Pooled same-backbone: NDP state vs NAP state (189 ligands x 6 backbones)", n=len(long),
                 mean_native=round(float(long.score_NAP_state.mean()), 3), mean_swap=round(float(long.score_NDP_state.mean()), 3),
                 spearman_native_vs_swap=float(spearmanr(long.score_NAP_state, long.score_NDP_state)[0]), **r))
r = wil(state.NDP_state_mean_all6, state.NAP_state_mean_all6)
rows.append(dict(comparison="Per-ligand mean over 6 backbones: NDP state vs NAP state", n=len(state),
                 mean_native=round(float(state.NAP_state_mean_all6.mean()), 3), mean_swap=round(float(state.NDP_state_mean_all6.mean()), 3),
                 spearman_native_vs_swap=float(spearmanr(state.NAP_state_mean_all6, state.NDP_state_mean_all6)[0]), **r))
# native cross-structure contrast (confounded by conformation), for context
r = wil(piv_n[ndp_structs].mean(axis=1), piv_n[nap_structs].mean(axis=1))
rows.append(dict(comparison="Context (confounded): native NDP structures (4CV1,4CV0) vs native NAP structures (4D44,4ALK,6YUR,4ALI), per-ligand means", n=len(piv_n),
                 mean_native=round(float(piv_n[nap_structs].mean(axis=1).mean()), 3), mean_swap=round(float(piv_n[ndp_structs].mean(axis=1).mean()), 3),
                 spearman_native_vs_swap=float(spearmanr(piv_n[nap_structs].mean(axis=1), piv_n[ndp_structs].mean(axis=1))[0]), **r))
wil_df = pd.DataFrame(rows)
wil_df.to_csv(f"{OUT}/paired_wilcoxon_native_vs_redoxswap.csv", index=False)
state.to_csv(f"{OUT}/redox_state_pooled_scores.csv")

# ---------- correlations with pMIC / pEnz, scaffold-cluster bootstrap ----------
meta = paired.set_index("molecule_chembl_id")
ids134 = list(feat134.molecule_chembl_id)
f134 = feat134.set_index("molecule_chembl_id")
scaf = f134.loc[ids134, "bemis_murcko_scaffold"].astype(str).values
uniq = np.unique(scaf); by = {s: np.where(scaf == s)[0] for s in uniq}
rng = np.random.default_rng(SEED)
boots = [np.concatenate([by[s] for s in rng.choice(uniq, len(uniq), replace=True)]) for _ in range(NB)]
yp = f134.loc[ids134, "pMIC"].values.astype(float)
ye = f134.loc[ids134, "pIC50"].values.astype(float)

def boltz(v):
    v = np.asarray(v, float); RT = 0.59248
    w = np.exp(-(v - v.min()) / RT); return float(np.sum(v * w) / np.sum(w))

def rho(y, p):
    if np.std(p) == 0: return np.nan
    return spearmanr(y, p)[0]

def dboot(y, a, b):
    v = np.array([rho(y[ix], b[ix]) - rho(y[ix], a[ix]) for ix in boots]); v = v[~np.isnan(v)]
    if len(v) == 0 or np.allclose(v, 0):
        return dict(delta_rho=float(rho(y, b) - rho(y, a)), ci_lo=0.0 if np.allclose(np.nan_to_num(v), 0) else np.nan,
                    ci_hi=0.0 if np.allclose(np.nan_to_num(v), 0) else np.nan, p=1.0)
    lo, hi = np.percentile(v, [2.5, 97.5])
    return dict(delta_rho=float(rho(y, b) - rho(y, a)), ci_lo=float(lo), ci_hi=float(hi),
                p=float(min(1, 2 * min((v <= 0).mean(), (v >= 0).mean()))))

def ci(y, a):
    v = np.array([rho(y[ix], a[ix]) for ix in boots]); v = v[~np.isnan(v)]
    return float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))

scores = {}
for p in PDBS:
    scores[(p, "native")] = -piv_n.loc[ids134, p].values
    scores[(p, "swap")] = -piv_s.loc[ids134, p].values
scores[("6PDB_boltzmann", "native")] = np.array([-boltz(piv_n.loc[l, PDBS].values) for l in ids134])
scores[("6PDB_boltzmann", "swap")] = np.array([-boltz(piv_s.loc[l, PDBS].values) for l in ids134])
scores[("6PDB_mean", "native")] = -piv_n.loc[ids134, PDBS].mean(axis=1).values
scores[("6PDB_mean", "swap")] = -piv_s.loc[ids134, PDBS].mean(axis=1).values
# redox-state ensembles across same backbones
st = state.loc[ids134]
scores[("NAP_state_6backbone_mean", "state")] = -st.NAP_state_mean_all6.values
scores[("NDP_state_6backbone_mean", "state")] = -st.NDP_state_mean_all6.values

crows = []
for key in PDBS + ["6PDB_boltzmann", "6PDB_mean"]:
    a = scores[(key, "native")]; b = scores[(key, "swap")]
    for tname, y in [("pMIC", yp), ("pEnz", ye)]:
        lo_a, hi_a = ci(y, a); lo_b, hi_b = ci(y, b)
        dd = dboot(y, a, b)
        crows.append(dict(receptor=key, target=tname, n=len(y),
                          rho_native=round(float(rho(y, a)), 4), native_ci_lo=round(lo_a, 4), native_ci_hi=round(hi_a, 4),
                          rho_swap=round(float(rho(y, b)), 4), swap_ci_lo=round(lo_b, 4), swap_ci_hi=round(hi_b, 4),
                          delta_rho_swap_minus_native=round(dd["delta_rho"], 4), delta_ci_lo=round(dd["ci_lo"], 4),
                          delta_ci_hi=round(dd["ci_hi"], 4), p_delta=round(dd["p"], 4),
                          identical_predictions=bool(np.array_equal(a, b))))
for tname, y in [("pMIC", yp), ("pEnz", ye)]:
    a = scores[("NAP_state_6backbone_mean", "state")]; b = scores[("NDP_state_6backbone_mean", "state")]
    dd = dboot(y, a, b)
    crows.append(dict(receptor="NDP_state vs NAP_state (same 6 backbones, mean)", target=tname, n=len(y),
                      rho_native=round(float(rho(y, a)), 4), rho_swap=round(float(rho(y, b)), 4),
                      delta_rho_swap_minus_native=round(dd["delta_rho"], 4), delta_ci_lo=round(dd["ci_lo"], 4),
                      delta_ci_hi=round(dd["ci_hi"], 4), p_delta=round(dd["p"], 4), identical_predictions=bool(np.array_equal(a, b))))
cdf = pd.DataFrame(crows)
cdf.to_csv(f"{OUT}/scaffold_cluster_bootstrap_rho_native_vs_redoxswap.csv", index=False)

# external 5
ext_ids = ["GDL05", "GDL09", "GDL22", "GDL25", "Chloramphenicol"]
erows = []
for l in ext_ids:
    for p in PDBS:
        erows.append(dict(ligand_id=l, pdb_id=p, native_cofactor=COF[p], score_native=piv_n.loc[l, p], score_swap=piv_s.loc[l, p],
                          delta=round(float(piv_s.loc[l, p] - piv_n.loc[l, p]), 4)))
    erows.append(dict(ligand_id=l, pdb_id="6PDB_boltzmann", native_cofactor="mixed", score_native=round(boltz(piv_n.loc[l, PDBS].values), 3),
                      score_swap=round(boltz(piv_s.loc[l, PDBS].values), 3), delta=round(boltz(piv_s.loc[l, PDBS].values) - boltz(piv_n.loc[l, PDBS].values), 4)))
edf = pd.DataFrame(erows)
edf.to_csv(f"{OUT}/external5_native_vs_redoxswap.csv", index=False)

json.dump(summary, open(f"{OUT}/redoxswap_screen_summary.json", "w"), indent=1)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30); pd.set_option("display.max_rows", 100)
print(json.dumps(summary, indent=1))
print(wil_df.to_string())
print(cdf.to_string())
print(edf.to_string())
