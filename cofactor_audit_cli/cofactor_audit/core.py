"""Core parsing and audit routines (PDB / PDBQT)."""
from __future__ import annotations

import csv
import json
import os
from collections import Counter, defaultdict

import numpy as np

DEFAULT_COFACTORS = ("NAP", "NDP", "FAD", "NAD", "NAI")
H_TYPES = {"H", "HD", "HS"}


def _is_atom(line: str) -> bool:
    return line.startswith("ATOM  ") or line.startswith("HETATM")


def _looks_pdbqt(line: str) -> bool:
    # PDBQT atom lines carry a partial charge in columns 71-76 and an AutoDock type in 78-79.
    tail = line.rstrip("\n")
    if len(tail) < 78:
        return False
    try:
        float(tail[70:76])
    except ValueError:
        return False
    return True


def parse_atoms(path: str):
    """Parse atom records of a PDB or PDBQT file (first MODEL only for multi-model pose files)."""
    atoms = []
    seen_model = False
    with open(path) as fh:
        for line in fh:
            if line.startswith("MODEL"):
                if seen_model:
                    break
                seen_model = True
                continue
            if line.startswith("ENDMDL") and seen_model:
                break
            if not _is_atom(line):
                continue
            name = line[12:16].strip()
            resn = line[17:20].strip()
            chain = line[21].strip()
            resseq = line[22:26].strip()
            pdbqt = _looks_pdbqt(line)
            if pdbqt:
                ad_type = line[77:79].strip()
                hydrogen = ad_type in H_TYPES
            else:
                ad_type = ""
                element = line[76:78].strip() if len(line) >= 78 else ""
                if element:
                    hydrogen = element.upper() in {"H", "D"}
                else:
                    hydrogen = name.upper().startswith("H") or (len(name) > 1 and name[0].isdigit() and name[1].upper() == "H")
            try:
                xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            except ValueError:
                continue
            atoms.append(dict(name=name, resn=resn, chain=chain, resseq=resseq, xyz=xyz,
                              hydrogen=hydrogen, ad_type=ad_type, record=line[:6].strip()))
    return atoms


def audit_receptor(path: str, cofactors=DEFAULT_COFACTORS, expected_copies: int = 1, expected_heavy=None):
    """Audit one receptor file for missing/duplicated cofactors, stray UNL residues and atom counts."""
    atoms = parse_atoms(path)
    cofactors = tuple(c.strip().upper() for c in cofactors if c.strip())
    residues = defaultdict(list)
    for a in atoms:
        residues[(a["resn"].upper(), a["chain"], a["resseq"])].append(a)
    cof_instances = []
    for (resn, chain, resseq), ats in sorted(residues.items(), key=lambda kv: (kv[0][1], kv[0][2], kv[0][0])):
        if resn in cofactors:
            cof_instances.append(dict(resn=resn, chain=chain, resseq=resseq,
                                      heavy=sum(1 for a in ats if not a["hydrogen"]),
                                      hydrogens=sum(1 for a in ats if a["hydrogen"]),
                                      total=len(ats)))
    unl = [a for a in atoms if a["resn"].upper() == "UNL"]
    unl_residues = {(a["chain"], a["resseq"]) for a in unl}
    flags = []
    n_cof = len(cof_instances)
    if n_cof == 0:
        flags.append("COFACTOR_MISSING")
    elif n_cof > expected_copies:
        flags.append("COFACTOR_DUPLICATED")
    elif n_cof < expected_copies:
        flags.append("COFACTOR_COPY_COUNT_LOW")
    if unl:
        flags.append("STRAY_UNL")
    if expected_heavy is not None:
        for c in cof_instances:
            if c["heavy"] != int(expected_heavy):
                flags.append("COFACTOR_HEAVY_COUNT_%d_EXPECTED_%d" % (c["heavy"], int(expected_heavy)))
    protein_atoms = [a for a in atoms if a["resn"].upper() not in cofactors and a["resn"].upper() != "UNL"]
    return dict(
        file=os.path.basename(path),
        path=path,
        total_atoms=len(atoms),
        protein_atoms=len(protein_atoms),
        cofactors_searched=list(cofactors),
        n_cofactor_instances=n_cof,
        cofactor_instances=cof_instances,
        cofactor_heavy_atoms=sum(c["heavy"] for c in cof_instances),
        cofactor_total_atoms=sum(c["total"] for c in cof_instances),
        unl_atoms=len(unl),
        unl_residues=len(unl_residues),
        flags=flags,
        status="PASS" if not flags else "FLAG",
    )


def cofactor_reference_coords(path: str, cofactors=None, include_hydrogens: bool = False):
    """Reference cofactor coordinates. With cofactors, only those residue names are kept;
    otherwise HETATM records are used (or all atoms if the file has no HETATM records)."""
    atoms = parse_atoms(path)
    if cofactors:
        wanted = {c.strip().upper() for c in cofactors if c.strip()}
        sel = [a for a in atoms if a["resn"].upper() in wanted]
    else:
        het = [a for a in atoms if a["record"] == "HETATM"]
        sel = het if het else atoms
    if not include_hydrogens:
        sel = [a for a in sel if not a["hydrogen"]]
    if not sel:
        raise ValueError("No reference cofactor atoms found in %s" % path)
    return np.array([a["xyz"] for a in sel], dtype=float)


def pose_min_distance(pose_path: str, ref_xyz) -> float:
    atoms = [a for a in parse_atoms(pose_path) if not a["hydrogen"]]
    if not atoms:
        return float("nan")
    xyz = np.array([a["xyz"] for a in atoms], dtype=float)
    return float(np.min(np.linalg.norm(xyz[:, None, :] - np.asarray(ref_xyz)[None, :, :], axis=2)))


def audit_poses(poses_dir: str, cofactor_ref: str, cutoff: float = 2.0, cofactors=None,
                suffixes=(".pdbqt", ".pdb")):
    ref = cofactor_reference_coords(cofactor_ref, cofactors)
    rows = []
    for fn in sorted(os.listdir(poses_dir)):
        if not fn.endswith(tuple(suffixes)):
            continue
        d = pose_min_distance(os.path.join(poses_dir, fn), ref)
        rows.append(dict(pose_file=fn,
                         min_dist_to_ref_cofactor_A=round(d, 3) if np.isfinite(d) else None,
                         overlap_lt_cutoff=bool(np.isfinite(d) and d < cutoff)))
    n = len(rows)
    n_flag = sum(r["overlap_lt_cutoff"] for r in rows)
    summary = dict(poses_dir=poses_dir, cofactor_ref=cofactor_ref, cutoff_A=cutoff,
                   n_reference_heavy_atoms=int(len(ref)), n_poses=n, n_overlap=int(n_flag),
                   pct_overlap=round(100.0 * n_flag / n, 2) if n else None)
    return summary, rows


def _read_scores(path, id_cols, score_col):
    with open(path, newline="") as fh:
        rdr = csv.DictReader(fh)
        rows = list(rdr)
        fields = rdr.fieldnames or []
    if score_col is None:
        for cand in ("vina_aff", "score", "vina_score", "affinity", "top1_score"):
            if cand in fields:
                score_col = cand
                break
    if score_col is None or score_col not in fields:
        raise ValueError("Score column not found in %s; columns = %s" % (path, fields))
    ids = [c for c in id_cols if c in fields]
    if not ids:
        ids = [fields[0]]
    out = {}
    for r in rows:
        key = tuple(r[c] for c in ids)
        try:
            out[key] = float(r[score_col])
        except (TypeError, ValueError):
            out[key] = float("nan")
    return out, ids


def average_ranks(values):
    """Average ranks, ascending (rank 1 = most negative = best score)."""
    v = np.asarray(values, float)
    order = np.argsort(v, kind="mergesort")
    ranks = np.empty(len(v))
    i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[order[j + 1]] == v[order[i]]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return ranks


def delta_score(rplus_csv, rminus_csv, threshold: float = 1.5, id_cols=("ligand_id", "pdb_id"),
                score_col=None, top_frac: float = 0.20, bottom_frac: float = 0.50, group_col: str = "pdb_id"):
    """DeltaScore_cof = Score(R+) - Score(R-); positive = more favourable score when the cofactor is absent."""
    rp, ids_p = _read_scores(rplus_csv, id_cols, score_col)
    rm, ids_m = _read_scores(rminus_csv, id_cols, score_col)
    keys = [k for k in rp if k in rm]
    rows = []
    for k in keys:
        row = dict(zip(ids_p, k))
        row.update(score_Rplus=rp[k], score_Rminus=rm[k], delta_score_cof=round(rp[k] - rm[k], 3))
        rows.append(row)
    gidx = ids_p.index(group_col) if group_col in ids_p else None
    groups = defaultdict(list)
    for i, k in enumerate(keys):
        groups[k[gidx] if gidx is not None else "_all"].append(i)
    for g, idx in groups.items():
        r_p = average_ranks([rows[i]["score_Rplus"] for i in idx])
        r_m = average_ranks([rows[i]["score_Rminus"] for i in idx])
        n = len(idx)
        for j, i in enumerate(idx):
            rows[i]["rank_Rplus"] = float(r_p[j])
            rows[i]["rank_Rminus"] = float(r_m[j])
            rows[i]["pct_rank_Rplus"] = round(float(r_p[j]) / n, 4)
            rows[i]["pct_rank_Rminus"] = round(float(r_m[j]) / n, 4)
            rows[i]["rank_collapse"] = round(float(r_p[j] - r_m[j]), 2)
            rows[i]["rank_inflation_flag"] = bool(r_m[j] / n <= top_frac and r_p[j] / n > bottom_frac)
            rows[i]["delta_flag"] = bool(rows[i]["delta_score_cof"] >= threshold)
            rows[i]["flag_cofactor_cleft_false_positive"] = bool(rows[i]["delta_flag"] or rows[i]["rank_inflation_flag"])
    deltas = np.array([r["delta_score_cof"] for r in rows], float)
    summary = dict(rplus_csv=rplus_csv, rminus_csv=rminus_csv, threshold=threshold, key_columns=ids_p,
                   n_matched=len(rows), n_only_in_rplus=len(set(rp) - set(rm)), n_only_in_rminus=len(set(rm) - set(rp)),
                   median_delta_score_cof=round(float(np.nanmedian(deltas)), 3) if len(rows) else None,
                   n_delta_flag=int(sum(r["delta_flag"] for r in rows)),
                   n_rank_inflation=int(sum(r["rank_inflation_flag"] for r in rows)),
                   n_flagged=int(sum(r["flag_cofactor_cleft_false_positive"] for r in rows)),
                   top_frac=top_frac, bottom_frac=bottom_frac)
    return summary, rows


def write_csv(path, rows):
    if not rows:
        open(path, "w").close()
        return
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def dump_json(obj, path=None) -> str:
    s = json.dumps(obj, indent=2, default=str)
    if path:
        with open(path, "w") as fh:
            fh.write(s + "\n")
    return s
