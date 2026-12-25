"""Extension #1: opposite-redox-state cofactor swap receptors.
Keeps the exact protein PDBQT lines of the clean R+ receptor and replaces ONLY the
cofactor by re-typing the SAME crystallographic heavy-atom coordinates with the
opposite nicotinamide redox template (NAP <-> NDP) via RDKit + Meeko.
"""
import os, json, math
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy

BASE = "/workspace/abr-fabi-q1"
REC_DIR = f"{BASE}/gate1_docking/inputs/receptors"
HOLO = f"{BASE}/gate1_docking/inputs/receptors_holo"
OUT = f"{BASE}/novelty_extensions/receptors_redox_swap"
os.makedirs(OUT, exist_ok=True)

SPECS = [("4D44", "NAP", "JA3"), ("4ALK", "NAP", "E9P"), ("4CV1", "NDP", "PT6"),
         ("6YUR", "NAP", "F9T"), ("4ALI", "NAP", "TCL"), ("4CV0", "NDP", "PT6")]
SWAP = {"NAP": "NDP", "NDP": "NAP"}
COF_SMILES = {
    "NAP": "NC(=O)c1ccc[n+]([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](OP(=O)([O-])[O-])[C@@H]3O)[C@@H](O)[C@H]2O)c1",
    "NDP": "NC(=O)C1=CN([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](OP(=O)([O-])[O-])[C@@H]3O)[C@@H](O)[C@H]2O)C=CC1",
}
VALID = {"C","A","N","NA","NS","OA","OS","SA","S","H","HD","HS","P","Br","BR","Ca","CA","Cl","CL","F","Fe","FE","I","Mg","MG","Mn","MN","Zn","ZN"}
NIC = ["N1N", "C2N", "C3N", "C4N", "C5N", "C6N"]
prep = MoleculePreparation()

def build_cof(holo_pdb, src_resn, target_state, prefix):
    lines = [l for l in open(holo_pdb) if l.startswith(("ATOM  ", "HETATM")) and l[17:20].strip() == src_resn]
    assert len(lines) == 48, (holo_pdb, len(lines))
    pdb = f"{prefix}_{src_resn}coords.pdb"
    with open(pdb, "w") as f:
        f.writelines(lines); f.write("END\n")
    raw = Chem.MolFromPDBFile(pdb, removeHs=True, sanitize=False)
    assert raw is not None and raw.GetNumAtoms() == 48
    tmpl = Chem.MolFromSmiles(COF_SMILES[target_state])
    mol = AllChem.AssignBondOrdersFromTemplate(tmpl, raw)
    Chem.SanitizeMol(mol)
    molh = Chem.AddHs(mol, addCoords=True)
    setups = prep.prepare(molh)
    s, ok, err = PDBQTWriterLegacy.write_string(setups[0])
    assert ok, err
    with open(f"{prefix}_{target_state}_meeko.pdbqt", "w") as f:
        f.write(s)
    rigid, atoms = [], []
    for line in s.splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            atype = line[77:79].strip(); q = float(line[70:76])
            assert math.isfinite(q) and atype in VALID
            if atype == "H":
                continue
            atoms.append(dict(name=line[12:16].strip(), atype=atype, q=q,
                              xyz=(float(line[30:38]), float(line[38:46]), float(line[46:54])),
                              serial=int(line[6:11])))
            rigid.append("HETATM" + line[6:17] + f"{target_state:>3s}" + " A 400" + line[26:] + "\n")
    # formal charges / aromaticity of nicotinamide ring from RDKit mol
    ring = {}
    for a in mol.GetAtoms():
        nm = a.GetPDBResidueInfo().GetName().strip() if a.GetPDBResidueInfo() else None
        if nm in NIC + ["C7N", "O7N", "N7N", "C1D"]:
            ring[nm] = dict(formal_charge=a.GetFormalCharge(), aromatic=a.GetIsAromatic(),
                            hybridization=str(a.GetHybridization()), total_hs=a.GetTotalNumHs())
    return rigid, atoms, ring, molh

def coords_by_name(atoms):
    return {a["name"]: np.array(a["xyz"]) for a in atoms if a["atype"] not in ("HD",)}

rows, atom_rows = [], []
for pdb_id, native, lig in SPECS:
    swapped = SWAP[native]
    holo_pdb = f"{REC_DIR}/{pdb_id}_chainA_holo.pdb"
    rplus = f"{HOLO}/{pdb_id}_receptor_true_holo.pdbqt"
    # protein lines exactly as in clean R+
    prot_lines = [l for l in open(rplus) if l.startswith(("ATOM  ", "HETATM", "TER   ")) and l[17:20].strip() not in ("NAP", "NDP")]
    # control: rebuild native state from same coordinates and compare with stored clean cofactor
    nat_rigid, nat_atoms, nat_ring, _ = build_cof(holo_pdb, native, native, f"{OUT}/{pdb_id}_native")
    stored = [l for l in open(rplus) if l.startswith(("ATOM  ", "HETATM")) and l[17:20].strip() == native]
    stored_atoms = [dict(name=l[12:16].strip(), atype=l[77:79].strip(), q=float(l[70:76]),
                         xyz=(float(l[30:38]), float(l[38:46]), float(l[46:54]))) for l in stored]
    sw_rigid, sw_atoms, sw_ring, _ = build_cof(holo_pdb, native, swapped, f"{OUT}/{pdb_id}_swap")

    out_path = f"{OUT}/{pdb_id}_receptor_Rplus_redoxswap_{native}to{swapped}.pdbqt"
    with open(out_path, "w") as f:
        f.writelines(prot_lines)
        if prot_lines and not prot_lines[-1].startswith("TER"):
            f.write("TER\n")
        f.writelines(sw_rigid)
        f.write("TER\n")

    # audit
    prot_out = [l for l in open(out_path) if l.startswith(("ATOM  ", "HETATM")) and l[17:20].strip() not in ("NAP", "NDP")]
    prot_identical = prot_out == [l for l in prot_lines if l.startswith(("ATOM  ", "HETATM"))]
    cof_out = [l for l in open(out_path) if l.startswith(("ATOM  ", "HETATM")) and l[17:20].strip() in ("NAP", "NDP")]
    unl = sum(1 for l in open(out_path) if "UNL" in l)
    torsion_kw = sum(1 for l in open(out_path) if l.startswith(("ROOT", "ENDROOT", "BRANCH", "ENDBRANCH", "TORSDOF")))

    def counts(at):
        heavy = sum(1 for a in at if a["atype"] not in ("H", "HD"))
        hd = sum(1 for a in at if a["atype"] == "HD")
        return heavy, hd
    nh, nhd = counts(stored_atoms)
    swh, swhd = counts(sw_atoms)
    rbh, rbhd = counts(nat_atoms)
    # coordinate agreement heavy atoms by name
    c_st = coords_by_name(stored_atoms); c_sw = coords_by_name(sw_atoms); c_rb = coords_by_name(nat_atoms)
    names = sorted(c_st)
    maxdev_sw = max(float(np.linalg.norm(c_st[n] - c_sw[n])) for n in names)
    maxdev_rb = max(float(np.linalg.norm(c_st[n] - c_rb[n])) for n in names)
    nic_dev = max(float(np.linalg.norm(c_st[n] - c_sw[n])) for n in NIC)
    # rebuild fidelity of native typing
    st_types = {a["name"]: a["atype"] for a in stored_atoms}
    rb_types = {a["name"]: a["atype"] for a in nat_atoms}
    rebuild_types_identical = all(st_types[k] == rb_types.get(k) for k in st_types)
    st_q = {a["name"]: a["q"] for a in stored_atoms}; rb_q = {a["name"]: a["q"] for a in nat_atoms}
    rebuild_q_maxdiff = max(abs(st_q[k] - rb_q.get(k, 99)) for k in st_q)

    sw_types = {a["name"]: a["atype"] for a in sw_atoms}
    sw_q = {a["name"]: a["q"] for a in sw_atoms}
    changed = [n for n in sorted(st_types) if st_types[n] != sw_types.get(n)]
    for n in sorted(st_types):
        atom_rows.append(dict(pdb_id=pdb_id, atom=n, native_state=native, native_type=st_types[n], native_q=st_q[n],
                              swap_state=swapped, swap_type=sw_types.get(n), swap_q=sw_q.get(n),
                              type_changed=st_types[n] != sw_types.get(n),
                              native_xyz=tuple(np.round(c_st[n], 3)) if n in c_st else None))
    # H atoms: compare positions of polar H
    rows.append(dict(
        pdb_id=pdb_id, native_ligand=lig, native_cofactor=native, swapped_cofactor=swapped,
        receptor_file=os.path.basename(out_path),
        protein_atoms_Rplus=len([l for l in prot_lines if l.startswith(("ATOM", "HETATM"))]),
        protein_atoms_swap=len(prot_out), protein_lines_identical=prot_identical,
        native_cof_heavy=nh, native_cof_polarH=nhd, swap_cof_heavy=swh, swap_cof_polarH=swhd,
        rebuilt_native_heavy=rbh, rebuilt_native_polarH=rbhd,
        rebuilt_native_types_match_stored=rebuild_types_identical, rebuilt_native_charge_maxdiff=round(rebuild_q_maxdiff, 4),
        unl_count=unl, torsion_keywords=torsion_kw,
        max_heavy_coord_dev_swap_vs_native_A=round(maxdev_sw, 4), max_heavy_coord_dev_rebuild_A=round(maxdev_rb, 4),
        max_nicotinamide_coord_dev_A=round(nic_dev, 4),
        n_atoms_type_changed=len(changed), atoms_type_changed=";".join(changed),
        native_nic_types=";".join(f"{n}:{st_types[n]}" for n in NIC),
        swap_nic_types=";".join(f"{n}:{sw_types[n]}" for n in NIC),
        native_nic_charges=";".join(f"{n}:{st_q[n]:+.3f}" for n in NIC),
        swap_nic_charges=";".join(f"{n}:{sw_q[n]:+.3f}" for n in NIC),
        native_cof_charge_sum=round(sum(a["q"] for a in stored_atoms), 3),
        swap_cof_charge_sum=round(sum(a["q"] for a in sw_atoms), 3),
        native_ring_rdkit=json.dumps(nat_ring), swap_ring_rdkit=json.dumps(sw_ring),
    ))

df = pd.DataFrame(rows)
df.to_csv(f"{OUT}/redox_swap_receptor_audit.csv", index=False)
pd.DataFrame(atom_rows).to_csv(f"{OUT}/redox_swap_atom_typing_comparison.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 60)
print(df.drop(columns=["native_ring_rdkit", "swap_ring_rdkit", "receptor_file"]).T.to_string())
for r in rows:
    print(r["pdb_id"], "native ring", r["native_ring_rdkit"])
    print(r["pdb_id"], "swap ring  ", r["swap_ring_rdkit"])
