import sys, json, math, csv
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy, PDBQTMolecule, RDKitMolCreate
from vina import Vina
BASE='/workspace/abr-fabi-q1'; B=f'{BASE}/gate1_docking/inputs'
sys.path.insert(0, BASE)

def symmetry_rmsd_heavy(ref_mol, docked_mol):
    ref = Chem.RemoveHs(ref_mol); prb = Chem.RemoveHs(docked_mol)
    matches = ref.GetSubstructMatches(prb, uniquify=False)
    if not matches:
        ref_s = Chem.Mol(ref); prb_s = Chem.Mol(prb)
        for b in ref_s.GetBonds(): b.SetBondType(Chem.BondType.SINGLE); b.SetIsAromatic(False)
        for a in ref_s.GetAtoms(): a.SetIsAromatic(False)
        for b in prb_s.GetBonds(): b.SetBondType(Chem.BondType.SINGLE); b.SetIsAromatic(False)
        for a in prb_s.GetAtoms(): a.SetIsAromatic(False)
        matches = ref_s.GetSubstructMatches(prb_s, uniquify=False)
    rc = ref.GetConformer(); pc = prb.GetConformer(); best = float('inf')
    for m in matches:
        sq = 0.0
        for pi, ri in enumerate(m):
            p1 = rc.GetAtomPosition(ri); p2 = pc.GetAtomPosition(pi)
            sq += (p1.x-p2.x)**2 + (p1.y-p2.y)**2 + (p1.z-p2.z)**2
        best = min(best, math.sqrt(sq/len(m)))
    return best

SPECS=[('4D44','NAP','JA3'),('4ALK','NAP','E9P'),('4CV1','NDP','PT6'),('6YUR','NAP','F9T'),('4ALI','NAP','TCL'),('4CV0','NDP','PT6')]
cfg=json.load(open(f'{B}/receptors/box_configs.json'))
prep=MoleculePreparation()
rows={'apo':[], 'holo':[]}
for p,cof,lig in SPECS:
    ref_mol=Chem.SDMolSupplier(f'{B}/receptors/{p}_native_{lig}.sdf', removeHs=True)[0]
    smi=Chem.MolToSmiles(ref_mol)
    m3d=Chem.AddHs(Chem.MolFromSmiles(smi))
    params=AllChem.ETKDGv3(); params.randomSeed=42
    AllChem.EmbedMolecule(m3d, params); AllChem.MMFFOptimizeMolecule(m3d)
    pdbqt_str, ok, err = PDBQTWriterLegacy.write_string(prep.prepare(m3d)[0]); assert ok, err
    for cond, rec, out in [('apo', f'{B}/receptors/{p}_receptor_holo.pdbqt', f'{BASE}/gate1_docking/outputs_apo/poses/redock_{p}_{lig}.pdbqt'),
                           ('holo', f'{B}/receptors_holo/{p}_receptor_true_holo.pdbqt', f'{BASE}/gate1_docking/outputs_holo/poses/redock_holo_{p}_{lig}.pdbqt')]:
        v=Vina(sf_name='vina', cpu=8, seed=42, verbosity=0)
        v.set_receptor(rec); v.set_ligand_from_string(pdbqt_str)
        v.compute_vina_maps(center=cfg[p]['center'], box_size=cfg[p]['size'])
        v.dock(exhaustiveness=16, n_poses=9)
        en=v.energies(n_poses=9); poses=v.poses(n_poses=9)
        open(out,'w').write(poses)
        dm=RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule(poses, skip_typing=True))[0]
        rs=[]
        for cid in range(dm.GetNumConformers()):
            s=Chem.Mol(dm); s.RemoveAllConformers(); s.AddConformer(dm.GetConformer(cid), assignId=True)
            rs.append(symmetry_rmsd_heavy(ref_mol, s))
        top1=rs[0]; b3=min(rs[:3]); b9=min(rs); rank=rs.index(b9)+1
        rows[cond].append(dict(pdb_id=p, cofactor=cof, native_ligand=lig, n_poses_returned=len(rs),
            top1_vina_affinity_kcal_mol=round(float(en[0][0]),3), top1_heavy_atom_rmsd_A=round(top1,3),
            best_of_3_rmsd_A=round(b3,3), best_of_9_rmsd_A=round(b9,3), best_rmsd_pose_rank=rank, pass_rmsd_lt_2A=bool(top1<2.0),
            all_pose_rmsds=' '.join(f'{x:.3f}' for x in rs)))
        print(cond, p, lig, rows[cond][-1], flush=True)
import pandas as pd
pd.DataFrame(rows['apo']).to_csv(f'{BASE}/gate1_docking/outputs_apo/gate1_redocking_validation.csv', index=False)
pd.DataFrame(rows['holo']).to_csv(f'{BASE}/gate1_docking/outputs_holo/gate1_holo_redocking_validation.csv', index=False)
