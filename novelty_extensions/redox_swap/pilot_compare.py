import json, numpy as np
from vina import Vina
B='/workspace/abr-fabi-q1/gate1_docking/inputs'
cfg=json.load(open(B+'/receptors_holo/box_configs_true_holo.json'))
for lid in ['CHEMBL109420','CHEMBL322294']:
  lig=open(B+f'/ligands/{lid}.pdbqt').read()
  for p,nat,sw in [('4ALI','NAP','NDP'),('4CV0','NDP','NAP'),('4CV1','NDP','NAP')]:
    res={}
    for tag,rec in [('native',f'{B}/receptors_holo/{p}_receptor_true_holo.pdbqt'),('swap',f'../receptors_redox_swap/{p}_receptor_Rplus_redoxswap_{nat}to{sw}.pdbqt')]:
        v=Vina(sf_name='vina',cpu=1,seed=42,verbosity=0)
        v.set_receptor(rec); v.set_ligand_from_string(lig)
        v.compute_vina_maps(center=cfg[p]['center'], box_size=cfg[p]['size'])
        v.dock(exhaustiveness=4,n_poses=3)
        res[tag]=(np.round(v.energies(n_poses=3),4).tolist(), v.poses(n_poses=3))
    print(lid,p,'native',res['native'][0],'swap',res['swap'][0],'poses identical:', res['native'][1]==res['swap'][1], flush=True)
