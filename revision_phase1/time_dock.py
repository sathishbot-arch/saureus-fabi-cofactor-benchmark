import time, sys
from vina import Vina
P='pkg/ABR_FabI_JCIM_Data_Package/'
import json
box=json.load(open(P+'receptors/single_cofactor_true_holo/box_configs_true_holo.json'))
for ex in [4,8,16]:
    v=Vina(sf_name='vina', seed=42, cpu=1, verbosity=0)
    v.set_receptor(P+'receptors/single_cofactor_true_holo/4ALI_receptor_true_holo.pdbqt')
    v.compute_vina_maps(center=box['4ALI']['center'], box_size=box['4ALI']['size'])
    v.set_ligand_from_file(P+'ligands/CHEMBL109420.pdbqt')
    t=time.time(); v.dock(exhaustiveness=ex, n_poses=3); dt=time.time()-t
    print(ex, round(dt,2), v.energies(n_poses=1)[0][0])
