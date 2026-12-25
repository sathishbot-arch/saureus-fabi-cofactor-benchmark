"""Stratified exhaustiveness sensitivity: re-dock subset at exhaustiveness 4, 8, 16.
Receptors: R- (cofactor-removed) and R+ (cofactor-retained) 4ALI and 4CV0. seed 42, n_poses=3,
max_evals 40000 for MW>700 (as in the original screening). 4 worker processes, cpu=1 each."""
import json, time, os, sys
import pandas as pd
from concurrent.futures import ProcessPoolExecutor, as_completed
from vina import Vina
P = 'pkg/ABR_FabI_JCIM_Data_Package/'
REC = {
 ('4ALI','Rminus'): P+'receptors/truly_apo/4ALI_receptor_holo.pdbqt',
 ('4ALI','Rplus'): P+'receptors/single_cofactor_true_holo/4ALI_receptor_true_holo.pdbqt',
 ('4CV0','Rminus'): P+'receptors/truly_apo/4CV0_receptor_holo.pdbqt',
 ('4CV0','Rplus'): P+'receptors/single_cofactor_true_holo/4CV0_receptor_true_holo.pdbqt',
}
BOX = json.load(open(P+'receptors/single_cofactor_true_holo/box_configs_true_holo.json'))
sub = pd.read_csv('exhaustiveness_subset.csv')
OUT = 'exhaustiveness_runs.csv'
def job(args):
    lig, mw, pdb, state, ex = args
    v = Vina(sf_name='vina', seed=42, cpu=1, verbosity=0)
    v.set_receptor(REC[(pdb, state)])
    v.compute_vina_maps(center=BOX[pdb]['center'], box_size=BOX[pdb]['size'])
    v.set_ligand_from_file(P+f'ligands/{lig}.pdbqt')
    t = time.time()
    if mw > 700:
        v.dock(exhaustiveness=ex, n_poses=3, max_evals=40000)
    else:
        v.dock(exhaustiveness=ex, n_poses=3)
    e = v.energies(n_poses=3)
    return dict(ligand_id=lig, mw=mw, pdb=pdb, state=state, exhaustiveness=ex,
                top1_score=float(e[0][0]), n_poses_returned=len(e), seconds=round(time.time()-t, 1))
if __name__ == '__main__':
    tasks = []
    for _, r in sub.iterrows():
        for (pdb, state) in REC:
            for ex in [4, 8, 16]:
                tasks.append((r.ligand_id, float(r.mw), pdb, state, ex))
    done = []
    if os.path.exists(OUT):
        prev = pd.read_csv(OUT); done = prev.to_dict('records')
    keys = {(d['ligand_id'], d['pdb'], d['state'], d['exhaustiveness']) for d in done}
    tasks = [t for t in tasks if (t[0], t[2], t[3], t[4]) not in keys]
    print('tasks', len(tasks), flush=True)
    with ProcessPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(job, t) for t in tasks]
        for i, fu in enumerate(as_completed(futs)):
            done.append(fu.result())
            pd.DataFrame(done).to_csv(OUT, index=False)
            if i % 10 == 0: print(i+1, 'done', flush=True)
    print('finished', len(done), flush=True)
