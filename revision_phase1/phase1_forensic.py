import json, glob, os, numpy as np, pandas as pd
B='/workspace/abr-fabi-q1/'; OUT='results/'; P='pkg/ABR_FabI_JCIM_Data_Package/'
res = {}
# redocking rank breakdown
rows = []
for state, f in [('Rminus', P+'gate1/truly_apo/gate1_redocking_validation.csv'), ('Rplus', P+'gate1/single_cofactor_true_holo/gate1_holo_redocking_validation.csv')]:
    t = pd.read_csv(f)
    for _, r in t.iterrows():
        rms = [float(x) for x in str(r.all_pose_rmsds).split()]
        first = next((i+1 for i, x in enumerate(rms) if x < 2.0), None)
        rows.append(dict(pdb=r.pdb_id, cofactor=r.cofactor, native_ligand=r.native_ligand, state=state, poses_returned=int(r.n_poses_returned),
                         top1_rmsd=r.top1_heavy_atom_rmsd_A, best_rmsd=min(rms), first_rank_below_2A=first, top1_pass=bool(r.top1_heavy_atom_rmsd_A < 2.0), any_pose_pass=first is not None))
rk = pd.DataFrame(rows); rk.to_csv(OUT+'redocking_rank_breakdown.csv', index=False)
print(rk.to_string())
# L2V annotation
l2v = []
for pdb in ['4D44','4ALK','4CV1','6YUR','4ALI','4CV0']:
    f = P+f'receptors/truly_apo/{pdb}.pdb'
    lines = [l.rstrip() for l in open(f) if l.startswith('SEQADV')]
    l2v.append(dict(pdb=pdb, seqadv='; '.join(' '.join(l.split()) for l in lines), L2V=any('ENGINEERED' in l and ' VAL ' in l for l in lines)))
    # residue 2 identity in chain A
    for l in open(f):
        if l.startswith('ATOM') and l[21] == 'A' and l[22:26].strip() == '2' and l[12:16].strip() == 'CA':
            l2v[-1]['residue_2_chainA'] = l[17:20].strip(); break
l2 = pd.DataFrame(l2v); l2.to_csv(OUT+'l2v_construct_audit.csv', index=False)
print(l2.to_string())
# requested vs returned poses: screening saved only top-1 pose; check MODEL count and scores
cnt = {}
for st, dpath in [('Rminus', P+'poses/truly_apo/'), ('Rplus', P+'poses/single_cofactor_true_holo/')]:
    files = [f for f in glob.glob(dpath+'*.pdbqt') if not os.path.basename(f).startswith('redock')]
    models = [sum(1 for l in open(f) if l.startswith('MODEL')) for f in files]
    cnt[st] = dict(files=len(files), models_min=min(models), models_max=max(models))
print(cnt)
res['screening_pose_files'] = cnt
# high-mass overlap
pc = pd.read_csv('../reviewer_feedback_audit/zip1/Analysis/results/pose_check.csv')
hp = pc[(pc.state!='truly_apo') & (pc.overlap)]
res['Rplus_overlaps'] = dict(total=int(len(hp)), compounds=hp.id.value_counts().to_dict())
feat = pd.read_csv(B+'gate2_abr/gate2_chembl134_abr_features.csv')
paired = pd.read_csv(B+'chembl_fabi_paired_ic50_mic.csv')
json.dump(res, open(OUT+'forensic_misc.json','w'), indent=1)
