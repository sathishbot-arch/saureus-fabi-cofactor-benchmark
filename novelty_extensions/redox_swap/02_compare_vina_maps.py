"""Compare AutoDock Vina affinity maps of native R+ vs redox-swapped R+ receptors.
If every map file is byte-identical, Vina's scoring function cannot distinguish the
NADP+ and NADPH typing, so every docking result is necessarily identical."""
import os, json, hashlib, glob
import numpy as np
import pandas as pd
from vina import Vina

B = '/workspace/abr-fabi-q1/gate1_docking/inputs'
OUT = '/workspace/abr-fabi-q1/novelty_extensions/redox_swap/maps'
os.makedirs(OUT, exist_ok=True)
cfg = json.load(open(B + '/receptors_holo/box_configs_true_holo.json'))
SPECS = [("4D44", "NAP"), ("4ALK", "NAP"), ("4CV1", "NDP"), ("6YUR", "NAP"), ("4ALI", "NAP"), ("4CV0", "NDP")]
SW = {"NAP": "NDP", "NDP": "NAP"}

def write(rec, prefix):
    for f in glob.glob(prefix + '*'):
        os.remove(f)
    v = Vina(sf_name='vina', cpu=1, seed=42, verbosity=0)
    v.set_receptor(rec)
    v.compute_vina_maps(center=cfg_center, box_size=cfg_size)
    v.write_maps(prefix)

def read_map(path):
    lines = open(path).read().splitlines()
    vals = []
    for l in lines:
        try:
            vals.append(float(l))
        except ValueError:
            pass
    return np.array(vals)

rows = []
for p, nat in SPECS:
    sw = SW[nat]
    cfg_center = cfg[p]['center']; cfg_size = cfg[p]['size']
    pn = f'{OUT}/{p}_native_'
    ps = f'{OUT}/{p}_swap_'
    write(f'{B}/receptors_holo/{p}_receptor_true_holo.pdbqt', pn)
    write(f'/workspace/abr-fabi-q1/novelty_extensions/receptors_redox_swap/{p}_receptor_Rplus_redoxswap_{nat}to{sw}.pdbqt', ps)
    fn = sorted(glob.glob(pn + '*.map'))
    for f in fn:
        g = f.replace('_native_', '_swap_')
        a = read_map(f); b = read_map(g)
        ha = hashlib.sha256(open(f, 'rb').read()).hexdigest()
        hb = hashlib.sha256(open(g, 'rb').read()).hexdigest()
        rows.append(dict(pdb_id=p, native_cofactor=nat, swapped_cofactor=sw, map=os.path.basename(f).replace(f'{p}_native_', ''),
                         n_grid_values=len(a), identical_sha256=(ha == hb),
                         max_abs_diff=float(np.max(np.abs(a - b))) if len(a) == len(b) and len(a) else np.nan,
                         n_grid_points_differ=int(np.sum(a != b)) if len(a) == len(b) else -1))
df = pd.DataFrame(rows)
df.to_csv('/workspace/abr-fabi-q1/novelty_extensions/redox_swap/vina_map_comparison_native_vs_redoxswap.csv', index=False)
pd.set_option('display.width', 200); pd.set_option('display.max_rows', 200)
print(df.to_string())
print('ALL MAPS IDENTICAL:', bool(df.identical_sha256.all()), 'n_maps', len(df))
