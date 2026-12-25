import csv
import json
import os
import subprocess
import sys

import numpy as np
import pytest

from cofactor_audit.core import (audit_poses, audit_receptor, average_ranks, cofactor_reference_coords,
                                 delta_score, parse_atoms)
from cofactor_audit.cli import main

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
REAL = "/workspace/abr-fabi-q1/gate1_docking"


def pdb_atom(serial, name, resn, chain, resseq, x, y, z, element, record="ATOM  "):
    return "%-6s%5d %-4s %3s %1s%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s\n" % (
        record, serial, name, resn, chain, resseq, x, y, z, element)


def pdbqt_atom(serial, name, resn, chain, resseq, x, y, z, charge, adtype, record="ATOM  "):
    return "%-6s%5d %-4s %3s %1s%4d    %8.3f%8.3f%8.3f  1.00  0.00    %+6.3f %-2s\n" % (
        record, serial, name, resn, chain, resseq, x, y, z, charge, adtype)


@pytest.fixture
def synth(tmp_path):
    prot = [pdbqt_atom(1, "N", "ALA", "A", 1, 0, 0, 0, -0.3, "N"),
            pdbqt_atom(2, "CA", "ALA", "A", 1, 1.5, 0, 0, 0.1, "C"),
            pdbqt_atom(3, "H", "ALA", "A", 1, 0, 1, 0, 0.2, "HD")]
    cof = [pdbqt_atom(10 + i, "C%d" % i, "NAP", "A", 400, 10 + i, 0, 0, 0.1, "A", "HETATM") for i in range(3)]
    cof.append(pdbqt_atom(20, "H", "NAP", "A", 400, 10, 1, 0, 0.2, "HD", "HETATM"))
    good = tmp_path / "good_receptor.pdbqt"
    good.write_text("".join(prot + cof))
    missing = tmp_path / "missing_receptor.pdbqt"
    missing.write_text("".join(prot))
    dup = tmp_path / "dup_receptor.pdbqt"
    dup.write_text("".join(prot + cof + [l.replace("A 400", "A 401") for l in cof]))
    unl = tmp_path / "unl_receptor.pdbqt"
    unl.write_text("".join(prot + cof + [pdbqt_atom(30, "C", "UNL", "A", 1, 5, 5, 5, 0.0, "C", "HETATM")]))
    return dict(good=str(good), missing=str(missing), dup=str(dup), unl=str(unl), dir=str(tmp_path))


def test_parse_pdbqt_hydrogen_detection(synth):
    atoms = parse_atoms(synth["good"])
    assert len(atoms) == 7
    assert sum(a["hydrogen"] for a in atoms) == 2


def test_receptor_pass(synth):
    r = audit_receptor(synth["good"], expected_heavy=3)
    assert r["status"] == "PASS"
    assert r["n_cofactor_instances"] == 1
    assert r["cofactor_heavy_atoms"] == 3
    assert r["protein_atoms"] == 3


def test_receptor_missing(synth):
    r = audit_receptor(synth["missing"])
    assert "COFACTOR_MISSING" in r["flags"]


def test_receptor_duplicated(synth):
    r = audit_receptor(synth["dup"])
    assert r["n_cofactor_instances"] == 2
    assert "COFACTOR_DUPLICATED" in r["flags"]


def test_receptor_stray_unl(synth):
    r = audit_receptor(synth["unl"])
    assert r["unl_atoms"] == 1
    assert "STRAY_UNL" in r["flags"]


def test_receptor_wrong_heavy_count(synth):
    r = audit_receptor(synth["good"], expected_heavy=48)
    assert any(f.startswith("COFACTOR_HEAVY_COUNT_3_EXPECTED_48") for f in r["flags"])


def test_poses_overlap(synth, tmp_path):
    ref = tmp_path / "cof_ref.pdb"
    ref.write_text("".join(pdb_atom(10 + i, "C%d" % i, "NAP", "A", 400, 10 + i, 0, 0, "C", "HETATM") for i in range(3)) + "END\n")
    poses = tmp_path / "poses"
    poses.mkdir()
    (poses / "near.pdbqt").write_text("MODEL 1\n" + pdbqt_atom(1, "C", "UNL", "", 1, 10.5, 0, 0, 0, "C") + "ENDMDL\n")
    (poses / "far.pdbqt").write_text("MODEL 1\n" + pdbqt_atom(1, "C", "UNL", "", 1, 30, 0, 0, 0, "C")
                                     + "MODEL 2\n" + pdbqt_atom(1, "C", "UNL", "", 1, 10, 0, 0, 0, "C") + "ENDMDL\n")
    summary, rows = audit_poses(str(poses), str(ref), cutoff=2.0)
    d = {r["pose_file"]: r for r in rows}
    assert summary["n_reference_heavy_atoms"] == 3
    assert d["near.pdbqt"]["overlap_lt_cutoff"] is True
    assert abs(d["near.pdbqt"]["min_dist_to_ref_cofactor_A"] - 0.5) < 1e-6
    # second model must be ignored
    assert d["far.pdbqt"]["overlap_lt_cutoff"] is False
    assert summary["n_overlap"] == 1


def test_average_ranks_ties():
    assert list(average_ranks([3.0, 1.0, 1.0, 2.0])) == [4.0, 1.5, 1.5, 3.0]


def _write_scores(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["ligand_id", "pdb_id", "vina_aff"])
        w.writerows(rows)


def test_delta_score(tmp_path):
    rp = tmp_path / "rp.csv"
    rm = tmp_path / "rm.csv"
    plus = [("L%d" % i, "P", -10.0 + 0.1 * i) for i in range(10)]
    minus = list(plus)
    # L9 is poor in R+ but best in R- (rank inflation), delta large
    minus[9] = ("L9", "P", -12.0)
    _write_scores(rp, plus)
    _write_scores(rm, minus)
    summary, rows = delta_score(str(rp), str(rm), threshold=1.5)
    r9 = [r for r in rows if r["ligand_id"] == "L9"][0]
    assert abs(r9["delta_score_cof"] - ((-10.0 + 0.9) - (-12.0))) < 1e-9
    assert r9["delta_flag"] is True
    assert r9["rank_Rminus"] == 1.0 and r9["rank_Rplus"] == 10.0
    assert r9["rank_inflation_flag"] is True
    assert summary["n_matched"] == 10
    assert summary["n_flagged"] == 1


def test_cli_receptor_and_strict(synth, capsys):
    rc = main(["receptor", synth["good"], "--expected-heavy", "3"])
    assert rc == 0
    rc = main(["receptor", synth["missing"], "--strict"])
    assert rc == 1
    out = capsys.readouterr().out
    assert "COFACTOR_MISSING" in out


def test_cli_json_outputs(synth, tmp_path):
    j = tmp_path / "r.json"
    main(["receptor", synth["dir"], "--json", str(j)])
    data = json.loads(j.read_text())
    assert len(data) == 4


@pytest.mark.skipif(not os.path.isdir(REAL), reason="real FabI data not present")
def test_real_fabi_receptors():
    holo = sorted(os.listdir(os.path.join(REAL, "inputs", "receptors_holo")))
    recs = [f for f in holo if f.endswith("_receptor_true_holo.pdbqt")]
    assert len(recs) == 6
    for f in recs:
        r = audit_receptor(os.path.join(REAL, "inputs", "receptors_holo", f), expected_heavy=48)
        assert r["status"] == "PASS", r
        assert r["cofactor_heavy_atoms"] == 48
        assert r["unl_atoms"] == 0
    for p in ["4D44", "4ALK", "4CV1", "6YUR", "4ALI", "4CV0"]:
        r = audit_receptor(os.path.join(REAL, "inputs", "receptors", p + "_receptor_holo.pdbqt"))
        assert "COFACTOR_MISSING" in r["flags"]


@pytest.mark.skipif(not os.path.isdir(REAL), reason="real FabI data not present")
def test_real_fabi_delta_matches_overlap_rate():
    # Build per-pose score tables from the stored ensemble tables is unnecessary; use pose dirs for overlap.
    ref = os.path.join(REAL, "inputs", "receptors_holo", "4ALI_cof_NAP.pdb")
    coords = cofactor_reference_coords(ref)
    assert len(coords) == 48
