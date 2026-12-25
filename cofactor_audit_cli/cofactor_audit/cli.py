"""Command-line interface for cofactor-audit."""
from __future__ import annotations

import argparse
import glob
import os
import sys

from . import __version__
from .core import (DEFAULT_COFACTORS, audit_poses, audit_receptor, delta_score, dump_json, write_csv)


def _expand(paths):
    out = []
    for p in paths:
        if os.path.isdir(p):
            out.extend(sorted(glob.glob(os.path.join(p, "*.pdbqt")) + glob.glob(os.path.join(p, "*.pdb"))))
        else:
            hits = sorted(glob.glob(p))
            out.extend(hits if hits else [p])
    return out


def cmd_receptor(a):
    cof = a.cofactor.split(",")
    files = _expand(a.inputs)
    if not files:
        print("No receptor files found", file=sys.stderr)
        return 2
    reports = [audit_receptor(f, cof, a.expected_copies, a.expected_heavy) for f in files]
    if a.json:
        dump_json(reports, a.json)
    if a.csv:
        flat = []
        for r in reports:
            flat.append(dict(file=r["file"], status=r["status"], flags=";".join(r["flags"]),
                             total_atoms=r["total_atoms"], protein_atoms=r["protein_atoms"],
                             n_cofactor_instances=r["n_cofactor_instances"],
                             cofactor_heavy_atoms=r["cofactor_heavy_atoms"],
                             cofactor_total_atoms=r["cofactor_total_atoms"], unl_atoms=r["unl_atoms"]))
        write_csv(a.csv, flat)
    print("%-45s %-5s %6s %6s %5s %6s %5s  %s" % ("file", "stat", "atoms", "prot", "ncof", "cofHVY", "UNL", "flags"))
    for r in reports:
        print("%-45s %-5s %6d %6d %5d %6d %5d  %s" % (r["file"][:45], r["status"], r["total_atoms"], r["protein_atoms"],
                                                    r["n_cofactor_instances"], r["cofactor_heavy_atoms"], r["unl_atoms"],
                                                    ";".join(r["flags"])))
    return 1 if (a.strict and any(r["status"] != "PASS" for r in reports)) else 0


def cmd_poses(a):
    cof = a.cofactor.split(",") if a.cofactor else None
    summary, rows = audit_poses(a.poses_dir, a.cofactor_ref, a.cutoff, cof)
    if a.json:
        dump_json(dict(summary=summary, poses=rows), a.json)
    if a.csv:
        write_csv(a.csv, rows)
    print(dump_json(summary))
    worst = sorted([r for r in rows if r["min_dist_to_ref_cofactor_A"] is not None],
                   key=lambda r: r["min_dist_to_ref_cofactor_A"])[:a.show]
    for r in worst:
        print("  %-40s %6.3f A %s" % (r["pose_file"], r["min_dist_to_ref_cofactor_A"], "OVERLAP" if r["overlap_lt_cutoff"] else ""))
    return 0


def cmd_delta(a):
    ids = tuple(c.strip() for c in a.id_cols.split(","))
    summary, rows = delta_score(a.rplus, a.rminus, a.threshold, ids, a.score_col, a.top_frac, a.bottom_frac, a.group_col)
    if a.json:
        dump_json(dict(summary=summary, rows=rows), a.json)
    if a.csv:
        write_csv(a.csv, rows)
    print(dump_json(summary))
    top = sorted(rows, key=lambda r: -r["delta_score_cof"])[:a.show]
    for r in top:
        key = " ".join(str(r[c]) for c in summary["key_columns"])
        print("  %-32s R+ %7.3f  R- %7.3f  dScore %+6.3f  rank R- %5.1f -> R+ %5.1f %s" % (
            key, r["score_Rplus"], r["score_Rminus"], r["delta_score_cof"], r["rank_Rminus"], r["rank_Rplus"],
            "FLAG" if r["flag_cofactor_cleft_false_positive"] else ""))
    return 0


def build_parser():
    p = argparse.ArgumentParser(prog="cofactor-audit", description="Quality control for cofactor-dependent docking.")
    p.add_argument("--version", action="version", version="cofactor-audit " + __version__)
    sub = p.add_subparsers(dest="command", required=True)

    r = sub.add_parser("receptor", help="Audit receptor PDB/PDBQT files for missing/duplicate cofactors and stray UNL residues.")
    r.add_argument("inputs", nargs="+", help="Receptor files, directories or glob patterns")
    r.add_argument("--cofactor", default=",".join(DEFAULT_COFACTORS), help="Comma-separated cofactor residue names")
    r.add_argument("--expected-copies", type=int, default=1)
    r.add_argument("--expected-heavy", type=int, default=None, help="Expected heavy-atom count per cofactor (e.g. 48 for NADP(H))")
    r.add_argument("--json", default=None)
    r.add_argument("--csv", default=None)
    r.add_argument("--strict", action="store_true", help="Exit with code 1 if any receptor is flagged")
    r.set_defaults(func=cmd_receptor)

    q = sub.add_parser("poses", help="Minimum heavy-atom distance from each docked pose to reference cofactor coordinates.")
    q.add_argument("poses_dir")
    q.add_argument("--cofactor-ref", required=True)
    q.add_argument("--cutoff", type=float, default=2.0)
    q.add_argument("--cofactor", default=None, help="Optional comma-separated residue names to select in the reference file")
    q.add_argument("--json", default=None)
    q.add_argument("--csv", default=None)
    q.add_argument("--show", type=int, default=10)
    q.set_defaults(func=cmd_poses)

    d = sub.add_parser("delta-score", help="DeltaScore_cof = Score(R+) - Score(R-), rank collapse and false-positive flags.")
    d.add_argument("--rplus", required=True)
    d.add_argument("--rminus", required=True)
    d.add_argument("--threshold", type=float, default=1.5)
    d.add_argument("--id-cols", default="ligand_id,pdb_id")
    d.add_argument("--score-col", default=None)
    d.add_argument("--group-col", default="pdb_id")
    d.add_argument("--top-frac", type=float, default=0.20)
    d.add_argument("--bottom-frac", type=float, default=0.50)
    d.add_argument("--json", default=None)
    d.add_argument("--csv", default=None)
    d.add_argument("--show", type=int, default=10)
    d.set_defaults(func=cmd_delta)
    return p


def main(argv=None):
    a = build_parser().parse_args(argv)
    return a.func(a)


if __name__ == "__main__":
    sys.exit(main())
