#!/usr/bin/env python
"""PyRosetta interface rescoring and P4 Asp->Tyr specificity check for binder candidates.

Run with the PyRosetta Python:
  "$PYROSETTA_PY" bin/binder_rosetta.py --qc-models binder/analysis/af3_qc/qc_models.tsv \
      --out binder/analysis/rosetta_scores.tsv
"""
import argparse
import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

COLUMNS = ["candidate_id", "mt_model", "wt_model", "interface_dG_MT", "interface_dG_WT",
           "ddG_WT_minus_MT", "sc_MT", "sc_WT", "bsa_MT", "bsa_WT",
           "interface_hbonds_MT", "interface_hbonds_WT", "P4Y_min_dist", "status"]


def fmt(v):
    if v is None:
        return "NA"
    if isinstance(v, float):
        return "NA" if not math.isfinite(v) else "%.4f" % v
    return str(v)


def score_interface(pose, sf):
    from pyrosetta.rosetta.protocols.analysis import InterfaceAnalyzerMover
    iam = InterfaceAnalyzerMover("D_ABC", True, sf)
    iam.apply(pose)
    data = iam.get_all_data()
    dG = float(iam.get_interface_dG())
    bsa = float(iam.get_interface_delta_sasa())
    sc = float(getattr(data, "sc_value", float("nan")))
    hb = int(getattr(data, "interface_hbonds", 0))
    return dG, bsa, sc, hb


def find_chain_range(pose, chain_letter):
    begin = end = None
    for i in range(1, pose.total_residue() + 1):
        if pose.pdb_info().chain(i) == chain_letter:
            if begin is None:
                begin = i
            end = i
    return begin, end


def min_dist_p4y_binder(pose, p4_idx, binder_begin, binder_end):
    res = pose.residue(p4_idx)
    side = []
    for j in range(1, res.natoms() + 1):
        an = res.atom_name(j).strip()
        if an in ("N", "CA", "C", "O", "OXT") or an.startswith("H"):
            continue
        xyz = res.xyz(j)
        side.append([xyz.x, xyz.y, xyz.z])
    binder = []
    for i in range(binder_begin, binder_end + 1):
        r = pose.residue(i)
        for j in range(1, r.natoms() + 1):
            an = r.atom_name(j).strip()
            if an.startswith("H"):
                continue
            xyz = r.xyz(j)
            binder.append([xyz.x, xyz.y, xyz.z])
    if not side or not binder:
        return None
    a = np.asarray(side, dtype=float)
    b = np.asarray(binder, dtype=float)
    diff = a[:, None, :] - b[None, :, :]
    return float(np.sqrt(np.min(np.sum(diff * diff, axis=2))))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--qc-models", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)
    by_cand = defaultdict(dict)
    with args.qc_models.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            cid = row.get("candidate_id", "")
            state = row.get("state", "")
            if not cid or state not in ("MT", "WT"):
                continue
            try:
                score = float(row.get("ranking_score", "nan"))
                if not math.isfinite(score):
                    score = -1e9
            except Exception:
                score = -1e9
            cur = by_cand[cid].get(state)
            if cur is None or score > cur[0]:
                by_cand[cid][state] = (score, row.get("model_path", ""))
    rows = []
    if not by_cand:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with args.out.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t")
            w.writeheader()
        print("rosetta candidates=0")
        return 0
    import pyrosetta
    from pyrosetta import pose_from_file
    pyrosetta.init(silent=True)
    sf = pyrosetta.create_score_function("ref2015")
    from pyrosetta.rosetta.protocols.simple_moves import MutateResidue
    from pyrosetta.rosetta.core.pack.task import TaskFactory
    from pyrosetta.rosetta.core.pack.task.operation import RestrictToRepacking
    from pyrosetta.rosetta.protocols.minimization_packing import PackRotamersMover
    for cid in sorted(by_cand):
        if "MT" not in by_cand[cid] or "WT" not in by_cand[cid]:
            continue
        mt_path = by_cand[cid]["MT"][1]
        wt_path = by_cand[cid]["WT"][1]
        row = {"candidate_id": cid, "mt_model": mt_path, "wt_model": wt_path,
               "status": "ok"}
        try:
            # MT and WT interface scores on fresh poses
            mt_pose = pose_from_file(mt_path)
            dg_mt, bsa_mt, sc_mt, hb_mt = score_interface(mt_pose, sf)
            wt_pose = pose_from_file(wt_path)
            dg_wt, bsa_wt, sc_wt, hb_wt = score_interface(wt_pose, sf)
            row.update({"interface_dG_MT": dg_mt, "interface_dG_WT": dg_wt,
                        "ddG_WT_minus_MT": dg_wt - dg_mt,
                        "sc_MT": sc_mt, "sc_WT": sc_wt,
                        "bsa_MT": bsa_mt, "bsa_WT": bsa_wt,
                        "interface_hbonds_MT": hb_mt, "interface_hbonds_WT": hb_wt})
            # P4 Asp->Tyr mutation and local interface repacking on MT pose
            mut_pose = pose_from_file(mt_path)
            c_begin, c_end = find_chain_range(mut_pose, "C")
            d_begin, d_end = find_chain_range(mut_pose, "D")
            if c_begin is None or d_begin is None or c_begin + 3 > c_end:
                raise ValueError("cannot locate peptide chain C or binder chain D")
            p4_idx = c_begin + 3
            if mut_pose.residue(p4_idx).name().strip() not in ("ASP", "D"):
                # sequence position still C4; mutation target may already be non-ASP
                pass
            MutateResidue(p4_idx, "TYR").apply(mut_pose)
            # neighbors within 8 A of the mutation (interface region)
            res_p4 = mut_pose.residue(p4_idx)
            p4_xyz = np.asarray([[res_p4.xyz(j).x, res_p4.xyz(j).y, res_p4.xyz(j).z]
                                 for j in range(1, res_p4.natoms() + 1)], dtype=float)
            pack_set = []
            for i in range(1, mut_pose.total_residue() + 1):
                if i == p4_idx:
                    continue
                r = mut_pose.residue(i)
                xyz = np.asarray([[r.xyz(j).x, r.xyz(j).y, r.xyz(j).z]
                                  for j in range(1, r.natoms() + 1)], dtype=float)
                if len(xyz) == 0:
                    continue
                dmin = float(np.sqrt(np.min(np.sum((xyz[:, None, :] - p4_xyz[None, :, :]) ** 2, axis=2))))
                if dmin <= 8.0:
                    pack_set.append(i)
            tf = TaskFactory()
            tf.push_back(RestrictToRepacking())
            task = tf.create_task_and_apply_taskoperations(mut_pose)
            for i in range(1, mut_pose.total_residue() + 1):
                if i not in pack_set:
                    task.nonconst_residue_task(i).prevent_repacking()
            packer = PackRotamersMover(sf, task)
            packer.apply(mut_pose)
            dg_mut, bsa_mut, sc_mut, hb_mut = score_interface(mut_pose, sf)
            row["ddG_WT_minus_MT"] = dg_mut - dg_mt
            row["P4Y_min_dist"] = min_dist_p4y_binder(mut_pose, p4_idx, d_begin, d_end)
        except Exception as exc:
            row["status"] = "error: %s" % exc
        rows.append(row)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: fmt(r.get(k)) for k in COLUMNS})
    print("rosetta candidates=%d ok=%d" %
          (len(rows), sum(1 for r in rows if r.get("status") == "ok")))
    return 0


if __name__ == "__main__":
    sys.exit(main())
