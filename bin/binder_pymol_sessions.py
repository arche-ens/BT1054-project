#!/usr/bin/env python
"""Create target-aligned PyMOL sessions and alignment metrics for final panel candidates.

Run with the PyMOL/Gemmi Python:
  "$PYMPL_PY" bin/binder_pymol_sessions.py --panel binder/final/panel.tsv \
      --af3-out binder/af3/out --ref binder/prep/target_MT_9LLU.pdb \
      --out binder/final/candidates
"""
import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import binder_af3_qc as qc

METRIC_COLUMNS = ["candidate_id", "mt_model", "wt_model", "aa_model", "apo_model",
                  "mt_target_rmsd", "wt_target_rmsd", "aa_target_rmsd",
                  "mt_peptide_rmsd", "wt_peptide_rmsd", "aa_peptide_rmsd",
                  "mt_P4_CA", "mt_P5_CA", "mt_P8_CA",
                  "wt_P4_CA", "wt_P5_CA", "wt_P8_CA",
                  "aa_P4_CA", "aa_P5_CA", "aa_P8_CA", "flag"]


def fmt(v):
    if v is None:
        return "NA"
    if isinstance(v, float):
        return "NA" if not math.isfinite(v) else "%.4f" % v
    return str(v)


def find_model(af3_out, cid, state, layout="af3"):
    for tag in ("%s_%s_confirm" % (cid, state), "%s_%s" % (cid, state)):
        tdir = Path(af3_out) / tag
        if not tdir.exists():
            continue
        if layout == "localfold":
            best = None
            for seed, sample, mp, cp, sp, rel in qc.localfold_seed_models(tdir):
                score = -1e9
                spath = Path(sp)
                if spath.exists():
                    try:
                        score = float(json.loads(spath.read_text()).get("ranking_score", -1e9))
                    except Exception:
                        pass
                if best is None or score > best[0]:
                    best = (score, mp)
            if best is not None:
                return best[1]
            continue
        best = None
        for mdir in sorted(tdir.rglob("seed-*_sample-*")):
            if not mdir.is_dir():
                continue
            mfiles = sorted(mdir.glob("*_model.cif"))
            if not mfiles:
                continue
            mp = mfiles[0]
            prefix = mp.name[:-len("_model.cif")]
            sp = mdir / (prefix + "_summary_confidences.json")
            score = -1e9
            if sp.exists():
                try:
                    score = float(json.loads(sp.read_text()).get("ranking_score", -1e9))
                except Exception:
                    pass
            if best is None or score > best[0]:
                best = (score, str(mp))
        if best is not None:
            return best[1]
    return None


def alignment_metrics(model_path, ref_ca):
    residues = qc.parse_model(model_path)
    try:
        m_tgt = np.vstack([qc.ca_coords(qc.ordered_residues(residues, ch)) for ch in ("A", "B", "C")])
        r_tgt = np.vstack([ref_ca[ch] for ch in ("A", "B", "C")])
        m_pep = qc.ca_coords(qc.ordered_residues(residues, "C"))
        r_pep = ref_ca["C"]
        if len(m_tgt) != len(r_tgt) or len(m_pep) != len(r_pep) or len(m_pep) != 9:
            return {}
        R, t = qc.kabsch(m_tgt, r_tgt)
        aligned_tgt = m_tgt @ R.T + t
        moved_pep = m_pep @ R.T + t
        out = {"target_rmsd": qc.rmsd(aligned_tgt, r_tgt),
               "peptide_rmsd": qc.rmsd(moved_pep, r_pep)}
        for idx, label in ((3, "P4"), (4, "P5"), (7, "P8")):
            out[label] = float(np.linalg.norm(moved_pep[idx] - r_pep[idx]))
        return out
    except Exception:
        return {}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--panel", type=Path, required=True)
    ap.add_argument("--af3-out", type=Path, required=True)
    ap.add_argument("--ref", type=Path, required=True)
    ap.add_argument("--layout", choices=["af3", "localfold"], default="af3")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)
    with args.panel.open() as fh:
        panel = list(csv.DictReader(fh, delimiter="\t"))
    ref_ca = qc.parse_pdb_ca(args.ref)
    args.out.mkdir(parents=True, exist_ok=True)
    import pymol
    from pymol import cmd
    rows = []
    for row in panel:
        cid = row["candidate_id"]
        models = {st: find_model(args.af3_out, cid, st, layout=args.layout) for st in ("MT", "WT", "AA", "apo")}
        mrow = {"candidate_id": cid}
        for st in ("MT", "WT", "AA", "apo"):
            mrow["%s_model" % st.lower()] = models[st] or ""
        for st in ("MT", "WT", "AA"):
            mets = alignment_metrics(models[st], ref_ca) if models[st] else {}
            mrow["%s_target_rmsd" % st.lower()] = mets.get("target_rmsd")
            mrow["%s_peptide_rmsd" % st.lower()] = mets.get("peptide_rmsd")
            for p in ("P4", "P5", "P8"):
                mrow["%s_%s_CA" % (st.lower(), p)] = mets.get(p)
        flags = []
        for st in ("mt", "wt", "aa"):
            val = mrow.get("%s_target_rmsd" % st)
            if val is not None and math.isfinite(val) and val >= 1.5:
                flags.append("%s_target_rmsd>=1.5" % st)
        mrow["flag"] = "review:" + ",".join(flags) if flags else "ok"
        # Build PyMOL session
        cmd.reinitialize()
        cmd.load(str(args.ref), "ref")
        cmd.color("gray70", "ref")
        for st in ("MT", "WT", "AA", "apo"):
            if models[st]:
                cmd.load(models[st], st)
        if models["MT"]:
            for st in ("WT", "AA"):
                if models[st]:
                    cmd.align("%s and chain A+B+C and name CA" % st,
                              "MT and chain A+B+C and name CA", cycles=0, transform=1)
            cmd.align("MT and chain A+B+C and name CA", "ref and chain A+B+C and name CA",
                      cycles=0, transform=1)
            if models["apo"]:
                cmd.align("apo and chain D and name CA", "MT and chain D and name CA",
                          cycles=0, transform=1)
        colors = {"A": "marine", "B": "cyan", "C": "yellow", "D": "magenta"}
        for st in ("MT", "WT", "AA", "apo"):
            if not models[st]:
                continue
            cmd.show("cartoon", st)
            for ch, col in colors.items():
                cmd.color(col, "%s and chain %s" % (st, ch))
            if st != "apo":
                cmd.show("sticks", "%s and chain C and resi 4+5+8" % st)
                cmd.color("red", "%s and chain C and resi 4" % st)
                cmd.color("orange", "%s and chain C and resi 5" % st)
                cmd.color("yelloworange", "%s and chain C and resi 8" % st)
        cmd.hide("cartoon", "ref")
        cmd.orient("MT and chain A+B+C")
        cmd.bg_color("white")
        cdir = args.out / cid
        cdir.mkdir(parents=True, exist_ok=True)
        cmd.save(str(cdir / ("%s.pse" % cid)))
        rows.append(mrow)
    out_tsv = args.out / "pymol_metrics.tsv"
    with out_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=METRIC_COLUMNS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: fmt(r.get(k)) for k in METRIC_COLUMNS})
    print("pymol sessions=%d out=%s" % (len(rows), args.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
