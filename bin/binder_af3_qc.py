#!/usr/bin/env python
"""QC AF3 co-folded p53 Y220D binder complexes and compute AF3-CIS / AF3-Specificity.

Run with the PyRosetta Python (numpy + matplotlib available):
  "$PYROSETTA_PY" bin/binder_af3_qc.py --af3-out binder/af3/out \
      --ref-json binder/prep/ref.json --ref-pdb binder/prep/target_MT_9LLU.pdb \
      --out binder/analysis/af3_qc
"""
import argparse
import csv
import json
import math
import re
import shlex
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BACKBONE = {"N", "CA", "C", "O", "OXT", "H", "H1", "H2", "H3", "HA"}
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
       "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
       "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
       "TYR": "Y", "VAL": "V"}
MODEL_COLUMNS = ["candidate_id", "state", "seed", "sample", "model_path", "plddt_A",
                 "plddt_B", "plddt_C", "plddt_D", "binder_plddt", "peptide_plddt",
                 "binder_plddt_min", "ptm", "iptm", "ranking_score", "has_clash",
                 "fraction_disordered", "interface_plddt",
                 "pae_median_binder_to_target", "pae_median_target_to_binder",
                 "min_ipae_binder_to_target", "binder_rmsd_to_design",
                 "binder_rmsd_to_design_apo", "peptide_rmsd_to_ref",
                 "P4_CA_deviation", "P5_CA_deviation", "P8_CA_deviation",
                 "contact_P4", "contact_P5", "contact_P8", "min_dist_P4",
                 "min_dist_P5", "min_dist_P8", "binder_peptide_contacts",
                 "binder_HLA_contacts", "mean_plddt", "chain_iptm_D",
                 "pair_iptm_D_A", "pair_iptm_D_B", "pair_iptm_D_C",
                 "pair_pae_min_D_A", "pair_pae_min_D_B", "pair_pae_min_D_C",
                 "confirm", "error"]
SUMMARY_MEDIANS = ["binder_plddt", "binder_plddt_min", "peptide_plddt", "ptm", "iptm",
                   "ranking_score", "fraction_disordered", "interface_plddt",
                   "pae_median_binder_to_target", "pae_median_target_to_binder",
                   "min_ipae_binder_to_target", "binder_rmsd_to_design",
                   "binder_rmsd_to_design_apo", "peptide_rmsd_to_ref",
                   "P4_CA_deviation", "P5_CA_deviation", "P8_CA_deviation",
                   "min_dist_P4", "min_dist_P5", "min_dist_P8",
                   "binder_peptide_contacts", "binder_HLA_contacts", "mean_plddt",
                   "chain_iptm_D", "pair_iptm_D_A", "pair_iptm_D_B", "pair_iptm_D_C",
                   "pair_pae_min_D_A", "pair_pae_min_D_B", "pair_pae_min_D_C"]


def clip01(x):
    return max(0.0, min(1.0, float(x)))


def finite(x):
    try:
        return x is not None and math.isfinite(float(x))
    except Exception:
        return False


def compute_cis(state_metrics, apo_plddt, apo_holo_rmsd):
    req = ["iptm", "interface_plddt", "min_ipae", "binder_rmsd",
           "frac_P4", "frac_P5", "frac_any_peptide"]
    missing = []
    if state_metrics is None:
        missing.append("state")
    else:
        for k in req:
            if not finite(state_metrics.get(k)):
                missing.append(k)
    if not finite(apo_plddt):
        missing.append("apo")
    if not finite(apo_holo_rmsd):
        missing.append("apo")
    if missing:
        return None, {"missing": sorted(set(missing))}
    m = state_metrics
    interface_conf = (20.0 * clip01(float(m["iptm"]) / 0.90)
                      + 10.0 * clip01((float(m["interface_plddt"]) - 60.0) / 30.0)
                      + 10.0 * clip01((5.0 - float(m["min_ipae"])) / 3.5))
    design_agree = 20.0 * clip01((4.0 - float(m["binder_rmsd"])) / 2.0)
    hotspot = (10.0 * clip01(float(m["frac_P4"])) + 10.0 * clip01(float(m["frac_P5"]))
               + 5.0 * clip01(float(m["frac_any_peptide"])))
    apo_term = (10.0 * clip01((float(apo_plddt) - 60.0) / 30.0)
                + 5.0 * clip01((3.0 - float(apo_holo_rmsd)) / 2.0))
    total = interface_conf + design_agree + hotspot + apo_term
    return total, {"interface_confidence": interface_conf,
                   "design_agreement": design_agree,
                   "hotspot_engagement": hotspot,
                   "apo_self_consistency": apo_term}


def compute_specificity(mt, wt, aa):
    missing = []
    for name, d in (("MT", mt), ("WT", wt), ("AA", aa)):
        if d is None:
            missing.append(name)
            continue
        for k in ("interface_plddt", "iptm", "min_ipae", "frac_P4", "frac_P5"):
            if not finite(d.get(k)):
                missing.append(name)
                break
    if missing:
        return None, {"missing": sorted(set(missing))}
    d_plddt = float(mt["interface_plddt"]) - float(wt["interface_plddt"])
    d_iptm = float(mt["iptm"]) - float(wt["iptm"])
    d_ipae = float(wt["min_ipae"]) - float(mt["min_ipae"])
    p4_loss = 1.0 if (float(mt["frac_P4"]) >= 0.66 and float(wt["frac_P4"]) <= 0.33) else 0.0
    aa_loss = 1.0 if (((float(mt["interface_plddt"]) - float(aa["interface_plddt"]) >= 10.0)
                       or (float(mt["iptm"]) - float(aa["iptm"]) >= 0.10))
                      and float(aa["frac_P4"]) <= 0.33
                      and float(aa["frac_P5"]) <= 0.33) else 0.0
    comps = {
        "delta_interface_plddt": d_plddt,
        "delta_iptm": d_iptm,
        "delta_min_ipae": d_ipae,
        "comp_interface_plddt": clip01(d_plddt / 15.0),
        "comp_iptm": clip01(d_iptm / 0.20),
        "comp_min_ipae": clip01(d_ipae / 2.0),
        "P4_loss": p4_loss,
        "AA_loss": aa_loss,
        "wt_P4_contact_lost": bool(p4_loss == 1.0),
        "aa_P4_lost": bool(float(aa["frac_P4"]) <= 0.33),
        "aa_P5_lost": bool(float(aa["frac_P5"]) <= 0.33),
    }
    score = 100.0 * float(np.mean([comps["comp_interface_plddt"], comps["comp_iptm"],
                                   comps["comp_min_ipae"], comps["P4_loss"],
                                   comps["AA_loss"]]))
    return score, comps


def fmt(v):
    if v is None:
        return "NA"
    if isinstance(v, (bool, np.bool_)):
        return str(bool(v))
    if isinstance(v, (float, np.floating)):
        return "NA" if not math.isfinite(float(v)) else "%.4f" % float(v)
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    return str(v)


def parse_model_cif(path):
    lines = Path(path).read_text().splitlines()
    fields = None
    rows = []
    i = 0
    while i < len(lines):
        if lines[i].strip() == "loop_":
            j = i + 1
            cols = []
            while j < len(lines) and lines[j].strip().startswith("_"):
                cols.append(lines[j].strip().split(".")[-1])
                j += 1
            if cols and cols[0].startswith("group_PDB"):
                fields = cols
                i = j
                while i < len(lines):
                    s = lines[i].strip()
                    if not s or s == "#" or s.startswith("_") or s == "loop_":
                        break
                    if s.startswith("ATOM") or s.startswith("HETATM"):
                        vals = shlex.split(s)
                        if len(vals) >= len(fields):
                            rows.append(dict(zip(fields, vals[:len(fields)])))
                    i += 1
                break
        i += 1
    if not fields:
        raise ValueError("no _atom_site loop in %s" % path)
    def pick(r, names, default=""):
        for n in names:
            if n in r:
                return r[n]
        return default
    residues = {}
    for r in rows:
        if r.get("group_PDB") != "ATOM":
            continue
        chain = pick(r, ["auth_asym_id", "label_asym_id"])
        if chain in ("", "?", "."):
            chain = pick(r, ["label_asym_id"])
        resnum = None
        for key in ("label_seq_id", "auth_seq_id"):
            try:
                resnum = int(pick(r, [key]))
                break
            except Exception:
                continue
        if resnum is None:
            continue
        atom = pick(r, ["label_atom_id", "auth_atom_id"])
        element = pick(r, ["type_symbol"])
        name = pick(r, ["label_comp_id", "auth_comp_id"])
        try:
            xyz = np.array([float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"])])
        except Exception:
            continue
        try:
            b = float(r.get("B_iso_or_equiv", "nan"))
        except ValueError:
            b = float("nan")
        key = (chain, resnum)
        if key not in residues:
            residues[key] = {"name": name, "atoms": [], "ca_plddt": None}
        residues[key]["atoms"].append((atom, element, xyz))
        if atom == "CA":
            residues[key]["ca_plddt"] = b
    return residues


def parse_model_pdb(path):
    residues = {}
    for line in Path(path).read_text().splitlines():
        if not line.startswith("ATOM"):
            continue
        chain = line[21].strip() if len(line) > 21 else ""
        if chain not in ("A", "B", "C", "D"):
            continue
        resname = line[17:20].strip()
        if resname in ("HOH", "WAT"):
            continue
        try:
            resnum = int(line[22:26])
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        except Exception:
            continue
        atom = line[12:16].strip()
        element = line[76:78].strip() if len(line) >= 78 else ""
        if not element:
            element = atom[0] if atom else ""
        try:
            b = float(line[60:66])
        except Exception:
            b = float("nan")
        key = (chain, resnum)
        if key not in residues:
            residues[key] = {"name": resname, "atoms": [], "ca_plddt": None}
        residues[key]["atoms"].append((atom, element, xyz))
        if atom == "CA":
            residues[key]["ca_plddt"] = b
    return residues


def parse_model(path):
    p = Path(path)
    if p.suffix.lower() == ".pdb":
        return parse_model_pdb(p)
    return parse_model_cif(p)


def localfold_seed_models(tag_dir):
    tag_dir = Path(tag_dir)
    files = list(tag_dir.glob("fold_seed*_sample*.pdb")) + list(tag_dir.glob("fold_seed*_sample*.cif"))
    out = []
    for p in sorted(set(files)):
        m = re.match(r"fold_seed(\d+)_sample(\d+)$", p.stem)
        if not m:
            continue
        seed, sample = int(m.group(1)), int(m.group(2))
        out.append((seed, sample, str(p),
                    str(tag_dir / (p.stem + "_confidences.json")),
                    str(tag_dir / (p.stem + "_summary_confidences.json")),
                    Path("seed-%d_sample-%d" % (seed, sample))))
    out.sort(key=lambda x: (x[0], x[1]))
    return out


def localfold_summary_fields(summary):
    out = {}
    if summary.get("mean_plddt") is not None:
        try:
            out["mean_plddt"] = float(summary["mean_plddt"])
        except Exception:
            pass
    chains = summary.get("chain_ids")
    if isinstance(chains, list) and chains:
        idx = {str(c): i for i, c in enumerate(chains)}
    else:
        idx = {"A": 0, "B": 1, "C": 2, "D": 3}
    di = idx.get("D")
    chain_iptm = summary.get("chain_iptm")
    if di is not None and isinstance(chain_iptm, list) and di < len(chain_iptm):
        try:
            out["chain_iptm_D"] = float(chain_iptm[di])
        except Exception:
            pass
    def row_of(key):
        mat = summary.get(key)
        if (not isinstance(mat, list) or di is None or di >= len(mat)
                or not isinstance(mat[di], list)):
            return [None, None, None]
        vals = []
        for ch in ("A", "B", "C"):
            ci = idx.get(ch)
            if ci is None or ci >= len(mat[di]):
                vals.append(None)
                continue
            try:
                vals.append(float(mat[di][ci]))
            except Exception:
                vals.append(None)
        return vals
    pair = row_of("chain_pair_iptm")
    pae = row_of("chain_pair_pae_min")
    for j, ch in enumerate(("A", "B", "C")):
        out["pair_iptm_D_%s" % ch] = pair[j]
        out["pair_pae_min_D_%s" % ch] = pae[j]
    return out


def ordered_residues(residues, chain):
    items = [(k[1], v) for k, v in residues.items() if k[0] == chain]
    items.sort(key=lambda x: x[0])
    return [(num, d) for num, d in items]


def ca_coords(ordered):
    out = []
    for num, d in ordered:
        for atom, element, xyz in d["atoms"]:
            if atom == "CA":
                out.append(xyz)
                break
    return np.asarray(out, dtype=float)


def heavy_coords(d):
    return np.asarray([xyz for atom, element, xyz in d["atoms"]
                       if element.upper() != "H"], dtype=float)


def sidechain_coords(d):
    return np.asarray([xyz for atom, element, xyz in d["atoms"]
                       if element.upper() != "H" and atom not in BACKBONE], dtype=float)


def chain_plddts(residues, chain):
    vals = []
    for num, d in ordered_residues(residues, chain):
        if d["ca_plddt"] is not None and math.isfinite(float(d["ca_plddt"])):
            vals.append(float(d["ca_plddt"]))
    return vals


def mean_or_none(vals):
    return float(np.mean(vals)) if vals else None


def parse_pdb_ca(path):
    out = defaultdict(list)
    for line in Path(path).read_text().splitlines():
        if not line.startswith("ATOM"):
            continue
        if line[12:16].strip() != "CA":
            continue
        chain = line[21].strip() or line[21]
        try:
            resseq = int(line[22:26])
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        except Exception:
            continue
        out[chain].append((resseq, xyz))
    return {ch: np.asarray([x for _, x in sorted(v)], dtype=float) for ch, v in out.items()}


def kabsch(mobile, target):
    mc = mobile.mean(axis=0)
    tc = target.mean(axis=0)
    H = (mobile - mc).T @ (target - tc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    t = tc - R @ mc
    return R, t


def rmsd(a, b):
    return float(np.sqrt(np.mean(np.sum((a - b) ** 2, axis=1))))


def align_and_rmsd(mobile_pts, target_pts, mobile_binder, target_binder):
    if (mobile_pts is None or target_pts is None or mobile_binder is None
            or target_binder is None or len(mobile_pts) == 0
            or len(mobile_pts) != len(target_pts)
            or len(mobile_binder) != len(target_binder) or len(mobile_binder) == 0):
        return None
    R, t = kabsch(mobile_pts, target_pts)
    moved = mobile_binder @ R.T + t
    return rmsd(moved, target_binder)


def build_grid(coords, cell=4.0):
    grid = {}
    inv = 1.0 / cell
    for idx, xyz in enumerate(coords):
        key = (math.floor(xyz[0] * inv), math.floor(xyz[1] * inv), math.floor(xyz[2] * inv))
        grid.setdefault(key, []).append(idx)
    return grid, inv


def residue_contacts(binder_residues, target_residues, target_meta, cutoff=4.0):
    """Return dict (binder_resnum, partner_chain, partner_resnum) -> (min_dist, partner_name, binder_name)."""
    if not target_meta:
        return {}
    coords = np.asarray([m[4] for m in target_meta], dtype=float)
    grid, inv = build_grid(coords, cell=cutoff)
    out = {}
    for bnum, bd in binder_residues:
        batoms = heavy_coords(bd)
        if len(batoms) == 0:
            continue
        for xyz in batoms:
            c = (math.floor(xyz[0] * inv), math.floor(xyz[1] * inv), math.floor(xyz[2] * inv))
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    for dz in (-1, 0, 1):
                        for ti in grid.get((c[0] + dx, c[1] + dy, c[2] + dz), ()):
                            tchain, tresnum, tresname, _tname, txyz = target_meta[ti]
                            d = float(np.linalg.norm(xyz - txyz))
                            if d <= cutoff:
                                key = (bnum, tchain, tresnum)
                                if key not in out or d < out[key][0]:
                                    out[key] = (d, tresname, bd["name"])
    return out


def parse_tag(tag):
    for suffix, state, confirm in [("_MT_confirm", "MT", True), ("_WT_confirm", "WT", True),
                                   ("_AA_confirm", "AA", True), ("_apo_confirm", "apo", True),
                                   ("_MT", "MT", False), ("_WT", "WT", False),
                                   ("_AA", "AA", False), ("_apo", "apo", False)]:
        if tag.endswith(suffix):
            return tag[:-len(suffix)], state, confirm
    return None, None, None


def make_plots_and_contacts(residues, conf, out_dir, candidate_id, state, seed, sample):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    out_dir.mkdir(parents=True, exist_ok=True)
    # pLDDT plot
    fig, ax = plt.subplots(figsize=(7, 2.8))
    for ch in sorted(set(k[0] for k in residues)):
        ordered = ordered_residues(residues, ch)
        xs = [num for num, _ in ordered]
        ys = [d["ca_plddt"] if d["ca_plddt"] is not None else np.nan for _, d in ordered]
        ax.plot(xs, ys, label="Chain %s" % ch, linewidth=1.2)
    ax.set_xlabel("Residue"); ax.set_ylabel("pLDDT")
    ax.set_title("%s %s seed %s sample %s pLDDT" % (candidate_id, state, seed, sample))
    ax.set_ylim(0, 100); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(out_dir / "plddt.png", dpi=120); plt.close(fig)
    # PAE heatmap
    pae = conf.get("pae")
    if pae:
        arr = np.asarray(pae, dtype=float)
        fig, ax = plt.subplots(figsize=(5, 4))
        im = ax.imshow(arr, origin="lower", cmap="viridis", vmin=0, vmax=max(5.0, float(np.nanpercentile(arr, 99))))
        fig.colorbar(im, ax=ax, label="PAE (A)")
        ax.set_title("%s %s PAE" % (candidate_id, state))
        fig.tight_layout(); fig.savefig(out_dir / "pae.png", dpi=120); plt.close(fig)
    # contacts.tsv
    binder = ordered_residues(residues, "D")
    target_meta = []
    for ch in ("A", "B", "C"):
        for num, d in ordered_residues(residues, ch):
            for atom, element, xyz in d["atoms"]:
                if element.upper() != "H":
                    target_meta.append((ch, num, d["name"], atom, xyz))
    contacts = residue_contacts(binder, None, target_meta, cutoff=4.0)
    with (out_dir / "contacts.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["binder_resnum", "binder_resname", "partner_chain", "partner_resnum",
                    "partner_resname", "min_dist_A"])
        for (bnum, pchain, pnum), (dist, pname, bname) in sorted(contacts.items()):
            w.writerow([bnum, bname, pchain, pnum, pname, "%.3f" % dist])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--af3-out", type=Path, required=True)
    ap.add_argument("--ref-json", type=Path, default=ROOT / "binder" / "prep" / "ref.json")
    ap.add_argument("--ref-pdb", type=Path, default=ROOT / "binder" / "prep" / "target_MT_9LLU.pdb")
    ap.add_argument("--designs", type=Path, default=ROOT / "binder" / "analysis" / "rfd4_designs.tsv")
    ap.add_argument("--layout", choices=["af3", "localfold"], default="af3")
    ap.add_argument("--screen-min-ipae-max", type=float, default=2.5)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)
    ref = json.loads(args.ref_json.read_text())
    ref_ca = parse_pdb_ca(args.ref_pdb)
    designs = {}
    if args.designs.exists():
        with args.designs.open() as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row.get("cif"):
                    designs[row["candidate_id"]] = row["cif"]
    design_cache = {}
    want_confirm = "confirm" in args.out.name.lower()
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    model_meta = []
    tag_dirs = sorted([p for p in args.af3_out.iterdir() if p.is_dir()])
    for tag_dir in tag_dirs:
        cid, state, confirm = parse_tag(tag_dir.name)
        if cid is None or confirm != want_confirm:
            continue
        models = []
        if args.layout == "localfold":
            for seed, sample, mp, cp, sp, rel in localfold_seed_models(tag_dir):
                models.append((seed, sample, Path(mp), Path(cp), Path(sp), rel))
        else:
            for model_dir in sorted([p for p in tag_dir.rglob("seed-*_sample-*") if p.is_dir()]):
                m = re.match(r"seed-(\d+)_sample-(\d+)$", model_dir.name)
                if not m:
                    continue
                seed, sample = int(m.group(1)), int(m.group(2))
                model_files = sorted(model_dir.glob("*_model.cif"))
                if not model_files:
                    continue
                model_path = model_files[0]
                prefix = model_path.name[:-len("_model.cif")]
                conf_path = model_dir / (prefix + "_confidences.json")
                summary_path = model_dir / (prefix + "_summary_confidences.json")
                models.append((seed, sample, model_path, conf_path, summary_path, model_dir))
        for seed, sample, model_path, conf_path, summary_path, model_dir in models:
            row = {k: None for k in MODEL_COLUMNS}
            row.update({"candidate_id": cid, "state": state, "seed": seed, "sample": sample,
                        "model_path": str(model_path), "confirm": confirm, "error": ""})
            try:
                residues = parse_model(model_path)
                conf = json.loads(conf_path.read_text()) if conf_path.exists() else {}
                summary = json.loads(summary_path.read_text()) if summary_path.exists() else {}
                # confidence summary fields
                for key in ("ptm", "iptm", "ranking_score", "has_clash", "fraction_disordered"):
                    v = summary.get(key)
                    if v is not None:
                        try:
                            row[key] = float(v)
                        except Exception:
                            row[key] = None
                if row["iptm"] is None and summary.get("chain_pair_iptm"):
                    try:
                        mat = summary["chain_pair_iptm"]
                        vals = [float(mat[i][j]) for i in range(len(mat)) for j in range(len(mat)) if i != j]
                        if vals:
                            row["iptm"] = max(vals)
                    except Exception:
                        pass
                if summary:
                    for k, v in localfold_summary_fields(summary).items():
                        if v is not None:
                            row[k] = v
                chain_vals = {ch: chain_plddts(residues, ch) for ch in ("A", "B", "C", "D")}
                for ch in ("A", "B", "C", "D"):
                    row["plddt_%s" % ch] = mean_or_none(chain_vals[ch])
                row["binder_plddt"] = row["plddt_D"]
                row["peptide_plddt"] = row["plddt_C"] if state != "apo" else None
                row["binder_plddt_min"] = min(chain_vals["D"]) if chain_vals["D"] else None
                binder = ordered_residues(residues, "D")
                binder_ca = ca_coords(binder)
                row["_binder_ca"] = binder_ca
                if state != "apo":
                    for ch in ("A", "B", "C"):
                        if not ordered_residues(residues, ch):
                            raise ValueError("missing target chain %s" % ch)
                    if not binder:
                        raise ValueError("missing binder chain D")
                    # interface pLDDT
                    target_heavy = []
                    for ch in ("A", "B", "C"):
                        for num, d in ordered_residues(residues, ch):
                            target_heavy.extend(heavy_coords(d))
                    target_heavy = np.asarray(target_heavy, dtype=float)
                    intf_vals = []
                    for bnum, bd in binder:
                        bat = heavy_coords(bd)
                        if len(bat) and len(target_heavy):
                            dmin = float(np.sqrt(np.min(np.sum((bat[:, None, :] - target_heavy[None, :, :]) ** 2, axis=2))))
                            if dmin <= 8.0 and bd["ca_plddt"] is not None:
                                intf_vals.append(float(bd["ca_plddt"]))
                    row["interface_plddt"] = mean_or_none(intf_vals)
                    # PAE metrics
                    pae = conf.get("pae")
                    token_chains = conf.get("token_chain_ids")
                    if pae and token_chains:
                        pae = np.asarray(pae, dtype=float)
                        b_idx = [i for i, c in enumerate(token_chains) if c == "D"]
                        t_idx = [i for i, c in enumerate(token_chains) if c in ("A", "B", "C")]
                        if b_idx and t_idx:
                            b2t = pae[np.ix_(b_idx, t_idx)].mean(axis=1)
                            t2b = pae[np.ix_(t_idx, b_idx)].mean(axis=1)
                            row["min_ipae_binder_to_target"] = float(np.min(b2t))
                            row["pae_median_binder_to_target"] = float(np.median(b2t))
                            row["pae_median_target_to_binder"] = float(np.median(t2b))
                    # hotspot contacts
                    binder_heavy = np.asarray([xyz for _, bd in binder for xyz in heavy_coords(bd)], dtype=float)
                    peptide = dict(ordered_residues(residues, "C"))
                    for num, label in ((4, "P4"), (5, "P5"), (8, "P8")):
                        d = peptide.get(num)
                        if d is None:
                            continue
                        sc = sidechain_coords(d)
                        if len(sc) == 0 or len(binder_heavy) == 0:
                            continue
                        diff = sc[:, None, :] - binder_heavy[None, :, :]
                        md = float(np.sqrt(np.min(np.sum(diff * diff, axis=2))))
                        row["min_dist_%s" % label] = md
                        row["contact_%s" % label] = bool(md <= 4.0)
                    # contacts counts and file
                    target_meta = []
                    for ch in ("A", "B", "C"):
                        for num, d in ordered_residues(residues, ch):
                            for atom, element, xyz in d["atoms"]:
                                if element.upper() != "H":
                                    target_meta.append((ch, num, d["name"], atom, xyz))
                    contacts = residue_contacts(binder, None, target_meta, cutoff=4.0)
                    row["binder_peptide_contacts"] = sum(1 for (bn, ch, rn) in contacts if ch == "C")
                    row["binder_HLA_contacts"] = sum(1 for (bn, ch, rn) in contacts if ch in ("A", "B"))
                    # RMSD to design
                    dcif = designs.get(cid)
                    if dcif:
                        if dcif not in design_cache:
                            try:
                                design_cache[dcif] = parse_model_cif(dcif)
                            except Exception:
                                design_cache[dcif] = None
                        dres = design_cache[dcif]
                        if dres:
                            m_tgt = np.vstack([ca_coords(ordered_residues(residues, ch)) for ch in ("A", "B", "C")])
                            d_tgt = np.vstack([ca_coords(ordered_residues(dres, ch)) for ch in ("A", "B", "C")])
                            m_bind = ca_coords(ordered_residues(residues, "D"))
                            d_bind = ca_coords(ordered_residues(dres, "D"))
                            row["binder_rmsd_to_design"] = align_and_rmsd(m_tgt, d_tgt, m_bind, d_bind)
                    # target alignment to ref MT for peptide geometry
                    try:
                        m_tgt = np.vstack([ca_coords(ordered_residues(residues, ch)) for ch in ("A", "B", "C")])
                        r_tgt = np.vstack([ref_ca[ch] for ch in ("A", "B", "C")])
                        m_pep = ca_coords(ordered_residues(residues, "C"))
                        r_pep = ref_ca["C"]
                        if len(m_tgt) == len(r_tgt) and len(m_pep) == len(r_pep) == 9:
                            R, t = kabsch(m_tgt, r_tgt)
                            moved = m_pep @ R.T + t
                            row["peptide_rmsd_to_ref"] = rmsd(moved, r_pep)
                            for idx, label in ((3, "P4"), (4, "P5"), (7, "P8")):
                                row["%s_CA_deviation" % label] = float(np.linalg.norm(moved[idx] - r_pep[idx]))
                    except Exception:
                        pass
                    make_plots_and_contacts(residues, conf, out / tag_dir.name / model_dir.name,
                                            cid, state, seed, sample)
                else:
                    # apo: only binder foldability; plot/contacts not target-based
                    make_plots_and_contacts(residues, conf, out / tag_dir.name / model_dir.name,
                                            cid, state, seed, sample)
            except Exception as exc:
                row["error"] = str(exc)
            rows.append(row)
            model_meta.append(row)

    # Compute apo-vs-holo binder RMSD using representative highest-ranking MT model.
    mt_best = {}
    for r in rows:
        if r["state"] == "MT" and finite(r.get("ranking_score")) and r.get("_binder_ca") is not None:
            cid = r["candidate_id"]
            if cid not in mt_best or r["ranking_score"] > mt_best[cid]["ranking_score"]:
                mt_best[cid] = r
    for r in rows:
        if r["state"] == "apo" and r.get("_binder_ca") is not None:
            rep = mt_best.get(r["candidate_id"])
            if rep is not None and rep.get("_binder_ca") is not None:
                a = r["_binder_ca"]; b = rep["_binder_ca"]
                if len(a) == len(b) and len(a) > 0:
                    R, t = kabsch(a, b)
                    moved = a @ R.T + t
                    r["binder_rmsd_to_design_apo"] = rmsd(moved, b)

    # Write per-model table.
    with (out / "qc_models.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=MODEL_COLUMNS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: fmt(r.get(k)) for k in MODEL_COLUMNS})

    # Aggregate per candidate/state.
    groups = defaultdict(list)
    for r in rows:
        groups[(r["candidate_id"], r["state"], r["confirm"])].append(r)
    summaries = {}
    summary_rows = []
    summary_cols = ["candidate_id", "state", "confirm", "n_models", "n_clash_seeds"] + \
                   [k + "_median" for k in SUMMARY_MEDIANS] + \
                   ["has_clash_frac", "contact_P4_frac", "contact_P5_frac", "contact_P8_frac",
                    "any_peptide_contact_frac"]
    for (cid, state, confirm), grp in sorted(groups.items()):
        srow = {"candidate_id": cid, "state": state, "confirm": confirm,
                "n_models": len(grp),
                "n_clash_seeds": sum(1 for r in grp if finite(r.get("has_clash")) and float(r["has_clash"]) > 0)}
        for k in SUMMARY_MEDIANS:
            vals = [float(r[k]) for r in grp if finite(r.get(k))]
            srow[k + "_median"] = float(np.median(vals)) if vals else None
        for k in ("contact_P4", "contact_P5", "contact_P8"):
            vals = [1.0 if r.get(k) is True else 0.0 for r in grp if r.get(k) is not None]
            srow[k + "_frac"] = float(np.mean(vals)) if vals else None
        vals = [1.0 if (finite(r.get("binder_peptide_contacts")) and float(r["binder_peptide_contacts"]) > 0) else 0.0
                for r in grp if r.get("binder_peptide_contacts") is not None]
        srow["any_peptide_contact_frac"] = float(np.mean(vals)) if vals else None
        hvals = [float(r["has_clash"]) for r in grp if finite(r.get("has_clash"))]
        srow["has_clash_frac"] = float(np.mean(hvals)) if hvals else None
        summaries[(cid, state)] = srow
        summary_rows.append(srow)
    with (out / "qc_summary.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=summary_cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for srow in summary_rows:
            w.writerow({k: fmt(srow.get(k)) for k in summary_cols})

    # Per-candidate contrast and scores.
    candidates = sorted(set(cid for (cid, state) in summaries))
    contrast_cols = ["candidate_id", "delta_interface_plddt", "delta_iptm", "delta_min_ipae",
                     "MT_contact_P4_frac", "WT_contact_P4_frac", "AA_contact_P4_frac",
                     "MT_contact_P5_frac", "WT_contact_P5_frac", "AA_contact_P5_frac",
                     "wt_P4_contact_lost", "aa_P4_lost", "aa_P5_lost", "af3_specificity_score",
                     "comp_interface_plddt", "comp_iptm", "comp_min_ipae", "comp_P4_loss",
                     "comp_AA_loss", "missing_states"]
    score_cols = ["candidate_id", "AF3-CIS_MT", "AF3-CIS_WT", "AF3-CIS_AA",
                  "AF3-Specificity", "missing_states"] + \
                 ["cis_mt_" + k for k in ("interface_confidence", "design_agreement",
                                          "hotspot_engagement", "apo_self_consistency")] + \
                 ["cis_wt_" + k for k in ("interface_confidence", "design_agreement",
                                          "hotspot_engagement", "apo_self_consistency")] + \
                 ["cis_aa_" + k for k in ("interface_confidence", "design_agreement",
                                          "hotspot_engagement", "apo_self_consistency")] + \
                 ["spec_" + k for k in ("delta_interface_plddt", "delta_iptm", "delta_min_ipae",
                                        "comp_interface_plddt", "comp_iptm", "comp_min_ipae",
                                        "P4_loss", "AA_loss")] + \
                 ["mt_iptm_median", "mt_interface_plddt_median", "mt_min_ipae_median",
                  "mt_binder_rmsd_median", "mt_frac_P4", "mt_frac_P5", "mt_frac_any_peptide",
                  "apo_plddt_median", "apo_holo_rmsd_median"]
    contrast_rows, score_rows = [], []
    for cid in candidates:
        mt_s = summaries.get((cid, "MT"))
        wt_s = summaries.get((cid, "WT"))
        aa_s = summaries.get((cid, "AA"))
        apo_s = summaries.get((cid, "apo"))
        def state_metrics(s):
            if s is None:
                return None
            return {"iptm": s.get("iptm_median"),
                    "interface_plddt": s.get("interface_plddt_median"),
                    "min_ipae": s.get("min_ipae_binder_to_target_median"),
                    "binder_rmsd": s.get("binder_rmsd_to_design_median"),
                    "frac_P4": s.get("contact_P4_frac"),
                    "frac_P5": s.get("contact_P5_frac"),
                    "frac_any_peptide": s.get("any_peptide_contact_frac")}
        apo_plddt = apo_s.get("binder_plddt_median") if apo_s else None
        apo_rmsd = apo_s.get("binder_rmsd_to_design_apo_median") if apo_s else None
        missing = set()
        cis_vals = {}
        cis_comps = {}
        for st, s in (("MT", mt_s), ("WT", wt_s), ("AA", aa_s)):
            if s is None:
                missing.add(st)
                cis_vals[st], cis_comps[st] = None, {"missing": [st]}
            else:
                val, comp = compute_cis(state_metrics(s), apo_plddt, apo_rmsd)
                cis_vals[st], cis_comps[st] = val, comp
                for m in comp.get("missing", []):
                    if m == "apo":
                        missing.add("apo")
                    elif m == "state":
                        missing.add(st)
                    else:
                        missing.add(st)
        if apo_s is None:
            missing.add("apo")
        spec_mt = state_metrics(mt_s) if mt_s else None
        spec_wt = state_metrics(wt_s) if wt_s else None
        spec_aa = state_metrics(aa_s) if aa_s else None
        spec_val, spec_comp = compute_specificity(spec_mt, spec_wt, spec_aa)
        for m in spec_comp.get("missing", []):
            missing.add(m)
        miss = ",".join(sorted(missing)) if missing else ""
        srow = {"candidate_id": cid, "AF3-CIS_MT": cis_vals["MT"], "AF3-CIS_WT": cis_vals["WT"],
                "AF3-CIS_AA": cis_vals["AA"], "AF3-Specificity": spec_val,
                "missing_states": miss}
        for st in ("mt", "wt", "aa"):
            comp = cis_comps[st.upper()]
            for k in ("interface_confidence", "design_agreement", "hotspot_engagement", "apo_self_consistency"):
                srow["cis_%s_%s" % (st, k)] = comp.get(k)
        for k in ("delta_interface_plddt", "delta_iptm", "delta_min_ipae",
                  "comp_interface_plddt", "comp_iptm", "comp_min_ipae", "P4_loss", "AA_loss"):
            srow["spec_" + k] = spec_comp.get(k)
        if mt_s:
            srow.update({"mt_iptm_median": mt_s.get("iptm_median"),
                         "mt_interface_plddt_median": mt_s.get("interface_plddt_median"),
                         "mt_min_ipae_median": mt_s.get("min_ipae_binder_to_target_median"),
                         "mt_binder_rmsd_median": mt_s.get("binder_rmsd_to_design_median"),
                         "mt_frac_P4": mt_s.get("contact_P4_frac"),
                         "mt_frac_P5": mt_s.get("contact_P5_frac"),
                         "mt_frac_any_peptide": mt_s.get("any_peptide_contact_frac")})
        srow["apo_plddt_median"] = apo_plddt
        srow["apo_holo_rmsd_median"] = apo_rmsd
        score_rows.append(srow)
        crow = {"candidate_id": cid, "missing_states": miss}
        for k in ("delta_interface_plddt", "delta_iptm", "delta_min_ipae",
                  "comp_interface_plddt", "comp_iptm", "comp_min_ipae",
                  "comp_P4_loss", "comp_AA_loss", "P4_loss", "AA_loss",
                  "wt_P4_contact_lost", "aa_P4_lost", "aa_P5_lost"):
            if k == "comp_P4_loss":
                crow[k] = spec_comp.get("P4_loss")
            elif k == "comp_AA_loss":
                crow[k] = spec_comp.get("AA_loss")
            else:
                crow[k] = spec_comp.get(k)
        crow["af3_specificity_score"] = spec_val
        for st, key in (("MT", "MT"), ("WT", "WT"), ("AA", "AA")):
            s = summaries.get((cid, key))
            crow[key + "_contact_P4_frac"] = s.get("contact_P4_frac") if s else None
            crow[key + "_contact_P5_frac"] = s.get("contact_P5_frac") if s else None
        contrast_rows.append(crow)
    with (out / "mt_wt_contrast.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=contrast_cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in contrast_rows:
            w.writerow({k: fmt(r.get(k)) for k in contrast_cols})
    with (out / "af3_cofold_scores.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=score_cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in score_rows:
            w.writerow({k: fmt(r.get(k)) for k in score_cols})

    # MT screen pass table.
    pass_cols = ["candidate_id", "n_models", "binder_plddt_median", "iptm_median",
                 "min_ipae_binder_to_target_median", "binder_rmsd_to_design_median",
                 "contact_P4_frac", "contact_P5_frac", "n_clash_seeds", "has_clash_frac"]
    pass_rows = []
    for cid in candidates:
        s = summaries.get((cid, "MT"))
        if s is None:
            continue
        ok = (finite(s.get("binder_plddt_median")) and float(s["binder_plddt_median"]) >= 75.0
              and finite(s.get("iptm_median")) and float(s["iptm_median"]) >= 0.70
              and finite(s.get("min_ipae_binder_to_target_median")) and float(s["min_ipae_binder_to_target_median"]) <= args.screen_min_ipae_max
              and finite(s.get("binder_rmsd_to_design_median")) and float(s["binder_rmsd_to_design_median"]) <= 3.0
              and finite(s.get("contact_P4_frac")) and float(s["contact_P4_frac"]) >= (1.0 / 3.0) - 1e-9
              and finite(s.get("contact_P5_frac")) and float(s["contact_P5_frac"]) >= (1.0 / 3.0) - 1e-9
              and int(s.get("n_clash_seeds", 0)) <= 1)
        if ok:
            pass_rows.append({k: s.get(k) for k in pass_cols if k != "candidate_id"})
            pass_rows[-1]["candidate_id"] = cid
    with (out / "mt_screen_pass.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=pass_cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in pass_rows:
            w.writerow({k: fmt(r.get(k)) for k in pass_cols})
    print("models=%d summaries=%d candidates=%d mt_pass=%d out=%s" %
          (len(rows), len(summary_rows), len(candidates), len(pass_rows), out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
