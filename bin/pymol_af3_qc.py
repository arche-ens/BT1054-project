#!/usr/bin/env python
"""Align AF3/predicted models on the HLA A platform and record RMSD readouts.

Run with the PyMOL Python from the project root:
  "$PYMPL_PY" bin/pymol_af3_qc.py --ref prep/B.pdb \
      --models af3/out/<tag>/seed-*_sample-*/*_model.cif \
      --out analysis/af3_qc/pymol
"""
import argparse
import csv
import json
import re
from pathlib import Path

import numpy as np

from pymol import cmd


def label_from_path(path):
    p = Path(path)
    # <tag>_seed-<seed>_sample-<i>_model.cif
    m = re.match(r"(.+?)_seed-(\d+)_sample-(\d+)_model\.cif$", p.name)
    if m:
        return f"{m.group(1)}_seed{m.group(2)}_sample{m.group(3)}"
    return p.stem


def ca_map(obj, chain):
    model = cmd.get_model(f"{obj} and chain {chain} and name CA")
    out = {}
    for atom in model.atom:
        try:
            num = int(re.sub(r"[^0-9-]", "", atom.resi))
        except ValueError:
            continue
        out[num] = np.array(atom.coord, dtype=float)
    return out


def rmsd_on_common(a, b, numbers=None):
    keys = sorted(set(a) & set(b)) if numbers is None else [i for i in numbers if i in a and i in b]
    if not keys:
        return float("nan"), 0
    vals = np.array([np.sum((a[k] - b[k]) ** 2) for k in keys], dtype=float)
    return float(np.sqrt(np.mean(vals))), len(keys)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", type=Path, required=True)
    ap.add_argument("--models", nargs="+", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=Path("analysis/af3_qc/pymol"))
    ap.add_argument("--ref-json", type=Path, default=Path("prep/ref.json"))
    args = ap.parse_args()

    ref = json.loads(args.ref_json.read_text()) if args.ref_json.exists() else {}
    alpha = ref.get("D", "")
    beta = ref.get("E", "")
    seq_map = {"parent": (alpha, beta)}
    cdr3_map = {"parent": ("CAEISTSGTYKYIF", "CASSLGGTGGIYNEQFF")}
    shortlist = Path("tcr/shortlist.tsv")
    if shortlist.exists():
        with shortlist.open() as f:
            for r in csv.DictReader(f, delimiter="\t"):
                cdr3_map[r["tag"]] = (r["alphaCDR3"], r["betaCDR3"])
    denovo = Path("tcr/denovo.tsv")
    if denovo.exists():
        for line in denovo.read_text().splitlines():
            if line.strip():
                tag, a_seq, b_seq = line.split("\t")
                seq_map[tag] = (a_seq, b_seq)
    args.out.mkdir(parents=True, exist_ok=True)
    rows = []
    for model_path in args.models:
        label = label_from_path(model_path)
        base_tag = re.sub(r"_(MT|WT)$", "", label.split("_seed")[0])
        a_seq, b_seq = seq_map.get(base_tag, seq_map["parent"])
        a_cdr3_str, b_cdr3_str = cdr3_map.get(base_tag, cdr3_map["parent"])
        a_cdr3 = range(a_seq.index(a_cdr3_str) + 1, a_seq.index(a_cdr3_str) + len(a_cdr3_str) + 1) if a_cdr3_str in a_seq else []
        b_cdr3 = range(b_seq.index(b_cdr3_str) + 1, b_seq.index(b_cdr3_str) + len(b_cdr3_str) + 1) if b_cdr3_str in b_seq else []
        sub = args.out / label
        sub.mkdir(parents=True, exist_ok=True)
        cmd.reinitialize()
        cmd.load(str(args.ref), "ref")
        cmd.load(str(model_path), "pred")
        # Fit the model HLA heavy chain (work numbering 2-181, corresponding to
        # resolved mature residues 1-180) onto the 9LLU reference.
        cmd.align(
            "pred and chain A and resi 2-181 and name CA",
            "ref and chain A and resi 2-181 and name CA",
            cycles=0, transform=1, object="hla_fit",
        )
        ref_a = ca_map("ref", "A")
        mod_a = ca_map("pred", "A")
        hla_rmsd, hla_n = rmsd_on_common(ref_a, mod_a, range(2, 182))
        ref_c = ca_map("ref", "C")
        mod_c = ca_map("pred", "C")
        pep_rmsd, pep_n = rmsd_on_common(ref_c, mod_c)
        ref_d = ca_map("ref", "D")
        mod_d = ca_map("pred", "D")
        ref_e = ca_map("ref", "E")
        mod_e = ca_map("pred", "E")
        a_cdr3_rmsd, _ = rmsd_on_common(ref_d, mod_d, a_cdr3)
        b_cdr3_rmsd, _ = rmsd_on_common(ref_e, mod_e, b_cdr3)
        p4_dev = (
            float(np.linalg.norm(mod_c[4] - ref_c[4]))
            if 4 in ref_c and 4 in mod_c else float("nan")
        )
        p5_dev = (
            float(np.linalg.norm(mod_c[5] - ref_c[5]))
            if 5 in ref_c and 5 in mod_c else float("nan")
        )
        p8_dev = (
            float(np.linalg.norm(mod_c[8] - ref_c[8]))
            if 8 in ref_c and 8 in mod_c else float("nan")
        )
        # styling / selections for opening the saved session interactively
        cmd.hide("everything")
        cmd.show("cartoon", "pred")
        cmd.show("sticks", "pred and chain C and resi 4+5+8")
        cmd.show("sticks", "byres (pred and chain D+E within 4.0 of (pred and chain C and resi 4+5+8))")
        cmd.color("gray70", "ref")
        cmd.color("marine", "pred and chain A")
        cmd.color("cyan", "pred and chain B")
        cmd.color("yellow", "pred and chain C")
        cmd.color("salmon", "pred and chain D")
        cmd.color("magenta", "pred and chain E")
        cmd.bg_color("white")
        cmd.set("cartoon_transparency", 0.0)
        cmd.orient("pred and chain C")
        cmd.deselect()
        try:
            cmd.save(str(sub / f"{label}.pse"))
        except Exception as e:
            print(f"warning: PSE save failed for {label}: {e}")
        rows.append(
            {
                "label": label,
                "model": str(model_path),
                "hla_A_CA_RMSD": f"{hla_rmsd:.3f}",
                "hla_A_n_CA": hla_n,
                "peptide_CA_RMSD": f"{pep_rmsd:.3f}",
                "peptide_n_CA": pep_n,
                "P4_CA_deviation": f"{p4_dev:.3f}",
                "P5_CA_deviation": f"{p5_dev:.3f}",
                "P8_CA_deviation": f"{p8_dev:.3f}",
                "alpha_CDR3_CA_RMSD": f"{a_cdr3_rmsd:.3f}",
                "beta_CDR3_CA_RMSD": f"{b_cdr3_rmsd:.3f}",
                "session": str(sub / f"{label}.pse"),
            }
        )
        print(f"{label}: HLA A RMSD={hla_rmsd:.3f} A (n={hla_n}); peptide RMSD={pep_rmsd:.3f} A; "
              f"CDR3a={a_cdr3_rmsd:.3f} A; CDR3b={b_cdr3_rmsd:.3f} A")

    fields = list(rows[0].keys())
    with (args.out / "pymol_metrics.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote: {args.out}/pymol_metrics.tsv")
    print(f"wrote sessions under: {args.out}/<label>/<label>.pse")


if __name__ == "__main__":
    main()
