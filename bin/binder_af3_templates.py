#!/usr/bin/env python
"""Generate target-templated AF3 rescue inputs (target chains templated, binder untemplated).

Run with the PyMOL/Gemmi Python:
  "$PYMPL_PY" bin/binder_af3_templates.py --selected binder/analysis/rfd4_selected.tsv \
      --states MT,WT,AA --seeds 11,37,71 --include-apo \
      --out-dir binder/af3_template/in --template-dir binder/prep
"""
import argparse
import json
import sys
from pathlib import Path

import gemmi

ROOT = Path(__file__).resolve().parents[1]
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
       "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
       "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
       "TYR": "Y", "VAL": "V"}
STATES = {"MT": "VVPDEPPEV", "WT": "VVPYEPPEV", "AA": "VVPAAPPEV"}
TARGET_PDBS = {"MT": "target_MT_9LLU.pdb", "WT": "target_WT_21EX.pdb"}


def write_single_chain_template(pdb_path, chain_id, out_path):
    st = gemmi.read_structure(str(pdb_path))
    chain = st[0][chain_id]
    residues = [r for r in chain if r.name in AA3]
    seq = "".join(AA3[r.name] for r in residues)
    lines = ["data_template_%s" % chain_id, "_entry.id template_%s" % chain_id,
             "_pdbx_audit_revision_history.revision_date 2026-07-22", "#", "loop_",
             "_entity.id", "_entity.type", "1 polymer", "#", "loop_",
             "_entity_poly.entity_id", "_entity_poly.type", "_entity_poly.pdbx_strand_id",
             "_entity_poly.pdbx_seq_one_letter_code",
             "1 'polypeptide(L)' %s '%s'" % (chain_id, seq), "#", "loop_",
             "_entity_poly_seq.entity_id", "_entity_poly_seq.num", "_entity_poly_seq.mon_id",
             "_entity_poly_seq.hetero"]
    for i, r in enumerate(residues, 1):
        lines.append("1 %d %s n" % (i, r.name))
    lines += ["#", "loop_", "_struct_asym.id", "_struct_asym.entity_id", "%s 1" % chain_id,
              "#", "loop_"]
    cols = ["group_PDB", "id", "type_symbol", "label_atom_id", "label_alt_id",
            "label_comp_id", "label_asym_id", "label_entity_id", "label_seq_id",
            "pdbx_PDB_ins_code", "Cartn_x", "Cartn_y", "Cartn_z", "occupancy",
            "B_iso_or_equiv", "pdbx_formal_charge", "auth_seq_id", "auth_asym_id",
            "pdbx_PDB_model_num"]
    lines += ["_atom_site." + c for c in cols]
    aid = 1
    for i, r in enumerate(residues, 1):
        for a in r:
            if a.element.name == "H":
                continue
            vals = ["ATOM", str(aid), a.element.name, a.name, ".", r.name, chain_id, "1",
                    str(i), "?", "%.3f" % a.pos.x, "%.3f" % a.pos.y, "%.3f" % a.pos.z,
                    "1.00", "%.2f" % a.b_iso, "?", str(r.seqid.num), chain_id, "1"]
            lines.append(" ".join(vals))
            aid += 1
    lines.append("#")
    Path(out_path).write_text("\n".join(lines) + "\n")
    return len(residues)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--selected", type=Path, required=True)
    ap.add_argument("--ref", type=Path, default=ROOT / "binder" / "prep" / "ref.json")
    ap.add_argument("--prep-dir", type=Path, default=ROOT / "binder" / "prep")
    ap.add_argument("--template-dir", type=Path, default=ROOT / "binder" / "prep")
    ap.add_argument("--states", default="MT,WT,AA")
    ap.add_argument("--seeds", default="11,37,71")
    ap.add_argument("--include-apo", action="store_true")
    ap.add_argument("--tag-suffix", default="")
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args(argv)
    ref = json.loads(args.ref.read_text())
    template_dir = Path(args.template_dir).resolve()
    template_dir.mkdir(parents=True, exist_ok=True)
    tmpl = {}
    for state in ("MT", "WT"):
        pdb = Path(args.prep_dir).resolve() / TARGET_PDBS[state]
        tmpl[state] = {}
        for ch in ("A", "B", "C"):
            p = template_dir / ("template_%s_%s.cif" % (state, ch))
            n = write_single_chain_template(pdb, ch, p)
            tmpl[state][ch] = (p, n)
    # AA uses MT A/B templates only; C peptide has no experimental AA template
    tmpl["AA"] = {"A": tmpl["MT"]["A"], "B": tmpl["MT"]["B"]}
    rows = []
    with args.selected.open() as fh:
        header = fh.readline().rstrip("\n").split("\t")
        ci = header.index("candidate_id"); si = header.index("binder_sequence")
        for line in fh:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            rows.append((parts[ci], parts[si].strip().upper()))
    states = [s.strip() for s in args.states.split(",") if s.strip()]
    seeds = [int(s.strip()) for s in args.seeds.split(",") if s.strip()]
    out_dir = Path(args.out_dir); out_dir.mkdir(parents=True, exist_ok=True)
    suffix = args.tag_suffix or ""
    n = 0
    for cid, binder in rows:
        for state in states:
            name = "%s_%s%s" % (cid, state, suffix)
            seqs = []
            for ch in ("A", "B", "C"):
                pep = STATES[state] if ch == "C" else (ref["A"] if ch == "A" else ref["B"])
                tlist = []
                if ch in tmpl.get(state, {}):
                    p, ln = tmpl[state][ch]
                    tlist = [{"mmcifPath": str(p), "queryIndices": list(range(ln)),
                              "templateIndices": list(range(ln))}]
                seqs.append({"protein": {"id": ch, "sequence": pep, "templates": tlist,
                                         "unpairedMsa": "", "pairedMsa": ""}})
            seqs.append({"protein": {"id": "D", "sequence": binder, "templates": [],
                                     "unpairedMsa": "", "pairedMsa": ""}})
            doc = {"name": name, "dialect": "alphafold3", "version": 3,
                   "modelSeeds": seeds, "sequences": seqs}
            (out_dir / (name + ".json")).write_text(json.dumps(doc, indent=1) + "\n")
            n += 1
        if args.include_apo:
            name = "%s_apo%s" % (cid, suffix)
            doc = {"name": name, "dialect": "alphafold3", "version": 3,
                   "modelSeeds": seeds,
                   "sequences": [{"protein": {"id": "D", "sequence": binder,
                                               "templates": [], "unpairedMsa": "",
                                               "pairedMsa": ""}}]}
            (out_dir / (name + ".json")).write_text(json.dumps(doc, indent=1) + "\n")
            n += 1
    print("wrote %d template AF3 inputs to %s" % (n, out_dir))
    return 0


if __name__ == "__main__":
    sys.exit(main())
