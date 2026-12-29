#!/usr/bin/env python
"""Prepare frozen pMHC reference structures and single-sequence AF3 inputs.

Run with the PyMOL/Gemmi Python from the project root:
  "$PYMPL_PY" bin/binder_prepare.py refs --out-dir binder/prep
  "$PYMPL_PY" bin/binder_prepare.py af3-inputs --selected binder/analysis/rfd4_selected.tsv \
      --states MT,WT,AA --seeds 11,37,71 --include-apo --out-dir binder/af3/in
  "$PYMPL_PY" bin/binder_prepare.py self-test
"""
import argparse
import json
import sys
from pathlib import Path

import gemmi

ROOT = Path(__file__).resolve().parents[1]
AA = set("ACDEFGHIKLMNPQRSTVWY")
CHAIN_LENGTHS = {"A": 275, "B": 100, "C": 9}
PEPTIDE_STATES = {"MT": "VVPDEPPEV", "WT": "VVPYEPPEV", "AA": "VVPAAPPEV"}
TARGETS = [
    ("MT_9LLU", "target_MT_9LLU.pdb", "B.pdb", "9LLU.cif", "VVPDEPPEV"),
    ("MT_21GJ", "target_MT_21GJ.pdb", "U_D.pdb", "21GJ.cif", "VVPDEPPEV"),
    ("WT_21EX", "target_WT_21EX.pdb", "U_Y.pdb", "21EX.cif", "VVPYEPPEV"),
]
HOTSPOTS = {
    "C:4 ASP": {"chain": "C", "resnum": 4, "resname": "ASP", "atoms": ["CG", "OD1", "OD2"]},
    "C:5 GLU": {"chain": "C", "resnum": 5, "resname": "GLU", "atoms": ["CD", "OE1", "OE2"]},
    "C:8 GLU": {"chain": "C", "resnum": 8, "resname": "GLU", "atoms": ["CD", "OE1", "OE2"]},
}


def residue_letter(res):
    info = gemmi.find_tabulated_residue(res.name)
    letter = (info.one_letter_code or "").upper()
    if letter not in AA:
        raise ValueError("non-canonical residue %s in %s" % (res.name, res.seqid))
    return letter


def clean_structure(path):
    st = gemmi.read_structure(str(path))
    if len(st) < 1:
        raise ValueError("no model in %s" % path)
    st.remove_ligands_and_waters()
    st.remove_hydrogens()
    st.remove_alternative_conformations()
    return st


def polymer_residues(chain):
    out = []
    for r in chain:
        letter = (gemmi.find_tabulated_residue(r.name).one_letter_code or "").upper()
        if letter in AA:
            out.append(r)
    return out


def chain_sequence(chain):
    return "".join(residue_letter(r) for r in polymer_residues(chain))


def raw_peptide_sequence(raw_cif):
    st = clean_structure(raw_cif)
    if not len(st[0]) or not any(c.name == "C" for c in st[0]):
        raise ValueError("raw CIF %s has no chain C" % raw_cif)
    ch = next(c for c in st[0] if c.name == "C")
    return chain_sequence(ch)


def verify_hotspots(chain_c, expected_peptide, label):
    residues = {r.seqid.num: r for r in polymer_residues(chain_c)}
    needs = {4: ("ASP", ["CG", "OD1", "OD2"]),
             5: ("GLU", ["CD", "OE1", "OE2"]),
             8: ("GLU", ["CD", "OE1", "OE2"])}
    if expected_peptide[3] == "Y":
        needs[4] = ("TYR", ["CG", "OH"])
    for num, (resname, atoms) in needs.items():
        if num not in residues:
            raise ValueError("%s hotspot missing: C:%d %s" % (label, num, resname))
        r = residues[num]
        if r.name != resname:
            raise ValueError("%s hotspot mismatch: C:%d expected %s found %s" %
                             (label, num, resname, r.name))
        have = {a.name for a in r}
        missing = [a for a in atoms if a not in have]
        if missing:
            raise ValueError("%s hotspot missing atom(s) C:%d %s: %s" %
                             (label, num, resname, ",".join(missing)))


def extract_target(prep_pdb, raw_cif, expected_peptide, label):
    st = clean_structure(prep_pdb)
    chains = {c.name: c for c in st[0]}
    for name in ("A", "B", "C"):
        if name not in chains:
            raise ValueError("%s target missing chain %s in %s" % (label, name, prep_pdb))
    res = {name: polymer_residues(chains[name]) for name in ("A", "B", "C")}
    for name in ("A", "B", "C"):
        if len(res[name]) != CHAIN_LENGTHS[name]:
            raise ValueError("%s chain %s has %d residues, expected %d" %
                             (label, name, len(res[name]), CHAIN_LENGTHS[name]))
    pep = "".join(residue_letter(r) for r in res["C"])
    if pep != expected_peptide:
        raise ValueError("%s peptide sequence %s != expected %s" %
                         (label, pep, expected_peptide))
    raw_pep = raw_peptide_sequence(raw_cif)
    if raw_pep != expected_peptide:
        raise ValueError("%s raw peptide sequence %s != expected %s" %
                         (label, raw_pep, expected_peptide))
    verify_hotspots(chains["C"], expected_peptide, label)

    out = gemmi.Structure()
    out.cell = st.cell
    out.spacegroup_hm = st.spacegroup_hm
    out.name = label
    model = gemmi.Model("1")
    ranges = {}
    for ci, name in enumerate(("A", "B", "C")):
        desired_start = {"A": 2, "B": 1, "C": 1}[name]
        residues = res[name]
        nums = [r.seqid.num for r in residues]
        contiguous = nums == list(range(nums[0], nums[0] + len(nums)))
        start = nums[0] if contiguous else desired_start
        if name == "C":
            start = 1
        ch = gemmi.Chain(name)
        for i, r in enumerate(residues):
            rc = r.clone()
            rc.seqid.num = start + i
            rc.seqid.icode = " "
            ch.add_residue(rc)
        model.add_chain(ch)
        ranges[name] = "%d-%d" % (start, start + len(residues) - 1)
    out.add_model(model)
    seqs = {name: "".join(residue_letter(r) for r in res[name]) for name in ("A", "B", "C")}
    return out, seqs, ranges


def run_refs(args):
    prep_dir = Path(args.prep_dir)
    raw_dir = Path(args.raw_dir)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    ref = {"chains": {}, "hotspots": dict(HOTSPOTS), "states": dict(PEPTIDE_STATES),
           "targets": {}}
    mt_seqs = None
    mt_ranges = None
    for label, out_name, prep_name, raw_name, pep in TARGETS:
        prep_pdb = prep_dir / prep_name
        raw_cif = raw_dir / raw_name
        if not prep_pdb.exists():
            raise FileNotFoundError(prep_pdb)
        if not raw_cif.exists():
            raise FileNotFoundError(raw_cif)
        st, seqs, ranges = extract_target(prep_pdb, raw_cif, pep, label)
        st.write_pdb(str(out_dir / out_name))
        if label == "MT_9LLU":
            mt_seqs, mt_ranges = seqs, ranges
        ref["targets"][label] = {
            "pdb": out_name,
            "source_prep": prep_name,
            "source_raw": raw_name,
            "peptide": pep,
            "label_ranges": ranges,
            "chain_lengths": {k: len(v) for k, v in seqs.items()},
        }
    roles = {"A": "HLA-A*02:01 heavy chain", "B": "beta-2-microglobulin",
             "C": "p53 Y220D MT peptide (VVPDEPPEV)"}
    for name in ("A", "B", "C"):
        ref[name] = mt_seqs[name]
        ref["chains"][name] = {
            "role": roles[name],
            "length": len(mt_seqs[name]),
            "label_range": mt_ranges[name],
            "sequence": mt_seqs[name],
        }
    ref["A:length"] = len(mt_seqs["A"])
    ref["B:length"] = len(mt_seqs["B"])
    ref["C:length"] = len(mt_seqs["C"])
    (out_dir / "ref.json").write_text(json.dumps(ref, indent=2) + "\n")
    (out_dir / "hotspots.json").write_text(json.dumps(HOTSPOTS, indent=2) + "\n")
    print("wrote %s (%d targets); A: %d aa, B: %d aa, C: %d aa" %
          (out_dir, len(TARGETS), len(mt_seqs["A"]), len(mt_seqs["B"]), len(mt_seqs["C"])))
    return 0


def load_ref(path):
    ref = json.loads(Path(path).read_text())
    for key in ("A", "B", "C"):
        if key not in ref:
            raise ValueError("ref.json missing sequence %s" % key)
    if len(ref["A"]) != 275 or len(ref["B"]) != 100 or len(ref["C"]) != 9:
        raise ValueError("ref.json target lengths are not 275/100/9")
    if ref["C"] != PEPTIDE_STATES["MT"]:
        raise ValueError("ref.json chain C is not MT peptide VVPDEPPEV")
    return ref


def af3_inputs(args):
    ref = load_ref(args.ref)
    states = [s.strip() for s in args.states.split(",") if s.strip()]
    seeds = [int(s.strip()) for s in args.seeds.split(",") if s.strip()]
    if not states:
        raise ValueError("--states must name at least one state")
    for s in states:
        if s not in PEPTIDE_STATES:
            raise ValueError("unknown state %s" % s)
    if not seeds:
        raise ValueError("--seeds must be non-empty")
    selected = Path(args.selected)
    rows = []
    with selected.open() as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if "candidate_id" not in header or "binder_sequence" not in header:
            raise ValueError("selected TSV must contain candidate_id and binder_sequence columns")
        ci = header.index("candidate_id")
        si = header.index("binder_sequence")
        for line in fh:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            cid, seq = parts[ci], parts[si].strip().upper()
            if not cid:
                raise ValueError("empty candidate_id")
            if not seq or any(a not in AA for a in seq):
                raise ValueError("candidate %s has non-canonical binder sequence" % cid)
            rows.append((cid, seq))
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    suffix = args.tag_suffix or ""
    target_ab = [("A", ref["A"]), ("B", ref["B"])]
    n = 0
    for cid, binder in rows:
        for state in states:
            name = "%s_%s%s" % (cid, state, suffix)
            seqs = [{"protein": {"id": cid_, "sequence": seq_, "templates": [],
                                 "unpairedMsa": "", "pairedMsa": ""}}
                    for cid_, seq_ in target_ab]
            seqs.append({"protein": {"id": "C", "sequence": PEPTIDE_STATES[state],
                                     "templates": [], "unpairedMsa": "", "pairedMsa": ""}})
            seqs.append({"protein": {"id": "D", "sequence": binder,
                                     "templates": [], "unpairedMsa": "", "pairedMsa": ""}})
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
    print("wrote %d AF3 input JSONs to %s" % (n, out_dir))
    return 0


def self_test(args):
    prep_dir = Path(args.prep_dir)
    ref = load_ref(prep_dir / "ref.json")
    for label, out_name, _, _, pep in TARGETS:
        p = prep_dir / out_name
        if not p.exists():
            raise FileNotFoundError(p)
        st = gemmi.read_structure(str(p))
        names = [c.name for c in st[0]]
        if names != ["A", "B", "C"]:
            raise ValueError("%s chains %s != A/B/C" % (p, names))
        if len(st[0]["A"]) != 275 or len(st[0]["B"]) != 100 or len(st[0]["C"]) != 9:
            raise ValueError("%s target lengths invalid" % p)
        if chain_sequence(st[0]["C"]) != pep:
            raise ValueError("%s peptide %s != %s" % (p, chain_sequence(st[0]["C"]), pep))
    verify_hotspots(gemmi.read_structure(str(prep_dir / "target_MT_9LLU.pdb"))[0]["C"], PEPTIDE_STATES["MT"], "self-test")
    print("REFERENCE SELF-TEST PASSED")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("refs")
    p.add_argument("--prep-dir", type=Path, default=ROOT / "prep")
    p.add_argument("--raw-dir", type=Path, default=ROOT / "raw")
    p.add_argument("--out-dir", type=Path, default=ROOT / "binder" / "prep")
    p.set_defaults(func=run_refs)
    p = sub.add_parser("af3-inputs")
    p.add_argument("--selected", type=Path, required=True)
    p.add_argument("--ref", type=Path, default=ROOT / "binder" / "prep" / "ref.json")
    p.add_argument("--states", default="MT,WT,AA")
    p.add_argument("--seeds", default="11,37,71")
    p.add_argument("--include-apo", action="store_true")
    p.add_argument("--tag-suffix", default="")
    p.add_argument("--out-dir", type=Path, required=True)
    p.set_defaults(func=af3_inputs)
    p = sub.add_parser("self-test")
    p.add_argument("--prep-dir", type=Path, default=ROOT / "binder" / "prep")
    p.set_defaults(func=self_test)
    args = ap.parse_args(argv)
    try:
        return args.func(args)
    except Exception as exc:
        print("ERROR: %s" % exc, file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
