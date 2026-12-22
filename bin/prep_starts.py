#!/usr/bin/env python
"""Build cleaned, work-numbered 9LLU/21GJ/21EX starting structures.

Run with the PyMOL/Gemmi Python from the project root:
  "$PYMPL_PY" bin/prep_starts.py
"""
import argparse
import csv
import json
from pathlib import Path

import gemmi
import numpy as np


AA = "ACDEFGHIKLMNPQRSTVWY"


def clean_structure(path):
    st = gemmi.read_structure(str(path))
    assert len(st) >= 1, f"no model in {path}"
    st.remove_ligands_and_waters()
    st.remove_hydrogens()
    st.remove_alternative_conformations()
    return st


def residue_letter(res):
    info = gemmi.find_tabulated_residue(res.name)
    letter = (info.one_letter_code or "").upper()
    assert letter in AA, f"non-standard residue {res.name} in {res.seqid}"
    return letter


def polymer_residues(st, chain_name):
    chains = [ch for ch in st[0] if ch.name == chain_name]
    assert len(chains) == 1, f"expected one chain {chain_name}, found {len(chains)}"
    ch = chains[0]
    residues = [r for r in ch if r.entity_type == gemmi.EntityType.Polymer]
    if not residues:
        residues = [
            r for r in ch
            if gemmi.find_tabulated_residue(r.name).one_letter_code in AA
        ]
    assert residues, f"no polymer residues in chain {chain_name}"
    assert all(r.seqid.icode in (" ", "\0") for r in residues), (
        f"insertion codes present in chain {chain_name}; inspect raw/{chain_name} before proceeding"
    )
    return ch, residues


def map_sequence(residues, ref_seq, label):
    seq = "".join(residue_letter(r) for r in residues)
    assert seq, f"empty sequence for {label}"
    assert ref_seq.count(seq) == 1, (
        f"{label} sequence is missing or not unique in reference; "
        f"len={len(seq)}, ref_len={len(ref_seq)}"
    )
    start = ref_seq.index(seq)  # zero-based start in the work sequence
    return seq, start


def renumber_and_record(residues, start, source, raw_chain, work_chain):
    rows = []
    for j, r in enumerate(residues):
        raw_auth = r.seqid.num
        raw_label = int(r.label_seq) if r.label_seq is not None else ""
        ins = r.seqid.icode.strip()
        work_num = start + j + 1
        rows.append(
            {
                "source": source,
                "raw_chain": raw_chain,
                "auth_seq_id": raw_auth,
                "ins_code": ins,
                "label_seq_id": raw_label,
                "work_chain": work_chain,
                "work_num": work_num,
                "resname": r.name,
            }
        )
        r.seqid.num = work_num
        r.seqid.icode = " "
    return rows


def make_structure(chain_map, order, template):
    out = gemmi.Structure()
    out.cell = template.cell
    out.spacegroup_hm = template.spacegroup_hm
    model = gemmi.Model("1")
    for name in order:
        model.add_chain(chain_map[name].clone())
    out.add_model(model)
    return out


def kabsch(mobile, target):
    """Return R, t rotating mobile onto target (N x 3 coordinates)."""
    mc = mobile.mean(axis=0)
    tc = target.mean(axis=0)
    H = (mobile - mc).T @ (target - tc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    t = tc - R @ mc
    return R, t


def rmsd(a, b):
    return float(np.sqrt(np.mean(np.sum((a - b) ** 2, axis=1))))


def transform_chain_fractional(chain, cell, rotation, translation):
    """Apply a crystal-symmetry operation in fractional coordinates to a chain."""
    R = np.asarray(rotation, dtype=float)
    t = np.asarray(translation, dtype=float)
    for residue in chain:
        for atom in residue:
            f = cell.fractionalize(atom.pos)
            xyz = R @ np.array([f.x, f.y, f.z], dtype=float) + t
            atom.pos = cell.orthogonalize(gemmi.Fractional(*xyz))


def residue_contacts(chain_a, chain_b, cutoff=4.0):
    """Count unique heavy-atom residue pairs within cutoff (A)."""
    atoms_a = []
    for res in chain_a:
        pts = np.array(
            [[a.pos.x, a.pos.y, a.pos.z] for a in res if a.element.name != "H"]
        )
        if len(pts):
            atoms_a.append(((res.name, res.seqid.num), pts))
    atoms_b = []
    for res in chain_b:
        pts = np.array(
            [[a.pos.x, a.pos.y, a.pos.z] for a in res if a.element.name != "H"]
        )
        if len(pts):
            atoms_b.append(((res.name, res.seqid.num), pts))
    pairs = set()
    for key_a, pts_a in atoms_a:
        for key_b, pts_b in atoms_b:
            d2 = ((pts_a[:, None, :] - pts_b[None, :, :]) ** 2).sum(axis=2)
            if d2.min() <= cutoff * cutoff:
                pairs.add((key_a, key_b))
    return pairs


def get_atom(residue, name):
    for atom in residue:
        if atom.name == name:
            return atom
    raise AssertionError(f"missing atom {name} in {residue.name} {residue.seqid}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", type=Path, default=Path("raw"))
    ap.add_argument("--ref", type=Path, default=Path("prep/ref.json"))
    ap.add_argument("--outdir", type=Path, default=Path("prep"))
    ap.add_argument("--fit-start", type=int, default=2)
    ap.add_argument("--fit-end", type=int, default=181)
    args = ap.parse_args()

    ref = json.loads(args.ref.read_text())
    outdir = args.outdir
    outdir.mkdir(parents=True, exist_ok=True)

    # ---- 9LLU: assemble the biological complex by crystal symmetry first ----
    # The deposited asymmetric unit has A/B/C and D/E in different crystal copies.
    # Keep pMHC A/B/C in the deposited frame; move alpha (D) by (-x, y, -z) and
    # beta (E) by (-x-1/2, y-1/2, -z-1/2) in fractional coordinates so that the
    # paired TCR sits on the same pMHC copy.  These transforms are asserted by
    # the peptide-TCR contact checks below.
    st9 = clean_structure(args.raw / "9LLU.cif")
    R_alpha = np.diag([-1.0, 1.0, -1.0])
    transform_chain_fractional(st9[0]["D"], st9.cell, R_alpha, [0.0, 0.0, 0.0])
    transform_chain_fractional(st9[0]["E"], st9.cell, R_alpha, [-0.5, -0.5, -0.5])
    c_d_contacts = residue_contacts(st9[0]["C"], st9[0]["D"], 4.0)
    c_e_contacts = residue_contacts(st9[0]["C"], st9[0]["E"], 4.0)
    assert len(c_d_contacts) > 0 and len(c_e_contacts) > 0, (
        "9LLU crystal-symmetry assembly did not restore TCR-peptide contacts; "
        "check space-group/operator settings before continuing"
    )
    d_e_contacts = residue_contacts(st9[0]["D"], st9[0]["E"], 4.0)
    assert len(d_e_contacts) > 0, "9LLU TCR alpha/beta chains were not paired"
    print(
        "9LLU assembled biological complex: "
        f"C-D={len(c_d_contacts)} residue pairs, "
        f"C-E={len(c_e_contacts)} residue pairs, "
        f"D-E={len(d_e_contacts)} residue pairs (<4.0 A)"
    )

    base = {}
    map_rows = []
    for chain_name in "ABCDE":
        ch, residues = polymer_residues(st9, chain_name)
        seq, start = map_sequence(residues, ref[chain_name], f"9LLU:{chain_name}")
        map_rows.extend(
            renumber_and_record(residues, start, "9LLU", chain_name, chain_name)
        )
        base[chain_name] = ch
        print(
            f"9LLU chain {chain_name}: {len(residues)} residues -> "
            f"work {start + 1}..{start + len(residues)}; starts {seq[:12]}"
        )

    B = make_structure(base, "ABCDE", st9)
    B.write_pdb(str(outdir / "B.pdb"))
    assembly_rows = [
        {
            "source": "9LLU",
            "chain": "A",
            "fractional_operation": "x,y,z",
            "note": "pMHC heavy chain reference frame",
        },
        {
            "source": "9LLU",
            "chain": "B",
            "fractional_operation": "x,y,z",
            "note": "beta2m reference frame",
        },
        {
            "source": "9LLU",
            "chain": "C",
            "fractional_operation": "x,y,z",
            "note": "MT peptide reference frame",
        },
        {
            "source": "9LLU",
            "chain": "D",
            "fractional_operation": "-x,y,-z",
            "note": "TCR alpha; crystal symmetry applied",
        },
        {
            "source": "9LLU",
            "chain": "E",
            "fractional_operation": "-x-1/2,y-1/2,-z-1/2",
            "note": "TCR beta; crystal symmetry applied",
        },
    ]

    # ---- 21GJ/21EX: fit HLA heavy-chain platform, move only the full peptide ----
    alignment_rows = []
    for code, tag, expected_pep in (
        ("21GJ", "U_D", "VVPDEPPEV"),
        ("21EX", "U_Y", "VVPYEPPEV"),
    ):
        stm = clean_structure(args.raw / f"{code}.cif")

        # Heavy-chain A: map its resolved residues to work numbering.
        _, res_a = polymer_residues(stm, "A")
        seq_a, start_a = map_sequence(res_a, ref["A"], f"{code}:A")
        map_rows_for_code = []
        for j, r in enumerate(res_a):
            map_rows_for_code.append(
                {
                    "source": code,
                    "raw_chain": "A",
                    "auth_seq_id": r.seqid.num,
                    "ins_code": r.seqid.icode.strip(),
                    "label_seq_id": int(r.label_seq) if r.label_seq is not None else "",
                    "work_chain": "A",
                    "work_num": start_a + j + 1,
                    "resname": r.name,
                }
            )

        # Base A coordinates indexed by work number (from 9LLU).
        base_a = {}
        for r in base["A"]:
            base_a[int(r.seqid.num)] = r

        mobile_a = {}
        for j, r in enumerate(res_a):
            work_num = start_a + j + 1
            mobile_a[work_num] = r

        fit_positions = [
            i for i in range(args.fit_start, args.fit_end + 1)
            if i in base_a and i in mobile_a
        ]
        assert len(fit_positions) >= 100, (
            f"too few common HLA A C-alpha positions for {code}: {len(fit_positions)}"
        )
        target_xyz = np.array(
            [[get_atom(base_a[i], "CA").pos.x,
              get_atom(base_a[i], "CA").pos.y,
              get_atom(base_a[i], "CA").pos.z] for i in fit_positions]
        )
        mobile_xyz = np.array(
            [[get_atom(mobile_a[i], "CA").pos.x,
              get_atom(mobile_a[i], "CA").pos.y,
              get_atom(mobile_a[i], "CA").pos.z] for i in fit_positions]
        )
        R, t = kabsch(mobile_xyz, target_xyz)
        rmsd_before = rmsd(mobile_xyz, target_xyz)
        fitted_xyz = (R @ mobile_xyz.T).T + t
        rmsd_after = rmsd(fitted_xyz, target_xyz)

        # Peptide C: full 9-mer, renumber 1..9, apply the same rigid transformation.
        ch_c, res_c = polymer_residues(stm, "C")
        pep_seq = "".join(residue_letter(r) for r in res_c)
        assert pep_seq == expected_pep, (code, pep_seq, expected_pep)
        assert len(res_c) == 9
        for j, r in enumerate(res_c):
            map_rows_for_code.append(
                {
                    "source": code,
                    "raw_chain": "C",
                    "auth_seq_id": r.seqid.num,
                    "ins_code": r.seqid.icode.strip(),
                    "label_seq_id": int(r.label_seq) if r.label_seq is not None else "",
                    "work_chain": "C",
                    "work_num": j + 1,
                    "resname": r.name,
                }
            )
            r.seqid.num = j + 1
            r.seqid.icode = " "
            for atom in r:
                p = np.array([atom.pos.x, atom.pos.y, atom.pos.z])
                q = R @ p + t
                atom.pos = gemmi.Position(float(q[0]), float(q[1]), float(q[2]))

        map_rows.extend(map_rows_for_code)
        chains = {k: base[k] for k in "ABDE"}
        chains["C"] = ch_c
        U = make_structure(chains, "ABCDE", st9)
        U.write_pdb(str(outdir / f"{tag}.pdb"))
        alignment_rows.append(
            {
                "structure": tag,
                "source": code,
                "fit_chain": "A",
                "fit_start": args.fit_start,
                "fit_end": args.fit_end,
                "n_ca": len(fit_positions),
                "rmsd_before_A": f"{rmsd_before:.4f}",
                "rmsd_after_A": f"{rmsd_after:.4f}",
                "peptide_sequence": pep_seq,
            }
        )
        print(
            f"{code} -> {tag}: fit A work {args.fit_start}-{args.fit_end}, "
            f"n_CA={len(fit_positions)}, RMSD {rmsd_before:.3f} -> {rmsd_after:.3f} A; "
            f"peptide={pep_seq}"
        )

    # ---- provenance tables ----
    with (outdir / "residue_map.tsv").open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "source", "raw_chain", "auth_seq_id", "ins_code",
                "label_seq_id", "work_chain", "work_num", "resname",
            ],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(map_rows)

    with (outdir / "alignment.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(alignment_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(alignment_rows)

    with (outdir / "assembly.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(assembly_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(assembly_rows)

    print(f"wrote {outdir/'B.pdb'}, {outdir/'U_D.pdb'}, {outdir/'U_Y.pdb'}")
    print(
        f"wrote {outdir/'residue_map.tsv'}, {outdir/'alignment.tsv'}, "
        f"{outdir/'assembly.tsv'}"
    )


if __name__ == "__main__":
    main()
