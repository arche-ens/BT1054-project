#!/usr/bin/env python
"""AF3 QC: per-chain pLDDT, PAE heatmap, contact/PAE metrics and summary tables.

Run with the PyRosetta Python (matplotlib available) from the project root:
  "$PYROSETTA_PY" bin/af3_qc.py af3/out --out analysis/af3_qc

For an isolated tag directory:
  "$PYROSETTA_PY" bin/af3_qc.py af3/out/parent_MT --out analysis/af3_qc
"""
import argparse
import csv
import json
import math
import shlex
from collections import defaultdict
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


AF_COLORS = {
    "very_high": "#0053D6",
    "high": "#65CBF3",
    "low": "#FFDB13",
    "very_low": "#FF7D45",
}
CHAINS = "ABCDE"


def pick(row, names, default=""):
    for n in names:
        if n in row:
            return row[n]
    return default


def parse_af3_model(path):
    """Header-aware mmCIF ATOM loop parser (works without Gemmi)."""
    lines = Path(path).read_text().splitlines()
    i = 0
    fields = None
    rows = []
    while i < len(lines):
        line = lines[i].strip()
        if line == "loop_":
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
                            rows.append(dict(zip(fields, vals[: len(fields)])))
                    i += 1
                break
        i += 1
    if not fields:
        raise ValueError(f"no _atom_site loop in {path}")

    residues = {}
    for r in rows:
        if r.get("group_PDB") != "ATOM":
            continue
        chain = pick(r, ["auth_asym_id", "label_asym_id"])
        if chain in ("", "?", "."):
            chain = pick(r, ["label_asym_id"])
        resnum = pick(r, ["label_seq_id", "auth_seq_id"])
        try:
            resnum = int(resnum)
        except ValueError:
            continue
        atom = pick(r, ["label_atom_id", "auth_atom_id"])
        element = pick(r, ["type_symbol"])
        name = pick(r, ["label_comp_id", "auth_comp_id"])
        try:
            xyz = (float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"]))
        except Exception:
            continue
        try:
            b = float(r.get("B_iso_or_equiv", "nan"))
        except ValueError:
            b = float("nan")
        key = (chain, resnum)
        if key not in residues:
            residues[key] = {"name": name, "atoms": [], "ca_plddt": None}
        residues[key]["atoms"].append((atom, element, np.array(xyz)))
        if atom == "CA":
            residues[key]["ca_plddt"] = b
    return residues


def atom_array(residues, keys):
    pts = []
    for key in keys:
        for atom, element, xyz in residues.get(key, {}).get("atoms", []):
            if element.upper() != "H":
                pts.append(xyz)
    return np.array(pts) if pts else np.empty((0, 3))


def min_contact_distance(residues, key_a, key_b, cutoff=4.0):
    a = atom_array(residues, [key_a])
    b = atom_array(residues, [key_b])
    if len(a) == 0 or len(b) == 0:
        return float("inf")
    d2 = np.sum((a[:, None, :] - b[None, :, :]) ** 2, axis=2)
    return float(np.sqrt(d2.min()))


def chain_stats(residues, chain):
    vals = [
        v["ca_plddt"] for (c, _), v in residues.items()
        if c == chain and v["ca_plddt"] is not None and not math.isnan(v["ca_plddt"])
    ]
    return vals


def region_stats(residues, chain, start, end):
    vals = [
        v["ca_plddt"] for (c, r), v in residues.items()
        if c == chain and start <= r <= end and v["ca_plddt"] is not None
        and not math.isnan(v["ca_plddt"])
    ]
    return vals


def safe_median(vals):
    arr = np.array([v for v in vals if v is not None and math.isfinite(float(v))], dtype=float)
    return float(np.median(arr)) if len(arr) else float("nan")


def fmt(v):
    if v is None:
        return "NA"
    if isinstance(v, float):
        return "NA" if math.isnan(v) else f"{v:.3f}"
    return str(v)


def read_summary(path):
    if not path.exists():
        return {}
    return json.loads(path.read_text())


def chain_pair_value(summary, i, j):
    mat = summary.get("chain_pair_iptm")
    try:
        if mat and len(mat) > max(i, j) and mat[i][j] is not None:
            return float(mat[i][j])
    except Exception:
        pass
    return float("nan")


def load_tokens(conf):
    chains = conf.get("token_chain_ids", [])
    res = conf.get("token_res_ids", [])
    out = []
    for c, r in zip(chains, res):
        try:
            r = int(r)
        except Exception:
            pass
        out.append((c, r))
    return out


def pae_median(pae, idx_a, idx_b):
    if not idx_a or not idx_b:
        return float("nan")
    block = np.array([[pae[i][j] for j in idx_b] for i in idx_a], dtype=float)
    return float(np.median(block))


def plot_plddt(residues, out_png, title, ref=None):
    present = [c for c in CHAINS if any(k[0] == c for k in residues)]
    if not present:
        present = sorted({k[0] for k in residues})
    fig, axes = plt.subplots(
        len(present), 1, figsize=(12, max(2.0, 1.6 * len(present))),
        sharex=False, squeeze=False,
    )
    axes = axes[:, 0]
    for ax, chain in zip(axes, present):
        pairs = sorted(
            (r, v["ca_plddt"]) for (c, r), v in residues.items()
            if c == chain and v["ca_plddt"] is not None
        )
        if not pairs:
            ax.set_title(f"chain {chain}: no CA pLDDT")
            continue
        xs = np.array([p[0] for p in pairs])
        ys = np.array([p[1] for p in pairs])
        colors = [
            AF_COLORS["very_high"] if y > 90 else
            AF_COLORS["high"] if y > 70 else
            AF_COLORS["low"] if y > 50 else AF_COLORS["very_low"]
            for y in ys
        ]
        ax.plot(xs, ys, color="0.4", lw=0.8, zorder=1)
        ax.scatter(xs, ys, c=colors, s=14, zorder=2)
        for level in (50, 70, 90):
            ax.axhline(level, color="0.75", lw=0.6, ls="--", zorder=0)
        if chain == "C":
            for p in (4, 5, 8):
                if p in xs:
                    ax.axvline(p, color="#c53030", lw=0.9, ls=":", zorder=0)
                    ax.text(p, 4, f"P{p}", color="#c53030", ha="center", fontsize=7)
        elif chain in ("D", "E"):
            key_sites = {"D": (32, 95), "E": (56, 99)}[chain]
            for p in key_sites:
                if p in xs:
                    ax.axvline(p, color="#2b6cb0", lw=0.8, ls=":", zorder=0)
                    ax.text(p, 4, f"{chain}:{p}", color="#2b6cb0", ha="center", fontsize=7)
        mean = float(np.nanmean(ys))
        mn = float(np.nanmin(ys))
        ax.set_ylim(0, 105)
        ax.set_ylabel("pLDDT")
        ax.set_title(f"chain {chain}  mean={mean:.1f}  min={mn:.1f}", loc="left", fontsize=9)
        ax.grid(axis="y", alpha=0.2)
    axes[-1].set_xlabel("residue number (work numbering; C is P1-P9)")
    fig.suptitle(title, fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    Path(out_png).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def plot_pae(conf, out_png, title):
    pae = np.array(conf.get("pae", []), dtype=float)
    tokens = load_tokens(conf)
    if pae.size == 0 or pae.shape[0] != pae.shape[1]:
        return
    fig, ax = plt.subplots(figsize=(7, 6))
    im = ax.imshow(pae, origin="lower", cmap="viridis_r", vmin=0, vmax=max(31.75, float(np.nanmax(pae))))
    # chain boundaries / labels
    boundaries = [0]
    labels = []
    i = 0
    while i < len(tokens):
        c = tokens[i][0]
        j = i
        while j + 1 < len(tokens) and tokens[j + 1][0] == c:
            j += 1
        labels.append((c, (i + j) / 2.0))
        boundaries.append(j + 1)
        i = j + 1
    for b in boundaries[1:-1]:
        ax.axhline(b - 0.5, color="white", lw=0.7, alpha=0.7)
        ax.axvline(b - 0.5, color="white", lw=0.7, alpha=0.7)
    ax.set_xticks([x for _, x in labels])
    ax.set_xticklabels([c for c, _ in labels])
    ax.set_yticks([x for _, x in labels])
    ax.set_yticklabels([c for c, _ in labels])
    ax.set_xlabel("scored token")
    ax.set_ylabel("aligned token")
    ax.set_title(title, fontsize=10)
    fig.colorbar(im, ax=ax, label="PAE (Å)")
    fig.tight_layout()
    Path(out_png).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=250)
    plt.close(fig)


def find_models(root):
    root = Path(root)
    dirs = sorted(
        p for p in root.glob("**/seed-*_sample-*")
        if p.is_dir() and any(p.glob("*_model.cif"))
    )
    out = []
    for d in dirs:
        cif = sorted(d.glob("*_model.cif"))[0]
        conf = sorted(d.glob("*_confidences.json"))
        if not conf or conf[0].name.endswith("_summary_confidences.json"):
            conf = [p for p in d.glob("*_confidences.json") if not p.name.endswith("_summary_confidences.json")]
        summary = sorted(d.glob("*_summary_confidences.json"))
        # tag is the directory above seed-...
        tag = d.parent.name if d.parent != root else root.name
        out.append((tag, d, cif, conf[0] if conf else None, summary[0] if summary else None))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("af3_out", type=Path, help="af3/out or a single tag directory")
    ap.add_argument("--out", type=Path, default=Path("analysis/af3_qc"))
    ap.add_argument("--ref", type=Path, default=Path("prep/ref.json"))
    args = ap.parse_args()

    ref = json.loads(args.ref.read_text()) if args.ref.exists() else {}
    alpha_cdr3 = ref.get("D", "")
    beta_cdr3 = ref.get("E", "")
    a_start = alpha_cdr3.find("CAEISTSGTYKYIF") + 1 if "CAEISTSGTYKYIF" in alpha_cdr3 else None
    a_end = a_start + len("CAEISTSGTYKYIF") - 1 if a_start else None
    b_start = beta_cdr3.find("CASSLGGTGGIYNEQFF") + 1 if "CASSLGGTGGIYNEQFF" in beta_cdr3 else None
    b_end = b_start + len("CASSLGGTGGIYNEQFF") - 1 if b_start else None

    models = find_models(args.af3_out)
    if not models:
        raise SystemExit(f"no seed-*_sample-* model directories under {args.af3_out}")

    rows = []
    for tag, mdir, cif, conf_path, summary_path in models:
        name = mdir.name
        m = __import__("re").search(r"seed-(\d+)_sample-(\d+)", name)
        seed = int(m.group(1)) if m else ""
        sample = int(m.group(2)) if m else ""
        residues = parse_af3_model(cif)
        conf = json.loads(conf_path.read_text()) if conf_path and conf_path.exists() else {}
        summary = read_summary(summary_path) if summary_path else {}
        pae = np.array(conf.get("pae", []), dtype=float)
        tokens = load_tokens(conf)
        idx = {(c, r): i for i, (c, r) in enumerate(tokens)}

        rec = {
            "tag": tag,
            "seed": seed,
            "sample": sample,
            "model": str(cif),
        }
        all_ca = [v["ca_plddt"] for v in residues.values() if v["ca_plddt"] is not None]
        rec["mean_plddt"] = safe_median(all_ca)

        for c in CHAINS:
            vals = chain_stats(residues, c)
            rec[f"chain_{c}_n"] = len(vals)
            rec[f"chain_{c}_plddt_median"] = safe_median(vals)
            rec[f"chain_{c}_plddt_min"] = float(np.min(vals)) if vals else float("nan")
        for p in (4, 5, 8):
            v = residues.get(("C", p), {}).get("ca_plddt")
            rec[f"C_P{p}_plddt"] = float("nan") if v is None else float(v)
        rec["D_cdr3_plddt_median"] = safe_median(
            region_stats(residues, "D", a_start, a_end) if a_start else []
        )
        rec["E_cdr3_plddt_median"] = safe_median(
            region_stats(residues, "E", b_start, b_end) if b_start else []
        )
        key_plddt = []
        for c, p in (("D", 32), ("D", 95), ("E", 56), ("E", 99)):
            v = residues.get((c, p), {}).get("ca_plddt")
            if v is not None:
                key_plddt.append(float(v))
        rec["key_site_plddt_median"] = safe_median(key_plddt)

        # Contact analysis: heavy-atom minimum distance < 4.0 A.
        contact_rows = []
        contact_cdr = []
        for c in ("D", "E"):
            for (cc, rnum), rv in sorted(residues.items()):
                if cc != c:
                    continue
                d = {}
                for p in (4, 5, 8):
                    d[p] = min_contact_distance(residues, (c, rnum), ("C", p))
                if min(d.values()) <= 4.0:
                    contact_cdr.append((c, rnum))
                    contact_rows.append(
                        {
                            "chain": c,
                            "resnum": rnum,
                            "resname": rv["name"],
                            "min_dist_P4": fmt(d[4]),
                            "min_dist_P5": fmt(d[5]),
                            "min_dist_P8": fmt(d[8]),
                        }
                    )
        contact_cdr = sorted(set(contact_cdr))
        rec["n_tcr_residues_contact_P458_4A"] = len(contact_cdr)
        rec["contact_cdr"] = ";".join(f"{c}:{r}" for c, r in contact_cdr)

        # PAE summaries: P4/P5 vs all D/E and vs contacting TCR residues.
        c45 = [idx[(c, r)] for c, r in (("C", 4), ("C", 5)) if (c, r) in idx]
        de = [idx[(c, r)] for c, r in tokens if c in ("D", "E") and (c, r) in idx]
        cdr_idx = [idx[k] for k in contact_cdr if k in idx]
        rec["pae_C45_to_DE_median"] = pae_median(pae, c45, de)
        rec["pae_DE_to_C45_median"] = pae_median(pae, de, c45)
        rec["pae_C45_to_contactCDR_median"] = pae_median(pae, c45, cdr_idx)
        rec["pae_contactCDR_to_C45_median"] = pae_median(pae, cdr_idx, c45)

        for k in ("iptm", "ptm", "ranking_score", "has_clash", "fraction_disordered"):
            v = summary.get(k)
            rec[k] = float(v) if isinstance(v, (int, float)) and v is not None else float("nan")
        rec["iptm_CD"] = chain_pair_value(summary, 2, 3)  # A=0,B=1,C=2,D=3,E=4
        rec["iptm_CE"] = chain_pair_value(summary, 2, 4)
        rec["iptm_DE"] = chain_pair_value(summary, 3, 4)

        qdir = args.out / tag / f"seed-{seed}_sample-{sample}"
        qdir.mkdir(parents=True, exist_ok=True)
        if contact_rows:
            with (qdir / "contacts.tsv").open("w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(contact_rows[0].keys()), delimiter="\t")
                w.writeheader()
                w.writerows(contact_rows)
        plot_plddt(
            residues, qdir / "plddt.png",
            f"{tag} seed-{seed} sample-{sample}  mean pLDDT={fmt(rec['mean_plddt'])}",
        )
        plot_pae(
            conf, qdir / "pae.png",
            f"{tag} seed-{seed} sample-{sample}  PAE",
        )
        rows.append(rec)

    args.out.mkdir(parents=True, exist_ok=True)
    # main table: put most informative columns first
    front = [
        "tag", "seed", "sample", "mean_plddt",
        "chain_A_plddt_median", "chain_B_plddt_median",
        "chain_C_plddt_median", "chain_D_plddt_median", "chain_E_plddt_median",
        "chain_C_plddt_min", "C_P4_plddt", "C_P5_plddt", "C_P8_plddt",
        "D_cdr3_plddt_median", "E_cdr3_plddt_median", "key_site_plddt_median",
        "n_tcr_residues_contact_P458_4A", "contact_cdr",
        "pae_C45_to_DE_median", "pae_DE_to_C45_median",
        "pae_C45_to_contactCDR_median", "pae_contactCDR_to_C45_median",
        "iptm", "ptm", "ranking_score", "has_clash", "fraction_disordered",
        "iptm_CD", "iptm_CE", "iptm_DE", "model",
    ]
    cols = [c for c in front if any(c in r for r in rows)]
    cols += [c for c in rows[0] if c not in cols]
    with (args.out / "qc_models.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({k: (fmt(r[k]) if isinstance(r.get(k), float) else r.get(k, "")) for k in cols})

    # per-seed and per-tag summaries (numeric medians)
    numeric_cols = [
        c for c in cols
        if c not in ("tag", "seed", "sample", "model", "contact_cdr")
        and any(isinstance(r.get(c), (int, float)) for r in rows)
    ]
    def write_group(group_col, out_path):
        groups = defaultdict(list)
        for r in rows:
            groups[tuple(r[c] for c in group_col)].append(r)
        out_rows = []
        for gkey, rs in sorted(groups.items(), key=lambda kv: str(kv[0])):
            rec = dict(zip(group_col, gkey))
            rec["n_models"] = len(rs)
            for c in numeric_cols:
                vals = [float(r[c]) for r in rs if isinstance(r.get(c), (int, float)) and math.isfinite(float(r[c]))]
                rec[f"{c}_median"] = fmt(safe_median(vals))
            # representative seed metrics
            for c in ("iptm", "ptm", "ranking_score"):
                vals = [float(r[c]) for r in rs if math.isfinite(float(r.get(c, float("nan"))))]
                if vals:
                    rec[c] = fmt(float(np.median(vals)))
            out_rows.append(rec)
        fields = []
        for r in out_rows:
            for k in r:
                if k not in fields:
                    fields.append(k)
        with (Path(out_path)).open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
            w.writeheader()
            w.writerows(out_rows)
        return out_rows

    write_group(["tag", "seed"], args.out / "qc_by_seed.tsv")
    write_group(["tag"], args.out / "qc_summary.tsv")
    print(f"models: {len(rows)}")
    print(f"wrote: {args.out}/qc_models.tsv")
    print(f"wrote: {args.out}/qc_by_seed.tsv")
    print(f"wrote: {args.out}/qc_summary.tsv")
    print(f"wrote figures under: {args.out}/<tag>/seed-<seed>_sample-<sample>/")


if __name__ == "__main__":
    main()
