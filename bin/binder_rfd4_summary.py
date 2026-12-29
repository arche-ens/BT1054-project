#!/usr/bin/env python
"""Parse RFD4-Proteina binder designs, triage them, cluster and select AF3 screens.

Run with the PyMOL/Gemmi Python from the project root:
  "$PYMPL_PY" bin/binder_rfd4_summary.py --runs-dir binder/rfd4/runs \
      --ref binder/prep/ref.json --out binder/analysis/rfd4_designs.tsv \
      --selected-out binder/analysis/rfd4_selected.tsv --max-screen 40
"""
import argparse
import csv
import json
import math
import re
import sys
from pathlib import Path

import gemmi
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
AA = "ACDEFGHIKLMNPQRSTVWY"
AA_SET = set(AA)
KD = {"I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
      "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
      "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9,
      "R": -4.5}
HOT_LABELS = {4: "P4", 5: "P5", 8: "P8"}
DESIGN_COLUMNS = ["candidate_id", "arm", "seed", "replicate", "cif", "binder_chain",
                  "binder_sequence", "binder_length", "target_preserved", "clash_count",
                  "clash_metric_frac_1p5A", "hotspot_P4_min_A", "hotspot_P5_min_A",
                  "hotspot_P8_min_A", "hotspot_P4_contact", "hotspot_P5_contact",
                  "hotspot_P8_contact", "gravy", "net_charge", "cys_count",
                  "n_glyc_motif", "low_complexity_flag", "cluster_id",
                  "selected_for_af3", "relaxed_filter", "rejection_reason"]
SELECTED_COLUMNS = ["candidate_id", "binder_sequence", "arm", "seed", "replicate", "cif",
                    "binder_chain", "binder_length", "cluster_id", "relaxed_filter",
                    "hotspot_P4_contact", "hotspot_P5_contact", "hotspot_P8_contact",
                    "hotspot_P4_min_A", "hotspot_P5_min_A", "hotspot_P8_min_A"]


class DesignRejected(ValueError):
    pass


def res_letter(res):
    info = gemmi.find_tabulated_residue(res.name)
    letter = (info.one_letter_code or "").upper()
    return letter if letter in AA_SET else None


def polymer_residues(chain):
    return [r for r in chain if res_letter(r) is not None]


def chain_sequence(chain):
    res = polymer_residues(chain)
    return "".join(res_letter(r) for r in res)


def has_chain_break(chain):
    res = polymer_residues(chain)
    if not res:
        return True
    nums = [r.seqid.num for r in res]
    if nums != list(range(nums[0], nums[0] + len(nums))):
        return True
    # If full backbones are present, flag large C-alpha discontinuities.
    has_full = all(any(a.name == "CA" for a in r) and any(a.name == "N" for a in r)
                   and any(a.name == "C" for a in r) for r in res)
    if has_full:
        for a, b in zip(res, res[1:]):
            ca = next((x for x in a if x.name == "CA"), None)
            cb = next((x for x in b if x.name == "CA"), None)
            if ca is not None and cb is not None and ca.pos.dist(cb.pos) > 4.8:
                return True
    return False


def load_chains(structure):
    model = structure[0]
    out = {}
    for ch in model:
        if polymer_residues(ch):
            out[ch.name] = ch
    return out


def validate_design(cif_path, ref):
    st = gemmi.read_structure(str(cif_path))
    chains = load_chains(st)
    for name in ("A", "B", "C"):
        if name not in chains:
            raise DesignRejected("missing target chain %s" % name)
        seq = chain_sequence(chains[name])
        expected = ref.get(name)
        if seq != expected:
            raise DesignRejected("target chain %s sequence mismatch" % name)
    others = [name for name in chains if name not in ("A", "B", "C")]
    if len(others) != 1:
        raise DesignRejected("expected exactly one binder chain, found %s" % ",".join(others))
    binder_name = others[0]
    binder_seq = chain_sequence(chains[binder_name])
    if not binder_seq or any(a not in AA_SET for a in binder_seq):
        raise DesignRejected("non-canonical binder sequence")
    if not (55 <= len(binder_seq) <= 90):
        raise DesignRejected("binder length %d outside 55-90" % len(binder_seq))
    if has_chain_break(chains[binder_name]):
        raise DesignRejected("binder chain break")
    return st, chains, binder_name, binder_seq


def heavy_atom_records(chains):
    coords, keys = [], []
    for cname, ch in chains.items():
        for r in polymer_residues(ch):
            for a in r:
                if a.element.name == "H":
                    continue
                coords.append((a.pos.x, a.pos.y, a.pos.z))
                keys.append((cname, r.seqid.num, a.name))
    return np.asarray(coords, dtype=float), keys


def count_clashes(chains, cutoff=1.5):
    coords, keys = heavy_atom_records(chains)
    if len(coords) == 0:
        return 0
    cell = cutoff
    grid = {}
    inv = 1.0 / cell
    for idx, xyz in enumerate(coords):
        c = (math.floor(xyz[0] * inv), math.floor(xyz[1] * inv), math.floor(xyz[2] * inv))
        grid.setdefault(c, []).append(idx)
    count = 0
    cut2 = cutoff * cutoff
    for idx, xyz in enumerate(coords):
        c = (math.floor(xyz[0] * inv), math.floor(xyz[1] * inv), math.floor(xyz[2] * inv))
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for j in grid.get((c[0] + dx, c[1] + dy, c[2] + dz), ()):
                        if j <= idx:
                            continue
                        if (keys[idx][0] == keys[j][0]
                                and abs(keys[idx][1] - keys[j][1]) <= 1):
                            continue
                        d = coords[idx] - coords[j]
                        if float(d @ d) < cut2:
                            count += 1
    return count


def hotspot_distances(chains, binder_name, hotspots):
    binder_coords = []
    for r in polymer_residues(chains[binder_name]):
        for a in r:
            if a.element.name != "H":
                binder_coords.append((a.pos.x, a.pos.y, a.pos.z))
    bcoords = np.asarray(binder_coords, dtype=float)
    dists = {}
    peptide = chains.get("C")
    for num, label in HOT_LABELS.items():
        descriptor = hotspots.get("C:%d %s" % (num, "ASP" if num == 4 else "GLU"))
        if not descriptor:
            dists[label] = None
            continue
        res = None
        if peptide is not None:
            for r in polymer_residues(peptide):
                if r.seqid.num == num:
                    res = r
                    break
        if res is None or res.name != descriptor.get("resname", res.name):
            dists[label] = None
            continue
        atoms = [a for a in res if a.name in descriptor.get("atoms", []) and a.element.name != "H"]
        if not atoms or len(bcoords) == 0:
            dists[label] = None
            continue
        acoords = np.asarray([(a.pos.x, a.pos.y, a.pos.z) for a in atoms], dtype=float)
        diff = acoords[:, None, :] - bcoords[None, :, :]
        dists[label] = float(np.sqrt(np.min(np.sum(diff * diff, axis=2))))
    return dists


def sequence_properties(seq):
    gravy = float(np.mean([KD[a] for a in seq]))
    charge = sum(1.0 if a in "KR" else -1.0 if a in "DE" else 0.1 if a == "H" else 0.0 for a in seq)
    cys_count = seq.count("C")
    n_glyc = bool(re.search(r"N[^P][ST]", seq))
    max_run = 1
    run = 1
    for i in range(1, len(seq)):
        run = run + 1 if seq[i] == seq[i - 1] else 1
        max_run = max(max_run, run)
    counts = {a: seq.count(a) for a in set(seq)}
    entropy = -sum((c / len(seq)) * math.log2(c / len(seq)) for c in counts.values())
    low_complexity = bool(max_run > 8 or entropy < 2.0)
    return {"gravy": round(gravy, 4), "net_charge": round(charge, 3),
            "cys_count": cys_count, "n_glyc_motif": n_glyc,
            "low_complexity_flag": low_complexity}


def candidate_info(cif_path, runs_dir):
    parts = Path(cif_path).resolve().parts
    run_name = ""
    for part in reversed(parts):
        if re.search(r"_seed\d+$", part):
            run_name = part
            break
    if not run_name:
        for p in Path(cif_path).resolve().parents:
            if p.parent == Path(runs_dir).resolve() or str(p).startswith(str(Path(runs_dir).resolve())):
                if p != Path(runs_dir).resolve():
                    run_name = p.name
                    break
    if "21gj" in run_name and "armA" in run_name:
        arm = "C"
    elif "armB" in run_name:
        arm = "B"
    elif "armA" in run_name:
        arm = "A"
    else:
        arm = "X"
    m = re.search(r"seed(\d+)", run_name)
    seed = int(m.group(1)) if m else 0
    m = re.search(r"_(\d+)_generated\.cif$", Path(cif_path).name)
    replicate = int(m.group(1)) if m else 0
    return arm, seed, replicate, "%s_s%d_r%02d" % (arm, seed, replicate)


def metrics_row_for(cif_path, runs_dir):
    p = Path(cif_path).resolve()
    run_dir = None
    for parent in p.parents:
        if (parent / "inference_metrics" / "per_example_metrics.csv").exists():
            run_dir = parent
            break
    if run_dir is None:
        return {}
    csv_path = run_dir / "inference_metrics" / "per_example_metrics.csv"
    try:
        with csv_path.open() as fh:
            for row in csv.DictReader(fh):
                dp = row.get("designed_structure_path", "")
                if dp and Path(dp).resolve() == p:
                    return row
    except Exception:
        return {}
    return {}


def nw_identity(a, b):
    if a == b:
        return 1.0
    n, m = len(a), len(b)
    dp = [[0.0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        dp[i][0] = dp[i - 1][0] - 2.0
    for j in range(1, m + 1):
        dp[0][j] = dp[0][j - 1] - 2.0
    for i in range(1, n + 1):
        ai = a[i - 1]
        row, prev = dp[i], dp[i - 1]
        for j in range(1, m + 1):
            s = prev[j - 1] + (2.0 if ai == b[j - 1] else -1.0)
            u = prev[j] - 2.0
            v = row[j - 1] - 2.0
            row[j] = s if s >= u and s >= v else (u if u >= v else v)
    # traceback
    i, j, matches, alen = n, m, 0, 0
    while i > 0 and j > 0:
        s = 2.0 if a[i - 1] == b[j - 1] else -1.0
        if abs(dp[i][j] - (dp[i - 1][j - 1] + s)) < 1e-9:
            if a[i - 1] == b[j - 1]:
                matches += 1
            alen += 1
            i -= 1
            j -= 1
        elif abs(dp[i][j] - (dp[i - 1][j] - 2.0)) < 1e-9:
            alen += 1
            i -= 1
        else:
            alen += 1
            j -= 1
    while i > 0 or j > 0:
        alen += 1
        if i > 0:
            i -= 1
        else:
            j -= 1
    return matches / max(alen, 1)


def similar(a, b, cutoff=0.70):
    if a == b:
        return True
    if abs(len(a) - len(b)) > 0.35 * max(len(a), len(b)):
        return False
    ka = {a[i:i + 3] for i in range(max(1, len(a) - 2))}
    kb = {b[i:i + 3] for i in range(max(1, len(b) - 2))}
    if not ka or not kb:
        return False
    if len(ka & kb) / len(ka | kb) < 0.10:
        return False
    return nw_identity(a, b) >= cutoff


def cluster_sequences(seqs, cutoff=0.70):
    reps, mapping = [], {}
    for seq in sorted(set(seqs)):
        assigned = None
        for idx, rep in enumerate(reps):
            if similar(seq, rep, cutoff):
                assigned = idx
                break
        if assigned is None:
            assigned = len(reps)
            reps.append(seq)
        mapping[seq] = "c%d" % assigned
    return mapping


def priority(row):
    dvals = [row[k] for k in ("hotspot_P4_min_A", "hotspot_P5_min_A") if isinstance(row[k], float)]
    maxd = max(dvals) if dvals else 999.0
    prop_ok = sum([
        row["gravy"] <= 0.1,
        -10 <= row["net_charge"] <= 10,
        row["cys_count"] <= 1,
        not row["n_glyc_motif"],
        not row["low_complexity_flag"],
    ])
    return (0 if (row["hotspot_P4_contact"] and row["hotspot_P5_contact"]) else 1,
            maxd, int(row["clash_count"]), -prop_ok, row["candidate_id"])


def fmt(v):
    if v is None:
        return "NA"
    if isinstance(v, bool):
        return str(v)
    if isinstance(v, float):
        return "%.3f" % v
    return str(v)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runs-dir", type=Path, required=True)
    ap.add_argument("--ref", type=Path, default=ROOT / "binder" / "prep" / "ref.json")
    ap.add_argument("--hotspots", type=Path, default=None)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--selected-out", type=Path, required=True)
    ap.add_argument("--max-screen", type=int, default=40)
    args = ap.parse_args(argv)
    ref = json.loads(args.ref.read_text())
    if args.hotspots and args.hotspots.exists():
        hotspots = json.loads(args.hotspots.read_text())
    elif "hotspots" in ref:
        hotspots = ref["hotspots"]
    else:
        hot_path = args.ref.parent / "hotspots.json"
        hotspots = json.loads(hot_path.read_text()) if hot_path.exists() else {}
    runs_dir = args.runs_dir
    cifs = sorted(runs_dir.rglob("*_generated.cif"))
    if not cifs:
        print("ERROR: no *_generated.cif under %s" % runs_dir, file=sys.stderr)
        return 1
    rows = []
    for cif in cifs:
        arm, seed, rep, cid = candidate_info(cif, runs_dir)
        base = {"candidate_id": cid, "arm": arm, "seed": seed, "replicate": rep,
                "cif": str(cif), "binder_chain": "", "binder_sequence": "",
                "binder_length": "", "target_preserved": False, "clash_count": "",
                "clash_metric_frac_1p5A": "NA", "hotspot_P4_min_A": "NA",
                "hotspot_P5_min_A": "NA", "hotspot_P8_min_A": "NA",
                "hotspot_P4_contact": False, "hotspot_P5_contact": False,
                "hotspot_P8_contact": False, "gravy": "NA", "net_charge": "NA",
                "cys_count": "NA", "n_glyc_motif": "NA", "low_complexity_flag": "NA",
                "cluster_id": "", "selected_for_af3": False, "relaxed_filter": False,
                "rejection_reason": ""}
        try:
            st, chains, bname, bseq = validate_design(cif, ref)
        except Exception as exc:
            base["rejection_reason"] = str(exc)
            rows.append(base)
            continue
        try:
            dists = hotspot_distances(chains, bname, hotspots)
            clashes = count_clashes(chains)
            mrow = metrics_row_for(cif, runs_dir)
            mfrac = "NA"
            if "clash_metrics.frac_atoms_clashing_1p5A" in mrow:
                raw = mrow["clash_metrics.frac_atoms_clashing_1p5A"]
                try:
                    mfrac = float(raw)
                except Exception:
                    mfrac = "NA"
            props = sequence_properties(bseq)
            base.update({
                "binder_chain": bname, "binder_sequence": bseq, "binder_length": len(bseq),
                "target_preserved": True, "clash_count": clashes,
                "clash_metric_frac_1p5A": mfrac,
                "hotspot_P4_min_A": dists.get("P4"), "hotspot_P5_min_A": dists.get("P5"),
                "hotspot_P8_min_A": dists.get("P8"),
                "hotspot_P4_contact": bool(dists.get("P4") is not None and dists["P4"] <= 4.5),
                "hotspot_P5_contact": bool(dists.get("P5") is not None and dists["P5"] <= 4.5),
                "hotspot_P8_contact": bool(dists.get("P8") is not None and dists["P8"] <= 4.5),
                "gravy": props["gravy"], "net_charge": props["net_charge"],
                "cys_count": props["cys_count"], "n_glyc_motif": props["n_glyc_motif"],
                "low_complexity_flag": props["low_complexity_flag"],
            })
        except Exception as exc:
            base["rejection_reason"] = "metric_error: %s" % exc
        rows.append(base)

    # Cluster all valid sequences.
    valid_seqs = [r["binder_sequence"] for r in rows
                  if r["target_preserved"] and r["binder_sequence"]]
    clmap = cluster_sequences(valid_seqs)
    for r in rows:
        if r["binder_sequence"]:
            r["cluster_id"] = clmap.get(r["binder_sequence"], "")

    def basic_ok(r):
        return (r["target_preserved"] and r["binder_sequence"] and 55 <= int(r["binder_length"]) <= 90
                and int(r["clash_count"]) == 0)

    valid = [r for r in rows if basic_ok(r)]
    strict = [r for r in valid if r["hotspot_P4_contact"] and r["hotspot_P5_contact"]]
    if len(strict) >= 20:
        pool = strict
        relaxed = False
    else:
        pool = [r for r in valid if r["hotspot_P4_contact"] or r["hotspot_P5_contact"]]
        relaxed = True
    # Deduplicate identical sequences, keeping the best-priority row.
    by_seq = {}
    for r in sorted(pool, key=priority):
        if r["binder_sequence"] not in by_seq:
            by_seq[r["binder_sequence"]] = r
    pool = list(by_seq.values())
    quotas = {"A": 24, "B": 12, "C": 4}
    selected = []
    cluster_counts = {}
    arm_counts = {"A": 0, "B": 0, "C": 0}
    for arm in ("A", "B", "C"):
        arm_pool = sorted([r for r in pool if r["arm"] == arm], key=priority)
        for r in arm_pool:
            if len(selected) >= args.max_screen:
                break
            if arm_counts[arm] >= quotas[arm]:
                break
            cl = r["cluster_id"]
            if cluster_counts.get(cl, 0) >= 2:
                continue
            r["selected_for_af3"] = True
            r["relaxed_filter"] = relaxed
            cluster_counts[cl] = cluster_counts.get(cl, 0) + 1
            arm_counts[arm] += 1
            selected.append(r)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=DESIGN_COLUMNS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            out = dict(r)
            for k in ("hotspot_P4_min_A", "hotspot_P5_min_A", "hotspot_P8_min_A", "gravy", "net_charge", "clash_metric_frac_1p5A"):
                out[k] = fmt(out[k]) if out[k] != "NA" else "NA"
            w.writerow(out)
    args.selected_out.parent.mkdir(parents=True, exist_ok=True)
    with args.selected_out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=SELECTED_COLUMNS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in selected:
            out = dict(r)
            for k in ("hotspot_P4_min_A", "hotspot_P5_min_A", "hotspot_P8_min_A"):
                out[k] = fmt(out[k]) if out[k] != "NA" else "NA"
            w.writerow(out)
    print("designs=%d valid=%d strict_hotspot=%d pool=%d relaxed=%s selected=%d arms=%s" %
          (len(rows), len(valid), len(strict), len(pool), relaxed, len(selected), arm_counts))
    return 0


if __name__ == "__main__":
    sys.exit(main())
