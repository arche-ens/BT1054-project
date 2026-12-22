#!/usr/bin/env python
"""Summarize PyRosetta score.tsv files into paired deltas and QC tables.

Run with the PyRosetta environment Python from the project root:
  "$PYROSETTA_PY" bin/score_qc.py --panel panels/final.txt \
      --baseline-panel panels/parent.txt --out analysis/score_qc
"""
import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read_panel(path):
    rows = []
    for line in Path(path).read_text().splitlines():
        if not line.strip():
            continue
        tag, change = line.split()
        rows.append((tag, change))
    return rows


def load_scores(panel_path, scores_dir):
    stem = Path(panel_path).stem
    files = []
    for p in sorted(Path(scores_dir).glob(f"{stem}_*.tsv")):
        try:
            seed = int(p.stem.rsplit("_", 1)[1])
        except ValueError:
            continue
        files.append((seed, p))
    if not files:
        raise SystemExit(f"no score files found: {Path(scores_dir) / (stem + '_*.tsv')}")
    rows = []
    for seed, path in files:
        with path.open(newline="") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                row["seed"] = int(row["seed"])
                row["dG_separated"] = float(row["dG_separated"])
                row["dSASA"] = float(row["dSASA"])
                rows.append(row)
    return rows


def index_rows(rows):
    data = defaultdict(dict)
    for r in rows:
        key = (r["id"], r["start"], r["ligand"], r["seed"])
        if key in data[(r["start"], r["ligand"])]:
            raise SystemExit(f"duplicate score row: {key}")
        data[(r["start"], r["ligand"])][key] = r["dG_separated"]
    return data


def baseline_bands(rows):
    """90th percentile of pairwise absolute parent differences per start/peptide."""
    vals = defaultdict(list)
    for r in rows:
        if r["id"] == "parent" and r["ligand"] in ("MT", "WT"):
            vals[(r["start"], r["ligand"])].append(r["dG_separated"])
    bands = {}
    records = []
    for key in sorted(vals):
        v = vals[key]
        diffs = [abs(v[i] - v[j]) for i in range(len(v)) for j in range(i + 1, len(v))]
        band = float(np.percentile(diffs, 90)) if diffs else float("nan")
        bands[key] = band
        records.append(
            {
                "start": key[0],
                "ligand": key[1],
                "n_parent_values": len(v),
                "median_dG": f"{np.median(v):.4f}",
                "q25_dG": f"{np.percentile(v, 25):.4f}",
                "q75_dG": f"{np.percentile(v, 75):.4f}",
                "band_90pct_pairwise_absdiff": f"{band:.4f}",
            }
        )
    return bands, records


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--panel", type=Path, required=True)
    ap.add_argument("--baseline-panel", type=Path, default=None)
    ap.add_argument("--scores-dir", type=Path, default=Path("scores"))
    ap.add_argument("--out", type=Path, default=Path("analysis/score_qc"))
    args = ap.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    panel = read_panel(args.panel)
    change_of = dict(panel)
    rows = load_scores(args.panel, args.scores_dir)

    if args.baseline_panel:
        base_rows = load_scores(args.baseline_panel, args.scores_dir)
    else:
        base_rows = rows
    bands, band_records = baseline_bands(base_rows)
    with (args.out / "baseline_bands.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(band_records[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(band_records)

    keyed = index_rows(rows)
    # pivots[(tag,start)][seed] = {'MT': dG, 'WT': dG}
    piv = defaultdict(lambda: defaultdict(dict))
    controls = defaultdict(list)
    for (start, ligand), table in keyed.items():
        for (tag, st, lig, seed), dg in table.items():
            if lig in ("MT", "WT"):
                piv[(tag, st)][seed][lig] = dg
            else:
                controls[(tag, st, lig)].append(dg)

    paired = []
    starts = ["B", "U"]
    for tag, change in panel:
        for start in starts:
            for seed in sorted(piv[(tag, start)]):
                vals = piv[(tag, start)][seed]
                p = piv[("parent", start)].get(seed, {})
                if not all(k in vals for k in ("MT", "WT")):
                    continue
                dM = vals["MT"] - p["MT"] if "MT" in p else float("nan")
                dW = vals["WT"] - p["WT"] if "WT" in p else float("nan")
                dS = dW - dM
                paired.append(
                    {
                        "tag": tag,
                        "change": change,
                        "seed": seed,
                        "start": start,
                        "dG_MT": f"{vals['MT']:.6f}",
                        "dG_WT": f"{vals['WT']:.6f}",
                        "parent_MT": f"{p.get('MT', float('nan')):.6f}",
                        "parent_WT": f"{p.get('WT', float('nan')):.6f}",
                        "dM": f"{dM:.6f}",
                        "dW": f"{dW:.6f}",
                        "dS": f"{dS:.6f}",
                    }
                )
    with (args.out / "paired.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(paired[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(paired)

    by_start = []
    for tag, change in panel:
        role = "parent" if tag == "parent" else "candidate"
        for start in starts:
            subset = [r for r in paired if r["tag"] == tag and r["start"] == start]
            if not subset:
                continue
            dm = np.array([float(r["dM"]) for r in subset])
            dw = np.array([float(r["dW"]) for r in subset])
            ds = np.array([float(r["dS"]) for r in subset])
            band_mt = bands.get((start, "MT"), float("nan"))
            band_wt = bands.get((start, "WT"), float("nan"))
            n = len(subset)
            n_neg_mt = int(np.sum(dm < 0))
            n_neg_wt = int(np.sum(dw < 0))
            mt_below = bool(np.median(dm) < -band_mt) if math.isfinite(band_mt) else False
            mt_pass = bool(mt_below and (n_neg_mt / n) >= 0.8)
            sel_pass = bool(np.median(ds) >= 0)
            wt_risk = bool(
                (np.median(dw) < -band_wt) and ((n_neg_wt / n) >= 0.8)
                if math.isfinite(band_wt) else False
            )
            if role == "parent":
                mt_below = mt_pass = sel_pass = wt_risk = None
            by_start.append(
                {
                    "tag": tag,
                    "change": change,
                    "role": role,
                    "start": start,
                    "n_seeds": n,
                    "dM_median": f"{np.median(dm):.4f}",
                    "dM_q25": f"{np.percentile(dm, 25):.4f}",
                    "dM_q75": f"{np.percentile(dm, 75):.4f}",
                    "dM_min": f"{dm.min():.4f}",
                    "dM_max": f"{dm.max():.4f}",
                    "n_dM_neg": n_neg_mt,
                    "band_MT": f"{band_mt:.4f}",
                    "dM_below_neg_band": "" if mt_below is None else str(mt_below),
                    "dW_median": f"{np.median(dw):.4f}",
                    "n_dW_neg": n_neg_wt,
                    "band_WT": f"{band_wt:.4f}",
                    "wt_risk": "" if wt_risk is None else str(wt_risk),
                    "dS_median": f"{np.median(ds):.4f}",
                    "dS_q25": f"{np.percentile(ds, 25):.4f}",
                    "dS_q75": f"{np.percentile(ds, 75):.4f}",
                    "mt_pass": "" if mt_pass is None else str(mt_pass),
                    "sel_pass": "" if sel_pass is None else str(sel_pass),
                }
            )
    with (args.out / "summary_by_start.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(by_start[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(by_start)

    by_tag = []
    for tag, change in panel:
        role = "parent" if tag == "parent" else "candidate"
        rows_t = [r for r in by_start if r["tag"] == tag]
        if not rows_t:
            continue
        rec = {"tag": tag, "change": change, "role": role}
        for start in starts:
            r = next((x for x in rows_t if x["start"] == start), None)
            if r is None:
                continue
            rec[f"n_seeds_{start}"] = r["n_seeds"]
            rec[f"dM_median_{start}"] = r["dM_median"]
            rec[f"dS_median_{start}"] = r["dS_median"]
            rec[f"dW_median_{start}"] = r["dW_median"]
            rec[f"mt_pass_{start}"] = r["mt_pass"]
            rec[f"sel_pass_{start}"] = r["sel_pass"]
            rec[f"wt_risk_{start}"] = r["wt_risk"]
        if role == "parent":
            rec["overall_pass"] = ""
        else:
            required = [
                rec.get(f"{col}_{start}", "")
                for start in starts for col in ("mt_pass", "sel_pass")
            ]
            flags = [v == "True" for v in required]
            risk = any(rec.get(f"wt_risk_{s}") == "True" for s in starts)
            rec["overall_pass"] = str(all(flags) and not risk)
        by_tag.append(rec)
    fieldnames = []
    for r in by_tag:
        for k in r:
            if k not in fieldnames:
                fieldnames.append(k)
    with (args.out / "summary_by_tag.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(by_tag)

    if controls:
        ctrl_rows = []
        for (tag, start, ligand), vals in sorted(controls.items()):
            ctrl_rows.append(
                {
                    "tag": tag,
                    "start": start,
                    "ligand": ligand,
                    "n": len(vals),
                    "dG_median": f"{np.median(vals):.4f}",
                    "dG_q25": f"{np.percentile(vals, 25):.4f}",
                    "dG_q75": f"{np.percentile(vals, 75):.4f}",
                }
            )
        with (args.out / "controls_summary.tsv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(ctrl_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(ctrl_rows)

    # ---- plot paired deltas ----
    tags = [t for t, _ in panel]
    fig, axes = plt.subplots(2, 2, figsize=(max(8, 0.7 * len(tags) + 3), 8), sharex=True)
    for col, start in enumerate(starts):
        for row, (metric, label) in enumerate((("dM", "ΔM (MT)"), ("dS", "ΔS (WT-MT)"))):
            ax = axes[row, col]
            positions = np.arange(len(tags))
            for x, tag in enumerate(tags):
                vals = [
                    float(r[metric])
                    for r in paired
                    if r["tag"] == tag and r["start"] == start and math.isfinite(float(r[metric]))
                ]
                if not vals:
                    continue
                jitter = np.linspace(-0.12, 0.12, len(vals)) if len(vals) > 1 else [0.0]
                ax.scatter(np.full(len(vals), x) + jitter, vals, s=18, alpha=0.65, color="#2b6cb0")
                ax.plot([x - 0.25, x + 0.25], [np.median(vals)] * 2, color="black", lw=1.5)
            ax.axhline(0, color="black", lw=0.8, ls="--")
            if metric == "dM" and start in starts:
                b = bands.get((start, "MT"), float("nan"))
                if math.isfinite(b):
                    ax.axhline(-b, color="#c53030", lw=0.9, ls=":")
                    ax.text(len(tags) - 0.5, -b, " -band", color="#c53030", va="bottom", ha="right", fontsize=8)
            ax.set_xticks(positions)
            ax.set_xticklabels(tags, rotation=45, ha="right")
            ax.set_title(f"{start} group: {label}")
            ax.set_ylabel("REU")
            ax.grid(axis="y", alpha=0.2)
    fig.tight_layout()
    fig.savefig(args.out / "deltas.png", dpi=300)
    plt.close(fig)

    print(f"wrote: {args.out}/baseline_bands.tsv")
    print(f"wrote: {args.out}/paired.tsv")
    print(f"wrote: {args.out}/summary_by_start.tsv")
    print(f"wrote: {args.out}/summary_by_tag.tsv")
    print(f"wrote: {args.out}/deltas.png")
    if controls:
        print(f"wrote: {args.out}/controls_summary.tsv")


if __name__ == "__main__":
    main()
