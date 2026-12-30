#!/usr/bin/env python
"""Rank validated minibinders, assign tiers, and write the final panel/FASTA.

Run with the PyMOL/Python environment from the project root:
  "$PYMPL_PY" bin/binder_rank.py --rfd4 binder/analysis/rfd4_designs.tsv \
      --af3 binder/analysis/af3_qc/qc_summary.tsv \
      --contrast binder/analysis/af3_qc/mt_wt_contrast.tsv \
      --cofold binder/analysis/af3_qc/af3_cofold_scores.tsv \
      --rosetta binder/analysis/rosetta_scores.tsv \
      --out binder/analysis/final_ranking.tsv --panel binder/final/panel.tsv \
      --fasta binder/final/panel.fasta --panel-size 12
"""
import argparse
import csv
import math
import sys
from pathlib import Path

AA_SET = set("ACDEFGHIKLMNPQRSTVWY")


def truthy(v):
    if isinstance(v, bool):
        return v
    return str(v).strip().lower() in ("true", "1", "yes", "y", "t")


def flt(v):
    try:
        x = float(v)
        return x if math.isfinite(x) else None
    except Exception:
        return None


def clip01(x):
    return max(0.0, min(1.0, float(x)))


def read_tsv(path):
    if path is None or not Path(path).exists():
        return []
    with Path(path).open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def keyed(rows, key="candidate_id"):
    return {r.get(key, ""): r for r in rows if r.get(key)}


def evaluate_candidate(rfd4, mt, wt, aa, contrast, cofold, rosetta,
                       contact_min_frac=2.0 / 3.0, rescue=False, min_ipae_max=1.5):
    mt = mt or {}
    wt = wt or {}
    aa = aa or {}
    contrast = contrast or {}
    cofold = cofold or {}
    rosetta = rosetta or {}
    rfd4 = rfd4 or {}
    reasons = []
    extra_missing = []
    # Hard structural / developability gates
    if not truthy(rfd4.get("target_preserved")):
        reasons.append("target not preserved")
    seq = rfd4.get("binder_sequence", "") or ""
    if seq and any(a not in AA_SET for a in seq):
        reasons.append("non-canonical binder sequence")
    try:
        blen = int(float(rfd4.get("binder_length", len(seq))))
    except Exception:
        blen = len(seq)
    if not (55 <= blen <= 90):
        reasons.append("binder length outside 55-90")
    clash = flt(rfd4.get("clash_count"))
    if clash is None or clash > 0:
        reasons.append("RFD4 clash_count>0 or missing")
    gravy = flt(rfd4.get("gravy"))
    charge = flt(rfd4.get("net_charge"))
    cys = flt(rfd4.get("cys_count"))
    n_glyc = truthy(rfd4.get("n_glyc_motif"))
    low_complex = truthy(rfd4.get("low_complexity_flag"))
    dev_gates = [
        gravy is not None and gravy <= 0.1,
        charge is not None and -10.0 <= charge <= 10.0,
        cys is not None and cys <= 1.0,
        not n_glyc,
        not low_complex,
    ]
    dev_score = 100.0 * sum(dev_gates) / len(dev_gates)
    if not all(dev_gates):
        reasons.append("developability gate failed")
    # MT validation criteria
    mt_plddt = flt(mt.get("binder_plddt_median"))
    mt_iptm = flt(mt.get("iptm_median"))
    mt_ipae = flt(mt.get("min_ipae_binder_to_target_median"))
    mt_rmsd = flt(mt.get("binder_rmsd_to_design_median"))
    mt_p4 = flt(mt.get("contact_P4_frac"))
    mt_p5 = flt(mt.get("contact_P5_frac"))
    mt_clash_seeds = flt(mt.get("n_clash_seeds"))
    mt_ok = True
    if mt_plddt is None or mt_plddt < 80.0:
        mt_ok = False; reasons.append("MT binder pLDDT<80 or missing")
    if mt_iptm is None or mt_iptm < 0.80:
        mt_ok = False; reasons.append("MT ipTM<0.80 or missing")
    if mt_ipae is None:
        mt_ok = False; reasons.append("MT min_ipae missing")
    elif rescue:
        if mt_ipae > 1.5:
            extra_missing.append("AF3 min_ipae>1.5 (template-rescue PAE scale)")
    elif mt_ipae > float(min_ipae_max):
        mt_ok = False
        reasons.append("MT min_ipae>%g or missing" % float(min_ipae_max))
    elif mt_ipae > 1.5:
        extra_missing.append("AF3 min_ipae=%.2f>1.5 (native AF3 PAE scale; configured gate %.1f A)" % (mt_ipae, float(min_ipae_max)))
    if mt_rmsd is None or mt_rmsd > 2.5:
        mt_ok = False; reasons.append("MT binder_rmsd>2.5 or missing")
    if mt_p4 is None or mt_p4 < contact_min_frac - 1e-9:
        mt_ok = False; reasons.append("MT P4 contact fraction below threshold")
    if mt_p5 is None or mt_p5 < contact_min_frac - 1e-9:
        mt_ok = False; reasons.append("MT P5 contact fraction below threshold")
    if mt_clash_seeds is not None and mt_clash_seeds > 1:
        mt_ok = False; reasons.append("more than one clash-flagged MT seed")
    # WT/AA high-confidence retention with P4 contact -> reject
    def high_retention(s):
        iptm = flt(s.get("iptm_median"))
        intf = flt(s.get("interface_plddt_median"))
        p4 = flt(s.get("contact_P4_frac"))
        conf = (iptm is not None and iptm >= 0.80) and (intf is None or intf >= 75.0)
        return bool(conf and p4 is not None and p4 >= 0.66)
    if high_retention(wt):
        reasons.append("WT high-confidence retention with P4 contact")
    if high_retention(aa):
        reasons.append("AA high-confidence retention with P4 contact")
    # AF3-CIS gate
    af3_cis = flt(cofold.get("AF3-CIS_MT"))
    cis_ok = af3_cis is not None and af3_cis >= 70.0
    if not cis_ok:
        reasons.append("AF3-CIS_MT<70 or missing")
    # specificity / delta-delta-G evidence
    af3_spec = flt(cofold.get("AF3-Specificity"))
    if af3_spec is None:
        af3_spec = flt(contrast.get("af3_specificity_score"))
    ddg = flt(rosetta.get("ddG_WT_minus_MT"))
    wt_p4_lost = truthy(contrast.get("wt_P4_contact_lost"))
    aa_p4_lost = truthy(contrast.get("aa_P4_lost"))
    aa_p5_lost = truthy(contrast.get("aa_P5_lost"))
    aa_loss = flt(contrast.get("comp_AA_loss"))
    if aa_loss is None:
        aa_loss = flt(contrast.get("AA_loss"))
    spec_gate = af3_spec is not None and af3_spec >= 60.0
    ddg_gate = ddg is not None and ddg >= 2.0
    aa_ok = aa_p4_lost and aa_p5_lost and (aa_loss is not None and aa_loss >= 0.5)
    missing = list(extra_missing)
    if not spec_gate:
        missing.append("AF3-Specificity<60" if af3_spec is not None else "AF3-Specificity missing")
    if not wt_p4_lost:
        missing.append("WT P4 contact not lost")
    if not aa_ok:
        missing.append("AA P4/P5 contact loss/AA-loss condition not met")
    if not ddg_gate:
        missing.append("ddG_WT_minus_MT<2 REU" if ddg is not None else "ddG missing")
    if str(rosetta.get("status", "ok")).lower() != "ok":
        missing.append("PyRosetta status: %s" % rosetta.get("status"))
    rosetta_spec = 100.0 * clip01(ddg / 4.0) if ddg is not None else 0.0
    cis_val = af3_cis if af3_cis is not None else 0.0
    spec_val = af3_spec if af3_spec is not None else 0.0
    score = 0.40 * cis_val + 0.30 * spec_val + 0.15 * rosetta_spec + 0.15 * dev_score
    hard_ok = not reasons
    if hard_ok and cis_ok:
        if spec_gate and wt_p4_lost and aa_ok and ddg_gate:
            tier = "A"
        else:
            tier = "B"
    else:
        tier = "Rejected"
    reason = "; ".join(reasons) if reasons else ""
    if tier == "B" and not reason:
        reason = "Tier B: " + "; ".join(missing)
    return {
        "tier": tier,
        "score": score,
        "reason": reason,
        "missing_evidence": "; ".join(missing),
        "af3_cis_mt": af3_cis,
        "af3_specificity": af3_spec,
        "rosetta_specificity": rosetta_spec,
        "developability": dev_score,
        "ddg_wt_minus_mt": ddg,
        "wt_p4_contact_lost": wt_p4_lost,
        "aa_p4_lost": aa_p4_lost,
        "aa_p5_lost": aa_p5_lost,
    }


def select_panel(rows, panel_size=12, min_arm_a=6):
    eligible = [r for r in rows if r.get("tier") in ("A", "B")]
    def sort_key(r):
        return (0 if r.get("tier") == "A" else 1, -(flt(r.get("score")) or 0.0),
                str(r.get("candidate_id", "")))
    eligible.sort(key=sort_key)
    selected = []
    cluster_counts = {}
    seen_seq = set()
    for r in eligible:
        if len(selected) >= panel_size:
            break
        cl = r.get("cluster_id") or r.get("candidate_id")
        seq = r.get("binder_sequence", "")
        if cluster_counts.get(cl, 0) >= 2:
            continue
        if seq and seq in seen_seq:
            continue
        selected.append(r)
        cluster_counts[cl] = cluster_counts.get(cl, 0) + 1
        if seq:
            seen_seq.add(seq)
    # Arm balance: try to bring in at least min_arm_a Arm A candidates when available.
    def count_a(sel):
        return sum(1 for x in sel if str(x.get("arm", "")).upper() == "A")
    if count_a(selected) < min_arm_a:
        extra_a = [r for r in eligible if str(r.get("arm", "")).upper() == "A"
                   and r.get("candidate_id") not in {x.get("candidate_id") for x in selected}]
        for r in extra_a:
            if count_a(selected) >= min_arm_a:
                break
            cl = r.get("cluster_id") or r.get("candidate_id")
            seq = r.get("binder_sequence", "")
            if len(selected) < panel_size:
                if cluster_counts.get(cl, 0) < 2 and not (seq and seq in seen_seq):
                    selected.append(r)
                    cluster_counts[cl] = cluster_counts.get(cl, 0) + 1
                    if seq:
                        seen_seq.add(seq)
            else:
                # swap out the lowest-priority selected non-A candidate
                candidates = [x for x in selected if str(x.get("arm", "")).upper() != "A"]
                if not candidates:
                    break
                candidates.sort(key=sort_key, reverse=True)
                for victim in candidates:
                    vcl = victim.get("cluster_id") or victim.get("candidate_id")
                    vseq = victim.get("binder_sequence", "")
                    if cluster_counts.get(cl, 0) + (1 if cl != vcl else 0) >= 2 and cl != vcl:
                        continue
                    if seq and seq in seen_seq and seq != vseq:
                        continue
                    selected.remove(victim)
                    cluster_counts[vcl] = cluster_counts.get(vcl, 0) - 1
                    if vseq:
                        seen_seq.discard(vseq)
                    selected.append(r)
                    cluster_counts[cl] = cluster_counts.get(cl, 0) + 1
                    if seq:
                        seen_seq.add(seq)
                    break
    selected.sort(key=sort_key)
    return selected


def fmt(v):
    if v is None:
        return "NA"
    if isinstance(v, bool):
        return str(v)
    if isinstance(v, float):
        return "NA" if not math.isfinite(v) else "%.4f" % v
    return str(v)


RANK_COLUMNS = ["candidate_id", "arm", "tier", "score", "AF3-CIS_MT", "AF3-Specificity",
                "ddG_WT_minus_MT", "developability", "rosetta_specificity",
                "mt_binder_plddt_median", "mt_iptm_median", "mt_min_ipae_median",
                "mt_binder_rmsd_median", "mt_contact_P4_frac", "mt_contact_P5_frac",
                "wt_P4_contact_lost", "aa_P4_lost", "aa_P5_lost", "cluster_id",
                "reason", "missing_evidence", "confirmation_status", "downgrade_reason",
                "binder_sequence", "binder_length"]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--rfd4", type=Path, required=True)
    ap.add_argument("--af3", type=Path, required=True)
    ap.add_argument("--contrast", type=Path, required=True)
    ap.add_argument("--cofold", type=Path, required=True)
    ap.add_argument("--rosetta", type=Path, required=True)
    ap.add_argument("--confirm-af3", type=Path, default=None)
    ap.add_argument("--confirm-contrast", type=Path, default=None)
    ap.add_argument("--confirm-cofold", type=Path, default=None)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--panel", type=Path, required=True)
    ap.add_argument("--fasta", type=Path, required=True)
    ap.add_argument("--panel-size", type=int, default=12)
    ap.add_argument("--shortfall-out", type=Path, default=None)
    ap.add_argument("--rescue", action="store_true",
                    help="waive AF3 min_ipae gate for target-templated rescue PAE scale")
    ap.add_argument("--min-ipae-max", type=float, default=1.5,
                    help="MT min_ipae gate in Angstrom (native LocalFold AF3 PAE calibration)")
    args = ap.parse_args(argv)
    rfd4_rows = read_tsv(args.rfd4)
    af3_rows = read_tsv(args.af3)
    contrast_rows = read_tsv(args.contrast)
    cofold_rows = read_tsv(args.cofold)
    rosetta_rows = read_tsv(args.rosetta)
    # index summaries by candidate/state
    def summary_index(rows):
        d = {}
        for r in rows:
            cid, st = r.get("candidate_id", ""), r.get("state", "")
            if cid and st:
                d[(cid, st)] = r
        return d
    screen_sum = summary_index(af3_rows)
    screen_contrast = keyed(contrast_rows)
    screen_cofold = keyed(cofold_rows)
    screen_rosetta = keyed(rosetta_rows)
    confirm_sum = summary_index(read_tsv(args.confirm_af3)) if args.confirm_af3 else {}
    confirm_contrast = keyed(read_tsv(args.confirm_contrast)) if args.confirm_contrast else {}
    confirm_cofold = keyed(read_tsv(args.confirm_cofold)) if args.confirm_cofold else {}
    ranked = []
    for rr in rfd4_rows:
        cid = rr.get("candidate_id", "")
        use_confirm = bool(confirm_sum) and ((cid, "MT") in confirm_sum)
        if use_confirm:
            mt = confirm_sum.get((cid, "MT")); wt = confirm_sum.get((cid, "WT")); aa = confirm_sum.get((cid, "AA"))
            contrast = confirm_contrast.get(cid, {})
            cofold = confirm_cofold.get(cid, {})
            contact_frac = 3.0 / 5.0
        else:
            mt = screen_sum.get((cid, "MT")); wt = screen_sum.get((cid, "WT")); aa = screen_sum.get((cid, "AA"))
            contrast = screen_contrast.get(cid, {})
            cofold = screen_cofold.get(cid, {})
            contact_frac = 2.0 / 3.0
        rosetta = screen_rosetta.get(cid, {})
        ev = evaluate_candidate(rr, mt, wt, aa, contrast, cofold, rosetta,
                                contact_min_frac=contact_frac, rescue=args.rescue,
                                min_ipae_max=args.min_ipae_max)
        screen_ev = evaluate_candidate(rr, screen_sum.get((cid, "MT")), screen_sum.get((cid, "WT")),
                                       screen_sum.get((cid, "AA")), screen_contrast.get(cid, {}),
                                       screen_cofold.get(cid, {}), screen_rosetta.get(cid, {}),
                                       contact_min_frac=2.0 / 3.0, rescue=args.rescue,
                                       min_ipae_max=args.min_ipae_max)
        if use_confirm:
            if ev["tier"] == screen_ev["tier"]:
                conf_status = "confirmed_5seed" if ev["tier"] == "A" else "confirmation_%s" % ev["tier"]
            elif ev["tier"] == "Rejected" and screen_ev["tier"] in ("A", "B"):
                conf_status = "removed_after_confirmation"
            elif screen_ev["tier"] == "A" and ev["tier"] == "B":
                conf_status = "downgraded_to_B"
            else:
                conf_status = "updated_by_confirmation"
            downgrade = "" if ev["tier"] == screen_ev["tier"] else "screen=%s confirm=%s" % (screen_ev["tier"], ev["tier"])
        else:
            conf_status = "screen_only"
            downgrade = ""
        row = {
            "candidate_id": cid,
            "arm": rr.get("arm", ""),
            "tier": ev["tier"],
            "score": ev["score"],
            "AF3-CIS_MT": ev["af3_cis_mt"],
            "AF3-Specificity": ev["af3_specificity"],
            "ddG_WT_minus_MT": ev["ddg_wt_minus_mt"],
            "developability": ev["developability"],
            "rosetta_specificity": ev["rosetta_specificity"],
            "mt_binder_plddt_median": flt((mt or {}).get("binder_plddt_median")),
            "mt_iptm_median": flt((mt or {}).get("iptm_median")),
            "mt_min_ipae_median": flt((mt or {}).get("min_ipae_binder_to_target_median")),
            "mt_binder_rmsd_median": flt((mt or {}).get("binder_rmsd_to_design_median")),
            "mt_contact_P4_frac": flt((mt or {}).get("contact_P4_frac")),
            "mt_contact_P5_frac": flt((mt or {}).get("contact_P5_frac")),
            "wt_P4_contact_lost": ev["wt_p4_contact_lost"],
            "aa_P4_lost": ev["aa_p4_lost"],
            "aa_P5_lost": ev["aa_p5_lost"],
            "cluster_id": rr.get("cluster_id", ""),
            "reason": ev["reason"],
            "missing_evidence": ev["missing_evidence"],
            "confirmation_status": conf_status,
            "downgrade_reason": downgrade,
            "binder_sequence": rr.get("binder_sequence", ""),
            "binder_length": rr.get("binder_length", ""),
        }
        ranked.append(row)
    ranked.sort(key=lambda r: ({"A": 0, "B": 1, "Rejected": 2}.get(r["tier"], 3),
                               -(flt(r["score"]) or 0.0), r["candidate_id"]))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=RANK_COLUMNS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in ranked:
            w.writerow({k: fmt(r.get(k)) for k in RANK_COLUMNS})
    panel = select_panel(ranked, panel_size=args.panel_size)
    args.panel.parent.mkdir(parents=True, exist_ok=True)
    with args.panel.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=RANK_COLUMNS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in panel:
            w.writerow({k: fmt(r.get(k)) for k in RANK_COLUMNS})
    args.fasta.parent.mkdir(parents=True, exist_ok=True)
    with args.fasta.open("w") as fh:
        for r in panel:
            fh.write(">%s|%s|%s|%s\n%s\n" % (r["candidate_id"], r["arm"], r["tier"],
                                             r["cluster_id"], r["binder_sequence"]))
    if len(panel) < args.panel_size:
        shortfall = args.shortfall_out or (args.panel.parent / "panel_shortfall.txt")
        shortfall.write_text("Panel shortfall: selected %d of requested %d candidates; %d Tier A/B eligible.\n" %
                             (len(panel), args.panel_size,
                              sum(1 for r in ranked if r["tier"] in ("A", "B"))))
    print("ranked=%d tierA=%d tierB=%d rejected=%d panel=%d" %
          (len(ranked), sum(1 for r in ranked if r["tier"] == "A"),
           sum(1 for r in ranked if r["tier"] == "B"),
           sum(1 for r in ranked if r["tier"] == "Rejected"), len(panel)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
