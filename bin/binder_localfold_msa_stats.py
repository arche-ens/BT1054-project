#!/usr/bin/env python
"""Summarize and validate LocalFold MSA-search provenance (fold.a3m per tag)."""
import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path


def fmt(v):
    if isinstance(v, bool):
        return str(v)
    if v is None:
        return "NA"
    return str(v)


def parse_a3m(path):
    data = Path(path).read_bytes()
    text = data.decode("utf-8", errors="replace").splitlines()
    rows = [line for line in text if line.startswith(">")]
    query = ""
    for i, line in enumerate(text):
        if line.startswith(">"):
            for nxt in text[i + 1:]:
                if nxt and not nxt.startswith(">"):
                    query = nxt.strip()
                break
            break
    return {"a3m_rows": len(rows), "query": query, "query_length": len(query),
            "a3m_bytes": len(data), "a3m_sha256": hashlib.sha256(data).hexdigest()}


def check_a3m_against_job(json_path, stats):
    d = json.loads(Path(json_path).read_text())
    prots = [s["protein"] for s in d.get("sequences", []) if "protein" in s]
    expected = sum(len(p.get("sequence", "")) for p in prots)
    if len(stats.get("query", "")) != expected:
        return "query length %d != job protein length %d" % (len(stats.get("query", "")), expected)
    has_target = any(p.get("id") in ("A", "B", "C") for p in prots)
    if has_target and int(stats.get("a3m_rows", 0)) < 2:
        return "too few rows (%d) for target-containing complex" % int(stats.get("a3m_rows", 0))
    if not has_target and int(stats.get("a3m_rows", 0)) < 1:
        return "missing query row"
    return ""


def parse_tag(tag):
    for suffix, state, confirm in [("_MT_confirm", "MT", True), ("_WT_confirm", "WT", True),
                                   ("_AA_confirm", "AA", True), ("_apo_confirm", "apo", True),
                                   ("_MT", "MT", False), ("_WT", "WT", False),
                                   ("_AA", "AA", False), ("_apo", "apo", False)]:
        if tag.endswith(suffix):
            return tag[:-len(suffix)], state, confirm
    return None, None, None


def load_manifest(path):
    out = {}
    if not path or not Path(path).exists():
        return out
    with Path(path).open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("status") in ("ok", "failed", "skipped"):
                try:
                    wall = float(row.get("wall_seconds", 0) or 0)
                except Exception:
                    wall = None
                if row.get("status") == "skipped" and row.get("tag") in out:
                    continue
                out[row.get("tag")] = wall
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, required=True)
    ap.add_argument("--inputs", type=Path, nargs="+", required=True)
    ap.add_argument("--manifest", type=Path, default=None)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)
    json_dirs = [Path(p) for p in args.inputs]
    manifest = load_manifest(args.manifest)
    cols = ["tag", "candidate_id", "state", "confirm", "query_length", "a3m_rows",
            "a3m_bytes", "a3m_sha256", "search_wall_seconds", "status", "error"]
    rows = []
    errors = 0
    for tag_dir in sorted(p for p in args.out_root.iterdir() if p.is_dir()):
        cid, state, confirm = parse_tag(tag_dir.name)
        if cid is None:
            continue
        row = {"tag": tag_dir.name, "candidate_id": cid, "state": state,
               "confirm": confirm, "search_wall_seconds": manifest.get(tag_dir.name)}
        a3m = tag_dir / "fold.a3m"
        if not a3m.exists():
            row.update({"status": "error", "error": "missing fold.a3m"})
            rows.append(row)
            errors += 1
            continue
        st = parse_a3m(a3m)
        row.update({"query_length": st["query_length"], "a3m_rows": st["a3m_rows"],
                    "a3m_bytes": st["a3m_bytes"], "a3m_sha256": st["a3m_sha256"]})
        job = None
        for d in json_dirs:
            cand = d / (tag_dir.name + ".json")
            if cand.exists():
                job = cand
                break
        if job is None:
            row.update({"status": "error", "error": "missing job JSON"})
            errors += 1
        else:
            err = check_a3m_against_job(job, st)
            row.update({"status": "ok" if not err else "error", "error": err})
            if err:
                errors += 1
        rows.append(row)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({k: fmt(r.get(k)) for k in cols})
    print("msa_tags=%d errors=%d out=%s" % (len(rows), errors, args.out))
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
