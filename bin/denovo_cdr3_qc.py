#!/usr/bin/env python
"""Add per-design CDR3 pLDDT and CDR3 contact counts to AF3 QC output.

Usage: "$PYROSETTA_PY" bin/denovo_cdr3_qc.py af3/out --out analysis/af3_qc
"""
import argparse, csv, json, math, re, sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from af3_qc import parse_af3_model, safe_median, fmt

def read_fasta_aa(p):
    return ''.join(l.strip() for l in Path(p).read_text().splitlines()
                   if l.strip() and not l.startswith('>') and not set(l.strip()) <= set('-'))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('af3_out', type=Path)
    ap.add_argument('--out', type=Path, default=Path('analysis/af3_qc'))
    ap.add_argument('--ref', type=Path, default=Path('prep/ref.json'))
    ap.add_argument('--denovo', type=Path, default=Path('tcr/denovo.tsv'))
    ap.add_argument('--shortlist', type=Path, default=Path('tcr/shortlist.tsv'))
    args = ap.parse_args()

    ref = json.loads(args.ref.read_text())
    seqs = {'parent': (ref['D'], ref['E'])}
    cdr3s = {'parent': ('CAEISTSGTYKYIF', 'CASSLGGTGGIYNEQFF')}
    if args.denovo.exists():
        for line in args.denovo.read_text().splitlines():
            if line.strip():
                tag, a, b = line.split('\t')
                seqs[tag] = (a, b)
    if args.shortlist.exists():
        with args.shortlist.open() as f:
            for r in csv.DictReader(f, delimiter='\t'):
                cdr3s[r['tag']] = (r['alphaCDR3'], r['betaCDR3'])

    rows = []
    for mdir in sorted(p for p in args.af3_out.glob('**/seed-*_sample-*') if p.is_dir() and any(p.glob('*_model.cif'))):
        cif = sorted(mdir.glob('*_model.cif'))[0]
        m = re.search(r'seed-(\d+)_sample-(\d+)', mdir.name)
        tag = mdir.parent.name
        base = re.sub(r'_(MT|WT)$', '', tag)
        residues = parse_af3_model(cif)
        a_seq, b_seq = seqs[base]
        a_cdr3, b_cdr3 = cdr3s[base]
        ai = a_seq.index(a_cdr3) + 1
        bi = b_seq.index(b_cdr3) + 1
        a_nums = range(ai, ai + len(a_cdr3))
        b_nums = range(bi, bi + len(b_cdr3))
        a_vals = [residues.get(('D', i), {}).get('ca_plddt') for i in a_nums]
        b_vals = [residues.get(('E', i), {}).get('ca_plddt') for i in b_nums]
        a_vals = [float(v) for v in a_vals if v is not None and not math.isnan(float(v))]
        b_vals = [float(v) for v in b_vals if v is not None and not math.isnan(float(v))]
        # parse contact_cdr from qc_models if present
        contact_str = ''
        qc = args.out / 'qc_models.tsv'
        if qc.exists():
            with qc.open() as f:
                for r in csv.DictReader(f, delimiter='\t'):
                    if r.get('tag') == tag and r.get('seed') == m.group(1) and r.get('sample') == m.group(2):
                        contact_str = r.get('contact_cdr', '')
                        break
        contacts = []
        for item in contact_str.split(';'):
            if ':' in item:
                c, n = item.split(':')
                try: contacts.append((c, int(n)))
                except ValueError: pass
        n_a_contact = sum(1 for c, n in contacts if c == 'D' and n in a_nums)
        n_b_contact = sum(1 for c, n in contacts if c == 'E' and n in b_nums)
        rows.append(dict(tag=tag, seed=m.group(1), sample=m.group(2),
                         alpha_cdr3=a_cdr3, beta_cdr3=b_cdr3,
                         alpha_cdr3_range=f'{a_nums.start}-{a_nums.stop-1}',
                         beta_cdr3_range=f'{b_nums.start}-{b_nums.stop-1}',
                         D_cdr3_plddt_median=fmt(safe_median(a_vals)),
                         E_cdr3_plddt_median=fmt(safe_median(b_vals)),
                         D_cdr3_plddt_min=fmt(min(a_vals) if a_vals else float('nan')),
                         E_cdr3_plddt_min=fmt(min(b_vals) if b_vals else float('nan')),
                         D_cdr3_contacts_P458=n_a_contact,
                         E_cdr3_contacts_P458=n_b_contact,
                         n_CDR3_contacts_P458=n_a_contact + n_b_contact))
    out = args.out / 'denovo_cdr3_qc.tsv'
    out.parent.mkdir(parents=True, exist_ok=True)
    if rows:
        with out.open('w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter='\t')
            w.writeheader(); w.writerows(rows)
    # per-tag summary
    tags = sorted({r['tag'] for r in rows})
    summ = []
    for t in tags:
        rs = [r for r in rows if r['tag'] == t]
        rec = dict(tag=t, n_models=len(rs))
        for col in ('D_cdr3_plddt_median','E_cdr3_plddt_median','D_cdr3_contacts_P458','E_cdr3_contacts_P458','n_CDR3_contacts_P458'):
            vals = [float(r[col]) for r in rs if r[col] not in ('', 'NA')]
            rec[col + '_median'] = fmt(safe_median(vals)) if col.endswith('median') else fmt(safe_median(vals))
        summ.append(rec)
    sout = args.out / 'denovo_cdr3_summary.tsv'
    if summ:
        with sout.open('w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(summ[0].keys()), delimiter='\t')
            w.writeheader(); w.writerows(summ)
    print(f'wrote {out} ({len(rows)} models) and {sout}')

if __name__ == '__main__':
    main()
