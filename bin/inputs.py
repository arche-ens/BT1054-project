import json, re, sys
from pathlib import Path

def read_fa(code):
    records = {}
    for rec in Path(f"raw/{code}.fa").read_text().split(">")[1:]:
        head, *lines = rec.splitlines()
        key = int(head.split("|")[0].rsplit("_", 1)[1])
        records[key] = "".join(lines).strip().upper()
    return records

seq = read_fa("9LLU")
ref = {c: seq[k] for c,k in zip("ABCDE", [1,2,3,5,4])}
mt, wt = "VVPDEPPEV", "VVPYEPPEV"
assert ref["C"] == read_fa("21GJ")[3] == mt and read_fa("21EX")[3] == wt
assert "CAEISTSGTYKYIF" in ref["D"] and "CASSLGGTGGIYNEQFF" in ref["E"]
assert ref["D"][31] == "Y" and ref["D"][94] == "T"
assert ref["E"][55] == "N" and ref["E"][98] == "T"
Path("prep/ref.json").write_text(json.dumps(ref,indent=2))
if len(sys.argv)==1:
    sys.exit(0)

ids = set()
def emit(tag, a, b):
    assert re.fullmatch(r"[A-Za-z0-9_-]+",tag) and tag.lower() not in ids
    ids.add(tag.lower())
    assert all(re.fullmatch("[ACDEFGHIKLMNPQRSTVWY]+",s) for s in (a,b))
    for state,pep in [("MT",mt),("WT",wt)]:
        name = f"{tag}_{state}"
        chains = dict(ref,C=pep,D=a,E=b)
        job = dict(name=name,dialect="alphafold3",version=3,
                   modelSeeds=[11,23,37,53,71],sequences=[])
        for c,s in chains.items():
            p = dict(id=c,sequence=s,templates=[],
                     unpairedMsa="",pairedMsa="")
            job["sequences"].append({"protein":p})
        Path("af3/in").mkdir(parents=True,exist_ok=True)
        Path(f"af3/in/{name}.json").write_text(json.dumps(job,indent=2))

for line in Path(sys.argv[1]).read_text().splitlines():
    tag, changes = line.split()
    t = {c:list(ref[c]) for c in "DE"}
    used = set()
    for item in ([] if changes=="-" else changes.split(",")):
        c,i,aa = item.split(":")
        i = int(i)
        assert c in t and 1<=i<=len(t[c]) and len(aa)==1 and (c,i) not in used
        t[c][i-1] = aa
        used.add((c,i))
    emit(tag, "".join(t["D"]), "".join(t["E"]))
extra = Path("tcr/denovo.tsv")
if extra.exists():
    for line in extra.read_text().splitlines():
        emit(*line.split("\t"))
