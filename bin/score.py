import argparse, csv, json, re
from pathlib import Path
import pyrosetta as py
from pyrosetta import rosetta as R

ap = argparse.ArgumentParser()
ap.add_argument("panel",type=Path)
ap.add_argument("seed",type=int)
ap.add_argument("--controls",action="store_true")
ap.add_argument("--save",action="store_true")
a = ap.parse_args()
py.init(f"-constant_seed -jran {a.seed} -ex1 -ex2aro -mute all")
sf = py.create_score_function("ref2015")
ref = json.loads(Path("prep/ref.json").read_text())
aa3 = dict(zip("ACDEFGHIKLMNPQRSTVWY",
    "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split()))
def positions(f):
    return {(c,int(n)) for c,n in map(str.split,Path(f).read_text().splitlines())}
shell = positions("prep/shell.txt")
assert {("C",i) for i in (4,5,8)} <= shell
sites = positions("prep/sites.txt") if Path("prep/sites.txt").exists() else set()
assert sites <= shell
assert not sites & {("D",32),("D",95),("E",56),("E",99)}
assert all(c in ("D","E") and 1<=n<=len(ref[c]) and ref[c][n-1] not in "CGP"
           for c,n in sites)
poses = {s:py.pose_from_pdb(f"prep/{s}.pdb") for s in ("B","U_D","U_Y")}
def mapping(q):
    info = q.pdb_info()
    keys = [(info.chain(i),info.number(i)) for i in range(1,q.size()+1)]
    assert q.num_chains()==5 and "".join(dict.fromkeys(c for c,i in keys))=="ABCDE"
    assert len(set(keys))==q.size() and shell<=set(keys)
    return {key:i for i,key in enumerate(keys,1)}
idx = mapping(poses["B"])
for k,q in poses.items():
    assert mapping(q)==idx
    assert q.chain_sequence(3)==("VVPYEPPEV" if k=="U_Y" else ref["C"])
    for (c,i),j in idx.items():
        assert 1<=i<=len(ref[c])
        expected = "Y" if (k,c,i)==("U_Y","C",4) else ref[c][i-1]
        assert q.residue(j).name1()==expected, (k,c,i,expected)
active = {idx[x] for x in shell}
states = [("B","MT","B",{}),("B","WT","B",{("C",4):"Y"}),
          ("U","MT","U_D",{}),("U","WT","U_Y",{})]
if a.controls:
    states += [("B",f"P{i}A","B",{("C",i):"A"}) for i in (4,5,8)]

def evaluate(q, edits):
    for key,aa in edits.items():
        R.protocols.simple_moves.MutateResidue(idx[key],aa3[aa]).apply(q)
        assert q.residue(idx[key]).name1()==aa
    task = R.core.pack.task.TaskFactory.create_packer_task(q)
    task.restrict_to_repacking()
    mm = R.core.kinematics.MoveMap()
    mm.set_bb(False)
    mm.set_jump(False)
    mm.set_chi(False)
    for j in range(1,q.size()+1):
        if j in active and q.residue(j).name1()!="C":
            mm.set_chi(j,True)
        else:
            task.nonconst_residue_task(j).prevent_repacking()
    mp = R.protocols.minimization_packing
    mp.PackRotamersMover(sf,task).apply(q)
    mp.MinMover(mm,sf,"lbfgs_armijo_nonmonotone",0.001,True).apply(q)
    ia = R.protocols.analysis.InterfaceAnalyzerMover()
    ia.set_interface("DE_ABC")
    ia.set_scorefunction(sf)
    ia.set_pack_input(False)
    ia.set_pack_separated(True)
    ia.apply(q)
    return ia.get_interface_dG(),ia.get_interface_delta_sasa()

out = Path("scores") / f"{a.panel.stem}_{a.seed}"
if a.save:
    out.mkdir(exist_ok=True)
with out.with_suffix(".tsv").open("w",newline="") as f:
    w = csv.writer(f,delimiter="\t")
    w.writerow(["id","seed","start","ligand","dG_separated","dSASA"])
    seen = set()
    for line in a.panel.read_text().splitlines():
        tag,change = line.split()
        assert re.fullmatch("[A-Za-z0-9_-]+",tag) and tag not in seen
        assert (tag=="parent")== (change=="-")
        seen.add(tag)
        edits = {}
        for item in ([] if change=="-" else change.split(",")):
            c,n,aa = item.split(":")
            key = (c,int(n))
            assert key in sites and key not in edits and aa in aa3
            assert aa!=ref[c][int(n)-1] and aa not in "CGP"
            edits[key] = aa
        for start,ligand,src,pep in states:
            q = poses[src].clone()
            energy,area = evaluate(q,{**edits,**pep})
            w.writerow([tag,a.seed,start,ligand,energy,area])
            if a.save:
                q.dump_pdb(str(out/f"{tag}_{start}_{ligand}.pdb"))
    assert "parent" in seen
