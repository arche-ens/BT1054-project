import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import gemmi

ROOT = Path(__file__).resolve().parents[2]
PREP = ROOT / "bin" / "binder_prepare.py"
PY = sys.executable


def run_cli(*args):
    return subprocess.run([PY, str(PREP), *map(str, args)], cwd=ROOT,
                          text=True, capture_output=True)


class TestReferencePreparation(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.out = Path(cls.tmp.name)
        cls.proc = run_cli("refs", "--out-dir", cls.out)
        cls.ref = json.loads((cls.out / "ref.json").read_text()) if (cls.out / "ref.json").exists() else {}

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_refs_cli_succeeds(self):
        self.assertEqual(self.proc.returncode, 0, self.proc.stderr)

    def test_peptide_sequences(self):
        self.assertEqual(self.ref.get("C"), "VVPDEPPEV")
        self.assertEqual(self.ref.get("states", {}).get("MT"), "VVPDEPPEV")
        self.assertEqual(self.ref.get("states", {}).get("WT"), "VVPYEPPEV")
        self.assertEqual(self.ref.get("states", {}).get("AA"), "VVPAAPPEV")

    def test_chain_lengths_and_hotspots(self):
        self.assertEqual(len(self.ref.get("A", "")), 275)
        self.assertEqual(len(self.ref.get("B", "")), 100)
        self.assertEqual(len(self.ref.get("C", "")), 9)
        hs = self.ref.get("hotspots", {})
        self.assertIn("C:4 ASP", hs)
        self.assertIn("C:5 GLU", hs)
        self.assertIn("C:8 GLU", hs)
        self.assertEqual(self.ref["C"][3], "D")
        self.assertEqual(self.ref["C"][4], "E")
        self.assertEqual(self.ref["C"][7], "E")

    def test_target_pdbs_have_only_abc(self):
        for name, pep in [("target_MT_9LLU.pdb", "VVPDEPPEV"),
                          ("target_MT_21GJ.pdb", "VVPDEPPEV"),
                          ("target_WT_21EX.pdb", "VVPYEPPEV")]:
            path = self.out / name
            self.assertTrue(path.exists(), path)
            st = gemmi.read_structure(str(path))
            chains = [c.name for c in st[0]]
            self.assertEqual(chains, ["A", "B", "C"], (name, chains))
            self.assertEqual(len(st[0]["A"]), 275)
            self.assertEqual(len(st[0]["B"]), 100)
            self.assertEqual("".join(gemmi.one_letter_code([r.name for r in st[0]["C"]]),), pep)
            self.assertNotIn("D", chains)
            self.assertNotIn("E", chains)

    def test_refs_fail_loudly_on_bad_hotspot(self):
        bad = Path(tempfile.mkdtemp())
        try:
            st = gemmi.read_structure(str(ROOT / "prep" / "B.pdb"))
            for r in st[0]["C"]:
                if r.seqid.num == 4:
                    for a in r:
                        if a.name == "OD1":
                            a.name = "CQ"
            st.write_pdb(str(bad / "B.pdb"))
            proc = run_cli("refs", "--prep-dir", bad, "--out-dir", bad / "out")
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("hotspot", (proc.stdout + proc.stderr).lower())
        finally:
            import shutil
            shutil.rmtree(bad)


class TestAF3Inputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.out = Path(cls.tmp.name)
        cls.sel = cls.out / "selected.tsv"
        cls.binder = "ACDEFGHIKLMNPQRSTVWY" * 3
        cls.sel.write_text("candidate_id\tbinder_sequence\ncand_s1_r01\t%s\n" % cls.binder)
        cls.ref_dir = cls.out / "prep"
        rp = run_cli("refs", "--out-dir", cls.ref_dir)
        assert rp.returncode == 0, rp.stderr
        cls.proc = run_cli("af3-inputs", "--selected", cls.sel,
                           "--ref", cls.ref_dir / "ref.json",
                           "--states", "MT,WT,AA", "--seeds", "11,37,71",
                           "--include-apo", "--out-dir", cls.out / "in")

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def load(self, name):
        return json.loads((self.out / "in" / name).read_text())

    def test_cli_succeeds_and_writes_four_files(self):
        self.assertEqual(self.proc.returncode, 0, self.proc.stderr)
        files = sorted(p.name for p in (self.out / "in").glob("*.json"))
        self.assertEqual(files, ["cand_s1_r01_AA.json", "cand_s1_r01_MT.json",
                                 "cand_s1_r01_WT.json", "cand_s1_r01_apo.json"])

    def test_complex_json_single_sequence_settings(self):
        for state, pep in [("MT", "VVPDEPPEV"), ("WT", "VVPYEPPEV"), ("AA", "VVPAAPPEV")]:
            d = self.load("cand_s1_r01_%s.json" % state)
            self.assertEqual(d["name"], "cand_s1_r01_%s" % state)
            self.assertEqual(d["dialect"], "alphafold3")
            self.assertEqual(d["version"], 3)
            self.assertEqual(d["modelSeeds"], [11, 37, 71])
            seqs = d["sequences"]
            self.assertEqual([next(iter(x.values()))["id"] for x in seqs], ["A", "B", "C", "D"])
            self.assertEqual([next(iter(x.values()))["sequence"] for x in seqs],
                             [self.load("cand_s1_r01_MT.json")["sequences"][0]["protein"]["sequence"],
                              self.load("cand_s1_r01_MT.json")["sequences"][1]["protein"]["sequence"],
                              pep, self.binder])
            for entry in seqs:
                p = entry["protein"]
                self.assertEqual(p["templates"], [])
                self.assertEqual(p["unpairedMsa"], "")
                self.assertEqual(p["pairedMsa"], "")

    def test_apo_json_single_chain_and_settings(self):
        d = self.load("cand_s1_r01_apo.json")
        self.assertEqual(d["name"], "cand_s1_r01_apo")
        self.assertEqual(d["modelSeeds"], [11, 37, 71])
        self.assertEqual(len(d["sequences"]), 1)
        p = d["sequences"][0]["protein"]
        self.assertEqual(p["id"], "D")
        self.assertEqual(p["sequence"], self.binder)
        self.assertEqual(p["templates"], [])
        self.assertEqual(p["unpairedMsa"], "")
        self.assertEqual(p["pairedMsa"], "")


if __name__ == "__main__":
    unittest.main()
