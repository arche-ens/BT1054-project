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


class TestAF3InputsReorderedColumns(unittest.TestCase):
    def test_reordered_selected_tsv_columns(self):
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            rp = run_cli("refs", "--out-dir", td / "prep")
            self.assertEqual(rp.returncode, 0, rp.stderr)
            sel = td / "selected.tsv"
            binder = "ACDEFGHIKLMNPQRSTVWY" * 3
            sel.write_text("candidate_id\tarm\tseed\treplicate\tcif\tbinder_chain\tbinder_sequence\tbinder_length\tcluster_id\n"
                           "A_s1_r01\tA\t1\t1\tx.cif\tD\t%s\t60\tc0\n" % binder)
            proc = run_cli("af3-inputs", "--selected", sel, "--ref", td / "prep" / "ref.json",
                           "--states", "MT", "--seeds", "11", "--out-dir", td / "in")
            self.assertEqual(proc.returncode, 0, proc.stderr)
            d = json.loads((td / "in" / "A_s1_r01_MT.json").read_text())
            self.assertEqual(d["sequences"][3]["protein"]["sequence"], binder)


THREE = {"A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE", "G": "GLY",
         "H": "HIS", "I": "ILE", "K": "LYS", "L": "LEU", "M": "MET", "N": "ASN",
         "P": "PRO", "Q": "GLN", "R": "ARG", "S": "SER", "T": "THR", "V": "VAL",
         "W": "TRP", "Y": "TYR"}


def _make_chain(name, seq, base_x, atom_overrides=None):
    ch = gemmi.Chain(name)
    for i, aa in enumerate(seq):
        r = gemmi.Residue()
        r.name = THREE[aa]
        r.seqid.num = i + 1
        r.seqid.icode = " "
        a = gemmi.Atom()
        a.name = "CA"
        a.element = gemmi.Element("C")
        a.pos = gemmi.Position(base_x + i * 10.0, 0.0, 0.0)
        r.add_atom(a)
        ch.add_residue(r)
    if atom_overrides:
        for resnum, specs in atom_overrides.items():
            r = ch[resnum - 1]
            for aname, xyz in specs:
                a = gemmi.Atom()
                a.name = aname
                a.element = gemmi.Element("O" if aname.startswith("O") else "C")
                a.pos = gemmi.Position(*xyz)
                r.add_atom(a)
    return ch


def _make_design(path, ref, binder_seq, peptide_override=None, extra_chain=False):
    st = gemmi.Structure()
    model = gemmi.Model("1")
    model.add_chain(_make_chain("A", ref["A"], 10000.0))
    model.add_chain(_make_chain("B", ref["B"], 20000.0))
    pep = peptide_override or ref["C"]
    # P4 ASP OD1 at 3.0 A from binder CA (residue 10), P5 GLU OE1 at 4.4 A, P8 GLU OE1 at 4.6 A
    overrides = {4: [("CG", (3.8, 0.0, 0.0)), ("OD1", (3.0, 0.0, 0.0)), ("OD2", (3.4, 0.4, 0.0))],
                 5: [("CD", (-4.8, 0.0, 0.0)), ("OE1", (-4.4, 0.0, 0.0)), ("OE2", (-4.4, 0.8, 0.0))],
                 8: [("CD", (0.0, 4.6, 0.0)), ("OE1", (0.0, 4.6, 0.0)), ("OE2", (0.0, 4.7, 0.0))]}
    model.add_chain(_make_chain("C", pep, 30000.0, overrides))
    bch = _make_chain("D", binder_seq, 100.0)
    # put binder residue 10 CA at origin (it is at 90.0 by default)
    bch[9][0].pos = gemmi.Position(0.0, 0.0, 0.0)
    model.add_chain(bch)
    if extra_chain:
        model.add_chain(_make_chain("E", "ACDEFGHIKLMNPQRSTVWY", 40000.0))
    st.add_model(model)
    doc = st.make_mmcif_document()
    doc.write_file(str(path))


class TestRFD4Summary(unittest.TestCase):
    def test_valid_mutant_extra_chain_and_hotspot_contacts(self):
        ref = json.loads((ROOT / "binder" / "prep" / "ref.json").read_text())
        binder = "ACDEFGHIKLMNPQRSTVWY" * 3
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            rdir = td / "runs" / "9llu_armA_seed201" / "inference_samples" / "x"
            rdir.mkdir(parents=True)
            _make_design(rdir / "x_0_generated.cif", ref, binder)
            _make_design(rdir / "x_1_generated.cif", ref, binder, peptide_override="VVPYEPPEV")
            _make_design(rdir / "x_2_generated.cif", ref, binder, extra_chain=True)
            out = td / "rfd4_designs.tsv"
            sel = td / "rfd4_selected.tsv"
            proc = run_cli("rfd4_summary", "--runs-dir", td / "runs",
                           "--ref", ROOT / "binder" / "prep" / "ref.json",
                           "--out", out, "--selected-out", sel, "--max-screen", "40") if False else None
            # run the actual script path
            script = ROOT / "bin" / "binder_rfd4_summary.py"
            proc = subprocess.run([PY, str(script), "--runs-dir", str(td / "runs"),
                                   "--ref", str(ROOT / "binder" / "prep" / "ref.json"),
                                   "--out", str(out), "--selected-out", str(sel),
                                   "--max-screen", "40"], cwd=ROOT, text=True, capture_output=True)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            import csv as _csv
            with out.open() as fh:
                rows = list(_csv.DictReader(fh, delimiter="\t"))
            by_rep = {r["replicate"].lstrip("0") or "0": r for r in rows}
            self.assertEqual(len(rows), 3)
            valid = by_rep["0"]
            self.assertEqual(valid["target_preserved"], "True")
            self.assertEqual(valid["binder_sequence"], binder)
            self.assertEqual(valid["binder_chain"], "D")
            self.assertAlmostEqual(float(valid["hotspot_P4_min_A"]), 3.0, places=2)
            self.assertAlmostEqual(float(valid["hotspot_P5_min_A"]), 4.4, places=2)
            self.assertEqual(valid["hotspot_P4_contact"], "True")
            self.assertEqual(valid["hotspot_P5_contact"], "True")
            self.assertEqual(valid["hotspot_P8_contact"], "False")
            self.assertEqual(by_rep["1"]["target_preserved"], "False")
            self.assertEqual(by_rep["2"]["target_preserved"], "False")
            with sel.open() as fh:
                selected = list(_csv.DictReader(fh, delimiter="\t"))
            self.assertEqual([r["binder_sequence"] for r in selected], [binder])

    def test_clash_counter_ignores_adjacent_residue_bond(self):
        import importlib.util
        spec = importlib.util.spec_from_file_location("brs", ROOT / "bin" / "binder_rfd4_summary.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        ref = json.loads((ROOT / "binder" / "prep" / "ref.json").read_text())
        st = gemmi.Structure()
        model = gemmi.Model("1")
        model.add_chain(_make_chain("A", ref["A"], 10000.0))
        model.add_chain(_make_chain("B", ref["B"], 20000.0))
        model.add_chain(_make_chain("C", ref["C"], 30000.0))
        b = gemmi.Chain("D")
        for i in range(2):
            r = gemmi.Residue(); r.name = "ALA"; r.seqid.num = i + 1
            a = gemmi.Atom(); a.name = "CA"; a.element = gemmi.Element("C")
            a.pos = gemmi.Position(1.33 * i, 0.0, 0.0)
            r.add_atom(a); b.add_residue(r)
        model.add_chain(b); st.add_model(model)
        chains = {c.name: c for c in st[0]}
        self.assertEqual(mod.count_clashes(chains), 0)


class TestAF3ScoreArithmetic(unittest.TestCase):
    def _mod(self):
        import importlib.util
        spec = importlib.util.spec_from_file_location("baq", ROOT / "bin" / "binder_af3_qc.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod

    def test_cis_exact_and_missing(self):
        mod = self._mod()
        mt = {"iptm": 0.9, "interface_plddt": 90.0, "min_ipae": 1.5,
              "binder_rmsd": 2.0, "frac_P4": 1.0, "frac_P5": 1.0,
              "frac_any_peptide": 1.0}
        score, comps = mod.compute_cis(mt, apo_plddt=90.0, apo_holo_rmsd=1.0)
        self.assertAlmostEqual(score, 100.0, places=4)
        self.assertAlmostEqual(comps["interface_confidence"], 40.0, places=4)
        self.assertAlmostEqual(comps["design_agreement"], 20.0, places=4)
        self.assertAlmostEqual(comps["hotspot_engagement"], 25.0, places=4)
        self.assertAlmostEqual(comps["apo_self_consistency"], 15.0, places=4)
        mt2 = {"iptm": 0.45, "interface_plddt": 75.0, "min_ipae": 3.25,
               "binder_rmsd": 3.0, "frac_P4": 0.5, "frac_P5": 0.0,
               "frac_any_peptide": 1.0}
        score2, _ = mod.compute_cis(mt2, apo_plddt=75.0, apo_holo_rmsd=2.0)
        self.assertAlmostEqual(score2, 47.5, places=4)
        score3, comps3 = mod.compute_cis(mt, apo_plddt=None, apo_holo_rmsd=1.0)
        self.assertIsNone(score3)
        self.assertIn("apo", comps3.get("missing", []))

    def test_specificity_exact_and_missing(self):
        mod = self._mod()
        mt = {"interface_plddt": 85.0, "iptm": 0.85, "min_ipae": 1.0,
              "frac_P4": 0.67, "frac_P5": 0.67}
        wt = {"interface_plddt": 70.0, "iptm": 0.65, "min_ipae": 3.0,
              "frac_P4": 0.0, "frac_P5": 0.0}
        aa = {"interface_plddt": 70.0, "iptm": 0.70, "min_ipae": 3.0,
              "frac_P4": 0.0, "frac_P5": 0.0}
        score, comps = mod.compute_specificity(mt, wt, aa)
        self.assertAlmostEqual(score, 100.0, places=4)
        self.assertEqual(comps["P4_loss"], 1.0)
        self.assertEqual(comps["AA_loss"], 1.0)
        score2, comps2 = mod.compute_specificity(mt, wt, None)
        self.assertIsNone(score2)
        self.assertIn("AA", comps2.get("missing", []))


class TestRankingLogic(unittest.TestCase):
    def _mod(self):
        import importlib.util
        spec = importlib.util.spec_from_file_location("brk", ROOT / "bin" / "binder_rank.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod

    def _inputs(self):
        rfd4 = {"candidate_id": "A_s1_r00", "arm": "A", "binder_sequence": "ACDEFGHIKLMNPQRSTVWY" * 3,
                "binder_length": 60, "target_preserved": True, "clash_count": 0,
                "gravy": -0.2, "net_charge": 0.0, "cys_count": 0, "n_glyc_motif": False,
                "low_complexity_flag": False, "cluster_id": "c0"}
        mt = {"binder_plddt_median": 85.0, "iptm_median": 0.85,
              "min_ipae_binder_to_target_median": 1.0,
              "binder_rmsd_to_design_median": 1.5,
              "contact_P4_frac": 1.0, "contact_P5_frac": 1.0,
              "n_models": 3, "n_clash_seeds": 0}
        wt = {"iptm_median": 0.4, "interface_plddt_median": 50.0, "contact_P4_frac": 0.0}
        aa = {"iptm_median": 0.4, "interface_plddt_median": 50.0,
              "contact_P4_frac": 0.0, "contact_P5_frac": 0.0}
        contrast = {"wt_P4_contact_lost": True, "aa_P4_lost": True, "aa_P5_lost": True,
                    "comp_AA_loss": 1.0, "af3_specificity_score": 80.0}
        cofold = {"AF3-CIS_MT": 80.0, "AF3-Specificity": 80.0, "missing_states": ""}
        rosetta = {"ddG_WT_minus_MT": 3.0, "status": "ok"}
        return rfd4, mt, wt, aa, contrast, cofold, rosetta

    def test_tier_a_and_b_and_rejected(self):
        mod = self._mod()
        rfd4, mt, wt, aa, contrast, cofold, rosetta = self._inputs()
        res = mod.evaluate_candidate(rfd4, mt, wt, aa, contrast, cofold, rosetta)
        self.assertEqual(res["tier"], "A")
        # Tier B: WT contrast / ddG fails but MT criteria pass
        contrast_b = dict(contrast, af3_specificity_score=35.0, wt_P4_contact_lost=False)
        cofold_b = dict(cofold, **{"AF3-Specificity": 35.0})
        rosetta_b = {"ddG_WT_minus_MT": 0.2, "status": "ok"}
        res_b = mod.evaluate_candidate(rfd4, mt, wt, aa, contrast_b, cofold_b, rosetta_b)
        self.assertEqual(res_b["tier"], "B")
        # MT confidence failure
        mt_bad = dict(mt, binder_plddt_median=70.0)
        self.assertEqual(mod.evaluate_candidate(rfd4, mt_bad, wt, aa, contrast, cofold, rosetta)["tier"], "Rejected")
        # target not preserved
        rfd4_bad = dict(rfd4, target_preserved=False)
        self.assertEqual(mod.evaluate_candidate(rfd4_bad, mt, wt, aa, contrast, cofold, rosetta)["tier"], "Rejected")
        # P4/P5 contact missing
        mt_contact = dict(mt, contact_P4_frac=0.0)
        self.assertEqual(mod.evaluate_candidate(rfd4, mt_contact, wt, aa, contrast, cofold, rosetta)["tier"], "Rejected")

    def test_calibrated_native_pae_gate(self):
        mod = self._mod()
        rfd4, mt, wt, aa, contrast, cofold, rosetta = self._inputs()
        mt_native = dict(mt, min_ipae_binder_to_target_median=15.42)
        rejected = mod.evaluate_candidate(rfd4, mt_native, wt, aa, contrast, cofold, rosetta)
        accepted = mod.evaluate_candidate(rfd4, mt_native, wt, aa, contrast, cofold, rosetta,
                                          min_ipae_max=20.0)
        self.assertEqual(rejected["tier"], "Rejected")
        self.assertIn("min_ipae", rejected["reason"])
        self.assertEqual(accepted["tier"], "A")
        self.assertIn("native AF3 PAE", accepted["missing_evidence"])

    def test_cluster_cap_and_arm_balance(self):
        mod = self._mod()
        rows = []
        for i in range(4):
            rows.append({"candidate_id": "A_s1_r%02d" % i, "arm": "A", "tier": "A",
                         "score": 90.0 - i, "cluster_id": "c0", "binder_sequence": "ACDEFGHIKLMNPQRSTVWY" * 3})
        sel = mod.select_panel(rows, panel_size=12)
        self.assertLessEqual(len(sel), 2)
        self.assertEqual(len({r["cluster_id"] for r in sel}), 1)


class TestLocalFoldMSAStats(unittest.TestCase):
    def _mod(self):
        import importlib.util
        spec = importlib.util.spec_from_file_location("msa", ROOT / "bin" / "binder_localfold_msa_stats.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod

    def test_parse_a3m_and_query_length(self):
        mod = self._mod()
        with tempfile.TemporaryDirectory() as td:
            a3m = Path(td) / "fold.a3m"
            a3m.write_text(">query\nACDE\n>hit1\nAC-E\n")
            st = mod.parse_a3m(a3m)
        self.assertEqual(st["a3m_rows"], 2)
        self.assertEqual(st["query"], "ACDE")
        self.assertEqual(len(st["query"]), 4)
        self.assertEqual(len(st["a3m_sha256"]), 64)

    def test_query_must_match_job_sequences(self):
        mod = self._mod()
        job = {"sequences": [{"protein": {"id": "A", "sequence": "ACDE"}},
                             {"protein": {"id": "D", "sequence": "FGH"}}]}
        apo = {"sequences": [{"protein": {"id": "D", "sequence": "FGH"}}]}
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "j.json"
            p.write_text(json.dumps(job))
            pa = Path(td) / "apo.json"
            pa.write_text(json.dumps(apo))
            ok = mod.check_a3m_against_job(p, {"query": "ACDEFGH", "a3m_rows": 2})
            bad = mod.check_a3m_against_job(p, {"query": "ACDEF", "a3m_rows": 2})
            empty = mod.check_a3m_against_job(p, {"query": "ACDEFGH", "a3m_rows": 1})
            apo_ok = mod.check_a3m_against_job(pa, {"query": "FGH", "a3m_rows": 1})
        self.assertEqual(ok, "")
        self.assertIn("query length", bad)
        self.assertIn("too few rows", empty)
        self.assertEqual(apo_ok, "")


class TestLocalFoldQCAdapter(unittest.TestCase):
    def _mod(self):
        import importlib.util
        spec = importlib.util.spec_from_file_location("qc", ROOT / "bin" / "binder_af3_qc.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod

    def test_parse_model_pdb_chains_and_plddt(self):
        mod = self._mod()
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "fold_seed11_sample0.pdb"
            p.write_text(
                "ATOM      1  CA  GLY A   1       0.000   0.000   0.000  1.00 81.50           C\n"
                "ATOM      2  CA  ALA D   1       1.000   2.000   3.000  1.00 90.25           C\n")
            res = mod.parse_model_pdb(p)
            res2 = mod.parse_model(p)
        self.assertEqual(set(res.keys()), {("A", 1), ("D", 1)})
        self.assertAlmostEqual(res[("A", 1)]["ca_plddt"], 81.5)
        self.assertAlmostEqual(res[("D", 1)]["ca_plddt"], 90.25)
        self.assertEqual(res[("D", 1)]["atoms"][0][0], "CA")
        self.assertEqual(set(res2.keys()), set(res.keys()))

    def test_localfold_seed_discovery_ignores_best_fold(self):
        mod = self._mod()
        with tempfile.TemporaryDirectory() as td:
            d = Path(td) / "B_s301_r06_MT"
            d.mkdir()
            for name in ("fold.pdb", "fold_seed11_sample0.pdb", "fold_seed37_sample0.pdb"):
                (d / name).write_text("")
            found = mod.localfold_seed_models(d)
        self.assertEqual([(s, k) for s, k, *_ in found], [(11, 0), (37, 0)])
        self.assertTrue(all(Path(m).name.startswith("fold_seed") for _, _, m, *_ in found))

    def test_localfold_summary_fields_apo_absent_chains_none(self):
        mod = self._mod()
        summary = {"chain_ids": ["D"], "chain_iptm": [0.3],
                   "chain_pair_iptm": [[0.78]], "chain_pair_pae_min": [[0.76]],
                   "mean_plddt": 90.0}
        got = mod.localfold_summary_fields(summary)
        self.assertAlmostEqual(got["chain_iptm_D"], 0.3)
        for ch in ("A", "B", "C"):
            self.assertIsNone(got["pair_iptm_D_%s" % ch])
            self.assertIsNone(got["pair_pae_min_D_%s" % ch])

    def test_localfold_summary_fields(self):
        mod = self._mod()
        summary = {"chain_ids": ["A", "B", "C", "D"],
                   "chain_iptm": [0.7, 0.6, 0.5, 0.3],
                   "chain_pair_iptm": [[0,0,0,0],[0,0,0,0],[0,0,0,0],[0.4,0.3,0.2,0.0]],
                   "chain_pair_pae_min": [[0,0,0,0],[0,0,0,0],[0,0,0,0],[9.0,10.0,14.0,0.0]],
                   "mean_plddt": 91.5}
        got = mod.localfold_summary_fields(summary)
        self.assertAlmostEqual(got["chain_iptm_D"], 0.3)
        self.assertAlmostEqual(got["pair_iptm_D_C"], 0.2)
        self.assertAlmostEqual(got["pair_pae_min_D_C"], 14.0)
        self.assertAlmostEqual(got["mean_plddt"], 91.5)


class TestLocalFoldPyMOL(unittest.TestCase):
    def _mod(self):
        import importlib.util
        spec = importlib.util.spec_from_file_location("pym", ROOT / "bin" / "binder_pymol_sessions.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod

    def test_find_model_localfold_picks_best_seed(self):
        mod = self._mod()
        with tempfile.TemporaryDirectory() as td:
            d = Path(td) / "cand_MT"
            d.mkdir()
            for seed, score in ((11, 0.5), (37, 0.9)):
                (d / ("fold_seed%d_sample0.pdb" % seed)).write_text("")
                (d / ("fold_seed%d_sample0_summary_confidences.json" % seed)).write_text(
                    json.dumps({"ranking_score": score}))
            (d / "fold.pdb").write_text("")
            got = mod.find_model(Path(td), "cand", "MT", layout="localfold")
        self.assertTrue(got and got.endswith("fold_seed37_sample0.pdb"))


if __name__ == "__main__":
    unittest.main()
