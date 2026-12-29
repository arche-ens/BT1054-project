# p53 Y220D–HLA-A*02:01 De Novo Minibinder Design

**Date:** 2026-12-29  
**Status:** Proposed design, written before implementation  
**Work branch:** `plan/rfd4-pmhc-minibinder`

## 1. Intent

Design a panel of de novo mini-protein binders that engage the cancer neoepitope
p53 Y220D presented by HLA-A*02:01, while discriminating against the wild-type
p53 peptide presented by the same MHC allele. The target is the pMHC complex,
not the isolated peptide or HLA heavy chain. This project is a computational
campaign: the deliverable is a ranked, experimentally actionable binder panel
with reproducible structural and sequence evidence.

The structural rationale comes from the p53 Y220D–HLA-A2 paper in
`papers/jb5074/`:

- Mutant peptide: `VVPDEPPEV` (MT; P4 = Asp).
- Wild-type peptide: `VVPYEPPEV` (WT; P4 = Tyr).
- P4 Asp and P5 Glu project from the HLA-A*02:01 groove and dominate the
  crystallographic TCR 4414A interface. The P4 Asp→Tyr substitution is predicted
  to clash with TCR CDR3β Thr98 and removes mutation-specific contacts.
- P4 Asp also shifts P5 Glu by about 2.8 Å in the unbound mutant pMHC relative
  to WT, making P5 Glu more exposed.
- P8 Glu is another exposed peptide residue, but it is shared by MT and WT and
  is therefore useful for affinity, not by itself for specificity.

## 2. Target definition

| Role | Source | Chain(s) | Notes |
| --- | --- | --- | --- |
| Primary design target | `raw/9LLU.cif` | A, B, C | TCR 4414A-bound MT pMHC conformation; HLA-A*02:01 heavy chain, β2m, MT peptide |
| Mutant apo control | `raw/21GJ.cif` | A, B, C | Unbound p53 Y220D–HLA-A2; tests peptide-conformation robustness |
| WT specificity control | `raw/21EX.cif` | A, B, C | Unbound WT p53–HLA-A2; primary off-target for selectivity |

Working target sequences, frozen from `prep/B.pdb`: HLA heavy chain 275 aa,
β2m 100 aa, peptide 9 aa. The 9LLU TCR chains D and E are always discarded;
they are never part of the binder design input or AF3 validation target.

Primary binding site: the central peptide surface around P4 Asp and P5 Glu,
with optional inclusion of P8 Glu in a secondary arm. The design should require
direct peptide engagement; an HLA-only binder is not a successful pMHC binder.

## 3. Goals, non-goals, and success criteria

### Goals

1. Generate de novo minibinder backbones and sequences of 55–90 residues against
   9LLU chains A/B/C using RFD4-Proteina.
2. Prefer binders that directly contact P4 Asp and P5 Glu and discriminate MT
   from WT pMHC.
3. Validate candidate sequences with the project's AlphaFold 3 single-sequence
   co-folding pipeline on both MT and WT pMHC.
4. Deliver a final ranked panel of up to 12 diverse candidates with sequences,
   structures, QC plots, interface scores, specificity evidence, and a handoff
   table for experimental testing.

### Non-goals

- No experimental expression, SPR, yeast display, or T-cell assay in this plan.
- No TCR redesign and no edits to the existing TCR campaign outputs.
- No exhaustive human proteome off-target screen; WT p53 is the primary
  sequence-specific counter-screen, with optional additional HLA-A2 peptides.
- No RFD4-Proteina reward-guided search or OpenFold3 oracle. The BT1054 RFD4
  installation has no OpenFold3/AF3 oracle container and no MSA database.

### Final success definition

A candidate is **Tier A** when all of the following hold:

- RFD4 design is valid: 55–90 aa binder, canonical protein sequence, target
  A/B/C preserved, zero 1.5 Å inter-residue clashes, and hotspot contact to P4
  Asp and P5 Glu.
- MT AF3 validation (5 seeds): binder median pLDDT ≥80, interface ipTM ≥0.80,
  minimum binder→target interface PAE ≤1.5 Å, binder RMSD after target
  alignment to the RFD4 design ≤2.5 Å, and P4 Asp plus P5 Glu side-chain
  contacts in at least 3 of 5 seeds.
- WT counter-screen: loss of the P4 Asp/P5 Glu contact pattern and either a
  ≥10-point drop in interface pLDDT or ≥0.10 drop in interface ipTM, supported
  by a PyRosetta P4 Asp→Tyr interface destabilization of at least 2 REU where
  the calculation is well behaved.
- Developability triage: GRAVY ≤0.1, net charge between −10 and +10, ≤1 Cys,
  no N-glycosylation sequon, and no low-complexity/homopolymer red flag.
- Cluster diversity: at most two Tier-A designs from one sequence/structure
  cluster enter the final panel.

Tier B candidates meet the MT validation criteria but have weaker or incomplete
WT discrimination evidence; they are retained as backup candidates with the
missing evidence stated explicitly.

## 4. Approaches considered

1. **TCR-mimetic CDR grafting onto a minibinder scaffold.** Mimics 4414A's
   P4/P5 contacts, but requires scaffold matching, graft optimization, and
   retains a narrow, low-affinity TCR-like interface. Rejected as the primary
   approach.
2. **RFdiffusion + ProteinMPNN binder design.** Established stack available on
   BT1054, but RFD4-Proteina reports higher protein-binding clustered pass
   rates and has demonstrated pMHC binders with >100-fold specificity in the
   supplied paper. Rejected in favor of RFD4-Proteina as the core generator;
   ProteinMPNN remains an optional sequence-rescue tool.
3. **RFD4-Proteina on the 9LLU pMHC conformation with AF3 and PyRosetta
   validation.** Chosen. It directly conditions on the target complex, uses
   peptide hotspots to enforce mutation-focused recognition, and can generate
   both binder backbone and sequence in one campaign. AF3 is already installed
   on BT1054 and the project has an established single-sequence AF3 workflow.
4. **RFD4-Proteina only on the apo 21GJ conformation.** Useful as a control for
   peptide flexibility, but the 9LLU conformation displays the P5 Glu geometry
   associated with TCR recognition. Chosen as an optional secondary campaign,
   not the primary target.

## 5. Chosen campaign design

### RFD4-Proteina inputs

Each design problem is a YAML condition spec that keeps HLA-A*02:01 (A), β2m (B),
and MT peptide (C) with one rigid internal-coordinate group over target
backbone atoms, full target sequence conditioning, and atom-level peptide
hotspots. Side chains and global target pose remain free. The binder is an
expandable new chain of length 55–90.

- **Arm A (specificity-first):** hotspots at P4 Asp and P5 Glu only.
- **Arm B (affinity tradeoff):** hotspots at P4 Asp, P5 Glu, and P8 Glu.
- **Optional Arm C (conformation control):** Arm A hotspots on 21GJ.

### Sampling plan

- Smoke: 2 designs, `low/front_loaded`, `batch_size=1`, seed 101.
- Production Arm A: 160 designs = 5 batches of 32, seeds 201–205,
  `medium/front_loaded`.
- Production Arm B: 64 designs = 2 batches of 32, seeds 301–302,
  `medium/front_loaded`.
- Optional Arm C: 48 designs = 2 batches of 24, seeds 401–402.
- All runs use `compile_lengths=null`, `save_chain_of_interest=true`, and
  non-oracle metrics only (`design`, `hotspot_conditioning`,
  `interchain_interactions`). No OpenFold3/AF3 oracle container is required.

### Validation funnel

1. Parse RFD4 outputs, verify target preservation, extract binder sequence,
   hotspot contacts, clashes, and sequence properties.
2. Deduplicate and cluster; select up to 40 diverse candidates for AF3-MT.
3. Run AF3-MT initially with 3 seeds (11, 37, 71), one diffusion sample per
   seed, sequence-only inputs with empty MSA/templates.
4. Run AF3-WT only for MT screen passers. Compare interface metrics, hotspot
   contact loss, and peptide contacts.
5. Rescore MT and WT models with PyRosetta and run sequence developability.
6. Rank, cluster, select 12 candidates, and run 5-seed AF3 confirmation on the
   top 8 before final handoff.

## 6. Constraints and risks

- **BT1054 constraints:** NVIDIA A40-16Q 16 GB; RFD4-Proteina smoke test
  passed, but larger complexes may OOM. Start at `batch_size=1`, no compile
  warm-up, and stop/adjust if memory fails.
- **Oracle gap:** RFD4's built-in AF3/OF3 refolding oracle is unavailable.
  AF3 and PyRosetta from the project environments are the independent
  validation path.
- **Low generation yield:** pMHC interfaces are small. Two hotspot arms and
  ≥160 primary attempts reduce dependence on a single campaign; selection is
  cluster-aware.
- **Peptide conformational change:** designing only on 9LLU may favor the bound
  P5 Glu conformation. The optional 21GJ arm tests robustness.
- **HLA-only binders:** hotspot conditioning alone does not guarantee
  selectivity. Explicit P4/P5 contact requirements and WT counter-screening
  reject candidates that bind only the shared HLA surface.
- **AF3 is not affinity:** confidence and contact differences prioritize
  candidates; experimental binding and specificity measurements remain
  necessary.

## 7. What is left to the builder

The implementation plan turns this design into scripts, condition specs,
generation batches, AF3 inputs/QC, PyRosetta rescoring, ranking, and a final
handoff package. No mutation of existing TCR files or user-owned changes is
part of the work.
