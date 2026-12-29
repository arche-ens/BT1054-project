# p53 Y220D-HLA-A*02:01 binder analysis notes

- Production RFD4-Proteina runs: Arm A seeds 201-205 (160 designs), Arm B seeds 301-302 (64 designs), plus 2 smoke designs (seed 101). All 224 production runs completed with 32/32 generated CIFs per seed.
- `bin/binder_rfd4_summary.py` parsed 226 generated CIFs, accepted 203 as structurally valid, found 160 strict P4+P5 hotspot designs, deduplicated to 154, and selected 36 for AF3 screening (24 Arm A, 12 Arm B).
- Optional Arm C (21GJ conformation-control arm, seeds 401-402) was skipped due to remaining GPU time after the primary campaign; the 21GJ condition spec and prepared CIF remain available for future work.
- AF3 screen seed set: 11,37,71 (single-sequence empty-MSA mode, one diffusion sample per seed). Confirmation seed set: 11,23,37,53,71.

- Validation protocol: empty-MSA AF3 pilot failed to fold pMHC (HLA pLDDT ~39); final validation used target-templated AF3 rescue (`binder/af3_template/`, templates for target A/B/C only; binder untemplated). Final panel has one Tier B backup (`B_s301_r06`) with explicit WT cross-reactivity caveat; no Tier A candidate.
