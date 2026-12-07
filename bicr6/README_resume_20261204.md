# BICR6 arm — resume notes (2026-12-04 ~22:40–23:10 EST)
Verified (re-derived on the box, not taken from README.md):
- Truth = Level 3 treated well − mean of 13 DMSO wells, per gene, on the 11,923 l1000-decoder genes: recomputed from
  l3_trtcp/l3_ctl npz, max abs diff 2.3e-6 vs bicr6_truth_l1000_level3.npz. All 350 signatures are single-well (nsample=1).
- Decoder scale: l1000 bn0 running mean of the baseline-expression input 7.73 (var 7.52); BICR6 Level 3 DMSO overall mean 7.05,
  range 0–15 (log2 Q2NORM). MDG SD 0.354 vs median truth SD 0.298; r(MDG, mean BICR6 delta) = 0.41. Consistent with Level 3 log2.
- Correction to README.md: decoder gene order is NOT the GCTX row order (index not monotone); mapping is by symbol, so harmless.
- Prompt skeleton byte-matches the card and the A6 prompts (no <bos> in text; server adds it, same as validated A6).
- SMILES: LINCS compoundinfo canonical_smiles is aromatic but not RDKit order (3/10 primary identical). Amendment 7a switches to
  RDKit canonical aromatic: prompts_bicr6_rdkit.jsonl (build_prompts_rdkit.py, decoder_fix/rdkit_venv). Completions:
  completions_bicr6_rdkit.jsonl (PC: C:\Users\lacha\cellgemma-two-arm\bicr6\). Gate draw 0: 10/10 EOS.
- Scorers: score_bicr6_rdkit.py (primary, = score_bicr6.py with the rdkit prompt file), score_bicr6_secondary.py
  (dedup+clamp, Spearman rank agreement, sign-flip fraction), decoder_l1000_np_dedup_clamp.py.
Assumptions not verified: drug-name casing (LINCS lowercase), "10.0 uM" string, BICR6 absent from training (A7 prior statement).
