# BICR6 L1000 arm (Amendment 7) — prep notes (2026-12-04 ~22:00 EST)
- Decoder: HF google/cellgemma-e4b decoders/l1000/{config.json,mean_delta_global.json,model.safetensors}, fetched with plain
  https resolve URLs (same files the card's load_decoder() pulls). Same architecture as tahoe (input_dim 12, hidden 32x3).
- Gene space: 11,923 genes (mean_delta_global keys), in exact LINCS GCTX row order (protein-coding subset of 12,328).
- Scale: Level 3 log2 Q2NORM, untransformed. Evidence: decoder BN running mean of baseline input 7.73 (SD 2.74) vs BICR6
  Level 3 responsive-gene control mean 7.64; MDG correlates r = 0.41 with BICR6's own mean (treated - DMSO) Level 3 delta;
  report Table M.4: L1000 has no pseudobulk/depth normalisation, DEG threshold |LFC| >= 2.0.
- Prompt: card skeleton unchanged (Source / Mean Global / Drug name / SMILES / Concentration). No L1000-specific template in
  the card. Drug name casing (LINCS lowercase) and concentration string are assumptions.
- Data: instinfo_bicr6.tsv (BICR6 rows of instinfo_beta), l3_trtcp_bicr6.npz (350 wells), l3_ctl_bicr6.npz (13 DMSO wells).
- Files: build_bicr6.py, decoder_l1000_np.py (self-check vs frozen tahoe decoder_np: max diff 0.0), run_bicr6.py (copy of
  a6 runner), score_bicr6.py (copy of a6 scorer logic). PC folder: C:\Users\lacha\cellgemma-two-arm\bicr6\
