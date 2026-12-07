# Publication-readiness assessment and figure review — CellGemma OOD preprint (manuscript v0.11)

**Subject:** `cwlachap/cellgemma-ranking-ood` @ `831494e`, manuscript draft v0.11, target bioRxiv
**Date:** 2026-12-06
**Prior rounds:** six audit rounds (v0.3, v0.5, v0.8, v0.9, v0.10 repository code review, v0.11 raw-data verification). This document adds the first review of the rendered figures and an overall readiness verdict.

## Context for the reader

The manuscript reports that CellGemma e4b (Google DeepMind's open perturbation-prediction model) fails silently when the baseline `Source:` profile is off its fine-tuning distribution — generation runs to the 8,192-token cap and still returns a well-formed `+GENE/−GENE` list with no warning — and that Source construction convention, not biology, governs the failure. Primary tissue capped in 189 of 201 draws; the same cell line capped 0/8 built from DepMap bulk and terminated 24/24 after Tahoe platform calibration (Fisher p = 9.5e-8). A secondary finding reports weak compound-ranking signal on one LINCS L1000 plate (PRIMARY Spearman rho = 0.208), extensively caveated.

As of round 6 the primary finding is independently verified at every layer the public repository permits: raw completion records, the per-draw table, the tau association under six Source-set definitions, and both cross-dose validity oracles. Only the decoder-dependent prediction side of the ranking arm remains unverifiable, because the ExpressionDecoder weights are third-party and not redistributable.

---

## Part 1 — Readiness verdict

**Substantively ready. Mechanically not. The gap is roughly a day of work plus one optional overnight run.**

### 1.1 Hard blockers (hours of work, no science involved)

1. **Seven of fourteen references are bracketed placeholders.** Refs 4–10 read "citation to be verified": Tabula Sapiens, Tahoe-100M, LINCS L1000 / CMap, CZ CELLxGENE Census, DepMap 24Q2, the GSE26549 progression-signature paper, and the GEO accession papers (GSE211630, GSE181919, GSE196296, GSE324461, GSE224317, periodontitis meta-atlas). A preprint cannot be deposited in this state.
2. **Correspondence is `[email TBD — awaiting author]`** and the archive DOI is a placeholder.
3. **Stale figure files.** `paper/figures/` contains both numbering schemes: `Fig2_termination_by_baseline`, `Fig3_length_and_duplication`, `Fig4_composition_axis` and `Fig5_rescue_attempts` are leftovers from before the renumbering, alongside the current `Fig3_termination_by_baseline`, `Fig4_length_and_duplication`, `Fig5_composition_and_convention` and `Fig6_rescue_attempts`. Whoever assembles the submission will eventually attach the wrong file. Delete the old ones.
4. **PNG/PDF parity is unverified.** Every PNG is dated 19:06 and every current PDF 19:44 — two different runs, with v0.11 edits in between. Confirm the two formats were produced from the same data before submitting either.

### 1.2 The one real scholarly gap

The paper cites only Google's own documentation (refs 1, 11–14) and two community model cards (2–3). Its own References note concedes that no literature on LLM text degeneration or on single-cell foundation-model evaluation is cited, because none was retrieved.

This is the first thing a reviewer will raise. A paper reporting a generation-failure mode in a transcriptomics LLM, with zero engagement with the neural-text-degeneration literature or with the critical literature on zero-shot claims for single-cell foundation models (scGPT, Geneformer and similar), reads as written in isolation. Eight citations and two short paragraphs would fix it, and they would *help*: the degeneration literature gives the capping phenomenon a name and a precedent rather than leaving it as an isolated oddity.

### 1.3 The one experiment worth doing first

The Hugging Face `transformers` control (open question 1; §5's recommended next experiment). Every skeptical reader's first question is whether the reference implementation behaves the same way, and the answer is currently "untested."

A full replication is not needed. What is needed is whether tissue Sources cap under `transformers` `generate()`: three Sources, one drug, ten draws each — thirty generations. Throughput does not matter because the only observable required is whether EOS ever appears. On a 16 GB GPU with ~15.5 GB of BF16 weights this needs offload and will be slow, but it is an overnight run. If tissue caps there too, open question 1 closes and the title claim stops being contingent on llama.cpp. If it does *not* cap, that is more important than anything else in the paper.

### 1.4 An editorial problem

The abstract is **626 words** (manuscript total 15,074), and its Results paragraph delivers three verdicts on the same number: PRIMARY clears its pre-registered bar, is not separable from a magnitude-only predictor, and collapses to 0.028 on landmark-only scoring. Six rounds of audit made the paper more correct and less readable, and the auditor contributed to that.

The consequence is specific: the termination finding is clean, well-powered and now independently verified, but it is packed in beside heavily qualified ranking material where a skimming reader will miss it. Recommendation: cut the abstract to ~250 words, lead with termination and construction convention, state the ranking result once with a single caveat, and let §3.1 carry the detail. Nothing is lost.

### 1.5 Two decisions only the author can make

- **Affiliation.** Changed between drafts from "UNC Adams School of Dentistry, University of North Carolina at Chapel Hill" to "Independent researcher; no institutional affiliation." Accurate if no institutional resources or data were used. Worth confirming as deliberate rather than an artifact of the front-matter rewrite, since a preprint is a CV line and some institutions expect disclosure of outside scholarly work.
- **Whether to wait.** With references fixed the paper is defensible tonight. Abstract cut: one hour. Related-work paragraphs: an afternoon. `transformers` spot-check: one night. Two days converts "defensible" into "hard to dismiss."

---

## Part 2 — Figure review (first pass over rendered output)

All eight current figures were opened and checked against their legends, the manuscript text and the underlying data.

**Headline: accuracy is excellent.** Every value cross-checkable against the text or the verified data matched. No figure contradicts the manuscript on substance. Panel A of Figure 4 is a particularly effective visual — the bimodality is unmistakable and the 11-token draw is visible as an isolated bar. Figure 5D and Figure 8 both make their arguments visually without needing the caption.

Every defect below is cosmetic or a labelling issue. None invalidates a result.

### 2.1 Text collisions and clipping (render defects)

| Figure | Defect |
|---|---|
| Fig 2A | An annotation leader line strikes through the in-panel text "Spearman ρ = 0.208, n = 119" |
| Fig 2B | The red "permutation-null 95th pct." legend text overlaps the y-axis row label "Cross-dose oracle (measured, n = 113)" |
| Fig 4A | The legend entry "terminated (EOS), n=2799" is overlapped by a histogram bar; the "8,192 cap" annotation overlaps the red bar |
| Fig 5A | The labels "Tahoe 47-line median" and "SW 900 6/6" overlap each other; "DOK (Tahoe cal.) 0/2" sits on the axis line and is partially clipped |
| Fig 6A | The legend box overlaps the "SW 900, E1 batch" and "SW 900, E3 batch" rows and their confidence intervals |
| Fig 7 | Panel titles collide with adjacent panel letters: "SW 900, off-distribution input" runs into **B**, and "Hs 766T, in-distribution input" runs into **D** |

### 2.2 Labelling and consistency

1. **Fig 2D axis says "Pearson r"; the legend and §2.9 say "Pearson Δ".** Given how much confusion that metric's definition already caused across audit rounds, the figure should use the defined term.
2. **Fig 1 contradicts itself within one box.** The red panel states "no `<turn|>`/EOS; ends only at the 8,192-token cap" and then, two bullets later, "oral identity test (E1): 41/42 draws capped." One draw did terminate. Change the first bullet to "essentially never emits `<turn|>`/EOS".
3. **Fig 1's three medians invite an invalid subtraction.** The box gives "median 4095 signed genes, 1153 of them repeats (range 699–1411)", but §3.2.3 gives median distinct genes as 2,934. 4095 − 1153 = 2,942, not 2,934. Both are correct: these are three independent medians, and because the signed-gene count per capped draw varies (2,654–4,096, verified) the medians do not subtract. Either label them explicitly as independent medians or quote a single representative draw. This is the same phenomenon as the round-5 "repeats = 4,096 − distinct" finding, surfacing in the schematic.
4. **Fig 5C displays only ρ = 0.47.** The text now reports 0.35–0.49 across Source-set definitions and prefers the pooled 0.35. The panel or its legend should signal that 0.47 is one of several defensible values.
5. **Fig 4B's group sizes do not sum to the stated total.** n = 2,729 + 318 + 189 + 12 = 3,248, against 3,457 standard-protocol draws. The missing 209 are the "other Sources" shown in panel D (external bulk, patient, hybrids, variants), and panel D's three groups do reconcile exactly (3,047 + 201 + 209 = 3,457). Panel B's caption should say it excludes that class.
6. **Fig 7A's curve peaks visibly above the MDG reference line** (~0.406 vs 0.382 at N = 100), which on its own implies the prefix beats the prior. The text explains that the paired per-drug median difference is −0.030; the legend should carry one clause so the panel is not misread in isolation.

### 2.3 Verified correct in the figures

Fig 2: panel B comparator values 0.208 / 0.306 / 0.051 / 0.129 / 0.383 with bootstrap CIs and the null markers; panel C's 10-compound diamond at 0.479 against its own null p95 at 0.552, median curve flattening near 0.21; panel D's 85/119 and medians 0.100 vs 0.091 with points lying on the identity line, which visually supports the "thin" framing. Fig 3: panel A's 6/6 and the per-profile 0/6 bars with Wilson intervals and both Fisher p-values; panel B's group rates including 2,063/2,064, 178/448 and 26/26; panel C's 14 drugs with the E1 tissue overlays (1/21, 0/21). Fig 4: panel B medians 10 / 1,598 / 1,111 / 2; panel C's unique-gene accumulation ending at 2,700–3,300 with SW 900 stopping near 330; panel D's three-group reconciliation. Fig 5: panel A's composition ranges (ribosomal to ~31%, MT to ~9%, GSE211630 at 0% MT); panels B and C's rho = 0.02 and 0.47; panel D's five distributions and the 0/47, 0/47, 36/47, 0/47, 17/47 counts. Fig 6: panel A's complete E3 and E4 breakdown, every cell matching the text (ribo 0/8 + 2/2, MT 1/8 + 1/2, both 0/8 + 0/2, down-weighted 0/7 + 0/2, pb_k10 0/24, pb_k50 4/24, requant 1/24, renorm 1/24, combo 1/24); panel B's 12 tissue stops against 22 anchors including both the 11-token and the 6,454-token outliers; panel C's 0.17–0.28 band against 0.847 and 0.521. Fig 7: ceiling 0.475, MDG 0.382, full-length 0.237, residual-r ceiling 0.208 and full 0.073, Hs 766T MDG 0.396 and EOS full-length 0.119 against capped 0.164. Fig 8: every sweep point matches `lambda_sweep_both_spaces.csv` (decoder 0.306 → 0.231 → 0.224 → ~0.18 at λ = 0.5 → 0.208; landmark 0.190 → 0.065 → 0.025 → ~0.03), with the null line correctly showing the decoder curve above it throughout and the landmark curve below it from λ = 0.05.

---

## Part 3 — Recommended order of operations

1. Delete the four stale figure files; regenerate PNG and PDF in one run and confirm parity.
2. Fill the seven reference placeholders, the correspondence address and the DOI field.
3. Fix the six render collisions and the Fig 2D axis label; fix the Fig 1 "no EOS" bullet and the three-medians presentation.
4. Cut the abstract to ~250 words, leading with termination and convention.
5. Add a short related-work paragraph with citations to the text-degeneration and single-cell foundation-model evaluation literature.
6. Add the legend notes: Fig 5C's rho range, Fig 4B's excluded class, Fig 7A's paired-difference caveat.
7. Optional but high value: the overnight `transformers` termination spot-check.
8. Confirm the affiliation decision.

Items 1–3 are mandatory. Items 4–6 take an afternoon and materially improve how the paper lands. Item 7 is the only one that could change a conclusion.

## External sources used across all rounds

- CellGemma, DeepMind model page: https://deepmind.google/models/gemma/cellgemma/
- CellGemma technical report: https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf
- google/cellgemma-e4b model card: https://huggingface.co/google/cellgemma-e4b
- Repository reviewed: https://github.com/cwlachap/cellgemma-ranking-ood @ 831494e
