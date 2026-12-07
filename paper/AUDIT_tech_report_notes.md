# Technical report vs §4.2 — reading notes (2026-12-06)

Source: E. Wang, P. Mahmoudieh, et al., *Predicting Transcriptional Responses to Diverse Perturbations with CellGemma*, dated 2026-12-01 on the PDF. Downloaded 2026-12-06 to `paper/refs/cellgemma-report.pdf` (18.0 MB) from
https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf; text extraction `paper/refs/cellgemma-report.txt` (pdftotext -layout).
DeepMind model page: https://deepmind.google/models/gemma/cellgemma/ (not fetched here; cited as a documentation surface).

Quotes below are copied from the extracted text; section ids are the report's own (M.*, A.*, numbered Results/Discussion sections).

## 1. In-silico compound screening / ranking compounds

The report **does** rank compounds, but never against measured per-compound truth on a biological axis.

- Abstract: "we performed virtual genome-wide gene knockdown and 15,000-compound screens to prioritize candidate modulators of GPNMB, a tumor-associated antigen. Prospective testing of perturbations absent from the training and evaluation data identified compounds that increased surface GPNMB expression and enhanced GPNMB CAR T cell killing, with effects varying across cell lines."
- §M.4.1: "For each perturbation 𝑝 (gene knockdown or small molecule) in cell line ℓ, we computed the mean 𝜇 and standard deviation 𝜎 of predicted GPNMB log-fold change (LFC) across the 𝑀 = 10 repeats and defined the standardized replicate-consistency 𝑍-score … Ranking perturbations within each cell line defines per-line induction ranks 𝑟 … aggregated across the thyroid panel into each target gene's best rank (𝑟KD) and each filtered compound's worst-line consensus rank (𝑟Drug). Surviving compounds were mapped to their annotated protein targets and scored for target–drug concordance (𝑆comb) as the − log10 harmonic mean of their normalized genetic and post-filter compound ranks."
- §3: "ranked the remaining compounds by a target–drug concordance score across the three thyroid lines … nominated NVP-BHG712 (annotated target EPHA2, concordance rank #1)."
- §5 Conclusion: "In a prospective validation study, interventions selected from ranked model output were confirmed experimentally."

**Consequence for our novelty claim.** It is no longer accurate to say compound ranking is unexamined. What is still unpublished is a *compound-level correlation of a predicted score against measured per-compound truth* on a signature axis across a full plate. The report's ranking is (i) single-gene readout (GPNMB LFC), (ii) validated prospectively in the wet lab on five compounds, (iii) never scored as rank agreement against a measured transcriptomic ranking. Narrow §4.2 to that.

## 2. Generation length, EOS/stop, truncation, repeats, temperature

- §M.1.2 (end): "For evaluation, we run inference with CellGemma using stochastic temperature sampling (𝑇 = 0.7)." (matches our sampler)
- §M.4.1: "𝑀 = 10 repeats per perturbation at 𝑇 = 0.7."
- Table A.3 / §A.3.1: "Both autoregressive models are evaluated at **1,000 generated gene slots**." and "CellGemma and C2S-Scale 27B are autoregressive; both are evaluated at 1,000 generated gene slots, so their cost differs only by network size."
- §M.1.1: the residual sequence is "a signed, alternating Residual Response Sequence of **variable length** determined by the number of responsive differential shifts."
- §4 Discussion (limitations): "The **truncated residual representation** also limits continuous ranking across genes outside the generated sequence, contributing to trade-offs on threshold-free evaluation metrics (Section 2.2)."
- Searches for "EOS", "end-of-sequence", "stop token", "termination", "max_new_tokens" return **no hits** in the report text.

**Consequence.** The report evaluates at a fixed gene-slot budget (1,000), so the question "does the model emit a stop token, and how often?" never arises in it. The model card is the only surface that specifies the stop behaviour (`<turn|>`/EOS, `max_new_tokens = 8192`) and it reports no EOS frequency. Reframe our silent-failure novelty as: *stop behaviour is specified but its frequency is never reported, and the report's fixed-slot evaluation protocol sidesteps it entirely.*

## 3. Training coverage / cancer lines / immune / tissue limitations

- §4 Discussion: "The population priors used by CellGemma **depend on training coverage**, and predictions for unseen perturbations and contexts may rely on **less informative priors** (Section M.1.1). … Moreover, **training data are concentrated in cancer cell lines and immune cells, leaving broader tissue and disease generalization insufficiently characterized.** The prospective experiments were conducted in established tumor cell lines, leaving activity in more complex tumor and immune environments to be established."
- §1/§2: "spanning 235 cell lines across 20 tissues and disease states. This coverage extends across the translational spectrum, from controlled in vitro cancer cell lines and ex vivo primary human immune cells to in vivo patient tumor biopsies."
- §M.2.3 split 1: "Unseen Cell Lines and Lineages: entire cell lines or primary tissues are withheld to evaluate zero-shot transfer to unobserved cellular backgrounds."

**Consequence.** This is the strongest documentation of a coverage limitation anywhere in the Google materials, and §4.2 must acknowledge it. It is still *degraded accuracy* language ("less informative priors", "insufficiently characterized"), not a statement that generation may fail to terminate, and it offers no warning signal or screen. Our contribution narrows to: the coverage limitation is documented; the **failure mode it produces on this serving stack (non-termination with a well-formed partial list) is not**.

## 4. L1000 gene space (978 landmarks vs inferred)

- §M.2.1: "LINCS L1000. A bulk Connectivity Map (CMap) resource … The assay measures a **reduced-representation landmark gene space with computationally inferred full transcriptomes**, annotated by compound, dose, treatment duration, and cell line, and paired with plate-matched vehicle controls."
- §A.3.2: "whereas on **reduced-representation L1000 profiles (978 dense landmark transcripts)** symmetric MSE is slightly higher (0.408 vs. 0.375 on unseen pairs)."
- Table M.4: LINCS L1000 — pseudobulk 𝑘 "–", target library depth "–", DEG selection threshold "|LFC| ≥ 2.0".
- §2.2: "experimental signal ceilings vary across datasets (from 0.59 on L1000 to 0.98 on Norman)".

**Consequence (audit A3, NOT resolved here).** The report's L1000 handling is explicitly in the 978-landmark space. Our BICR6 truth and scoring use the Level-3 **inferred 12,328-gene space** (`two_arm/PROTOCOL.md` §A9: "Level 3 (log2 quantile-normalized, inferred 12,328-gene space)"). The ranking ρ = 0.208 is therefore computed on a gene space that includes ~11,350 inferred genes. A landmark-only (978-gene) re-scoring is a required sensitivity analysis; it is **not run in this pass**.

## 5. BICR6 / held-out L1000 plates or lines

- No hit for "BICR" anywhere in the report. No list of held-out L1000 cell lines or plates appears in the text or supplementary tables we extracted; the L1000 evaluation settings reported are generic ("Unseen pert./cell", "Unseen pert.", "Unseen cell line" — Tables A.9–A.20).
- §M.2.3 + Cross-Dataset Holdout Harmonization: "Any entity held out in one screen is reassigned from train to test in all other screens where assayed."
- §M.2.1 lists LINCS L1000 as one of the ten **fine-tuning** datasets.

**Consequence (audit A2).** The report confirms L1000 is a fine-tuning corpus and does not disclose which L1000 lines/plates were withheld. We cannot establish that BICR6 (or plate ASG002_BICR6_24H_X1_B35) was held out, so the ranking result may be measured partly in-distribution. This must be stated in §3.1/§4.1, listed under "Not ruled out", and added as an open question.

## 6. Rank-based Source invariance to sequencing depth

- §M.1.1: "The top-𝐾source expressed genes (𝐾source = 1,000) are concatenated into a space-separated sequence of dedicated gene tokens … This **rank-based formulation captures the cell's baseline transcriptional identity while remaining invariant to absolute sequencing depth.**"
- Table M.4: Tahoe-100M — pseudobulk 𝑘 = **20**, target library depth **1,543**, DEG threshold Wilcoxon ≥ 4.2. (SciPlex 3: 𝑘 = 10, 1,063; EmeraldBay: 𝑘 = 20, 1,988.)
- §M.2.2: "Aggregated pseudobulk expression vectors are normalized for sequencing depth variations by scaling total counts per profile to a target library size 𝑆 (dataset-specific median library size, Table M.4), followed by a natural log(1 + 𝑥) transformation."
- §M.1.3: "a separate reconstruction decoder is trained independently for each dataset (and for each cell line within the genome-scale Nadig & Replogle Perturb-seq CRISPRi screens) strictly on its respective training partition."
- §M.1.3 feature vector: "four sequence-level DEG features (directional sign +1 or −1, predicted rank position 𝑟𝑔, and total predicted DEG counts 𝑁up, 𝑁down)".

**Consequences.**
- Our 1,543 scale factor and 𝑘 = 20 pseudobulking are now **confirmed by the report** for Tahoe-100M, not a project guess (§2.3 should say so).
- Scale factor cannot be an alternative explanation for non-termination via the Source itself: the Source is rank-only and depth-invariant by construction, and our `renorm_curve` control is the empirical twin of this (rank-preserving map ⇒ byte-identical Source). The remaining route by which preprocessing can matter is any transform that **changes rank order** (or the top-1,000 membership), plus the Mean Global field, which is built from `max(0, ctrl + Δ̄)` and is scale-dependent. Open question 5 should be narrowed to rank-order-changing transforms (E7).
- Decoder input features include predicted rank position and 𝑁up/𝑁down counts, so an over-long (capped) list changes decoder features as well as adding duplicates — consistent with the Cloud dedup guidance we already cite.

## Recommended manuscript wording changes (applied in this pass)

1. §4.2 rewritten: documentation set now = model card [1] + inference docs [11] + Cloud page [12] + **technical report [13]** + **DeepMind model page [14]**; novelty narrowed to compound-level correlation against measured truth; silent-failure framing moved to "stop behaviour specified but never characterised; report evaluates at 1,000 fixed gene slots"; coverage-limitation language acknowledged.
2. §2.3: 1,543 and 𝑘 = 20 attributed to Table M.4 of the report.
3. §2.6: BICR6 scoring space (inferred 12,328) flagged against the report's 978-landmark L1000 handling.
4. §3.1/§4.1/§4.3/§4.6: L1000-is-fine-tuning / BICR6-may-be-in-distribution caveats.
5. §4.3 + open Q5: scale-factor alternative explanation rewritten around the report's depth-invariance statement plus `renorm_curve`.

## Follow-up status (2026-12-06 evening)

- **A3 landmark sensitivity — DONE.** Landmark list from `bicr6/geneinfo_beta.txt` (`feature_space==landmark`, 978; 965 in GENES). Signature ∩ landmarks = 49. PRIMARY ρ = 0.028 (FAIL); SECONDARY ρ = 0.190. Artifacts: `bicr6/fullplate/landmark978/`, `paper/data/landmark978_sensitivity.json`.
- **D3 calibrated DepMap SW 900 draws — DONE.** 24/24 EOS on Q8_0 (Celecoxib/Rapamycin × 12, seed 61); combined with prior 2/2 → 26/26 (Wilson CI 0.87–1.00). Artifacts: `dok_fix/d3_calibrated/`, `paper/data/d3_calibrated_sw900.json`.
- **Full re-derivation of every Fisher/Wilson interval from `master_draws.csv`.** Still deferred (nice-to-have).

