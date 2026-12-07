# Reference verification (manuscript v0.13, 2026-12-06, America/New_York)

Every reference added or rewritten in v0.13 was checked on 2026-12-06 against at least one authoritative registry: author list (first authors), title, venue, year, volume/pages and DOI or arXiv ID. No DOI was typed from memory; each DOI below resolved to the stated title in Crossref or DataCite. Numbers are the v0.13 reference numbers.

| # | Reference | Verified via | Notes |
|---|---|---|---|
| 1–6, 20 | CellGemma model card, Gemma docs, Google Cloud page, technical report, DeepMind page, GGUF and MLX community cards | carried over from v0.12 (pages opened during the work) | ref 4: the local PDF is no longer cited as a repository file |
| 7 | Zhang J et al., Tahoe-100M, bioRxiv 2025 | https://api.crossref.org/works/10.1101/2025.02.20.639398 | 32 authors; posted 2025-02-24 |
| 8 | Subramanian A et al., Cell 171(6):1437–1452.e17 (2017) | https://api.crossref.org/works/10.1016/j.cell.2017.10.049 | |
| 9 | Tabula Sapiens Consortium, Science 376(6594):eabl4896 (2022) | https://api.crossref.org/works/10.1126/science.abl4896 | also the DOI CELLxGENE lists for collection e5f58829-… (dataset 53d208b0-…; `oral_line_search/raw/cxg_collections.json`) |
| 10 | CZI Cell Science Program et al., CZ CELLxGENE Discover, Nucleic Acids Res 53(D1):D886–D900 (2025) | https://api.crossref.org/works/10.1093/nar/gkae1142 | online 2024-11-28 |
| 11 | Easter QT et al., Nat Commun 15:5016 (2024) | https://api.crossref.org/works/10.1038/s41467-024-49037-y | CELLxGENE lists this DOI for the collection "An Integrated Single Cell Atlas of Human Periodontitis" containing dataset 9fcb0b73-… (`cxg_collections.json`) |
| 12 | Qing M et al., eLife 12:e83981 (2023) | GEO GSE211630 `!Series_pubmed_id = 37555396` (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE211630); PubMed esummary 37555396 | GEO series title: "Immune microenvironment and molecular mechanism of oral lichen planus [Single cell RNA-Seq]" |
| 13 | Wiedemann J et al., Cell Rep 42(1):111994 (2023) | https://api.crossref.org/works/10.1016/j.celrep.2023.111994 | CELLxGENE lists this DOI for the collection containing dataset de94c504-… (`cxg_collections.json`) |
| 14 | Choi JH et al., Nat Commun 14:1055 (2023) | GEO GSE181919 `!Series_pubmed_id = 36828832`; PubMed esummary 36828832 | |
| 15 | Zhong L et al., Oral Dis 30(2):172–186 (2024) | PubMed 35950708 (esummary); GEO GSE196296 | **GEO record has no PubMed link.** Attribution rests on an exact match between the GEO series title and the article title, and on overlapping names (GEO contributors Zhong L, Dan H, Wang F, Liu D, Kuang W, Ji N; PubMed authors Zhong L, Wang F, Liu D, Kuang W, Ji N, …) |
| 16 | DepMap, Broad. DepMap 24Q2 Public. Figshare+ (2024) | https://api.datacite.org/dois/10.25452/figshare.plus.25880521.v1 | DepMap asks users to cite the release dataset |
| 17 | GEO GSE324461 (Al-Hebshi N, Moran G, Elhadedy D, et al.) | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE324461 | submitted 2026-03-10; **no publication listed**, so the accession itself is cited; title spelling ("Transcrptomic") as on GEO |
| 18 | Liu Y et al., Int J Oral Sci 15:37 (2023) | GEO GSE224317 `!Series_pubmed_id = 37661238`; PubMed esummary 37661238 | |
| 19 | Saintigny P et al., Cancer Prev Res (Phila) 4(2):218–229 (2011) | GEO GSE26549 `!Series_pubmed_id = 21292635`; PubMed esummary 21292635 | the progression-signature source; confirmed (the brief's "Saintigny et al. 2011 Cancer Prev Res?" is correct) |
| 21 | Holtzman A et al., ICLR 2020 | arXiv API 1904.09751 (comment "Published in ICLR 2020") | |
| 22 | Welleck S et al., ICLR 2020 | arXiv API 1908.04319; https://openreview.net/forum?id=SJeYe0NtvH; https://iclr.cc/virtual_2020/poster_SJeYe0NtvH.html; dblp conf/iclr/WelleckKRDCW20 | |
| 23 | Xu J et al., NeurIPS 2022 | arXiv API 2206.02369 (comment "Accepted by NeurIPS 2022") | volume 35 = NeurIPS 2022 proceedings |
| 24 | Kedzierska KZ et al., Genome Biol 26:101 (2025) | https://api.crossref.org/works/10.1186/s13059-025-03574-x; PubMed 40251685 abstract | text paraphrases the abstract ("could be outperformed by simpler methods") |
| 25 | Ahlmann-Eltze C, Huber W, Anders S, Nat Methods 22(8):1657–1661 (2025) | https://api.crossref.org/works/10.1038/s41592-025-02772-6 | text paraphrases the title |
| 26 | Csendes G et al., BMC Genomics 26:393 (2025) | https://api.crossref.org/works/10.1186/s12864-025-11600-2; PubMed 40269681 abstract | text paraphrases the abstract (mean-of-training-examples baseline outperformed scGPT and scFoundation) |
| 27 | Wenteler A et al., PertEval-scFM, bioRxiv (2024) | https://api.crossref.org/works/10.1101/2024.10.02.616248; https://api.biorxiv.org/details/biorxiv/10.1101/2024.10.02.616248 (v2 2025-05-01; no journal version listed) | cited as the bioRxiv preprint |

## Not added

- LINCS "2020 beta release": cited through the L1000 platform paper [8]; no separate DOI was found or used for the release itself.
- CELLxGENE Census release 2025-11-08: cited through CZ CELLxGENE Discover [10]; no separate release DOI used.
- None of the related-work papers suggested in the brief failed verification, so none was dropped.
