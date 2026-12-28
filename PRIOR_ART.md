# PRIOR_ART.md — Gate 0 & Gate 4 Prior-Art and Clinical-Trial Audit

- **Project:** BrightBurrow Labs Discovery D05 — *Pan-Pediatric Tumor-Specific Splice-Isoform & Surfaceome Immunotherapy Target Atlas (CAR-T / ADC / TCR)*
- **Gate 0 Landscape Audit Completed (UTC):** `2026-12-28T07:38:00Z`
- **Gate 4 41-Candidate Deep Audit Completed (UTC):** `2026-12-28T08:06:00Z`
- **Machine-Readable Exclusion Blacklist:** [known_pediatric_surface_targets.json](data/known_pediatric_surface_targets.json) (`76` Tier A + `35` Tier B = `111` total cataloged genes post-Gate 4 synchronization)
- **Machine-Readable Candidate Audit:** [gate4_candidate_audit.json](data/gate4_candidate_audit.json) (`41` Phase-2 candidates)
- **Scope Decision:** **`NARROW` (cite prior art & isolate distinct contribution)**

> **Database Attribution & Terms of Use Notice:** This audit queries **PubMed / NCBI E-utilities** ([disclaimer](https://pubmed.ncbi.nlm.nih.gov/disclaimer/), [policies](https://www.ncbi.nlm.nih.gov/home/about/policies/)), **ClinicalTrials.gov API v2** ([clinicaltrials.gov](https://clinicaltrials.gov/)), **Europe PMC Open Access** ([europepmc.org](https://europepmc.org/)), **OpenAlex** ([help.openalex.org](https://help.openalex.org/)), **Zenodo**, **arXiv**, **CrossRef**, **bioRxiv**, and **Hexagon**. Always verify individual article licenses before reusing text or figures.

---

## 1. Executive Summary & Blacklist Totals

| Audit Metric | Verified Count | Source |
| :--- | :---: | :--- |
| **Tier A — Hard Gene + Isoform Blacklist (Post-Gate 4)** | **76 genes** | Pediatric immunotherapy clinical trials OR flagship CHOP / St. Jude / Stanford / Seattle / NCI / Sorensen / Thomas-Tikhonenko / Okada / Kohanbash papers (including Gate 4 upgrades `IMPG2`, `SLC6A2`, `CADM1`, `PTK7`, `ALPL`) |
| **Tier B — Conditional Isoform-Novelty Tier (Post-Gate 4)** | **35 genes** | Adult/early/ECM/single-study targets eligible **ONLY** if a distinct pediatric tumor-restricted ectodomain splice isoform or neo-junction passes Gates 2–4 (including `ADGRG2`, `DCC`, `PANX3`, `UGT3A2`) |
| **Total Cataloged Genes in Exclusion Registry** | **111 genes** | [known_pediatric_surface_targets.json](data/known_pediatric_surface_targets.json) |
| **Unique Verified Pediatric-Eligible Immunotherapy NCT IDs** | **110 NCT IDs** | Filtered from **1,331** unique pediatric-eligible studies retrieved via ClinicalTrials.gov API v2 |
| **Unique Verified PubMed / EPMC Citations in Registry** | **96 PMIDs** | Screened across **1,767+** unique PubMed abstracts (`1,343` Gate 0 + `424` Gate 4) + **23** Europe PMC OA full-text manuscripts |
| **Competing 2021–2026 Flagship Splicing / Surfaceome Atlases** | **10 platforms** | CSE-Miner (2024), TAPESTRY (2026), Sehgal NRCAM (2025), Naqvi/Rokita CLK1 (2026), Kwok Nature (2025), SNAF (2024), Nejo (2024), IRIS (2023), ImmunoTar (2025), SpliceMutr/ISOTOPE/TCASIA (2021–2026) |

---

## 2. Multi-Venue Pre-Work & Pre-Publish Gate Scan

### 2.1 Zenodo (v1 Publication Date + Concept ID)
Scanned at `2026-12-28T07:22:32Z` across queries `"pediatric cancer surfaceome immunotherapy splicing"`, `"pediatric alternative splicing CAR-T isoform ectodomain"`, and `"OpenPedCan PBTA alternative splicing immunotherapy"` (42 records inspected):

| Title | Authors | Concept ID | v1 Date (Version DOI) | Relevance / Verdict |
| :--- | :--- | :---: | :--- | :--- |
| *d3b-center/pbta-splicing: v1.0.0* | Ammar S. Naqvi, Jo Lynne Rokita et al. | `13362856` | `2024-08-22` (`10.5281/zenodo.13362857`) | Pediatric CNS splicing repo accompanying Naqvi et al. 2026 (`PMID:41908886`); CNS-only, kinase focus |
| *Source code and supporting data for TCASIA* | Jian-Guo Zhou | `23095793` | `2026-10-02` (`10.5281/zenodo.23095794`) | Adult ICB splicing biomarker atlas (`PMID:42843924`) |
| *Single-Cell Mapping of Alternative Splicing Linked to Checkpoint Immunotherapy Response* | Jieyi Xiong, Diether Lambrechts | `15848593` | `2026-07-09` (`10.5281/zenodo.15848594`) | Adult ICB single-cell atlas |
| *SUPPA 2.2* | Juan L. Trincado, Eduardo Eyras et al. | `1173726` | `2018-02-15` (`10.5281/zenodo.1173727`) | General splicing quantification tool |
| *Pan-cancer splicing landscape identifies SLK* | Yue Hu | `14029616` | `2024-11-03` (`10.5281/zenodo.14029617`) | Adult TCGA metastasis study |

**Verdict:** Zero Zenodo deposits replicate a pan-pediatric (solid + CNS + heme) 54-tissue Dual-GTEx + 3D ESMFold/AFDB + 16-HLA patient T1K co-occurrence splice-isoform target atlas.

### 2.2 arXiv
- **TAPESTRY: an interactive resource for exploring tumor-enriched splice junctions in pediatric brain tumors** — Patricia J. Sullivan, Ryan J. Corbett, Chao Di, Alex Sickler, Aylar Babaei, Meghali Goswami, Jo Lynne Rokita | `2026-10-22` | `arXiv:2610.31816` | DOI: `10.48550/arxiv.2610.31816` (also AACR Pediatric 2026 Abstract B006, `2026-09-22`). Dissected verbatim in Section 3.2.

### 2.3 Hexagon (`hexagonmath.org`)
- Audited at `2026-12-28T07:24:00Z` (`site:hexagonmath.org "pediatric" OR "surfaceome" OR "splicing"`). **0** matching biomedical/pediatric-oncology papers found.

### 2.4 OpenAlex, bioRxiv & CrossRef
Audited at `2026-12-28T07:22Z–08:06Z`. Key competing preprints/articles integrated into the exclusion registry include `TAPESTRY` (`10.48550/arxiv.2610.31816`), Moranzoni & Olsen (*bioRxiv* `2026-08-22`, `10.64898/2026.08.21.746142`, conceptual HER2 review), Ang & Thomas-Tikhonenko (*bioRxiv* `2026-01-26`, `PMID:41648131`, `P2RX5`), Bhatia & Lee (*bioRxiv* `2025-12-11`, `PMID:41415362`, `STEAP1` Ewing CAR-T), Mooney & Sorensen (*Cell Reports* `2026-09-22`, `PMID:42647168`, osteosarcoma surfaceome), and Shraim & Sacan (*Bioinformatics* `2025-03-04`, `PMID:39932005`, ImmunoTar).

---

## 3. Closest Competing 2021–2026 Works (Exact Verbatim Quotes & UTC Timestamps)

Every quote below was programmatically verified verbatim against cached Europe PMC OA full text, PubMed E-utilities JSON abstracts, or OpenAlex API JSON retrieved `2026-12-28T07:22Z–08:06Z`.

### 3.1 CSE-Miner — Shaw, Zhang & Gottschalk (St. Jude, *Nature Communications*, `2024-05-03`)
- **IDs:** `PMID:38702309` | `PMCID:PMC11068777` | `DOI:10.1038/s41467-024-47649-y` | **Retrieved (UTC):** `2026-12-28T07:27:00Z`
- **Verbatim Quote 1** (*Abstract & Results, `PMC11068777`*):
  > *"To identify cancer specific exon targets, here we analyze 1532 RNA-seq datasets from 16 types of pediatric solid and brain tumors for comparison with normal tissues using a newly developed workflow. We find 2933 exons in 157 genes encoding proteins of the surfaceome or matrisome with high cancer specificity either at the gene (n = 148) or the alternatively spliced isoform (n = 9) level."*
- **Verbatim Quote 2** (*Results, `PMC11068777`*):
  > *"Forty-two CSEs were present in the matrisome and surfaceome (AS: 1 [Tier 1], 2 [Tier 2]; gene-level: 13 [Tier 1], 26 [Tier 2]), 68 only in the surfacesome (AS: 2 [Tier 2]; gene-level: 12 [Tier 1], 54 [Tier 2]), and 47 only in the matrisome (AS: 4 [Tier 1]; gene-level: 7 [Tier 1], 36 [Tier 2])."*
- **Verbatim Quote 3** (*Discussion, `PMC11068777`*):
  > *"The vast majority of the CSE targets we identified were due to aberrant expression at the gene level as only 9 targets (COL6A3, FN1, POSTN, TNC, VCAN, NRCAM, FYN, PICALM and CLSTN1) were due to alternative splicing. This may be related to the use of exons defined by Gencode v31 gene models, which limits our ability to find AS targets in novel isoforms. ... Our analysis focuses on identifying CSEs as candidate immunotherapeutic targets themselves rather than on peptides derived from these exons that are presented by MHC molecules."*
- **Differentiation:** CSE-Miner found **0 Tier-1 surfaceome-only AS targets**, performed no 3D ESMFold/AFDB accessibility or N-glycan shielding, and explicitly excluded MHC-I TCR neoantigens.

### 3.2 TAPESTRY — Sullivan, Corbett & Rokita (`arXiv:2610.31816`, `2026-10-22`) & Naqvi & Rokita (*Neuro-Oncology Pediatrics*, `2026`)
- **IDs:** `DOI:10.48550/arxiv.2610.31816` & `PMID:41908886` (`PMC13017157`, `10.1093/neuped/wuag009`) | **Retrieved (UTC):** `2026-12-28T07:27:00Z`
- **Verbatim Quote 1** (*OpenAlex TAPESTRY Abstract*):
  > *"TAPESTRY catalogs 45,430 recurrent TEJs across 19 histologies, identified in 1,962 RNA-seq specimens (including 1,272 independent primary tumors) from the Pediatric Brain Tumor Atlas and compared to four normal brain reference cohorts comprising adult, pediatric, developmental and cell-type-resolved tissue."*
- **Verbatim Quote 2** (*Results, `PMC13017157`*):
  > *"To focus on potentially targetable splice alterations, we restricted this set to functional splice events occurring in kinases, yielding 1129 events."*
- **Differentiation:** Strictly CNS/brain-only (excludes Wilms tumor, osteosarcoma, Ewing sarcoma, neuroblastoma, leukemias), compares only against normal brain (no 54-tissue pan-body GTEx vital-organ p95 audit), no 3D SASA/glycan gating, and no multi-HLA pMHC self-safety filtering.

### 3.3 NRCAM Microexon-Skipped Proteoform — Sehgal, Naqvi & Thomas-Tikhonenko (*Cell Reports*, `2025-08-26`)
- **IDs:** `PMID:40782352` | `PMCID:PMC12456627` | `DOI:10.1016/j.celrep.2025.116099` | **Retrieved (UTC):** `2026-12-28T07:27:00Z`
- **Verbatim Quote** (*Abstract & Results, `PMC12456627`*):
  > *"Bulk and single-nuclei short- and long-read RNA-seq revealed uniform skipping of NRCAM microexons 5 and 19 in virtually every pHGG sample. ... We found that mRNAs encoding the 4 members of the L1-Ig superfamily of CAMs (IgCAMs)—L1CAM itself, NFASC, CHL1, and NRCAM—were among the most profoundly and consistently mis-spliced transcripts."*
- **Differentiation:** Single histology (pHGG), microexon-only, single-gene AF3 comparison (`NRCAM` blacklisted Tier A; `CHL1` flagged Tier B and also killed in D05 Gate 2 via normal neuron skip + postnatal brain leak).

### 3.4 Public Splicing Neoantigens — Kwok, Nejo & Okada (*Nature*, `2025-03`) & Nejo et al. (*Sci Rep*, `2024-03-16`)
- **IDs:** `PMID:39972144` (`10.1038/s41586-024-08552-0`) & `PMID:38493204` (`10.1038/s41598-024-56684-0`) | **Retrieved (UTC):** `2026-12-28T07:28:00Z`
- **Verbatim Quote** (*Discussion, `PMC11903331`, Kwok et al. 2025*):
  > *"Similarly, our study does not investigate surface-bound NJ-derived neoantigens as we found they were difficult to characterize [20]. We focused on neopeptides that bind to HLA-A\*02:01 as a proof-of-concept."*
- **Differentiation:** Adult TCGA cohorts only (0 pediatric tumors), HLA-A\*02:01 proof-of-concept only, and explicitly omitted surface-bound ectodomain isoforms.

### 3.5 SNAF (*Sci Transl Med*, `2024`), IRIS (*PNAS*, `2023`) & ImmunoTar (*Bioinformatics*, `2025`)
- **SNAF** (`PMID:38232136`, `10.1126/scitranslmed.ade2886`): Benchmarked in adult melanoma; lacks pan-pediatric developmental safety and paired 3D SASA/glycan gating.
- **IRIS** (`PMID:37192158`, `10.1073/pnas.2221116120`): Adult neuroendocrine prostate cancer, 2 HLA alleles (`A*02:01`, `A*03:01`).
- **ImmunoTar** (`PMID:39932005`, `PMC11904301`, `10.1093/bioinformatics/btaf060`, Discussion): *"To broaden the range of target selection, future iterations of ImmunoTar could analyze short-read and long-read RNA-sequencing data for tumor-specific splice isoforms, as well as mass-spectrometry data for tumor-specific glycosylated proteins."*

---

## 4. Candidate-Specific Gate 4 Audit & Verbatim Preemptions (41 Phase-2 Genes)

Completed `2026-12-28T08:06:00Z` across ClinicalTrials.gov API v2 (all 41 genes + aliases `GPR64`, `Pannexin 3`), PubMed, Europe PMC OA full text, OpenAlex, Google Patents, MIB Agents FACTOR, and Pediatric Cancer Foundation archives:

### 4.1 Hard Prior-Art Rejects (Promoted to Tier A / Excluded)
1. **`IMPG2` (`ENST00000193391.8`, MB Group 3) — `HARD_REJECT_PREEMPTED`:**
   - Verbatim (`Yang et al., Genome Medicine 2024, PMID:39160595, PMC11331754`): *"NEUROG1 and IMPG2 were expressed by over 90% tumors, making them the most suitable antigen targets for Group 3 medulloblastoma."* Also active preclinical IMPG2-CAR T development (PCF/NYU) + GTEx-absent retinal photoreceptor proteoglycan blind spot.
2. **`SLC6A2` (`NET`, `ENST00000568943.6`, Neuroblastoma) — `HARD_REJECT_CLINICALLY_TARGETED`:**
   - Established clinical target of `131I-MIBG` radiotherapy (`NCT03126916`, DuBois et al. *JCO* 2021 `PMID:34270348`) and `18F-MFBG` PET (`NCT04258592`, `NCT07195500`), plus Gate 2 pediatric cerebellum (`5.43` TPM) and HPA brain IHC kill.
3. **`UGT3A2` (`ENST00000513300.5`, Ewing sarcoma) — `FLAG_PREEMPTED_IN_EWING_IMMUNOTAR2025` + Gate 2 KILL:**
   - Verbatim (`Shraim et al., ImmunoTar 2025, PMID:39932005, PMC11904301`): *"scored in the top scoring bracket, z-score >1, in the Mooney et al. scoring scheme including netrin receptor DDC (DCC), cadherin family member 14 (FAT4), and UDP-glucuronosyltransferase-3A2 (UGT3A2)."* Also killed in Gate 2 by HPA Bone Marrow HSC + GTEx Skin (`11.40` TPM).

### 4.2 Partial Prior-Art & Tier B Conditional Scope Disclosures (Finalists)
- **`PANX3` (`ENST00000284288.3`, Osteosarcoma) — `FLAG_PARTIAL_PRIOR_ART_NON_CLINICAL` (Tier B — Rescued 3D Target Only):**
  - `0` clinical trials and `0` peer-reviewed CAR-T/ADC papers, **but** explicitly cited in three non-clinical prior sources:
    - Verbatim (`Mooney & Sorensen, Cell Reports Sep 2026, PMID:42647168, PMC13671662`): *"For example, pannexin 3 (PANX3) has previously been reported to be enriched in OS. In our data, PANX3 was indeed enriched in many OS PDXs, though its variability across samples may have resulted in it being excluded for further analysis (Data S1)."*
    - Patent prior art: `US11459390B2` / `US20180258149A1` / `CA3018382A1` list `PANX3` as an osteosarcoma CAR target.
    - Conference immunopeptidomics: MIB Agents FACTOR noted `PANX3` alongside `LRRC15` and `SP7`.
  - **Strict Governance Rule:** Discovery D05 does **NOT** claim first nomination of `PANX3` in osteosarcoma; D05's distinct contribution is **3D structural epitope rescue** (`ECL2` 237–267 `clash=7` vs. sterically crowded `ECL1` 61–113 `clash=66`) + dual-GTEx/Treehouse (`66.7%` ext polyA) + explicit osteoblast/growth-plate safety protocol.
- **`ADGRG2` (`ENST00000354791.7`, Wilms Tumor) — `PASS_ISOFORM_AND_INDICATION_NOVEL` (Tier B Gene, Novel Isoform + Indication):**
  - Gene-level `GPR64`/`ADGRG2` is known in Ewing sarcoma (`Nakamura 2022 PMID:35159080`, `Mooney 2024 PMID:37812652`, `Suvarna 2024 PMID:39024100`), with GPCR nanobody `Nb23` precedent; **0** clinical trials and **0** prior studies in **Wilms tumor** or targeting the 89-aa ectodomain skip **`ENST00000354791.7`** (`QDPANLQDELTV`).
- **`DCC` (`ENST00000581580.5`, Medulloblastoma SHH) — `PASS_INDICATION_AND_ISOFORM_NOVEL` (Tier B Gene, Novel Isoform + Indication):**
  - Gene-level `DCC` was mentioned in Ewing sarcoma (`ImmunoTar 2025 PMID:39932005`) and Netrin-1 survival dependence was reported in SHH MB (`Talbot et al., Nat Commun 2025 PMID:40461501`); **0** clinical trials and **0** prior immunotherapy nominations targeting the SHH MB ectodomain splice isoform **`ENST00000581580.5`** (`TTRSITDLSTPM`). Canonical `DCC` (`ENST00000442544.7`) is explicitly excluded in D05 due to HPA normal brain IHC staining.
- **`CHRNA9` (PXA), `PAX7` (Ewing), `AMELX` (ACP), `FGF8` (Wilms), `MAK*` (MB Group 3) — `PASS_CLEAN` (`0` ClinicalTrials.gov hits, `0` prior pediatric CAR-T/ADC/TCR isoform nominations):**
  - Contextual citations maintained in `paper/refs.bib`: `CHRNA9` adult glioma prognostic bioinformatics (`Ma 2024 PMID:38495483`) and cochlear hair-cell biology (`Elgoyhen 1994 PMID:7954834`); `PAX7` EWSR1-mediated IHC expression in Ewing (`Charville 2017 PMID:28643791`, distinct from `PAX7::FOXO1` fusion); `AMELX` odontogenic IHC translation in ACP (`Salih 2024 PMID:39451638`); `FGF8` embryonic nephrogenesis (`Perantoni 2005 PMID:16049111`).
