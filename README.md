# Pan-Pediatric Tumor-Specific Splice-Isoform & Surfaceome Immunotherapy Target Atlas (CAR-T / ADC / TCR)

**BrightBurrow Labs — Discovery D05** | **Release `v1.0.0` (2026-12-28)** | **License:** MIT | **Website:** [brightburrowlabs.com](https://brightburrowlabs.com) | **Contact:** `research@brightburrowlabs.com`

**Zenodo Concept DOI:** [10.5281/zenodo.25719591](https://doi.org/10.5281/zenodo.25719591) | **GitHub:** [github.com/brightburrow/pediatric-surfaceome-splice-atlas](https://github.com/brightburrow/pediatric-surfaceome-splice-atlas)  
*All targets, primers, immunogens, and pMHC candidates in this repository are strictly non-commercial computational hypotheses prioritized for experimental validation (not clinical or medical advice).*

---

## Executive Summary

Pediatric solid and central nervous system (CNS) tumors exhibit ultra-low somatic mutation burdens, limiting classical SNV neoantigen immunotherapies, while conventional whole-gene surfaceome screens discard cell-surface receptors expressed in adult organs. Across **4,124** OpenPedCan v15/v16 RNA-seq biospecimens (**3,224** independent primary/plus patient tissues spanning **57** pediatric cohorts with $n \ge 10$), we executed a pre-registered, exit-code-blocking **5-gate computational discovery and forensic verification pipeline** across **83,960** GENCODE v39 protein-coding isoforms ($\ge 50$ aa):

- **33,573** isoforms cleared the strict **Dual-GTEx Vital-32 safety filter** (`p95 <= 2.0 TPM` and `median <= 1.0 TPM` across all 32 vital organs in both **official GTEx v10** [GENCODE v39, $n=19,788$] and **OpenPedCan harmonized GTEx v16** [GENCODE v39, $n=5,147$], audited across all 54 GTEx tissues, with **GTEx Portal v8 [GENCODE v26]** gene-level concordance audited in `data/blindspot_hpa_gtex_audit.json`).
- **561** cohort-ENST tumor hits entered **Track A1** (Isoform-Switch Ectodomains), **Track A2** (Novel Surfaceome Ectodomains), and **Track B** (16-HLA MHCflurry 2.5.45 Splice-Junction TCR Neoantigens, scanning **45,547,156** unique canonical human 8–11-mer k-mers across **103,783** proteins and rejecting **25,520** exact-self and **8,240** 1-MM cross-reactive pairs), narrowing to **41** unique Phase-2 candidate genes.
- **30 / 41** Phase-2 candidates were **mechanically rejected** across Gate 1 (**12** RSEM 0-split-read phantoms, ribo-D-only artifacts, and paralog/GENCODE shifts), Gate 2 (**15** GTEx-absent retinal/choroid-plexus/bone-marrow blind spots and postnatal pediatric cerebellar/cardiac leaks), and Gate 4 (**3** prior-art/clinical-trial preemptions).
- **7 Primary Finalists** (plus **1** Secondary Conditional target `MAK` pending retinal cilia RNA-seq exclusion and **3** Deferred high-risk-parent loci) survive with Ensembl GRCh38 r113 verified exons, zero-off-target RT-PCR primers (screened across 244,939 transcripts), Colab T4 ESMFold / AlphaFold DB 3D accessibility blueprints, and OpenPedCan v16 T1K patient HLA co-expression coverage.

### Prior-Art Scope Decision: `NARROW`

As audited verbatim in [PRIOR_ART.md](PRIOR_ART.md) (`2026-12-28T08:06:00Z`), flagship 2024–2026 studies already cover gene-level pediatric surfaceomes (CSE-Miner, *Nat Commun* 2024: **0** Tier-1 surfaceome-only AS targets), CNS-only pediatric splice junctions (TAPESTRY, `arXiv:2610.31816`, Oct 2026), pHGG `NRCAM` microexon skipping (Sehgal et al., *Cell Reports* 2025), and adult TCGA HLA-A\*02:01 splicing TCRs (Kwok et al., *Nature* 2025). Discovery D05 deliberately narrows its claim to three unaddressed white-space contributions:
1. **Pan-pediatric transmembrane isoform-switch ectodomains** outside CNS-only and secreted matrisome scopes, evaluated under Dual-GTEx Vital-32 p95 + HPA IHC + fetal/postnatal pediatric developmental safety.
2. **Paired 3D canonical-vs-tumor Colab T4 ESMFold structural gating** (Shrake-Rupley RSA $\ge 0.25$, 6.0 Å CDR probe SASA, scFv steric clashes, 10 Å N-glycan clearance, and domain Cα-RMSD).
3. **Multi-HLA (16-allele) pediatric splice-junction TCR candidates** grounded in MHCflurry 2.5.45 ($\le 100$ nM, $\le 0.5\%$ rank, $\ge 2$–$3$ Hamming MM) and **real OpenPedCan v16 T1K patient HLA co-expression**, paired with transparent negative biophysical QC and 30/41 forensic artifact dissections.

---

## Prioritized Finalist Portfolio (7 Primary Finalists + 1 Secondary Conditional)

| Gene (`ENST`) | Track / Modality | Pediatric Indication ($n$) | Prev $\ge 5$ TPM (Poly-A) | OpenPedCan Med / FC vs Vital Med ($q$) | External Treehouse v25.01 Repl. | Dual-GTEx Vital-32 Max p95 | Key Gate 3 / Structural or T1K HLA Metric | Gate 4 & Mandatory Blind-Spot Caveat |
| :--- | :--- | :--- | :---: | :---: | :--- | :---: | :--- | :--- |
| **`ADGRG2`** (`ENST00000354791.7`) | **A1** Isoform-Switch VHH Nanobody CAR | Wilms tumor ($n=125$) | `56.0%` (`56.0%`) | `5.79` / `40.6x` (`4.28e-17`) | Ext PolyA `61.5%` ($n=13$); RiboD `67.9%` ($n=56$) | `0.65` | `QDPANLQDELTV` RSA `0.416`, pLDDT `69.3`; `16` scFv clashes / `Asn478` `5.0 Å` -> **VHH Track**; `QDP..` SE `23/28` + `9/9` (`0` postnatal normal `SJC>=5`; co-occ. `94/126` SE / `122/124` MXE) | **PASS all 5 Gates** (0 trials; novel Wilms isoform; Ewing gene-level `GPR64` cited: `PMID:35159080`/`37812652`/`39024100`). Male **epididymis/efferent ducts** HPA IHC (non-vital; fertility counseling); PNGaseF control. |
| **`DCC`** (`ENST00000581580.5`) | **A1/A2** Isoform-Switch Neo-Junction CAR-T/ADC | Medulloblastoma, SHH ($n=56$) | `46.4%` (`30.8%`) | `4.13` / `32.6x` (`7.73e-13`) | Ext PolyA `49.2%` ($n=118$); RiboD `74.9%` ($n=199$) | `0.18` | `TTRSITDLSTPM` RSA `0.401`, pLDDT `76.3`, **`56.95 Å` glycan-free**; FNIII-C1 RMSD **`0.109 Å`**; rMATS `A3SS` **`225/243`** (`mean SJC=188.1`) | **PASS all 5 Gates** (0 trials; isoform-switch only). **Oncofetal** (`fetal_brain=8.01` TPM, restrict >2 yr) + **purified brain cells `GSE73721 max=4.28` TPM** + `1` `PedNormalBrain_GSE243682` hit (`SJC=16`) + Testis `p95=7.24`; canonical `DCC` killed by HPA **`Hippocampus=high`**. |
| **`PANX3`** (`ENST00000284288.3`) | **A2** Rescued 3D `ECL2` Whole-Gene CAR-T/ADC | Osteosarcoma ($n=72$) | `87.5%` (`87.5%`) | `84.56` / `423.3x` (`2.54e-14`) | Ext PolyA `66.7%` ($n=147$); RiboD `50.0%` ($n=44$) | `0.62` | **`ECL2`** (`237-267`, clash `7`, RSA `0.326`) rescues crowded **`ECL1`** (clash `66`); opt 15-aa `EFSCSIKTGLLSDET` pLDDT `84.5` | **RESCUED 3D (Passes G2/G3/G5; flags `G1.6` canonical whole-gene & `G4.3` Tier B Prior Art — NOT first nomination):** Cite Mooney 2026 (`PMID:42647168`), `US11459390B2`, & **MIB Agents**. **Osteoblast / growth-plate & skin blind spot.** |
| **`CHRNA9`** (`ENST00000310169.3`) | **A2** Whole-Gene Ectodomain CAR-T/ADC | Pleomorphic xanthoastrocytoma ($n=15$) | `60.0%` (`77.8%`) | `15.30` / `102.7x` (`2.81e-08`) | Pan-glioma `12.1%` ($n=348$, PXA unresolved) | `0.24` | Opt 15-aa `FEDYSNALRPVEDTD`: RSA `0.414`, **pLDDT `91.9`**, `0` clashes, `11.52 Å` to glycan | **PASS G2–G5** (0 trials; rare PXA ext. cohort pending). **Purity caveat (`rho=-0.554, p=0.032` stromal/immune proxy -> verify tumor-cell IHC/scRNA)** + **cochlear hair-cell ototoxicity blind spot**. |
| **`PAX7`** (`ENST00000400661.3`) | **B** Neo-Junction Multi-HLA TCR-T | Ewing sarcoma ($n=12$) | `66.7%` (`75.0%`) | `15.73` / `158.3x` (`8.77e-08`) | Ewing PolyA `88.8%` ($n=89$); RiboD `93.5%` ($n=31$); ERMS `83.9%` ($n=93$) | `0.10` | `9` HLAs (`3-MM`); rMATS `14/14`; **`41.7%` T1K patient co-occ.** (`5/12`); best `SPTPRASCL` `15.0 nM`, `GQYGQSECL` (5+4 junc) | **PASS all 5 Gates** (0 trials; clean). **Skeletal-muscle satellite stem-cell blind spot** (verify isoform silence in primary myoblasts) + fetal brain `3.09` TPM. |
| **`AMELX`** (`ENST00000348912.4`) | **B** Neo-Junction Multi-HLA TCR-T | Adamantinomatous Craniopharyngioma ($n=54$) | `61.1%` (`64.3%`) | `12.53` / `126.3x` (`1.26e-08`) | Craniopharyngioma RiboD `52.3%` ($n=44$) | `0.37` | `7` HLAs (`2-MM`); rMATS **`45/46`** (`0` normal hits); **`48.2%` T1K patient co-occ.** (`26/54`); `FAMPVLTPL` `12.9 nM` | **PASS all 5 Gates** (0 trials; clean). Odontogenic enamel ameloblast blind spot (manageable in older children); IHC protein confirmed (`PMID:39451638`). |
| **`FGF8`** (`ENST00000346714.7`) | **B** Neo-Junction Multi-HLA TCR-T | Wilms tumor ($n=125$) | `61.6%` (`61.6%`) | `6.29` / `63.9x` (`9.66e-17`) | Disjoint RiboD `37.5%` ($n=56$, 0 TARGET); 50/50 split `57.1%/66.1%` | `0.37` | `2` HLAs (`3-MM`); rMATS **`123/126`**; **`18.4%` T1K patient co-occ.** (`23/125`); `AQHVREQSL` `60.0 nM` | **PASS all 5 Gates** (0 trials; clean). Fetal nephrogenesis/midbrain expression (postnatal vital p95 `0.006` TPM, ped. cerebellum `0.00` TPM); **HPA `skeletal_muscle_elevated` gene-level cluster noted** (isoform silent in adult muscle). |
| **`MAK*`** (`ENST00000354489.7`) | **B Secondary Cond.** Retina-Gated TCR-T | Medulloblastoma, Group 3 ($n=53$) | `54.7%` (`75.0%`) | `5.18` / `52.8x` | MB PolyA `35.6%` ($n=118$); RiboD `26.1%` ($n=199$) | `0.35` | `7` HLAs (`2-3 MM`); **`39.6%` T1K patient co-occ.** (`21/53`); `KLEDPQGNL` `27.7 nM`, `LEDPQGNLGSY@A*01:01` | **SECONDARY CONDITIONAL:** HPA Cluster 42 **retinal photoreceptor cilia** (`RP62`) — requires isoform-specific human retina RNA-seq exclusion. |

---

## Honest Negative Biophysical QC Disclosure (Single-Chain Monomer ESMFold pMHC)

To test whether single-chain Colab T4 ESMFold could validate 3D pMHC groove docking for Track B, we folded **7** top peptide–HLA complexes using an N-terminal `(GGGGS)3` covalent tether (`PAX7`, `AMELX`, `FGF8`, `MAK`). All **7/7** HLA-I $\alpha_1$–$\alpha_2$ grooves folded at crystal-level confidence (`groove_mean_plddt = 91.39–92.37`), **but single-chain monomer ESMFold systematically failed to bury `P2`/`P_omega` anchor residues** (`mean_anchor_rsa = 0.6409–0.8822`, `peptide_mean_plddt = 36.56–53.78`), resulting in **`0/7` passing strict anchor-burial QC** (`docked_in_groove_and_tcr_exposed = False` for all 7). We therefore **explicitly exclude** monomer ESMFold as pMHC docking proof: quantitative Track B evidence is grounded strictly in **MHCflurry 2.5.45** (`12.85–59.95` nM, `0.001–0.114%` rank, $\ge 2$–$3$ Hamming MM vs. 45.5M canonical self k-mers) and **real OpenPedCan v16 T1K patient HLA co-expression** (`48.2%` `AMELX`, `41.7%` `PAX7`, `39.6%` `MAK*`, `18.4%` `FGF8`). High-resolution P4–P8 TCR-facing structural modeling requires multi-chain complex folding (AlphaFold-Multimer / Boltz-2 / Chai-1 + $\beta_2$m) and experimental pMHC tetramer refolding.

---

## Visual Summary (All 4 Reproducible 300-DPI Figures)

- **Figure 1** — [fig1_5gate_funnel_and_artifact_forensics.png](figures/fig1_5gate_funnel_and_artifact_forensics.png): Dynamic 5-gate attrition funnel (`83,960` ENSTs $\to$ `41` Phase-2 genes $\to$ `7` Primary Finalists + `1` `MAK`) and forensic dissection of real pediatric immunotherapy traps (`IMPG2`/`GUCY2D`, `PRKACA`, `OTX2`, `SCN3A`/`SNTG1`, `IGF2`, `NRXN1`/`CHL1`, `UGT3A2`, `IL6ST`).
- **Figure 2** — [fig2_tumor_vs_54tissue_gtex_and_dev_safety.png](figures/fig2_tumor_vs_54tissue_gtex_and_dev_safety.png): Tumor median-IQR vs. Dual-GTEx Vital-32 p95 & postnatal/pediatric cerebellar normal ceiling (`2.0` TPM), plus 8-organ-system normal heatmap contrasting the 7 finalists against 6 killed controls.
- **Figure 3** — [fig3_colab_3d_ectodomain_sasa_rmsd_and_glycan.png](figures/fig3_colab_3d_ectodomain_sasa_rmsd_and_glycan.png): Colab T4 ESMFold / AlphaFold DB 3D accessibility (RSA vs. 6.0 Å CDR probe SASA) & canonical-vs-tumor Cα-RMSD (`DCC` `0.109 Å` invariant FNIII / `56.95 Å` glycan-free neo-junction; `ADGRG2` `Asn478` `5.0 Å` VHH blueprint; `PANX3` `ECL2` rescue vs. crowded `ECL1`; `CHRNA9` `pLDDT=91.9`).
- **Figure 4** — [fig4_track_b_splitread_pmhc_and_t1k_patient_hla.png](figures/fig4_track_b_splitread_pmhc_and_t1k_patient_hla.png): Tumor vs. normal rMATS split-read junction verification and real pediatric patient T1K HLA $\times$ isoform co-expression coverage.

---

## Repository Structure & Offline Reproducibility

```text
pediatric-surfaceome-splice-atlas/
├── README.md                                            # Project overview & headline verified results
├── PRIOR_ART.md                                         # Gate 0/4 verbatim prior-art audit (Scope: NARROW)
├── CITATION.cff                                         # Software citation metadata (v1.0.0)
├── LICENSE                                              # MIT License (BrightBurrow Labs)
├── requirements.txt                                     # Python dependencies
├── verify.sh                                            # End-to-end offline deterministic verifier
├── SHA256SUMS.txt                                       # Cryptographic digests for all tracked artifacts
├── data/                                                # Compact pinned offline datasets (0.14 MB tables + 4 Colab PDBs)
│   ├── gate1_to_5_target_audit.csv                      # Unified 41-gene Gate 1-5 audit table
│   ├── patient_tpm_19_targets.csv.gz                    # Patient TPMs (7 finalists + 12 forensic rejects)
│   ├── purity_proxy_19_targets.csv                      # 6-marker transcriptomic purity proxy (1,120 biospecimens)
│   ├── normal_54tissue_dual_gtex_19_targets.csv         # 54-tissue Dual-GTEx + Evo-Devo/GSE243682/BrainSpan
│   ├── rmats_splitread_19_targets.csv                   # Tumor & normal rMATS split-read summaries
│   ├── treehouse_v25_replication_19_targets.csv         # External UCSC Treehouse v25.01 replication
│   ├── ensembl_grch38_targets.json                      # Ensembl GRCh38 r113 verified exons & junctions
│   ├── rtpcr_primers_verified.{json,tsv}                # SantaLucia-verified 0-off-target RT-PCR primers
│   ├── known_pediatric_surface_targets.json             # 111-gene Tier A/B prior-art blacklist
│   ├── gate4_candidate_audit.json                       # 41-candidate Gate 4 multi-venue audit
│   ├── blindspot_hpa_gtex_audit.json                    # HPA IHC + GTEx v10/v8 + developmental blind-spot audit
│   ├── all_bib_pmids.json                               # 49 programmatic PubMed/CrossRef/OpenAlex records
│   └── structures/*.pdb                                 # 4 Colab T4 ESMFold finalist PDBs
├── dossier/
│   ├── BrightBurrow_Pediatric_Surfaceome_Splice_Brief.pdf  # Deterministic 4-page executive PDF brief
│   └── TRANSLATIONAL_DOSSIER.md                         # Complete target-by-target wet-lab dossier
├── figures/                                             # 4 deterministic 300-DPI PNG figures
├── paper/
│   └── refs.bib                                         # 49 programmatic BibTeX entries (0 hand-typed fields)
├── results/                                             # Deterministically reproduced JSON/CSV outputs
└── scripts/
    ├── reproduce_all.py                                 # Offline analysis, gate JSON builder & 4 figures
    ├── build_brief_pdf.py                               # Deterministic ReportLab 4-page PDF builder
    ├── assert_claims.py                                 # Full numeric, CSV, BibTeX, PDF, privacy & gate verifier
    └── immunotherapy_gates.py                           # Pre-registered 5-gate exit-code-blocking validator
```

### Quickstart (100% Offline Deterministic Verification)

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
./verify.sh
```

`./verify.sh` verifies pre-run `SHA256SUMS.txt` and Gate 1–5 integrity, regenerates every table, candidate manifest, 300-DPI figure, and the 4-page PDF under `PYTHONHASHSEED=0`, executes `scripts/assert_claims.py` (including `scripts/immunotherapy_gates.py` built-in negative controls + all finalist/forensic benchmarks + 49-entry BibTeX author/title parity + rendered PDF text & mojibake scan + zero-leak privacy audit), and confirms **0-byte SHA-256 drift** post-reproduction.

---

## Database Attribution & Terms of Use Notices

This work integrates and attributes the following public biomedical resources (always verify source-specific licenses prior to derivative redistribution):

- **OpenPedCan v15/v16 & OpenPBTA** (CHOP D3b, Children's Brain Tumor Network, TARGET, GMKF; Geng et al. *GigaScience* 2025 `10.1093/gigascience/giaf093`; Shapiro et al. *Cell Genomics* 2023 `10.1016/j.xgen.2023.100340`).
- **UCSC Treehouse Childhood Cancer Initiative Compendium v25.01** (Vaske et al. *JAMA Netw Open* 2019 `10.1001/jamanetworkopen.2019.13968`).
- **GTEx Portal v10 (GENCODE v39) & v8 (GENCODE v26):** [gtexportal.org/home/license](https://gtexportal.org/home/license) (The GTEx Consortium, *Science* 2020 `10.1126/science.aaz1776`).
- **Developmental Normal Atlases:** Cardoso-Moreira Evo-Devo (*Nature* 2019 `10.1038/s41586-019-1338-5`), BrainSpan (*Nature* 2014 `10.1038/nature13185`), `GSE243682` pediatric normal cerebellum, and `GSE73721` normal brain cell types.
- **Human Protein Atlas (HPA):** [proteinatlas.org/about/licence](https://www.proteinatlas.org/about/licence) (Uhlén et al. *Science* 2015 `10.1126/science.1260419`).
- **UniProtKB:** [uniprot.org/help/license](https://www.uniprot.org/help/license) & [uniprot.org/help/api_queries](https://www.uniprot.org/help/api_queries).
- **Ensembl GRCh38 (Release 113):** [useast.ensembl.org](https://useast.ensembl.org/index.html) & [Ensembl REST terms](https://github.com/Ensembl/ensembl-rest/wiki).
- **AlphaFold Protein Structure Database v4 & ESMFold:** Varadi et al. *NAR* 2024 `10.1093/nar/gkad1011`; Lin et al. *Science* 2023 `10.1126/science.ade2574`.
- **Literature & Trial Registries:** NCBI PubMed E-utilities ([disclaimer](https://pubmed.ncbi.nlm.nih.gov/disclaimer/), [policies](https://www.ncbi.nlm.nih.gov/home/about/policies/)), ClinicalTrials.gov API v2 ([clinicaltrials.gov](https://clinicaltrials.gov/)), Europe PMC ([europepmc.org](https://europepmc.org/)), OpenAlex ([help.openalex.org](https://help.openalex.org/)), and CrossRef REST API.
