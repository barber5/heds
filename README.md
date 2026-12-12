# Pre-Analytical Erythrocyte Hemolysis & Robust Serum Biomarkers in hEDS / HSD Proteomics

[![Scope](https://img.shields.io/badge/Scope-Proteomics_%26_Hemolysis_QC_Audit-0284C7)](#)
[![Version](https://img.shields.io/badge/Release-V2_Experimentally_Validated-16A34A)](#)

Independent computational re-analysis of the largest public affinity-proteomics study of hypermobile Ehlers-Danlos syndrome (hEDS) and hypermobility spectrum disorders (HSD) — **Cinquina et al. (*Clinical Proteomics*, 2026; `PMID: 41794655`, $n = 352$)** — benchmarked against an independent experimental *in-vitro* hemolysis dataset (**Candia et al., *J Proteome Res*, 2025; `PMID: 40249843`, OSF `10.17605/OSF.IO/9RWSQ`**) and an orthogonal US plasma DIA-MS cohort (**Griggs et al. / Norris Lab, *ImmunoHorizons*, 2025; `PXD066022`**).

> **Note on V2 Scope:** This repository focuses strictly on our independently reproduced serum/plasma proteomics and pre-analytical hemolysis audit. Earlier exploratory analyses (biobank GWAS, healthy-tissue spatial atlases, and organoid perturbation assays) have been removed from this repository so every claim here is directly backed by primary patient proteomics data and experimental hemolysis benchmarks.

---

## Primary Documents

| Document | Format | Description |
| :--- | :---: | :--- |
| **[1-Page Executive Brief](docs/hEDS_1Page_Executive_Brief.pdf)** ([MD](docs/hEDS_1Page_Executive_Brief.md)) | PDF / MD | Single-page summary of all four independently verified findings & actionable collaborator checks |
| **[Technical Audit Report (V2)](docs/hEDS_Hemolysis_Proteomics_Audit_Report.pdf)** ([MD](docs/hEDS_Hemolysis_Proteomics_Audit_Report.md)) | PDF / MD | Full 7-page methods, site-stratified statistics, Candia 2025 benchmark, DIA-MS comparison, and citations |
| **[Correspondence / Letter Draft](docs/Correspondence_Letter_Draft.md)** | MD | Collegial pre-submission draft regarding Cinquina et al. (*Clinical Proteomics* 2026; 23:12) |

---

## Headline Figure

![Pre-Analytical Erythrocyte Hemolysis & Robust Serum Biomarkers in hEDS / HSD Proteomics](figures/heds_proteomics_hemolysis_audit_v2.png)

---

## Summary of Independently Verified Findings

| Finding | Dataset / Scope | Primary Verified Result | Interpretation |
| :--- | :--- | :--- | :--- |
| **1. Experimental hemolysis validation** | Cinquina 2026 × Candia 2025 (`n = 400` matched UniProt proteins, **excl. `CA1`, `CA2`, `BLVRB`**) | **41/45 (91.1%)** of published hEDS/HSD increases elevated by experimental hemolysis (Bonf. $p < 3.40 \times 10^{-5}$; **42/45 = 93.3%** at FDR $< 0.05$) vs. **33/167 (19.8%)** other positive proteins (**OR = 41.6, $p = 6.41 \times 10^{-19}$**) and **1/19 (5.3%)** published decreases (**OR = 184.5, $p = 3.54 \times 10^{-11}$**) | Independent experimental confirmation that >90% of elevated published serum proteins are classic *in-vitro* RBC lysis analytes |
| **2. Quantitative cross-study concordance** | Cinquina intra-control hemolysis $r$ vs. Candia experimental slope $H$ (`n = 400`) | **Spearman $r = +0.486, p = 4.75 \times 10^{-25}$** (raw case-control diff vs. $H$: $r = +0.377, p = 6.00 \times 10^{-15}$) | Observational hemolysis covariance quantitatively tracks experimental red-cell lysis |
| **3. Site-of-draw confounding** | Verified site mapping: `C1–176` Italian CTRLs; `P1–44/H1–44` Italian clinic; `P45–88/H45–88` US home draws | Pooled cases $g = +0.498$ ($p = 5.21 \times 10^{-7}$); **USA home draws $g = +0.604$ ($p = 1.69 \times 10^{-6}$)**; Italian hospital cases $g = +0.401$ ($p = 5.88 \times 10^{-4}$) | US home blood draws carry the largest hemolysis excess, with zero US controls in the study; free-Hb testing is needed to partition handling vs. biological RBC fragility |
| **4. Hemolysis-immune survivors** | 424-assay BH-FDR ($q_{424} < 0.05$) after hemolysis adjustment | **65 unadjusted → 2 pooled**: **`MYOC`** ($q = 1.09 \times 10^{-8}$), **`CLEC10A`** ($q = 0.036$). **Italy-only (`88 vs. 176`) → 2**: **`MYOC`** ($q = 5.1 \times 10^{-5}$), **`CA14`** ($q = 0.0040$) | All three are downregulated and unaffected by experimental hemolysis in Candia 2025 (`CA14` $H = -0.011, p = 0.74$ vs. erythrocytic `CA1`/`CA2` $p < 10^{-30}$) |
| **5. Exploratory `hEDS vs. HSD` subgroup** | Parametric comparison (`88 hEDS vs. 88 HSD`) | **`COMP`**: unadj $p = 0.00101$, full-adj $p = 0.00159$ (targeted $q_6 = 0.0095$, full 424-assay $q_{424} = 0.219$, AUC `0.644`; Italy $p = 0.032$, USA $p = 0.078$, probands $p = 0.0015$). **6-gene ECM score**: unadj $p = 0.00191$, adj $p = 0.00210$ | Already present unadjusted (not "masked by hemolysis"); credible **exploratory subgroup candidate**, not a proven severity gradient or diagnostic test |
| **6. Orthogonal US DIA-MS (`PXD066022`)** | Griggs et al. (*ImmunoHorizons* 2025; `35 X vs. 32 C` raw runs; `26 X vs. 27 C` removing batch-confounded `Plate 2`) | **`C8B`** ($g = -1.104$, adj $q = 0.031$) and **`PON1`** ($g = +1.150$, adj $q = 0.031$) survive Plate-2 exclusion; DIA-MS `COMP` weakens ($p = 0.271$); 9 shared ECM proteins agree **9/9 unadjusted** and **7/9 hemolysis-adjusted** | Plate-independent plasma complement/PON1 signals; direct cleavage-fragment assays (`C3a`/`C5a`/`sC5b-9`) needed to test MAC activation |

---

## Public Data Sources

| Dataset | Accession / Identifier | Platform & Matrix | Cohort Size |
| :--- | :--- | :--- | :--- |
| **Cinquina et al. (2026)** | *Clin Proteomics* 23:12; `PMID: 41794655` (`MOESM4/5/6/8`) | Olink Target 96 (424 QC-passed assays); Serum | $n = 352$ (88 hEDS, 88 HSD, 176 Italian CTRLs) |
| **Candia et al. (2025)** | *J Proteome Res* 24(5); `PMID: 40249843`; OSF `10.17605/OSF.IO/9RWSQ` | Olink Explore 1536 (`Olink_lme4_H.txt`, 1,472 assays); Plasma | Healthy human blood *in-vitro* hemolysis titration |
| **Griggs et al. (2025)** | *ImmunoHorizons* 2025; `PMC12448790`; PRIDE `PXD066022` | Orbitrap DIA-MS (Spectronaut); Plasma | `35 X vs. 32 C` raw runs (`26 X vs. 27 C` NoPlate2; published `29 vs. 29` matched women) |

---

## Repository Structure & Reproducibility

```text
├── README.md
├── docs/
│   ├── hEDS_1Page_Executive_Brief.pdf        # 1-page summary PDF
│   ├── hEDS_1Page_Executive_Brief.md
│   ├── hEDS_Hemolysis_Proteomics_Audit_Report.pdf  # Full 7-page V2 technical report PDF
│   ├── hEDS_Hemolysis_Proteomics_Audit_Report.md
│   └── Correspondence_Letter_Draft.md        # Pre-submission correspondence draft
├── figures/
│   └── heds_proteomics_hemolysis_audit_v2.png  # 300-DPI 4-panel summary figure
├── results/
│   ├── phase2_candia_validation.json         # Exact Candia 2025 experimental validation outputs
│   ├── phase2_proteomics_audit.json          # Full Olink & DIA-MS (NoPlate2) audit outputs
│   └── olink_proband_clin_audit.json         # Unrelated-proband & clinical sensitivity outputs
└── scripts/
    ├── audit_candia_hemolysis_validation.py  # Reproduces Candia 2025 41/45 (91.1%) validation
    ├── run_heds_proteomics_audit.py          # Reproduces Cinquina Olink + Norris DIA-MS audits
    ├── audit_olink_heds_vs_hsd.py            # Reproduces Italy/USA site split & hEDS vs. HSD audit
    ├── render_heds_hemolysis_v2_figure.py    # Renders the 4-panel V2 figure
    ├── build_heds_brief_pdf.py               # Builds the 1-Page Executive Brief PDF
    └── build_heds_hemolysis_report_pdf.py    # Builds the 7-page Technical Audit Report PDF
```

Raw third-party supplementary workbooks (`MOESM4/5/6/8`, `Olink_lme4_H.txt`, `PXD066022` Spectronaut matrix) are not redistributed in this repository and can be downloaded directly from their original open-access publications / OSF / PRIDE archives.

---

## V2 Changelog (Following Independent Computational Audit)

1. **Added independent experimental hemolysis validation** against Candia et al. (2025, `PMID: 40249843`, OSF `10.17605/OSF.IO/9RWSQ`), confirming **41/45 (91.1%)** Bonferroni enrichment ($p = 6.41 \times 10^{-19}$) and Spearman $r = +0.486$ ($p = 4.75 \times 10^{-25}$) across 400 matched proteins excluding `CA1`, `CA2`, and `BLVRB`.
2. **Corrected Italy/USA site-label inversion** in both serum scripts (`P1–P44` & `H1–H44` = Italy; `P45–P88` & `H45–H88` = USA home draws; `C1–C176` = all Italian controls) and added the full Italy-only 424-assay hemolysis-adjusted scan (`MYOC` $q = 5.1 \times 10^{-5}$, `CA14` $q = 0.0040$).
3. **Corrected `hEDS vs. HSD` framing:** Clarified that `COMP` ($p = 0.00101 \to 0.00159$) and the 6-protein score ($p = 0.00191 \to 0.00210$) were already present unadjusted (not "masked by hemolysis"), reported full 424-assay FDR ($q_{424} = 0.219$) alongside targeted 6-protein FDR ($q_6 = 0.0095$), and framed strictly as an exploratory subgroup candidate.
4. **Clarified Norris DIA-MS (`PXD066022`) accounting:** Distinguished `35 X vs. 32 C` raw PRIDE runs from `29 vs. 29` published matched women, reported both `9/9` unadjusted and `7/9` hemolysis-adjusted ECM sign agreement, and noted `COMP` weakening after Plate-2 exclusion ($p = 0.271$).
5. **Refocused repository scope:** Removed exploratory Phase 1/3/4 files (GWAS, healthy-tissue spatial atlases, organoid perturbations) from this public repo so all published artifacts center cleanly on the verified proteomics & hemolysis findings.

---

*Disclaimer: Exploratory computational re-analysis for research and methodological quality-control discussion only; not medical advice.*
