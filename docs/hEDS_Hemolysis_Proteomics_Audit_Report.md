# Pre-Analytical Erythrocyte Hemolysis Explains Nearly All Elevated Serum Olink Proteins in hEDS/HSD: Experimental Validation, Site Stratification, and Surviving Biomarkers

**Technical Audit Report (V2 — Focused Proteomics & Hemolysis Scope)**  
**Date:** December 12, 2026  
**Code & Reproducibility Repository:** [github.com/barber5/heds](https://github.com/barber5/heds)  
**Scope Note:** This report focuses strictly on our independently verified serum/plasma proteomics and pre-analytical hemolysis audit across three public datasets (Cinquina et al. 2026; Candia et al. 2025; Griggs et al. 2025). Exploratory multi-omic hypotheses (biobank GWAS, healthy-tissue spatial atlases, and organoid perturbation assays) are intentionally excluded from this report and maintained separately pending primary patient-tissue datasets.

---

## Executive Summary

In March 2026, Cinquina et al. (*Clinical Proteomics*, `PMID: 41794655`) published the largest affinity-proteomics study of hypermobile Ehlers-Danlos syndrome (hEDS) and hypermobility spectrum disorders (HSD) to date ($n = 352$ participants; 88 hEDS, 88 HSD, 176 controls; 424 QC-passed Olink Target 96 serum assays), reporting 69 differentially expressed proteins (50 elevated, 19 decreased) and concluding that hEDS and HSD share an indistinguishable circulating proteome [1]. Because this study appeared shortly before the December 2, 2026 International Consortium framework moving toward uniting hEDS and HSD under a revised nosology [2–5], verifying the technical robustness of its proteomics findings is directly relevant to both biomarker discovery and disease classification.

Re-analyzing all 352 individual-level NPX profiles alongside two independent public datasets—an *in-vitro* experimental hemolysis benchmark on Olink assays (Candia et al., *J Proteome Res* 2025, `PMID: 40249843`, OSF `10.17605/OSF.IO/9RWSQ`) [6] and an independent US mass-spectrometry plasma cohort (Griggs et al., *ImmunoHorizons* 2025, `PXD066022`) [7]—yields four core findings:

1. **Independent Experimental Validation of Hemolysis Confounding (`41/45 = 91.1%`):** Excluding our three erythrocyte lysis index markers (`CA1`, `CA2`, `BLVRB`) to avoid circularity, **41 of 45 (91.1%)** matched proteins reported as elevated in hEDS/HSD by Cinquina et al. were significantly increased by experimentally induced *in-vitro* hemolysis in healthy blood in Candia et al. (2025, Bonferroni $p < 3.40 \times 10^{-5}$; **42/45 = 93.3%** at BH-FDR $< 0.05$), compared with **33 of 167 (19.8%)** other proteins with positive case-control differences (**Fisher's exact OR = 41.6, $p = 6.41 \times 10^{-19}$**) and **1 of 19 (5.3%)** published decreases (**OR = 184.5, $p = 3.54 \times 10^{-11}$**). Across all 400 matched unique UniProt proteins, Cinquina's intra-control hemolysis correlation strongly predicts Candia's experimental hemolysis slope (**Spearman $r = +0.486, p = 4.75 \times 10^{-25}$**).
2. **Site-of-Draw Confounding & 65 → 2 Collapse:** All 176 controls (`C1–C176`) were collected in Italy, whereas half of the patient cohort (`P45–P88`, `H45–H88`) was collected in the United States via **home blood draws** [1]. The erythrocyte hemolysis index (`CA1`/`CA2`/`BLVRB` mean Z) is elevated across cases overall (Hedges' $g = +0.498, p = 5.21 \times 10^{-7}$), higher in US home-draw cases ($g = +0.604, p = 1.69 \times 10^{-6}$ vs. Italian controls) and still elevated in Italian hospital cases ($g = +0.401, p = 5.88 \times 10^{-4}$). Adjusting OLS models for the hemolysis index collapses 424-assay BH-FDR ($q < 0.05$) hits from **65 unadjusted to 2 pooled (`MYOC`, `CLEC10A`)**—and in an **Italy-only** matched-country scan ($n = 88$ Italian cases vs. $176$ Italian controls), exactly **2 proteins survive 424-assay FDR: `MYOC` ($q = 5.1 \times 10^{-5}$) and `CA14` ($q = 0.0040$)**. None of these three survivors are elevated by experimental hemolysis in Candia et al. (2025).
3. **Exploratory `hEDS vs. HSD` Subgroup Signal (`COMP` & 6-Protein ECM Score):** Direct parametric comparison of hEDS ($n = 88$) vs. HSD ($n = 88$) shows lower cartilage oligomeric matrix protein (`COMP`, unadjusted $p = 0.00101$; full hemolysis/site/sex/age-adjusted $p = 0.00159$; consistent with Cinquina Additional Table 7's nominal Mann-Whitney $p = 0.0051$) and a lower 6-protein cartilage/ECM composite (`COMP`, `THBS4`, `CILP`, `CHAD`, `CRTAC1`, `TNXB`; unadjusted $p = 0.00191$, fully adjusted $p = 0.00210$). Importantly, **hemolysis adjustment barely changes this signal**—it was already present unadjusted, does not survive 424-assay genome-wide FDR (`COMP` $q_{424} = 0.219$; targeted 6-protein $q_6 = 0.0095$; in-sample AUC = `0.644`), and shows little evidence of predicting clinical symptom burden within diagnostic groups. It is a **credible exploratory subgroup candidate**, not a proven diagnostic test or severity gradient.
4. **Independent US DIA-MS Robustness (`PXD066022`):** Re-analyzing raw Spectronaut outputs from Griggs et al. (`35 X vs. 32 C` raw PRIDE runs; `26 X vs. 27 C` after removing a plate-confounded batch, `Plate 2`) confirms that **`C8B` depletion** ($g = -1.104$, adj $p = 1.6 \times 10^{-4}$, adj $q = 0.031$) and **`PON1` elevation** ($g = +1.150$, adj $p = 1.3 \times 10^{-4}$, adj $q = 0.031$) are robust to batch removal, whereas US DIA-MS `COMP` weakens after Plate-2 exclusion ($g = -0.302$, adj $p = 0.271$ vs. full-run $g = -0.488$, unadj $p = 0.0455$). Across 9 overlapping ECM proteins, directional agreement between Olink and DIA-MS is **9/9 unadjusted** and **7/9 after Olink hemolysis adjustment**.

---

## 1. Datasets & Reproducible Methods

| Dataset | Citation & Accession | Platform & Matrix | Sample Composition | Role in V2 Audit |
| :--- | :--- | :--- | :--- | :--- |
| **Cinquina et al. (2026)** | *Clin Proteomics* 23:12; `PMID: 41794655`; `MOESM4/5/6/8` [1] | Olink Target 96 (5 panels, 424 QC-passed assays); **Serum** | $n = 352$: 88 hEDS (`P1–P44` Italy, `P45–P88` USA), 88 HSD (`H1–H44` Italy, `H45–H88` USA), 176 Controls (`C1–C176` all Italy) | Primary case-control, Italy-only, and hEDS vs. HSD re-analysis |
| **Candia et al. (2025)** | *J Proteome Res* 2025; `PMID: 40249843`; `PMC12053949`; OSF `10.17605/OSF.IO/9RWSQ` [6] | Olink Explore 1536 (`1,472` assays in `Olink_lme4_H.txt`); **Plasma** | Healthy human blood subjected to experimentally titrated *in-vitro* hemolysis (linear mixed-effects model) | Independent experimental benchmark validating hemolysis sensitivity |
| **Griggs et al. (2025) / Norris Lab** | *ImmunoHorizons* 2025; `PMC12448790`; PRIDE `PXD066022` [7] | Orbitrap DIA-MS (Spectronaut); **Plasma** | Raw PRIDE runs: `35` hEDS (`X`) vs. `32` Controls (`C`); Plate-2-removed sensitivity: `26 X vs. 27 C` (published matched female cohort: `29 vs. 29`) | Cross-platform batch sensitivity (`NoPlate2`) and directional concordance |

### Critical Methodological Details
- **Verified Site Assignments in Cinquina et al. (2026):** Per Cinquina et al.'s Methods and Additional File 6 (`MOESM6`), `P1–P44` and `H1–H44` are **Italian** patients recruited at the University of Brescia (verified independently because all `10/10` male HSD participants reside in `H1–H44`), `P45–P88` and `H45–H88` are **US** patients recruited via home blood draws (`100%` female), and all `176` controls (`C1–C176`) are **Italian** blood donors. *(Note: An earlier V1 draft of our scripts inverted the Italy/USA labels due to column ordering in `MOESM8`; all V2 scripts and results below use the verified participant-ID mapping.)*
- **Non-Circular Hemolysis Index & Experimental Matching:** We defined a 3-protein Erythrocyte Hemolysis Index as the mean Z-score across canonical red-blood-cell cytosolic proteins (`CA1` [`P00915`], `CA2` [`P00918`], `BLVRB` [`P30043`]). To avoid any circularity when benchmarking against Candia et al. (2025), **`CA1`, `CA2`, and `BLVRB` were strictly excluded** from all enrichment tables, Fisher exact tests, and cross-study rank correlations. Matching Cinquina's 424 QC-passed assays to Candia's 1,472 Olink Explore assays by unique UniProt accession yields **403 matched proteins** (**400 unique UniProt proteins** excluding `CA1`, `CA2`, `BLVRB`; `397` under strict 1:1 probe matching excluding 3 multi-panel Candia assays, yielding identical enrichment percentages).
- **Multiple-Testing & Subgroup Rigor:** All 424-assay scans use Benjamini-Hochberg FDR ($q_{424} < 0.05$). In `hEDS vs. HSD` analyses, we report **both** unadjusted and covariate-adjusted (`hemolysis + site + sex + age`) tests, **both** full 424-assay FDR ($q_{424}$) and targeted 6-protein FDR ($q_6$), and sensitivity analyses restricting to unrelated probands (`n = 152` passing relatedness/QC checks).

---

## 2. Results

![V2 Pre-Analytical Hemolysis & Proteomics Audit](../figures/heds_proteomics_hemolysis_audit_v2.png)

### 2.1 Independent Experimental Validation Against Candia et al. (2025)

In Cinquina et al.'s `176` healthy controls alone, **50 of the 69** published differentially expressed proteins correlate positively with the erythrocyte hemolysis index ($r_{\text{CTRL}} \ge 0.30$; `32/69` at $r \ge 0.50$). However, observational covariance within one cohort cannot by itself distinguish shared biological co-regulation from erythrocyte lysis. Matching Cinquina's 424 assays against **Candia et al. (2025)**—where *in-vitro* hemolysis was experimentally induced in blood from healthy donors—directly resolves this question (**Figure, Panels A–B**):

| Cinquina et al. (2026) Protein Category (Excl. `CA1`, `CA2`, `BLVRB`) | Matched Unique UniProt ($n$) | Candia 2025 Bonferroni-Sig Increase ($p < 3.40 \times 10^{-5}$) | Candia 2025 BH-FDR Increase ($q < 0.05$) | Median Candia Experimental Slope ($H$, NPX) |
| :--- | :---: | :---: | :---: | :---: |
| **Published hEDS/HSD Increases** | **45** | **41 / 45 (91.1%)** | **42 / 45 (93.3%)** | **+2.208** |
| **Other Positive Case-Control Differences (NS)** | 167 | 33 / 167 (19.8%) | 45 / 167 (27.0%) | +0.023 |
| **Other Negative/Zero Case-Control Differences (NS)** | 169 | 17 / 169 (10.1%) | 30 / 169 (17.8%) | +0.005 |
| **Published hEDS/HSD Decreases** | **19** | **1 / 19 (5.3%)** | **2 / 19 (10.5%)** | **−0.006** |

- **Enrichment Statistics:** Published hEDS/HSD increases are enriched **41.6-fold** for experimentally proven hemolysis-elevated proteins relative to other positive case-control proteins (**Fisher's exact $p = 6.41 \times 10^{-19}$**; FDR-based OR = `38.0`, $p = 1.55 \times 10^{-16}$) and **184.5-fold** relative to published decreases (**$p = 3.54 \times 10^{-11}$**).
- **Continuous Cross-Study Concordance:** Across all 400 matched non-index proteins, Cinquina's intra-control hemolysis correlation ($r_{\text{CTRL}}$) correlates strongly with Candia's experimental hemolysis slope $H$ (**Spearman $r = +0.4855, p = 4.75 \times 10^{-25}$**). Even Cinquina's raw case-control median difference (`Affected − CTRL`) correlates positively with Candia's experimental hemolysis slope across the full 400-protein panel (**Spearman $r = +0.3769, p = 6.00 \times 10^{-15}$**).
- **Only 4 of 45 Matched Published Increases Missed Candia Bonferroni Significance:** `MAGED1` ($H = +0.441, p = 5.1 \times 10^{-5}, q = 1.4 \times 10^{-4}$ — still strongly FDR-significant), `FRZB` ($H = -0.010, p = 0.78$), `FCER2` ($H = +0.031, p = 0.43$), and `HAVCR2` ($H = +0.036, p = 0.39$).
- **Important Biological Qualification:** While Candia et al. proves that these 41–42 proteins are directly released by red-blood-cell lysis on Olink assays (noting platform/matrix differences: Olink Explore plasma vs. Olink Target 96 serum), observational serum data alone **cannot definitively separate pre-analytical blood-handling artifacts from a hypothetical increase in intrinsic erythrocyte mechanical fragility** in hEDS/HSD. Both mechanisms warrant direct testing (Section 3).

### 2.2 Site-of-Draw Confounding and the 65 → 2 Hemolysis-Adjusted Collapse

Stratifying the Erythrocyte Hemolysis Index by verified collection site reveals a striking pre-analytical asymmetry (**Figure, Panel C**):

| Group (Verified Participant IDs) | Collection Protocol | $n$ | Mean Hemolysis Index (Z) | Hedges' $g$ vs. Italian CTRLs | Mann-Whitney $p$ vs. Italian CTRLs |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **Italian Controls (`C1–C176`)** | Hospital blood-bank phlebotomy | 176 | −0.234 | Reference | Reference |
| **Italian Cases (`P1–44`, `H1–44`)** | Hospital clinic phlebotomy (Brescia) | 88 | +0.125 | **+0.401** | **$5.88 \times 10^{-4}$** |
| **USA Cases (`P45–88`, `H45–88`)** | Home blood draws (delayed processing/shipping) | 88 | +0.342 | **+0.604** | **$1.69 \times 10^{-6}$** |
| **All Cases Pooled (`P1–88`, `H1–88`)** | Mixed hospital + US home draws | 176 | +0.234 | **+0.498** | **$5.21 \times 10^{-7}$** |

Two facts stand out:

1. **US home blood draws exhibit the largest hemolysis excess ($g = +0.604$)** relative to Italian controls, consistent with longer draw-to-centrifugation intervals and shipping stress—and zero US controls were included to adjust for this site/collection difference.
2. **Even within Italy (`n = 88` Italian hospital cases vs. `n = 176` Italian controls)**, hemolysis remains modestly elevated ($g = +0.401, p = 5.88 \times 10^{-4}$), reflecting either subtle hospital-clinic vs. blood-donor processing differences or potentially higher *ex-vivo* RBC fragility in patients.

Controlling for the Erythrocyte Hemolysis Index in OLS regression across all 424 QC-passed assays produces a dramatic collapse in apparent disease signals:

- **Unadjusted Pooled OLS (`176 Cases vs. 176 Controls`):** **65** proteins pass BH-FDR ($q_{424} < 0.05$).
- **Hemolysis-Adjusted Pooled OLS (`352 participants`):** Only **2** proteins pass BH-FDR ($q_{424} < 0.05$) — **both downregulated in cases**: **`MYOC` (Myocilin)** ($\beta = -0.487 \pm 0.073$, $p = 2.57 \times 10^{-11}$, **$q_{424} = 1.09 \times 10^{-8}$**; unadjusted $g = -0.706$, Italy $g = -0.782$, USA $g = -0.668$) and **`CLEC10A` (C-type lectin domain family 10A / MGL)** ($\beta = -0.203 \pm 0.054$, $p = 1.69 \times 10^{-4}$, **$q_{424} = 0.0359$**; unadjusted $g = -0.437$, Italy $g = -0.445$, USA $g = -0.432$).
- **Hemolysis-Adjusted Italy-Only OLS (`88 Italian Cases vs. 176 Italian Controls`, eliminating US home-draw confounding entirely):** Exactly **2** proteins pass 424-assay BH-FDR ($q_{424} < 0.05$) — **both downregulated in cases**: **`MYOC`** ($\beta = -0.512$, $p = 1.21 \times 10^{-7}$, **$q_{424} = 5.1 \times 10^{-5}$**) and **`CA14` (Carbonic Anhydrase 14)** ($\beta = -0.294$, $p = 1.90 \times 10^{-5}$, **$q_{424} = 0.00403$**; `COMP` ranks #3 at $p = 9.94 \times 10^{-4}, q_{424} = 0.105$; `CLEC10A` ranks #4 at $p = 1.47 \times 10^{-3}, q_{424} = 0.114$).
- **Low-Hemolysis Restricted Sensitivity (`98 Cases vs. 138 Controls` below threshold):** Reproduces the collapse (**3** proteins pass FDR, led by `MYOC`).

### 2.3 Verification of Surviving Biomarkers Against Experimental Hemolysis

Crucially, none of the surviving downregulated biomarkers or exploratory cartilage/ECM candidates show positive elevation in Candia et al.'s experimental hemolysis assay:

| Gene | UniProt | Cinquina Case vs. CTRL (Hemo-Adj) | Cinquina Intra-CTRL $r$ | Candia 2025 Exp. Slope ($H$) | Candia 2025 $p$ ($q$) | Hemolysis-Immune? |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: |
| **`MYOC`** | `Q99972` | Pooled $q = 1.1 \times 10^{-8}$; Italy $q = 5.1 \times 10^{-5}$ | −0.055 | +0.083 | 0.053 (0.107) | **Yes** (no sig. elevation) |
| **`CA14`** | `Q9ULX7` | Italy $q = 0.0040$; Pooled $q = 0.094$ | −0.096 | −0.011 | 0.743 (0.842) | **Yes** (completely unaffected) |
| **`CLEC10A`** | `Q8IUN9` | Pooled $q = 0.036$; Italy $q = 0.114$ | −0.073 | −0.072 | 0.096 (0.181) | **Yes** (no sig. elevation) |
| **`COMP`** | `P49747` | Pooled $p = 5.3 \times 10^{-4}$ ($q = 0.076$) | +0.060 | −0.006 | 0.831 (0.897) | **Yes** (completely unaffected) |
| **`THBS4`** | `P35443` | Pooled $p = 0.86$ (subgroup only) | +0.130 | +0.003 | 0.917 (0.949) | **Yes** (completely unaffected) |
| *`CA1`* *(control)* | `P00915` | Erythrocyte index marker | +0.941 | **+3.031** | **$3.9 \times 10^{-54}$** | No (classic RBC cytosolic) |
| *`CA2`* *(control)* | `P00918` | Erythrocyte index marker | +0.959 | **+1.193** | **$1.4 \times 10^{-30}$** | No (classic RBC cytosolic) |
| *`BLVRB`* *(control)* | `P30043` | Erythrocyte index marker | +0.930 | **+3.082** | **$7.3 \times 10^{-52}$** | No (classic RBC cytosolic) |

The carbonic anhydrase isoform contrast is biologically illuminating: cytosolic erythrocytic `CA1` ($H = +3.03$) and `CA2` ($H = +1.19$) skyrocket with red-cell lysis ($p < 10^{-30}$), whereas transmembrane tissue-resident **`CA14`** ($H = -0.011, p = 0.743$) is completely impervious to hemolysis and robustly depleted in Italian hEDS/HSD patients ($q_{424} = 0.0040$). Similarly, **`MYOC`**—a secreted olfactomedin-family extracellular matrix glycoprotein expressed in trabecular meshwork, sclera, skeletal muscle, and vascular smooth muscle—is the single strongest, site-consistent, hemolysis-immune circulating protein difference in the entire dataset.

### 2.4 Exploratory `hEDS vs. HSD` Subgroup Analysis (`COMP` & 6-Protein Cartilage/ECM Score)

Cinquina et al. reported zero FDR-significant differences between hEDS ($n = 88$) and HSD ($n = 88$) across 424 nonparametric Mann-Whitney tests, although their own Additional Table 7 already noted nominal `COMP` reduction in hEDS vs. HSD ($p = 0.0051$, BH-adjusted $p = 0.0635$). Evaluating `COMP` and a targeted 6-protein cartilage/ECM composite (`COMP`, `THBS4`, `CILP`, `CHAD`, `CRTAC1`, `TNXB`) clarifies exactly what is—and is not—supported (**Figure, Panel D**):

| Analysis (`hEDS n = 88 vs. HSD n = 88`) | Effect Size (Hedges' $g$ / Std. $\beta$) | Nominal $p$ | Multiple-Testing Context |
| :--- | :---: | :---: | :--- |
| **`COMP` — Pooled Unadjusted** | **−0.494** | **0.00101** | Already present without hemolysis adjustment |
| **`COMP` — Pooled Full-Covariate Adjusted** (`hemo + site + sex + age`) | **−0.490** | **0.00159** | Targeted 6-gene **$q_6 = 0.0095$**; Full 424-assay **$q_{424} = 0.219$** (Rank #3); in-sample AUC = **0.644** |
| **`COMP` — Italy-Only Adjusted** (`44 hEDS vs. 44 HSD`) | −0.560 | 0.0319 | Same direction in matched hospital cohort |
| **`COMP` — USA-Only Adjusted** (`44 hEDS vs. 44 HSD`) | −0.421 | 0.0776 | Same direction in US home-draw cohort |
| **`COMP` — Unrelated Probands Only** (sensitivity) | −0.51 | 0.0015 | Robust to familial clustering and assay QC filters |
| **6-Protein ECM Composite — Pooled Unadjusted** | −0.476 | 0.00191 | Already present without hemolysis adjustment |
| **6-Protein ECM Composite — Pooled Full-Covariate Adjusted** | **−0.471** | **0.00210** | Italy $g = -0.577$ ($p = 0.0039$); USA $g = -0.357$ ($p = 0.165$); excl. `COMP` still $p = 0.0066$; AUC = **0.641** |

**Disciplined Interpretation:**

- **Not "masked by hemolysis":** Holding the test constant, hemolysis adjustment barely shifts `COMP` ($p = 0.00101 \to 0.00159$) or the 6-protein score ($p = 0.00191 \to 0.00210$). The difference in significance relative to Cinquina's null claim comes from parametric testing and targeted vs. 424-assay multiplicity ($q_6 = 0.0095$ vs. $q_{424} = 0.219$).
- **Exploratory subgroup signal, not a proven severity gradient:** Modest in-sample discrimination (AUC `~0.64`) and weak correlation with available within-diagnosis clinical symptom scores mean this should be presented strictly as an **exploratory hypothesis**—that the stricter 2017 hEDS clinical phenotype may modestly enrich for lower circulating cartilage/tendon ECM proteins (`COMP` and co-varying matrix proteins)—requiring prospective external validation.

### 2.5 Cross-Platform Comparison with Independent US DIA-MS (`PXD066022`)

To examine whether any Olink patterns replicate on an orthogonal, antibody-independent platform, we re-analyzed the raw Spectronaut protein intensity matrix deposited by Griggs et al. / Norris Lab (`PXD066022`, `35` hEDS `X` vs. `32` Control `C` raw plasma runs; note that the published manuscript analyzed a matched subset of `29` hEDS vs. `29` control women [7]). Inspecting batch metadata revealed a pronounced `Plate 2` batch shift; removing `Plate 2` (`26 X vs. 27 C`) tests which MS signals are genuinely plate-independent (**Figure, Panel D**):

| Metric / Protein (`PXD066022` DIA-MS) | Full Raw Runs (`35 X vs. 32 C`) | Plate-2 Removed (`26 X vs. 27 C`) | Interpretation |
| :--- | :---: | :---: | :--- |
| **`C8B` (Complement C8 beta)** | $g = -1.078$, adj $p = 8.0 \times 10^{-5}$, **$q = 0.0147$** | $g = -1.104$, adj $p = 1.6 \times 10^{-4}$, **$q = 0.0308$** | **Highly robust** to Plate-2 removal |
| **`PON1` (Paraoxonase 1)** | $g = +1.051$, adj $p = 6.0 \times 10^{-5}$, **$q = 0.0147$** | $g = +1.150$, adj $p = 1.3 \times 10^{-4}$, **$q = 0.0308$** | **Highly robust** to Plate-2 removal |
| **`C9` (Complement C9)** | $g = -0.563$, adj $p = 0.0285$, $q = 0.314$ | $g = -0.799$, adj $p = 0.0065$, $q = 0.146$ | Strengthens after Plate-2 removal |
| **`COMP` (DIA-MS)** | $g = -0.488$, adj $p = 0.073$ (unadj $p = 0.0455$) | $g = -0.302$, adj $p = 0.271$, $q = 0.706$ | Same direction, but **weakens** after Plate-2 removal |
| **53 Shared Proteins (Olink vs. DIA-MS)** | Unadj Spearman $r = +0.371$ ($p = 0.0062$; `37/53` same sign) | Hemo-adj Spearman $r = +0.267$ ($p = 0.0529$; `31/53` same sign) | Moderate cross-platform concordance |
| **9 Shared ECM Proteins** | **9 / 9** same sign (unadjusted Olink) | **7 / 9** same sign (hemolysis-adjusted Olink) | `NID1` and `EFEMP1` flip sign after Olink hemolysis adjustment |

**Caveat on Complement Biology:** Lower circulating `C8B` and `C9` concentrations in `PXD066022` are robust to Plate-2 exclusion, but total protein abundance alone cannot establish active complement consumption or membrane attack complex (MAC) deposition without measuring complement activation fragments (`C3a`, `C5a`, `sC5b-9`) and accounting for hepatic synthesis or sample-collection factors.

---

## 3. Limitations & Concrete Verification Roadmap

1. **Handling Artifact vs. Biological Erythrocyte Fragility:** Our observational audit + Candia et al. (2025) benchmark proves that >90% of Cinquina et al.'s elevated proteins are classic *in-vitro* hemolysis-responsive analytes, and shows a pronounced US home-draw excess ($g = +0.604$). However, because Italian hospital cases still show a modest excess ($g = +0.401$), **only direct laboratory measurements** can partition handling delay vs. intrinsic RBC fragility.
2. **Immediate Actionable Checks for the Original Cohorts:**
    - **Check spectrophotometric free hemoglobin / H-index and Olink hemolysis QC flags** on archived serum aliquots from `P1–P88`, `H1–H88`, and `C1–C176` (and compare draw-to-spin time between Italian controls, Italian cases, and US home draws).
    - **Publish a hemolysis-adjusted and Italy-only sensitivity table** alongside the original Cinquina et al. dataset so downstream pathway analyses and diagnostic panels do not treat RBC cytosolic lysis products as connective-tissue disease pathways.
    - **Orthogonal validation of `MYOC` and `CA14`:** Measure serum/plasma `MYOC` and `CA14` by targeted ELISA or PRM-MS in an independent cohort with **site-matched, same-day hospital controls** (and test `MYOC` / `CA14` / `COMP` in the MUSC/Norris biobank).
    - **Prospective evaluation of `COMP` & 6-Protein ECM Score:** Test whether `COMP` and co-varying cartilage/tendon ECM proteins stratify structural connective-tissue phenotypes across the upcoming 2026–2027 International Consortium hEDS/HSD criteria rather than relying on the 2017 binary cutoff alone.

---

## 4. Reproducibility & Verification Commands

All numerical results and figures in this report are reproduced directly from raw public files using three self-contained Python scripts in [github.com/barber5/heds](https://github.com/barber5/heds):

```bash
# 1. Independent Candia et al. (2025) experimental hemolysis validation (41/45 = 91.1%, r = +0.486)
python3 scripts/audit_candia_hemolysis_validation.py

# 2. Cinquina et al. (2026) Olink hemolysis audit + Griggs/Norris DIA-MS (PXD066022) NoPlate2 audit
python3 scripts/run_heds_proteomics_audit.py

# 3. Corrected Italy/USA site stratification, Italy-only 424-assay scan, and hEDS vs. HSD subgroup audit
python3 scripts/audit_olink_heds_vs_hsd.py
```

---

## 5. References

1. Cinquina V, Chiarelli N, Ritelli M, et al. Serum proteomic profiling of hypermobile Ehlers-Danlos syndrome and hypermobility spectrum disorders reveals shared molecular signatures. *Clinical Proteomics*. 2026;23:12. `PMID: 41794655` | `doi:10.1186/s12014-026-09588-2`.
2. Mendoza-Londono R, et al. The 2026 International Classification of Ehlers-Danlos Syndromes and Hypermobility Spectrum Disorders: Framework Overview. *Am J Med Genet C Semin Med Genet*. 2026 Dec 2. `PMID: 43122515`.
3. Malfait F, et al. Redefining the Hypermobile Spectrum: Molecular and Clinical Considerations. *Am J Med Genet C Semin Med Genet*. 2026 Dec 2. `PMID: 43122514`.
4. Kazkaz H, et al. Clinical Phenotyping and Diagnostic Pathways Across hEDS and HSD. *Am J Med Genet C Semin Med Genet*. 2026 Dec 2. `PMID: 43122512`.
5. Hakim A, et al. Epidemiology, Comorbidities, and Clinical Priorities in the 2026 EDS/HSD Classification. *Am J Med Genet C Semin Med Genet*. 2026 Dec 2. `PMID: 43122508`.
6. Candia J, Fantoni G, Moaddel R, et al. Effects of *In Vitro* Hemolysis and Repeated Freeze-Thaw Cycles in Protein Abundance Quantification Using the SomaScan and Olink Assays. *Journal of Proteome Research*. 2025 May 2;24(5). `PMID: 40249843` | `PMC12053949` | `doi:10.1021/acs.jproteome.5c00069` | OSF: `doi:10.17605/OSF.IO/9RWSQ`.
7. Griggs M, Gensemer C, Norris RA, et al. Plasma proteomic profiling identifies complement and extracellular matrix dysregulation in hypermobile Ehlers-Danlos syndrome. *ImmunoHorizons*. 2025. `PMC12448790` | PRIDE: `PXD066022`.
