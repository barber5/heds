# Experimental Hemolysis Signatures Are Strongly Enriched Among Elevated Serum Proteins in Hypermobile Ehlers-Danlos Syndrome and Hypermobility Spectrum Disorders

**Technical Audit Report (V4 — Send-Ready)**  
**Date:** December 12, 2026  
**Code & Portable Replication Repository:** [github.com/barber5/heds](https://github.com/barber5/heds)  
**Scope Note:** The main body of this report evaluates experimental hemolysis sensitivity, externally weighted sample-quality sensitivity, Cinquina et al.'s top-3 classifier proteins (`MYOC`, `NUDT5`, `CLEC10A`), and hemolysis-adjusted case-control models in Cinquina et al. (*Clinical Proteomics* 2026;23(1):20, $n = 352$) [1] benchmarked against Candia et al. (*J Proteome Res* 2025;24(5):2517–2528) [6]. Secondary exploratory analyses (`hEDS vs. HSD` subgroup associations and cross-platform comparison with Griggs et al. *ImmunoHorizons* 2025, serum DIA-MS `PXD062941` [7]) are presented separately in Appendices A and B.

---

## Executive Summary

In March 2026, Cinquina et al. (*Clinical Proteomics*, 23:20, `PMID: 41794655`) published the largest affinity-proteomics study of hypermobile Ehlers-Danlos syndrome (hEDS) and hypermobility spectrum disorders (HSD) to date ($n = 352$: 88 hEDS, 88 HSD, 176 controls; 424 QC-passed Olink Target 96 serum assays), reporting 69 differentially expressed proteins (50 elevated, 19 decreased) and finding no FDR-significant proteome-wide differences between hEDS and HSD [1]. Because this study provides molecular context alongside the December 2, 2026 International Consortium classification framework for hEDS and HSD [2–5], evaluating whether pre-analytical sample quality affects its elevated serum signals is directly relevant to downstream biomarker and nosology work.

Re-analyzing all 352 individual-level NPX profiles alongside an independent *in-vitro* experimental hemolysis study on Olink assays (Candia et al., 2025; OSF `10.17605/OSF.IO/9RWSQ`) [6] yields five core observations:

1. **Three-Marker Erythrocyte Index Elevation:** A composite of three canonical cytosolic red-blood-cell proteins (`CA1`, `CA2`, `BLVRB`) is elevated in cases versus controls (Hedges' $g = +0.498$, HC3 mean difference `+0.468`, 95% CI `+0.271 to +0.664`, Mann-Whitney $p = 5.21 \times 10^{-7}$). Within the 176 healthy controls alone, **50 of 69** published hits correlate with this index at $|\text{Pearson } r| \ge 0.30$ (**47 positive**, 3 negative; at $|r| \ge 0.50$: **31 positive**, 1 negative).
2. **Strong Overlap With Experimental Hemolysis (`41/45 = 91.1%`):** Of the 50 published increases, three built the index (`CA1`, `CA2`, `BLVRB`) and two lacked UniProt matches in Candia et al. (`PTPRJ`, `TOP2B`). Of the remaining **45 matched increases**, **41 (91.1%)** increased significantly under experimental *in-vitro* hemolysis in Candia et al. (Bonferroni $p < 0.05 / 1,472 = 3.40 \times 10^{-5}$; **42/45 [93.3%]** at BH-FDR $< 0.05$), compared with **33 of 167 (19.8%)** other proteins with positive case-control differences (**4.61-fold ratio of proportions**; **odds ratio 41.62**) and **1 of 19 (5.3%)** published decreases. Across all 400 matched non-index proteins, intra-control hemolysis correlation tracks Candia's experimental hemolysis slope (**Spearman $\rho = +0.4846$**; across 397 strict 1:1 matches, **$\rho = +0.4965$**).
3. **Externally Weighted 397-Protein Sensitivity Analysis:** Weighting standardized serum NPX values across all **397** strict 1:1 non-index matches by Candia's signed experimental hemolysis coefficients—using **no case labels** and excluding `CA1`, `CA2`, and `BLVRB`—recovers nearly identical effect sizes across every subgroup: All cases vs. controls ($g = +0.499$ vs. $+0.498$; full-cohort difference `+0.274` falling to `+0.061`, $p = 0.115$ after 3-marker adjustment), Italian cases vs. controls ($+0.401$ vs. $+0.400$), and US cases vs. controls ($+0.594$ vs. $+0.603$). Within controls, the two scores correlate at **Spearman $\rho = 0.7535$**, and in QC-passing unrelated probands vs. controls with plate adjustment (`143 vs. 169`), the score remains elevated ($\beta = +0.302$, 95% CI `+0.177 to +0.426`, $p = 2.19 \times 10^{-6}$, falling to `+0.071`, $p = 0.090$ upon adding the 3-marker index). Mathematically decomposing the weighted score shows that the **same 41 experimental matches carry 61.4% of absolute weights and account for 88.2% of the net case-control score difference**, so the two analyses share substantial underlying evidence rather than representing independent evidence streams.
4. **Cinquina's Top-3 Classifier Proteins & Robust `MYOC` Survival:** Among the three proteins Cinquina et al. ranked most influential in their classifier (`MYOC`, `NUDT5`, `CLEC10A`), separate HC3 case-control regressions show that **`NUDT5`** shrinks by **81.9%** upon index adjustment (`+0.478 → +0.086`, $q_{424} = 0.585$; control $r = +0.882$), whereas **`MYOC`** (`−0.463 → −0.487`, $q_{424} = 1.09 \times 10^{-8}$; control $r = -0.068$) and **`CLEC10A`** (`−0.213 → −0.203`, $q_{424} = 0.0359$; control $r = -0.077$) barely change (no classifier refit performed). Across 424-assay HC3 OLS models (5% BH-FDR), index adjustment reduces discoveries from **65 → 2 pooled** (`MYOC`, `CLEC10A`; **`61 → 2`** when removing the 3 index markers from the testing family), **14 → 2 Italy-only** (`MYOC`, `CA14`), **60 → 1 in QC-passing probands with plate adjustment** (**`MYOC`**, $q_{424} = 4.00 \times 10^{-7}$), and **7 → 1 in Italy QC-passing probands with plate adjustment** (**`MYOC`**, $q_{424} = 0.00189$).
5. **Physical Cause Remains Open — Actionable Request to the Study Team:** Although all 176 controls were Italian hospital draws, Italian cases were centrifuged within 1 hour, and US home-draw cases (`P45–P88`, `H45–H88`) were transported refrigerated within 24 hours [1], the **direct US vs. Italian case comparison is statistically inconclusive** (three-marker $g = +0.224$, difference `+0.218`, 95% CI `−0.070 to +0.506`, Mann-Whitney $p = 0.211$; age/sex/diagnosis-adjusted $p = 0.171$). Moreover, only **17 of 41** experimental matches carry Candia's erythrocyte-proteome flag (`RBC_flag`). Observational covariance and experimental susceptibility cannot establish whether red-cell damage arose from sample handling, shipping, or intrinsic erythrocyte fragility; checking archived free-hemoglobin measurements, hemolysis flags, and draw-to-processing timestamps is the direct test needed to adjudicate this signal.

---

## 1. Datasets & Reproducible Methods

| Dataset | Citation & Identifier | Platform & Matrix | Cohort / Design |
| :--- | :--- | :--- | :--- |
| **Cinquina et al. (2026)** | *Clin Proteomics* 2026;23(1):20; `PMID: 41794655`; `PMC13081554`; `MOESM4/5/6/8` [1] | Olink Target 96 (5 panels, 424 QC-passed assays); **Serum** | $n = 352$: 88 hEDS (`P1–44` Italy, `P45–88` USA), 88 HSD (`H1–44` Italy, `H45–88` USA), 176 Controls (`C1–176` all Italy); 151 unrelated probands (143 passing all 5 panel QC checks); 86 women among 88 US cases |
| **Candia et al. (2025)** | *J Proteome Res* 2025;24(5):2517–2528; `PMID: 40249843`; `PMC12053949`; OSF `10.17605/OSF.IO/9RWSQ` [6] | Olink Explore 1536 (`Olink_lme4_H.txt` & `Olink_lme4_H_RBC.txt`, `1,472` assays); **Plasma** | Experimentally induced *in-vitro* hemolysis and freeze-thaw cycles across 15 healthy donors (linear mixed-effects model) |
| **Griggs et al. (2025)** *(Appendix B)* | *ImmunoHorizons* 2025;9(10):vlaf044; `PMID: 40972649`; `PMC12448790`; PRIDE **`PXD062941`** [7] | Orbitrap DIA-MS (Spectronaut); **Serum** | Raw PRIDE runs: `35 X vs. 32 C` (`26 X vs. 27 C` excluding Plate 2); published analysis used `29` matched female pairs |

### Methodological Safeguards
- **Exact 352-Participant Parsing (`C5` Fix):** Sample IDs in `MOESM4` are stripped of leading/trailing whitespace prior to regex matching (retaining control `C5 `, yielding all `176` controls and `352` total participants).
- **Verified Site Mapping:** Per Cinquina et al. Methods and `MOESM6`, `P1–P44` and `H1–H44` are Italian clinic participants (centrifuged within 1 hour; all 10 male HSD participants reside in `H1–H44`), `P45–P88` and `H45–H88` are US home-draw participants (transported refrigerated to a lab within 24 hours; 86 of 88 female), and `C1–C176` are Italian controls.
- **Non-Circular Index & Experimental Matching:** The three-marker Erythrocyte Hemolysis Index averages standardized `CA1` (`P00915`), `CA2` (`P00918`), and `BLVRB` (`P30043`) across all 352 participants. These three proteins are strictly excluded from all Candia enrichment tables, cross-study correlations, and the 397-protein weighted score. Matching by unique UniProt accession yields **400** non-index proteins (`397` strict 1:1 matches excluding three multi-panel Candia targets).
- **Label-Free 397-Protein Weighted Score:** Each of the 397 strict 1:1 non-index serum assays was standardized across all 352 participants (setting 6 missing standardized values to zero), multiplied by its signed Candia experimental hemolysis slope (`H`), and divided by $\sum |H|$. No patient labels were used to select assays or weights, and each participant contributes a single observation.
- **Statistical Models:** Case-control regressions across 424 assays use OLS with MacKinnon-White HC3 heteroskedasticity-consistent standard errors (matching `statsmodels` `cov_type="HC3"`) and Benjamini-Hochberg FDR ($q_{424} < 0.05$). Every estimate and 95% CI in Figure Panel D is plotted dynamically from the same HC3 model.

---

## 2. Primary Hemolysis Audit Results

![V3 Experimental Hemolysis Enrichment & 397-Protein Reconstruction](../figures/heds_hemolysis_audit_v3.png)

### 2.1 Protein-Level Overlap With Experimental Hemolysis (Candia et al., 2025)

In Cinquina et al.'s `176` healthy controls, **50 of 69** published differentially expressed proteins correlate with the three-marker index at $|\text{Pearson } r| \ge 0.30$ (**47 positive**, 3 negative), and **32 of 69** at $|r| \ge 0.50$ (**31 positive**, 1 negative). Benchmarking Cinquina's 424 assays against Candia et al.'s experimental *in-vitro* hemolysis dataset (excluding `CA1`, `CA2`, `BLVRB`) demonstrates strong protein-level concordance (**Figure, Panels A–B**):

| Cinquina et al. (2026) Category (Excl. `CA1`, `CA2`, `BLVRB`) | Matched Unique UniProt ($n$) | Candia Experimental Increase ($p < 0.05 / 1,472$) | Candia BH-FDR Increase ($q < 0.05$) | Candia `RBC_flag` Among Bonf. Matches | Median Candia Slope ($H$, NPX) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Published hEDS/HSD Increases** | **45** | **41 / 45 (91.1%)** | **42 / 45 (93.3%)** | **17 / 41** | **+2.208** |
| **Other Positive Case-Control Differences (NS)** | 167 | 33 / 167 (19.8%) | 45 / 167 (27.0%) | 11 / 33 | +0.023 |
| **Other Negative/Zero Case-Control Differences (NS)** | 169 | 17 / 169 (10.1%) | 30 / 169 (17.8%) | 3 / 17 | +0.005 |
| **Published hEDS/HSD Decreases** | **19** | **1 / 19 (5.3%)** | **2 / 19 (10.5%)** | **0 / 1** | **−0.006** |

- **Enrichment Magnitude & Correlation Caveat:** Comparing published increases (`41/45 = 91.1%`) against other positive case-control differences (`33/167 = 19.8%`) yields a **4.61-fold ratio of proportions** and an **odds ratio of 41.62** (nominal Fisher $p = 6.41 \times 10^{-19}$; versus published decreases: **17.3-fold ratio of proportions**, **odds ratio 184.5**). Because proteins within a serum panel co-vary, Fisher's exact test assumes exchangeable protein labels and its nominal $p$-value should not be treated as a summary of 400 independent observations.
- **Cross-Study Rank Correlation:** Across all 400 matched non-index proteins, Cinquina's intra-control Spearman correlation with the three-marker index tracks Candia's experimental hemolysis slope at **Spearman $\rho = +0.4846$** (**$\rho = +0.4965$** across 397 strict 1:1 matches; using intra-control Pearson $r$ yields **$\rho = +0.4604$** across 397 matches).
- **Mechanistic Restraint:** Only **17 of the 41** experimental hemolysis matches carry Candia's erythrocyte-proteome annotation (`RBC_flag`) in Supplementary Data 6. While an absent flag is inconclusive, experimental hemolysis can alter Olink NPX readouts through multiple mechanisms—including indirect release, proteolytic effects, or assay interference—rather than solely direct cytosolic RBC leakage.

### 2.2 Externally Weighted 397-Protein Sensitivity Analysis & Score Decomposition

To evaluate participant-level hemolysis susceptibility without using `CA1`, `CA2`, `BLVRB`, or any hEDS/HSD case labels to pick proteins, we constructed a single externally weighted score per participant across the 397 strict 1:1 non-index matches using signed Candia experimental hemolysis coefficients (**Figure, Panel C**):

| Comparison | Three-Marker Index Hedges' $g$ | 397-Protein Weighted Score Hedges' $g$ | Weighted Score Mean Difference (HC3 95% CI) | Three-Marker Mean Difference (HC3 95% CI; MW $p$) |
| :--- | :---: | :---: | :---: | :---: |
| **All Cases vs. Italian CTRLs (`176 vs. 176`)** | **+0.498** | **+0.499** | **+0.274** (`+0.159 to +0.389`) | `+0.468` (`+0.271 to +0.664`; $p = 5.21 \times 10^{-7}$) |
| **Italian Cases vs. Italian CTRLs (`88 vs. 176`)** | **+0.400** | **+0.401** | **+0.217** (`+0.081 to +0.353`) | `+0.359` (`+0.131 to +0.587`; $p = 6.29 \times 10^{-4}$) |
| **US Cases vs. Italian CTRLs (`88 vs. 176`)** | **+0.603** | **+0.594** | **+0.331** (`+0.186 to +0.476`) | `+0.577` (`+0.319 to +0.835`; $p = 1.83 \times 10^{-6}$) |
| **Direct US vs. Italian Cases (`88 vs. 88`)** | **+0.224** | **+0.208** | **+0.114** (`−0.048 to +0.276`) | `+0.218` (`−0.070 to +0.506`; $p = 0.211$) |

Key properties and decomposition of this externally weighted sensitivity analysis:

- **Shared Evidence Decomposition:** Decomposing the `+0.274` pooled case-control difference by protein group shows that the **same 41 experimental matches** carry **61.4%** of absolute weights and contribute **88.23%** (`+0.242`) of the net difference, the other **4** published increases contribute **0.31%**, and the remaining **352** proteins contribute **11.46%**. Thus, while externally derived weights recover the observed pattern without diagnosis labels, this sensitivity analysis shares substantial underlying evidence with the 41-protein overlap—and `88.2%` is strictly a mathematical decomposition of the score, not a percentage of disease differences caused by hemolysis.
- **Consistent Attenuation After Three-Marker Adjustment:** Within controls alone, the externally weighted score correlates closely with the three-marker index (**Spearman $\rho = 0.7535$**). In the **full cohort (`176 vs. 176`)**, adjusting for the three-marker index reduces the weighted case-control difference from **`+0.274` to `+0.061`** (HC3 95% CI `−0.015 to +0.136`, $p = 0.115$). In **QC-passing unrelated probands vs. controls with Olink plate adjustment (`143 vs. 169`)**, the score is elevated at **`+0.302`** (HC3 95% CI `+0.177 to +0.426`, $p = 2.19 \times 10^{-6}$) and falls to **`+0.071`** (HC3 95% CI `−0.011 to +0.154`, $p = 0.090$) when the three-marker index is added to the same model.
- **Overlapping Freeze-Thaw Signal & Inconclusive Shipping Contrast:** Weighting the same 397 proteins by Candia's freeze-thaw coefficient (`FT`) also shows a modest case-control elevation (raw $g = +0.265$, HC3 $p = 0.0129$). Although US home-draw cases (`86` women of `88`; refrigerated transport within 24 hours vs. 1-hour centrifugation in Italy [1]) had the highest mean score, the direct US vs. Italian case comparison is **not statistically conclusive** (three-marker Mann-Whitney $p = 0.211$; age-, sex-, and diagnosis-adjusted HC3 $p = 0.171$; 397-protein adjusted $p = 0.251$), and both scores are already elevated within Italy alone ($g = +0.400 / +0.401$). These cohorts cannot establish a shipping effect without actual timestamps and direct free-hemoglobin assays.

### 2.3 Cinquina's Top-3 Classifier Proteins & Multi-Specification HC3 OLS Screens

Cinquina et al. highlighted **`MYOC`**, **`NUDT5`**, and **`CLEC10A`** as the three most influential features in their diagnostic classifier [1]. Examining these three proteins in separate HC3 case-control regressions (without refitting their classifier) reveals a sharp divergence:

| Classifier Top-3 Protein | Unadjusted HC3 $\beta$ (NPX) | Index-Adjusted HC3 $\beta$ (95% CI) | Attenuation | Control Pearson $r$ With Index | Adjusted $q_{424}$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`MYOC`** | −0.463 | **−0.487** (`−0.630 to −0.344`) | −5.0% (unchanged/stronger) | −0.068 | **$1.09 \times 10^{-8}$** |
| **`NUDT5`** | +0.478 | **+0.086** (`−0.006 to +0.179`) | **81.9% shrinkage** | **+0.882** | 0.585 (NS) |
| **`CLEC10A`** | −0.213 | **−0.203** (`−0.309 to −0.097`) | 4.6% (minimal change) | −0.077 | **0.0359** |

Extending the 424-assay HC3 OLS screen (5% Benjamini-Hochberg FDR) across four complementary specifications—including removing the 3 index markers from the testing family (`421` assays) to eliminate any self-adjustment objection, and restricting to QC-passing unrelated probands and controls with plate adjustment—consistently isolates **`MYOC`** (**Figure, Panel D**):

| Analysis Specification (HC3 OLS, 5% BH-FDR) | Assays Tested | Before Index Adjustment | After Index Adjustment | Surviving Proteins (`q < 0.05`) |
| :--- | :---: | :---: | :---: | :--- |
| **Pooled (`176` cases vs. `176` controls)** | 424 | **65** | **2** | **`MYOC`** ($q = 1.09 \times 10^{-8}$), **`CLEC10A`** ($q = 0.0359$) |
| **Pooled, Excluding 3 Index Markers** | 421 | **61** | **2** | **`MYOC`**, **`CLEC10A`** (identical survivors) |
| **Italy-Only (`88` Italian cases vs. `176` controls)** | 424 | **14** | **2** | **`MYOC`** ($q = 5.12 \times 10^{-5}$), **`CA14`** ($q = 0.00403$) |
| **QC-Passing Probands + Plate (`143` vs. `169`)** | 424 | **60** | **1** | **`MYOC`** ($q = 4.00 \times 10^{-7}$) |
| **Italy QC-Passing Probands + Plate** | 424 | **7** | **1** | **`MYOC`** ($q = 0.00189$) |

*Precision Note:* In the restricted QC-passing proband + plate analyses, **`CA14`** and **`CLEC10A`** retain similar point estimates, so reduced sample size/precision contributes to their drop below 5% FDR. The next three Italy-only pooled ranks by $p$-value after `MYOC` and `CA14` are `EGFL7` ($\beta = -0.218$, $q_{424} = 0.105$), `COMP` ($\beta = -0.259$, $q_{424} = 0.105$), and `CLEC10A` ($\beta = -0.201$, $q_{424} = 0.114$).

| Gene | UniProt | Pooled HC3 Adj. $\beta$ (95% CI; $q_{424}$) | Italy-Only HC3 Adj. $\beta$ (95% CI; $q_{424}$) | Candia 2025 Exp. Slope $H$ ($p$; $q$) |
| :--- | :---: | :--- | :--- | :---: |
| **`MYOC`** | `Q99972` | **−0.487** (`−0.630 to −0.344`; **$1.1 \times 10^{-8}$**) | **−0.512** (`−0.701 to −0.323`; **$5.1 \times 10^{-5}$**) | +0.083 ($p = 0.053$; $q = 0.107$) |
| **`CA14`** | `Q9ULX7` | −0.185 (`−0.294 to −0.076`; 0.094) | **−0.294** (`−0.429 to −0.160`; **0.0040**) | −0.011 ($p = 0.743$; $q = 0.842$) |
| **`CLEC10A`** | `Q8IUN9` | **−0.203** (`−0.309 to −0.097`; **0.036**) | −0.201 (`−0.325 to −0.077`; 0.114) | −0.072 ($p = 0.096$; $q = 0.181$) |
| **`COMP`** | `P49747` | −0.217 (`−0.339 to −0.094`; 0.076) | −0.259 (`−0.413 to −0.105`; 0.105) | −0.006 ($p = 0.831$; $q = 0.897$) |
| *`CA1`* *(index)* | `P00915` | Index marker | Index marker | **+3.031** ($p = 3.9 \times 10^{-54}$) |
| *`CA2`* *(index)* | `P00918` | Index marker | Index marker | **+1.193** ($p = 1.4 \times 10^{-30}$) |
| *`BLVRB`* *(index)* | `P30043` | Index marker | Index marker | **+3.082** ($p = 7.3 \times 10^{-52}$) |

*Note on `MYOC` and non-significance:* Although `MYOC`, `CA14`, and `CLEC10A` were not significantly elevated under experimental hemolysis in Candia et al., `MYOC` showed a small nonsignificant positive slope ($H = +0.083, p = 0.053$). A nonsignificant test cannot demonstrate complete immunity to hemolysis; however, any positive hemolysis artifact would act *against* (not produce) the strong **downregulation** observed for `MYOC` in hEDS/HSD cases, making `MYOC` a particularly compelling candidate for orthogonal replication.

---

## 3. Limitations & Concrete Request to the Study Team

1. **Platform & Matrix Differences:** Candia et al. (2025) analyzed EDTA **plasma** on **Olink Explore 1536** across 15 donors, whereas Cinquina et al. (2026) analyzed **serum** on **Olink Target 96** across 352 participants. The 397-protein weighted score reuses the same 352 participants and does not constitute independent patient replication.
2. **Cause Remains Unresolved Without Direct Sample QC:** Neither assay susceptibility nor covariate adjustment establishes *when* red-cell damage occurred (draw, clotting, delay to centrifugation, shipping, or hypothetical biological RBC fragility) or whether it accounts for any specific patient-control difference.
3. **Actionable Next Steps:**
   - **Direct sample-quality audit:** Compare archived spectrophotometric free-hemoglobin / H-index measurements, Olink hemolysis QC flags, and exact draw-to-centrifugation timestamps against the three-marker index within Italian controls, Italian cases, and US cases.
   - **Sensitivity reporting:** Consider appending a hemolysis-adjusted and Italy-only sensitivity table to prevent downstream pathway analyses from interpreting hemolysis-sensitive analytes as connective-tissue disease mechanisms.
   - **Orthogonal replication:** Test **`MYOC`** and **`CA14`** via targeted ELISA or mass spectrometry in an independent cohort with site-matched, same-day hospital controls.

---

## Appendix A: Exploratory `hEDS vs. HSD` Subgroup Analysis (`COMP` & Coded 6-Protein Composite)

*Note: Moved to Appendix so the primary correspondence remains focused on the hemolysis audit. Earlier drafts mislisted the 6-protein composite; the exact coded composite in `scripts/audit_olink_heds_vs_hsd.py` averages standardized **`MYOC`, `COMP`, `BMP4`, `PDGFRA`, `CLEC10A`, and `SMOC2`**.*

In direct parametric comparisons between hEDS ($n = 88$) and HSD ($n = 88$), **`COMP`** is lower in hEDS both unadjusted ($g = -0.497$, $p = 0.00101$) and after full adjustment for hemolysis, site, sex, and age ($p = 0.00159$; consistent with Cinquina Additional Table 7's nominal Mann-Whitney $p = 0.0051$, adj $p = 0.0635$), with concordant direction in Italy ($g = -0.560$, adj $p = 0.0319$), USA ($g = -0.421$, adj $p = 0.0776$), and unrelated probands ($n = 151$, adj $p = 0.0015$). The coded 6-protein composite (**`MYOC`, `COMP`, `BMP4`, `PDGFRA`, `CLEC10A`, `SMOC2`**) shows a parallel association (unadjusted $p = 0.00191$; full covariate-adjusted $p = 0.00210$; Italy $g = -0.577$, USA $g = -0.357$).

Crucially, **hemolysis adjustment barely changes either result**—the signal was already present unadjusted. Within the 6-protein family, `COMP` has targeted BH-FDR $q_6 = 0.0095$, but across all 424 assays `COMP` does **not** survive panel-wide FDR ($q_{424} = 0.219$; in-sample rank AUC = `0.644`), and the composite shows little convincing prediction of clinical symptom burden within diagnostic groups. We therefore frame `COMP` and the 6-protein score strictly as **exploratory subgroup candidates** requiring external replication.

---

## Appendix B: Exploratory Cross-Platform Comparison With Griggs et al. (`PXD062941`, Serum DIA-MS)

Griggs et al. (*ImmunoHorizons* 2025;9(10):vlaf044, `PMID: 40972649`, `PMC12448790`; corresponding author Cortney Gensemer) profiled **serum** by DIA mass spectrometry and deposited raw Spectronaut outputs under PRIDE accession **`PXD062941`** [7]. While the published paper analyzed `29` matched female pairs, the deposited PRIDE sample sheet and Spectronaut tables contain `35` hEDS (`X`) and `32` control (`C`) runs (`Norris_Report_full.tsv`) and `26 X vs. 27 C` runs excluding a batch-shifted Plate 2 (`Norris_Report_noplate2.tsv`) without age or pairing identifiers. Until the inclusion and pairing key is reconciled against the published 29-pair subset, all `35 vs. 32` / `26 vs. 27` analyses should be treated as exploratory.

- **Plate-2 Exclusion Robustness (`26 X vs. 27 C`):** Both **`C8B`** ($g = -1.104$, adj $q = 0.0308$) and **`PON1`** ($g = +1.150$, adj $q = 0.0308$) remain FDR-significant after excluding Plate 2, whereas MS **`COMP`** weakens consistently on adjusted $p$-value from full-run $g = -0.488$ (adj $p = 0.0733$) to Plate-2-excluded $g = -0.302$ (adj $p = 0.271$, $q = 0.706$). Lower circulating `C8B` alone cannot establish active complement consumption without cleavage-fragment assays (`C3a`, `C5a`, `sC5b-9`).
- **Complete `2 × 2` Cross-Platform Sensitivity Matrix (53 Shared Quantified Proteins; 9 Shared ECM Proteins):**

| DIA-MS Runs (`PXD062941`) | Olink Model (`Cinquina 2026`) | Same Sign / 53 | ECM Same Sign / 9 | Spearman $\rho$ ($p$) |
| :--- | :--- | :---: | :---: | :---: |
| **Full (`35 X vs. 32 C`)** | Unadjusted (`Hedges' g`) | 37 / 53 | 9 / 9 | **+0.371** ($p = 0.0062$) |
| **Full (`35 X vs. 32 C`)** | 3-Marker Index-Adjusted (`NPX β`) | 31 / 53 | 7 / 9 (`NID1`, `EFEMP1` flip) | **+0.267** ($p = 0.0529$) |
| **Plate 2 Excluded (`26 X vs. 27 C`)** | Unadjusted (`Hedges' g`) | 33 / 53 | 8 / 9 (`EFEMP1` disagrees) | **+0.406** ($p = 0.0026$) |
| **Plate 2 Excluded (`26 X vs. 27 C`)** | 3-Marker Index-Adjusted (`NPX β`) | 31 / 53 | 8 / 9 (`NID1` disagrees) | **+0.298** ($p = 0.0305$) |

---

## 4. Portable Reproducibility Commands

All scripts in [github.com/barber5/heds](https://github.com/barber5/heds) use relative paths and CLI arguments (`--data-dir`, `--out-dir`) with zero local machine paths:

```bash
# 1. Candia 2025 experimental validation, 397-protein weighted score, and 424-assay HC3 OLS models
python3 scripts/audit_candia_hemolysis_validation.py --data-dir data --out-dir results

# 2. Render V3 4-panel figure dynamically from results JSON (zero hard-coded estimates)
python3 scripts/render_heds_hemolysis_v3_figure.py --data-dir data --results-dir results --out-file figures/heds_hemolysis_audit_v3.png

# 3. Appendix A & B audits (coded 6-protein hEDS vs. HSD + Griggs PXD062941 2x2 sensitivity)
python3 scripts/audit_olink_heds_vs_hsd.py --data-dir data
python3 scripts/run_heds_proteomics_audit.py --data-dir data --out-dir results
```

---

## 5. References (Verified Publisher Metadata)

1. Cinquina V, Carini G, Chiarelli N, Vezzoli M, et al. Proximity extension assay-based serum proteomic profiling identifies shared protein signatures in hypermobile Ehlers-Danlos syndrome and hypermobility spectrum disorders. *Clinical Proteomics*. 2026 Mar 7;23(1):20. `PMID: 41794655` | `PMC13081554` | `doi:10.1186/s12014-026-09588-2`.
2. Mendoza-Londono R, Bloom L, Bowen J, Byers PH, et al. The Road to 2026 Steering Committee: Review of the Ehlers-Danlos Syndromes and Hypermobility Spectrum Disorders, and Rationale for Classification and Nomenclature Recommendations. *Am J Med Genet C Semin Med Genet*. 2026 Dec 2. `PMID: 43122515` | `doi:10.1002/ajmg.c.70056`.
3. Malfait F, Bowen J, Byers PH, van Dijk F, et al. A Dyadic Classification Framework for the Ehlers-Danlos Syndromes. *Am J Med Genet C Semin Med Genet*. 2026 Dec 2. `PMID: 43122514` | `doi:10.1002/ajmg.c.70042`.
4. Kazkaz H, Malfait F, Hakim A, Bloom L, et al. Rethinking Hypermobile Ehlers-Danlos Syndrome and Hypermobility Spectrum Disorders: Collaborative Efforts of the International Consortium to Progress Understanding, Diagnosis, and Care. *Am J Med Genet C Semin Med Genet*. 2026 Dec 2. `PMID: 43122512` | `doi:10.1002/ajmg.c.70032`.
5. Hakim AJ, Francomano CA. A Staged Evidence Development Framework for Diagnostic Criteria in the Absence of a Biological Gold Standard. Commentary on Hypermobile Ehlers-Danlos Syndrome and Hypermobility Spectrum Disorders. *Am J Med Genet C Semin Med Genet*. 2026 Dec 2. `PMID: 43122508` | `doi:10.1002/ajmg.c.70025`.
6. Candia J, Fantoni G, Moaddel R, Delgado-Peraza F, et al. Effects of *In Vitro* Hemolysis and Repeated Freeze-Thaw Cycles in Protein Abundance Quantification Using the SomaScan and Olink Assays. *Journal of Proteome Research*. 2025 May 2;24(5):2517–2528. `PMID: 40249843` | `PMC12053949` | `doi:10.1021/acs.jproteome.5c00069` | OSF: `doi:10.17605/OSF.IO/9RWSQ`.
7. Griggs M, Daylor V, Petrucci T, Weintraub A, et al. Proteomic discoveries in hypermobile Ehlers-Danlos syndrome reveal insights into disease pathophysiology. *ImmunoHorizons*. 2025 Sep 17;9(10):vlaf044. `PMID: 40972649` | `PMC12448790` | `doi:10.1093/immhor/vlaf044` | PRIDE: `PXD062941`.
