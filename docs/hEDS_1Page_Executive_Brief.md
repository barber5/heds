# Which Serum Proteins in hEDS and HSD Are Sensitive to Hemolysis?

**1-Page Research Brief (V4)** · **Date:** December 12, 2026 · **Full Technical Report, Appendix & Portable Code:** [github.com/barber5/heds](https://github.com/barber5/heds)

---

### Summary
In March 2026, Cinquina et al. (*Clinical Proteomics*, 23(1):20, `PMID: 41794655`) analyzed 424 Olink Target 96 serum assays across 352 participants (88 hEDS, 88 HSD, 176 Italian controls), reporting 69 differentially expressed proteins (50 elevated, 19 decreased). Comparing those 424 assays against an independent *in-vitro* experimental hemolysis study on Olink assays (Candia et al., *J Proteome Res* 2025;24(5):2517–2528, `PMID: 40249843`, OSF `10.17605/OSF.IO/9RWSQ`) shows that experimental hemolysis raised measured levels of **41 of 45 (91.1%)** matched published increases. The original serum aliquots merit a direct check for red-cell damage before interpreting those elevated proteins as disease biology.

### 1. Experimental Hemolysis Match (`41 / 45 = 91.1%`)
Across all 352 participants (retaining all 176 controls after stripping trailing whitespace on `C5`), a three-marker Erythrocyte Hemolysis Index (`CA1`, `CA2`, `BLVRB` mean Z) is elevated in cases versus controls (**Hedges' $g = +0.498$**, HC3 mean diff `+0.468`, 95% CI `+0.271 to +0.664`, Mann-Whitney $p = 5.21 \times 10^{-7}$). Within the 176 controls alone, **50 of 69** published hits correlate with this index at $|\text{Pearson } r| \ge 0.30$ (47 positive, 3 negative). Of the 50 published increases, three built the index and two lacked UniProt matches (`PTPRJ`, `TOP2B`). Of the remaining **45 matched increases**, **41 (91.1%)** increased significantly under experimental hemolysis in Candia et al. ($p < 0.05/1,472$; **42/45 [93.3%]** at BH-FDR $< 0.05$), compared with **33/167 (19.8%)** other positive differences (**4.61-fold ratio of proportions**, **odds ratio 41.62**) and **1/19 (5.3%)** published decreases. Only **17/41** positive matches carry Candia's `RBC_flag` (11/33 in other positive, 3/17 in other negative), reflecting that assay susceptibility can involve indirect or interference mechanisms beyond direct RBC lysis.

### 2. Externally Weighted 397-Protein Sensitivity Analysis (Shared Evidence)
Weighting standardized serum measurements across **397** strict 1:1 non-index matches by signed Candia experimental hemolysis slopes—using **no diagnosis labels** and excluding `CA1`, `CA2`, and `BLVRB`—recovers nearly identical case-control effect sizes in the same 352 participants (**All cases $g = +0.499$ vs. $+0.498$**; **Italy $+0.401$ vs. $+0.400$**; **US $+0.594$ vs. $+0.603$**; control Spearman $\rho = 0.753$). Adding the three-marker index reduces the full-cohort weighted difference from **`+0.274` to `+0.061`** ($p = 0.115$), and in QC-passing unrelated probands vs. controls with plate adjustment (`143 vs. 169`) from **`+0.302`** ($p = 2.19 \times 10^{-6}$) to **`+0.071`** ($p = 0.090$). Decomposing the score shows that the **same 41 experimental matches carry 61.4% of absolute weights and account for 88.2% of the net weighted difference**—confirming that external weights recover the pattern without case labels while sharing substantial underlying evidence with the 41-protein overlap.

### 3. Impact on Cinquina's Top-3 Classifier Proteins & Multi-Screen `MYOC` Survival
Cinquina et al. highlighted **`MYOC`**, **`NUDT5`**, and **`CLEC10A`** as the three most influential features in their diagnostic classifier. In separate HC3 OLS case-control regressions (424 assays, 5% BH-FDR; no classifier refit), **`NUDT5`** shrinks by **81.9%** upon index adjustment, whereas **`MYOC`** and **`CLEC10A`** barely move:

| Cinquina Top-3 Classifier Protein | Unadjusted HC3 $\beta$ | Index-Adjusted HC3 $\beta$ (95% CI) | Attenuation | Control Pearson $r$ | Adjusted $q_{424}$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`MYOC`** | −0.463 | **−0.487** (`−0.630 to −0.344`) | −5.0% (stable) | −0.068 | **$1.09 \times 10^{-8}$** |
| **`NUDT5`** | +0.478 | **+0.086** (`−0.006 to +0.179`) | **81.9% shrinkage** | **+0.882** | 0.585 (NS) |
| **`CLEC10A`** | −0.213 | **−0.203** (`−0.309 to −0.097`) | 4.6% (stable) | −0.077 | **0.0359** |

Across all 424 assays (HC3 OLS, 5% BH-FDR), index adjustment reduces discoveries from **65 → 2 pooled** (`MYOC`, `CLEC10A`; **`61 → 2`** excluding the 3 index markers from the testing family), **14 → 2 in Italy alone** (`MYOC` $q = 5.1 \times 10^{-5}$, `CA14` $q = 0.0040$), **60 → 1 in QC-passing probands with plate adjustment** (**`MYOC`**, $q = 4.00 \times 10^{-7}$), and **7 → 1 in Italy QC-passing probands with plate adjustment** (**`MYOC`**, $q = 0.00189$). `CA14` and `CLEC10A` retain similar point estimates in the smaller restricted models, while **`MYOC`** survives every screen and any minor positive hemolysis effect (`MYOC` Candia $H = +0.083, p = 0.053$) would oppose rather than produce its observed downregulation.

### 4. Inconclusive Country Contrast & Direct Question for the Study Team
All 176 controls were Italian. Italian cases were centrifuged within 1 hour, whereas US home-draw cases (`86` women of `88`) were transported refrigerated within 24 hours. Although US cases have the highest mean score, the direct US vs. Italy difference is **inconclusive** (three-marker $g = +0.224$, diff `+0.218`, 95% CI `−0.070 to +0.506`, MW $p = 0.211$; age/sex/dx-adjusted $p = 0.171$), and both scores are already elevated within Italy alone. Candia et al. studied plasma from 15 donors on Olink Explore, whereas Cinquina et al. studied serum on Olink Target 96; observational covariance cannot distinguish sample handling from intrinsic biological differences.

> **Direct Question for the Study Team:** Do archived spectrophotometric free-hemoglobin or hemolysis-index readings track the three-marker index within Italian controls, Italian cases, and US cases? Collection-to-processing timestamps could also help interpret any association.
