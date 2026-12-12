# Draft Correspondence / Letter to the Editor

**Target Journal:** *Clinical Proteomics* (Letter to the Editor regarding Cinquina et al., *Clin Proteomics* 2026; DOI: `10.1186/s12014-026-09588-2`, PMID `41794655`) — *adaptable as a concise Correspondence to AJMG Part C ahead of Special Issue 2 (March/April 2027)*

**Proposed Title:** Pre-analytical erythrocyte hemolysis confounds serum intracellular signatures in hEDS/HSD and masks a cross-continent extracellular matrix severity gradient separating hEDS from HSD

**Author(s):** Rick Barber *(add any co-authors / affiliations prior to submission)*
**Code & Reproducibility Repository:** `https://github.com/barber5/heds`

---

### To the Editor,

We read with great interest the multi-center serum proteomic study by Cinquina et al. (*Clin Proteomics* 2026; PMID `41794655`) profiling 352 individuals (`88` hEDS, `88` HSD, and `176` controls across Italy and the USA) using Olink Target-96 proximity extension assays (PEA) [1]. We commend the authors for releasing complete individual-level NPX matrices (`MOESM4`), assay QC lists (`MOESM5`), and patient clinical metadata (`MOESM6`), enabling transparent secondary analysis. Because the study's central conclusions — 69 predominantly upregulated intracellular signaling proteins and proteomic equivalence between hEDS and HSD — carry immediate clinical weight following the December 2, 2026 International Consortium nosology recommendations (*AJMG Part C*; PMIDs `43122515`, `43122514`, `43122512`, `43122508`) [2], we performed a sample-level quality-control and cross-platform reconciliation audit alongside the independent US unbiased DIA-MS serum study by Griggs et al. (`PXD062941`; PMID `40972649`) [3] and the Brescia group's dermal fibroblast RNA-seq (`GSE218012`; PMID `36552803`) [4] and miRNome (`GSE341764`; PMID `42883872`) [5] cohorts.

#### 1. Erythrocyte Hemolysis Explains the Majority of Upregulated Olink Hits
Inspection of the `352 × 424` QC-passed NPX matrix revealed that three of the top-ranked "upregulated" hEDS/HSD proteins — **`CA2`** (`#5`, $+0.94$ NPX), **`CA1`** (`#8`, $+0.88$ NPX), and **`BLVRB`** (`#10`, $+0.47$ NPX) — are the three canonical erythrocyte hemolysis contamination markers established for plasma/serum proteomics QC (Geyer et al., *EMBO Mol Med* 2019; PMID `31566909`) [6]. A composite 3-gene **Erythrocyte Hemolysis Index** (mean standardized $z$-score of `CA1`, `CA2`, `BLVRB`) was strongly elevated in affected patients versus controls (**Hedges' $g = +0.498$, Mann–Whitney $p = 5.21 \times 10^{-7}$**), equally across hEDS ($g = +0.488$, mean $z = +0.223$) and HSD ($g = +0.518$, mean $z = +0.244$; hEDS vs. HSD $p = 0.748$), and most pronounced in Italian clinic draws (`hEDS_ITA` $g = +0.675$, `hEDS_USA` $g = +0.308$).

Three independent lines of evidence confirm that erythrocyte lysis — rather than active systemic pathway upregulation — drives the majority of unadjusted Olink associations:
1. **Intra-control covariation:** Restricted strictly to the `176` *healthy controls*, **`50` of `69` (`72%`)** published DEPs correlated with the Hemolysis Index at $|r_{\text{CTRL}}| \ge 0.30$ and **`32` of `69` (`46%`)** at $|r_{\text{CTRL}}| \ge 0.50$, including `NUDT5` ($r = +0.88$), `PARK7` ($r = +0.83$), `MIF` ($r = +0.80$), `MAP4K5` ($r = +0.75$), `FOXO1` ($r = +0.69$), and `SMAD1` ($r = +0.68$).
2. **Collapse upon hemolysis adjustment:** Modeling all `424` QC-passed assays with heteroskedasticity-robust OLS (`NPX ~ Affected + Hemolysis_Index`, HC3) reduced BH-FDR $< 0.05$ discoveries from **`65` to `2` (`MYOC`, `CLEC10A`)**, attenuating intracellular signaling hits by `69%–89%` (`NUDT5` $-82\%, q = 0.585$; `PARK7` $-87\%, q = 0.829$; `FOXO1` $-69\%, q = 0.581$; `SMAD1` $-72\%, q = 0.675$). Matching strictly to low-hemolysis samples (`Hemolysis_Index <= 0.25`, `n = 98` affected vs. `138` controls) likewise left only `3` BH-FDR $< 0.05$ assays.
3. **Opposite direction in patient dermal fibroblasts:** Every hemolysis-linked cytosolic Olink protein represented among the `952` hEDS/HSD dermal fibroblast DEGs (`GSE218012`) exhibited the *opposite* direction in tissue — elevated in unadjusted serum yet downregulated in patient fibroblasts and targeted by upregulated miRNAs (`GSE341764`): `FOXO1` (`+0.57` NPX vs. `-1.80×` fibro), `MAP4K5` (`+0.85` vs. `-1.71×`), `SMAD1` (`+0.34` vs. `-1.63×`), `RASSF2` (`+0.29` vs. `-1.93×`), and `STXBP3` (`+0.13` vs. `-1.50×`). Even if subtle biological red-cell fragility contributed alongside pre-analytical venipuncture/processing differences between clinic patients and blood-donor controls, intracellular erythrocyte leakage cannot be interpreted as active serum signaling without hemolysis control.

#### 2. Hemolysis Correction Sharpens True Extracellular Matrix Signals and Reconciles US DIA-MS
Crucially, hemolysis adjustment does *not* empty the Olink dataset of biological signal — it sharpens a highly reproducible **downregulated extracellular matrix and stromal-immune signature** with near-zero hemolysis correlation (`|r_hemo_CTRL| <= 0.08`): **`MYOC`** strengthens after adjustment ($\beta_{\text{adj}} = -0.487, p = 2.57 \times 10^{-11}, q = 1.09 \times 10^{-8}$; Italy $g = -0.67$, USA $g = -0.78$), followed by **`CLEC10A`** ($\beta_{\text{adj}} = -0.203, p = 1.69 \times 10^{-4}, q = 0.036$) and **`COMP` (Thrombospondin-5)** ($\beta_{\text{adj}} = -0.217, p = 5.35 \times 10^{-4}$; low-hemolysis matched $p = 2.58 \times 10^{-4}$), alongside `CA14`, `SMOC2`, `PDGFRA`, `SPOCK1`, and `BMP4` (`-1.64×` in fibroblasts).

This simultaneously resolves the apparent divergence from Griggs et al.'s US DIA-MS cohort (`PXD062941`) [3], which showed no hemolysis confounding ($p = 0.324$) and confirmed BH-FDR-significant terminal complement MAC depletion (`C8B`, `C8G`, `C8A`, `C9`, `32/37` complement proteins downregulated, Reactome Terminal MAC $\text{FDR} = 2.09 \times 10^{-7}$). None of `C1QA/B/C`, `C3`, `C8A/B/G`, or `C9` were included on the five Olink Target-96 panels; across the **`53` proteins quantified by both platforms**, cross-continent effect sizes correlate positively (Spearman $r = +0.371, p = 0.006$) and **`9/9` (`100%`, binomial $p = 0.0039$) shared ECM proteins agree in direction**, anchored by **`COMP`** (down in US DIA-MS $g = -0.49$, Italy+USA Olink, and dermal fibroblasts `-3.23×`).

#### 3. Masked Cross-Continent `hEDS vs. HSD` Severity Gradient
Because `hEDS` and `HSD` shared identical clinic-draw hemolysis ($p = 0.748$), unadjusted testing of 424 assays drowned out differences between them. Testing the six pre-registered hemolysis-independent ECM/stromal survivors (`MYOC`, `COMP`, `BMP4`, `PDGFRA`, `CLEC10A`, `SMOC2` — selected solely on pooled `Affected vs. Control`, orthogonal to the within-case `hEDS vs. HSD` label) with full patient-level covariate adjustment (**Age + Sex + Country [ITA vs. USA] + Hemolysis Index**, plus unrelated probands only `n = 151` from `MOESM6`) reveals a consistent, cross-continent **`hEDS < HSD < Controls` severity gradient** (**Table 1**).

**Table 1.** Hemolysis-independent ECM/stromal proteins across `hEDS` (`n = 88`), `HSD` (`n = 88`), and `Controls` (`n = 176`), with full patient-level HC3-OLS covariate adjustment (`Age + Sex + Country + Hemolysis`).

| Protein / Composite | hEDS vs. Ctrl ($g$) | HSD vs. Ctrl ($g$) | hEDS vs. HSD ($g$) | Italy / USA (`hEDS vs HSD`) | Full Cov-Adj $p$ | Targeted 6-Gene $q$ | Probands Only $p$ (`n=151`) |
|---|---:|---:|---:|---|---:|---:|---:|
| **`COMP` (THBS5)** | `-0.68` ($p=4.6\times 10^{-7}$) | `-0.14` (NS, $p=0.39$) | **`-0.50`** | ITA `-0.42` / USA `-0.56` | **`0.0016`** | **`0.0096`** | **`0.0015`** |
| **`BMP4`** | `-0.48` ($p=3.0\times 10^{-5}$) | `-0.19` (NS, $p=0.40$) | **`-0.32`** | ITA `-0.32` / USA `-0.32` | **`0.0380`** | `0.0570` | **`0.0268`** |
| **`CLEC10A`** | `-0.61` ($p=1.3\times 10^{-5}$) | `-0.28` ($p=0.033$) | **`-0.31`** | ITA `-0.30` / USA `-0.33` | **`0.0329`** | `0.0570` | `0.0804` |
| **`PDGFRA`** | `-0.53` ($p=2.1\times 10^{-4}$) | `-0.23` (NS, $p=0.18$) | **`-0.29`** | ITA `-0.22` / USA `-0.36` | **`0.0365`** | `0.0570` | `0.0502` |
| **`MYOC`** | `-0.89` ($p=3.6\times 10^{-10}$) | `-0.57` ($p=2.9\times 10^{-5}$) | `-0.28` | ITA `-0.09` / USA `-0.44` | `0.0738` | `0.0886` | `0.3017` |
| **`SMOC2`** | `-0.36` ($p=2.4\times 10^{-3}$) | `-0.17` ($p=0.067$) | `-0.19` | ITA `-0.16` / USA `-0.21` | `0.2271` | `0.2271` | `0.2344` |
| **1-df Clean ECM Composite** | **`-0.93`** | **`-0.39`** | **`-0.47`** ($p=1.3\times 10^{-3}$) | **ITA `-0.36` / USA `-0.58`** | **`0.0021`** | — | **`0.0058`** |

While `MYOC` and `CLEC10A` are depleted in *both* hEDS and HSD relative to controls — supporting a biological continuum rather than unrelated entities — **`COMP`, `BMP4`, and `PDGFRA` are selectively depleted in 2017-criteria hEDS and statistically indistinguishable from controls in HSD**, with `COMP` (`targeted q = 0.0096`) and the 1-df 6-gene composite ($p = 0.0021$; probands $p = 0.0058$) replicating independently in both Italy and the USA.

#### Conclusion
We urge the field to incorporate routine `CA1/CA2/BLVRB` (and free-hemoglobin) gating in all serum biomarker pipelines for hEDS/HSD, and — ahead of the March/April 2027 International Consortium Special Issue 2 criteria — to prospectively test a hemolysis-controlled, multi-compartment serum panel (`COMP`, `MYOC`, `BMP4`, `CLEC10A`, `C8B/C9`, `PON1`) across the hEDS/HSD severity continuum. All reproducible Python code is openly available at `https://github.com/barber5/heds`.

#### References
1. Cinquina V, Ritelli M, Colombi M, et al. *Clin Proteomics*. 2026; DOI: `10.1186/s12014-026-09588-2` (PMID: `41794655`).
2. Mendoza-Londono R, et al. *Am J Med Genet C Semin Med Genet*. 2026 Dec 2; DOI: `10.1002/ajmg.c.70056` (PMID: `43122515`); Hakim AJ, et al. *AJMG Part C*. 2026 Dec 2 (PMID: `43122508`).
3. Griggs M, et al. *ImmunoHorizons*. 2025; DOI: `10.1093/immhor/vlaf044` (PMID: `40972649`).
4. Ritelli M, Chiarelli N, Cinquina V, et al. *Cells*. 2022;11(24):4040 (PMID: `36552803`).
5. Pelisenco IA, Colombi M, et al. *Int J Mol Sci*. 2026;27(19):8628 (PMID: `42883872`).
6. Geyer PE, et al. *EMBO Mol Med*. 2019;11(11):e10427 (PMID: `31566909`).
