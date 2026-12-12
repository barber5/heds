# Executive Research Brief: Hemolysis Confounding Masks a Cross-Continent Extracellular Matrix Severity Gradient Separating hEDS from HSD and Reconciles US and European Proteomics

**Exploratory Computational Re-Analysis · Full Code & Monograph:** [github.com/barber5/heds](https://github.com/barber5/heds) · *December 2026*

---

### Context & Urgency (Ahead of March/April 2027 Consortium Criteria)
On December 2, 2026, the International Consortium published its dyadic nosology overhaul in *AJMG Part C* (PMIDs `43122515`, `43122514`, `43122512`, `43122508`), proposing to merge hEDS and HSD under a unified HSD umbrella outside "EDS," with detailed diagnostic criteria scheduled for **Special Issue 2 (March/April 2027)**. Meanwhile, the two largest serum proteomics studies in hEDS/HSD — US unbiased DIA-MS (Norris Lab, `PXD062941`, PMID `40972649`) and Italy+USA Olink PEA (`n = 352`, Cinquina/Ritelli/Colombi Lab, *Clin Proteomics* 2026, PMID `41794655`) — appeared to disagree on biology while the Olink study reported zero proteomic separation between hEDS and HSD.

### Four Reproducible Open-Data Findings

1. **Erythrocyte Hemolysis Confounds 63 of 65 Unadjusted Olink Serum Hits (and Flattened `hEDS vs. HSD`):**
   In the individual-level `352 × 424` Olink NPX matrix (`MOESM4`), the three canonical plasma-proteomics erythrocyte hemolysis QC markers (Geyer et al., *EMBO Mol Med* 2019, PMID `31566909`) — **`CA2` (#5), `CA1` (#8), and `BLVRB` (#10)** — are strongly elevated in clinic-drawn patients vs. controls (3-gene Hemolysis Index Hedges' $g = +0.498, p = 5.21 \times 10^{-7}$; `hEDS` $+0.223$ vs. `HSD` $+0.244, p = 0.75$). Inside the `176` *healthy controls alone*, **`50/69` (`72%`)** published DEPs track hemolysis at $|r| \ge 0.30$ (`NUDT5` $r=+0.88$, `PARK7` $+0.83$, `MIF` $+0.80$, `MAP4K5` $+0.75$, `FOXO1` $+0.69$, `SMAD1` $+0.68$). HC3-robust hemolysis adjustment (`NPX ~ Affected + Hemolysis_Index`) collapses BH-FDR $< 0.05$ hits from **`65` to `2` (`MYOC` $q = 1.09 \times 10^{-8}$, `CLEC10A` $q = 0.036$)** plus **`COMP` ($p_{\text{adj}} = 5.35 \times 10^{-4}$)**. Independently, every hemolysis-linked cytosolic Olink protein present in patient dermal fibroblasts (`GSE218012`, `GSE341764`) runs in the **exact opposite direction** in tissue (`FOXO1`, `MAP4K5`, `SMAD1`, `RASSF2`, `STXBP3` UP in unadjusted serum, DOWN in fibroblasts and miRNA-silenced).

2. **Reconciliation with US Norris Lab DIA-MS (`PXD062941`) — Two Orthogonal Compartments:**
   Norris DIA-MS shows **zero hemolysis bias** ($p = 0.324$), confirming coordinated **terminal complement MAC depletion** (`C8B`, `C8G`, `C8A`, `C9`, `32/37` complement proteins DOWN, Reactome Terminal MAC $\text{FDR} = 2.09 \times 10^{-7}$; `C8B`/`C8G`/`PON1`/`SAA4` survive BH-FDR & Plate-2 removal). Olink did not measure `C1QA/C3/C8/C9`; across the **53 proteins measured on both platforms**, effect sizes correlate **positively across continents** ($r = +0.371, p = 0.006$) and **`9/9` (`100%`, $p = 0.0039$) shared ECM proteins agree in sign**. Pan-body Human Protein Atlas (`155` cell types) & adult skin Visium (`GSE173651`, `14,383` spots) prove that terminal MAC is **100% hepatic** (`Hepatocytes z = +6.10`, `skin C9 = 0.00%`), whereas `MYOC` ($\tau = 0.929$, #1 human cell type = fibroblasts) and **`COMP`** (**DOWN in US MS, Italy+USA Olink, and skin fibroblasts `-3.23×`**) reflect the local deep-reticular/ligamentous ECM compartment.

3. **Hemolysis Adjustment Uncovers a Replicated Cross-Continent `hEDS < HSD < Controls` ECM Severity Gradient:**
   Evaluating the `6` pre-registered hemolysis-independent ECM/stromal survivors (selected solely on pooled `Affected vs. Control`, orthogonal to the within-case `hEDS vs. HSD` label) with full patient-level adjustment (**Age + Sex + Country [ITA vs. USA] + Hemolysis Index + Unrelated Probands `n = 151`** from `MOESM6`) reveals a reproducible cross-continent gradient:

| Clean Protein / Composite | hEDS vs. Ctrl ($g$) | HSD vs. Ctrl ($g$) | hEDS vs. HSD ($g$) | Italy / USA (`hEDS vs HSD`) | Full Cov-Adj $p$ | Targeted 6-Gene $q$ | Probands Only $p$ |
|---|---:|---:|---:|---|---:|---:|---:|
| **`COMP` (THBS5 — 4-layer anchor)** | **`-0.68`** (`4.6e-7`) | `-0.14` (NS, `0.39`) | **`-0.50`** | **ITA `-0.42` / USA `-0.56`** | **`0.0016`** | **`0.0096`** | **`0.0015`** |
| **`BMP4`** (fibro `-1.64×`) | **`-0.48`** (`3.0e-5`) | `-0.19` (NS, `0.40`) | **`-0.32`** | **ITA `-0.32` / USA `-0.32`** | **`0.0380`** | `0.0570` | **`0.0268`** |
| **`CLEC10A`** (`#2` FDR survivor) | **`-0.61`** (`1.3e-5`) | `-0.28` (`0.033`) | **`-0.31`** | **ITA `-0.30` / USA `-0.33`** | **`0.0329`** | `0.0570` | `0.0804` |
| **`PDGFRA`** (Beighton-linked) | **`-0.53`** (`2.1e-4`) | `-0.23` (NS, `0.18`) | **`-0.29`** | **ITA `-0.22` / USA `-0.36`** | **`0.0365`** | `0.0570` | `0.0502` |
| **`MYOC`** (`#1` FDR survivor) | **`-0.89`** (`3.6e-10`) | **`-0.57`** (`2.9e-5`) | `-0.28` | ITA `-0.09` / USA `-0.44` | `0.0738` | `0.0886` | `0.3017` |
| **1-df Clean ECM Composite (6 genes)** | **`-0.93`** | **`-0.39`** | **`-0.47`** (`1.3e-3`) | **ITA `-0.36` / USA `-0.58`** | **`0.0021`** | — | **`0.0058`** |

4. **Genetics, Spatial & Mechanistic Convergence:**
   Across `N = 864,636`–`920,890` European biobank participants, polygenic ECM/mechanosensation loci (`PIEZO1`, `FNDC1 p.Pro122Ser`, `EFEMP1`, `SMURF2`, `THBS2`, `THBS4`, `LOXL1`, `COL5A3/12A1`; `7/9` direct ENCODE `dELS`/`CTCF` hits) amplify 1.5–2.4× in clinical `Q79.6` EDS, localize to deep reticular/adventitial skin (`500–1,500 µm`) and human ACL ligamentocytes (`66%–93%` detection), and converge mechanistically on **fibroblast mechano-blindness** (`4–25 kPa` hydrogels vs. `~3 GPa` plastic phenocopy `GSE218012` at $g = +1.08\text{–}1.30, p = 9.3 \times 10^{-31}$ via **`RELA/NFKB1/JUN`**) gated by a **progesterone–NF-κB molecular brake** (`EPC` rescue $g = -0.58, p = 1.0 \times 10^{-4}$; `MMP1 -86×`, `MMP3 -38×`, `COMP +11.4×`).

### Immediate Actionable Recommendation
Before the **March/April 2027 Special Issue 2** diagnostic criteria finalize, prospective biomarker studies should **(i) enforce `CA1/CA2/BLVRB` + free-hemoglobin pre-analytical gating** and **(ii) jointly test a 6-analyte three-compartment panel (`COMP`, `MYOC`, `BMP4`, `CLEC10A`, `C8B/C9`, `PON1`)** in blinded, same-clinic-draw hEDS, HSD, and control cohorts to determine whether quantitative ECM and complement depletion stratify clinical severity across the hypermobility spectrum.
