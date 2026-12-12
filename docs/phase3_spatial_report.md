# Phase 3 Technical Report: Virtual Spatial & Multi-Compartment Anatomical Architecture of hEDS / HSD

> [!IMPORTANT]
> **Exploratory Research Scope & Reference-Projection Caveat:** Zero primary hEDS/HSD spatial transcriptomics (Visium/Xenium) skin or ligament biopsy datasets are publicly available on NCBI GEO as of this analysis. All Phase 3 findings therefore represent **virtual spatial and single-cell projections** of our replicated Phase 1 genetic loci and Phase 2 serum/fibroblast multi-omic modules onto **healthy adult human reference atlases**. This work is strictly exploratory computational research and does not provide medical advice, diagnostic criteria, or clinical guidance.

![Phase 3 Virtual Spatial & Multi-Compartment Atlas Plate](../figures/heds_phase3_spatial_atlas.png)

---

## 1. Executive Summary

By projecting six pre-registered multi-omic modules from [Phase 1 Genetics](file://../figures/heds_phase1_genotype_report.md) and [Phase 2 Proteomics/Fibroblasts](file://../figures/heds_phase2_proteomics_report.md) across **four independent healthy human reference atlases** (`155` HPA single-cell types, `15,794` adult skin cells, `16,367` human ACL ligament cells across `9` donors, and `14,383` real 10x Visium adult human skin spatial spots with H&E across `6` sections), Phase 3 resolves the anatomical architecture of hEDS/HSD into **three spatially and cellularly segregated compartments**:

1. **Compartment 1 — Deep Reticular / Ligamentous Stromal ECM & Progenitor Axis:**
   - Across `155` human cell types (`20,151` HPA genes), Phase 1 replicated GWAS ECM/mechano genes (`M1`) map #1 to **fibro-adipogenic progenitors (FAPs)** ($\bar{z} = +2.33$, $\text{FDR} = 2.19 \times 10^{-7}$) and #2 to **fibroblasts** ($\bar{z} = +2.16$, $\text{FDR} = 3.45 \times 10^{-7}$), while Phase 2 hemolysis-independent serum ECM survivors (`M3`, led by **`MYOC`** $\tau = 0.929$, #1 cell type in the human body = fibroblasts) map #1 to **fibroblasts** ($\bar{z} = +2.29$, $\text{FDR} = 5.61 \times 10^{-4}$) and #2 to **FAPs** ($\bar{z} = +1.80$).
   - **Dermal Fibroblast Priming Collapse (`GSE130973`, `6,063` fibroblasts, `5` donors):** Cultured hEDS/HSD fibroblast downregulated genes (`M4_DN`, `826` genes led by `PI16 -8.12×`, `TNXB -3.65×`, `COMP -3.23×`) and GWAS/serum ECM signatures (`M1`, `M3`) enrich across homeostatic structural/progenitor dermal fibroblasts (**Adventitial `PI16+`** [`62% PI16+`, highest `M1`] and **Secretory Papillary `APCDD1+`** [`23% COMP+`, highest `M4_DN` & `M3`]), whereas the `126` **upregulated** fibroblast genes (`CXCL1/3/5/6/8`, `MMP1`, `MMP3`) invert sharply into **`ProInflamm_Perivascular_CCL19`** fibroblasts (`4/5` donors; `0/5` in `PI16+`/Papillary) and map #1 across the entire human body to **macrophages** ($\bar{z} = +0.63$, $\text{FDR} = 6.16 \times 10^{-4}$).
   - **Human ACL Ligament Enrichment (`GSE283098`, `9` donors):** Virtually every Phase 1/2 structural ECM anchor is **2×–70× more broadly expressed in real human ACL ligamentocytes** than in skin fibroblasts — **`VCAN` (`93%`), `COL12A1` (`91%`), `THBS2` (`84%`), `EFEMP1` (`81%`), `TNXB` (`79%`), `LOXL1` (`76%`), `THBS4` (`71%` vs `1%` in skin!), `ACKR3` (`69%`), and `COMP` (`66%` vs `10%` in skin, peaking at `86%` in remodeling load-bearing ligamentocytes)**.
2. **Compartment 2 — Deep Adventitial / Perivascular Neuro-Immune Interface (`500–1,500 µm` Skin Depth):**
   - Across `6` real adult human skin 10x Visium sections (`GSE173651`, `14,383` spots), every hEDS stromal and vascular module rises monotonically with physical distance from the epidermis (`0 µm`) into the **Deep Reticular Dermis (`500–900 µm`)** and **Deep Fascia (`900–1,500 µm`)** (`PI16+` $+0.445$, `ACKR3+` $+0.447$, `M1` $+0.183$, `M3` $+0.178$).
   - After enforcing **strictly disjoint gene sets** (zero overlapping genes) and **total-UMI residualization** strictly inside the dermis (`8,307` dermal spots), two coupled UMI-independent spatial triads replicate across sections:
     - **Deep Reticular ECM Triad:** `M1_GWAS × M3_Serum` ($r_{\text{adj}} = +0.211$, Stouffer $Z = +16.01$, `6/6` slides), `M4_FibDN × M1_GWAS` ($r_{\text{adj}} = +0.155$, $Z = +15.87$, `6/6`), `M4_FibDN × M3_Serum` ($r_{\text{adj}} = +0.117$, $Z = +14.02$, `6/6`).
     - **Perivascular Neuro-Immune Triad:** `ACKR3_Vasc × Mast/Myeloid` ($r_{\text{adj}} = +0.157$, $Z = +9.28$, `5/6` — *strengthens* after UMI adjustment!) and `PI16+ × Mast/Myeloid` ($r_{\text{adj}} = +0.118$, $Z = +10.29$, `5/6`), bridged to the reticular ECM core via `M4_FibDN × ACKR3_Vasc` ($r_{\text{adj}} = +0.139$, $Z = +8.01$, `4/6`).
   - Notably, **lymphatic endothelial cells** emerge as the #1 pan-body cell type for both **`TNXB`** ($\tau = 0.903$) and **`PIEZO1`** and the #2 skin cell type for `M1_GWAS_ECM` behind fibroblasts — linking lymphatic mechanosensation and tissue-fluid homeostasis directly to the perivascular niche.
3. **Compartment 3 — Extra-Cutaneous Hepatic Complement MAC & HDL Axis (Negative-Control Confirmed):**
   - In HPA (`155` cell types), Phase 2 Norris DIA-MS terminal complement MAC + HDL proteins (`M5`: `C8A`, `C8B`, `C8G`, `C9`, `C3`, `CFB`, `CFI`, `C4BPB`, `PON1`, `SAA4`) localize overwhelmingly to **hepatocytes** ($\bar{z} = +6.10$, median `652.1 nCPM`, $\text{FDR} = 7.31 \times 10^{-6}$; `8/10` genes have hepatocytes as their #1 cell type in the human body, with `C8A` $\tau = 0.983$ and `C8B` $\tau = 0.974$).
   - In real adult human skin Visium (`14,383` spots), pure hepatic MAC + HDL transcripts are virtually absent (**`C9 = 0.00%`, `C8A = 0.01%`, `C8B = 0.04%`, `C8G = 0.15%`, `PON1 = 0.15%`**), stay flat/negative across all skin depths (`-0.016` to `-0.036` in deep dermis/fascia), and collapse to negative UMI-adjusted coupling with dermal fibroblast collapse ($r_{\text{adj}} = -0.060$). By contrast, **`C1R` (`18.38%` spots; periodontal EDS gene)** and **`C3` (`18.66%` spots)** *are* locally expressed in adult dermis, while **`CLEC10A`** ($\tau = 0.967$, #1 = cDCs, #2 = macrophages) and **`C1QA`** (`6.45%` spots) anchor the perivascular myeloid niche.

---

## 2. Reference Datasets & Attribution

| Atlas / Cohort | Accession / Source | Primary Citation | Sample Scope | Role in Phase 3 |
|---|---|---|---|---|
| **Human Protein Atlas (v24/25)** | `rna_single_cell_type.tsv` ([proteinatlas.org/about/licence](https://www.proteinatlas.org/about/licence)) | Karlsson et al. *Sci Adv* 2021 | `20,151` genes × `155` human single-cell types (`nCPM`) | Pan-body compartment deconvolution & Yanai $\tau$ specificity |
| **Adult Sun-Protected Human Skin scRNA-seq** | NCBI GEO **`GSE130973`** | Solé-Boldo et al. *Commun Biol* 2020 (PMID: `32327715`) | `15,794` post-QC cells (`6,063` dermal fibroblasts), `5` adult donors (`25y–70y`) | Dermal fibroblast subpopulation priming shift (`5/5` donor audit) |
| **Human ACL Ligament scRNA-seq (Sex-Stratified)** | NCBI GEO **`GSE283098`** | Lau, Feeley et al. 2026 (PMID: `41587266`, UCSF) | `16,367` post-QC cells (`4,925` ligamentocytes), `9` young adult donors (`5F` vs `4M`, `22y–30y`) | Load-bearing ligamentocyte anchor mapping & donor-level pseudobulk sex audit |
| **Homeostatic Adult Human Skin 10x Visium + H&E** | NCBI GEO **`GSE173651`** | Ji et al. 2023/2026 (PMID: `41872488`, Mount Sinai) | `6` tissue sections (`P3_rep1/2`, `P10_set1_rep1/2`, `P10_set2_rep1/2`), `14,383` QC spots (`8,307` dermal) | Real H&E spatial projection, depth gradient (`0–1,500 µm`), Moran's $I$, disjoint 1-hop boundary coupling |
| **hEDS/HSD Dermal Fibroblast RNA-seq (Source Signature)** | NCBI GEO **`GSE218012`** (`Table S2.xlsx`) | Chiarelli, Ritelli, Colombi *Cells* 2022 | `952` DEGs (`826` DOWN, `126` UP) across `80` donors | Source `M4_Fibroblast_DN` and `M4b_Fibroblast_UP` modules |

---

## 3. Detailed Results

### 3.1 Pan-Body 155-Cell-Type Deconvolution (Human Protein Atlas)

Using within-gene z-scores across all `155` HPA cell types (equal gene weighting, one-sided Mann–Whitney $U$ vs. all remaining `~20,140` background genes, BH-FDR across `155` cell types; script: [run_heds_phase3_hpa.py](../scripts/run_heds_phase3_hpa.py)):

| Multi-Omic Module | Genes Mapped | #1 HPA Cell Type | Mean Z | Med nCPM | MWU $p$ | BH-FDR | #2 / #3 Cell Types |
|---|---|---|---|---|---|---|---|
| **`M1_GWAS_ECM`** (Phase 1 Replicated) | 14 / 14 | **Fibro-adipogenic progenitors** | **`+2.33`** | `181.2` | `1.41e-09` | **`2.19e-07`** | Fibroblasts (`+2.16`), Bone marrow MSCs (`+1.79`), Endometrial stromal (`+1.37`) |
| **`M3_Serum_ECM_Clean`** (Phase 2 Olink/MS) | 11 / 11 | **Fibroblasts** | **`+2.29`** | `124.3` | `5.21e-06` | **`5.61e-04`** | FAPs (`+1.80`), Peritubular myoid (`+1.59`), Endometrial stromal (`+1.26`) |
| **`M4_Fibroblast_DN_Top100`** (`GSE218012`) | 88 / 100 | **Fibroblasts** | **`+0.98`** | `63.9` | `3.61e-14` | **`5.59e-12`** | Mesothelial (`+0.85`), FAPs (`+0.81`), Vascular EC (`+0.70`), VSMC (`+0.64`), Schwann (`+0.55`) |
| **`M4_Fibroblast_DN_All`** (`GSE218012`) | 745 / 826 | **Fibroblasts / FAPs** | **`+0.47` / `+0.44`** | `51.6` | `1.16e-48` | **`1.80e-46`** | Mesothelial (`FDR 9.4e-39`), VSMC (`2.5e-30`), Vascular EC (`1.3e-25`) |
| **`M4b_Fibroblast_UP_All`** (`GSE218012`) | 122 / 126 | **Macrophages** | **`+0.63`** | `11.3` | `1.59e-05` | **`6.16e-04`** | Fibroblasts (`+0.59`), Monocytes (`+0.52`, `FDR 8.6e-03`) |
| **`M5_Complement_MAC_HDL`** (Phase 2 MS) | 10 / 10 | **Hepatocytes** | **`+6.10`** | `652.1` | `9.43e-08` | **`7.31e-06`** | Cholangiocytes (`+2.82`), Kupffer (`+1.36`) — Fibroblasts = `+0.19` (NS) |
| **`M6_Myeloid_C1q_Mast`** (Local Immune) | 10 / 10 | **Mast cells** | **`+2.78`** | `19.0` | `4.30e-04` | `6.66e-02` | Macrophages (`+2.20`), HSCs (`+1.73`), Monocytes (`+1.57`), cDCs (`+1.50`) |

**Key Anchor-Gene Cell-Type Specificity ($\tau$):**
- **`MYOC`** ($\tau = 0.929$): #1 **Fibroblasts** (`120.7 nCPM, z = +5.7`), #2 **FAPs** (`90.9 nCPM`) — explains why MYOC emerged as the single cleanest hemolysis-independent serum biomarker in Phase 2 ($q = 1.09 \times 10^{-8}$).
- **`PI16`** ($\tau = 0.905$): #2 **Fibroblasts** (`233.9 nCPM`), marking universal perivascular/adventitial fibroblast progenitors.
- **`TNXB`** ($\tau = 0.903$) & **`PIEZO1`** ($\tau = 0.481$): both map **#1 to Lymphatic Endothelial Cells** (`25.6` and `142.7 nCPM`), with `TNXB` #2 in **Fibroblasts** (`23.3 nCPM`).
- **`ACKR3`** ($\tau = 0.690$): #1 **Fibroblasts** (`206.6 nCPM, z = +2.7`), #2 **Vascular Smooth Muscle Cells** (`192.0 nCPM`).
- **`CLEC10A`** ($\tau = 0.967$): #1 **cDCs** (`382.4 nCPM, z = +7.5`), #2 **Macrophages** (`132.1 nCPM`); **`C1R`** ($\tau = 0.868$): #1 **Bone Marrow MSCs**, #2 **Fibroblasts** (`49.3 nCPM`); **`C8A/C8B/C8G/C9/PON1/SAA4`** ($\tau = 0.912–0.983$): all #1 **Hepatocytes** (`z = +7.0` to `+9.8`).

---

### 3.2 Single-Cell Subtype Pinpointing: Adult Skin (`GSE130973`) & Human ACL Ligament (`GSE283098`)

Script: [run_heds_phase3_sc.py](../scripts/run_heds_phase3_sc.py).

#### A. Adult Human Skin Dermal Fibroblast Priming Shift (`GSE130973`, `15,794` cells, `6,063` fibroblasts, `5` donors)
Unsupervised Leiden subclustering of the `6,063` dermal fibroblasts recovered the four consensus adult human dermal fibroblast states (Solé-Boldo et al., 2020):

| Dermal Fibroblast Subpopulation | Cells | `M1_GWAS_ECM` | `M3_Serum_ECM` | `M4_FibDN` (Lost) | `M4b_FibUP` (Gained) | `PI16+` | `COMP+` |
|---|---|---|---|---|---|---|---|
| **Adventitial Universal (`PI16+`)** | `1,946` | **`+0.095`** | `-0.090` | `+0.009` ($g=+0.10$) | **`-0.042`** (Lowest) | **`62%`** | `2%` |
| **Secretory Papillary (`APCDD1+`)** | `1,634` | `-0.027` | **`+0.148`** | **`+0.021`** ($g=+0.22$) | `+0.011` | `15%` | **`23%`** |
| **Mesenchymal (`POSTN+/ASPN+`)** | `752` | `-0.004` | `+0.035` | `+0.010` ($g=+0.09$) | `+0.001` | `35%` | `11%` |
| **Pro-Inflammatory Perivascular (`CCL19+`)** | `1,731` | **`-0.079`** | `-0.054` | **`-0.034`** ($g=-0.38$) | **`+0.036`** (Highest) | `17%` | `4%` |

- **Donor-Level Consistency (`5/5` donors):** Across all `5` independent adult skin donors, `M4_FibDN` peaks exclusively in structural/progenitor fibroblast states (`5/5` donors; `0/5` in `CCL19+`) and `M3_Serum_ECM` peaks in `Secretory_Papillary_APCDD1` (`4/5` donors; `0/5` in `CCL19+`), whereas `M4b_FibUP` (`CXCL1/3/5/6/8`, `MMP1`, `MMP3`) peaks in **`ProInflamm_Perivascular_CCL19` in `4/5` donors** (`0/5` in `PI16+` or Papillary).
- **Biological Interpretation:** hEDS/HSD dermal fibroblasts exhibit a transcriptional state shift consistent with **loss of homeostatic `PI16+` adventitial/secretory ECM priming** and conversion toward a **`CCL19+`/macrophage-like innate chemokine + MMP-secreting state** — directly mirroring the "loss of fibroblast priming" trajectory described in dermal aging, yet occurring in young hEDS/HSD patients.

#### B. Adult Human ACL Ligament (`GSE283098`, `16,367` cells, `4,925` ligamentocytes, `9` donors: `5F` vs `4M`)
- **Massive Ligamentocyte Enrichment of Phase 1/2 Anchors:** Across all `6` major ACL cell types, **Ligamentocytes/Fibroblasts** dominate `M1_GWAS_ECM` (`+0.699`), `M3_Serum_ECM` (`+0.412`), and `M4_FibDN` (`+0.087`), while **ACL Macrophages/DCs** (`n = 3,700`) carry the highest `M4b_FibUP` (`+0.082`) and **ACL Mast Cells** (`n = 182`) dominate `M6_Myeloid_C1q_Mast` (`+3.140`).
- **Ligament vs. Skin Anchor Detection:** Within ACL ligamentocytes, **`VCAN` (`93%`), `COL12A1` (`91%`), `THBS2` (`84%`), `EFEMP1` (`81%`), `TNXB` (`79%`), `LOXL1` (`76%`), `THBS4` (`71%` vs `1%` in skin), `ACKR3` (`69%` vs `15%`), and `COMP` (`66%` vs `10%`, reaching `86%` in `Remodeling_POSTN_COL3A1` load-bearing ligamentocytes and `95%` `THBS4+` in `Synovial_Surface_PRG4` cells)** are dramatically broader than in dermal fibroblasts. Notably, `PI16` is largely absent from intraligamentous collagen bundles (`0.1%`) yet abundant in dermal adventitial fibroblasts (`62%`), reinforcing `PI16` as a perivascular/epiligamentous adventitial marker.
- **Honest Donor-Level Pseudobulk Sex Audit (`5` Female vs `4` Male Donors):** Testing our pre-registered `38`-gene hEDS + sex-hormone panel strictly at the **donor pseudobulk level** (zero cell-level pseudoreplication) yields **zero statistically significant sex differences after multiple-testing correction** (minimum BH-FDR `= 0.913`; top nominal trends: `VCAN` $\log_2\text{FC}=+0.31, g=+0.94, p=0.148$; `CLEC10A` $\log_2\text{FC}=-0.44, g=-1.11, p=0.167$; `COMP` $\log_2\text{FC}=-1.44, g=-0.64, p=0.286$; `SCX` $\log_2\text{FC}=-1.55, g=-0.61, p=0.308$; `THBS4` $\log_2\text{FC}=+0.60, g=+0.58, p=0.389$). Similarly, no ligamentocyte subcluster proportion differs significantly by sex ($p_{\text{MWU}} \ge 0.26$). This cleanly demonstrates that `n = 5 vs 4` healthy ACL donors is underpowered to resolve the female predominance of hEDS/HSD and warrants larger sex-stratified ligament cohorts ($n \ge 30$/sex) or hormone-perturbation assays in endometrial/ligamentous fibroblasts.

---

### 3.3 Real Adult Human Skin 10x Visium Spatial Projection & Forensic Disjoint Coupling (`GSE173651`)

Scripts: [run_heds_phase3_visium.py](../scripts/run_heds_phase3_visium.py) and [run_heds_phase3_visium_audit.py](../scripts/run_heds_phase3_visium_audit.py) (`6` slides, `14,383` total spots, `8,307` dermal spots).

1. **Spatial Autocorrelation (Moran's $I$, 6-neighbor Visium hexagonal graph, pooled 6 slides):** All hEDS stromal and vascular modules exhibit strong, slide-replicated spatial organization (`M4_FibDN`: $\bar{I} = 0.306, \bar{Z} = +25.3$; `M4b_FibUP`: $\bar{I} = 0.331, \bar{Z} = +27.3$; `ACKR3/PIEZO1`: $\bar{I} = 0.162, \bar{Z} = +13.4$; `M1_GWAS_ECM`: $\bar{I} = 0.148, \bar{Z} = +11.9$; `M3_Serum_ECM`: $\bar{I} = 0.111, \bar{Z} = +9.1$; `PI16+`: $\bar{I} = 0.095, \bar{Z} = +7.8$).
2. **Continuous Epidermal-to-Deep-Fascia Depth Profile (`0 → 1,500 µm`):**
   - `Epidermis (0 µm, n=4,287)` → `Papillary (1–200 µm, n=7,194)` → `Upper Reticular (200–500 µm, n=2,376)` → **`Deep Reticular (500–900 µm, n=457)`** (`M1=+0.183`, `M3=+0.178`, `M4_DN=+0.062`, `PI16=+0.175`, `ACKR3=+0.286`, `Mast=+0.174`) → **`Deep Fascia (900–1,500 µm, n=64)`** (**`PI16=+0.445`**, **`ACKR3=+0.447`**, `M1=+0.146`, `M3=+0.132`, `M4_DN=+0.077`).
   - **Negative Control (`MAC_Hepatic_Pure`: `C8A, C8B, C8G, C9, PON1, SAA4`):** stays flat/negative at every depth (`-0.004` Epidermis, `-0.012` Papillary, `-0.016` Deep Reticular, `-0.036` Deep Fascia).
3. **Strictly Disjoint & UMI-Adjusted Within-Dermis 1-Hop Boundary Coupling (6-Slide Stouffer Meta-$Z$):**
   To eliminate circular gene sharing (removing `4` shared genes from `M4_FibDN`) and per-spot library-size confounding, we residualized every dermal module score on $\log(1+\text{total UMI})$ inside the `8,307` dermal spots:

| Strictly Disjoint Niche Pair | Mean 1-Hop Fold | Stouffer Meta-$Z$ | Slides ($Z > 2$) | Raw Dermal $r$ | **UMI-Adjusted $r$** | Interpretation |
|---|---|---|---|---|---|---|
| **`M1_GWAS × M3_Serum`** | `1.45×` | **`+16.01`** | **`6 / 6`** | `+0.246` | **`+0.211`** | Core Deep Reticular ECM Colocalization |
| **`ACKR3_Vasc × Mast/Myeloid`** | `1.35×` | **`+9.28`** | **`5 / 6`** | `+0.128` | **`+0.157`** | **Perivascular Neuro-Immune Niche (strengthens after UMI adj!)** |
| **`M4_FibDN × M1_GWAS`** | `1.47×` | **`+15.87`** | **`6 / 6`** | `+0.294` | **`+0.155`** | Genetic ECM Loci Converge on Collapsed Fibroblast Niche |
| **`M4_FibDN × ACKR3_Vasc`** | `1.24×` | **`+8.01`** | **`4 / 6`** | `+0.231` | **`+0.139`** | Reticular-to-Perivascular Spatial Bridge |
| **`PI16+ Univ × Mast/Myeloid`** | `1.39×` | **`+10.29`** | **`5 / 6`** | `+0.082` | **`+0.118`** | **Adventitial Progenitor–Immune Coupling (strengthens after UMI adj!)** |
| **`M4_FibDN × M3_Serum`** | `1.43×` | **`+14.02`** | **`6 / 6`** | `+0.255` | **`+0.117`** | Serum Biomarkers Track Local Dermal Fibroblast Niche |
| **`PI16+ Univ × ACKR3_Vasc`** | `1.20×` | **`+7.26`** | **`4 / 6`** | `+0.077` | **`+0.067`** | Shared Deep Adventitial Plexus |
| *`M4_FibDN × Mast/Myeloid`* | *`1.57×`* | *`+13.59`* | *`6 / 6`* | *`+0.168`* | **`-0.003`** | **Confounded by spot UMI** — Mast/Myeloid couples via `ACKR3+`/`PI16+`, NOT bulk stroma |
| *`M4_FibDN × Hepatic MAC` (Neg Ctrl)* | *`1.61×`* | *`+9.48`* | *`4 / 6`* | *`+0.098`* | **`-0.060`** | **Negative Control Confirmed** — Pure hepatic MAC (`C9=0.00%`) is extra-cutaneous |

> [!TIP]
> **Why the UMI-Adjustment Audit Matters:** Without residualizing for per-spot UMI depth, sparse genes (`SAA4` inside `MAC_Hepatic_Pure`, or bulk `M4_FibDN × Mast/Myeloid`) showed spurious raw 1-hop enrichment (`Z = +9.5` to `+13.6`). Residualizing on $\log(1+\text{total UMI})$ cleanly killed both artifacts ($r_{\text{adj}} = -0.060$ and $-0.003$) while **preserving or strengthening** the true anatomical couplings (`M1 × M3`, `M4_DN × M1`, `ACKR3 × Mast/Myeloid`, `PI16+ × Mast/Myeloid`).

---

## 4. Integrated Three-Phase Synthesis & Actionable Wet-Lab Blueprint

Connecting **Phase 1** (`N = 864,636` GWAS + `920,890` `Q79.6` EDS + AlphaGenome AVI), **Phase 2** (US Norris DIA-MS + Italy/USA `n = 352` Olink forensic hemolysis audit + `GSE218012` fibroblasts + `GSE341764` miRNome), and **Phase 3** (pan-body HPA + Skin/ACL scRNA-seq + Skin Visium H&E) yields a cohesive, falsifiable **Three-Compartment Working Model of hEDS/HSD**:

1. **Structural & Mechanosensory Predisposition (Local ECM + Adventitial/Ligament Niche):** Common polygenic susceptibility across `PIEZO1`, `FNDC1` (`p.Pro122Ser`, protective), `EFEMP1`, `SMURF2`, `THBS2`, `THBS4`, `LOXL1`, `COL12A1`, `COL5A3`, and `TNXB` concentrates in **FAPs, dermal fibroblasts, lymphatic endothelium, and load-bearing ACL ligamentocytes** (`66%–93%` anchor detection).
2. **Priming Loss & Perivascular Neuro-Immune Coupling:** In the **Deep Reticular Dermis & Deep Adventitial Plexus (`500–1,500 µm`)**, homeostatic **`PI16+` universal adventitial progenitors** and **`COMP+/MYOC+/TNXB+` secretory ECM fibroblasts** sit in direct 1-hop spatial contact with **`ACKR3+/PIEZO1+` perivascular niches** and **`CLEC10A+/C1QA+/TPSAB1+` dendritic/macrophage/mast cells**. Loss of dermal fibroblast priming (`PI16 ↓`, `COMP ↓`, `TNXB ↓`) accompanied by gain of a **`CCL19+`/macrophage-like `CXCL1/3/5/6/8 + MMP1/MMP3`** proteolytic state sheds **`MYOC ↓` and `COMP ↓`** into circulation (our cleanest hemolysis-independent serum markers).
3. **Orthogonal Systemic Complement MAC & HDL Axis:** Depletion of circulating terminal MAC proteins (`C8A/B/G/C9`) and `SAA4 ↓` / `PON1 ↑` originates **100% outside the skin in hepatocytes** (`HPA z = +6.10`, `skin C9 = 0.00%`), pointing to systemic complement consumption/acute-phase remodeling or secondary liver-regulated immune turnover rather than local dermal fibroblast transcription — whereas local fibroblast **`C1R`** (`18.4%` skin spots) and dermal **`C3`** (`18.7%`) bridge classical/alternative activation in tissue.

### Priority Next-Step Experimental Validations for hEDS Collaborators
1. **First Primary hEDS/HSD Deep-Punch Skin Spatial Biopsy Study (Visium HD / Xenium 5K):** Sample **full-thickness punch biopsies extending to `1,000–1,500 µm` (deep reticular dermis + superficial fascia)** — NOT shallow shave biopsies — in well-phenotyped hEDS/HSD cases vs. age/sex-matched controls, directly testing (a) depletion of `PI16+` universal adventitial progenitors, (b) expansion of `CCL19+/MMP1+/CXCL8+` fibroblasts, and (c) altered 1-hop spacing between `ACKR3+` microvessels and `TPSAB1+/CLEC10A+` mast/dendritic cells.
2. **Pre-Analytically Controlled Multi-Platform Serum Validation (`MYOC`, `COMP`, `CLEC10A`, `C8B/C9`, `PON1`):** Validate a 5-analyte targeted panel in prospectively collected, **hemolysis-gated** (`CA1/CA2/BLVRB` or free-Hb QC'd) plasma/serum cohorts across independent US and European clinics to determine whether combining a **Compartment 1 stromal marker (`MYOC`, `COMP`)**, a **Compartment 2 myeloid marker (`CLEC10A`)**, and a **Compartment 3 hepatic complement marker (`C8B`/`C9`)** outperforms single-compartment classifiers.
3. **Mechanosensory & Hormone-Perturbation Assay in Primary `PI16+` Adventitial / Ligament Fibroblasts:** Test cyclic mechanical strain (`PIEZO1`/`SMURF2` axis) and estrogen/progesterone cycling (`Endometrial stromal` enrichment `#4` in HPA `M1_GWAS_ECM`!) on primary human `PI16+` fibroblasts and ACL ligamentocytes to test whether mechanical or hormonal stress triggers the `PI16+ → CCL19+/MMP1+` priming-loss switch.

---

## 5. Reproducibility & File Manifest

- **Stage A (HPA 155-Cell-Type Deconvolution):** [run_heds_phase3_hpa.py](../scripts/run_heds_phase3_hpa.py) → [phase3_hpa_deconvolution.json](../results/phase3_hpa_deconvolution.json)
- **Stage B (Skin `GSE130973` & ACL `GSE283098` scRNA-seq):** [run_heds_phase3_sc.py](../scripts/run_heds_phase3_sc.py) → [phase3_skin_sc.json](../results/phase3_skin_sc.json), [phase3_acl_sc.json](../results/phase3_acl_sc.json)
- **Stage C (Skin Visium `GSE173651` + Disjoint UMI-Adjusted Audit):** [run_heds_phase3_visium.py](../scripts/run_heds_phase3_visium.py), [run_heds_phase3_visium_audit.py](../scripts/run_heds_phase3_visium_audit.py) → [phase3_visium_spatial.json](../results/phase3_visium_spatial.json), [phase3_visium_disjoint_audit.json](../results/phase3_visium_disjoint_audit.json)
- **Figure Plate Script & Output:** [render_heds_phase3_plate.py](../scripts/render_heds_phase3_plate.py) → [heds_phase3_spatial_atlas.png](file://../figures/heds_phase3_spatial_atlas.png)
