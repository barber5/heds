# Multi-Omic, Spatial, and Mechanistic Re-Analysis of Hypermobile Ehlers-Danlos Syndrome (hEDS) & Hypermobility Spectrum Disorders (HSD)

> **Exploratory Open-Data Research Only:** All analyses in this repository are independent computational re-analyses of publicly available genetic, proteomic, transcriptomic, single-cell, spatial, and perturbation datasets for scientific hypothesis generation and methodological auditing. Nothing in this repository constitutes medical advice, clinical diagnosis, or therapeutic guidance.

## Key Documents
- **1-Page Executive Research Brief:** [PDF](docs/hEDS_1Page_Executive_Brief.pdf) · [Markdown](docs/hEDS_1Page_Executive_Brief.md)
- **Full 4-Phase Technical Monograph (18 pages, 4 plates, 39 verified citations):** [PDF](docs/hEDS_MultiOmic_Technical_Monograph.pdf) · [Markdown](docs/hEDS_MultiOmic_Technical_Monograph.md)
- **Correspondence / Letter to the Editor Draft:** [Markdown](docs/Correspondence_Letter_Draft.md)
- **Individual Phase Reports:** [Phase 1 Genetics](docs/phase1_genotype_report.md) · [Phase 2 Proteomics](docs/phase2_proteomics_report.md) · [Phase 3 Virtual Spatial](docs/phase3_spatial_report.md) · [Phase 4 Mechanistic](docs/phase4_mechanistic_report.md)

---

## Executive Summary of Findings

Following the December 2, 2026 International Consortium nosology overhaul (*AJMG Part C*, PMIDs `43122515`, `43122514`, `43122512`, `43122508`) and ahead of the **March/April 2027 Special Issue 2** diagnostic criteria rollout, we integrated **19 public human datasets** across four phases:

1. **Cross-Biobank Genetics & Regulatory Fine-Mapping (Phase 1 — `N = 864,636` primary / `920,890` `Q79.6` EDS / `442,634` WGS SV / `1.2M` chrX):**
   - Zero common autosomal or X-linked genome-wide hits ($p < 5 \times 10^{-8}$), ruling out a single common Mendelian or X-linked driver.
   - Replicated polygenic **ECM, TGF-β turnover, and mechanosensation loci** (`PIEZO1`, `FNDC1 p.Pro122Ser`, `EFEMP1`, `SMURF2`, `THBS2`, `THBS4/CMYA5`, `LOXL1`, `COL5A3`, `COL12A1`) amplify 1.5–2.4× in hospital-coded `Q79.6` EDS, with **7/9** fine-mapped leads directly overlapping GRCh38 **ENCODE distal enhancers (`dELS`) or `CTCF` elements**.
   - At `ACKR3`, AlphaGenome AVI separates tag `rs2708184` (`AVI 1.56`) from an active endothelial enhancer `1.05 kb` upstream (`rs1669778`, `AVI 17.80`, `EH38E2086605 [dELS]`), a tissue-inverted GTEx eQTL (Tibial Nerve `+0.219` vs. Artery `-0.221`) showing UKB-specific replication ($p = 0.0498$, $I^2 = 71\%$).

2. **Forensic Serum Proteomics Reconciliation & Masked `hEDS vs. HSD` Severity Gradient (Phase 2):**
   - In the Italy+USA Olink PEA cohort (`n = 352`, Cinquina et al. *Clin Proteomics* 2026, PMID `41794655`), the three canonical erythrocyte hemolysis QC markers (`CA2` #5, `CA1` #8, `BLVRB` #10) are strongly elevated in clinic-drawn patients vs. controls (Hemolysis Index Hedges' $g = +0.498, p = 5.21 \times 10^{-7}$; `50/69` published DEPs correlate with hemolysis inside healthy controls alone).
   - HC3-robust hemolysis adjustment collapses **63 of 65** BH-FDR hits (and every hemolysis-linked cytosolic protein overlapping patient dermal fibroblasts `GSE218012` runs in the *opposite* direction in tissue: `FOXO1`, `MAP4K5`, `SMAD1`, `RASSF2`, `STXBP3`), sharpening clean ECM/stromal depletion: **`MYOC`** ($q = 1.09 \times 10^{-8}$), **`CLEC10A`** ($q = 0.036$), and **`COMP` (Thrombospondin-5)** ($p_{\text{adj}} = 5.35 \times 10^{-4}$).
   - **Reconciles US DIA-MS (`PXD062941`, Norris Lab, PMID `40972649`):** Norris DIA-MS has zero hemolysis confounding ($p = 0.324$), confirming terminal complement MAC depletion (`C8B/C8G/C8A/C9`, Reactome FDR $= 2.09 \times 10^{-7}$ — omitted from Olink panels). Across `53` shared proteins, both continents correlate positively ($r = +0.371, p = 0.006$) and **`9/9` (`100%`, $p = 0.0039$) shared ECM proteins agree in sign**, anchored by **`COMP`** (down across US DIA-MS, Italy+USA Olink, and dermal fibroblasts `-3.23×`).
   - **Masked `hEDS < HSD < Controls` ECM Gradient:** Because hEDS (`+0.223`) and HSD (`+0.244`, $p = 0.75$) shared identical clinic hemolysis, unadjusted analysis masked a cross-continent gradient across the 6 clean ECM/stromal survivors (`MYOC`, `COMP`, `BMP4`, `PDGFRA`, `CLEC10A`, `SMOC2`): full patient-level adjustment (**Age + Sex + Country + Hemolysis**) yields a 1-df composite separating `hEDS` ($g = -0.93$) from `HSD` ($g = -0.39$; direct `hEDS vs. HSD` $g = -0.47$, full-cov $p = 0.0021$, unrelated probands `n = 151` $p = 0.0058$; replicating in both Italy $g = -0.36$ and USA $g = -0.58$), led by **`COMP`** (`hEDS` $g = -0.68$ vs. `HSD` $g = -0.14$ [NS]; full-cov $p = 0.0016$, targeted 6-gene BH-FDR $q = 0.0096$, probands $p = 0.0015$).

3. **Virtual Spatial & Three-Compartment Anatomical Architecture (Phase 3):**
   - Projecting Phase 1–2 modules onto `155` HPA cell types, adult skin scRNA-seq (`GSE130973`, `15,794` cells), human ACL ligament scRNA-seq (`GSE283098`, `9` donors), and `6` adult human skin 10x Visium H&E sections (`GSE173651`, `14,383` spots) separates hEDS into three compartments: **(1) Deep Reticular Dermis (`500–900 µm`) & Load-Bearing ACL Ligamentocytes** (`66%–93%` anchor detection) undergoing a `5/5`-donor `PI16+/COMP+ → CCL19+/MMP1+/CXCL8+` priming-loss switch; **(2) Deep Adventitial Perivascular Neuro-Immune Niche (`500–1,500 µm`)** (`ACKR3+/PI16+ × TPSAB1+/CLEC10A+`, UMI-adjusted disjoint $r_{\text{adj}} = +0.12\text{–}0.16$, Stouffer $Z = +9.3\text{–}10.3$); and **(3) 100% Extra-Cutaneous Hepatic Terminal MAC/HDL** (`HPA Hepatocytes z = +6.10`, `skin C9 = 0.00%`, $r_{\text{adj}} = -0.060$).

4. **Soft-ECM Mechano-Blindness × Progesterone–NF-κB Brake (Phase 4):**
   - Across GTEx v10 (`N = 200–800`/tissue), baseline ECM sex dimorphism **vanishes completely in *ex vivo* cultured fibroblasts** ($\bar{g} = 0.000$, except cell-autonomous `IGFBP7` $g = -0.424, p = 2.35 \times 10^{-7}$), whereas *in vivo* female artery (`13/14` `F < M`) and nerve (`12/14` `F < M`) sit at a lower ECM reserve alongside repressed `MMP3` ($p = 2.77 \times 10^{-26}$).
   - Across `6` human experimental RNA-seq perturbation studies, physiological-compliance hydrogels (`4–25 kPa`) vs. rigid plastic (`~3 GPa` TCP) (`GSE292801`) strongly phenocopy `GSE218012` at both `24h` ($g = +1.300, p = 9.3 \times 10^{-31}, \text{OR} = 8.44$) and `72h` ($g = +1.082, p = 1.4 \times 10^{-23}, \text{OR} = 5.97$) via **`RELA/NFKB1/JUN`** ($\text{FDR} = 3.28 \times 10^{-8}$), whereas Estradiol + Progestin (`EPC`, `GSE325553`) rescues this state ($g = -0.583, p = 1.04 \times 10^{-4}$; `MMP1 -86×`, `MMP3 -38×`, `COMP +11.4×`) by repressing the **exact same `RELA/NFKB1` module** ($\text{FDR} = 4.07 \times 10^{-8}$).

---

## Visual Summary Plates

| Phase 1: Cross-Biobank Genotype & AlphaGenome | Phase 2: Serum Proteomics & Hemolysis Audit |
|---|---|
| ![Phase 1](figures/heds_phase1_genotype_atlas.png) | ![Phase 2](figures/heds_phase2_proteomics_atlas.png) |

| Phase 3: Virtual Spatial & Multi-Compartment Atlas | Phase 4: Soft-ECM × Progesterone–NF-κB Architecture |
|---|---|
| ![Phase 3](figures/heds_phase3_spatial_atlas.png) | ![Phase 4](figures/heds_phase4_mechanistic_atlas.png) |

---

## Complete Public Data Sources Inventory (19 Datasets)

| Phase | Dataset | Accession / Source | Primary Citation | Scope ($N$) |
|---|---|---|---|---|
| 1 | FinnGen R13 Hypermobility | `finngen_R13_M13_HYPERMOBILITY` | Kurki et al. 2023 (PMID `36653562`) | `2,199` cases / `483,310` controls (`21.3M` SNPs + `838K` chrX) |
| 1 | UK Biobank Hypermobility | GWAS Catalog `GCST90436689` (`PheCode 728.2`) | UK Biobank | `416` cases / `378,711` controls (`27.8M` SNPs) |
| 1 | FinnGen R12 + Pan-UKBB Clinical EDS | `finngen_R12_Q17_UKBB_meta` (`ICD-10 Q79.6`) | FinnGen / Pan-UKBB | `472` cases / `920,418` controls (`1.2M` chrX) |
| 1 | FinnGen R13 Broad EDS + SuSiE | `finngen_R13_Q17_EHLER_SYNDR_WIDE` | Kurki et al. 2023 (PMID `36653562`) | `465` cases / `499,721` controls |
| 1 | UKB PEACOK WGS Structural Variants | `GCST90936092`, `GCST90937377`, `GCST90931819` | UK Biobank WGS | `442,634` whole genomes (`141K–266K` SVs) |
| 1 | Beighton Quantitative Mobility GWAS | `GCST003998` | Pickrell et al. 2016 (PMID `27182965`) | `64,143` individuals |
| 1 | Clinical hEDS GWAS Benchmark | Published leads (`ACKR3`, `KCNV1`, `chr11`) | Petrucci-Nelson et al. 2025 (PMID `41001447`) | `1,815` hEDS cases / `5,008` controls |
| 1–4 | Functional Reference Atlases | AlphaGenome AVI, gnomAD v4, GTEx v10, ENCODE cCREs, JASPAR | PMIDs `42779988`, `38057664`, `32913098`, `32728249`, `37962376` | Whole-genome AVI; `76K`–`807K` genomes; `N=200–800`/tissue GTEx v10 |
| 2 | US Serum Unbiased DIA-MS | PRIDE `PXD062941` | Griggs / Norris Lab 2025 (PMID `40972649`) | `35` hEDS vs `32` controls (`481` protein groups) |
| 2 | Italy + USA Serum Olink PEA | `MOESM3–MOESM13` (*Clin Proteomics* 2026) | Cinquina / Colombi Lab 2026 (PMID `41794655`) | **`352` people:** `88` hEDS, `88` HSD, `176` controls (`424` QC assays) |
| 2–4 | hEDS/HSD Dermal Fibroblast RNA-seq | NCBI GEO `GSE218012` | Ritelli / Colombi Lab 2022 (PMID `36552803`) | `80` donors (`20` hEDS, `20` HSD, `40` controls); `952` DEGs |
| 2 | hEDS/HSD Dermal Fibroblast miRNome | NCBI GEO `GSE341764` | Pelisenco / Colombi Lab 2026 (PMID `42883872`) | `48` donors (`88` DE-miRNAs, `388` targets) |
| 3 | Human Protein Atlas Single-Cell v24/25 | `rna_single_cell_type.tsv` | Karlsson et al. 2021 (PMID `34321199`) | `20,151` genes × `155` human cell types |
| 3 | Adult Human Skin scRNA-seq | NCBI GEO `GSE130973` | Solé-Boldo et al. 2020 (PMID `32327715`) | `15,794` QC cells (`6,063` fibroblasts), `5` donors |
| 3 | Human ACL Ligament scRNA-seq | NCBI GEO `GSE283098` | Garcia / Feeley Lab 2026 (PMID `41587266`) | `16,367` QC cells (`4,925` ligamentocytes), `9` donors (`5F` vs `4M`) |
| 3 | Adult Human Skin 10x Visium + H&E | NCBI GEO `GSE173651` | Restrepo / Ji Lab 2026 (PMID `41872488`) | `6` sections, `14,383` QC spots (`8,307` dermal) |
| 4 | Fibroblast Substrate Stiffness RNA-seq | NCBI GEO `GSE292801` | Miller et al. 2025 (PMID `41212903`) | `56` samples (`4 kPa`, `25 kPa`, `TCP`; `24h`/`72h`; WT & `THY1`-KO) |
| 4 | Dermal Fibroblast & Aortic SMC Stretch | NCBI GEO `GSE269384`, `GSE334841` | Kusume et al. 2026 (PMID `42531825`) | `6` dermal fibroblast + `12` aortic SMC samples |
| 4 | Human Stromal Hormone Perturbations | NCBI GEO `GSE296931`, `GSE325553`, `GSE283656` | PMIDs `40848834`, `42246078`, `41673285` | `18` `THESC` (`MPA`), `20` 3D organoids (`EPC`), `28` paired RCT biopsies |

---

## Quick-Start Reproduction (Olink Hemolysis & `hEDS vs. HSD` Audit)

Raw multi-gigabyte GWAS, Visium, and supplementary Excel files are intentionally excluded from git history; download `MOESM4_ESM.xlsx`, `MOESM5_ESM.xlsx`, `MOESM6_ESM.xls`, and `MOESM8_ESM.xlsx` directly from the open-access supplement of Cinquina et al. (*Clin Proteomics* 2026, `10.1186/s12014-026-09588-2`) into `forge3d_bio/data/heds_proteomics/italy_olink/`, then run:

```bash
uv run --with openpyxl --with xlrd --with pandas --with numpy --with scipy --with statsmodels \
  python scripts/audit_olink_heds_vs_hsd.py
```

All pre-computed JSON summary caches across Phases 2–4 are archived in `results/` for immediate inspection without re-downloading large raw matrices.

## Licensing & Attribution
Public data used under their respective open licenses: FinnGen (`finngen.fi`), UK Biobank / GWAS Catalog (`ebi.ac.uk/gwas`), PRIDE (`ebi.ac.uk/pride`), NCBI GEO/dbSNP/PubMed (`ncbi.nlm.nih.gov`), GTEx Portal v10 (`gtexportal.org/home/license`), Human Protein Atlas (`proteinatlas.org/about/licence`), Reactome (`reactome.org/license`), ENCODE (`encodeproject.org/help/rest-api/`), JASPAR (`jaspar.elixir.no/`), and Google DeepMind AlphaGenome Atlas.
