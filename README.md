# Experimental Hemolysis Signatures Are Strongly Enriched Among Elevated Serum Proteins in hEDS / HSD

[![Scope](https://img.shields.io/badge/Scope-Serum_Proteomics_%26_Hemolysis_Audit-0F766E)](#)
[![Version](https://img.shields.io/badge/Release-V3_Portable_%26_Audited-16A34A)](#)

Independent computational re-analysis of **Cinquina et al. (*Clinical Proteomics*, 2026;23(1):20; `PMID: 41794655`, $n = 352$)** benchmarked against an independent experimental *in-vitro* hemolysis dataset (**Candia et al., *J Proteome Res*, 2025;24(5):2517–2528; `PMID: 40249843`, OSF `10.17605/OSF.IO/9RWSQ`**), with secondary exploratory subgroup and cross-platform serum DIA-MS checks (**Griggs et al., *ImmunoHorizons*, 2025;9(10):vlaf044; `PXD062941`**) documented separately in the Technical Report Appendix.

---

## Primary Documents

| Document | Format | Description |
| :--- | :---: | :--- |
| **[1-Page Research Brief (V3)](docs/hEDS_1Page_Executive_Brief.pdf)** ([MD](docs/hEDS_1Page_Executive_Brief.md)) | PDF / MD | Single-page summary strictly focused on the 5 verified hemolysis findings & sample-QC inquiry |
| **[Technical Audit Report (V3)](docs/hEDS_Hemolysis_Proteomics_Audit_Report.pdf)** ([MD](docs/hEDS_Hemolysis_Proteomics_Audit_Report.md)) | PDF / MD | Full methods, 397-protein label-free score, HC3 OLS tables, Appendices A & B, and verified references |
| **[Correspondence Draft (V3)](docs/Correspondence_Letter_Draft.md)** | MD | Collegial pre-submission correspondence draft regarding Cinquina et al. (*Clin Proteomics* 2026;23:20) |
| **[Input Data Manifest](data/MANIFEST.md)** | MD | Public URLs, accessions, and SHA-256 checksums for all raw third-party inputs |

---

## Headline Figure

![Experimental Hemolysis Signatures Are Strongly Enriched Among Elevated Serum Proteins in hEDS / HSD](figures/heds_hemolysis_audit_v3.png)

---

## Five Core Findings

1. **Three-marker erythrocyte index elevation:** Averaging standardized `CA1`, `CA2`, and `BLVRB` across all 352 participants (retaining all 176 controls after stripping whitespace on `C5`) shows elevated scores in cases versus controls (**Hedges' $g = +0.498$**, HC3 mean diff `+0.468`, 95% CI `+0.271 to +0.664`, Mann-Whitney $p = 5.21 \times 10^{-7}$). Within the 176 healthy controls alone, **50 of 69** published hits correlate with this index at $|\text{Pearson } r| \ge 0.30$ (**47 positive**, 3 negative; at $|r| \ge 0.50$: **31 positive**, 1 negative).
2. **Protein-level match with experimental hemolysis (`41/45 = 91.1%`):** Of 50 published increases, 3 built the index and 2 lacked UniProt matches in Candia et al. (`PTPRJ`, `TOP2B`). Of the remaining **45 matched increases**, **41 (91.1%)** rose significantly under experimental hemolysis ($p < 0.05/1,472$; **42/45 [93.3%]** at BH-FDR $< 0.05$), vs. **33/167 (19.8%)** other positive case-control differences (**4.61-fold ratio of proportions**, **odds ratio 41.62**) and **1/19 (5.3%)** published decreases. Cross-study Spearman $\rho = +0.4846$ (`n = 400`) and $\rho = +0.4965$ (`n = 397` strict 1:1). Only **17/41** positive matches carry Candia's `RBC_flag`, reflecting that assay susceptibility can involve indirect or interference mechanisms beyond direct RBC leakage.
3. **Independent label-free 397-protein reconstruction:** Weighting standardized serum NPX values across **397** strict 1:1 non-index matches by signed Candia experimental hemolysis coefficients—using **no case labels** and excluding `CA1`, `CA2`, and `BLVRB`—closely reconstructs the three-marker index across every subgroup (**All cases $g = +0.499$ vs. $+0.498$**; **Italy $+0.401$ vs. $+0.400$**; **US $+0.594$ vs. $+0.603$**), correlates with it inside controls at **Spearman $\rho = 0.7535$**, and persists in QC-passing unrelated probands versus controls after Olink plate adjustment (**`143 vs. 169`**, $\beta = +0.302$, HC3 95% CI `+0.177 to +0.426`, $p = 2.19 \times 10^{-6}$).
4. **Inconclusive direct US vs. Italy comparison:** Although Italian samples were centrifuged within 1 hour and US home-draw samples (`86` women of `88`) were transported refrigerated within 24 hours, the direct US vs. Italian case comparison is **inconclusive** (three-marker $g = +0.224$, diff `+0.218`, 95% CI `−0.070 to +0.506`, MW $p = 0.211$; age/sex/dx-adjusted $p = 0.171$; 397-protein $g = +0.208$). Both scores are already elevated within Italy alone. Direct free-hemoglobin measurements, hemolysis flags, and processing timestamps are required to establish the physical cause.
5. **Hemolysis-adjusted HC3 OLS collapse (`65 → 2` pooled; `14 → 2` Italy-only):** Adjusting 424-assay OLS models (HC3 SEs, 5% BH-FDR) for the three-marker index reduces pooled discoveries from **65 to 2** (**`MYOC`** $q_{424} = 1.09 \times 10^{-8}$, **`CLEC10A`** $q_{424} = 0.0359$) and Italy-only discoveries from **14 to 2** (**`MYOC`** $q_{424} = 5.12 \times 10^{-5}$, **`CA14`** $q_{424} = 0.00403$). All three surviving associations are downregulated and were not significantly elevated under experimental hemolysis in Candia et al.

---

## Portable Reproducibility

All scripts use relative paths and CLI arguments (`--data-dir`, `--out-dir`) with zero machine-specific paths. Place the raw public files listed in [data/MANIFEST.md](data/MANIFEST.md) under `data/` and run:

```bash
# 1. Candia 2025 experimental validation, 397-protein weighted score, and 424-assay HC3 OLS models
python3 scripts/audit_candia_hemolysis_validation.py --data-dir data --out-dir results

# 2. Render V3 4-panel figure dynamically from results JSON (zero hard-coded estimates)
python3 scripts/render_heds_hemolysis_v3_figure.py --data-dir data --results-dir results --out-file figures/heds_hemolysis_audit_v3.png

# 3. Appendix A & B audits (coded MYOC/COMP/BMP4/PDGFRA/CLEC10A/SMOC2 subgroup + Griggs PXD062941 2x2 table)
python3 scripts/audit_olink_heds_vs_hsd.py --data-dir data
python3 scripts/run_heds_proteomics_audit.py --data-dir data --out-dir results
```

---

## V3 Changelog (Following Second Independent Computational Audit)

1. **Added independent label-free 397-protein Candia experimental weighted score** (`+0.499` pooled, `+0.401` Italy, `+0.594` US, control Spearman $\rho = 0.7535$, QC-passing plate-adjusted probands `143 vs 169` $p = 2.19 \times 10^{-6}$, freeze-thaw sensitivity $g = +0.265$).
2. **Tempered causal framing:** Revised title and prose to avoid assigning a physical cause before direct free-hemoglobin/timestamp verification; reported direct US vs. Italy comparison (`g = +0.224, p = 0.211`, adj $p = 0.171$) explicitly as inconclusive; reported `17/41` `RBC_flag` count and `4.61×` ratio of proportions alongside `41.62` odds ratio.
3. **Fixed all technical discrepancies:** Corrected the coded 6-protein composite list (`MYOC, COMP, BMP4, PDGFRA, CLEC10A, SMOC2`, moved with Griggs to Appendices A & B); fixed Griggs et al. accession (`PXD062941`) and matrix (`serum`) plus complete `2 × 2` sensitivity table; fixed trailing-whitespace bug on `C5` (restoring all `176` controls, Spearman $\rho = 0.4846$ [`n=400`] / $0.4965$ [`n=397`]); corrected intra-control correlation counts (`50/69` $|\text{Pearson } r| \ge 0.30$: `47` pos, `3` neg) and `14 → 2` Italy-only HC3 OLS collapse; replaced hard-coded figure Panel D with 100% dynamic same-model HC3 OLS CIs; verified verbatim publisher bibliography (`Clinical Proteomics 2026;23(1):20`); and removed all local machine paths from every script.

---

*Disclaimer: Exploratory computational re-analysis for methodological quality-control discussion only; not medical advice.*
