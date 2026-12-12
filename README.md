# Experimental Hemolysis Signatures Are Strongly Enriched Among Elevated Serum Proteins in hEDS / HSD

[![Scope](https://img.shields.io/badge/Scope-Serum_Proteomics_%26_Hemolysis_Audit-0F766E)](#)
[![Version](https://img.shields.io/badge/Release-V4_Send--Ready_%26_Verified-16A34A)](#)

Independent computational re-analysis of **Cinquina et al. (*Clinical Proteomics*, 2026;23(1):20; `PMID: 41794655`, $n = 352$)** benchmarked against an independent experimental *in-vitro* hemolysis dataset (**Candia et al., *J Proteome Res*, 2025;24(5):2517–2528; `PMID: 40249843`, OSF `10.17605/OSF.IO/9RWSQ`**), with secondary exploratory subgroup and cross-platform serum DIA-MS checks (**Griggs et al., *ImmunoHorizons*, 2025;9(10):vlaf044; `PXD062941`**) documented separately in the Technical Report Appendix.

---

## Primary Documents

| Document | Format | Description |
| :--- | :---: | :--- |
| **[1-Page Research Brief (V4)](docs/hEDS_1Page_Executive_Brief.pdf)** ([MD](docs/hEDS_1Page_Executive_Brief.md)) | PDF / MD | Single-page summary covering `41/45` Candia match, 397-score decomposition, `MYOC`/`NUDT5`/`CLEC10A`, & sample-QC inquiry |
| **[Technical Audit Report (V4)](docs/hEDS_Hemolysis_Proteomics_Audit_Report.pdf)** ([MD](docs/hEDS_Hemolysis_Proteomics_Audit_Report.md)) | PDF / MD | Full methods, 397-score decomposition, multi-screen `MYOC` tables, Appendices A & B, and verified references |
| **[Correspondence Draft (V4)](docs/Correspondence_Letter_Draft.md)** | MD | Formatted per *Clinical Proteomics* Correspondence guidelines (Abstract, Keywords, Abbreviations, Declarations & AI disclosure) |
| **[Input Data Manifest](data/MANIFEST.md)** | MD | Public URLs, accessions, and SHA-256 checksums for all raw third-party inputs |

---

## Headline Figure

![Experimental Hemolysis Signatures Are Strongly Enriched Among Elevated Serum Proteins in hEDS / HSD](figures/heds_hemolysis_audit_v3.png)

---

## Five Core Findings

1. **Three-marker erythrocyte index elevation:** Averaging standardized `CA1`, `CA2`, and `BLVRB` across all 352 participants (retaining all 176 controls after stripping whitespace on `C5`) shows elevated scores in cases versus controls (**Hedges' $g = +0.498$**, HC3 mean diff `+0.468`, 95% CI `+0.271 to +0.664`, Mann-Whitney $p = 5.21 \times 10^{-7}$). Within the 176 healthy controls alone, **50 of 69** published hits correlate with this index at $|\text{Pearson } r| \ge 0.30$ (**47 positive**, 3 negative; at $|r| \ge 0.50$: **31 positive**, 1 negative).
2. **Protein-level match with experimental hemolysis (`41/45 = 91.1%`):** Of 50 published increases, 3 built the index and 2 lacked UniProt matches in Candia et al. (`PTPRJ`, `TOP2B`). Of the remaining **45 matched increases**, **41 (91.1%)** rose significantly under experimental hemolysis ($p < 0.05/1,472$; **42/45 [93.3%]** at BH-FDR $< 0.05$), vs. **33/167 (19.8%)** other positive case-control differences (**4.61-fold ratio of proportions**, **odds ratio 41.62**) and **1/19 (5.3%)** published decreases. Cross-study Spearman $\rho = +0.4846$ (`n = 400`) and $\rho = +0.4965$ (`n = 397` strict 1:1). Only **17/41** positive matches carry Candia's `RBC_flag`, reflecting that assay susceptibility can involve indirect or interference mechanisms beyond direct RBC leakage.
3. **Externally weighted 397-protein sensitivity analysis (shared evidence):** Weighting standardized serum NPX values across **397** strict 1:1 non-index matches by signed Candia experimental hemolysis slopes—using **no diagnosis labels** and excluding `CA1`, `CA2`, and `BLVRB`—recovers nearly identical standardized differences (**All cases $g = +0.499$ vs. $+0.498$**; **Italy $+0.401$ vs. $+0.400$**; **US $+0.594$ vs. $+0.603$**; control Spearman $\rho = 0.7535$). Index adjustment reduces the full-cohort difference from **`+0.274` to `+0.061`** ($p = 0.115$), and in QC-passing probands with plate adjustment (`143 vs. 169`) from **`+0.302`** ($p = 2.19 \times 10^{-6}$) to **`+0.071`** ($p = 0.090$). Mathematically decomposing the score shows that the **same 41 experimental matches carry 61.4% of absolute weights and account for 88.2% of the net weighted difference**—so this sensitivity analysis shares substantial underlying evidence with the 41-protein overlap.
4. **Inconclusive direct US vs. Italy comparison:** Although Italian samples were centrifuged within 1 hour and US home-draw samples (`86` women of `88`) were transported refrigerated within 24 hours, the direct US vs. Italian case comparison is **inconclusive** (three-marker $g = +0.224$, diff `+0.218`, 95% CI `−0.070 to +0.506`, MW $p = 0.211$; age/sex/dx-adjusted $p = 0.171$; 397-protein $g = +0.208$). Both scores are already elevated within Italy alone. Direct free-hemoglobin measurements, hemolysis flags, and processing timestamps are required to establish the physical cause.
5. **Cinquina's top-3 classifier proteins & multi-screen `MYOC` survival:** In separate HC3 OLS models (no classifier refit), index adjustment shrinks **`NUDT5`** by **81.9%** (`+0.478 → +0.086`, $q_{424} = 0.585$; control $r = +0.882$), whereas **`MYOC`** (`−0.463 → −0.487`, $q_{424} = 1.09 \times 10^{-8}$) and **`CLEC10A`** (`−0.213 → −0.203`, $q_{424} = 0.0359$) barely change. Across 424-assay HC3 OLS screens (5% BH-FDR), discoveries fall from **65 → 2 pooled** (**`61 → 2`** excluding the 3 index markers), **14 → 2 Italy-only** (`MYOC`, `CA14`), **60 → 1 QC-passing probands + plate** (**`MYOC`**, $q = 4.00 \times 10^{-7}$), and **7 → 1 Italy QC-passing probands + plate** (**`MYOC`**, $q = 0.00189$).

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

## V4 Changelog (Final Send-Ready Polish)

1. **Decomposed the 397-protein externally weighted sensitivity score:** Showed that the same 41 experimental matches carry `61.4%` of absolute weights and contribute `88.23%` of the net case-control score difference; separated full-cohort (`+0.274 → +0.061`, $p = 0.115$) and QC-passing plate-adjusted (`+0.302 → +0.071`, $p = 0.090$) comparisons.
2. **Highlighted Cinquina's top-3 classifier proteins & multi-screen `MYOC` survival:** Added `MYOC`/`NUDT5`/`CLEC10A` table (`NUDT5` 81.9% shrinkage vs. `MYOC`/`CLEC10A` stability), 421-assay check excluding index markers (`61 → 2`), and QC-passing proband + plate 424-assay screens (`60 → 1` pooled `MYOC` $q = 4.00 \times 10^{-7}$; `7 → 1` Italy `MYOC` $q = 0.00189$).
3. **Resolved final minor errata & portability items:** Fixed §2.1 RBC_flag counts (`11/33`, `3/17`), Appendix A (`COMP` $g = -0.497$, `"panel-wide"`), Appendix B (consistent adjusted `COMP` $p$-values `0.0733 → 0.271`), missing-file guard on `Olink_lme4_H_RBC.txt`, cross-platform Chromium/Chrome detection in PDF builders, and full *Clinical Proteomics* Correspondence formatting (Abstract, Keywords, Abbreviations, Declarations & AI disclosure).

## V3 Changelog (Following Second Independent Computational Audit)

1. **Added independent label-free 397-protein Candia experimental weighted score** (`+0.499` pooled, `+0.401` Italy, `+0.594` US, control Spearman $\rho = 0.7535$, QC-passing plate-adjusted probands `143 vs 169` $p = 2.19 \times 10^{-6}$, freeze-thaw sensitivity $g = +0.265$).
2. **Tempered causal framing:** Revised title and prose to avoid assigning a physical cause before direct free-hemoglobin/timestamp verification; reported direct US vs. Italy comparison (`g = +0.224, p = 0.211`, adj $p = 0.171$) explicitly as inconclusive; reported `17/41` `RBC_flag` count and `4.61×` ratio of proportions alongside `41.62` odds ratio.
3. **Fixed all technical discrepancies:** Corrected the coded 6-protein composite list (`MYOC, COMP, BMP4, PDGFRA, CLEC10A, SMOC2`, moved with Griggs to Appendices A & B); fixed Griggs et al. accession (`PXD062941`) and matrix (`serum`) plus complete `2 × 2` sensitivity table; fixed trailing-whitespace bug on `C5` (restoring all `176` controls, Spearman $\rho = 0.4846$ [`n=400`] / $0.4965$ [`n=397`]); corrected intra-control correlation counts (`50/69` $|\text{Pearson } r| \ge 0.30$: `47` pos, `3` neg) and `14 → 2` Italy-only HC3 OLS collapse; replaced hard-coded figure Panel D with 100% dynamic same-model HC3 OLS CIs; verified verbatim publisher bibliography (`Clinical Proteomics 2026;23(1):20`); and removed all local machine paths from every script.

---

*Disclaimer: Exploratory computational re-analysis for methodological quality-control discussion only; not medical advice.*
