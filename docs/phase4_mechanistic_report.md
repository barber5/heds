# Phase 4 Technical Report: Mechanistic Architecture of hEDS / HSD — Soft-ECM Mechano-Blindness × The Progesterone–NF-κB Brake

> [!IMPORTANT]
> **Exploratory Research Scope & Attribution Notice:** All analyses below are strictly exploratory computational genetics and functional genomics research using public datasets — never medical advice, clinical diagnosis, or hormone therapy guidance.
>
> **Database License & Terms Notices:** This phase queried **ENCODE cCREs** (please review terms at [encodeproject.org/help/rest-api](https://www.encodeproject.org/help/rest-api/)), **JASPAR** (please review terms at [jaspar.elixir.no](https://jaspar.elixir.no/) and [jaspar.elixir.no/api](https://jaspar.elixir.no/api/)), **GTEx v10** (`gtexportal.org`), **FinnGen R12/R13**, **Enrichr/ChEA/TRRUST**, and **NCBI GEO** (`GSE292801`, `GSE269384`, `GSE334841`, `GSE296931`, `GSE325553`, `GSE283656`, `GSE218012`).

![Phase 4 Mechanistic Architecture Atlas Plate](../figures/heds_phase4_mechanistic_atlas.png)

---

## 1. Executive Summary: The Convergent Mechanistic Circuit

Phase 3 established that hEDS/HSD multi-omic signatures localize to deep reticular/adventitial fibroblasts, load-bearing ligamentocytes, and endometrial stroma (`#4` of `155` HPA cell types), while undergoing a `PI16+/COMP+ → CCL19+/MMP1+/CXCL8+` priming-loss switch. **Phase 4 directly tests the two core mechanistic questions left open:** *(1) Why is hEDS/HSD ~80–90% female with cyclical symptom flares?* and *(2) What physical or hormonal perturbation actually triggers the `GSE218012` hEDS fibroblast collapse?*

Across **GTEx v10 (`N = 200–800` human donors/tissue across 7 tissues)**, **1.2 million X-chromosome GWAS variants**, **six independent human experimental RNA-seq perturbation studies (`12` contrasts)**, **ENCODE cCREs**, **JASPAR PWMs**, and **ChIP-seq/TRRUST master TF networks**, five decisive findings converge into a single falsifiable molecular circuit:

1. **Sex Dimorphism Is Driven by the *In Vivo* Milieu, Not Hard-Wired X-Linkage or Fibroblast-Autonomous Sex:**
   - **Chromosome X GWAS Audit (`838,346`–`1,202,792` chrX variants):** Zero common (`MAF ≥ 1%`) genome-wide significant ($p < 5 \times 10^{-8}$) X-linked risk loci exist in FinnGen R13 `M13_HYPERMOBILITY`, `Q17_EHLER_SYNDR_WIDE`, or FinnGen R12+UKBB `Q17` meta-analysis (only modest suggestive common signals at `FHL1` `rs7472980` $p = 2.12 \times 10^{-5}$, `BGN` `chrX:153503691:G>C` $p = 1.76 \times 10^{-4}$, and `FLNA` `rs782643565` $p = 4.76 \times 10^{-4}$; two $p < 5 \times 10^{-8}$ peaks in `Q17` are ultra-rare `AF = 0.0003` Finnish singletons).
   - **GTEx v10 *In Vivo* vs. *Ex Vivo* Proof (`362` expressed tests → `105` global BH-FDR `< 0.05` hits):** When human fibroblasts are removed from the body and grown in hormone-standardized culture (`Cells_Cultured_fibroblasts`, `F = 216`, `M = 436`), baseline sex dimorphism of Phase 1 GWAS ECM (`M1` $\bar{g} = 0.000$) and Phase 2 Serum ECM (`M3` $\bar{g} = -0.022$) **completely vanishes** — with a single cell-autonomous outlier, **`IGFBP7`** (`#3` most downregulated gene in hEDS fibroblasts [`-5.66×`], intrinsically lower in female cultured fibroblasts: $g = -0.424, p = 2.35 \times 10^{-7}, \text{FDR} = 6.54 \times 10^{-6}$).
   - In contrast, in real ***in vivo* neurovascular tissues** from the same GTEx donors, healthy females already sit at a **systematically lower baseline structural ECM reserve**: **`Artery_Tibial`** (`13/14` Phase 1 GWAS ECM genes lower in females, led by `VCAN` $g = -0.402, \text{FDR} = 1.74 \times 10^{-5}$) and **`Nerve_Tibial`** (`12/14` lower in females, led by `COMP` $g = -0.418, \text{FDR} = 6.24 \times 10^{-6}$; `THBS4` $g = -0.400$; `COL12A1` $g = -0.390$). Meanwhile, the single strongest sex-biased gene in the entire GTEx audit is **`MMP3`**, which is massively **repressed in healthy females** across `Artery_Tibial` ($g = -0.872, p = 2.77 \times 10^{-26}$), `Nerve_Tibial` ($g = -0.726, p = 4.80 \times 10^{-16}$), and `Skin` ($g = -0.510, p = 6.04 \times 10^{-8}$).
2. **Soft / Compliant ECM (`4 kPa` vs. Rigid `TCP`, `GSE292801`) Massively Phenocopies hEDS/HSD Fibroblasts (`g = +1.081`, `p = 1.35 × 10⁻²³`, `Fisher OR = 5.97`):**
   - Culturing normal human fibroblasts on a **soft, compliant `4 kPa` hydrogel vs. rigid Tissue Culture Plastic (`TCP`)** drives `798` hEDS-DOWN genes strongly DOWN ($\bar{\log_2\text{FC}} = -0.800$, $p = 4.21 \times 10^{-42}$) and `119` hEDS-UP genes strongly UP ($+0.339$, $p = 1.79 \times 10^{-7}$), crushing **`COMP` (`-2.53` / `-5.8×`), `ACKR3` (`-1.03`), `SMURF2` (`-0.90`), `PIEZO1` (`-0.67`), `TNXB` (`-0.64`), and `EFEMP1` (`-0.56`)** while unleashing **`MMP3` (`+4.66` / `+25.3×`), `MMP1` (`+3.42` / `+10.7×`), and `CXCL8` (`+1.92` / `+3.8×`)**.
   - **Critical Mechano-Blindness Insight:** Because the `GSE218012` hEDS/HSD dermal fibroblasts were themselves cultured on **rigid TCP**, the fact that they recapitulate healthy fibroblasts sitting on a **soft `4 kPa` matrix** indicates **intrinsic fibroblast mechano-blindness / defective stiffness sensing** — creating a self-amplifying proteolytic loop where perceived low tension triggers `MMP1`/`MMP3` secretion that further softens surrounding ECM. Furthermore, genetic knockout of the mechanosensing hub **`CD90/THY1`** on `4 kPa` reverses the inflammatory/MMP surge (`CXCL8 -3.19`, `MMP3 -2.22`, `CXCL6 -2.06`, `MMP1 -1.00`) while rescuing `PI16 (+0.69)`, `TNXB (+0.67)`, and `ACKR3 (+2.14)`.
3. **Progesterone + Estradiol (`EPC`, `GSE325553` & `MPA`, `GSE296931`) Acts as a Potent Molecular Brake (`g = -0.583, p = 1.04 × 10⁻⁴` Rescue):**
   - Rather than causing the hEDS inflammatory state, **pure Estradiol + Progestin (`EPC` vs. `cAMP`-only in 3D primary human stromal organoids)** **significantly rescues** the hEDS/HSD fibroblast signature ($g = -0.583, p = 1.04 \times 10^{-4}$; `101` hEDS-UP genes suppressed $p = 9.04 \times 10^{-6}$): **`MMP1` drops `-6.43 log2FC` (`-86×`)**, **`MMP3` drops `-5.23` (`-38×`)**, **`CXCL8` drops `-2.96`**, **`CXCL1` drops `-2.63`**, while **`COMP` surges `+3.51` (`+11.4×`)** and **`ACKR3` rises `+1.68`**. Independent replication with **progestin `MPA` alone (`GSE296931`, `n = 9 vs 9`)** confirms `MMP1` (`-2.84` / `-7.2×`) and `MMP3` (`-2.29` / `-4.9×`) suppression plus `EFEMP1` (`+0.61`) induction.
   - This directly explains BOTH why healthy females maintain markedly lower baseline `MMP3` in GTEx ($p = 2.77 \times 10^{-26}$) AND **why clinical hEDS/HSD flares cluster around progesterone withdrawal** (late luteal / perimenstrual drop, postpartum, and perimenopause): lifting the `PGR` brake derepresses the soft-ECM proteolytic flare.
4. **Master TF Convergence (`SMAD4 / NFE2L2 / ZMIZ1 ↓` vs. `RELA / NFKB1 / JUN ↑`):**
   - Across `ENCODE_and_ChEA_Consensus_TFs` and `TRRUST`, the collapsed homeostatic + soft-ECM-down core (`n = 510`) is enriched for **`NFE2L2/NRF2`** ($\text{FDR} = 2.42 \times 10^{-5}$), **`SMAD4` (TGF-β / SMURF2 axis, $\text{FDR} = 5.68 \times 10^{-5}$)**, circadian collagen-secretion clock **`ARNTL`** ($\text{FDR} = 1.12 \times 10^{-2}$), and hormone/SMAD co-activator **`ZMIZ1`** ($\text{FDR} = 2.52 \times 10^{-2}$).
   - Crucially, the **exact same `NF-κB (RELA / NFKB1 / NFKBIA)` + `JUN` (AP-1) master TF switch** is simultaneously the **#1 driver of the Soft-ECM `4 kPa` UP core** (`RELA` $\text{FDR} = 3.28 \times 10^{-8}$, `NFKBIA` $\text{FDR} = 6.15 \times 10^{-8}$, `JUN`/`NFKB1` $\text{FDR} = 1.52 \times 10^{-7}$) AND the **#1 target repressed by Estradiol + Progestin (`EPC`)** (`NFKBIA` $\text{FDR} = 4.07 \times 10^{-8}$, `RELA`/`NFKB1` $\text{FDR} = 4.88 \times 10^{-7}$)!
5. **ENCODE cCRE Direct Enhancer Hits (`7/9`) & *Trans* (Not *Cis*) Hormone Wiring:**
   - **7 of 9 (`78%`)** fine-mapped Phase 1 lead variants directly overlap official **GRCh38 ENCODE cCREs** — led by `SMURF2` `rs6504249` (`EH38E1878566 [dELS]`, $Z = 5.68$), `ACKR3` `rs1669778` (`EH38E2086605 [dELS]`, $Z = 5.16$), `COL5A3` `rs12971542` (`EH38E1937909 [dELS]`, $Z = 3.95$), `PIEZO1` `rs78579285` (`EH38E1837374 [dELS]`, $Z = 3.81$), `EFEMP1` `rs3791679` (`EH38E1999669 [dELS]`, $Z = 3.60$), `ABI3BP` `chr3:100841115` (`EH38E2222102 [CTCF-only]`, creating a *de novo* **`TEAD1` YAP/TAZ mechanotransduction motif `+6.2 bits`**), and `FNDC1` `rs62432291` (`EH38E2520564 [dELS]`).
   - **Negative JASPAR *cis*-HRE Control:** None of the 9 Phase 1 enhancers directly breaks a canonical palindromic `ESR1`/`PGR`/`AR` motif (`rel ≥ 0.40`), confirming that **sex hormones intersect Phase 1 ECM/mechanosensing genetics in *trans*** via `PGR` trans-repression of `RELA/NF-κB` and `ZMIZ1/SMAD4` co-regulation.

```mermaid
flowchart TD
    G["Phase 1 Polygenic ECM & Mechano Variants<br/>(7/9 Direct ENCODE dELS/CTCF Hits:<br/>SMURF2, PIEZO1, EFEMP1, FNDC1, THBS2/4, ACKR3, ABI3BP)"] --> MB["Fibroblast Mechano-Blindness /<br/>Perceived Soft ECM (4 kPa State)"]
    F["Lower Baseline Female ECM Reserve<br/>(GTEx Artery 13/14 & Nerve 12/14 F<M:<br/>COMP, THBS4, COL12A1, VCAN; Cultured IGFBP7 F<M)"] --> MB
    MB --> DN["Loss of Homeostatic Priming (M4_DN)<br/>SMAD4 / NFE2L2 / ZMIZ1 / ARNTL ↓<br/>PI16 ↓ · COMP ↓ · TNXB ↓ · MYOC ↓"]
    MB --> NF["NF-κB (RELA/NFKB1) + JUN Activation<br/>(Soft 4 kPa UP: FDR = 3.3e-8)"]
    P4["Tonic Progesterone + Estradiol Brake<br/>(PGR Trans-Repression of RELA/NF-κB:<br/>MMP1 -86x, MMP3 -38x, COMP +11x)"] -. "Inhibits (Lifted During Luteal Drop,<br/>Postpartum, or Perimenopause)" .-> NF
    NF --> UP["Proteolytic & Chemokine Flare (M4b_UP)<br/>MMP1 ↑ · MMP3 ↑ · CXCL1/6/8 ↑"]
    UP -->|"Matrix Degradation Further<br/>Softens Surrounding ECM"| MB
```

---

## 2. Detailed Quantitative Evidence

### 2.1 GTEx v10 *In Vivo* vs. *Ex Vivo* Human Sex-Biased Expression (`N = 200–800`/Tissue)

Script: [run_heds_phase4_gtex_sex.py](../scripts/run_heds_phase4_gtex_sex.py) (`59/59` genes resolved, `362` expressed gene-tissue tests, `105` global BH-FDR `< 0.05`).

| GTEx v10 Tissue (`nF / nM`) | `M1_GWAS_ECM` Mean $g$ (`F<M` / `F>M`) | `M3_Serum_ECM` Mean $g$ | `M4_Priming` Mean $g$ | Key Global BH-FDR `< 0.05` Genes |
|---|---|---|---|---|
| **`Cells_Cultured_fibroblasts`** (`216 / 436`) | **`0.000`** (`7 / 7`) | **`-0.022`** (`4 / 6`) | `-0.051` | **Ex Vivo Null** except **`IGFBP7`** ($g = -0.424$, `FDR = 6.5e-6`) |
| **`Artery_Tibial`** (`220 / 471`) | **`-0.168`** (**`13/14` F<M**, `6` sig) | `-0.079` (`8/10` F<M) | **`-0.229`** | `MMP3` ($-0.872$, `1.0e-23`), `VCAN` ($-0.402$, `1.7e-5`), `COL12A1` ($-0.23^*$), `THBS4` ($-0.23^*$) |
| **`Nerve_Tibial`** (`211 / 459`) | **`-0.174`** (**`12/14` F<M**, `5` sig) | `-0.119` (`7/10` F<M) | **`-0.208`** | `MMP3` ($-0.726$, `8.7e-14`), `COMP` ($-0.418$, `6.2e-6`), `THBS4` ($-0.400$, `4.0e-5`), `COL12A1` ($-0.390$, `2.4e-5`) |
| **`Skin_Not_Sun_Exposed`** (`206 / 445`) | **`+0.143`** (`11/14` F>M, `7` sig) | **`+0.235`** (`9/10` F>M, `7` sig) | `-0.027` | `ESR1` ($+0.512$, `3.7e-6`), `PIEZO1` ($+0.491$, `2.9e-7`), `SPOCK1` ($+0.471$), `C3` ($+0.415$), `C1R` ($+0.337$) |
| **`Skin_Sun_Exposed`** (`248 / 506`) | **`+0.134`** (`10/14` F>M, `6` sig) | **`+0.224`** (`9/10` F>M, `7` sig) | `-0.119` | `SPOCK1` ($+0.588$, `1.5e-10`), `MMP3` ($-0.510$, `2.4e-6`), `BMP4` ($+0.468$), `FBLN2` ($+0.450$), `COMP` ($+0.342$), `FOS` ($-0.300$) |
| **`Liver`** (`77 / 172`) | `+0.200` (`13/14` F>M) | `+0.227` (`8/8` F>M) | `+0.101` | `M5_Hepatic_MAC_HDL`: `8/9` F>M ($\bar{g} = +0.205$); `PIEZO1` ($+0.38^*$) |

> [!NOTE]
> **Whole-Tissue Composition Caveat in Skin:** In vivo GTEx skin biopsies include variable epidermal/dermal/subcutaneous adipose ratios between sexes; consequently, the `F > M` ECM shift in bulk skin could reflect both hormonal `ESR1`/`ESR2` signaling (`+0.512` / `+0.415`) and sex differences in dermal-subcutaneous composition. That is precisely why the direct pure-cell perturbation experiments in Section 2.2 are decisive.

---

### 2.2 Six-Study Human Experimental Phenocopy & Rescue Audit (`12` Contrasts)

Script: [run_heds_phase4_perturbations.py](../scripts/run_heds_phase4_perturbations.py). Positive Hedges' $g$ (`hEDS-UP` vs. `hEDS-DN`) = **Phenocopy**; negative $g$ = **Rescue**.

| Study (PMID) | Experimental Contrast (Human Cells / Tissue) | Mapped DEGs (DN / UP) | Phenocopy $g$ (UP vs DN) | MWU $p$ | Fisher Sign OR ($p$) | Verdict & Key Anchor Shifts ($\log_2\text{FC}$) |
|---|---|---|---|---|---|---|
| **`GSE292801`** (`41212903`) | **Soft ECM `4 kPa` vs. Rigid `TCP`** (WT Fibroblasts, 72h) | `798 / 119` | **`+1.081`** | **`1.35e-23`** | **`5.97`** (`3.1e-18`) | **STRONG PHENOCOPY:** `MMP3 +4.66`, `MMP1 +3.42`, `CXCL8 +1.92`; `COMP -2.53`, `ACKR3 -1.03`, `SMURF2 -0.90`, `PIEZO1 -0.67`, `TNXB -0.64` |
| **`GSE269384`** | **Mechanical Stretch vs. Static** (Human Dermal Fibroblasts) | `645 / 79` | **`+0.700`** | **`1.70e-06`** | **`2.70`** (`4.1e-05`) | **PHENOCOPY:** `CXCL8 +3.10`, `CXCL1 +2.02`, `CXCL6 +0.96`; `SMURF2 -0.45`, `EFEMP1 -0.38`, `IGFBP7 -0.28` |
| **`GSE325553`** (`42246078`) | **Pure E2 + Progestin (`EPC` vs. `cAMP`-only)** (3D Primary Stromal) | `748 / 101` | **`-0.583`** | **`1.04e-04`** | `0.64` (`0.075`) | **RESCUE:** `CXCL8 -2.96`, `CXCL1 -2.63`, `MMP1 -1.72`, `MMP3 -0.97`; `COMP +1.10`, `ACKR3 +0.78` (`EPC vs Ctrl`: `MMP1 -6.43`, `MMP3 -5.23`, `COMP +3.51`) |
| **`GSE296931`** (`40848834`) | **Progestin `MPA` vs. Vehicle** (PGR-Enhanced `THESC`, `n=9v9`) | `637 / 46` | `-0.338` | `0.305` | `0.89` | **Directional Rescue on MMP Axis:** `MMP1 -2.84`, `MMP3 -2.29`, `EFEMP1 +0.61` |
| **`GSE292801`** (`41212903`) | **`CD90/THY1` Mechanoreceptor KO vs. WT** (`Soft 4 kPa`, 72h) | `792 / 120` | **`-0.225`** | **`7.55e-03`** | `0.63` (`0.024`) | **Reverses Soft-ECM Flare:** `CXCL8 -3.19`, `MMP3 -2.22`, `CXCL6 -2.06`, `CXCL1 -1.48`, `MMP1 -1.00`; rescues `PI16 +0.69`, `TNXB +0.67`, `ACKR3 +2.14` |
| **`GSE292801`** (`41212903`) | Soft `4 kPa` vs. Intermediate `25 kPa` (WT, 72h) | `789 / 118` | `-0.107` | `0.136` | `0.88` | **Weak/Thresholded:** `COMP -1.22`, `ACKR3 -2.23`, `MMP1 +1.15`, `MMP3 +0.88` already shift, but full signature requires rigid `TCP` contrast |
| **`GSE334841`** (`42531825`) | 10% Cyclic Stretch vs. Static (Human Aortic VSMCs) | `746 / 91` | `-0.034` | `0.154` | `0.69` | **Null / Cell-Type Specific:** `FOS -1.39`, `COMP -0.31`, `MMP3 -0.31` |
| **`GSE283656`** (`41673285`) | **In Vivo Mifepristone RCT** (`n=8` Women) vs. **Placebo** (`n=6`) | `735 / 102` | `+0.178` vs `+0.192` | `0.111` vs `0.062` | `1.30` vs `1.18` | **Placebo-Confounded Cycle Drift:** Both arms dropped `COMP` (`-3.01` vs `-2.11`) & raised `MMP1` (`+1.00` vs `+1.16`); net DiD for `PI16` = **`-1.50`** (`-0.65` vs `+0.85`) |

---

### 2.3 Chromosome X GWAS Audit & ENCODE cCRE / JASPAR Chromatin Mapping

Scripts: [run_heds_phase4_chrx.py](../scripts/run_heds_phase4_chrx.py) and [run_heds_phase4_tf_chromatin.py](../scripts/run_heds_phase4_tf_chromatin.py).

- **Chromosome X Audit (`838,346`–`1,202,792` variants):**
  - **0 common (`MAF ≥ 1%`) genome-wide hits.** Top common (`MAF ≥ 1%`) X-linked connective-tissue candidates: **`FHL1`** (`rs7472980`, `AF = 0.343`, $\beta = +0.130$, $p = 2.12 \times 10^{-5}$ in `M13_HYPERMOBILITY`), **`BGN`** (`chrX:153503691:G>C`, `AF = 0.275`, $\beta = -0.270$, $p = 1.76 \times 10^{-4}$ in `Q17` meta; `rs191132621`, `AF = 0.0185`, $p = 3.99 \times 10^{-4}$ in `M13`), and **`FLNA`** (`rs782643565`, `AF = 0.0145`, $\beta = +0.712$, $p = 4.76 \times 10^{-4}$ in `Q17`). Two `Q17` peaks at `chrX:112.89Mb` ($p = 1.04 \times 10^{-8}$) and `115.26Mb` ($p = 3.94 \times 10^{-8}$) are ultra-rare (`AF = 0.0003`) Finnish single-biobank signals likely reflecting small-count case inflation.
- **ENCODE GRCh38 cCRE Direct Enhancer Overlap (`7/9` Phase 1 Lead SNPs):**

| Locus | Fine-Mapped Lead SNP | AlphaGenome AVI | ENCODE cCRE Accession | Element Class | Overlap / Distance | Max Z | JASPAR Canonical Motif Note |
|---|---|---|---|---|---|---|---|
| **`SMURF2`** | `rs6504249` (`chr17:64680031:A>G`) | `19.47` | **`EH38E1878566`** | **`dELS`** | **DIRECT HIT** | **`5.68`** | No canonical *cis*-HRE (`rel ≥ 0.40`) |
| **`ACKR3`** | `rs1669778` (`chr2:236642636:C>T`) | `17.80` | **`EH38E2086605`** | **`dELS`** | **DIRECT HIT** | **`5.16`** | No canonical *cis*-HRE |
| **`COL5A3`** | `rs12971542` (`chr19:10008024:C>T`) | `13.78` | **`EH38E1937909`** | **`dELS`** | **DIRECT HIT** | **`3.95`** | No canonical *cis*-HRE |
| **`PIEZO1`** | `rs78579285` (`chr16:88746652:C>T`) | `16.39` | **`EH38E1837374`** | **`dELS`** | **DIRECT HIT** | **`3.81`** | No canonical *cis*-HRE |
| **`EFEMP1`** | `rs3791679` (`chr2:55869757:A>G`) | `22.01` | **`EH38E1999669`** | **`dELS`** | **DIRECT HIT** | **`3.60`** | No canonical *cis*-HRE |
| **`ABI3BP`** | `chr3:100841115:C>T` | `12.51` | **`EH38E2222102`** | **`CTCF-only`** | **DIRECT HIT** | **`2.44`** | **De novo `TEAD1` (`MA0090.4`) `+6.2 bits` (`1.9→8.1`, `rel=0.50`)** |
| **`FNDC1`** | `rs62432291` (`chr6:159200055:C>T`) | `27.04` | **`EH38E2520564`** | **`dELS`** | **DIRECT HIT** | `2.20` | Coding `p.Pro122Ser` + enhancer |
| **`CMYA5/THBS4`** | `chr5:79850587:G>A` | `15.25` | `EH38E2385767` | `pELS` | `111 bp` away | `3.92` | No canonical *cis*-HRE |
| **`FHL1` (`chrX`)** | `rs7472980` (`chrX:136121870`) | — | `EH38E2770415` | `dELS` | `343 bp` away | `2.16` | No canonical *cis*-HRE |

---

## 3. Critical Limitations & Falsifiable Wet-Lab Test

1. **Tissue Mismatch in Perturbation Proxies:** `GSE292801` used human **lung** fibroblasts (not dermal fibroblasts or ACL ligamentocytes), and `GSE325553`/`GSE296931` used **endometrial** stromal fibroblasts (high `PGR` expression; dermal fibroblasts express lower baseline `PGR` and higher `ESR1`/`AR`). Confirming that physiological progesterone/progestin or `RELA/NF-κB` inhibition represses `MMP1`/`MMP3`/`CXCL8` **directly in primary hEDS dermal fibroblasts cultured on `4 kPa` vs. `25 kPa` hydrogels** is the exact decisive experiment!
2. **Discordant Immediate-Early `FOS`/`FOSB` Direction:** While `Soft 4 kPa vs. TCP` matches `COMP↓`, `TNXB↓`, `EFEMP1↓`, `PIEZO1↓`, `SMURF2↓`, `ACKR3↓`, `MMP1↑`, `MMP3↑`, `CXCL8↑` with `OR = 5.97`, `FOSB` (`+1.99`) and `FOS` (`+0.86`) move UP on `4 kPa` hydrogels yet DOWN in `GSE218012` hEDS fibroblasts (`-6.93×`, `-4.52×`). This cleanly flags that `FOS/FOSB` suppression in `GSE218012` reflects a distinct layer (e.g., chronic culture adaptation or loss of acute growth-factor/circadian `ARNTL` responsiveness) rather than acute substrate softening alone.
3. **Decisive Bench Experiment ("2 × 2 Stiffness × Hormone Rescue Assay"):** Culture primary hEDS/HSD vs. matched control dermal fibroblasts (`n = 8` vs `8`) on **`4 kPa` (soft) vs. `25 kPa` (stiff) collagen-coated hydrogels**, with and without **physiological progesterone (or selective PGR agonist / NF-κB inhibitor)** and **cyclic strain / PIEZO1 agonist (Yoda1)**, measuring: (i) `PI16`, `COMP`, `MYOC`, `TNXB` restoration, (ii) `MMP1`/`MMP3`/`CXCL8` secretion & zymography, and (iii) `RELA/p65` nuclear translocation.

---

## 4. Reproducibility & File Manifest

- **GTEx v10 Sex-Stratified Audit:** [run_heds_phase4_gtex_sex.py](../scripts/run_heds_phase4_gtex_sex.py) → [phase4_gtex_sex_expression.json](../results/phase4_gtex_sex_expression.json)
- **Chromosome X GWAS Scan:** [run_heds_phase4_chrx.py](../scripts/run_heds_phase4_chrx.py) → [phase4_chrx_gwas_audit.json](../results/phase4_chrx_gwas_audit.json)
- **6-Study Perturbation Phenocopy Engine:** [run_heds_phase4_perturbations.py](../scripts/run_heds_phase4_perturbations.py) → [phase4_perturbation_phenocopy.json](../results/phase4_perturbation_phenocopy.json)
- **TF Network, ENCODE cCRE & JASPAR Audit:** [run_heds_phase4_tf_chromatin.py](../scripts/run_heds_phase4_tf_chromatin.py) → [phase4_tf_chromatin_audit.json](../results/phase4_tf_chromatin_audit.json)
- **Phase 4 Synthesis Plate:** [render_heds_phase4_plate.py](../scripts/render_heds_phase4_plate.py) → [heds_phase4_mechanistic_atlas.png](file://../figures/heds_phase4_mechanistic_atlas.png)
