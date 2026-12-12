#!/usr/bin/env python3
"""
Phase 4 Prong 3: Cross-Perturbation Mechanistic Phenocopy Engine
Tests 10 human experimental contrasts across 6 independent GEO RNA-seq studies:
  - Soft ECM (4 kPa) vs Stiff ECM (25 kPa / TCP) in human fibroblasts (GSE292801, PMID:41212903)
  - CD90/THY1 mechanoreceptor KO vs WT human fibroblasts (GSE292801)
  - Cyclic Mechanical Stretch vs Static in human dermal fibroblasts (GSE269384)
  - 10% Cyclic Stretch & Hydrostatic Pressure in human aortic SMCs (GSE334841, PMID:42531825)
  - Progestin (MPA) vs Vehicle in human endometrial stromal cells (GSE296931, PMID:40848834)
  - Estradiol + Progestin + cAMP (EPC) vs Ctrl & vs cAMP-only in 3D human stromal organoids (GSE325553, PMID:42246078)
  - In vivo Mifepristone (PGR Antagonist) RCT paired biopsies Post vs Pre vs Placebo (GSE283656, PMID:41673285)

Evaluates exact phenocopy vs rescue against the GSE218012 hEDS/HSD fibroblast transcriptome
(826 DN + 126 UP DEGs) plus Phase 1 GWAS ECM and Phase 2 Serum ECM anchors.
"""
import json
import os
import numpy as np
import pandas as pd
from scipy import stats

OUT_DIR = "/Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75/scratch/heds"
MECH_DIR = "forge3d_bio/data/heds_mechanistic"
FIB_XLSX = "forge3d_bio/data/heds_proteomics/fibroblasts/cells2022/Supplementary materials/Table S2.xlsx"

ANCHOR_GENES = [
    "PI16", "FOSB", "FOS", "IGFBP7", "DEPTOR", "COMP", "MYOC", "TNXB",
    "EFEMP1", "FNDC1", "SMURF2", "PIEZO1", "LOXL1", "THBS2", "THBS4",
    "COL12A1", "COL5A3", "VCAN", "SMOC2", "PDGFRA", "BMP4", "ACKR3",
    "MMP1", "MMP3", "CXCL1", "CXCL5", "CXCL6", "CXCL8", "CCL19", "C1R", "C3"
]

M1_GWAS_ECM = [
    "FNDC1", "EFEMP1", "SMURF2", "PIEZO1", "LOXL1", "THBS2", "THBS4",
    "COL12A1", "COL5A3", "SNED1", "TNXB", "VCAN", "ABI3BP", "FBLN2"
]
M3_SERUM_ECM = [
    "MYOC", "COMP", "SMOC2", "SPOCK1", "PDGFRA", "BMP4",
    "COL18A1", "COL6A3", "CAVIN2", "MAN2A1"
]

def parse_eu_float(x):
    if pd.isna(x): return np.nan
    if isinstance(x, (int, float)): return float(x)
    try: return float(str(x).strip().replace(",", "."))
    except Exception: return np.nan

def load_heds_degs():
    df = pd.read_excel(FIB_XLSX, sheet_name="hEDS-HSD vs control", header=0)
    gene_col = [c for c in df.columns if "Gene" in str(c) and "Symbol" in str(c)][0]
    fc_col = [c for c in df.columns if "Fold" in str(c)][0]
    df["gene"] = df[gene_col].astype(str).str.strip()
    df["fc"] = df[fc_col].apply(parse_eu_float)
    df = df.dropna(subset=["gene", "fc"])
    # Convert linear signed fold change (-8.12 -> -log2(8.12), +11.77 -> +log2(11.77))
    df["heds_log2fc"] = np.where(df["fc"] < 0, -np.log2(np.abs(df["fc"])), np.log2(np.abs(df["fc"])))
    df = df.drop_duplicates(subset=["gene"])
    dn = set(df[df["fc"] < 0]["gene"])
    up = set(df[df["fc"] > 0]["gene"])
    lfc_map = dict(zip(df["gene"], df["heds_log2fc"]))
    return dn, up, lfc_map

def hedges_g(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    nx, ny = len(x), len(y)
    if nx < 2 or ny < 2: return 0.0
    sx, sy = np.var(x, ddof=1), np.var(y, ddof=1)
    sp = np.sqrt(((nx - 1) * sx + (ny - 1) * sy) / (nx + ny - 2))
    if sp == 0: return 0.0
    d = (np.mean(x) - np.mean(y)) / sp
    j = 1.0 - 3.0 / (4.0 * (nx + ny - 2) - 1.0)
    return float(d * j)

def evaluate_contrast(name, study, category, lfc_series, dn_set, up_set, heds_lfc_map):
    """
    lfc_series: pd.Series indexed by gene symbol -> log2FC (Perturbed - Control)
    """
    s = lfc_series.dropna()
    s = s[np.isfinite(s)]
    dn_genes = [g for g in dn_set if g in s.index]
    up_genes = [g for g in up_set if g in s.index]
    bg_genes = [g for g in s.index if g not in dn_set and g not in up_set]

    dn_v = s.loc[dn_genes].values
    up_v = s.loc[up_genes].values
    bg_v = s.loc[bg_genes].values

    # Separation between hEDS-UP and hEDS-DN genes in this perturbation!
    # Positive g_up_vs_dn = PHENOCOPY (hEDS-UP moves UP, hEDS-DN moves DOWN)
    # Negative g_up_vs_dn = RESCUE (hEDS-DN moves UP, hEDS-UP moves DOWN)
    g_sep = hedges_g(up_v, dn_v)
    _, p_sep = stats.mannwhitneyu(up_v, dn_v, alternative="two-sided")
    _, p_dn_vs_bg = stats.mannwhitneyu(dn_v, bg_v, alternative="two-sided")
    _, p_up_vs_bg = stats.mannwhitneyu(up_v, bg_v, alternative="two-sided")

    # Exact Spearman rank correlation across all mapped hEDS DEGs
    both = dn_genes + up_genes
    h_vec = np.array([heds_lfc_map[g] for g in both])
    p_vec = s.loc[both].values
    rho, p_rho = stats.spearmanr(h_vec, p_vec)

    # Exact 2x2 sign concordance (Fisher's Exact Test)
    # Concordant: hEDS_DN < 0 & hEDS_UP > 0
    dn_neg = int(np.sum(dn_v < 0))
    dn_pos = int(np.sum(dn_v > 0))
    up_neg = int(np.sum(up_v < 0))
    up_pos = int(np.sum(up_v > 0))
    odds, p_fisher = stats.fisher_exact([[up_pos, up_neg], [dn_pos, dn_neg]])

    # Module mean log2FC for M1_GWAS_ECM and M3_Serum_ECM
    m1_vals = [float(s[g]) for g in M1_GWAS_ECM if g in s.index]
    m3_vals = [float(s[g]) for g in M3_SERUM_ECM if g in s.index]
    _, p_m1 = stats.mannwhitneyu(m1_vals, bg_v, alternative="two-sided") if len(m1_vals) >= 5 else (0, 1.0)
    _, p_m3 = stats.mannwhitneyu(m3_vals, bg_v, alternative="two-sided") if len(m3_vals) >= 5 else (0, 1.0)

    anchors = {g: round(float(s[g]), 3) for g in ANCHOR_GENES if g in s.index}

    verdict = "PHENOCOPY" if (g_sep > 0.20 and p_sep < 1e-3) else ("RESCUE" if (g_sep < -0.20 and p_sep < 1e-3) else "MIXED/WEAK")
    print(f"\n[{study}] {name} ({category}) -> {verdict}")
    print(f"  Mapped: DN={len(dn_v)} (mean={np.mean(dn_v):+.3f}, p_bg={p_dn_vs_bg:.2e}) | UP={len(up_v)} (mean={np.mean(up_v):+.3f}, p_bg={p_up_vs_bg:.2e})")
    print(f"  Phenocopy Sep (UP vs DN): g={g_sep:+.3f}, p={p_sep:.2e} | Spearman rho={rho:+.3f} (p={p_rho:.2e}) | Fisher OR={odds:.2f} (p={p_fisher:.2e})")
    print(f"  M1_GWAS_ECM mean_lfc={np.mean(m1_vals):+.3f} (p={p_m1:.2e}) | M3_Serum_ECM mean_lfc={np.mean(m3_vals):+.3f} (p={p_m3:.2e})")
    key_show = ["PI16", "FOSB", "FOS", "IGFBP7", "COMP", "MYOC", "TNXB", "EFEMP1", "PIEZO1", "SMURF2", "ACKR3", "MMP1", "MMP3", "CXCL1", "CXCL6", "CXCL8"]
    print("  Anchors:", " ".join(f"{g}:{anchors[g]:+.2f}" for g in key_show if g in anchors))

    return {
        "contrast": name,
        "study": study,
        "category": category,
        "verdict": verdict,
        "n_dn_mapped": len(dn_v),
        "n_up_mapped": len(up_v),
        "mean_lfc_dn": round(float(np.mean(dn_v)), 4),
        "mean_lfc_up": round(float(np.mean(up_v)), 4),
        "p_dn_vs_bg": float(p_dn_vs_bg),
        "p_up_vs_bg": float(p_up_vs_bg),
        "phenocopy_g_up_vs_dn": round(float(g_sep), 4),
        "phenocopy_p_mwu": float(p_sep),
        "spearman_rho": round(float(rho), 4),
        "spearman_p": float(p_rho),
        "fisher_or": round(float(odds), 3) if np.isfinite(odds) else None,
        "fisher_p": float(p_fisher),
        "sign_counts": {"dn_neg": dn_neg, "dn_pos": dn_pos, "up_neg": up_neg, "up_pos": up_pos},
        "m1_gwas_mean_lfc": round(float(np.mean(m1_vals)), 4) if m1_vals else None,
        "m1_gwas_p": float(p_m1),
        "m3_serum_mean_lfc": round(float(np.mean(m3_vals)), 4) if m3_vals else None,
        "m3_serum_p": float(p_m3),
        "anchors_log2fc": anchors,
    }

def lfc_from_counts(df, grp_a, grp_b, already_log2=False, pseudocount=1.0):
    A = df[grp_a].apply(pd.to_numeric, errors="coerce")
    B = df[grp_b].apply(pd.to_numeric, errors="coerce")
    if already_log2:
        lfc = A.mean(axis=1) - B.mean(axis=1)
        expr_ok = (A.mean(axis=1) > -2.0) | (B.mean(axis=1) > -2.0)
        return lfc[expr_ok]
    else:
        ma = A.mean(axis=1)
        mb = B.mean(axis=1)
        expr_ok = (ma >= 0.5) | (mb >= 0.5)
        lfc = np.log2((ma + pseudocount) / (mb + pseudocount))
        return lfc[expr_ok]

def main():
    dn_set, up_set, heds_lfc = load_heds_degs()
    results = []

    # 1. GSE292801: Human Fibroblasts on Soft (4 kPa) vs Stiff (25 kPa / TCP) + THY1/CD90 KO
    df292 = pd.read_csv(os.path.join(MECH_DIR, "GSE292801_NormCountMatrix.csv.gz"))
    df292 = df292.dropna(subset=["hgnc_symbol"]).drop_duplicates(subset=["hgnc_symbol"]).set_index("hgnc_symbol")
    # Soft 4 kPa vs Stiff 25 kPa (WT, 72h & 24h)
    results.append(evaluate_contrast(
        "Soft ECM (4 kPa) vs Stiff (25 kPa) [WT Fibroblasts, 72h]", "GSE292801", "Mechanical_Stiffness",
        lfc_from_counts(df292, [f"W-4-72_{i}" for i in range(1,5)], [f"W-25-72_{i}" for i in range(1,5)]),
        dn_set, up_set, heds_lfc
    ))
    results.append(evaluate_contrast(
        "Soft ECM (4 kPa) vs Rigid TCP [WT Fibroblasts, 72h]", "GSE292801", "Mechanical_Stiffness",
        lfc_from_counts(df292, [f"W-4-72_{i}" for i in range(1,5)], [f"W-T-72_{i}" for i in range(1,5)]),
        dn_set, up_set, heds_lfc
    ))
    results.append(evaluate_contrast(
        "CD90/THY1 Mechanoreceptor KO vs WT [Soft 4 kPa, 72h]", "GSE292801", "Mechanical_Stiffness",
        lfc_from_counts(df292, [f"T-4-72_{i}" for i in range(1,5)], [f"W-4-72_{i}" for i in range(1,5)]),
        dn_set, up_set, heds_lfc
    ))

    # 2. GSE269384: Human Dermal Fibroblasts Mechanical Stretch vs Static
    df269 = pd.read_excel(os.path.join(MECH_DIR, "GSE269384_Processed_data.xlsx"), header=8)
    df269 = df269.dropna(subset=["Gene_Name"]).drop_duplicates(subset=["Gene_Name"]).set_index("Gene_Name")
    results.append(evaluate_contrast(
        "Mechanical Stretch (MS-NC) vs Static (Ctrl-NC) [Dermal Fibroblasts]", "GSE269384", "Mechanical_Stretch",
        lfc_from_counts(df269, ["MS-NC"], ["Ctrl-NC"], pseudocount=0.5),
        dn_set, up_set, heds_lfc
    ))
    results.append(evaluate_contrast(
        "Mechanical Stretch (All 3) vs Static (All 3) [Dermal Fibroblasts]", "GSE269384", "Mechanical_Stretch",
        lfc_from_counts(df269, ["MS-NC", "MS-SH2", "MS-SH3"], ["Ctrl-NC", "Ctrl-SH2", "Ctrl-SH3"], pseudocount=0.5),
        dn_set, up_set, heds_lfc
    ))

    # 3. GSE334841: Human Aortic Smooth Muscle Cells 10% Cyclic Stretch vs Static
    df334 = pd.read_csv(os.path.join(MECH_DIR, "GSE334841_TPM_Matrix_ann.txt.gz"), sep="\t")
    df334 = df334.dropna(subset=["gene_sym"]).drop_duplicates(subset=["gene_sym"]).set_index("gene_sym")
    results.append(evaluate_contrast(
        "10% Cyclic Stretch vs Static [Human Aortic VSMCs]", "GSE334841", "Vascular_Stretch",
        lfc_from_counts(df334, ["Stretch_N_1", "Stretch_N_2", "Stretch_N_3"], ["Static_1", "Static_2", "Static_3"], pseudocount=0.5),
        dn_set, up_set, heds_lfc
    ))

    # 4. GSE296931: Human Endometrial Stromal Cells (THESC) Progestin MPA vs Vehicle
    df296 = pd.read_csv(os.path.join(MECH_DIR, "GSE296931_log2cpm.csv.gz"))
    df296 = df296.dropna(subset=["Gene"]).drop_duplicates(subset=["Gene"]).set_index("Gene")
    results.append(evaluate_contrast(
        "Progestin (MPA) vs Vehicle [WT Human Stromal THESC]", "GSE296931", "Hormone_Progesterone",
        lfc_from_counts(df296, ["NT.MPA.R1", "NT.MPA.R2", "NT.MPA.R3"], ["NT.Veh.R1", "NT.Veh.R2", "NT.Veh.R3"], already_log2=True),
        dn_set, up_set, heds_lfc
    ))
    results.append(evaluate_contrast(
        "Progestin (MPA) vs Vehicle [PGR-Enhanced Human Stromal THESC, n=9v9]", "GSE296931", "Hormone_Progesterone",
        lfc_from_counts(df296,
                        ["NT.MPA.R1","NT.MPA.R2","NT.MPA.R3","U1U2.MPA.R1","U1U2.MPA.R2","U1U2.MPA.R3","Promoter.MPA.R1","Promoter.MPA.R2","Promoter.MPA.R3"],
                        ["NT.Veh.R1","NT.Veh.R2","NT.Veh.R3","U1U2.Veh.R1","U1U2.Veh.R2","U1U2.Veh.R3","Promoter.Veh.R1","Promoter.Veh.R2","Promoter.Veh.R3"],
                        already_log2=True),
        dn_set, up_set, heds_lfc
    ))

    # 5. GSE325553: Primary Human 3D Endometrial Stromal Organoids (EPC = E2+MPA+cAMP)
    df325 = pd.read_csv(os.path.join(MECH_DIR, "GSE325553_rawCounts_all.csv.gz"))
    gcol = df325.columns[0]
    df325 = df325.dropna(subset=[gcol]).drop_duplicates(subset=[gcol]).set_index(gcol)
    # Normalize library sizes to CPM before log2FC!
    num_cols = [c for c in df325.columns]
    df325_num = df325[num_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    df325_cpm = df325_num.div(df325_num.sum(axis=0), axis=1) * 1e6
    results.append(evaluate_contrast(
        "Estradiol + Progestin + cAMP (EPC) vs Control [3D Primary Stromal Organoids]", "GSE325553", "Hormone_E2_P4",
        lfc_from_counts(df325_cpm, ["E1", "E2", "E3", "E5", "E6"], ["C1", "C2", "C3", "C4"], pseudocount=1.0),
        dn_set, up_set, heds_lfc
    ))
    results.append(evaluate_contrast(
        "Pure Estradiol + Progestin Effect (EPC vs cAMP-only) [3D Primary Stromal]", "GSE325553", "Hormone_E2_P4",
        lfc_from_counts(df325_cpm, ["E1", "E2", "E3", "E5", "E6"], ["A1", "A2", "A3", "A4", "A5"], pseudocount=1.0),
        dn_set, up_set, heds_lfc
    ))

    # 6. GSE283656: Real Human In Vivo Mifepristone (PGR Antagonist) RCT (Paired Post B vs Pre A)
    df_tx = pd.read_csv(os.path.join(MECH_DIR, "GSE283656_Treatment.txt.gz"), sep="\t").set_index("Feature")
    df_pl = pd.read_csv(os.path.join(MECH_DIR, "GSE283656_Placebo.txt.gz"), sep="\t").set_index("Feature")
    # Paired within-subject log2FC for Mifepristone arm (8 women: 6, 8, 9, 10, 14, 15, 21, 35)
    tx_subjs = sorted(set(c[:-1] for c in df_tx.columns if c.endswith("A")) & set(c[:-1] for c in df_tx.columns if c.endswith("B")))
    tx_diffs = []
    for s in tx_subjs:
        a = pd.to_numeric(df_tx[f"{s}A"], errors="coerce")
        b = pd.to_numeric(df_tx[f"{s}B"], errors="coerce")
        tx_diffs.append(np.log2((b + 1.0) / (a + 1.0)))
    tx_mean_lfc = pd.concat(tx_diffs, axis=1).mean(axis=1)
    tx_expr = df_tx.apply(pd.to_numeric, errors="coerce").mean(axis=1) >= 2.0
    results.append(evaluate_contrast(
        f"In Vivo Mifepristone (PGR Blockade, Post vs Pre, n={len(tx_subjs)} Women RCT)", "GSE283656", "Hormone_InVivo_RCT",
        tx_mean_lfc[tx_expr], dn_set, up_set, heds_lfc
    ))

    # Placebo arm negative control check!
    pl_subjs = sorted(set(c[:-1] for c in df_pl.columns if c.endswith("A")) & set(c[:-1] for c in df_pl.columns if c.endswith("B")))
    pl_diffs = []
    for s in pl_subjs:
        a = pd.to_numeric(df_pl[f"{s}A"], errors="coerce")
        b = pd.to_numeric(df_pl[f"{s}B"], errors="coerce")
        pl_diffs.append(np.log2((b + 1.0) / (a + 1.0)))
    pl_mean_lfc = pd.concat(pl_diffs, axis=1).mean(axis=1)
    pl_expr = df_pl.apply(pd.to_numeric, errors="coerce").mean(axis=1) >= 2.0
    results.append(evaluate_contrast(
        f"In Vivo Placebo Control (Post vs Pre, n={len(pl_subjs)} Women RCT Neg Ctrl)", "GSE283656", "Hormone_InVivo_RCT_Ctrl",
        pl_mean_lfc[pl_expr], dn_set, up_set, heds_lfc
    ))

    out_path = os.path.join(OUT_DIR, "phase4_perturbation_phenocopy.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved -> {out_path}")

if __name__ == "__main__":
    main()
