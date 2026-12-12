#!/usr/bin/env python3
"""
Phase 3 Stage A: Pan-Body 81-Cell-Type HPA Deconvolution of hEDS Multi-Omic Modules.
Tests the Three-Compartment Anatomical Architecture (Stromal/ECM vs Neurovascular vs
Hepatic Complement MAC vs Tissue Myeloid) using Human Protein Atlas single-cell nCPM.
"""
import json
import os
import numpy as np
import pandas as pd
from scipy import stats

OUT_DIR = "/Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75/scratch/heds"
os.makedirs(OUT_DIR, exist_ok=True)

HPA_PATH = "forge3d_bio/data/heds_spatial/hpa/rna_single_cell_type.tsv"
FIB_XLSX = "forge3d_bio/data/heds_proteomics/fibroblasts/cells2022/Supplementary materials/Table S2.xlsx"

def parse_eu_float(x):
    if pd.isna(x):
        return np.nan
    if isinstance(x, (int, float)):
        return float(x)
    s = str(x).strip().replace(",", ".")
    try:
        return float(s)
    except Exception:
        return np.nan

def load_fibroblast_degs():
    df = pd.read_excel(FIB_XLSX, sheet_name="hEDS-HSD vs control", header=0)
    # Identify gene symbol and fold change columns
    gene_col = [c for c in df.columns if "Gene" in str(c) and "Symbol" in str(c)][0]
    fc_col = [c for c in df.columns if "Fold" in str(c)][0]
    fdr_col = [c for c in df.columns if "FDR" in str(c)][0]
    df["gene"] = df[gene_col].astype(str).str.strip()
    df["fc"] = df[fc_col].apply(parse_eu_float)
    df["fdr"] = df[fdr_col].apply(parse_eu_float)
    df = df.dropna(subset=["gene", "fc"])
    # In this table negative FC means downregulated (e.g., -8.12 for PI16)
    dn = df[df["fc"] < 0].sort_values("fc", ascending=True)
    up = df[df["fc"] > 0].sort_values("fc", ascending=False)
    print(f"Loaded GSE218012 hEDS-HSD vs control DEGs: total={len(df)}, DN={len(dn)}, UP={len(up)}")
    print("Top 10 DN:", list(zip(dn["gene"].head(10), dn["fc"].head(10))))
    print("Top 10 UP:", list(zip(up["gene"].head(10), up["fc"].head(10))))
    return dn, up

def main():
    dn_df, up_df = load_fibroblast_degs()
    dn_all = dn_df["gene"].tolist()
    dn_top100 = dn_df["gene"].head(100).tolist()
    up_all = up_df["gene"].tolist()

    print("Loading HPA single-cell TSV...")
    hpa = pd.read_csv(HPA_PATH, sep="\t")
    print("HPA raw shape:", hpa.shape)
    # Pivot to Gene name x Cell type (mean across duplicate Ensembl IDs if any)
    mat = hpa.pivot_table(index="Gene name", columns="Cell type", values="nCPM", aggfunc="max").fillna(0.0)
    n_genes, n_ct = mat.shape
    print(f"HPA matrix: {n_genes} unique genes x {n_ct} cell types")

    log_mat = np.log2(mat.values + 1.0)
    # Within-gene z-score across all cell types
    mu = log_mat.mean(axis=1, keepdims=True)
    sd = log_mat.std(axis=1, keepdims=True)
    sd[sd == 0] = 1.0
    z_mat = (log_mat - mu) / sd
    z_df = pd.DataFrame(z_mat, index=mat.index, columns=mat.columns)

    # Yanai tau specificity per gene on log2(nCPM+1)
    row_max = log_mat.max(axis=1, keepdims=True)
    safe_max = np.where(row_max > 0, row_max, 1.0)
    norm_x = log_mat / safe_max
    tau = np.sum(1.0 - norm_x, axis=1) / (n_ct - 1)
    tau[row_max[:, 0] == 0] = 0.0
    tau_s = pd.Series(tau, index=mat.index)

    modules = {
        "M1_GWAS_ECM": [
            "FNDC1", "EFEMP1", "SMURF2", "PIEZO1", "LOXL1", "THBS2", "THBS4",
            "COL12A1", "COL5A3", "SNED1", "TNXB", "VCAN", "ABI3BP", "FBLN2"
        ],
        "M2_GWAS_NeuroVasc": ["ACKR3", "SLC39A13", "PSMC3", "SPI1"],
        "M3_Serum_ECM_Clean": [
            "MYOC", "COMP", "SMOC2", "SPOCK1", "PDGFRA", "BMP4",
            "COL18A1", "COL6A3", "CAVIN2", "MAN2A1", "CA14"
        ],
        "M4_Fibroblast_DN_Top100": dn_top100,
        "M4_Fibroblast_DN_All": dn_all,
        "M4b_Fibroblast_UP_All": up_all,
        "M5_Complement_MAC_HDL": [
            "C8B", "C8G", "C8A", "C9", "C3", "CFB", "CFI", "C4BPB", "PON1", "SAA4"
        ],
        "M6_Myeloid_C1q_Mast": [
            "CLEC10A", "C1QA", "C1QB", "C1QC", "C1R", "C1S", "TPSAB1", "TPSB2", "CPA3", "KIT"
        ],
    }

    module_results = {}
    all_genes_set = set(z_df.index)

    for mname, glist in modules.items():
        present = [g for g in glist if g in all_genes_set]
        missing = [g for g in glist if g not in all_genes_set]
        sub_z = z_df.loc[present]
        bg_idx = [g for g in z_df.index if g not in set(present)]
        bg_z = z_df.loc[bg_idx]

        rows = []
        pvals = []
        for ct in z_df.columns:
            vals = sub_z[ct].values
            bg_vals = bg_z[ct].values
            mean_z = float(np.mean(vals))
            med_z = float(np.median(vals))
            mean_ncpm = float(mat.loc[present, ct].mean())
            med_ncpm = float(mat.loc[present, ct].median())
            # One-sided Mann-Whitney U (greater) vs all background genes in same cell type
            stat, p = stats.mannwhitneyu(vals, bg_vals, alternative="greater")
            pvals.append(p)
            rows.append({
                "cell_type": ct,
                "mean_z": round(mean_z, 4),
                "median_z": round(med_z, 4),
                "mean_ncpm": round(mean_ncpm, 2),
                "median_ncpm": round(med_ncpm, 2),
                "p_mwu": float(p),
            })

        # BH-FDR across all cell types for this module
        pvals_arr = np.array(pvals)
        order = np.argsort(pvals_arr)
        ranks = np.empty_like(order)
        ranks[order] = np.arange(1, len(pvals_arr) + 1)
        fdr = np.minimum(1.0, pvals_arr * len(pvals_arr) / ranks)
        # enforce monotonicity
        fdr_sorted = fdr[order]
        for i in range(len(fdr_sorted) - 2, -1, -1):
            fdr_sorted[i] = min(fdr_sorted[i], fdr_sorted[i + 1])
        fdr[order] = fdr_sorted

        for i, r in enumerate(rows):
            r["fdr"] = float(fdr[i])

        rows.sort(key=lambda x: x["mean_z"], reverse=True)
        module_results[mname] = {
            "n_input": len(glist),
            "n_mapped": len(present),
            "missing": missing,
            "top15_cell_types": rows[:15],
            "all_cell_types": {r["cell_type"]: r for r in rows},
        }
        print(f"\n=== {mname} ({len(present)}/{len(glist)} mapped) ===")
        for r in rows[:8]:
            print(f"  {r['cell_type']:32s} mean_z={r['mean_z']:+.2f}  med_nCPM={r['median_ncpm']:7.1f}  p={r['p_mwu']:.2e}  FDR={r['fdr']:.2e}")

    # Gene-level top cell types for key anchor genes
    key_genes = [
        "PI16", "COMP", "MYOC", "TNXB", "EFEMP1", "FNDC1", "SMURF2", "PIEZO1",
        "LOXL1", "THBS2", "THBS4", "COL12A1", "COL5A3", "VCAN", "SMOC2", "PDGFRA",
        "BMP4", "CAVIN2", "ACKR3", "CLEC10A", "C1QA", "C1R", "C8A", "C8B", "C8G",
        "C9", "C3", "CFB", "CFI", "PON1", "SAA4", "TPSAB1", "SPI1"
    ]
    gene_profiles = {}
    for g in key_genes:
        if g not in all_genes_set:
            continue
        row = mat.loc[g].sort_values(ascending=False)
        zrow = z_df.loc[g]
        top5 = [
            {"cell_type": ct, "nCPM": round(float(row[ct]), 2), "z": round(float(zrow[ct]), 2)}
            for ct in row.index[:5]
        ]
        # Specifically record key reference cell types
        ref_cts = [
            "Fibroblasts", "Smooth muscle cells", "Endothelial cells", "Schwann cells",
            "Hepatocytes", "Macrophages", "Dendritic cells", "Adipocytes",
            "Skeletal myocytes", "Cardiomyocytes"
        ]
        # case-insensitive match to exact HPA names
        ct_lower = {c.lower(): c for c in mat.columns}
        ref_vals = {}
        for rc in ref_cts:
            exact = ct_lower.get(rc.lower())
            if exact:
                ref_vals[exact] = round(float(mat.loc[g, exact]), 2)
        gene_profiles[g] = {
            "tau": round(float(tau_s[g]), 4),
            "max_ncpm": round(float(row.iloc[0]), 2),
            "top5": top5,
            "ref_ncpm": ref_vals,
        }

    print("\n=== KEY ANCHOR GENE TOP-1 CELL TYPE ===")
    for g, info in gene_profiles.items():
        t1 = info["top5"][0]
        t2 = info["top5"][1]
        print(f"  {g:10s} tau={info['tau']:.3f} | #1 {t1['cell_type']} ({t1['nCPM']} nCPM, z={t1['z']:+.1f}) | #2 {t2['cell_type']} ({t2['nCPM']})")

    out = {
        "n_genes": int(n_genes),
        "n_cell_types": int(n_ct),
        "cell_types": list(mat.columns),
        "modules": module_results,
        "gene_profiles": gene_profiles,
    }
    out_path = os.path.join(OUT_DIR, "phase3_hpa_deconvolution.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved -> {out_path}")

if __name__ == "__main__":
    main()
