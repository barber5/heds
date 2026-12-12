#!/usr/bin/env python3
import json
import pandas as pd

t2 = pd.ExcelFile("forge3d_bio/data/heds_proteomics/fibroblasts/cells2022/Supplementary materials/Table S2.xlsx", engine="openpyxl")
def load_t2(sheet):
    raw = t2.parse(sheet, header=None)
    # Find first data row where col 2 is 'protein-coding' or 'ncRNA' or col 5 is numeric
    start = 0
    for i in range(min(5, len(raw))):
        try:
            float(raw.iloc[i, 5])
            start = i
            break
        except Exception:
            pass
    df = raw.iloc[start:, :8].copy()
    df.columns = ["gene", "desc", "biotype", "mean_aff", "mean_ctrl", "FC", "p", "FDR"]
    df = df[df["gene"].notna()].copy()
    df["_g"] = df["gene"].astype(str).str.strip().str.upper()
    return df

df_all = load_t2("hEDS-HSD vs control")
df_heds = load_t2("hEDS vs controls")
df_hsd = load_t2("HSD vs controls")
print(f"Cells 2022 loaded: All={len(df_all)}, hEDS={len(df_heds)}, HSD={len(df_hsd)}")
gcol, fccol, pcol = "gene", "FC", "FDR"

t3 = pd.ExcelFile("forge3d_bio/data/heds_proteomics/fibroblasts/ijms2026/Supplementary Table S3.xlsx", engine="openpyxl")
df_mir = t3.parse("388Target_42miRNAup_826DEGdown", skiprows=1)
print("\nIJMS 2026 388 miRNA-silenced targets cols:", list(df_mir.columns)[:8], "shape:", df_mir.shape)
print(df_mir.head(3).to_string())
mir_genes = set()
for ci in range(df_mir.shape[1]):
    s = set(df_mir.iloc[:, ci].dropna().astype(str).str.strip().str.upper())
    if len(s) >= 200 and any(x in s for x in ("COMP", "COL5A1", "COL12A1", "EFEMP1", "SMAD3", "FN1", "TGFBR1", "PDGFRA", "LOXL1")):
        mir_genes = s
        break
print("Unique 388 miRNA-targeted genes parsed:", len(mir_genes))

audit = json.load(open("/Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75/scratch/heds/phase2_proteomics_audit.json"))
ms_sig = {r["gene"]: r for r in audit["norris_full_proteins"] if (r["welch_p"] < 0.05 or (r["adj_p"] is not None and r["adj_p"] < 0.05))}
ol_surv = {r["gene"]: r for r in audit["olink_proteins"] if (r["ols_p_hemo_adj"] is not None and r["ols_p_hemo_adj"] < 0.025)}
ol_pub69 = {r["gene"]: r for r in audit["olink_proteins"] if r["in_pub69"]}

p1_genes = [
    "FNDC1", "EFEMP1", "SMURF2", "PIEZO1", "LOXL1", "THBS2", "THBS4", "COL12A1", "COL5A3",
    "SNED1", "KCNE2", "ACKR3", "KCNV1", "SLC39A13", "PSMC3", "SPI1", "MADD", "MYBPC3",
    "CSMD1", "FBLN2", "TNXB", "KLK15", "COL5A1", "COL3A1", "ABI3BP", "GDF5", "VCAN"
]
comp_genes = [
    "C1QA", "C1QB", "C1QC", "C1R", "C1S", "C2", "C3", "C4A", "C4B", "C5", "C6", "C7",
    "C8A", "C8B", "C8G", "C9", "CFB", "CFD", "CFH", "CFI", "SERPING1", "C4BPB"
]

fib_map = df_all.drop_duplicates("_g").set_index("_g").to_dict(orient="index")
fib_h_map = df_heds.drop_duplicates("_g").set_index("_g").to_dict(orient="index")
fib_s_map = df_hsd.drop_duplicates("_g").set_index("_g").to_dict(orient="index")

print("\n=== 1. PHASE 1 GENETIC LOCI IN DERMAL FIBROBLASTS (GSE218012 952 DEGs & 2026 miRNome) ===")
p1_fib_hits = []
for g in p1_genes:
    in_all = g in fib_map
    in_h = g in fib_h_map
    in_s = g in fib_s_map
    in_mir = g in mir_genes
    if in_all or in_h or in_s or in_mir:
        fc = fib_map[g][fccol] if in_all else (fib_h_map[g].get(fccol, "sub") if in_h else (fib_s_map[g].get(fccol, "sub") if in_s else "NA"))
        pv = fib_map[g][pcol] if in_all else "NA"
        print(f"  {g:<10s} | Fibro_All={in_all} (FC={fc}, p={pv}) | hEDS={in_h} HSD={in_s} | miR388={in_mir}")
        p1_fib_hits.append({"gene": g, "fc": str(fc), "p": str(pv), "in_all": in_all, "in_heds": in_h, "in_hsd": in_s, "in_mir388": in_mir})

print("\n=== 2. PHASE 2 HEMOLYSIS-INDEPENDENT OLINK SURVIVORS IN DERMAL FIBROBLASTS ===")
ol_fib_hits = []
for g, r in sorted(ol_surv.items(), key=lambda x: x[1]["ols_p_hemo_adj"]):
    in_all = g in fib_map
    in_h = g in fib_h_map
    in_s = g in fib_s_map
    in_mir = g in mir_genes
    if in_all or in_h or in_s or in_mir or g in ("MYOC", "COMP", "CLEC10A", "SMOC2", "SPOCK1", "PDGFRA", "BMP4", "CA14", "TNNI3"):
        fc = fib_map[g][fccol] if in_all else "not_DEG"
        print(f"  {g:<10s} | Olink_ADJ b={r['ols_b_hemo_adj']:+.3f} (p={r['ols_p_hemo_adj']:.2e}) | Fibro_All={in_all} (FC={fc}) | hEDS={in_h} HSD={in_s} | miR388={in_mir}")
        ol_fib_hits.append({"gene": g, "ol_adj_b": r["ols_b_hemo_adj"], "ol_adj_p": r["ols_p_hemo_adj"], "fibro_fc": str(fc), "in_fibro": in_all, "in_heds": in_h, "in_hsd": in_s, "in_mir388": in_mir})

print("\n=== 3. PHASE 2 NORRIS MS HITS + COMPLEMENT IN DERMAL FIBROBLASTS ===")
ms_fib_hits = []
for g in sorted(set(ms_sig.keys()) | set(comp_genes)):
    in_all = g in fib_map
    in_h = g in fib_h_map
    in_s = g in fib_s_map
    in_mir = g in mir_genes
    if in_all or in_h or in_s:
        fc = fib_map[g][fccol] if in_all else "sub-only"
        ms_g = ms_sig[g]["hedges_g"] if g in ms_sig else None
        mg_s = f"{ms_g:+.2f}" if ms_g is not None else "NA"
        print(f"  {g:<10s} | MS_g={mg_s:>6s} | Fibro_All={in_all} (FC={fc}) | hEDS={in_h} HSD={in_s} | miR388={in_mir}")
        ms_fib_hits.append({"gene": g, "ms_g": ms_g, "fibro_fc": str(fc), "in_fibro": in_all, "in_heds": in_h, "in_hsd": in_s, "in_mir388": in_mir})

print("\n=== 4. ALL OLINK PUB-69 DEPs PRESENT IN DERMAL FIBROBLAST 952 DEGs ===")
ol69_fib = sorted(set(ol_pub69.keys()) & set(fib_map.keys()))
for g in ol69_fib:
    r = ol_pub69[g]
    print(f"  {g:<10s} | Olink unadj={r['ols_b_unadj']:+.3f} hemo_adj={r['ols_b_hemo_adj']:+.3f} (r_hemo_C={r['r_hemo_ctrl']:+.2f}) | Fibro FC={fib_map[g][fccol]} | miR388={g in mir_genes}")

out = {
    "p1_in_fibro": p1_fib_hits,
    "ol_surv_in_fibro": ol_fib_hits,
    "ms_comp_in_fibro": ms_fib_hits,
    "ol69_in_fibro": [{"gene": g, "fibro_fc": str(fib_map[g][fccol]), "ol_adj_b": ol_pub69[g]["ols_b_hemo_adj"], "r_hemo_c": ol_pub69[g]["r_hemo_ctrl"], "in_mir388": g in mir_genes} for g in ol69_fib],
    "n_fibro_all_degs": len(df_all),
    "n_mir388": len(mir_genes),
}
out_p = "/Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75/scratch/heds/phase2_fibroblast_triangulation.json"
json.dump(out, open(out_p, "w"), indent=2)
print("Saved:", out_p)
