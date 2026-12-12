#!/usr/bin/env python3
"""
Phase 4 Prong 1: GTEx v10 Multi-Tissue Human Sex-Biased Expression Audit
Queries individual-donor sex-stratified TPM arrays (N ~ 200-800 donors per tissue)
across 7 decisive human tissues for our 56-gene Phase 1-3 hEDS/HSD + Hormone Receptor panel.
"""
import json
import os
import time
import urllib.parse
import urllib.request
import numpy as np
import pandas as pd
from scipy import stats

OUT_DIR = "/Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75/scratch/heds"
os.makedirs(OUT_DIR, exist_ok=True)

BASE = "https://gtexportal.org/api/v2"

GENE_GROUPS = {
    "M1_GWAS_ECM": [
        "FNDC1", "EFEMP1", "SMURF2", "PIEZO1", "LOXL1", "THBS2", "THBS4",
        "COL12A1", "COL5A3", "SNED1", "TNXB", "VCAN", "ABI3BP", "FBLN2"
    ],
    "M2_GWAS_NeuroVasc": ["ACKR3", "SLC39A13", "PSMC3", "SPI1"],
    "M3_Serum_ECM_Clean": [
        "MYOC", "COMP", "SMOC2", "SPOCK1", "PDGFRA", "BMP4",
        "COL18A1", "COL6A3", "CAVIN2", "MAN2A1"
    ],
    "M4_Priming_Switch": [
        "PI16", "FOSB", "FOS", "IGFBP7", "DEPTOR",
        "MMP1", "MMP3", "CXCL1", "CXCL6", "CXCL8", "CCL19"
    ],
    "M5_Hepatic_MAC_HDL": [
        "C8A", "C8B", "C8G", "C9", "C3", "CFB", "CFI", "PON1", "SAA4"
    ],
    "M6_Myeloid_Mast": ["CLEC10A", "C1QA", "C1R", "TPSAB1"],
    "Hormone_Receptors": ["ESR1", "ESR2", "PGR", "PGRMC1", "AR", "RXFP1", "NR3C1"],
}

TISSUES = [
    "Skin_Not_Sun_Exposed_Suprapubic",
    "Skin_Sun_Exposed_Lower_leg",
    "Cells_Cultured_fibroblasts",
    "Artery_Tibial",
    "Nerve_Tibial",
    "Liver",
    "Whole_Blood",
]

def api_get(path, params, retries=3):
    url = f"{BASE}{path}?{urllib.parse.urlencode(params)}"
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "hEDS-OpenData-Audit/1.0"})
            with urllib.request.urlopen(req, timeout=25) as r:
                return json.loads(r.read().decode("utf-8"))
        except Exception as e:
            if attempt == retries - 1:
                raise
            time.sleep(0.6 * (attempt + 1))

def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0: return np.array([])
    order = np.argsort(p)
    ranks = np.empty_like(order)
    ranks[order] = np.arange(1, n + 1)
    q = np.minimum(1.0, p * n / ranks)
    qs = q[order]
    for i in range(n - 2, -1, -1):
        qs[i] = min(qs[i], qs[i + 1])
    q[order] = qs
    return q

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

def main():
    all_genes = []
    gene_to_grp = {}
    for grp, gl in GENE_GROUPS.items():
        for g in gl:
            if g not in gene_to_grp:
                all_genes.append(g)
                gene_to_grp[g] = grp

    # Step 1: Resolve exact GTEx v10 gencodeIds in batches
    print(f"Resolving GTEx v10 GENCODE IDs for {len(all_genes)} genes...")
    gencode_map = {}
    for i in range(0, len(all_genes), 15):
        batch = all_genes[i:i+15]
        # query one-by-one or comma-separated
        for g in batch:
            res = api_get("/reference/gene", {"geneId": g, "gencodeVersion": "v39", "genomeBuild": "GRCh38/hg38"})
            hits = [r for r in res.get("data", []) if r.get("geneSymbol", "").upper() == g.upper()]
            if hits:
                gencode_map[g] = hits[0]["gencodeId"]
            time.sleep(0.05)
    print(f"Resolved {len(gencode_map)}/{len(all_genes)} genes in GTEx v10")
    missing = [g for g in all_genes if g not in gencode_map]
    if missing:
        print("Missing:", missing)

    # Step 2: Query individual-donor sex-stratified expression per gene (all 7 tissues in 1 request per gene!)
    rows = []
    for idx, (g, gid) in enumerate(gencode_map.items()):
        # GTEx v2 allows multiple tissueSiteDetailId params!
        qs = [("gencodeId", gid), ("attributeSubset", "sex"), ("datasetId", "gtex_v10")]
        for t in TISSUES:
            qs.append(("tissueSiteDetailId", t))
        url = f"{BASE}/expression/geneExpression?{urllib.parse.urlencode(qs)}"
        data = None
        for att in range(3):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "hEDS-OpenData-Audit/1.0"})
                with urllib.request.urlopen(req, timeout=30) as r:
                    data = json.loads(r.read().decode("utf-8")).get("data", [])
                break
            except Exception as e:
                time.sleep(0.7 * (att + 1))
        if not data:
            continue

        by_t = {}
        for rec in data:
            t = rec.get("tissueSiteDetailId")
            sg = rec.get("subsetGroup")
            vals = rec.get("data", [])
            if t and sg in ("female", "male") and vals:
                by_t.setdefault(t, {})[sg] = np.asarray(vals, dtype=np.float64)

        for t, d in by_t.items():
            if "female" not in d or "male" not in d:
                continue
            fv_raw, mv_raw = d["female"], d["male"]
            # Skip unexpressed genes (median < 0.05 TPM in both sexes)
            med_f, med_m = float(np.median(fv_raw)), float(np.median(mv_raw))
            fv, mv = np.log2(fv_raw + 1.0), np.log2(mv_raw + 1.0)
            mean_f, mean_m = float(np.mean(fv)), float(np.mean(mv))
            log2fc = mean_f - mean_m
            g_eff = hedges_g(fv, mv)
            _, p_mwu = stats.mannwhitneyu(fv, mv, alternative="two-sided")
            _, p_t = stats.ttest_ind(fv, mv, equal_var=False)
            rows.append({
                "gene": g,
                "group": gene_to_grp[g],
                "gencode_id": gid,
                "tissue": t,
                "n_female": int(len(fv)),
                "n_male": int(len(mv)),
                "median_tpm_F": round(med_f, 3),
                "median_tpm_M": round(med_m, 3),
                "mean_log2_F": round(mean_f, 4),
                "mean_log2_M": round(mean_m, 4),
                "log2fc_F_vs_M": round(log2fc, 4),
                "hedges_g_F_vs_M": round(g_eff, 4),
                "p_mwu": float(p_mwu),
                "p_welch": float(p_t) if not np.isnan(p_t) else 1.0,
                "expressed": bool(max(med_f, med_m) >= 0.1),
            })
        if (idx + 1) % 10 == 0:
            print(f"  Fetched {idx+1}/{len(gencode_map)} genes...")
        time.sleep(0.12)

    df = pd.DataFrame(rows)
    # Apply global BH-FDR on expressed (gene, tissue) tests
    expr_mask = df["expressed"].values
    df["fdr_global"] = 1.0
    df.loc[expr_mask, "fdr_global"] = bh_fdr(df.loc[expr_mask, "p_mwu"].values)
    # Within-tissue BH-FDR
    df["fdr_tissue"] = 1.0
    for t in TISSUES:
        m = expr_mask & (df["tissue"] == t)
        if m.sum() > 0:
            df.loc[m, "fdr_tissue"] = bh_fdr(df.loc[m, "p_mwu"].values)

    sig = df[(df["expressed"]) & (df["fdr_global"] < 0.05)].sort_values("p_mwu")
    print(f"\n=== GTEx v10 SEX-BIASED EXPRESSION AUDIT: {len(df[expr_mask])} expressed tests -> {len(sig)} GLOBAL BH-FDR < 0.05 HITS! ===")
    for _, r in sig.head(40).iterrows():
        arrow = "F > M ↑" if r["hedges_g_F_vs_M"] > 0 else "F < M ↓"
        print(f"  {r['gene']:10s} ({r['group']:17s}) | {r['tissue']:31s} (F={r['n_female']},M={r['n_male']}) | "
              f"medTPM F={r['median_tpm_F']:7.2f} M={r['median_tpm_M']:7.2f} | g={r['hedges_g_F_vs_M']:+.3f} ({arrow}) | "
              f"p={r['p_mwu']:.2e} FDR={r['fdr_global']:.2e}")

    # Summary by Tissue x Group (systematic female vs male directional shift!)
    print("\n=== TISSUE x MODULE DIRECTIONAL SEX BIAS SUMMARY ===")
    tissue_mod_summary = {}
    for t in TISSUES:
        tissue_mod_summary[t] = {}
        sub_t = df[(df["tissue"] == t) & (df["expressed"])]
        for grp in GENE_GROUPS:
            sub = sub_t[sub_t["group"] == grp]
            if len(sub) == 0: continue
            n_f_dn = int((sub["hedges_g_F_vs_M"] < 0).sum())
            n_f_up = int((sub["hedges_g_F_vs_M"] > 0).sum())
            n_sig_dn = int(((sub["hedges_g_F_vs_M"] < 0) & (sub["fdr_global"] < 0.05)).sum())
            n_sig_up = int(((sub["hedges_g_F_vs_M"] > 0) & (sub["fdr_global"] < 0.05)).sum())
            mean_g = float(sub["hedges_g_F_vs_M"].mean())
            tissue_mod_summary[t][grp] = {
                "n_expressed": len(sub), "mean_g_F_vs_M": round(mean_g, 3),
                "n_F_lower": n_f_dn, "n_F_higher": n_f_up,
                "n_sig_F_lower": n_sig_dn, "n_sig_F_higher": n_sig_up,
            }
            if n_sig_dn + n_sig_up > 0 or abs(mean_g) >= 0.12:
                print(f"  {t:31s} | {grp:18s} | mean_g={mean_g:+.3f} | F<M: {n_f_dn}/{len(sub)} (sig {n_sig_dn}) | F>M: {n_f_up}/{len(sub)} (sig {n_sig_up})")

    out = {
        "n_genes_queried": len(gencode_map),
        "tissues": TISSUES,
        "n_expressed_tests": int(expr_mask.sum()),
        "n_global_fdr_lt_05": int(len(sig)),
        "tissue_module_summary": tissue_mod_summary,
        "significant_hits": sig.to_dict(orient="records"),
        "all_results": df.to_dict(orient="records"),
    }
    p = os.path.join(OUT_DIR, "phase4_gtex_sex_expression.json")
    with open(p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved -> {p}")

if __name__ == "__main__":
    main()
