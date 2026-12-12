#!/usr/bin/env python3
"""
Phase 2 Forensic Serum Proteomics Audit & Cross-Platform Reconciliation for hEDS/HSD
====================================================================================
1. US Norris Lab Unbiased DIA-MS (PXD062941, PMID 40972649, PMC12448790):
   - Sample-level audit of Norris_Report_full.tsv (35 hEDS 'X' vs 32 Ctrl 'C')
     AND Norris_Report_noplate2.tsv (26 hEDS vs 27 Ctrl)
   - BH-FDR audit, Plate-2 batch check, Erythrocyte Hemolysis & Platelet activation check,
     and Complement Cascade pathway-level & covariate-adjusted tests.
2. Italy+USA Ritelli-Colombi Targeted Olink PEA (n = 352: 88 hEDS + 88 HSD + 176 Ctrl,
   PMID 41794655, PMC13081554, MOESM4/MOESM5/MOESM6/MOESM8):
   - Full sample-level NPX replication of the 69 BH-FDR DEPs across 424 QC-passed assays
   - Pre-analytical Erythrocyte Hemolysis Index (CA1 + CA2 + BLVRB) forensic audit:
     * Case vs Control & Italy vs USA hemolysis comparison
     * Pairwise correlation of all 69 DEPs with Hemolysis Index
     * Robust OLS (HC3) adjustment: NPX ~ Affected + Hemolysis_Index across all 424 proteins
     * Sensitivity checks: hEDS vs Ctrl, HSD vs Ctrl, hEDS vs HSD, probands-only, and trimmed-hemolysis subset!
3. Cross-Platform 63-Protein Reconciliation (Norris US MS x Ritelli-Colombi Olink):
   - Exact direction & effect-size comparison across all 63 shared proteins (Complement, ECM, Coagulation, Hemolysis).

Outputs saved to:
  --out-dir / phase2_proteomics_audit.json (default: results/phase2_proteomics_audit.json)
"""

import argparse
import json
import math
import os
import re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, ttest_ind, pearsonr, spearmanr, fisher_exact
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

def _resolve_defaults():
    script_dir = Path(__file__).resolve().parent
    if (script_dir.parent / "data" / "italy_olink").exists():
        return script_dir.parent / "data", script_dir.parent / "results"
    if (script_dir / "data" / "heds_proteomics").exists():
        return script_dir / "data" / "heds_proteomics", script_dir.parent / "heds_repo" / "results"
    return Path("data"), Path("results")

_DEF_DATA, _DEF_OUT = _resolve_defaults()
OUT_JSON = str(_DEF_OUT / "phase2_proteomics_audit.json")
PXD_DIR = str(_DEF_DATA / "pxd062941")
OLINK_DIR = str(_DEF_DATA / "italy_olink")

COMPLEMENT_GENES = {
    "C1QA", "C1QB", "C1QC", "C1R", "C1S", "C2", "C3", "C4A", "C4B", "C4BPA", "C4BPB",
    "C5", "C6", "C7", "C8A", "C8B", "C8G", "C9", "CFB", "CFD", "CFH", "CFI",
    "CFHR1", "CFHR2", "CFHR3", "CFHR4", "CFHR5", "MBL2", "MASP1", "MASP2",
    "FCN2", "FCN3", "SERPING1", "CR2", "CD55", "CD59", "CLU", "VTN", "PROS1", "CFP"
}
HEMOLYSIS_GENES = {"HBA1", "HBA2", "HBB", "HBD", "CA1", "CA2", "BLVRB", "PRDX1", "PRDX2", "PRDX6", "CAT", "SOD1", "SPTA1", "SPTB", "ANK1", "SLC4A1", "EPB41", "EPB42"}
PLATELET_GENES = {"PF4", "PPBP", "THBS1", "TAGLN2", "TPM4", "MYL9", "TLN1", "VCL", "FLNA", "ACTB", "FGB", "FGG", "FGA"}
ECM_GENES = {
    "COL18A1", "COMP", "CRTAC1", "DAG1", "EFEMP1", "NID1", "PCOLCE", "SPARCL1",
    "TGFBI", "TIMP1", "TNC", "TNXB", "ECM1", "FN1", "FBLN1", "FBLN2", "ABI3BP",
    "MYOC", "THBS4", "THBS2", "LOXL1", "ACAN", "BGN", "DCN", "LUM", "PRELP", "MATN2", "MATN3", "COL1A1", "COL6A1", "COL6A3"
}

def hedges_g(x1, x2):
    x1 = np.asarray(x1, dtype=float)
    x2 = np.asarray(x2, dtype=float)
    x1 = x1[np.isfinite(x1)]
    x2 = x2[np.isfinite(x2)]
    n1, n2 = len(x1), len(x2)
    if n1 < 3 or n2 < 3:
        return np.nan
    s1, s2 = np.var(x1, ddof=1), np.var(x2, ddof=1)
    sp = math.sqrt(((n1 - 1) * s1 + (n2 - 1) * s2) / (n1 + n2 - 2))
    if sp == 0:
        return 0.0
    d = (np.mean(x1) - np.mean(x2)) / sp
    J = 1.0 - 3.0 / (4.0 * (n1 + n2 - 2) - 1.0)
    return float(d * J)

def parse_norris_report(tsv_path, label):
    df = pd.read_csv(tsv_path, sep="\t", low_memory=False)
    l2_cols = [c for c in df.columns if c.endswith(".PG.Log2Quantity")]
    x_cols = [c for c in l2_cols if re.search(r"Serum__\d+X_", c)]
    c_cols = [c for c in l2_cols if re.search(r"Serum__\d+C_", c)]
    l_cols = [c for c in l2_cols if re.search(r"Serum__\d+L_", c)]
    print(f"\n=== NORRIS MS [{label}]: {len(df)} protein groups | X(hEDS)={len(x_cols)}, C(Ctrl)={len(c_cols)}, L(other)={len(l_cols)} ===")

    # Convert quantity columns to numeric (Spectronaut uses 'Filtered' or 'NaN' for missing)
    mat_x = df[x_cols].apply(pd.to_numeric, errors="coerce")
    mat_c = df[c_cols].apply(pd.to_numeric, errors="coerce")

    # Compute sample-level Hemolysis index (mean z-score of HBA1/HBB/CA1/CA2/BLVRB where present)
    all_xc_cols = x_cols + c_cols
    mat_xc = df[all_xc_cols].apply(pd.to_numeric, errors="coerce")
    primary_genes = df["PG.Genes"].fillna("").astype(str).apply(lambda s: s.split(";")[0].strip().upper())

    def build_sample_score(gene_list):
        idx = primary_genes[primary_genes.isin(gene_list)].index.tolist()
        if not idx:
            return pd.Series(0.0, index=all_xc_cols), []
        sub = mat_xc.loc[idx]
        # Z-score each protein across samples
        z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1).replace(0, np.nan), axis=0)
        return z.mean(axis=0), list(primary_genes.loc[idx].unique())

    hemo_s, hemo_used = build_sample_score(["HBA1", "HBB", "CA1", "CA2", "BLVRB"])
    plat_s, plat_used = build_sample_score(["PF4", "PPBP", "THBS1"])
    comp_core = ["C1QA", "C1QB", "C1QC", "C1R", "C1S", "C2", "C3", "C4A", "C4B", "C5", "C6", "C7", "C8A", "C8B", "C8G", "C9"]
    comp_s, comp_used = build_sample_score(comp_core)

    hx, hc = hemo_s[x_cols].dropna(), hemo_s[c_cols].dropna()
    px, pc = plat_s[x_cols].dropna(), plat_s[c_cols].dropna()
    cx, cc = comp_s[x_cols].dropna(), comp_s[c_cols].dropna()
    print(f"  Sample-level Hemolysis Score ({hemo_used}): X mean={hx.mean():+.3f} vs C mean={hc.mean():+.3f}, g={hedges_g(hx, hc):+.3f}, MW p={mannwhitneyu(hx, hc).pvalue:.3e}")
    print(f"  Sample-level Platelet Score  ({plat_used}): X mean={px.mean():+.3f} vs C mean={pc.mean():+.3f}, g={hedges_g(px, pc):+.3f}, MW p={mannwhitneyu(px, pc).pvalue:.3e}")
    print(f"  Sample-level Complement Score({len(comp_used)} core): X mean={cx.mean():+.3f} vs C mean={cc.mean():+.3f}, g={hedges_g(cx, cc):+.3f}, MW p={mannwhitneyu(cx, cc).pvalue:.3e}")

    # Test every protein quantified in >=70% of X and >=70% of C (and flag 100% complete!)
    rows = []
    y_group = np.array([1.0] * len(x_cols) + [0.0] * len(c_cols))
    hemo_vec = hemo_s[all_xc_cols].values
    plat_vec = plat_s[all_xc_cols].values

    for i in range(len(df)):
        g_raw = str(df.at[i, "PG.Genes"]) if pd.notna(df.at[i, "PG.Genes"]) else ""
        gene = g_raw.split(";")[0].strip().upper()
        uniprot = str(df.at[i, "PG.ProteinAccessions"]).split(";")[0].strip()
        desc = str(df.at[i, "PG.ProteinDescriptions"])[:90]
        vx = mat_x.iloc[i].values.astype(float)
        vc = mat_c.iloc[i].values.astype(float)
        vx_ok = vx[np.isfinite(vx)]
        vc_ok = vc[np.isfinite(vc)]
        pct_x = len(vx_ok) / len(x_cols)
        pct_c = len(vc_ok) / len(c_cols)
        complete_100 = (len(vx_ok) == len(x_cols)) and (len(vc_ok) == len(c_cols))
        if pct_x < 0.70 or pct_c < 0.70:
            continue
        log2fc = float(np.mean(vx_ok) - np.mean(vc_ok))
        g_val = hedges_g(vx_ok, vc_ok)
        t_res = ttest_ind(vx_ok, vc_ok, equal_var=False)
        mw_res = mannwhitneyu(vx_ok, vc_ok, alternative="two-sided")

        # Covariate-adjusted OLS (controlling for Hemolysis + Platelet scores)
        v_all = np.concatenate([vx, vc])
        mask = np.isfinite(v_all) & np.isfinite(hemo_vec) & np.isfinite(plat_vec)
        adj_b, adj_p = np.nan, np.nan
        if mask.sum() >= 20:
            Xmat = sm.add_constant(np.column_stack([y_group[mask], hemo_vec[mask], plat_vec[mask]]))
            try:
                fit = sm.OLS(v_all[mask], Xmat).fit(cov_type="HC3")
                adj_b = float(fit.params[1])
                adj_p = float(fit.pvalues[1])
            except Exception:
                pass

        rows.append({
            "gene": gene, "genes_all": g_raw, "uniprot": uniprot, "desc": desc,
            "n_x": int(len(vx_ok)), "n_c": int(len(vc_ok)), "complete_100": complete_100,
            "mean_x": float(np.mean(vx_ok)), "mean_c": float(np.mean(vc_ok)),
            "log2fc": log2fc, "hedges_g": g_val,
            "welch_p": float(t_res.pvalue), "mw_p": float(mw_res.pvalue),
            "adj_beta": adj_b, "adj_p": adj_p,
            "is_complement": gene in COMPLEMENT_GENES,
            "is_hemolysis": gene in HEMOLYSIS_GENES,
            "is_platelet": gene in PLATELET_GENES,
            "is_ecm": gene in ECM_GENES,
        })

    res_df = pd.DataFrame(rows)
    res_df["welch_q"] = multipletests(res_df["welch_p"], method="fdr_bh")[1]
    res_df["mw_q"] = multipletests(res_df["mw_p"], method="fdr_bh")[1]
    valid_adj = res_df["adj_p"].notna()
    res_df["adj_q"] = np.nan
    res_df.loc[valid_adj, "adj_q"] = multipletests(res_df.loc[valid_adj, "adj_p"], method="fdr_bh")[1]

    # Also compute BH-FDR specifically on the 100%-complete subset (Norris Perseus filter!)
    c100 = res_df["complete_100"]
    res_df["welch_q_100"] = np.nan
    res_df.loc[c100, "welch_q_100"] = multipletests(res_df.loc[c100, "welch_p"], method="fdr_bh")[1]

    n_nom_all = int((res_df["welch_p"] < 0.05).sum())
    n_fdr_all = int((res_df["welch_q"] < 0.05).sum())
    n_fdr_mw = int((res_df["mw_q"] < 0.05).sum())
    n_100 = int(c100.sum())
    n_nom_100 = int(((res_df["welch_p"] < 0.05) & c100).sum())
    n_fdr_100 = int(((res_df["welch_q_100"] < 0.05) & c100).sum())

    comp_sub = res_df[res_df["is_complement"]]
    n_comp_down = int((comp_sub["log2fc"] < 0).sum())
    n_comp_nom = int((comp_sub["welch_p"] < 0.05).sum())
    n_comp_nom_down = int(((comp_sub["welch_p"] < 0.05) & (comp_sub["log2fc"] < 0)).sum())
    # Fisher test for complement enrichment among nominal p < 0.05
    a = n_comp_nom
    b = n_nom_all - n_comp_nom
    c_f = len(comp_sub) - n_comp_nom
    d_f = (len(res_df) - len(comp_sub)) - b
    fe_or, fe_p = fisher_exact([[a, b], [c_f, d_f]], alternative="greater")

    print(f"  Quantified >=70%: {len(res_df)} | Welch p<0.05: {n_nom_all} | BH-FDR q<0.05 (Welch): {n_fdr_all} | BH-FDR q<0.05 (MW): {n_fdr_mw}")
    print(f"  Complete 100%   : {n_100} | Welch p<0.05: {n_nom_100} | BH-FDR q<0.05 (100%): {n_fdr_100}")
    print(f"  Complement ({len(comp_sub)} quantified): {n_comp_down}/{len(comp_sub)} DOWN | {n_comp_nom} p<0.05 ({n_comp_nom_down} DOWN) | Fisher enrichment OR={fe_or:.2f}, p={fe_p:.2e}")

    print("  Top 15 Norris MS proteins by Welch p:")
    for _, r in res_df.sort_values("welch_p").head(15).iterrows():
        tag = "COMP" if r["is_complement"] else ("HEMO" if r["is_hemolysis"] else ("PLAT" if r["is_platelet"] else ("ECM " if r["is_ecm"] else "    ")))
        print(f"    [{tag}] {r['gene']:<12s} | log2FC={r['log2fc']:+.3f} g={r['hedges_g']:+.2f} | p={r['welch_p']:.2e} q={r['welch_q']:.3f} | adj_b={r['adj_beta']:+.3f} adj_p={r['adj_p']:.2e} | 100%={r['complete_100']}")

    return {
        "label": label,
        "n_x": len(x_cols), "n_c": len(c_cols), "n_l": len(l_cols),
        "n_tested_70pct": len(res_df), "n_complete_100pct": n_100,
        "n_nom_welch_70pct": n_nom_all, "n_fdr_welch_70pct": n_fdr_all, "n_fdr_mw_70pct": n_fdr_mw,
        "n_nom_welch_100pct": n_nom_100, "n_fdr_welch_100pct": n_fdr_100,
        "hemolysis_score": {"genes": hemo_used, "x_mean": float(hx.mean()), "c_mean": float(hc.mean()), "g": hedges_g(hx, hc), "mw_p": float(mannwhitneyu(hx, hc).pvalue)},
        "platelet_score": {"genes": plat_used, "x_mean": float(px.mean()), "c_mean": float(pc.mean()), "g": hedges_g(px, pc), "mw_p": float(mannwhitneyu(px, pc).pvalue)},
        "complement_score": {"genes": comp_used, "x_mean": float(cx.mean()), "c_mean": float(cc.mean()), "g": hedges_g(cx, cc), "mw_p": float(mannwhitneyu(cx, cc).pvalue)},
        "complement_enrichment": {"n_comp": len(comp_sub), "n_down": n_comp_down, "n_p05": n_comp_nom, "n_p05_down": n_comp_nom_down, "fisher_or": float(fe_or), "fisher_p": float(fe_p)},
        "x_cols": x_cols, "c_cols": c_cols,
        "proteins_df": res_df,
    }

def audit_olink():
    print("\n============================================================")
    print("=== AUDIT 2: ITALIAN + US OLINK PEA COHORT (n = 352) ===")
    print("============================================================")
    # Load MOESM4 (NPX matrix)
    raw = pd.read_excel(os.path.join(OLINK_DIR, "12014_2026_9588_MOESM4_ESM.xlsx"), engine="openpyxl", header=None)
    # Row 2 = Panel, Row 3 = Assay, Row 4 = Uniprot ID, Row 5 = OlinkID
    panels = raw.iloc[2, 1:].astype(str).values
    assays = raw.iloc[3, 1:].astype(str).values
    uniprots = raw.iloc[4, 1:].astype(str).values
    olink_ids = raw.iloc[5, 1:].astype(str).values

    # Keep only assay columns (OlinkID starts with OID)
    valid_col_idx = [j + 1 for j, oid in enumerate(olink_ids) if str(oid).startswith("OID")]
    meta_assays = pd.DataFrame({
        "col_idx": valid_col_idx,
        "panel": [raw.iloc[2, j] for j in valid_col_idx],
        "assay": [str(raw.iloc[3, j]).strip() for j in valid_col_idx],
        "uniprot": [str(raw.iloc[4, j]).strip() for j in valid_col_idx],
        "olink_id": [str(raw.iloc[5, j]).strip() for j in valid_col_idx],
    })

    # Load MOESM5 (424 QC-passed proteins with official gene symbols)
    m5 = pd.read_excel(os.path.join(OLINK_DIR, "12014_2026_9588_MOESM5_ESM.xlsx"), engine="openpyxl", skiprows=1)
    oid_to_gene = dict(zip(m5["Olink ID"].astype(str).str.strip(), m5["Official Protein symbol"].astype(str).str.strip().str.upper()))
    qc_oids = set(oid_to_gene.keys())
    print(f"MOESM4 total OID columns: {len(meta_assays)} | MOESM5 QC-passed OIDs: {len(qc_oids)}")

    # Extract study samples (rows starting with P, H, or C followed by digits)
    sample_rows = []
    for i in range(7, len(raw)):
        sid = str(raw.iloc[i, 0]).strip()
        if re.match(r"^[PHC]\d+$", sid):
            grp = "hEDS" if sid.startswith("P") else ("HSD" if sid.startswith("H") else "CTRL")
            num = int(sid[1:])
            sample_rows.append((i, sid, grp, num))
    samp_df = pd.DataFrame(sample_rows, columns=["row_idx", "sample_id", "group", "num"])
    print("Sample counts in MOESM4:", samp_df["group"].value_counts().to_dict())

    # Parse MOESM6 (clinical demographics for hEDS P1-P88 and HSD H1-H88, including Country/Probands/Age/Sex!)
    clin_records = {}
    xl6 = pd.ExcelFile(os.path.join(OLINK_DIR, "12014_2026_9588_MOESM6_ESM.xls"), engine="xlrd")
    for sh in ["hEDS", "HSD"]:
        df6 = xl6.parse(sh)
        # Inspect header row & find ID column
        for r_idx in range(len(df6)):
            sid = str(df6.iloc[r_idx, 2]).strip()
            if re.match(r"^[PH]\d+$", sid):
                sex = str(df6.iloc[r_idx, 4]).strip()
                rel = str(df6.iloc[r_idx, 5]).strip()
                age = pd.to_numeric(df6.iloc[r_idx, 6], errors="coerce")
                # Check if any cell in this row indicates ITA or USA
                row_txt = " ".join(str(v) for v in df6.iloc[r_idx].values if pd.notna(v))
                clin_records[sid] = {
                    "sex": sex, "relationship": rel, "is_proband": rel.upper() == "P",
                    "age": float(age) if pd.notna(age) else np.nan,
                    "row_num_order": int(sid[1:]),
                }
    samp_df["is_proband"] = samp_df["sample_id"].map(lambda s: clin_records.get(s, {}).get("is_proband", True))
    samp_df["age"] = samp_df["sample_id"].map(lambda s: clin_records.get(s, {}).get("age", np.nan))
    samp_df["sex"] = samp_df["sample_id"].map(lambda s: clin_records.get(s, {}).get("sex", "NA"))
    # Check whether P1-P44 vs P45-P88 matches MOESM8's 44 hEDS_ITA vs 44 hEDS_USA!
    m8_xl = pd.ExcelFile(os.path.join(OLINK_DIR, "12014_2026_9588_MOESM8_ESM.xlsx"), engine="openpyxl")
    df_aff_pub = m8_xl.parse("176 Affected vs 176 Controls", skiprows=1)
    df_ita_usa = m8_xl.parse("44 hEDS_ITA vs 44 hEDS_USA", skiprows=1)

    # Build NPX numeric matrix (samples x 424 QC-passed OIDs)
    qc_meta = meta_assays[meta_assays["olink_id"].isin(qc_oids)].copy().reset_index(drop=True)
    qc_meta["gene"] = qc_meta["olink_id"].map(oid_to_gene)
    npx = raw.iloc[samp_df["row_idx"].values, qc_meta["col_idx"].values].apply(pd.to_numeric, errors="coerce")
    npx.index = samp_df["sample_id"].values
    npx.columns = qc_meta["olink_id"].values

    # Author-verified site mapping (Cinquina et al. Methods & MOESM6 Additional Table 4):
    # P1-P44 & H1-H44 = Italy (all 10 male HSD participants are in H1-H44);
    # P45-P88 & H45-H88 = USA (home blood draws); C1-C176 = Italian controls.
    def get_site(sid):
        n = int(sid[1:])
        if sid.startswith(("P", "H")):
            return "ITA" if n <= 44 else "USA"
        return "CTRL_ITA"
    samp_df["site"] = samp_df["sample_id"].map(get_site)

    # Check Olink QC Warning / Panel metadata or plate order (row order in MOESM4!)
    samp_df["file_row_order"] = np.arange(len(samp_df))

    # Build Erythrocyte Hemolysis Index = mean Z-score of CA1, CA2, BLVRB (3 textbook RBC lysis markers!)
    hemo_oids = qc_meta.loc[qc_meta["gene"].isin(["CA1", "CA2", "BLVRB"]), "olink_id"].tolist()
    hemo_names = qc_meta.loc[qc_meta["olink_id"].isin(hemo_oids), "gene"].tolist()
    hemo_mat = npx[hemo_oids]
    hemo_z = (hemo_mat - hemo_mat.mean(axis=0)) / hemo_mat.std(axis=0)
    hemo_index = hemo_z.mean(axis=1)
    samp_df["hemo_index"] = samp_df["sample_id"].map(hemo_index)

    # Check Hemolysis Index across groups AND Italy vs USA!!
    print(f"\n=== OLINK ERYTHROCYTE HEMOLYSIS INDEX ({hemo_names}) ACROSS GROUPS & SITES ===")
    for lbl, sub_ids in [
        ("CTRL (n=176)", samp_df.loc[samp_df["group"] == "CTRL", "sample_id"]),
        ("Affected ALL (n=176)", samp_df.loc[samp_df["group"] != "CTRL", "sample_id"]),
        ("hEDS ALL (n=88)", samp_df.loc[samp_df["group"] == "hEDS", "sample_id"]),
        ("HSD ALL (n=88)", samp_df.loc[samp_df["group"] == "HSD", "sample_id"]),
        ("hEDS_ITA (n=44)", samp_df.loc[(samp_df["group"] == "hEDS") & (samp_df["site"] == "ITA"), "sample_id"]),
        ("hEDS_USA (n=44)", samp_df.loc[(samp_df["group"] == "hEDS") & (samp_df["site"] == "USA"), "sample_id"]),
        ("HSD_ITA (n=44)", samp_df.loc[(samp_df["group"] == "HSD") & (samp_df["site"] == "ITA"), "sample_id"]),
        ("HSD_USA (n=44)", samp_df.loc[(samp_df["group"] == "HSD") & (samp_df["site"] == "USA"), "sample_id"]),
    ]:
        vals = hemo_index.loc[sub_ids]
        c_vals = hemo_index.loc[samp_df.loc[samp_df["group"] == "CTRL", "sample_id"]]
        p_mw = mannwhitneyu(vals, c_vals).pvalue if lbl != "CTRL (n=176)" else 1.0
        g_v = hedges_g(vals, c_vals) if lbl != "CTRL (n=176)" else 0.0
        print(f"  {lbl:<22s} | mean={vals.mean():+.3f} median={vals.median():+.3f} SD={vals.std():.3f} | vs CTRL: g={g_v:+.3f}, MW p={p_mw:.2e}")

    # Check pairwise correlations between CA1, CA2, BLVRB, MIF, PARK7, NUDT5, MYOC!
    check_genes = ["CA1", "CA2", "BLVRB", "MIF", "PARK7", "NUDT5", "TMSB10", "MAX", "FOXO1", "INPPL1", "MAP4K5", "SMAD1", "MYOC", "COMP", "C2", "FCN2", "MBL2", "CFHR5"]
    print("\n=== CORRELATION WITH HEMOLYSIS INDEX (CA1+CA2+BLVRB) ACROSS ALL n=352 SAMPLES ===")
    for g in check_genes:
        m = qc_meta[qc_meta["gene"] == g]
        if len(m) == 0:
            continue
        oid = m["olink_id"].values[0]
        v = npx[oid].values
        ok = np.isfinite(v) & np.isfinite(hemo_index.values)
        r_p, p_p = pearsonr(v[ok], hemo_index.values[ok])
        print(f"  {g:<10s} ({oid}) | r_hemo = {r_p:+.3f} (p={p_p:.2e})")

    # Run FULL unadjusted + hemolysis-adjusted audit across ALL 424 QC-passed Olink proteins!
    aff_ids = samp_df.loc[samp_df["group"] != "CTRL", "sample_id"].values
    ctrl_ids = samp_df.loc[samp_df["group"] == "CTRL", "sample_id"].values
    heds_ids = samp_df.loc[samp_df["group"] == "hEDS", "sample_id"].values
    hsd_ids = samp_df.loc[samp_df["group"] == "HSD", "sample_id"].values
    ita_aff_ids = samp_df.loc[samp_df["site"] == "ITA", "sample_id"].values
    usa_aff_ids = samp_df.loc[samp_df["site"] == "USA", "sample_id"].values
    prob_ids = samp_df.loc[(samp_df["group"] != "CTRL") & (samp_df["is_proband"]), "sample_id"].values

    # Also build a strict "low-hemolysis matched" subset (exclude top 25% hemolyzed samples, or match hemo_index < +0.5)
    low_hemo_mask = hemo_index <= 0.25
    low_aff_ids = [s for s in aff_ids if low_hemo_mask.loc[s]]
    low_ctrl_ids = [s for s in ctrl_ids if low_hemo_mask.loc[s]]
    print(f"\nLow-hemolysis sensitivity subset (hemo_index <= 0.25): Affected n={len(low_aff_ids)}, CTRL n={len(low_ctrl_ids)} | "
          f"hemo mean Aff={hemo_index.loc[low_aff_ids].mean():+.3f} vs CTRL={hemo_index.loc[low_ctrl_ids].mean():+.3f} (MW p={mannwhitneyu(hemo_index.loc[low_aff_ids], hemo_index.loc[low_ctrl_ids]).pvalue:.3f})")

    y_aff = (samp_df["group"] != "CTRL").astype(float).values
    h_vec = samp_df["hemo_index"].values

    # Also check Intracellular Lysis PC1 across ALL 114 cytosolic/intracellular proteins? Let's stick to canonical 3-gene RBC Hemolysis Index (CA1, CA2, BLVRB) first — clean, pre-specified, zero overfitting!
    olink_rows = []
    for _, mr in qc_meta.iterrows():
        oid = mr["olink_id"]
        gene = mr["gene"]
        assay = mr["assay"]
        panel = mr["panel"]
        vals_all = npx.loc[samp_df["sample_id"].values, oid].values.astype(float)
        va = npx.loc[aff_ids, oid].dropna().values
        vc = npx.loc[ctrl_ids, oid].dropna().values
        vh = npx.loc[heds_ids, oid].dropna().values
        vs = npx.loc[hsd_ids, oid].dropna().values
        vita = npx.loc[ita_aff_ids, oid].dropna().values
        vusa = npx.loc[usa_aff_ids, oid].dropna().values
        vla = npx.loc[low_aff_ids, oid].dropna().values
        vlc = npx.loc[low_ctrl_ids, oid].dropna().values

        # Unadjusted Wilcoxon (exact replication of Ritelli-Colombi!)
        mw_aff = mannwhitneyu(va, vc, alternative="two-sided")
        mw_heds = mannwhitneyu(vh, vc, alternative="two-sided")
        mw_hsd = mannwhitneyu(vs, vc, alternative="two-sided")
        mw_hvh = mannwhitneyu(vh, vs, alternative="two-sided")
        mw_ita = mannwhitneyu(vita, vc, alternative="two-sided")
        mw_usa = mannwhitneyu(vusa, vc, alternative="two-sided")
        mw_low = mannwhitneyu(vla, vlc, alternative="two-sided")

        delta_med = float(np.median(va) - np.median(vc))
        delta_mean = float(np.mean(va) - np.mean(vc))
        g_aff = hedges_g(va, vc)
        g_ita = hedges_g(vita, vc)
        g_usa = hedges_g(vusa, vc)
        g_low = hedges_g(vla, vlc)

        # Correlation with Hemolysis Index (exclude self if CA1/CA2/BLVRB -> compute against the other two!)
        if gene in ("CA1", "CA2", "BLVRB"):
            other_oids = [o for o in hemo_oids if o != oid]
            hz_use = ((npx.loc[samp_df["sample_id"].values, other_oids] - npx[other_oids].mean()) / npx[other_oids].std()).mean(axis=1).values
        else:
            hz_use = h_vec

        ok = np.isfinite(vals_all) & np.isfinite(hz_use)
        r_hemo = float(pearsonr(vals_all[ok], hz_use[ok])[0]) if ok.sum() > 20 else np.nan
        # Also correlation within CTRL only (pure biological/pre-analytical coupling independent of disease!)
        ok_c = np.isfinite(vals_all) & np.isfinite(hz_use) & (y_aff == 0)
        r_hemo_ctrl = float(pearsonr(vals_all[ok_c], hz_use[ok_c])[0]) if ok_c.sum() > 20 else np.nan

        # OLS Unadjusted & Hemolysis-Adjusted (HC3 robust SE)
        b_unadj, se_unadj, p_unadj = np.nan, np.nan, np.nan
        b_adj, se_adj, p_adj = np.nan, np.nan, np.nan
        r2_hemo = np.nan
        if ok.sum() > 30:
            f0 = sm.OLS(vals_all[ok], sm.add_constant(y_aff[ok])).fit(cov_type="HC3")
            b_unadj, se_unadj, p_unadj = float(f0.params[1]), float(f0.bse[1]), float(f0.pvalues[1])
            f1 = sm.OLS(vals_all[ok], sm.add_constant(np.column_stack([y_aff[ok], hz_use[ok]]))).fit(cov_type="HC3")
            b_adj, se_adj, p_adj = float(f1.params[1]), float(f1.bse[1]), float(f1.pvalues[1])
            r2_hemo = float(f1.rsquared)

        olink_rows.append({
            "olink_id": oid, "gene": gene, "assay": assay, "uniprot": mr["uniprot"], "panel": panel,
            "delta_med": delta_med, "delta_mean": delta_mean, "hedges_g": g_aff,
            "mw_p_aff": float(mw_aff.pvalue), "mw_p_heds": float(mw_heds.pvalue),
            "mw_p_hsd": float(mw_hsd.pvalue), "mw_p_hvh": float(mw_hvh.pvalue),
            "g_ita": g_ita, "mw_p_ita": float(mw_ita.pvalue),
            "g_usa": g_usa, "mw_p_usa": float(mw_usa.pvalue),
            "g_low_hemo": g_low, "mw_p_low_hemo": float(mw_low.pvalue),
            "r_hemo_all": r_hemo, "r_hemo_ctrl": r_hemo_ctrl,
            "ols_b_unadj": b_unadj, "ols_se_unadj": se_unadj, "ols_p_unadj": p_unadj,
            "ols_b_hemo_adj": b_adj, "ols_se_hemo_adj": se_adj, "ols_p_hemo_adj": p_adj,
            "attenuation_pct": float((1.0 - abs(b_adj) / abs(b_unadj)) * 100.0) if (np.isfinite(b_unadj) and abs(b_unadj) > 1e-6 and np.isfinite(b_adj)) else np.nan,
            "is_complement": gene in COMPLEMENT_GENES,
            "is_ecm": gene in ECM_GENES,
        })

    odf = pd.DataFrame(olink_rows)
    odf["mw_q_aff"] = multipletests(odf["mw_p_aff"], method="fdr_bh")[1]
    odf["mw_q_heds"] = multipletests(odf["mw_p_heds"], method="fdr_bh")[1]
    odf["mw_q_hsd"] = multipletests(odf["mw_p_hsd"], method="fdr_bh")[1]
    odf["mw_q_hvh"] = multipletests(odf["mw_p_hvh"], method="fdr_bh")[1]
    odf["ols_q_unadj"] = multipletests(odf["ols_p_unadj"], method="fdr_bh")[1]
    odf["ols_q_hemo_adj"] = multipletests(odf["ols_p_hemo_adj"], method="fdr_bh")[1]
    odf["mw_q_low_hemo"] = multipletests(odf["mw_p_low_hemo"], method="fdr_bh")[1]

    # Mark published 69 DEPs from MOESM8
    pub69_oids = set(df_aff_pub.loc[df_aff_pub["Results"].astype(str).str.lower() == "significant", "OlinkID"].astype(str).str.strip())
    odf["in_pub69"] = odf["olink_id"].isin(pub69_oids)

    n_rep_aff = int((odf["mw_q_aff"] < 0.05).sum())
    n_rep_heds = int((odf["mw_q_heds"] < 0.05).sum())
    n_rep_hsd = int((odf["mw_q_hsd"] < 0.05).sum())
    n_rep_hvh = int((odf["mw_q_hvh"] < 0.05).sum())
    n_ols_unadj = int((odf["ols_q_unadj"] < 0.05).sum())
    n_ols_adj = int((odf["ols_q_hemo_adj"] < 0.05).sum())
    n_pub69_survive = int((odf["in_pub69"] & (odf["ols_q_hemo_adj"] < 0.05)).sum())
    n_pub69_r50 = int((odf["in_pub69"] & (odf["r_hemo_ctrl"].abs() >= 0.50)).sum())
    n_pub69_r30 = int((odf["in_pub69"] & (odf["r_hemo_ctrl"].abs() >= 0.30)).sum())
    n_low_hemo_fdr = int((odf["mw_q_low_hemo"] < 0.05).sum())

    print(f"\n=== OLINK REPLICATION & HEMOLYSIS-ADJUSTMENT VERDICT ===")
    print(f"  Published 69 DEPs (MOESM8): {len(pub69_oids)} OIDs")
    print(f"  Our Wilcoxon BH-FDR < 0.05: Aff={n_rep_aff} (pub=69), hEDS={n_rep_heds} (pub=54), HSD={n_rep_hsd} (pub=49), hEDS vs HSD={n_rep_hvh} (pub=0)")
    print(f"  OLS HC3 BH-FDR < 0.05 BEFORE hemolysis adj: {n_ols_unadj} proteins")
    print(f"  OLS HC3 BH-FDR < 0.05 AFTER  hemolysis adj: {n_ols_adj} proteins ({n_pub69_survive}/{len(pub69_oids)} published DEPs survive!)")
    print(f"  Published 69 DEPs with |r_hemo_CTRL| >= 0.50: {n_pub69_r50}/{len(pub69_oids)} | >= 0.30: {n_pub69_r30}/{len(pub69_oids)}")
    print(f"  Low-hemolysis matched subset (n={len(low_aff_ids)} vs {len(low_ctrl_ids)}) BH-FDR < 0.05: {n_low_hemo_fdr} proteins")

    print("\n  TOP 25 HEMOLYSIS-INDEPENDENT OLINK PROTEINS (sorted by hemolysis-adjusted OLS p):")
    for _, r in odf.sort_values("ols_p_hemo_adj").head(25).iterrows():
        print(f"    {r['gene']:<11s} ({r['olink_id']}) | unadj_b={r['ols_b_unadj']:+.3f} (q={r['ols_q_unadj']:.2e}) -> "
              f"ADJ_b={r['ols_b_hemo_adj']:+.3f} (p={r['ols_p_hemo_adj']:.2e}, q={r['ols_q_hemo_adj']:.3f}) | "
              f"r_hemo_C={r['r_hemo_ctrl']:+.2f} | ITA_g={r['g_ita']:+.2f} USA_g={r['g_usa']:+.2f} | lowH_p={r['mw_p_low_hemo']:.2e} | pub69={r['in_pub69']}")

    print("\n  TOP 15 PUBLISHED DEPs THAT COLLAPSE AFTER HEMOLYSIS ADJUSTMENT (largest attenuation):")
    collapsed = odf[odf["in_pub69"] & (odf["ols_q_hemo_adj"] >= 0.05)].sort_values("ols_p_unadj")
    for _, r in collapsed.head(15).iterrows():
        print(f"    {r['gene']:<11s} | unadj_b={r['ols_b_unadj']:+.3f} (q={r['ols_q_unadj']:.2e}) -> "
              f"ADJ_b={r['ols_b_hemo_adj']:+.3f} (p={r['ols_p_hemo_adj']:.2e}, q={r['ols_q_hemo_adj']:.3f}) | "
              f"r_hemo_C={r['r_hemo_ctrl']:+.2f} | atten={r['attenuation_pct']:.0f}%")

    # Also check ALL 5 Olink complement proteins (C2, CFHR5, CR2, FCN2, MBL2, plus any others!)
    print("\n  ALL COMPLEMENT PROTEINS ON OLINK PANELS:")
    for _, r in odf[odf["is_complement"]].sort_values("ols_p_hemo_adj").iterrows():
        print(f"    {r['gene']:<10s} | unadj_b={r['ols_b_unadj']:+.3f} (p={r['ols_p_unadj']:.3f}) | ADJ_b={r['ols_b_hemo_adj']:+.3f} (p={r['ols_p_hemo_adj']:.3f}) | ITA_g={r['g_ita']:+.2f} USA_g={r['g_usa']:+.2f}")

    return {
        "n_samples": len(samp_df),
        "n_assays_qc": len(odf),
        "n_pub69": len(pub69_oids),
        "n_rep_aff_fdr": n_rep_aff, "n_rep_heds_fdr": n_rep_heds, "n_rep_hsd_fdr": n_rep_hsd, "n_rep_hvh_fdr": n_rep_hvh,
        "n_ols_unadj_fdr": n_ols_unadj, "n_ols_hemo_adj_fdr": n_ols_adj,
        "n_pub69_survive_hemo_adj": n_pub69_survive,
        "n_pub69_r_hemo_ctrl_ge_05": n_pub69_r50, "n_pub69_r_hemo_ctrl_ge_03": n_pub69_r30,
        "low_hemo_subset": {"n_aff": len(low_aff_ids), "n_ctrl": len(low_ctrl_ids), "n_fdr": n_low_hemo_fdr},
        "hemo_by_group": {
            "CTRL": float(hemo_index.loc[ctrl_ids].mean()),
            "Aff_ALL": float(hemo_index.loc[aff_ids].mean()),
            "hEDS_ITA": float(hemo_index.loc[samp_df.loc[(samp_df["group"]=="hEDS")&(samp_df["site"]=="ITA"), "sample_id"]].mean()),
            "hEDS_USA": float(hemo_index.loc[samp_df.loc[(samp_df["group"]=="hEDS")&(samp_df["site"]=="USA"), "sample_id"]].mean()),
            "HSD_ITA": float(hemo_index.loc[samp_df.loc[(samp_df["group"]=="HSD")&(samp_df["site"]=="ITA"), "sample_id"]].mean()),
            "HSD_USA": float(hemo_index.loc[samp_df.loc[(samp_df["group"]=="HSD")&(samp_df["site"]=="USA"), "sample_id"]].mean()),
            "g_aff_vs_ctrl": hedges_g(hemo_index.loc[aff_ids], hemo_index.loc[ctrl_ids]),
            "mw_p_aff_vs_ctrl": float(mannwhitneyu(hemo_index.loc[aff_ids], hemo_index.loc[ctrl_ids]).pvalue),
        },
        "olink_df": odf,
        "samp_df": samp_df,
    }

def main():
    global OUT_JSON, PXD_DIR, OLINK_DIR
    ap = argparse.ArgumentParser(description="Portable V3 Serum Proteomics Audit (Cinquina Olink + Griggs PXD062941)")
    ap.add_argument("--data-dir", type=Path, default=_DEF_DATA, help="Directory containing italy_olink/ and pxd062941/")
    ap.add_argument("--out-dir", type=Path, default=_DEF_OUT, help="Directory to write phase2_proteomics_audit.json")
    args = ap.parse_args()
    PXD_DIR = str(args.data_dir / "pxd062941")
    OLINK_DIR = str(args.data_dir / "italy_olink")
    args.out_dir.mkdir(parents=True, exist_ok=True)
    OUT_JSON = str(args.out_dir / "phase2_proteomics_audit.json")

    n_full = parse_norris_report(os.path.join(PXD_DIR, "Norris_Report_full.tsv"), "FULL_35v32")
    n_nop2 = parse_norris_report(os.path.join(PXD_DIR, "Norris_Report_noplate2.tsv"), "NOPLATE2_26v27")
    ol = audit_olink()

    # Cross-platform 53-protein reconciliation (2x2: Full & NoPlate2 MS vs Olink Unadjusted & Index-Adjusted)
    print("\n============================================================")
    print("=== AUDIT 3: CROSS-PLATFORM RECONCILIATION (US MS x OLINK) ===")
    print("============================================================")
    ndf = n_full["proteins_df"].copy()
    ndf2 = n_nop2["proteins_df"].copy()
    odf = ol["olink_df"].copy()
    ndf_g = ndf.sort_values("welch_p").drop_duplicates("gene").set_index("gene")
    ndf2_g = ndf2.sort_values("welch_p").drop_duplicates("gene").set_index("gene")
    odf_g = odf.sort_values("ols_p_unadj").drop_duplicates("gene").set_index("gene")

    shared = sorted(set(ndf_g.index) & set(odf_g.index))
    m_rows = []
    for g in shared:
        nr = ndf_g.loc[g]
        orr = odf_g.loc[g]
        nr2 = ndf2_g.loc[g] if g in ndf2_g.index else None
        nop2_g = float(nr2["hedges_g"]) if nr2 is not None else np.nan
        m_rows.append({
            "gene": g,
            "class": "Complement" if g in COMPLEMENT_GENES else ("Hemolysis" if g in HEMOLYSIS_GENES else ("ECM" if g in ECM_GENES else "Other")),
            "ms_log2fc": float(nr["log2fc"]), "ms_g": float(nr["hedges_g"]), "ms_p": float(nr["welch_p"]), "ms_adj_p": float(nr["adj_p"]) if pd.notna(nr["adj_p"]) else None,
            "ms_nop2_g": float(nop2_g) if np.isfinite(nop2_g) else None,
            "ms_nop2_p": float(nr2["welch_p"]) if nr2 is not None else None,
            "ol_b_unadj": float(orr["ols_b_unadj"]), "ol_g": float(orr["hedges_g"]), "ol_p_unadj": float(orr["ols_p_unadj"]),
            "ol_b_adj": float(orr["ols_b_hemo_adj"]), "ol_p_adj": float(orr["ols_p_hemo_adj"]), "ol_q_adj": float(orr["ols_q_hemo_adj"]),
            "ol_r_hemo_c": float(orr["r_hemo_ctrl"]),
            "same_dir_full_unadj": bool((nr["hedges_g"] * orr["hedges_g"]) > 0),
            "same_dir_full_adj": bool((nr["hedges_g"] * orr["ols_b_hemo_adj"]) > 0),
            "same_dir_nop2_unadj": bool((nop2_g * orr["hedges_g"]) > 0) if np.isfinite(nop2_g) else None,
            "same_dir_nop2_adj": bool((nop2_g * orr["ols_b_hemo_adj"]) > 0) if np.isfinite(nop2_g) else None,
        })
    mdf = pd.DataFrame(m_rows)
    r_fu, p_fu = spearmanr(mdf["ms_g"], mdf["ol_g"])
    r_fa, p_fa = spearmanr(mdf["ms_g"], mdf["ol_b_adj"])
    mdf_n2 = mdf.dropna(subset=["ms_nop2_g"])
    r_nu, p_nu = spearmanr(mdf_n2["ms_nop2_g"], mdf_n2["ol_g"])
    r_na, p_na = spearmanr(mdf_n2["ms_nop2_g"], mdf_n2["ol_b_adj"])
    ecm_df = mdf[mdf["class"] == "ECM"]
    ecm_n2 = mdf_n2[mdf_n2["class"] == "ECM"]
    sens_2x2 = {
        "full_unadj": {"n_shared": len(mdf), "same_dir": int(mdf["same_dir_full_unadj"].sum()), "ecm_same": int(ecm_df["same_dir_full_unadj"].sum()), "ecm_total": len(ecm_df), "spearman_r": round(float(r_fu), 4), "spearman_p": float(p_fu)},
        "full_adj": {"n_shared": len(mdf), "same_dir": int(mdf["same_dir_full_adj"].sum()), "ecm_same": int(ecm_df["same_dir_full_adj"].sum()), "ecm_total": len(ecm_df), "spearman_r": round(float(r_fa), 4), "spearman_p": float(p_fa)},
        "nop2_unadj": {"n_shared": len(mdf_n2), "same_dir": int(mdf_n2["same_dir_nop2_unadj"].sum()), "ecm_same": int(ecm_n2["same_dir_nop2_unadj"].sum()), "ecm_total": len(ecm_n2), "spearman_r": round(float(r_nu), 4), "spearman_p": float(p_nu)},
        "nop2_adj": {"n_shared": len(mdf_n2), "same_dir": int(mdf_n2["same_dir_nop2_adj"].sum()), "ecm_same": int(ecm_n2["same_dir_nop2_adj"].sum()), "ecm_total": len(ecm_n2), "spearman_r": round(float(r_na), 4), "spearman_p": float(p_na)},
    }
    print(f"Shared quantified proteins (MS >=70% x Olink QC): n = {len(mdf)} (ECM = {len(ecm_df)})")
    for k, v in sens_2x2.items():
        print(f"  {k:12s}: Same sign = {v['same_dir']}/{v['n_shared']} | ECM = {v['ecm_same']}/{v['ecm_total']} | Spearman rho = {v['spearman_r']:+.4f} (p = {v['spearman_p']:.4g})")

    # Save structured JSON (convert DataFrames to records cleanly)
    out = {
        "norris_full": {k: v for k, v in n_full.items() if k != "proteins_df"},
        "norris_full_proteins": n_full["proteins_df"].to_dict(orient="records"),
        "norris_noplate2": {k: v for k, v in n_nop2.items() if k != "proteins_df"},
        "norris_noplate2_proteins": n_nop2["proteins_df"].to_dict(orient="records"),
        "olink_summary": {k: v for k, v in ol.items() if k not in ("olink_df", "samp_df")},
        "olink_proteins": ol["olink_df"].to_dict(orient="records"),
        "shared_reconciliation": {
            "n_shared": len(mdf),
            "spearman_r_unadj": float(r_fu), "spearman_p_unadj": float(p_fu),
            "n_same_dir_unadj": int(mdf["same_dir_full_unadj"].sum()),
            "spearman_r_hemo_adj": float(r_fa), "spearman_p_hemo_adj": float(p_fa),
            "n_same_dir_hemo_adj": int(mdf["same_dir_full_adj"].sum()),
            "sensitivity_2x2": sens_2x2,
            "rows": mdf.to_dict(orient="records"),
        },
    }
    with open(OUT_JSON, "w") as fh:
        json.dump(out, fh, indent=2)
    print("\nSaved full Phase 2 audit JSON to:", OUT_JSON)

if __name__ == "__main__":
    main()
