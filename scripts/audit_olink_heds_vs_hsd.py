#!/usr/bin/env python3
"""
Forensic hEDS vs HSD vs Controls Audit on Cinquina/Ritelli/Colombi 2026 Olink PEA (n=352).
Tests whether hemolysis-independent ECM/stromal proteins (COMP, BMP4, PDGFRA, CLEC10A, MYOC, SMOC2)
separate hEDS (n=88) from HSD (n=88) after full adjustment for Age, Sex, Country (ITA vs USA),
Hemolysis Index (CA1+CA2+BLVRB), and unrelated proband status (n=151).
"""
import argparse
import os
import re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

def _default_olink_dir():
    sd = Path(__file__).resolve().parent
    if (sd.parent / "data" / "italy_olink").exists():
        return str(sd.parent / "data" / "italy_olink")
    if (sd / "data" / "heds_proteomics" / "italy_olink").exists():
        return str(sd / "data" / "heds_proteomics" / "italy_olink")
    return "data/italy_olink"

OLINK_DIR = _default_olink_dir()

def hedges_g(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    x, y = x[~np.isnan(x)], y[~np.isnan(y)]
    nx, ny = len(x), len(y)
    if nx < 2 or ny < 2: return np.nan
    sp = np.sqrt(((nx - 1)*np.var(x, ddof=1) + (ny - 1)*np.var(y, ddof=1)) / (nx + ny - 2))
    if sp == 0: return 0.0
    d = (np.mean(x) - np.mean(y)) / sp
    return float(d * (1.0 - 3.0 / (4.0*(nx + ny - 2) - 1.0)))

def main():
    global OLINK_DIR
    ap = argparse.ArgumentParser(description="Portable V3 hEDS vs HSD & Italy-only Olink Audit")
    ap.add_argument("--data-dir", type=Path, default=None, help="Directory containing italy_olink/ (or direct italy_olink path)")
    args = ap.parse_args()
    if args.data_dir is not None:
        OLINK_DIR = str(args.data_dir / "italy_olink" if (args.data_dir / "italy_olink").exists() else args.data_dir)
    raw = pd.read_excel(os.path.join(OLINK_DIR, "12014_2026_9588_MOESM4_ESM.xlsx"), engine="openpyxl", header=None)
    olink_ids = raw.iloc[5, 1:].astype(str).values
    valid_col_idx = [j + 1 for j, oid in enumerate(olink_ids) if str(oid).startswith("OID")]
    meta_assays = pd.DataFrame({
        "col_idx": valid_col_idx,
        "olink_id": [str(raw.iloc[5, j]).strip() for j in valid_col_idx],
    })
    m5 = pd.read_excel(os.path.join(OLINK_DIR, "12014_2026_9588_MOESM5_ESM.xlsx"), engine="openpyxl", skiprows=1)
    oid_to_gene = dict(zip(m5["Olink ID"].astype(str).str.strip(), m5["Official Protein symbol"].astype(str).str.strip().str.upper()))
    qc_meta = meta_assays[meta_assays["olink_id"].isin(oid_to_gene)].copy().reset_index(drop=True)
    qc_meta["gene"] = qc_meta["olink_id"].map(oid_to_gene)

    sample_rows = []
    for i in range(7, len(raw)):
        sid = str(raw.iloc[i, 0]).strip()
        if re.match(r"^[PHC]\d+$", sid):
            grp = "hEDS" if sid.startswith("P") else ("HSD" if sid.startswith("H") else "CTRL")
            sample_rows.append((i, sid, grp, int(sid[1:])))
    samp = pd.DataFrame(sample_rows, columns=["row_idx", "sample_id", "group", "num"]).set_index("sample_id")

    # Parse MOESM6 demographics
    xl6 = pd.ExcelFile(os.path.join(OLINK_DIR, "12014_2026_9588_MOESM6_ESM.xls"), engine="xlrd")
    clin = {}
    for sh in ["hEDS", "HSD"]:
        df6 = xl6.parse(sh)
        for r_idx in range(len(df6)):
            sid = str(df6.iloc[r_idx, 2]).strip()
            if re.match(r"^[PH]\d+$", sid):
                clin[sid] = {
                    "sex": str(df6.iloc[r_idx, 4]).strip().upper(),
                    "is_proband": str(df6.iloc[r_idx, 5]).strip().upper() == "P",
                    "age": float(pd.to_numeric(df6.iloc[r_idx, 6], errors="coerce")),
                }
    samp["age"] = [clin.get(s, {}).get("age", np.nan) for s in samp.index]
    samp["is_female"] = [1.0 if clin.get(s, {}).get("sex") == "F" else (0.0 if clin.get(s, {}).get("sex") == "M" else np.nan) for s in samp.index]
    samp["is_proband"] = [clin.get(s, {}).get("is_proband", True) for s in samp.index]

    npx = raw.iloc[samp["row_idx"].values, qc_meta["col_idx"].values].apply(pd.to_numeric, errors="coerce")
    npx.index = samp.index
    # Map gene -> first matching OID (all targets unique except verify)
    gene_to_oid = {}
    for _, r in qc_meta.iterrows():
        gene_to_oid.setdefault(r["gene"], r["olink_id"])
    npx.columns = qc_meta["olink_id"].values

    # Author-verified site mapping (Cinquina et al. Methods & MOESM6 Additional Table 4):
    # P1-P44 & H1-H44 = Italy (all 10 male HSD participants reside in H1-H44);
    # P45-P88 & H45-H88 = USA (home blood draws); C1-C176 = Italian controls.
    samp["site"] = [
        ("ITA" if samp.loc[s, "num"] <= 44 else "USA") if s.startswith(("P", "H")) else "CTRL_ITA"
        for s in samp.index
    ]
    n_male_h_low = int((samp.loc[[f"H{k}" for k in range(1, 45)], "is_female"] == 0).sum())
    n_male_h_high = int((samp.loc[[f"H{k}" for k in range(45, 89)], "is_female"] == 0).sum())
    print(f"Verified MOESM6 site check: male HSD in H1-H44 (Italy) = {n_male_h_low}, in H45-H88 (USA) = {n_male_h_high}")

    # Hemolysis Index = mean Z of CA1, CA2, BLVRB across all 352 samples
    hemo_cols = [npx[gene_to_oid[g]] for g in ["CA1", "CA2", "BLVRB"]]
    hemo_z = pd.concat([(c - c.mean()) / c.std() for c in hemo_cols], axis=1).mean(axis=1)
    samp["hemo"] = hemo_z

    # Demographics check hEDS vs HSD
    pts = samp[samp["group"].isin(["hEDS", "HSD"])].copy()
    print("=== PATIENT DEMOGRAPHICS: hEDS (n=88) vs HSD (n=88) ===")
    for g in ["hEDS", "HSD"]:
        sub = pts[pts["group"] == g]
        print(f"  {g:4s}: n={len(sub)}, probands={sub['is_proband'].sum()}, mean_age={sub['age'].mean():.1f}, pct_F={100*sub['is_female'].mean():.1f}%, mean_hemo={sub['hemo'].mean():+.3f}")
    _, p_age = stats.mannwhitneyu(pts[pts["group"]=="hEDS"]["age"].dropna(), pts[pts["group"]=="HSD"]["age"].dropna())
    _, p_hemo = stats.mannwhitneyu(pts[pts["group"]=="hEDS"]["hemo"], pts[pts["group"]=="HSD"]["hemo"])
    print(f"  Age diff p={p_age:.4f} | Hemolysis diff (hEDS vs HSD) p={p_hemo:.4f}")

    # Test targets: hEDS vs CTRL, HSD vs CTRL, and hEDS vs HSD (unadj + full cov adj + ITA + USA + probands!)
    targets = ["COMP", "BMP4", "CLEC10A", "PDGFRA", "MYOC", "SMOC2", "CA14", "SPOCK1", "CA2", "NUDT5", "FOXO1", "SMAD1"]
    print("\n=== TARGET-BY-TARGET GRADIENT: hEDS vs CTRL | HSD vs CTRL | hEDS vs HSD (FULL COVARIATE ADJUSTED) ===")
    for gene in targets:
        y = npx[gene_to_oid[gene]]
        yh = y[samp["group"] == "hEDS"]
        ys = y[samp["group"] == "HSD"]
        yc = y[samp["group"] == "CTRL"]
        g_hc = hedges_g(yh, yc)
        g_sc = hedges_g(ys, yc)
        g_hs = hedges_g(yh, ys)
        _, p_hs_u = stats.mannwhitneyu(yh.dropna(), ys.dropna())

        # Full covariate-adjusted HC3 OLS within patients: y ~ is_hEDS + age + is_female + is_USA + hemo
        dfm = pts.copy()
        dfm["y"] = y.loc[dfm.index]
        dfm["is_heds"] = (dfm["group"] == "hEDS").astype(float)
        dfm["is_usa"] = (dfm["site"] == "USA").astype(float)
        dfm_clean = dfm.dropna(subset=["y", "is_heds", "age", "is_female", "is_usa", "hemo"])
        X = sm.add_constant(dfm_clean[["is_heds", "age", "is_female", "is_usa", "hemo"]])
        mod = sm.OLS(dfm_clean["y"], X).fit(cov_type="HC3")
        b_adj = mod.params["is_heds"]
        p_adj = mod.pvalues["is_heds"]

        # Unrelated probands only (full cov adjusted)
        dfm_p = dfm_clean[dfm_clean["is_proband"]]
        Xp = sm.add_constant(dfm_p[["is_heds", "age", "is_female", "is_usa", "hemo"]])
        mod_p = sm.OLS(dfm_p["y"], Xp).fit(cov_type="HC3")
        p_prob = mod_p.pvalues["is_heds"]

        # Italy and USA separately (hEDS vs HSD Hedges' g!)
        g_ita = hedges_g(y[(samp["group"]=="hEDS") & (samp["site"]=="ITA")], y[(samp["group"]=="HSD") & (samp["site"]=="ITA")])
        g_usa = hedges_g(y[(samp["group"]=="hEDS") & (samp["site"]=="USA")], y[(samp["group"]=="HSD") & (samp["site"]=="USA")])

        print(f"  {gene:8s} | hEDS-Ctrl g={g_hc:+.2f} | HSD-Ctrl g={g_sc:+.2f} | hEDS-HSD g={g_hs:+.2f} (ITA={g_ita:+.2f}, USA={g_usa:+.2f}) | "
              f"FullCov b={b_adj:+.3f} p={p_adj:.4f} (Probands p={p_prob:.4f})")

    # 1-df Composite Clean ECM/Stromal Score (mean Z of MYOC, COMP, BMP4, PDGFRA, CLEC10A, SMOC2)
    comp_genes = ["MYOC", "COMP", "BMP4", "PDGFRA", "CLEC10A", "SMOC2"]
    z_mat = pd.concat([(npx[gene_to_oid[g]] - npx[gene_to_oid[g]].mean()) / npx[gene_to_oid[g]].std() for g in comp_genes], axis=1)
    comp_score = z_mat.mean(axis=1)
    gh_c = hedges_g(comp_score[samp["group"]=="hEDS"], comp_score[samp["group"]=="CTRL"])
    gs_c = hedges_g(comp_score[samp["group"]=="HSD"], comp_score[samp["group"]=="CTRL"])
    gh_s = hedges_g(comp_score[samp["group"]=="hEDS"], comp_score[samp["group"]=="HSD"])
    _, ph_s = stats.mannwhitneyu(comp_score[samp["group"]=="hEDS"], comp_score[samp["group"]=="HSD"])

    dfm = pts.copy()
    dfm["y"] = comp_score.loc[dfm.index]
    dfm["is_heds"] = (dfm["group"] == "hEDS").astype(float)
    dfm["is_usa"] = (dfm["site"] == "USA").astype(float)
    dfm_c = dfm.dropna(subset=["y", "is_heds", "age", "is_female", "is_usa", "hemo"])
    mod = sm.OLS(dfm_c["y"], sm.add_constant(dfm_c[["is_heds", "age", "is_female", "is_usa", "hemo"]])).fit(cov_type="HC3")
    dfm_p = dfm_c[dfm_c["is_proband"]]
    mod_p = sm.OLS(dfm_p["y"], sm.add_constant(dfm_p[["is_heds", "age", "is_female", "is_usa", "hemo"]])).fit(cov_type="HC3")
    g_ita_c = hedges_g(comp_score[(samp["group"]=="hEDS")&(samp["site"]=="ITA")], comp_score[(samp["group"]=="HSD")&(samp["site"]=="ITA")])
    g_usa_c = hedges_g(comp_score[(samp["group"]=="hEDS")&(samp["site"]=="USA")], comp_score[(samp["group"]=="HSD")&(samp["site"]=="USA")])
    print("\n=== 1-DF COMPOSITE CLEAN ECM/STROMAL SCORE (MYOC + COMP + BMP4 + PDGFRA + CLEC10A + SMOC2) ===")
    print(f"  hEDS vs Ctrl: g = {gh_c:+.3f} | HSD vs Ctrl: g = {gs_c:+.3f} | hEDS vs HSD: g = {gh_s:+.3f} (MWU p = {ph_s:.2e})")
    print(f"  Country split (hEDS vs HSD): Italy g = {g_ita_c:+.3f} | USA g = {g_usa_c:+.3f}")
    print(f"  Full Covariate-Adjusted OLS (Age + Sex + Country + Hemolysis): beta = {mod.params['is_heds']:+.3f}, p = {mod.pvalues['is_heds']:.2e}")
    print(f"  Unrelated Probands Only (n={len(dfm_p)}, Age + Sex + Country + Hemolysis): beta = {mod_p.params['is_heds']:+.3f}, p = {mod_p.pvalues['is_heds']:.2e}")

    # Also compute Italy-only (n=88 Italian cases vs n=176 Italian controls) 424-assay hemolysis-adjusted scan!
    ita_sub = samp[samp["site"].isin(["ITA", "CTRL_ITA"])].copy()
    ita_sub["is_aff"] = (ita_sub["group"] != "CTRL").astype(float)
    ita_rows = []
    for _, r in qc_meta.iterrows():
        y = npx.loc[ita_sub.index, r["olink_id"]]
        dfm = pd.DataFrame({"y": y, "aff": ita_sub["is_aff"], "hemo": ita_sub["hemo"]}).dropna()
        mod = sm.OLS(dfm["y"], sm.add_constant(dfm[["aff", "hemo"]])).fit(cov_type="HC3")
        ita_rows.append({"gene": r["gene"], "b": float(mod.params["aff"]), "p": float(mod.pvalues["aff"])})
    ita_df = pd.DataFrame(ita_rows)
    # BH-FDR across 424 assays
    p_arr = ita_df["p"].values
    ord_i = np.argsort(p_arr)
    q_arr = np.empty_like(p_arr)
    for rk, idx in enumerate(ord_i, 1):
        q_arr[idx] = min(1.0, p_arr[idx] * len(p_arr) / rk)
    for i in range(len(p_arr) - 2, -1, -1):
        q_arr[ord_i[i]] = min(q_arr[ord_i[i]], q_arr[ord_i[i + 1]])
    ita_df["q_424"] = q_arr
    print("\n=== ITALY-ONLY CASES (n=88) vs ITALIAN CONTROLS (n=176): HEMOLYSIS-ADJUSTED 424-ASSAY TOP HITS ===")
    for _, r in ita_df.sort_values("p").head(8).iterrows():
        print(f"  {r['gene']:10s} beta={r['b']:+.3f} p={r['p']:.2e} q_424={r['q_424']:.5f}")
    # Also check hemolysis index by corrected site vs Italian controls
    g_hemo_ita = hedges_g(samp[samp["site"]=="ITA"]["hemo"], samp[samp["site"]=="CTRL_ITA"]["hemo"])
    g_hemo_usa = hedges_g(samp[samp["site"]=="USA"]["hemo"], samp[samp["site"]=="CTRL_ITA"]["hemo"])
    print(f"\nCorrected Erythrocyte Hemolysis Index vs Italian Controls: Italy cases g={g_hemo_ita:+.3f}, US home-draw cases g={g_hemo_usa:+.3f}")

    # Full 424-assay hEDS vs HSD (Age + Sex + Country + Hemolysis) BH-FDR check!
    hvh_rows = []
    for _, r in qc_meta.iterrows():
        dfm = pts.copy()
        dfm["y"] = npx.loc[dfm.index, r["olink_id"]]
        dfm["is_heds"] = (dfm["group"] == "hEDS").astype(float)
        dfm["is_usa"] = (dfm["site"] == "USA").astype(float)
        dfm_c = dfm.dropna(subset=["y", "is_heds", "age", "is_female", "is_usa", "hemo"])
        mod = sm.OLS(dfm_c["y"], sm.add_constant(dfm_c[["is_heds", "age", "is_female", "is_usa", "hemo"]])).fit(cov_type="HC3")
        hvh_rows.append({"gene": r["gene"], "b": float(mod.params["is_heds"]), "p": float(mod.pvalues["is_heds"])})
    hvh_df = pd.DataFrame(hvh_rows)
    p2 = hvh_df["p"].values
    o2 = np.argsort(p2)
    q2 = np.empty_like(p2)
    for rk, idx in enumerate(o2, 1):
        q2[idx] = min(1.0, p2[idx] * len(p2) / rk)
    for i in range(len(p2) - 2, -1, -1):
        q2[o2[i]] = min(q2[o2[i]], q2[o2[i + 1]])
    hvh_df["q_424"] = q2
    print("\n=== FULL 424-ASSAY hEDS vs HSD (Age+Sex+Site+Hemo) TOP 5 ===")
    for _, r in hvh_df.sort_values("p").head(5).iterrows():
        print(f"  {r['gene']:10s} beta={r['b']:+.3f} p={r['p']:.5f} q_424={r['q_424']:.3f}")

    # Within-country adjusted p-values for COMP and 6-protein composite + in-sample rank AUC!
    from scipy.stats import rankdata
    for label, vals in [("COMP", npx[gene_to_oid["COMP"]]), ("6-Protein Composite", comp_score)]:
        yh, ys = vals[samp["group"]=="hEDS"].dropna(), vals[samp["group"]=="HSD"].dropna()
        u_stat, _ = stats.mannwhitneyu(ys, yh)
        auc = u_stat / (len(yh) * len(ys))
        site_ps = {}
        for st in ["ITA", "USA"]:
            dfs = pts[pts["site"] == st].copy()
            dfs["y"] = vals.loc[dfs.index]
            dfs["is_heds"] = (dfs["group"] == "hEDS").astype(float)
            dfs = dfs.dropna(subset=["y", "is_heds", "age", "is_female", "hemo"])
            ms = sm.OLS(dfs["y"], sm.add_constant(dfs[["is_heds", "age", "is_female", "hemo"]])).fit(cov_type="HC3")
            site_ps[st] = round(float(ms.pvalues["is_heds"]), 4)
        print(f"  {label:20s}: in-sample rank AUC = {auc:.3f} | adjusted within-country p: Italy={site_ps['ITA']}, USA={site_ps['USA']}")

if __name__ == "__main__":
    main()
