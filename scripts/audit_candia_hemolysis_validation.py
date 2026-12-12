#!/usr/bin/env python3
"""
V3 Portable Experimental Hemolysis Validation & 397-Protein Label-Free Weighted Score Audit
for Cinquina et al. (Clin Proteomics 2026;23:20, PMID: 41794655, n = 352)
against Candia et al. (J Proteome Res 2025;24(5):2517-2528, PMID: 40249843, OSF: 10.17605/OSF.IO/9RWSQ).

Reproduces:
  1. Protein-level match (41/45 = 91.1% Bonferroni; 42/45 = 93.3% FDR; 17/41 RBC_flag; ratio of
     proportions 4.61x; Fisher OR 41.62) excluding CA1, CA2, BLVRB.
  2. Exact 176-control intra-control correlations (fixing trailing whitespace on C5) across 400
     matched unique UniProts and 397 strict 1:1 UniProt matches.
  3. Independent label-free 397-protein Candia experimental weighted score (Hedges' g, HC3 95% CI,
     control Spearman rho vs. 3-marker index, direct US vs. Italy case comparison, adjustment for
     3-marker index, and QC-passing proband/control plate-adjusted sensitivity).
  4. Exact 424-assay OLS (HC3 SEs, BH-FDR) for Pooled (65 -> 2) and Italy-only (14 -> 2) models,
     exporting same-model coefficients and 95% CIs for dynamic figure rendering.

Usage:
  python3 scripts/audit_candia_hemolysis_validation.py --data-dir data --out-dir results
"""

from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd
from scipy import stats

HEMOLYSIS_INDEX_GENES = {"CA1", "CA2", "BLVRB"}
HEMOLYSIS_INDEX_UNIPROTS = {"P00915", "P00918", "P30043"}


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment preserving NaNs."""
    p = np.asarray(pvals, dtype=float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    pv = p[ok]
    m = len(pv)
    if m == 0:
        return q
    order = np.argsort(pv)
    ranked = pv[order]
    adj = ranked * m / np.arange(1, m + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    out = np.empty_like(pv)
    out[order] = adj
    q[ok] = out
    return q


def hedges_g(a: np.ndarray, b: np.ndarray) -> float:
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    na, nb = len(a), len(b)
    sp = np.sqrt(((na - 1) * np.var(a, ddof=1) + (nb - 1) * np.var(b, ddof=1)) / (na + nb - 2))
    j = 1.0 - 3.0 / (4.0 * (na + nb) - 9.0)
    return float(((np.mean(a) - np.mean(b)) / sp) * j)


def ols_hc3(y: np.ndarray, X: np.ndarray):
    """OLS with MacKinnon-White HC3 heteroskedasticity-consistent covariance."""
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    ok = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    y = y[ok]
    X = X[ok]
    n, k = X.shape
    XtX_inv = np.linalg.pinv(X.T @ X)
    beta = XtX_inv @ (X.T @ y)
    resid = y - X @ beta
    # Hat matrix diagonal h_ii
    H_diag = np.einsum("ij,jk,ik->i", X, XtX_inv, X)
    denom = np.maximum(1.0 - H_diag, 1e-8)
    w = (resid / denom) ** 2
    meat = X.T @ (X * w[:, None])
    cov = XtX_inv @ meat @ XtX_inv
    se = np.sqrt(np.maximum(np.diag(cov), 0.0))
    tstat = beta / np.where(se > 0, se, np.nan)
    df = max(n - k, 1)
    # Normal-approximation z-test matching statsmodels OLS.fit(cov_type='HC3') default
    pval = 2.0 * stats.norm.sf(np.abs(tstat))
    ci_lo = beta - stats.norm.ppf(0.975) * se
    ci_hi = beta + stats.norm.ppf(0.975) * se
    return {
        "n": int(n),
        "df": int(df),
        "beta": beta,
        "se": se,
        "t": tstat,
        "p": pval,
        "ci_lo": ci_lo,
        "ci_hi": ci_hi,
    }


def load_olink_matrix_and_meta(olink_dir: Path):
    """Load MOESM4 NPX matrix (all 352 participants with stripped IDs), panel QC flags, and MOESM6 demographics."""
    raw = pd.read_excel(olink_dir / "12014_2026_9588_MOESM4_ESM.xlsx", header=None)
    raw_panels = raw.iloc[2, 1:].astype(str).str.strip().values
    raw_assays = raw.iloc[3, 1:].astype(str).str.strip().values
    raw_uniprots = raw.iloc[4, 1:].astype(str).str.strip().values
    raw_oids = raw.iloc[5, 1:].astype(str).str.strip().values

    col_mask = np.array([str(x).startswith("OID") for x in raw_oids])
    assays = raw_assays[col_mask]
    uniprots = raw_uniprots[col_mask]
    oids = raw_oids[col_mask]
    panels = raw_panels[col_mask]

    # CRITICAL FIX: strip whitespace BEFORE regex match so 'C5 ' is retained (n = 352, 176 CTRLs)
    first_col = raw.iloc[:, 0].astype(str).str.strip()
    sample_mask = first_col.str.match(r"^[PHC]\d+$")
    samples = raw.loc[sample_mask].copy()
    sids = first_col.loc[sample_mask].values
    assert len(sids) == 352, f"Expected 352 participants, got {len(sids)}"
    n_ctrl = sum(s.startswith("C") for s in sids)
    assert n_ctrl == 176, f"Expected 176 controls, got {n_ctrl}"

    # Extract assay NPX matrix
    mat = samples.iloc[:, 1:].loc[:, col_mask].apply(pd.to_numeric, errors="coerce").values

    # Extract Plate ID and QC Warning columns from non-OID metadata columns at right of MOESM4
    non_oid_cols = np.where(~col_mask)[0] + 1
    header_r3 = raw.iloc[3, non_oid_cols].astype(str).str.strip().values
    plate_cols = [c for c, h in zip(non_oid_cols, header_r3) if "plate" in h.lower()]
    qc_cols = [c for c, h in zip(non_oid_cols, header_r3) if "qc" in h.lower()]

    plate_vals = samples.iloc[:, plate_cols[0]].astype(str).str.strip().values if plate_cols else np.array(["Unknown"] * len(sids))
    if qc_cols:
        qc_mat = samples.iloc[:, qc_cols].astype(str).apply(lambda col: col.str.strip().str.lower())
        qc_all_pass = (qc_mat == "pass").all(axis=1).values
    else:
        qc_all_pass = np.ones(len(sids), dtype=bool)

    # Load MOESM6 clinical metadata (col 0 = PROBAND '+', col 2 = ID, col 4 = SEX, col 5 = REL, col 6 = AGE)
    proband_map = {}
    sex_map = {}
    age_map = {}
    m6_path = olink_dir / "12014_2026_9588_MOESM6_ESM.xls"
    if m6_path.exists():
        try:
            m6_sheets = pd.read_excel(m6_path, sheet_name=None, header=None)
            for sname, sdf in m6_sheets.items():
                for _, row in sdf.iterrows():
                    sid = str(row.iloc[2]).strip() if len(row) > 2 else ""
                    if not pd.Series([sid]).str.match(r"^[PH]\d+$").iloc[0]:
                        continue
                    is_p = (str(row.iloc[0]).strip() == "+") or (str(row.iloc[5]).strip().upper() == "P")
                    proband_map[sid] = is_p
                    if len(row) > 4 and pd.notna(row.iloc[4]):
                        sex_map[sid] = str(row.iloc[4]).strip().upper()
                    if len(row) > 6 and pd.notna(row.iloc[6]):
                        try:
                            age_map[sid] = float(row.iloc[6])
                        except Exception:
                            pass
        except Exception as exc:
            print(f"Warning: could not parse MOESM6 ({exc}); proband subset unavailable.")

    # Build participant metadata DataFrame (verified site mapping: P1-44/H1-44 = ITA, P45-88/H45-88 = USA, C1-176 = CTRL_ITA)
    rows = []
    for i, sid in enumerate(sids):
        num = int(sid[1:])
        prefix = sid[0]
        is_case = 0 if prefix == "C" else 1
        dx = "CTRL" if prefix == "C" else ("hEDS" if prefix == "P" else "HSD")
        site = "ITA" if (prefix == "C" or num <= 44) else "USA"
        group = "CTRL_ITA" if prefix == "C" else f"CASE_{site}"
        rows.append({
            "sample_id": sid,
            "is_case": is_case,
            "dx": dx,
            "site": site,
            "group": group,
            "plate": plate_vals[i],
            "qc_all_pass": bool(qc_all_pass[i]),
            "is_proband": bool(proband_map.get(sid, False)) if is_case == 1 else False,
            "sex": sex_map.get(sid, ""),
            "age": age_map.get(sid, np.nan),
        })
    pmeta = pd.DataFrame(rows)
    ameta = pd.DataFrame({
        "col_idx": np.arange(len(oids)),
        "OlinkID": oids,
        "Assay_MOESM4": assays,
        "UniProt_MOESM4": uniprots,
        "Panel_MOESM4": panels,
    })
    return mat, pmeta, ameta


def resolve_default_paths():
    """Resolve data and output directories cleanly whether run from repo root or workspace."""
    script_dir = Path(__file__).resolve().parent
    # Check repo-style layout first (scripts/../data, scripts/../results)
    if (script_dir.parent / "data" / "italy_olink").exists():
        return script_dir.parent / "data", script_dir.parent / "results"
    # Workspace layout (forge3d_bio/data/heds_proteomics)
    if (script_dir / "data" / "heds_proteomics").exists():
        return script_dir / "data" / "heds_proteomics", script_dir.parent / "heds_repo" / "results"
    return Path("data"), Path("results")


def main():
    def_data, def_out = resolve_default_paths()
    ap = argparse.ArgumentParser(description="V3 Candia 2025 Experimental Hemolysis Validation & 397-Protein Score Audit")
    ap.add_argument("--data-dir", type=Path, default=def_data, help="Directory containing italy_olink/ and candia_2025/")
    ap.add_argument("--out-dir", type=Path, default=def_out, help="Directory to write phase2_candia_validation.json")
    args = ap.parse_args()

    olink_dir = args.data_dir / "italy_olink"
    candia_dir = args.data_dir / "candia_2025"
    args.out_dir.mkdir(parents=True, exist_ok=True)
    out_json = args.out_dir / "phase2_candia_validation.json"

    # 1. Load MOESM4 (all 352 participants), MOESM5 (424 QC-passed assays), MOESM8 (176 vs 176 stats)
    mat, pmeta, ameta = load_olink_matrix_and_meta(olink_dir)
    m5 = pd.read_excel(olink_dir / "12014_2026_9588_MOESM5_ESM.xlsx", header=1)
    m5.columns = [c.strip() for c in m5.columns]
    for col in ["Assay", "Official Protein symbol", "UniProt ID", "Olink ID", "Olink Panel"]:
        m5[col] = m5[col].astype(str).str.strip()
    assert len(m5) == 424

    m8 = pd.read_excel(
        olink_dir / "12014_2026_9588_MOESM8_ESM.xlsx",
        sheet_name="176 Affected vs 176 Controls",
        header=1,
    )
    m8.columns = [c.strip() for c in m8.columns]
    m8["Names.prot"] = m8["Names.prot"].astype(str).str.strip()
    m8["Official Gene symbol"] = m8["Official Gene symbol"].astype(str).str.strip()
    m8["Results"] = m8["Results"].astype(str).str.strip()
    assert len(m8) == 424

    cinq = pd.merge(m5, m8, left_on="Assay", right_on="Names.prot", how="inner")
    cinq["median_diff_aff_minus_ctrl"] = cinq["median.1.Aff"] - cinq["median.2.CTRL"]
    # Link each of the 424 QC-passed assays to its exact column in MOESM4
    ameta_u = ameta.drop_duplicates("OlinkID", keep="first")
    cinq = pd.merge(cinq, ameta_u[["OlinkID", "col_idx"]], left_on="Olink ID", right_on="OlinkID", how="left")
    assert cinq["col_idx"].notna().all(), "Some MOESM5 Olink IDs missing in MOESM4"
    cinq["col_idx"] = cinq["col_idx"].astype(int)

    # 2. Compute 3-marker Erythrocyte Hemolysis Index (CA1, CA2, BLVRB) across all 352 participants
    hemo_cols = ameta_u.loc[ameta_u["UniProt_MOESM4"].isin(HEMOLYSIS_INDEX_UNIPROTS), "col_idx"].tolist()
    assert len(hemo_cols) == 3
    hmat = mat[:, hemo_cols]
    z_hemo = (hmat - np.nanmean(hmat, axis=0)) / np.nanstd(hmat, axis=0, ddof=0)
    hemo_idx = np.nanmean(z_hemo, axis=1)
    pmeta["hemo_idx"] = hemo_idx

    # Compute intra-control Spearman and Pearson correlations with 3-marker index across all 176 controls
    ctrl_mask = (pmeta["is_case"] == 0).values
    ctrl_s_r, ctrl_s_p, ctrl_p_r, ctrl_p_p = [], [], [], []
    for cidx in cinq["col_idx"].values:
        vals = mat[ctrl_mask, cidx]
        ok = np.isfinite(vals) & np.isfinite(hemo_idx[ctrl_mask])
        sr, sp = stats.spearmanr(vals[ok], hemo_idx[ctrl_mask][ok])
        pr, pp = stats.pearsonr(vals[ok], hemo_idx[ctrl_mask][ok])
        ctrl_s_r.append(float(sr))
        ctrl_s_p.append(float(sp))
        ctrl_p_r.append(float(pr))
        ctrl_p_p.append(float(pp))
    cinq["ctrl_hemo_spearman_r"] = ctrl_s_r
    cinq["ctrl_hemo_spearman_p"] = ctrl_s_p
    cinq["ctrl_hemo_pearson_r"] = ctrl_p_r
    cinq["ctrl_hemo_pearson_p"] = ctrl_p_p

    # Verify exact intra-control correlation counts among the 69 published DEPs
    pub69 = cinq[cinq["Results"].str.lower() == "significant"]
    assert len(pub69) == 69
    pub69_corr_counts = {
        "pearson_abs_ge_030_total": int((pub69["ctrl_hemo_pearson_r"].abs() >= 0.30).sum()),
        "pearson_pos_ge_030": int((pub69["ctrl_hemo_pearson_r"] >= 0.30).sum()),
        "pearson_neg_le_m030": int((pub69["ctrl_hemo_pearson_r"] <= -0.30).sum()),
        "pearson_abs_ge_050_total": int((pub69["ctrl_hemo_pearson_r"].abs() >= 0.50).sum()),
        "pearson_pos_ge_050": int((pub69["ctrl_hemo_pearson_r"] >= 0.50).sum()),
        "pearson_neg_le_m050": int((pub69["ctrl_hemo_pearson_r"] <= -0.50).sum()),
    }

    # 3. Load Candia et al. (2025) Olink_lme4_H.txt and Olink_lme4_H_RBC.txt
    candia = pd.read_csv(candia_dir / "Olink_lme4_H.txt", sep="\t")
    rbc_file = candia_dir / "Olink_lme4_H_RBC.txt"
    rbc_file_present = rbc_file.exists()
    if rbc_file_present:
        rbc_df = pd.read_csv(rbc_file, sep="\t")
        rbc_df["RBC_flag_bool"] = rbc_df["RBC_flag"].astype(str).str.strip().str.upper() == "Y"
        candia = pd.merge(candia, rbc_df[["OlinkID", "RBC_flag_bool"]], on="OlinkID", how="left")
        candia["RBC_flag_bool"] = candia["RBC_flag_bool"].fillna(False)
    else:
        print(f"WARNING: Optional Candia RBC annotation file missing ({rbc_file}); RBC_flag counts will be reported as null.")
        candia["RBC_flag_bool"] = np.nan

    bonf_thresh = 0.05 / len(candia)
    candia["candia_sig_bonf_up"] = (candia["H"] > 0) & (candia["pval"] < bonf_thresh)
    candia["candia_sig_fdr_up"] = (candia["H"] > 0) & (candia["padj"] < 0.05)

    candia_by_up = (
        candia.sort_values("pval")
        .groupby("UniProt", as_index=False)
        .agg(
            candia_n_probes=("OlinkID", "count"),
            candia_Assay=("Assay", "first"),
            candia_H_mean=("H", "mean"),
            candia_FT_mean=("FT", "mean"),
            candia_pval_min=("pval", "min"),
            candia_padj_min=("padj", "min"),
            candia_sig_bonf_up=("candia_sig_bonf_up", "any"),
            candia_sig_fdr_up=("candia_sig_fdr_up", "any"),
            candia_rbc_flag=("RBC_flag_bool", lambda s: bool(s.any()) if rbc_file_present else np.nan),
        )
    )

    matched_all = pd.merge(cinq, candia_by_up, left_on="UniProt ID", right_on="UniProt", how="inner")
    u_all = matched_all.sort_values("p.value").drop_duplicates("UniProt ID", keep="first")
    u_noci = u_all[~u_all["UniProt ID"].isin(HEMOLYSIS_INDEX_UNIPROTS)].copy()  # n = 400
    u_strict = u_noci[u_noci["candia_n_probes"] == 1].copy()                   # n = 397 (strict 1:1)

    def summarize_group(df_sub, label):
        n = len(df_sub)
        n_bonf = int(df_sub["candia_sig_bonf_up"].sum())
        n_fdr = int(df_sub["candia_sig_fdr_up"].sum())
        n_rbc_among_bonf = (
            int((df_sub["candia_sig_bonf_up"] & df_sub["candia_rbc_flag"].astype(bool)).sum())
            if rbc_file_present
            else None
        )
        return {
            "label": label,
            "n_matched": n,
            "candia_bonf_up_n": n_bonf,
            "candia_bonf_up_pct": round(100.0 * n_bonf / n, 2) if n else None,
            "candia_fdr_up_n": n_fdr,
            "candia_fdr_up_pct": round(100.0 * n_fdr / n, 2) if n else None,
            "candia_bonf_up_with_rbc_flag": n_rbc_among_bonf,
            "median_candia_H": round(float(df_sub["candia_H_mean"].median()), 4) if n else None,
        }

    u_sig = u_noci["Results"].str.lower() == "significant"
    u_pub_up = u_noci[u_sig & (u_noci["median_diff_aff_minus_ctrl"] > 0)]
    u_pub_down = u_noci[u_sig & (u_noci["median_diff_aff_minus_ctrl"] < 0)]
    u_other_pos = u_noci[(~u_sig) & (u_noci["median_diff_aff_minus_ctrl"] > 0)]
    u_other_neg = u_noci[(~u_sig) & (u_noci["median_diff_aff_minus_ctrl"] <= 0)]

    summary_unique = {
        "published_up": summarize_group(u_pub_up, "Published hEDS/HSD increases (excl. CA1, CA2, BLVRB)"),
        "other_positive": summarize_group(u_other_pos, "Other positive case-control median differences"),
        "published_down": summarize_group(u_pub_down, "Published hEDS/HSD decreases"),
        "other_negative": summarize_group(u_other_neg, "Other negative/zero case-control median differences"),
    }

    p_up = summary_unique["published_up"]["candia_bonf_up_n"] / summary_unique["published_up"]["n_matched"]
    p_pos = summary_unique["other_positive"]["candia_bonf_up_n"] / summary_unique["other_positive"]["n_matched"]
    p_dn = summary_unique["published_down"]["candia_bonf_up_n"] / summary_unique["published_down"]["n_matched"]
    prop_ratio_vs_pos = p_up / p_pos
    prop_ratio_vs_down = p_up / p_dn

    or_bonf_vs_pos, p_bonf_vs_pos = stats.fisher_exact([
        [summary_unique["published_up"]["candia_bonf_up_n"],
         summary_unique["published_up"]["n_matched"] - summary_unique["published_up"]["candia_bonf_up_n"]],
        [summary_unique["other_positive"]["candia_bonf_up_n"],
         summary_unique["other_positive"]["n_matched"] - summary_unique["other_positive"]["candia_bonf_up_n"]],
    ])
    or_bonf_vs_down, p_bonf_vs_down = stats.fisher_exact([
        [summary_unique["published_up"]["candia_bonf_up_n"],
         summary_unique["published_up"]["n_matched"] - summary_unique["published_up"]["candia_bonf_up_n"]],
        [summary_unique["published_down"]["candia_bonf_up_n"],
         summary_unique["published_down"]["n_matched"] - summary_unique["published_down"]["candia_bonf_up_n"]],
    ])

    # Cross-study correlations (both n = 400 and strict 1:1 n = 397; both Spearman & Pearson intra-CTRL)
    rho_400_s, p_400_s = stats.spearmanr(u_noci["ctrl_hemo_spearman_r"], u_noci["candia_H_mean"])
    rho_397_s, p_397_s = stats.spearmanr(u_strict["ctrl_hemo_spearman_r"], u_strict["candia_H_mean"])
    rho_397_p, p_397_p = stats.spearmanr(u_strict["ctrl_hemo_pearson_r"], u_strict["candia_H_mean"])
    rho_diff_400, p_diff_400 = stats.spearmanr(u_noci["median_diff_aff_minus_ctrl"], u_noci["candia_H_mean"])

    # 4. INDEPENDENT 397-PROTEIN LABEL-FREE CANDIA WEIGHTED SCORE (no case labels used for selection/weights)
    strict_cols = u_strict["col_idx"].values
    w_H = u_strict["candia_H_mean"].values.astype(float)
    w_FT = u_strict["candia_FT_mean"].values.astype(float)

    sub_mat = mat[:, strict_cols].copy()
    # Standardize each assay across all 352 participants (ddof=0 or ddof=1 identical up to const factor)
    col_mean = np.nanmean(sub_mat, axis=0)
    col_std = np.nanstd(sub_mat, axis=0, ddof=1)
    z_sub = (sub_mat - col_mean) / np.where(col_std > 0, col_std, 1.0)
    n_missing_z = int(np.isnan(z_sub).sum())
    z_sub = np.where(np.isfinite(z_sub), z_sub, 0.0)

    candia_w_score = (z_sub @ w_H) / np.sum(np.abs(w_H))
    candia_ft_score = (z_sub @ w_FT) / np.sum(np.abs(w_FT))
    pmeta["candia_w397"] = candia_w_score
    pmeta["candia_ft397"] = candia_ft_score

    rho_scores_ctrl, p_scores_ctrl = stats.spearmanr(
        pmeta.loc[ctrl_mask, "hemo_idx"], pmeta.loc[ctrl_mask, "candia_w397"]
    )

    def compare_groups(df_sub, g1_mask, g0_mask, col):
        v1 = df_sub.loc[g1_mask, col].values
        v0 = df_sub.loc[g0_mask, col].values
        y = np.concatenate([v1, v0])
        x = np.concatenate([np.ones(len(v1)), np.zeros(len(v0))])
        fit = ols_hc3(y, np.column_stack([np.ones(len(y)), x]))
        mw_p = float(stats.mannwhitneyu(v1, v0, alternative="two-sided").pvalue)
        return {
            "n1": int(len(v1)),
            "n0": int(len(v0)),
            "hedges_g": round(hedges_g(v1, v0), 4),
            "mean_diff": round(float(fit["beta"][1]), 4),
            "hc3_se": round(float(fit["se"][1]), 4),
            "hc3_ci_lo": round(float(fit["ci_lo"][1]), 4),
            "hc3_ci_hi": round(float(fit["ci_hi"][1]), 4),
            "hc3_p": float(fit["p"][1]),
            "mw_p": mw_p,
        }

    m_ctrl = pmeta["group"] == "CTRL_ITA"
    m_all_case = pmeta["is_case"] == 1
    m_ita_case = pmeta["group"] == "CASE_ITA"
    m_usa_case = pmeta["group"] == "CASE_USA"

    score_comparisons = {}
    for label, g1, g0 in [
        ("all_cases_vs_controls", m_all_case, m_ctrl),
        ("italy_cases_vs_controls", m_ita_case, m_ctrl),
        ("us_cases_vs_controls", m_usa_case, m_ctrl),
        ("us_vs_italy_cases", m_usa_case, m_ita_case),
    ]:
        score_comparisons[label] = {
            "three_marker_index": compare_groups(pmeta, g1, g0, "hemo_idx"),
            "candia_397_weighted": compare_groups(pmeta, g1, g0, "candia_w397"),
            "candia_397_ft": compare_groups(pmeta, g1, g0, "candia_ft397"),
        }

    # Pooled 397-protein score adjusted for 3-marker index (HC3)
    fit_w_adj3 = ols_hc3(
        pmeta["candia_w397"].values,
        np.column_stack([np.ones(len(pmeta)), pmeta["is_case"].values, pmeta["hemo_idx"].values]),
    )

    # Plate-adjusted sensitivity in QC-passing unrelated probands vs. QC-passing controls (143 vs 169)
    qc_prob = pmeta[pmeta["qc_all_pass"] & ((pmeta["is_case"] == 0) | pmeta["is_proband"])].copy()
    plate_dummies_p = pd.get_dummies(qc_prob["plate"], drop_first=True, dtype=float).values
    X_qc_prob = np.column_stack([np.ones(len(qc_prob)), qc_prob["is_case"].values, plate_dummies_p])
    fit_qc_prob_plate = ols_hc3(qc_prob["candia_w397"].values, X_qc_prob)
    X_qc_prob_adj3 = np.column_stack([np.ones(len(qc_prob)), qc_prob["is_case"].values, qc_prob["hemo_idx"].values, plate_dummies_p])
    fit_qc_prob_plate_adj3 = ols_hc3(qc_prob["candia_w397"].values, X_qc_prob_adj3)

    # Mathematical decomposition of the 397-protein externally weighted score case-control difference
    case_mask_bool = (pmeta["is_case"] == 1).values
    ctrl_mask_bool = (pmeta["is_case"] == 0).values
    per_prot_diff = (z_sub[case_mask_bool].mean(axis=0) - z_sub[ctrl_mask_bool].mean(axis=0)) * w_H / np.sum(np.abs(w_H))
    total_w_diff = float(np.sum(per_prot_diff))
    us_sig_s = (u_strict["Results"].str.lower() == "significant") & (u_strict["median_diff_aff_minus_ctrl"] > 0)
    is_41 = (us_sig_s & u_strict["candia_sig_bonf_up"]).values
    is_4 = (us_sig_s & (~u_strict["candia_sig_bonf_up"])).values
    is_352 = (~us_sig_s).values
    score_decomp = {
        "total_case_ctrl_diff": round(total_w_diff, 5),
        "matched_41_exp_increases": {
            "n_proteins": int(is_41.sum()),
            "pct_of_abs_weights": round(100.0 * float(np.sum(np.abs(w_H[is_41])) / np.sum(np.abs(w_H))), 2),
            "contribution_to_diff": round(float(np.sum(per_prot_diff[is_41])), 5),
            "pct_of_net_diff": round(100.0 * float(np.sum(per_prot_diff[is_41]) / total_w_diff), 2),
        },
        "other_4_published_increases": {
            "n_proteins": int(is_4.sum()),
            "pct_of_abs_weights": round(100.0 * float(np.sum(np.abs(w_H[is_4])) / np.sum(np.abs(w_H))), 2),
            "contribution_to_diff": round(float(np.sum(per_prot_diff[is_4])), 5),
            "pct_of_net_diff": round(100.0 * float(np.sum(per_prot_diff[is_4]) / total_w_diff), 2),
        },
        "remaining_352_proteins": {
            "n_proteins": int(is_352.sum()),
            "pct_of_abs_weights": round(100.0 * float(np.sum(np.abs(w_H[is_352])) / np.sum(np.abs(w_H))), 2),
            "contribution_to_diff": round(float(np.sum(per_prot_diff[is_352])), 5),
            "pct_of_net_diff": round(100.0 * float(np.sum(per_prot_diff[is_352]) / total_w_diff), 2),
        },
    }

    # Direct US vs. Italy cases adjusted for age, sex, and diagnosis (hEDS vs HSD)
    cases_only = pmeta[pmeta["is_case"] == 1].copy()
    cases_only["is_usa"] = (cases_only["site"] == "USA").astype(float)
    cases_only["is_female"] = (cases_only["sex"] == "F").astype(float)
    cases_only["is_heds"] = (cases_only["dx"] == "hEDS").astype(float)
    c_ok = cases_only[cases_only["age"].notna() & cases_only["sex"].isin(["F", "M"])].copy()
    X_us_adj = np.column_stack([np.ones(len(c_ok)), c_ok["is_usa"].values, c_ok["age"].values, c_ok["is_female"].values, c_ok["is_heds"].values])
    fit_us_ita_3m_adj = ols_hc3(c_ok["hemo_idx"].values, X_us_adj)
    fit_us_ita_397_adj = ols_hc3(c_ok["candia_w397"].values, X_us_adj)

    n_probands = int(pmeta["is_proband"].sum())
    n_probands_qc = int((pmeta["is_proband"] & pmeta["qc_all_pass"]).sum())
    n_ctrls_qc = int(((pmeta["is_case"] == 0) & pmeta["qc_all_pass"]).sum())
    n_usa_female = int(((pmeta["site"] == "USA") & (pmeta["sex"] == "F")).sum())

    # 5. EXACT 424-ASSAY (and 421-ASSAY excl. index) HC3 OLS MODELS (Pooled, Italy, QC-Probands+Plate, Italy QC-Probands+Plate)
    def run_424_ols(mask_sub: np.ndarray, adjust_hemo: bool, adjust_plate: bool = False):
        sub_p = pmeta.loc[mask_sub].reset_index(drop=True)
        x_case = sub_p["is_case"].values.astype(float)
        x_hemo = sub_p["hemo_idx"].values.astype(float)
        cols_X = [np.ones(len(sub_p)), x_case]
        if adjust_hemo:
            cols_X.append(x_hemo)
        if adjust_plate:
            p_dum = pd.get_dummies(sub_p["plate"], drop_first=True, dtype=float).values
            if p_dum.shape[1] > 0:
                cols_X.append(p_dum)
        X_full = np.column_stack(cols_X)
        rows_out = []
        for _, r in cinq.iterrows():
            y = mat[mask_sub, int(r["col_idx"])]
            fit = ols_hc3(y, X_full)
            rows_out.append({
                "gene": r["Official Protein symbol"],
                "assay": r["Assay"],
                "uniprot": r["UniProt ID"],
                "olink_id": r["Olink ID"],
                "beta": float(fit["beta"][1]),
                "se": float(fit["se"][1]),
                "ci_lo": float(fit["ci_lo"][1]),
                "ci_hi": float(fit["ci_hi"][1]),
                "p": float(fit["p"][1]),
                "n": int(fit["n"]),
            })
        df_o = pd.DataFrame(rows_out)
        df_o["q_424"] = bh_fdr(df_o["p"].values)
        # Also compute 421-assay FDR excluding the 3 index markers (CA1, CA2, BLVRB) to remove self-adjustment concern
        non_idx = ~df_o["uniprot"].isin(HEMOLYSIS_INDEX_UNIPROTS)
        q421 = np.full(len(df_o), np.nan)
        q421[non_idx] = bh_fdr(df_o.loc[non_idx, "p"].values)
        df_o["q_421"] = q421
        df_o = df_o.sort_values("p").reset_index(drop=True)
        return df_o

    mask_all = np.ones(len(pmeta), dtype=bool)
    mask_ita = (pmeta["site"] == "ITA").values  # 88 ITA cases + 176 ITA controls = 264
    mask_qc_prob = (pmeta["qc_all_pass"] & ((pmeta["is_case"] == 0) | pmeta["is_proband"])).values
    mask_ita_qc_prob = mask_ita & mask_qc_prob

    ols_pool_unadj = run_424_ols(mask_all, adjust_hemo=False)
    ols_pool_adj = run_424_ols(mask_all, adjust_hemo=True)
    ols_ita_unadj = run_424_ols(mask_ita, adjust_hemo=False)
    ols_ita_adj = run_424_ols(mask_ita, adjust_hemo=True)
    ols_qcp_unadj = run_424_ols(mask_qc_prob, adjust_hemo=False, adjust_plate=True)
    ols_qcp_adj = run_424_ols(mask_qc_prob, adjust_hemo=True, adjust_plate=True)
    ols_iqcp_unadj = run_424_ols(mask_ita_qc_prob, adjust_hemo=False, adjust_plate=True)
    ols_iqcp_adj = run_424_ols(mask_ita_qc_prob, adjust_hemo=True, adjust_plate=True)

    # Cinquina top-3 classifier proteins (MYOC, NUDT5, CLEC10A): unadjusted vs index-adjusted HC3
    top3_clf = []
    for g in ["MYOC", "NUDT5", "CLEC10A"]:
        ru = ols_pool_unadj[ols_pool_unadj["gene"] == g].iloc[0]
        ra = ols_pool_adj[ols_pool_adj["gene"] == g].iloc[0]
        rc = cinq[cinq["Official Protein symbol"] == g].iloc[0]
        atten_pct = 100.0 * (1.0 - (ra["beta"] / ru["beta"])) if ru["beta"] != 0 else np.nan
        top3_clf.append({
            "gene": g,
            "unadj_beta": round(float(ru["beta"]), 4),
            "unadj_q_424": float(ru["q_424"]),
            "adj_beta": round(float(ra["beta"]), 4),
            "adj_ci": [round(float(ra["ci_lo"]), 4), round(float(ra["ci_hi"]), 4)],
            "adj_p": float(ra["p"]),
            "adj_q_424": float(ra["q_424"]),
            "attenuation_pct": round(float(atten_pct), 1),
            "ctrl_pearson_r": round(float(rc["ctrl_hemo_pearson_r"]), 4),
        })

    # Extract key candidates from Candia & OLS models
    key_genes = ["MYOC", "CA14", "CLEC10A", "EGFL7", "COMP", "CA1", "CA2", "BLVRB"]
    key_summary = []
    for g in key_genes:
        c_row = u_all[u_all["Official Protein symbol"] == g]
        p_adj = ols_pool_adj[ols_pool_adj["gene"] == g].iloc[0]
        i_adj = ols_ita_adj[ols_ita_adj["gene"] == g].iloc[0]
        entry = {
            "gene": g,
            "pooled_hc3": {
                "beta": round(float(p_adj["beta"]), 4),
                "se": round(float(p_adj["se"]), 4),
                "ci_lo": round(float(p_adj["ci_lo"]), 4),
                "ci_hi": round(float(p_adj["ci_hi"]), 4),
                "p": float(p_adj["p"]),
                "q_424": float(p_adj["q_424"]),
            },
            "italy_only_hc3": {
                "beta": round(float(i_adj["beta"]), 4),
                "se": round(float(i_adj["se"]), 4),
                "ci_lo": round(float(i_adj["ci_lo"]), 4),
                "ci_hi": round(float(i_adj["ci_hi"]), 4),
                "p": float(i_adj["p"]),
                "q_424": float(i_adj["q_424"]),
            },
        }
        if len(c_row) > 0:
            r0 = c_row.iloc[0]
            entry["candia"] = {
                "uniprot": r0["UniProt ID"],
                "ctrl_pearson_r": round(float(r0["ctrl_hemo_pearson_r"]), 4),
                "ctrl_spearman_r": round(float(r0["ctrl_hemo_spearman_r"]), 4),
                "H_slope": round(float(r0["candia_H_mean"]), 4),
                "pval": float(r0["candia_pval_min"]),
                "padj": float(r0["candia_padj_min"]),
                "sig_bonf_up": bool(r0["candia_sig_bonf_up"]),
                "rbc_flag": bool(r0["candia_rbc_flag"]) if rbc_file_present else None,
            }
        key_summary.append(entry)

    result = {
        "sources": {
            "cinquina_2026": "Cinquina V, Carini G, Chiarelli N, et al. Clin Proteomics 2026;23(1):20; PMID: 41794655; PMC13081554",
            "candia_2025": "Candia J, Fantoni G, Moaddel R, et al. J Proteome Res 2025;24(5):2517-2528; PMID: 40249843; PMC12053949; OSF: 10.17605/OSF.IO/9RWSQ",
        },
        "cohort_counts_verified": {
            "total_participants": int(len(pmeta)),
            "controls_ita": int((pmeta["group"] == "CTRL_ITA").sum()),
            "cases_ita": int((pmeta["group"] == "CASE_ITA").sum()),
            "cases_usa": int((pmeta["group"] == "CASE_USA").sum()),
            "us_cases_female": n_usa_female,
            "unrelated_probands_total": n_probands,
            "unrelated_probands_qc_pass": n_probands_qc,
            "controls_qc_pass": n_ctrls_qc,
        },
        "pub69_intra_control_correlations": pub69_corr_counts,
        "matching": {
            "cinquina_qc_assays": 424,
            "candia_assays": int(len(candia)),
            "bonferroni_threshold": bonf_thresh,
            "matched_unique_uniprots_excl_index": int(len(u_noci)),
            "matched_strict_1to1_excl_index": int(len(u_strict)),
            "rbc_annotation_file_present": rbc_file_present,
            "missing_standardized_values_in_397_score": n_missing_z,
        },
        "group_enrichment_unique_uniprot": summary_unique,
        "enrichment_tests": {
            "pub_up_vs_other_pos_ratio_of_proportions": round(float(prop_ratio_vs_pos), 3),
            "pub_up_vs_other_pos_odds_ratio": round(float(or_bonf_vs_pos), 2),
            "pub_up_vs_other_pos_fisher_p_nominal": float(p_bonf_vs_pos),
            "pub_up_vs_pub_down_ratio_of_proportions": round(float(prop_ratio_vs_down), 2),
            "pub_up_vs_pub_down_odds_ratio": round(float(or_bonf_vs_down), 2),
            "pub_up_vs_pub_down_fisher_p_nominal": float(p_bonf_vs_down),
            "note": "Fisher p assumes exchangeable proteins; co-varying assays make nominal p anti-conservative.",
        },
        "cross_study_correlations": {
            "spearman_ctrl_r_vs_candia_H_n400": {"rho": round(float(rho_400_s), 4), "p": float(p_400_s), "n": int(len(u_noci))},
            "spearman_ctrl_r_vs_candia_H_n397_1to1": {"rho": round(float(rho_397_s), 4), "p": float(p_397_s), "n": int(len(u_strict))},
            "spearman_ctrl_pearson_r_vs_candia_H_n397_1to1": {"rho": round(float(rho_397_p), 4), "p": float(p_397_p), "n": int(len(u_strict))},
            "spearman_case_ctrl_diff_vs_candia_H_n400": {"rho": round(float(rho_diff_400), 4), "p": float(p_diff_400), "n": int(len(u_noci))},
        },
        "label_free_397_weighted_score": {
            "ctrl_spearman_rho_vs_3marker": round(float(rho_scores_ctrl), 4),
            "ctrl_spearman_p_vs_3marker": float(p_scores_ctrl),
            "group_comparisons": score_comparisons,
            "pooled_adjusted_for_3marker": {
                "beta": round(float(fit_w_adj3["beta"][1]), 4),
                "se": round(float(fit_w_adj3["se"][1]), 4),
                "ci_lo": round(float(fit_w_adj3["ci_lo"][1]), 4),
                "ci_hi": round(float(fit_w_adj3["ci_hi"][1]), 4),
                "p": float(fit_w_adj3["p"][1]),
            },
            "qc_pass_probands_plate_adjusted": {
                "n_probands": n_probands_qc,
                "n_controls": n_ctrls_qc,
                "beta": round(float(fit_qc_prob_plate["beta"][1]), 4),
                "se": round(float(fit_qc_prob_plate["se"][1]), 4),
                "ci_lo": round(float(fit_qc_prob_plate["ci_lo"][1]), 4),
                "ci_hi": round(float(fit_qc_prob_plate["ci_hi"][1]), 4),
                "p": float(fit_qc_prob_plate["p"][1]),
            },
            "qc_pass_probands_plate_and_3marker_adjusted": {
                "n_probands": n_probands_qc,
                "n_controls": n_ctrls_qc,
                "beta": round(float(fit_qc_prob_plate_adj3["beta"][1]), 4),
                "se": round(float(fit_qc_prob_plate_adj3["se"][1]), 4),
                "ci_lo": round(float(fit_qc_prob_plate_adj3["ci_lo"][1]), 4),
                "ci_hi": round(float(fit_qc_prob_plate_adj3["ci_hi"][1]), 4),
                "p": float(fit_qc_prob_plate_adj3["p"][1]),
            },
            "score_decomposition": score_decomp,
            "us_vs_italy_cases_age_sex_dx_adjusted": {
                "n": int(fit_us_ita_3m_adj["n"]),
                "three_marker_beta": round(float(fit_us_ita_3m_adj["beta"][1]), 4),
                "three_marker_ci": [round(float(fit_us_ita_3m_adj["ci_lo"][1]), 4), round(float(fit_us_ita_3m_adj["ci_hi"][1]), 4)],
                "three_marker_p": float(fit_us_ita_3m_adj["p"][1]),
                "weighted397_beta": round(float(fit_us_ita_397_adj["beta"][1]), 4),
                "weighted397_ci": [round(float(fit_us_ita_397_adj["ci_lo"][1]), 4), round(float(fit_us_ita_397_adj["ci_hi"][1]), 4)],
                "weighted397_p": float(fit_us_ita_397_adj["p"][1]),
            },
        },
        "hc3_ols_424_fdr_collapse": {
            "pooled_unadj_fdr_n": int((ols_pool_unadj["q_424"] < 0.05).sum()),
            "pooled_hemo_adj_fdr_n": int((ols_pool_adj["q_424"] < 0.05).sum()),
            "pooled_excl_3index_421_unadj_fdr_n": int((ols_pool_unadj["q_421"] < 0.05).sum()),
            "pooled_excl_3index_421_hemo_adj_fdr_n": int((ols_pool_adj["q_421"] < 0.05).sum()),
            "pooled_hemo_adj_survivors": ols_pool_adj[ols_pool_adj["q_424"] < 0.05][["gene", "beta", "se", "ci_lo", "ci_hi", "p", "q_424"]].to_dict(orient="records"),
            "italy_only_unadj_fdr_n": int((ols_ita_unadj["q_424"] < 0.05).sum()),
            "italy_only_hemo_adj_fdr_n": int((ols_ita_adj["q_424"] < 0.05).sum()),
            "italy_only_hemo_adj_top5": ols_ita_adj.head(5)[["gene", "beta", "se", "ci_lo", "ci_hi", "p", "q_424"]].to_dict(orient="records"),
            "qc_probands_plate_unadj_fdr_n": int((ols_qcp_unadj["q_424"] < 0.05).sum()),
            "qc_probands_plate_hemo_adj_fdr_n": int((ols_qcp_adj["q_424"] < 0.05).sum()),
            "qc_probands_plate_survivors": ols_qcp_adj[ols_qcp_adj["q_424"] < 0.05][["gene", "beta", "se", "ci_lo", "ci_hi", "p", "q_424"]].to_dict(orient="records"),
            "italy_qc_probands_plate_unadj_fdr_n": int((ols_iqcp_unadj["q_424"] < 0.05).sum()),
            "italy_qc_probands_plate_hemo_adj_fdr_n": int((ols_iqcp_adj["q_424"] < 0.05).sum()),
            "italy_qc_probands_plate_survivors": ols_iqcp_adj[ols_iqcp_adj["q_424"] < 0.05][["gene", "beta", "se", "ci_lo", "ci_hi", "p", "q_424"]].to_dict(orient="records"),
        },
        "cinquina_top3_classifier_proteins": top3_clf,
        "key_biomarkers": key_summary,
    }

    out_json.write_text(json.dumps(result, indent=2))
    print("=== V3 VERIFIED CANDIA EXPERIMENTAL VALIDATION & 397-PROTEIN SCORE ===")
    print(f"Participants: {len(pmeta)} (CTRL_ITA={int(m_ctrl.sum())}, CASE_ITA={int(m_ita_case.sum())}, CASE_USA={int(m_usa_case.sum())})")
    print(f"Pub69 intra-CTRL |Pearson r| >= 0.30: {pub69_corr_counts['pearson_abs_ge_030_total']} ({pub69_corr_counts['pearson_pos_ge_030']} pos, {pub69_corr_counts['pearson_neg_le_m030']} neg)")
    print(f"Pub69 intra-CTRL |Pearson r| >= 0.50: {pub69_corr_counts['pearson_abs_ge_050_total']} ({pub69_corr_counts['pearson_pos_ge_050']} pos, {pub69_corr_counts['pearson_neg_le_m050']} neg)")
    print(f"Candia Bonf match: PubUp {summary_unique['published_up']['candia_bonf_up_n']}/{summary_unique['published_up']['n_matched']} ({summary_unique['published_up']['candia_bonf_up_pct']}%, RBC_flag={summary_unique['published_up']['candia_bonf_up_with_rbc_flag']}/{summary_unique['published_up']['candia_bonf_up_n']}) vs OtherPos {summary_unique['other_positive']['candia_bonf_up_n']}/{summary_unique['other_positive']['n_matched']} ({summary_unique['other_positive']['candia_bonf_up_pct']}%) | Prop ratio = {prop_ratio_vs_pos:.2f}x | OR = {or_bonf_vs_pos:.2f}")
    print(f"Cross-study Spearman: n=400 rho={rho_400_s:.4f} | n=397 (1:1) rho={rho_397_s:.4f} | n=397 (Pearson-in-CTRL) rho={rho_397_p:.4f}")
    print(f"397-protein weighted score (missing Z={n_missing_z}): CTRL Spearman rho vs 3-marker = {rho_scores_ctrl:.4f}")
    for k, v in score_comparisons.items():
        m3 = v["three_marker_index"]
        w3 = v["candia_397_weighted"]
        print(f"  {k:25s}: 3-marker g={m3['hedges_g']:+.3f} (diff={m3['mean_diff']:+.3f}, 95%CI [{m3['hc3_ci_lo']:+.3f},{m3['hc3_ci_hi']:+.3f}], MW p={m3['mw_p']:.3g}) | 397-wt g={w3['hedges_g']:+.3f} (diff={w3['mean_diff']:+.3f}, 95%CI [{w3['hc3_ci_lo']:+.3f},{w3['hc3_ci_hi']:+.3f}])")
    print(f"  Pooled 397-wt adj for 3-marker: beta={fit_w_adj3['beta'][1]:+.3f} [{fit_w_adj3['ci_lo'][1]:+.3f}, {fit_w_adj3['ci_hi'][1]:+.3f}], p={fit_w_adj3['p'][1]:.3g}")
    print(f"  HC3 OLS 424-assay FDR (<0.05): Pooled {result['hc3_ols_424_fdr_collapse']['pooled_unadj_fdr_n']} -> {result['hc3_ols_424_fdr_collapse']['pooled_hemo_adj_fdr_n']} | Italy-only {result['hc3_ols_424_fdr_collapse']['italy_only_unadj_fdr_n']} -> {result['hc3_ols_424_fdr_collapse']['italy_only_hemo_adj_fdr_n']}")
    print("  Italy-only top 5 (HC3):", [(x["gene"], round(x["beta"], 3), f"{x['q_424']:.4g}") for x in result["hc3_ols_424_fdr_collapse"]["italy_only_hemo_adj_top5"]])
    print(f"Saved -> {out_json}")


if __name__ == "__main__":
    main()
