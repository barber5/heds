#!/usr/bin/env python3
"""
Independent Experimental Hemolysis Validation of Cinquina et al. (2026) Olink Serum DEPs
against Candia et al. (2025, J Proteome Res, PMID: 40249843, OSF: 10.17605/OSF.IO/9RWSQ).

Matches Cinquina et al. (2026) 424 QC-passed Olink Target 96 serum assays (MOESM5/MOESM8/MOESM4)
to Candia et al. (2025) experimentally induced in-vitro hemolysis linear mixed-effects results
(Olink_lme4_H.txt, 1,472 Olink Explore assays) by unique UniProt accession, excluding the three
erythrocyte hemolysis index markers (CA1, CA2, BLVRB) to prevent circularity.
"""

from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent
OLINK_DIR = ROOT / "data" / "heds_proteomics" / "italy_olink"
CANDIA_FILE = ROOT / "data" / "heds_proteomics" / "candia_2025" / "Olink_lme4_H.txt"
OUT_JSON = Path(
    "/Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75/scratch/heds/phase2_candia_validation.json"
)
OUT_JSON.parent.mkdir(parents=True, exist_ok=True)

HEMOLYSIS_INDEX_GENES = {"CA1", "CA2", "BLVRB"}
HEMOLYSIS_INDEX_UNIPROTS = {"P00915", "P00918", "P30043"}


def load_cinquina_intra_control_hemolysis_r() -> pd.DataFrame:
    """Compute intra-control Spearman correlation with (CA1, CA2, BLVRB) z-score index from MOESM4."""
    raw = pd.read_excel(OLINK_DIR / "12014_2026_9588_MOESM4_ESM.xlsx", header=None)
    # Row 3 has Assay names, Row 4 has Uniprot ID, Row 5 has OlinkID; rows 9+ include P/H/C samples
    raw_assays = raw.iloc[3, 1:].astype(str).str.strip().values
    raw_uniprots = raw.iloc[4, 1:].astype(str).str.strip().values
    raw_olink_ids = raw.iloc[5, 1:].astype(str).str.strip().values

    # Keep only valid Olink assay columns (OID...)
    col_mask = np.array([str(oid).startswith("OID") for oid in raw_olink_ids])
    assays = raw_assays[col_mask]
    uniprots = raw_uniprots[col_mask]
    olink_ids = raw_olink_ids[col_mask]

    # Find sample rows (P1..P88, H1..H88, C1..C176)
    sample_mask = raw.iloc[:, 0].astype(str).str.match(r"^[PHC]\d+$")
    samples = raw.loc[sample_mask].copy()
    sample_ids = samples.iloc[:, 0].astype(str).str.strip().values
    mat = samples.iloc[:, 1:].loc[:, col_mask].apply(pd.to_numeric, errors="coerce").values

    # Build DataFrame keyed by positional column index to stay safe against any duplicate OID
    meta = pd.DataFrame({"col_idx": np.arange(len(olink_ids)), "Assay": assays, "UniProt": uniprots, "OlinkID": olink_ids})
    ctrl_mask = np.array([s.startswith("C") for s in sample_ids])

    hemo_cols = meta.loc[meta["UniProt"].isin(HEMOLYSIS_INDEX_UNIPROTS), "col_idx"].tolist()
    assert len(hemo_cols) == 3, f"Expected 3 hemolysis markers, got {hemo_cols}"

    # Standardize across all 352 participants (matching run_heds_proteomics_audit.py)
    hemo_mat = mat[:, hemo_cols]
    z_all = (hemo_mat - np.nanmean(hemo_mat, axis=0)) / np.nanstd(hemo_mat, axis=0, ddof=0)
    hemo_idx_ctrl = np.nanmean(z_all[ctrl_mask, :], axis=1)

    rows = []
    for _, r in meta.iterrows():
        cidx = int(r["col_idx"])
        vals = mat[ctrl_mask, cidx]
        valid = (~np.isnan(vals)) & (~np.isnan(hemo_idx_ctrl))
        rho, pval = stats.spearmanr(vals[valid], hemo_idx_ctrl[valid])
        rows.append(
            {
                "OlinkID": r["OlinkID"],
                "Assay_MOESM4": r["Assay"],
                "UniProt": r["UniProt"],
                "ctrl_hemo_spearman_r": float(rho),
                "ctrl_hemo_spearman_p": float(pval),
            }
        )
    return pd.DataFrame(rows).drop_duplicates("OlinkID", keep="first")


def main():
    # 1. Load Cinquina MOESM5 (424 QC-passed assays with UniProt IDs)
    m5 = pd.read_excel(OLINK_DIR / "12014_2026_9588_MOESM5_ESM.xlsx", header=1)
    m5.columns = [c.strip() for c in m5.columns]
    m5["Assay"] = m5["Assay"].astype(str).str.strip()
    m5["Official Protein symbol"] = m5["Official Protein symbol"].astype(str).str.strip()
    m5["UniProt ID"] = m5["UniProt ID"].astype(str).str.strip()
    m5["Olink ID"] = m5["Olink ID"].astype(str).str.strip()
    assert len(m5) == 424, f"Expected 424 assays in MOESM5, got {len(m5)}"

    # 2. Load Cinquina MOESM8 (176 Affected vs 176 Controls)
    m8 = pd.read_excel(
        OLINK_DIR / "12014_2026_9588_MOESM8_ESM.xlsx",
        sheet_name="176 Affected vs 176 Controls",
        header=1,
    )
    m8.columns = [c.strip() for c in m8.columns]
    m8["Names.prot"] = m8["Names.prot"].astype(str).str.strip()
    m8["Official Gene symbol"] = m8["Official Gene symbol"].astype(str).str.strip()
    m8["Results"] = m8["Results"].astype(str).str.strip()
    assert len(m8) == 424, f"Expected 424 rows in MOESM8, got {len(m8)}"

    # Merge MOESM5 and MOESM8 on Assay == Names.prot
    cinq = pd.merge(m5, m8, left_on="Assay", right_on="Names.prot", how="inner")
    assert len(cinq) == 424, f"Merged MOESM5/MOESM8 count mismatch: {len(cinq)}"

    # Add intra-control hemolysis Spearman r from MOESM4
    ctrl_r = load_cinquina_intra_control_hemolysis_r()
    cinq = pd.merge(cinq, ctrl_r[["OlinkID", "ctrl_hemo_spearman_r", "ctrl_hemo_spearman_p"]],
                    left_on="Olink ID", right_on="OlinkID", how="left")

    # Compute case-control median difference (median.1.Aff - median.2.CTRL)
    cinq["median_diff_aff_minus_ctrl"] = cinq["median.1.Aff"] - cinq["median.2.CTRL"]

    # Verify published DEP counts in MOESM8
    pub_counts = cinq["Results"].value_counts().to_dict()
    print("Cinquina MOESM8 published Results counts:", pub_counts)

    # 3. Load Candia et al. (2025) Olink_lme4_H.txt (1,472 Olink Explore assays)
    candia = pd.read_csv(CANDIA_FILE, sep="\t")
    print(f"Loaded Candia Olink_lme4_H.txt: {len(candia)} assays, {candia['UniProt'].nunique()} unique UniProts")

    # Candia Bonferroni threshold: p < 0.05 / 1472 (exact threshold reported in Candia et al. 2025)
    bonf_thresh = 0.05 / len(candia)
    candia["candia_sig_bonf_up"] = (candia["H"] > 0) & (candia["pval"] < bonf_thresh)
    candia["candia_sig_fdr_up"] = (candia["H"] > 0) & (candia["padj"] < 0.05)

    # Check duplicates in Candia UniProt (multi-panel probes)
    dup_uniprots = candia[candia.duplicated("UniProt", keep=False)]["UniProt"].unique()
    print(f"Duplicate UniProt probes in Candia: {len(dup_uniprots)}")

    # Aggregate Candia by unique UniProt (strictly deterministic: median H, min pval, any/all sig check)
    # Also check strict 1:1 unique UniProt matching (excluding multi-panel UniProts) to see if counts differ
    candia_by_up = (
        candia.sort_values("pval")
        .groupby("UniProt", as_index=False)
        .agg(
            candia_n_probes=("OlinkID", "count"),
            candia_Assay=("Assay", "first"),
            candia_H_best=("H", "first"),
            candia_H_mean=("H", "mean"),
            candia_pval_min=("pval", "min"),
            candia_padj_min=("padj", "min"),
            candia_sig_bonf_up=("candia_sig_bonf_up", "any"),
            candia_sig_fdr_up=("candia_sig_fdr_up", "any"),
        )
    )

    # Match Cinquina to Candia by UniProt ID
    # Note: Check if any Cinquina assays have duplicate UniProts (e.g. CCL4 or multi-subunit assays with underscores)
    matched_all = pd.merge(cinq, candia_by_up, left_on="UniProt ID", right_on="UniProt", how="inner")
    # Deduplicate by UniProt ID in Cinquina if any repeat exists
    print(f"Matched Cinquina rows: {len(matched_all)}, unique UniProts: {matched_all['UniProt ID'].nunique()}")
    dup_cinq = matched_all[matched_all.duplicated("UniProt ID", keep=False)][["Assay", "Official Protein symbol", "UniProt ID", "Results"]]
    if len(dup_cinq) > 0:
        print("Duplicate UniProts in Cinquina matched set:\n", dup_cinq)

    # Exclude CA1, CA2, BLVRB to avoid circularity
    matched_noci = matched_all[~matched_all["UniProt ID"].isin(HEMOLYSIS_INDEX_UNIPROTS)].copy()
    print(f"Matched excluding CA1/CA2/BLVRB: {len(matched_noci)} assays ({matched_noci['UniProt ID'].nunique()} unique UniProts)")

    # Categorize published DEPs using MOESM8 'Results' == 'Significant' + sign of median difference
    is_sig = matched_noci["Results"].str.strip().str.lower() == "significant"
    is_pub_up = is_sig & (matched_noci["median_diff_aff_minus_ctrl"] > 0)
    is_pub_down = is_sig & (matched_noci["median_diff_aff_minus_ctrl"] < 0)
    is_other_pos = (~is_sig) & (matched_noci["median_diff_aff_minus_ctrl"] > 0)
    is_other_neg = (~is_sig) & (matched_noci["median_diff_aff_minus_ctrl"] <= 0)

    def summarize_group(df_sub, label):
        n = len(df_sub)
        n_bonf = int(df_sub["candia_sig_bonf_up"].sum())
        n_fdr = int(df_sub["candia_sig_fdr_up"].sum())
        med_H = float(df_sub["candia_H_mean"].median()) if n else None
        return {
            "label": label,
            "n_matched": n,
            "candia_bonf_up_n": n_bonf,
            "candia_bonf_up_pct": round(100.0 * n_bonf / n, 2) if n else None,
            "candia_fdr_up_n": n_fdr,
            "candia_fdr_up_pct": round(100.0 * n_fdr / n, 2) if n else None,
            "median_candia_H": round(med_H, 4) if med_H is not None else None,
        }

    # Unique UniProt deduplication (all 400 matched unique UniProts excl. CA1/CA2/BLVRB)
    u_noci = matched_noci.sort_values("p.value").drop_duplicates("UniProt ID", keep="first")
    u_sig = u_noci["Results"].str.strip().str.lower() == "significant"
    u_pub_up = u_noci[u_sig & (u_noci["median_diff_aff_minus_ctrl"] > 0)]
    u_pub_down = u_noci[u_sig & (u_noci["median_diff_aff_minus_ctrl"] < 0)]
    u_other_pos = u_noci[(~u_sig) & (u_noci["median_diff_aff_minus_ctrl"] > 0)]
    u_other_neg = u_noci[(~u_sig) & (u_noci["median_diff_aff_minus_ctrl"] <= 0)]

    # Strict 1:1 unique UniProt matching (excluding the 3 multi-panel Candia probes, n = 397)
    u_strict = u_noci[u_noci["candia_n_probes"] == 1].copy()
    us_sig = u_strict["Results"].str.strip().str.lower() == "significant"
    us_pub_up = u_strict[us_sig & (u_strict["median_diff_aff_minus_ctrl"] > 0)]
    us_pub_down = u_strict[us_sig & (u_strict["median_diff_aff_minus_ctrl"] < 0)]
    us_other_pos = u_strict[(~us_sig) & (u_strict["median_diff_aff_minus_ctrl"] > 0)]
    us_other_neg = u_strict[(~us_sig) & (u_strict["median_diff_aff_minus_ctrl"] <= 0)]

    summary_unique = {
        "published_up": summarize_group(u_pub_up, "Published hEDS/HSD increases (excl. CA1/CA2/BLVRB)"),
        "other_positive": summarize_group(u_other_pos, "Other proteins with positive case-control median difference"),
        "published_down": summarize_group(u_pub_down, "Published hEDS/HSD decreases"),
        "other_negative": summarize_group(u_other_neg, "Other proteins with negative/zero case-control median difference"),
    }
    summary_strict_1to1 = {
        "n_total": int(len(u_strict)),
        "published_up": summarize_group(us_pub_up, "Published hEDS/HSD increases (strict 1:1 UniProt, excl. CA1/CA2/BLVRB)"),
        "other_positive": summarize_group(us_other_pos, "Other proteins with positive median difference (strict 1:1)"),
        "published_down": summarize_group(us_pub_down, "Published hEDS/HSD decreases (strict 1:1)"),
        "other_negative": summarize_group(us_other_neg, "Other proteins with negative/zero median difference (strict 1:1)"),
    }

    # Fisher's exact tests (Bonferroni & FDR): Published Up vs Other Positive; Published Up vs All Non-Pub-Up
    # Unique UniProt level
    or_bonf_vs_pos, p_bonf_vs_pos = stats.fisher_exact([
        [summary_unique["published_up"]["candia_bonf_up_n"],
         summary_unique["published_up"]["n_matched"] - summary_unique["published_up"]["candia_bonf_up_n"]],
        [summary_unique["other_positive"]["candia_bonf_up_n"],
         summary_unique["other_positive"]["n_matched"] - summary_unique["other_positive"]["candia_bonf_up_n"]],
    ])
    or_fdr_vs_pos, p_fdr_vs_pos = stats.fisher_exact([
        [summary_unique["published_up"]["candia_fdr_up_n"],
         summary_unique["published_up"]["n_matched"] - summary_unique["published_up"]["candia_fdr_up_n"]],
        [summary_unique["other_positive"]["candia_fdr_up_n"],
         summary_unique["other_positive"]["n_matched"] - summary_unique["other_positive"]["candia_fdr_up_n"]],
    ])

    or_bonf_vs_down, p_bonf_vs_down = stats.fisher_exact([
        [summary_unique["published_up"]["candia_bonf_up_n"],
         summary_unique["published_up"]["n_matched"] - summary_unique["published_up"]["candia_bonf_up_n"]],
        [summary_unique["published_down"]["candia_bonf_up_n"],
         summary_unique["published_down"]["n_matched"] - summary_unique["published_down"]["candia_bonf_up_n"]],
    ])

    # Cross-study Spearman rank correlation: Cinquina intra-control hemolysis r vs Candia experimental H slope
    rho_r_H, p_r_H = stats.spearmanr(u_noci["ctrl_hemo_spearman_r"], u_noci["candia_H_mean"])
    # Also Spearman correlation between Cinquina case-control median diff and Candia experimental H slope
    rho_diff_H, p_diff_H = stats.spearmanr(u_noci["median_diff_aff_minus_ctrl"], u_noci["candia_H_mean"])

    # Inspect key candidate biomarkers in Candia experimental hemolysis dataset
    key_genes = ["MYOC", "CLEC10A", "CA14", "COMP", "THBS4", "CILP", "CHAD", "CRTAC1", "TNXB", "CA1", "CA2", "BLVRB"]
    key_rows = []
    for g in key_genes:
        sub = matched_all[matched_all["Official Protein symbol"] == g]
        if len(sub) == 0:
            sub = matched_all[matched_all["Assay"] == g]
        if len(sub) > 0:
            r0 = sub.iloc[0]
            key_rows.append({
                "gene": g,
                "UniProt": r0["UniProt ID"],
                "cinquina_result": r0["Results"],
                "cinquina_ctrl_hemo_r": round(float(r0["ctrl_hemo_spearman_r"]), 4),
                "candia_H_slope": round(float(r0["candia_H_mean"]), 4),
                "candia_pval": float(r0["candia_pval_min"]),
                "candia_padj": float(r0["candia_padj_min"]),
                "candia_sig_bonf_up": bool(r0["candia_sig_bonf_up"]),
                "candia_sig_fdr_up": bool(r0["candia_sig_fdr_up"]),
            })
        else:
            key_rows.append({"gene": g, "in_candia": False})

    # Print which published UP proteins were NOT matched in Candia or NOT sig in Candia
    pub_up_all = cinq[(cinq["Results"].str.strip().str.lower() == "significant") & (cinq["median_diff_aff_minus_ctrl"] > 0)]
    unmatched_pub_up = pub_up_all[~pub_up_all["UniProt ID"].isin(candia_by_up["UniProt"])][["Assay", "Official Protein symbol", "UniProt ID"]]
    non_sig_bonf_pub_up = u_pub_up[~u_pub_up["candia_sig_bonf_up"]][["Assay", "Official Protein symbol", "UniProt ID", "candia_H_mean", "candia_pval_min", "candia_padj_min"]]
    sig_bonf_pub_down = u_pub_down[u_pub_down["candia_sig_bonf_up"]][["Assay", "Official Protein symbol", "UniProt ID", "candia_H_mean", "candia_pval_min"]]

    result = {
        "source_candia": {
            "citation": "Candia J, Fantoni G, Moaddel R, et al. J Proteome Res 2025; PMID: 40249843; PMC12053949",
            "osf_doi": "10.17605/OSF.IO/9RWSQ",
            "file": "RESULTS/Olink_lme4_H.txt",
            "n_candia_assays": int(len(candia)),
            "bonferroni_threshold": bonf_thresh,
        },
        "matching": {
            "cinquina_qc_assays": 424,
            "matched_total_rows": int(len(matched_all)),
            "matched_unique_uniprots_excl_index": int(len(u_noci)),
            "matched_strict_1to1_excl_index": int(len(u_strict)),
            "excluded_index_markers": sorted(list(HEMOLYSIS_INDEX_GENES)),
        },
        "group_enrichment_unique_uniprot": summary_unique,
        "group_enrichment_strict_1to1_uniprot": summary_strict_1to1,
        "fisher_tests_unique_uniprot": {
            "pub_up_vs_other_pos_bonf": {"odds_ratio": round(float(or_bonf_vs_pos), 2), "p_value": float(p_bonf_vs_pos)},
            "pub_up_vs_other_pos_fdr": {"odds_ratio": round(float(or_fdr_vs_pos), 2), "p_value": float(p_fdr_vs_pos)},
            "pub_up_vs_pub_down_bonf": {"odds_ratio": round(float(or_bonf_vs_down), 2), "p_value": float(p_bonf_vs_down)},
        },
        "cross_study_correlations": {
            "ctrl_hemo_r_vs_candia_H": {"spearman_r": round(float(rho_r_H), 4), "p_value": float(p_r_H), "n": int(len(u_noci))},
            "case_ctrl_diff_vs_candia_H": {"spearman_r": round(float(rho_diff_H), 4), "p_value": float(p_diff_H), "n": int(len(u_noci))},
        },
        "key_biomarkers_in_candia": key_rows,
        "unmatched_published_up_proteins": unmatched_pub_up.to_dict(orient="records"),
        "published_up_not_bonf_sig_in_candia": non_sig_bonf_pub_up.to_dict(orient="records"),
        "published_down_bonf_sig_in_candia": sig_bonf_pub_down.to_dict(orient="records"),
    }

    OUT_JSON.write_text(json.dumps(result, indent=2))
    print("\n=== CANDIA ET AL. (2025) INDEPENDENT EXPERIMENTAL HEMOLYSIS VALIDATION ===")
    print(f"Matched unique UniProt proteins (excluding CA1, CA2, BLVRB): n = {len(u_noci)}")
    for k, v in summary_unique.items():
        print(f"  {v['label']}:")
        print(f"    Bonferroni (p < {bonf_thresh:.2e}): {v['candia_bonf_up_n']}/{v['n_matched']} ({v['candia_bonf_up_pct']}%) | FDR < 0.05: {v['candia_fdr_up_n']}/{v['n_matched']} ({v['candia_fdr_up_pct']}%) | median H = {v['median_candia_H']}")
    print(f"Fisher exact (Pub Up vs Other Pos, Bonferroni): OR = {or_bonf_vs_pos:.2f}, p = {p_bonf_vs_pos:.3e}")
    print(f"Fisher exact (Pub Up vs Other Pos, FDR < 0.05): OR = {or_fdr_vs_pos:.2f}, p = {p_fdr_vs_pos:.3e}")
    print(f"Fisher exact (Pub Up vs Pub Down, Bonferroni):  OR = {or_bonf_vs_down:.2f}, p = {p_bonf_vs_down:.3e}")
    print(f"Spearman (Cinquina intra-control hemo r vs Candia exp H): r = {rho_r_H:.4f}, p = {p_r_H:.3e} (n = {len(u_noci)})")
    print(f"Spearman (Cinquina Aff-CTRL median diff vs Candia exp H): r = {rho_diff_H:.4f}, p = {p_diff_H:.3e} (n = {len(u_noci)})")
    print("\nKey candidate biomarkers in Candia experimental hemolysis:")
    for kr in key_rows:
        print(" ", kr)
    print("\nPublished Up NOT Bonferroni-sig in Candia:")
    print(non_sig_bonf_pub_up.to_string(index=False))
    print(f"\nSaved JSON -> {OUT_JSON}")


if __name__ == "__main__":
    main()
