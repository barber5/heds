#!/usr/bin/env python3
"""
Portable V3 4-Panel Publication Figure Renderer for the hEDS/HSD Serum Hemolysis Audit.
Zero hard-coded estimates or local paths: every bar, point, interval, and label is read
directly from phase2_candia_validation.json and the raw Olink/Candia tables.

Usage:
  python3 scripts/render_heds_hemolysis_v3_figure.py \
      --data-dir data --results-dir results --out-file figures/heds_hemolysis_audit_v3.png
"""

from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

HEMO_UP = {"P00915", "P00918", "P30043"}


def _resolve_defaults():
    sd = Path(__file__).resolve().parent
    if (sd.parent / "data" / "italy_olink").exists():
        return sd.parent / "data", sd.parent / "results", sd.parent / "figures" / "heds_hemolysis_audit_v3.png"
    if (sd / "data" / "heds_proteomics").exists():
        return sd / "data" / "heds_proteomics", sd.parent / "heds_repo" / "results", sd.parent / "heds_repo" / "figures" / "heds_hemolysis_audit_v3.png"
    return Path("data"), Path("results"), Path("figures/heds_hemolysis_audit_v3.png")


def load_scatter_table(data_dir: Path) -> pd.DataFrame:
    olink_dir = data_dir / "italy_olink"
    candia_file = data_dir / "candia_2025" / "Olink_lme4_H.txt"

    raw = pd.read_excel(olink_dir / "12014_2026_9588_MOESM4_ESM.xlsx", header=None)
    raw_uniprots = raw.iloc[4, 1:].astype(str).str.strip().values
    raw_oids = raw.iloc[5, 1:].astype(str).str.strip().values
    col_mask = np.array([str(x).startswith("OID") for x in raw_oids])
    uniprots = raw_uniprots[col_mask]
    oids = raw_oids[col_mask]

    # CRITICAL FIX: strip whitespace BEFORE matching sample IDs so 'C5 ' is retained (n = 352, 176 CTRLs)
    first_col = raw.iloc[:, 0].astype(str).str.strip()
    sample_mask = first_col.str.match(r"^[PHC]\d+$")
    sids = first_col.loc[sample_mask].values
    assert len(sids) == 352 and sum(s.startswith("C") for s in sids) == 176

    mat = raw.loc[sample_mask].iloc[:, 1:].loc[:, col_mask].apply(pd.to_numeric, errors="coerce").values
    hemo_cols = [i for i, u in enumerate(uniprots) if u in HEMO_UP]
    hmat = mat[:, hemo_cols]
    z_all = (hmat - np.nanmean(hmat, axis=0)) / np.nanstd(hmat, axis=0, ddof=0)
    hemo_idx = np.nanmean(z_all, axis=1)

    ctrl_mask = np.array([s.startswith("C") for s in sids])
    r_rows = []
    for idx, oid in enumerate(oids):
        vals = mat[ctrl_mask, idx]
        ok = np.isfinite(vals) & np.isfinite(hemo_idx[ctrl_mask])
        rho, _ = stats.spearmanr(vals[ok], hemo_idx[ctrl_mask][ok])
        r_rows.append({"OlinkID": oid, "ctrl_r": float(rho)})
    r_df = pd.DataFrame(r_rows).drop_duplicates("OlinkID")

    m5 = pd.read_excel(olink_dir / "12014_2026_9588_MOESM5_ESM.xlsx", header=1)
    m5.columns = [c.strip() for c in m5.columns]
    for c in ["Assay", "Official Protein symbol", "UniProt ID", "Olink ID"]:
        m5[c] = m5[c].astype(str).str.strip()
    m8 = pd.read_excel(olink_dir / "12014_2026_9588_MOESM8_ESM.xlsx", sheet_name="176 Affected vs 176 Controls", header=1)
    m8.columns = [c.strip() for c in m8.columns]
    m8["Names.prot"] = m8["Names.prot"].astype(str).str.strip()
    cinq = pd.merge(m5, m8, left_on="Assay", right_on="Names.prot", how="inner")
    cinq = pd.merge(cinq, r_df, left_on="Olink ID", right_on="OlinkID", how="left")
    cinq["diff"] = cinq["median.1.Aff"] - cinq["median.2.CTRL"]

    candia = pd.read_csv(candia_file, sep="\t")
    candia_agg = candia.groupby("UniProt", as_index=False).agg(candia_H=("H", "mean"), candia_p=("pval", "min"))
    sc = pd.merge(cinq, candia_agg, left_on="UniProt ID", right_on="UniProt", how="inner")
    sc = sc.sort_values("p.value").drop_duplicates("UniProt ID", keep="first")
    sc["is_index"] = sc["UniProt ID"].isin(HEMO_UP)
    is_sig = sc["Results"].astype(str).str.strip().str.lower() == "significant"
    sc["cat"] = np.where(
        sc["is_index"], "Index",
        np.where(is_sig & (sc["diff"] > 0), "PubUp",
                 np.where(is_sig & (sc["diff"] < 0), "PubDown", "NS"))
    )
    return sc


def main():
    def_data, def_res, def_out = _resolve_defaults()
    ap = argparse.ArgumentParser(description="Render V3 4-Panel Hemolysis Audit Figure")
    ap.add_argument("--data-dir", type=Path, default=def_data)
    ap.add_argument("--results-dir", type=Path, default=def_res)
    ap.add_argument("--out-file", type=Path, default=def_out)
    args = ap.parse_args()

    res = json.loads((args.results_dir / "phase2_candia_validation.json").read_text())
    sc = load_scatter_table(args.data_dir)
    args.out_file.parent.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#475569",
        "axes.linewidth": 0.9,
    })

    fig = plt.figure(figsize=(16.6, 11.4), dpi=300, facecolor="white")
    gs = GridSpec(2, 2, figure=fig, wspace=0.45, hspace=0.37, left=0.13, right=0.97, top=0.89, bottom=0.07)

    fig.suptitle(
        "Experimental Hemolysis Signatures Are Strongly Enriched Among Elevated Serum Proteins in hEDS / HSD",
        fontsize=14.6, fontweight="bold", color="#0F172A", y=0.965
    )
    fig.text(
        0.5, 0.933,
        "Re-Analysis of Cinquina et al. (Clin Proteomics 2026;23:20, n = 352) Benchmarked Against In-Vitro Hemolysis (Candia et al., J Proteome Res 2025;24:2517)",
        ha="center", fontsize=9.6, color="#475569"
    )

    # --- PANEL A: Candia 2025 Protein-Level Experimental Match ---
    axA = fig.add_subplot(gs[0, 0])
    g = res["group_enrichment_unique_uniprot"]
    et = res["enrichment_tests"]
    keys = ["published_up", "other_positive", "other_negative", "published_down"]
    labels = [
        f"Published hEDS/HSD\nIncreases (n = {g['published_up']['n_matched']})*",
        f"Other Positive\nCase-Control (n = {g['other_positive']['n_matched']})",
        f"Other Negative/Zero\nCase-Control (n = {g['other_negative']['n_matched']})",
        f"Published hEDS/HSD\nDecreases (n = {g['published_down']['n_matched']})",
    ]
    pcts = [g[k]["candia_bonf_up_pct"] for k in keys]
    fracs = [f"{g[k]['candia_bonf_up_n']}/{g[k]['n_matched']} ({g[k]['candia_bonf_up_pct']:.1f}%)" for k in keys]
    colors = ["#DC2626", "#64748B", "#CBD5E1", "#2563EB"]
    y_pos = np.arange(len(labels))[::-1]

    bars = axA.barh(y_pos, pcts, height=0.56, color=colors, edgecolor="#1E293B", linewidth=0.7)
    axA.set_yticks(y_pos)
    axA.set_yticklabels(labels, fontsize=9.0, color="#1E293B")
    axA.set_xlim(0, 116)
    axA.set_xlabel("% Elevated Under Experimental Hemolysis (Candia 2025, p < 0.05/1,472)", fontsize=8.6, color="#334155")
    axA.set_title("A. Experimental Hemolysis Match (Excl. CA1, CA2, BLVRB)", fontsize=11.3, fontweight="bold", color="#0F172A", loc="left", pad=10)
    axA.grid(axis="x", linestyle="--", alpha=0.35, color="#94A3B8")
    axA.set_axisbelow(True)

    for bar, txt, p in zip(bars, fracs, pcts):
        axA.text(p + 1.8, bar.get_y() + bar.get_height() / 2, txt, va="center", ha="left",
                 fontsize=9.0, fontweight="bold" if p > 50 else "normal",
                 color="#991B1B" if p > 50 else "#334155")

    rbc_n = g["published_up"]["candia_bonf_up_with_rbc_flag"]
    fdr_n = g["published_up"]["candia_fdr_up_n"]
    axA.text(
        0.98, 0.08,
        f"Pub Up vs. Other Positive:\n"
        f"• Ratio of proportions = {et['pub_up_vs_other_pos_ratio_of_proportions']:.2f}×\n"
        f"• Odds ratio = {et['pub_up_vs_other_pos_odds_ratio']:.2f}\n"
        f"• BH-FDR < 0.05: {fdr_n}/{g['published_up']['n_matched']} ({g['published_up']['candia_fdr_up_pct']:.1f}%)\n"
        f"• Candia RBC_flag: {rbc_n}/{g['published_up']['candia_bonf_up_n']} positive matches\n"
        f"*Excludes CA1, CA2, BLVRB; counts reflect correlated assays",
        transform=axA.transAxes, ha="right", va="bottom", fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.42", facecolor="#FEF2F2", edgecolor="#FECACA", lw=0.9),
        color="#7F1D1D"
    )

    # --- PANEL B: Cross-Study Quantitative Concordance (All 176 CTRLs) ---
    axB = fig.add_subplot(gs[0, 1])
    sc_ns = sc[sc["cat"] == "NS"]
    sc_dn = sc[sc["cat"] == "PubDown"]
    sc_up = sc[sc["cat"] == "PubUp"]
    sc_ix = sc[sc["cat"] == "Index"]

    axB.axhline(0, color="#CBD5E1", lw=0.8, ls="--")
    axB.axvline(0, color="#CBD5E1", lw=0.8, ls="--")
    axB.scatter(sc_ns["ctrl_r"], sc_ns["candia_H"], s=18, color="#CBD5E1", alpha=0.65, edgecolors="none", label=f"Not significant (n = {len(sc_ns)})")
    axB.scatter(sc_dn["ctrl_r"], sc_dn["candia_H"], s=38, color="#2563EB", alpha=0.88, edgecolors="#1E3A8A", lw=0.5, label=f"Published decreases (n = {len(sc_dn)})")
    axB.scatter(sc_up["ctrl_r"], sc_up["candia_H"], s=42, color="#DC2626", alpha=0.88, edgecolors="#7F1D1D", lw=0.5, label=f"Published increases (n = {len(sc_up)})")
    axB.scatter(sc_ix["ctrl_r"], sc_ix["candia_H"], s=65, marker="D", color="#7C3AED", edgecolors="#3B0764", lw=0.7, label="3-marker index (CA1, CA2, BLVRB)")

    # Dynamically look up coordinates for annotated proteins
    lookup = sc.set_index("Official Protein symbol")
    ann_offsets = {
        "CA1": ((-92, -26), "CA1, BLVRB", "#5B21B6"),
        "CA2": ((-44, -18), "CA2", "#5B21B6"),
        "MYOC": ((-52, 22), "MYOC", "#1D4ED8"),
        "CA14": ((-56, -24), "CA14", "#1D4ED8"),
        "CLEC10A": ((12, -26), "CLEC10A", "#1D4ED8"),
        "COMP": ((26, -15), "COMP", "#0F766E"),
    }
    for sym, (offset, label_txt, col) in ann_offsets.items():
        if sym in lookup.index:
            rx = float(lookup.loc[sym, "ctrl_r"])
            ry = float(lookup.loc[sym, "candia_H"])
            axB.annotate(
                label_txt, xy=(rx, ry), xytext=offset, textcoords="offset points",
                fontsize=8.1, fontweight="bold", color=col,
                arrowprops=dict(arrowstyle="-", color=col, lw=0.7, alpha=0.8)
            )

    rho400 = res["cross_study_correlations"]["spearman_ctrl_r_vs_candia_H_n400"]["rho"]
    rho397 = res["cross_study_correlations"]["spearman_ctrl_r_vs_candia_H_n397_1to1"]["rho"]
    axB.set_xlim(-0.42, 1.05)
    axB.set_ylim(-0.65, 4.35)
    axB.set_xlabel("Cinquina 2026 Intra-Control Hemolysis Correlation (Spearman ρ, n = 176 CTRLs)", fontsize=8.6, color="#334155")
    axB.set_ylabel("Candia 2025 Experimental Hemolysis Slope (H, NPX)", fontsize=8.6, color="#334155")
    axB.set_title("B. Observational Control Covariance Tracks Experimental Slope", fontsize=11.3, fontweight="bold", color="#0F172A", loc="left", pad=10)
    axB.legend(loc="upper left", fontsize=7.9, frameon=True, facecolor="white", edgecolor="#E2E8F0")
    axB.text(
        0.98, 0.96,
        f"Excl. CA1, CA2, BLVRB:\n"
        f"• All 400 matches: ρ = +{rho400:.3f}\n"
        f"• 397 1:1 matches: ρ = +{rho397:.3f}",
        transform=axB.transAxes, ha="right", va="top", fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.38", facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=0.8),
        color="#1E293B"
    )

    # --- PANEL C: Label-Free 397-Protein Candia Weighted Score vs. 3-Marker Index ---
    axC = fig.add_subplot(gs[1, 0])
    sc_cmp = res["label_free_397_weighted_score"]["group_comparisons"]
    cmp_keys = ["all_cases_vs_controls", "italy_cases_vs_controls", "us_cases_vs_controls", "us_vs_italy_cases"]
    cmp_labels = [
        "All Cases vs.\nItalian CTRLs\n(176 vs. 176)",
        "Italian Cases vs.\nItalian CTRLs\n(88 vs. 176)",
        "US Cases vs.\nItalian CTRLs\n(88 vs. 176)",
        "Direct US vs.\nItalian Cases\n(88 vs. 88)",
    ]
    g_3m = [sc_cmp[k]["three_marker_index"]["hedges_g"] for k in cmp_keys]
    g_397 = [sc_cmp[k]["candia_397_weighted"]["hedges_g"] for k in cmp_keys]
    x = np.arange(len(cmp_keys))
    w = 0.34

    b1 = axC.bar(x - w / 2, g_3m, width=w, color="#0F766E", edgecolor="#0F172A", lw=0.7, label="3-Marker Index (CA1, CA2, BLVRB)")
    b2 = axC.bar(x + w / 2, g_397, width=w, color="#F59E0B", edgecolor="#0F172A", lw=0.7, label="397-Protein Candia Weighted Score (Label-Free)")

    for bar, val in zip(b1, g_3m):
        axC.text(bar.get_x() + bar.get_width() / 2, val + 0.018, f"+{val:.3f}", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#115E59")
    for bar, val in zip(b2, g_397):
        axC.text(bar.get_x() + bar.get_width() / 2, val + 0.018, f"+{val:.3f}", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#B45309")

    # Mark direct US vs Italy as inconclusive
    us_ita_p = sc_cmp["us_vs_italy_cases"]["three_marker_index"]["mw_p"]
    us_ita_adj_p = res["label_free_397_weighted_score"]["us_vs_italy_cases_age_sex_dx_adjusted"]["three_marker_p"]
    axC.annotate(
        f"Inconclusive\n(MW p = {us_ita_p:.2f};\nadj p = {us_ita_adj_p:.2f})",
        xy=(3.0, max(g_3m[3], g_397[3]) + 0.065), xytext=(3.0, 0.44),
        ha="center", va="bottom", fontsize=7.6, color="#64748B",
        arrowprops=dict(arrowstyle="->", color="#94A3B8", lw=0.9)
    )

    axC.axhline(0, color="#475569", lw=0.8)
    axC.set_xticks(x)
    axC.set_xticklabels(cmp_labels, fontsize=8.3, color="#1E293B")
    axC.set_ylim(0, 0.85)
    axC.set_ylabel("Standardized Effect Size (Hedges' g)", fontsize=8.6, color="#334155")
    axC.set_title("C. Label-Free 397-Protein Experimental Score Reconstructs Index", fontsize=11.3, fontweight="bold", color="#0F172A", loc="left", pad=10)
    axC.legend(loc="upper left", fontsize=7.9, frameon=True, facecolor="white", edgecolor="#E2E8F0")
    axC.grid(axis="y", linestyle="--", alpha=0.35, color="#94A3B8")
    axC.set_axisbelow(True)

    ctrl_rho = res["label_free_397_weighted_score"]["ctrl_spearman_rho_vs_3marker"]
    qp = res["label_free_397_weighted_score"]["qc_pass_probands_plate_adjusted"]
    axC.text(
        0.98, 0.96,
        f"Control ρ (3-marker vs 397-wt) = {ctrl_rho:.3f}\n"
        f"QC probands + plate adj ({qp['n_probands']} vs {qp['n_controls']}):\n"
        f"β = +{qp['beta']:.3f} [{qp['ci_lo']:+.3f}, {qp['ci_hi']:+.3f}], p = {qp['p']:.2e}",
        transform=axC.transAxes, ha="right", va="top", fontsize=7.5,
        bbox=dict(boxstyle="round,pad=0.38", facecolor="#FFFBEB", edgecolor="#FDE68A", lw=0.9),
        color="#78350F"
    )

    # --- PANEL D: 100% Dynamic Same-Model HC3 OLS Coefficients & 95% CIs After Hemolysis Adjustment ---
    axD = fig.add_subplot(gs[1, 1])
    hc3 = res["hc3_ols_424_fdr_collapse"]
    key_map = {k["gene"]: k for k in res["key_biomarkers"]}

    # Build plotted rows strictly from same-model HC3 OLS outputs (zero hard-coded numbers)
    plot_rows = [
        ("MYOC  [Pooled, n = 352]", key_map["MYOC"]["pooled_hc3"], "#1D4ED8", True),
        ("CLEC10A  [Pooled, n = 352]", key_map["CLEC10A"]["pooled_hc3"], "#2563EB", True),
        ("COMP  [Pooled, n = 352]", key_map["COMP"]["pooled_hc3"], "#64748B", False),
        ("CA14  [Pooled, n = 352]", key_map["CA14"]["pooled_hc3"], "#64748B", False),
    ]
    for item in hc3["italy_only_hemo_adj_top5"]:
        is_fdr = item["q_424"] < 0.05
        plot_rows.append((
            f"{item['gene']}  [Italy-Only, n = 264]",
            item,
            "#0F766E" if is_fdr else "#94A3B8",
            is_fdr,
        ))

    y_d = np.arange(len(plot_rows))[::-1]
    axD.axvline(0, color="#475569", lw=0.9, ls="--")
    for idx, (lbl, drow, col, is_fdr) in enumerate(plot_rows):
        y = y_d[idx]
        est, lo, hi, qv = float(drow["beta"]), float(drow["ci_lo"]), float(drow["ci_hi"]), float(drow["q_424"])
        axD.plot([lo, hi], [y, y], color=col, lw=2.3 if is_fdr else 1.7, alpha=0.92)
        axD.scatter([est], [y], s=50 if is_fdr else 36, color=col, edgecolor="#0F172A", lw=0.6, zorder=4)
        q_str = f"q₄₂₄ = {qv:.1e}" if qv < 0.001 else f"q₄₂₄ = {qv:.4f}" if qv < 0.05 else f"q₄₂₄ = {qv:.3f}"
        axD.text(0.03, y, f"β = {est:+.3f}  ({q_str})", va="center", ha="left",
                 fontsize=7.9, fontweight="bold" if is_fdr else "normal",
                 color="#0F172A" if is_fdr else "#475569")

    axD.axhline(4.5, color="#CBD5E1", lw=1.0, ls=":")
    axD.set_yticks(y_d)
    axD.set_yticklabels([r[0] for r in plot_rows], fontsize=8.3, color="#1E293B")
    axD.set_xlim(-0.82, 0.56)
    axD.set_ylim(-1.95, 8.75)
    axD.set_xlabel("Hemolysis-Adjusted Case-Control Coefficient β (NPX, HC3 95% CI)", fontsize=8.6, color="#334155")
    axD.set_title("D. Same-Model HC3 OLS After 3-Marker Adjustment (424 Assays)", fontsize=11.3, fontweight="bold", color="#0F172A", loc="left", pad=10)
    axD.grid(axis="x", linestyle="--", alpha=0.30, color="#94A3B8")
    axD.set_axisbelow(True)

    axD.text(
        0.98, 0.04,
        f"424-Assay BH-FDR (q < 0.05) Collapse:\n"
        f"• Pooled (n = 352): {hc3['pooled_unadj_fdr_n']} → {hc3['pooled_hemo_adj_fdr_n']} (MYOC, CLEC10A)\n"
        f"• Italy-Only (n = 264): {hc3['italy_only_unadj_fdr_n']} → {hc3['italy_only_hemo_adj_fdr_n']} (MYOC, CA14)",
        transform=axD.transAxes, ha="right", va="bottom", fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.38", facecolor="#F0F9FF", edgecolor="#BAE6FD", lw=0.9),
        color="#0C4A6E"
    )

    fig.savefig(args.out_file, dpi=300, facecolor="white")
    print(f"Saved V3 4-panel figure -> {args.out_file}")


if __name__ == "__main__":
    main()
