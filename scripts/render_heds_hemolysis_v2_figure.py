#!/usr/bin/env python3
"""
Render 4-panel publication figure for the focused V2 hEDS/HSD Serum Proteomics &
Experimental Hemolysis Audit (Cinquina et al. 2026 + Candia et al. 2025 + Griggs/Norris DIA-MS).
"""

from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

ROOT = Path(__file__).resolve().parent
OLINK_DIR = ROOT / "data" / "heds_proteomics" / "italy_olink"
CANDIA_FILE = ROOT / "data" / "heds_proteomics" / "candia_2025" / "Olink_lme4_H.txt"
ARTIFACT_DIR = Path("/Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75")
SCRATCH = ARTIFACT_DIR / "scratch" / "heds"
OUT_PNG = ARTIFACT_DIR / "heds_proteomics_hemolysis_audit_v2.png"

# Load precomputed validation JSONs
candia_json = json.loads((SCRATCH / "phase2_candia_validation.json").read_text())
p2_json = json.loads((SCRATCH / "phase2_proteomics_audit.json").read_text())


def load_scatter_and_hemo_groups():
    """Load exact per-protein (ctrl_r, candia_H, category) and per-participant hemolysis index by site."""
    raw = pd.read_excel(OLINK_DIR / "12014_2026_9588_MOESM4_ESM.xlsx", header=None)
    raw_assays = raw.iloc[3, 1:].astype(str).str.strip().values
    raw_uniprots = raw.iloc[4, 1:].astype(str).str.strip().values
    raw_oids = raw.iloc[5, 1:].astype(str).str.strip().values
    col_mask = np.array([str(x).startswith("OID") for x in raw_oids])
    uniprots = raw_uniprots[col_mask]
    oids = raw_oids[col_mask]

    sample_mask = raw.iloc[:, 0].astype(str).str.match(r"^[PHC]\d+$")
    samples = raw.loc[sample_mask].copy()
    sids = samples.iloc[:, 0].astype(str).str.strip().values
    mat = samples.iloc[:, 1:].loc[:, col_mask].apply(pd.to_numeric, errors="coerce").values

    hemo_up = {"P00915", "P00918", "P30043"}
    hemo_cols = [i for i, u in enumerate(uniprots) if u in hemo_up]
    hmat = mat[:, hemo_cols]
    z_all = (hmat - np.nanmean(hmat, axis=0)) / np.nanstd(hmat, axis=0, ddof=0)
    hemo_idx = np.nanmean(z_all, axis=1)

    # Site groups (verified: C1-176 = ITA CTRL; P1-44 & H1-44 = ITA Cases; P45-88 & H45-88 = USA Home-Draw Cases)
    groups = []
    for s in sids:
        num = int(s[1:])
        if s.startswith("C"):
            groups.append("CTRL_ITA")
        elif num <= 44:
            groups.append("CASE_ITA")
        else:
            groups.append("CASE_USA")
    hemo_df = pd.DataFrame({"sample": sids, "group": groups, "hemo_idx": hemo_idx})

    # Intra-control Spearman r
    from scipy import stats
    ctrl_mask = np.array([s.startswith("C") for s in sids])
    r_rows = []
    for idx, oid in enumerate(oids):
        vals = mat[ctrl_mask, idx]
        valid = (~np.isnan(vals)) & (~np.isnan(hemo_idx[ctrl_mask]))
        rho, _ = stats.spearmanr(vals[valid], hemo_idx[ctrl_mask][valid])
        r_rows.append({"OlinkID": oid, "ctrl_r": float(rho)})
    r_df = pd.DataFrame(r_rows).drop_duplicates("OlinkID")

    m5 = pd.read_excel(OLINK_DIR / "12014_2026_9588_MOESM5_ESM.xlsx", header=1)
    m5.columns = [c.strip() for c in m5.columns]
    m8 = pd.read_excel(OLINK_DIR / "12014_2026_9588_MOESM8_ESM.xlsx", sheet_name="176 Affected vs 176 Controls", header=1)
    m8.columns = [c.strip() for c in m8.columns]
    cinq = pd.merge(m5, m8, left_on="Assay", right_on="Names.prot", how="inner")
    cinq = pd.merge(cinq, r_df, left_on="Olink ID", right_on="OlinkID", how="left")
    cinq["diff"] = cinq["median.1.Aff"] - cinq["median.2.CTRL"]

    candia = pd.read_csv(CANDIA_FILE, sep="\t")
    candia_agg = candia.groupby("UniProt", as_index=False).agg(candia_H=("H", "mean"), candia_p=("pval", "min"))
    sc = pd.merge(cinq, candia_agg, left_on="UniProt ID", right_on="UniProt", how="inner")
    sc = sc.sort_values("p.value").drop_duplicates("UniProt ID", keep="first")
    sc["is_index"] = sc["UniProt ID"].isin(hemo_up)
    is_sig = sc["Results"].str.strip().str.lower() == "significant"
    sc["cat"] = np.where(
        sc["is_index"], "Index",
        np.where(is_sig & (sc["diff"] > 0), "PubUp",
                 np.where(is_sig & (sc["diff"] < 0), "PubDown", "NS"))
    )
    return sc, hemo_df


def main():
    sc, hemo_df = load_scatter_and_hemo_groups()

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#475569",
        "axes.linewidth": 0.9,
    })

    fig = plt.figure(figsize=(16.5, 11.4), dpi=300, facecolor="white")
    gs = GridSpec(2, 2, figure=fig, wspace=0.48, hspace=0.35, left=0.13, right=0.97, top=0.89, bottom=0.07)

    fig.suptitle(
        "Pre-Analytical Erythrocyte Hemolysis & Robust Serum Biomarkers in hEDS / HSD Proteomics",
        fontsize=15.5, fontweight="bold", color="#0F172A", y=0.965
    )
    fig.text(
        0.5, 0.933,
        "Independent Re-Analysis of Cinquina et al. (Clin Proteomics 2026, n = 352) Validated Against Experimental In-Vitro Hemolysis (Candia et al., J Proteome Res 2025) & Norris DIA-MS (PXD066022)",
        ha="center", fontsize=9.8, color="#475569"
    )

    # --- PANEL A: Candia et al. (2025) Experimental Hemolysis Enrichment ---
    axA = fig.add_subplot(gs[0, 0])
    g = candia_json["group_enrichment_unique_uniprot"]
    labels = [
        "Published hEDS/HSD\nIncreases (n = 45)*",
        "Other Positive\nCase-Control (n = 167)",
        "Other Negative/Zero\nCase-Control (n = 169)",
        "Published hEDS/HSD\nDecreases (n = 19)",
    ]
    keys = ["published_up", "other_positive", "other_negative", "published_down"]
    pcts = [g[k]["candia_bonf_up_pct"] for k in keys]
    fracs = [f"{g[k]['candia_bonf_up_n']}/{g[k]['n_matched']} ({g[k]['candia_bonf_up_pct']:.1f}%)" for k in keys]
    colors = ["#DC2626", "#94A3B8", "#CBD5E1", "#2563EB"]
    y_pos = np.arange(len(labels))[::-1]

    bars = axA.barh(y_pos, pcts, height=0.58, color=colors, edgecolor="#1E293B", linewidth=0.7)
    axA.set_yticks(y_pos)
    axA.set_yticklabels(labels, fontsize=9.2, color="#1E293B")
    axA.set_xlim(0, 114)
    axA.set_xlabel("% Significantly Elevated by Experimental Hemolysis (Candia 2025, Bonf. p < 3.4e-5)", fontsize=8.8, color="#334155")
    axA.set_title("A. Independent Experimental Hemolysis Match (Candia 2025)", fontsize=11.5, fontweight="bold", color="#0F172A", loc="left", pad=10)
    axA.grid(axis="x", linestyle="--", alpha=0.35, color="#94A3B8")
    axA.set_axisbelow(True)

    for bar, txt, p in zip(bars, fracs, pcts):
        axA.text(p + 1.8, bar.get_y() + bar.get_height() / 2, txt, va="center", ha="left",
                 fontsize=9.2, fontweight="bold" if p > 50 else "normal",
                 color="#991B1B" if p > 50 else "#334155")

    axA.text(
        0.98, 0.10,
        "Fisher's Exact Test (Pub Up vs Other Pos):\nOR = 41.6,  p = 6.4 × 10⁻¹⁹\n(FDR < 0.05: 42/45 = 93.3%)\n*Excludes CA1, CA2, BLVRB index markers",
        transform=axA.transAxes, ha="right", va="bottom", fontsize=8.2,
        bbox=dict(boxstyle="round,pad=0.45", facecolor="#FEF2F2", edgecolor="#FECACA", lw=0.9),
        color="#7F1D1D"
    )

    # --- PANEL B: Cross-Study Concordance (Intra-Control r vs Candia Experimental H) ---
    axB = fig.add_subplot(gs[0, 1])
    sc_ns = sc[sc["cat"] == "NS"]
    sc_dn = sc[sc["cat"] == "PubDown"]
    sc_up = sc[sc["cat"] == "PubUp"]
    sc_ix = sc[sc["cat"] == "Index"]

    axB.axhline(0, color="#CBD5E1", lw=0.8, ls="--")
    axB.axvline(0, color="#CBD5E1", lw=0.8, ls="--")
    axB.scatter(sc_ns["ctrl_r"], sc_ns["candia_H"], s=18, color="#CBD5E1", alpha=0.65, edgecolors="none", label="Not significant (n = 336)")
    axB.scatter(sc_dn["ctrl_r"], sc_dn["candia_H"], s=38, color="#2563EB", alpha=0.88, edgecolors="#1E3A8A", lw=0.5, label="Published decreases (n = 19)")
    axB.scatter(sc_up["ctrl_r"], sc_up["candia_H"], s=42, color="#DC2626", alpha=0.88, edgecolors="#7F1D1D", lw=0.5, label="Published increases (n = 45)")
    axB.scatter(sc_ix["ctrl_r"], sc_ix["candia_H"], s=65, marker="D", color="#7C3AED", edgecolors="#3B0764", lw=0.7, label="RBC index (CA1, CA2, BLVRB)")

    # Annotate key proteins cleanly
    ann_cfg = {
        "CA1, BLVRB": (0.935, 3.055, (-95, -24), "#5B21B6"),
        "CA2": (0.96, 1.19, (-46, -16), "#5B21B6"),
        "MYOC": (-0.055, 0.083, (-55, 22), "#1D4ED8"),
        "CA14": (-0.096, -0.011, (-60, -24), "#1D4ED8"),
        "CLEC10A": (-0.073, -0.072, (12, -26), "#1D4ED8"),
        "COMP": (0.060, -0.006, (28, -14), "#0F766E"),
    }
    for gene, (x, y, offset, col) in ann_cfg.items():
        axB.annotate(
            gene, xy=(x, y), xytext=offset, textcoords="offset points",
            fontsize=8.2, fontweight="bold", color=col,
            arrowprops=dict(arrowstyle="-", color=col, lw=0.7, alpha=0.8)
        )

    axB.set_xlim(-0.42, 1.05)
    axB.set_ylim(-0.65, 4.35)
    axB.set_xlabel("Cinquina 2026 Intra-Control Hemolysis Correlation (Spearman r, n = 176 CTRLs)", fontsize=8.8, color="#334155")
    axB.set_ylabel("Candia 2025 Experimental Hemolysis Slope (H, NPX)", fontsize=8.8, color="#334155")
    axB.set_title("B. Observational Covariance Matches Experimental Hemolysis", fontsize=11.5, fontweight="bold", color="#0F172A", loc="left", pad=10)
    axB.legend(loc="upper left", fontsize=8.0, frameon=True, facecolor="white", edgecolor="#E2E8F0")
    axB.text(
        0.98, 0.96,
        "Across 400 matched proteins\n(excl. CA1, CA2, BLVRB):\nSpearman r = +0.486\np = 4.8 × 10⁻²⁵",
        transform=axB.transAxes, ha="right", va="top", fontsize=8.2,
        bbox=dict(boxstyle="round,pad=0.4", facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=0.8),
        color="#1E293B"
    )

    # --- PANEL C: Site-Stratified Erythrocyte Hemolysis Index (Corrected Italy vs USA) ---
    axC = fig.add_subplot(gs[1, 0])
    order = ["CTRL_ITA", "CASE_ITA", "CASE_USA"]
    xlabels = [
        "Italian Controls\n(C1–C176, n = 176)\nHospital Phlebotomy",
        "Italian Cases\n(P1–44, H1–44; n = 88)\nHospital Phlebotomy",
        "USA Cases\n(P45–88, H45–88; n = 88)\nHome Blood Draws",
    ]
    g_colors = ["#64748B", "#EA580C", "#B91C1C"]
    data_list = [hemo_df.loc[hemo_df["group"] == k, "hemo_idx"].values for k in order]

    parts = axC.violinplot(data_list, positions=[0, 1, 2], widths=0.58, showmeans=False, showextrema=False)
    for pc, col in zip(parts["bodies"], g_colors):
        pc.set_facecolor(col)
        pc.set_alpha(0.24)
        pc.set_edgecolor(col)
        pc.set_linewidth(1.0)

    rng = np.random.default_rng(42)
    for idx, (vals, col) in enumerate(zip(data_list, g_colors)):
        jitter = rng.normal(0, 0.065, size=len(vals))
        axC.scatter(np.full(len(vals), idx) + jitter, vals, s=11, color=col, alpha=0.48, edgecolors="none")
        q25, med, q75 = np.percentile(vals, [25, 50, 75])
        axC.plot([idx, idx], [q25, q75], color="#0F172A", lw=2.2, zorder=4)
        axC.scatter([idx], [med], s=42, color="white", edgecolor="#0F172A", lw=1.6, zorder=5)

    axC.axhline(0, color="#94A3B8", lw=0.8, ls="--")
    axC.set_xticks([0, 1, 2])
    axC.set_xticklabels(xlabels, fontsize=8.6, color="#1E293B")
    axC.set_ylabel("Erythrocyte Hemolysis Index (Mean Z of CA1, CA2, BLVRB)", fontsize=8.8, color="#334155")
    axC.set_ylim(-2.65, 3.65)
    axC.set_title("C. Site & Collection Stratification of Hemolysis (All CTRLs Italian)", fontsize=11.5, fontweight="bold", color="#0F172A", loc="left", pad=10)

    # Compute exact Mann-Whitney p-values and Hedges' g directly from hemo_df
    from scipy import stats
    v_ctrl, v_ita, v_usa = data_list
    def hedges_g(a, b):
        na, nb = len(a), len(b)
        sp = np.sqrt(((na - 1) * np.var(a, ddof=1) + (nb - 1) * np.var(b, ddof=1)) / (na + nb - 2))
        j = 1.0 - 3.0 / (4.0 * (na + nb) - 9.0)
        return float(((np.mean(a) - np.mean(b)) / sp) * j)
    g_ita_c = hedges_g(v_ita, v_ctrl)
    p_ita_c = stats.mannwhitneyu(v_ita, v_ctrl, alternative="two-sided").pvalue
    g_usa_c = hedges_g(v_usa, v_ctrl)
    p_usa_c = stats.mannwhitneyu(v_usa, v_ctrl, alternative="two-sided").pvalue
    print(f"Panel C verified: ITA vs CTRL g={g_ita_c:.3f}, MW p={p_ita_c:.3e} | USA vs CTRL g={g_usa_c:.3f}, MW p={p_usa_c:.3e}")

    # Effect size brackets
    axC.annotate("", xy=(1, 2.55), xytext=(0, 2.55), arrowprops=dict(arrowstyle="<->", color="#EA580C", lw=1.1))
    axC.text(0.5, 2.66, f"g = +{g_ita_c:.3f} (p = {p_ita_c:.3g})", ha="center", va="bottom", fontsize=8.3, fontweight="bold", color="#C2410C")
    axC.annotate("", xy=(2, 3.12), xytext=(0, 3.12), arrowprops=dict(arrowstyle="<->", color="#B91C1C", lw=1.1))
    axC.text(1.0, 3.22, f"g = +{g_usa_c:.3f} (p = {p_usa_c:.2e})", ha="center", va="bottom", fontsize=8.3, fontweight="bold", color="#991B1B")

    axC.text(
        0.50, 0.03,
        "424-Assay BH-FDR Collapse (q < 0.05):\n65 Unadjusted → 2 Pooled (MYOC, CLEC10A) | 2 Italy-Only (MYOC, CA14)",
        transform=axC.transAxes, ha="center", va="bottom", fontsize=7.5, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.38", facecolor="#FFF7ED", edgecolor="#FED7AA", lw=0.9),
        color="#7C2D12"
    )

    # --- PANEL D: Robust Survivors (MYOC, CA14, CLEC10A), Exploratory hEDS vs HSD Subgroup & Norris DIA-MS ---
    axD = fig.add_subplot(gs[1, 1])
    # All values directly verified from run_heds_proteomics_audit.py & audit_olink_heds_vs_hsd.py (standardized g)
    rows = [
        ("MYOC (Pooled, Hemo-Adj)", -0.706, 0.110, "#1D4ED8", "q₄₂₄ = 1.1×10⁻⁸"),
        ("MYOC (Italy-Only, Hemo-Adj)", -0.782, 0.135, "#1D4ED8", "q₄₂₄ = 5.1×10⁻⁵"),
        ("CA14 (Italy-Only, Hemo-Adj)", -0.594, 0.133, "#2563EB", "q₄₂₄ = 0.0040"),
        ("CLEC10A (Pooled, Hemo-Adj)", -0.437, 0.108, "#3B82F6", "q₄₂₄ = 0.036"),
        ("COMP (hEDS vs HSD, Unadj.)", -0.494, 0.153, "#0D9488", "p = 0.0010"),
        ("COMP (hEDS vs HSD, Full-Adj.)", -0.490, 0.153, "#0F766E", "p = 0.0016 (q₄₂₄ = 0.22)"),
        ("COMP (hEDS vs HSD, Italy)", -0.560, 0.215, "#14B8A6", "p = 0.032"),
        ("COMP (hEDS vs HSD, USA)", -0.421, 0.214, "#5EEAD4", "p = 0.078"),
        ("6-Gene Score (hEDS vs HSD)", -0.471, 0.152, "#0F766E", "p = 0.0021 (AUC = 0.64)"),
        ("C8B (Norris DIA-MS, NoPlate2)", -1.104, 0.295, "#7C3AED", "adj q = 0.031"),
        ("PON1 (Norris DIA-MS, NoPlate2)", +1.150, 0.296, "#7C3AED", "adj q = 0.031"),
    ]
    y_d = np.arange(len(rows))[::-1]
    axD.axvline(0, color="#64748B", lw=0.9, ls="--")
    for idx, (lbl, est, se, col, tag) in enumerate(rows):
        y = y_d[idx]
        ci_lo, ci_hi = est - 1.96 * se, est + 1.96 * se
        axD.plot([ci_lo, ci_hi], [y, y], color=col, lw=2.1, alpha=0.9)
        axD.scatter([est], [y], s=44, color=col, edgecolor="#0F172A", lw=0.6, zorder=4)
        if est < 0:
            axD.text(0.06, y, tag, va="center", ha="left", fontsize=7.9, color="#1E293B")
        else:
            axD.text(-0.06, y, tag, va="center", ha="right", fontsize=7.9, color="#1E293B")

    # Section separators
    axD.axhline(6.5, color="#E2E8F0", lw=1.0, ls=":")
    axD.axhline(1.5, color="#E2E8F0", lw=1.0, ls=":")

    axD.set_yticks(y_d)
    axD.set_yticklabels([r[0] for r in rows], fontsize=8.0, color="#1E293B")
    axD.set_xlim(-1.82, 1.88)
    axD.set_xlabel("Standardized Effect Size (Hedges' g, 95% CI; Negative = Lower in Cases / hEDS)", fontsize=8.8, color="#334155")
    axD.set_title("D. Hemolysis-Immune Survivors, Exploratory Subgroup & DIA-MS", fontsize=11.5, fontweight="bold", color="#0F172A", loc="left", pad=10)
    axD.grid(axis="x", linestyle="--", alpha=0.30, color="#94A3B8")
    axD.set_axisbelow(True)

    fig.savefig(OUT_PNG, dpi=300, facecolor="white")
    print(f"Saved 4-panel V2 figure -> {OUT_PNG}")


if __name__ == "__main__":
    main()
