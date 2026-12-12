#!/usr/bin/env python3
"""
Render Publication-Grade Phase 2 hEDS Serum Proteomics & Dermal Fibroblast Multi-Omics Plate
Outputs:
  /Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75/heds_phase2_proteomics_atlas.png
"""

import json
import math
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from matplotlib.colors import TwoSlopeNorm

SCRATCH = "/Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75/scratch/heds"
OUT_PNG = "/Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75/heds_phase2_proteomics_atlas.png"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.3,
    "axes.titlesize": 11.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "#FFFFFF",
    "axes.facecolor": "#FFFFFF",
})

def main():
    audit = json.load(open(os.path.join(SCRATCH, "phase2_proteomics_audit.json")))
    odf = pd.DataFrame(audit["olink_proteins"])
    ms_full = pd.DataFrame(audit["norris_full_proteins"]).drop_duplicates("gene").set_index("gene")
    ms_nop2 = pd.DataFrame(audit["norris_noplate2_proteins"]).drop_duplicates("gene").set_index("gene")
    shared = pd.DataFrame(audit["shared_reconciliation"]["rows"])

    fig = plt.figure(figsize=(22, 14.8), dpi=220)
    gs = gridspec.GridSpec(
        2, 2,
        height_ratios=[1.02, 1.04],
        width_ratios=[1.06, 1.06],
        hspace=0.31, wspace=0.26,
        left=0.090, right=0.968, top=0.90, bottom=0.068
    )

    fig.suptitle(
        "Hypermobile EDS & HSD — Phase 2 Cross-Continent Serum Proteomics & Dermal Fibroblast Multi-Omics Audit",
        fontsize=15.8, fontweight="bold", y=0.968, color="#0F172A"
    )
    fig.text(
        0.5, 0.930,
        "US Norris Lab Unbiased DIA-MS (PXD062941; 35 hEDS vs 32 Ctrl & NoPlate2 26 vs 27)  ×  Italy+USA Ritelli–Colombi Olink PEA (n = 352; 88 hEDS + 88 HSD + 176 Ctrl)\n"
        "×  Dermal Fibroblast RNA-seq (GSE218012; n = 80 donors, 952 DEGs) & 2026 miRNome (GSE341764)  |  Pre-Analytical Hemolysis Forensic Control",
        ha="center", fontsize=8.9, color="#475569", linespacing=1.35
    )

    # =========================================================================
    # PANEL A: OLINK n=352 HEMOLYSIS COLLAPSE AUDIT
    # =========================================================================
    axA = fig.add_subplot(gs[0, 0])
    odf["x_unadj"] = -np.log10(np.clip(odf["ols_p_unadj"].astype(float), 1e-12, 1.0))
    odf["y_adj"] = -np.log10(np.clip(odf["ols_p_hemo_adj"].astype(float), 1e-12, 1.0))
    odf["abs_rh"] = odf["r_hemo_ctrl"].astype(float).abs()

    # Reference zones
    axA.plot([0, 11.5], [0, 11.5], color="#94A3B8", ls="--", lw=1.0, alpha=0.8, zorder=1)
    # Approximate BH-FDR 0.05 lines
    unadj_fdr_p = odf.loc[odf["ols_q_unadj"] < 0.05, "ols_p_unadj"].max()
    adj_fdr_p = odf.loc[odf["ols_q_hemo_adj"] < 0.05, "ols_p_hemo_adj"].max()
    axA.axvline(-math.log10(unadj_fdr_p), color="#64748B", ls=":", lw=1.0, alpha=0.8)
    axA.axhline(-math.log10(adj_fdr_p), color="#DC2626", ls=":", lw=1.1, alpha=0.85)
    axA.fill_between([-0.2, 11.8], -math.log10(adj_fdr_p), 11.8, color="#DCFCE7", alpha=0.22, zorder=0)
    axA.fill_betweenx([-0.2, -math.log10(adj_fdr_p)], -math.log10(unadj_fdr_p), 11.8, color="#FEE2E2", alpha=0.28, zorder=0)

    sc = axA.scatter(
        odf["x_unadj"], odf["y_adj"],
        c=odf["abs_rh"], cmap="plasma_r", vmin=0.0, vmax=0.90,
        s=np.where(odf["in_pub69"], 46, 18),
        alpha=np.where(odf["in_pub69"], 0.90, 0.45),
        edgecolor=np.where(odf["in_pub69"], "#0F172A", "none"),
        linewidth=0.6, zorder=4
    )
    cbar = plt.colorbar(sc, ax=axA, fraction=0.038, pad=0.02)
    cbar.set_label("|r| with Hemolysis Index\n(CA1+CA2+BLVRB in CTRL)", fontsize=8.0)
    cbar.ax.tick_params(labelsize=7.5)

    # Annotate key survivors and key collapsed hemolysis artifacts
    lbl_A = {
        "MYOC": (-0.2, -0.85, "right", "#065F46"),
        "CLEC10A": (0.25, 0.55, "left", "#065F46"),
        "COMP": (0.25, 0.25, "left", "#065F46"),
        "CA14": (0.25, -0.35, "left", "#065F46"),
        "TNNI3": (-0.25, -0.35, "right", "#065F46"),
        "SMOC2": (-0.25, 0.55, "right", "#065F46"),
        "MIF": (0.25, 0.35, "left", "#991B1B"),
        "NUDT5": (0.20, 0.35, "left", "#991B1B"),
        "CA2": (0.25, -0.42, "left", "#991B1B"),
        "CA1": (0.20, -0.95, "left", "#991B1B"),
        "MAP4K5": (0.20, 0.85, "left", "#991B1B"),
        "PARK7": (0.35, -0.25, "left", "#991B1B"),
        "FOXO1": (-0.25, 0.35, "right", "#991B1B"),
        "SMAD1": (-0.30, 0.45, "right", "#991B1B"),
    }
    odf_dedup = odf.sort_values("ols_p_unadj").drop_duplicates("gene").set_index("gene")
    for g, (dx, dy, ha, col) in lbl_A.items():
        if g not in odf_dedup.index:
            continue
        r = odf_dedup.loc[g]
        x, y = float(r["x_unadj"]), float(r["y_adj"])
        axA.annotate(
            g, xy=(x, y), xytext=(x + dx, y + dy),
            fontsize=7.8, fontweight="bold", color=col, ha=ha, va="center",
            arrowprops=dict(arrowstyle="-", color=col, lw=0.65, alpha=0.75), zorder=7
        )

    axA.text(11.3, -math.log10(adj_fdr_p) + 0.18, "Hemolysis-Adj BH-FDR < 0.05 (2/65 survive)", ha="right", fontsize=7.8, color="#B91C1C", fontweight="bold")
    axA.text(8.8, 0.28, "63/65 OLS DEPs collapse\nafter CA1+CA2+BLVRB adj.", ha="center", fontsize=8.0, color="#991B1B",
             bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#FCA5A5", alpha=0.9))
    axA.text(2.7, 9.5, "Hemolysis-independent\nsurvivors (r_hemo ≈ 0)", ha="left", fontsize=8.0, color="#065F46",
             bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#6EE7B7", alpha=0.9))

    axA.set_xlim(-0.2, 11.6)
    axA.set_ylim(-0.3, 11.6)
    axA.set_xlabel("Unadjusted Olink Affected vs. Control  −log₁₀(P)")
    axA.set_ylabel("Hemolysis-Adjusted Olink  −log₁₀(P)")
    axA.set_title("A. Olink PEA (n = 352): Erythrocyte Hemolysis Confounding Audit")

    # =========================================================================
    # PANEL B: CROSS-PLATFORM 53-PROTEIN RECONCILIATION (US MS vs OLINK)
    # =========================================================================
    axB = fig.add_subplot(gs[0, 1])
    axB.axhline(0, color="#94A3B8", ls="--", lw=0.9, zorder=1)
    axB.axvline(0, color="#94A3B8", ls="--", lw=0.9, zorder=1)
    # Quadrant shading for concordant directions
    axB.fill_between([0, 0.9], 0, 0.45, color="#ECFDF5", alpha=0.45, zorder=0)
    axB.fill_between([-1.15, 0], -0.45, 0, color="#ECFDF5", alpha=0.45, zorder=0)

    cls_style = {
        "ECM": ("#059669", "D", 68),
        "Complement": ("#2563EB", "s", 64),
        "Hemolysis": ("#DC2626", "^", 62),
        "Other": ("#64748B", "o", 30),
    }
    for cls, (col, mk, sz) in cls_style.items():
        sub = shared[shared["class"] == cls]
        axB.scatter(sub["ms_g"], sub["ol_b_adj"], c=col, marker=mk, s=sz,
                    edgecolor="#0F172A" if cls != "Other" else "white", linewidth=0.7, alpha=0.9, zorder=5, label=cls)

    lbl_B = {
        "COMP": (-0.04, -0.045, "right", "#065F46"),
        "COL18A1": (0.03, 0.035, "left", "#065F46"),
        "TIMP1": (-0.04, -0.04, "right", "#065F46"),
        "PCOLCE": (-0.04, 0.045, "right", "#065F46"),
        "SAA4": (0.04, -0.035, "left", "#334155"),
        "FCN2": (-0.04, -0.045, "right", "#1D4ED8"),
        "MBL2": (0.04, -0.04, "left", "#1D4ED8"),
        "CFHR5": (-0.04, 0.045, "right", "#1D4ED8"),
        "CA1": (0.03, 0.035, "left", "#B91C1C"),
        "CA2": (0.04, -0.025, "left", "#B91C1C"),
        "ENPP2": (0.03, 0.035, "left", "#334155"),
        "FETUB": (0.03, -0.03, "left", "#334155"),
        "TNXB": (0.03, 0.035, "left", "#065F46"),
    }
    sh_idx = shared.set_index("gene")
    for g, (dx, dy, ha, col) in lbl_B.items():
        if g not in sh_idx.index:
            continue
        r = sh_idx.loc[g]
        x, y = float(r["ms_g"]), float(r["ol_b_adj"])
        axB.annotate(
            g + (" ★" if g == "COMP" else ""), xy=(x, y), xytext=(x + dx, y + dy),
            fontsize=7.8, fontweight="bold" if g in ("COMP", "COL18A1", "SAA4") else "normal",
            color=col, ha=ha, va="center",
            arrowprops=dict(arrowstyle="-", color=col, lw=0.6, alpha=0.65), zorder=7
        )

    r_un = audit["shared_reconciliation"]["spearman_r_unadj"]
    p_un = audit["shared_reconciliation"]["spearman_p_unadj"]
    r_ad = audit["shared_reconciliation"]["spearman_r_hemo_adj"]
    p_ad = audit["shared_reconciliation"]["spearman_p_hemo_adj"]
    axB.text(
        -1.10, 0.24,
        f"53 Shared Quantified Proteins:\n"
        f"• Unadjusted Spearman r = {r_un:+.3f} (p = {p_un:.3f}; 37/53 same sign)\n"
        f"• Hemo-Adjusted r = {r_ad:+.3f} (p = {p_ad:.3f})\n"
        f"• Shared ECM proteins: 9/9 (100%) same unadjusted sign!\n"
        f"• Olink panels lacked C1QA, C3, C8A/B/G, C9 (blind to MAC)",
        fontsize=7.6, color="#0F172A", va="top",
        bbox=dict(boxstyle="round,pad=0.38", facecolor="white", edgecolor="#CBD5E1", alpha=0.94)
    )

    axB.set_xlim(-1.14, 0.85)
    axB.set_ylim(-0.30, 0.27)
    axB.set_xlabel("US Norris Lab DIA-MS Effect Size (Hedges' g, hEDS vs. Ctrl)")
    axB.set_ylabel("Italy+USA Olink Hemolysis-Adjusted β (NPX)")
    axB.set_title("B. Cross-Platform Reconciliation: US MS × Italy+USA Olink (n = 53 Shared)")
    legB = [
        Line2D([0], [0], marker="D", color="w", markerfacecolor="#059669", markeredgecolor="#0F172A", ms=6.5, label="ECM (9/9 sign-concordant; COMP ★)"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor="#2563EB", markeredgecolor="#0F172A", ms=6.5, label="Shared Complement (C2/FCN2/MBL2/CFHR5)"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor="#DC2626", markeredgecolor="#0F172A", ms=6.5, label="Hemolysis Markers (CA1/CA2/BLVRB)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#64748B", ms=5.5, label="Other shared serum proteins"),
    ]
    axB.legend(handles=legB, loc="lower right", fontsize=7.3, frameon=True, facecolor="white", edgecolor="#CBD5E1")

    # =========================================================================
    # PANEL C: US NORRIS MS COMPLEMENT CASCADE & PRE-ANALYTICAL AUDIT
    # =========================================================================
    axC = fig.add_subplot(gs[1, 0])
    ms_show = [
        ("C8B", "C8B (MAC, q=0.012)", "COMP"),
        ("C8G", "C8G (MAC, q=0.012)", "COMP"),
        ("C8A", "C8A (MAC)", "COMP"),
        ("C9", "C9 (MAC)", "COMP"),
        ("CFB", "CFB (Alt. path)", "COMP"),
        ("CFI", "CFI (Regulator)", "COMP"),
        ("C4BPB", "C4BPB (Regulator)", "COMP"),
        ("C1QA", "C1QA (Classical)", "COMP"),
        ("C1R", "C1R (Classical)", "COMP"),
        ("C5", "C5 (Terminal)", "COMP"),
        ("C6", "C6 (MAC)", "COMP"),
        ("C3", "C3 (Central)", "COMP"),
        ("SAA4", "SAA4 (q=0.014)", "OTHER"),
        ("COMP", "COMP / THBS5 (ECM)", "ECM"),
        ("COL6A3", "COL6A3 (ECM, noP2)", "ECM"),
        ("COL18A1", "COL18A1 (ECM)", "ECM"),
        ("PON1", "PON1 (HDL, q=0.012)", "OTHER"),
    ]
    y_c = np.arange(len(ms_show))[::-1]
    axC.axvline(0, color="#334155", ls="--", lw=1.0)
    # Shaded complement band
    axC.axhspan(y_c[11] - 0.5, y_c[0] + 0.5, color="#EFF6FF", alpha=0.65, zorder=0)

    for i, (g, lbl, cat) in enumerate(ms_show):
        y = y_c[i]
        if g in ms_full.index:
            gf = float(ms_full.loc[g, "hedges_g"])
            pf = float(ms_full.loc[g, "welch_p"])
            col = "#1D4ED8" if cat == "COMP" else ("#059669" if cat == "ECM" else "#475569")
            axC.barh(y + 0.16, gf, height=0.30, color=col, alpha=0.88, edgecolor="none", zorder=4)
            if pf < 0.05:
                star = "***" if pf < 0.001 else ("**" if pf < 0.01 else "*")
                axC.text(gf + (-0.04 if gf < 0 else 0.04), y + 0.16, star, va="center",
                         ha="right" if gf < 0 else "left", fontsize=8.2, fontweight="bold", color=col)
        if g in ms_nop2.index:
            g2 = float(ms_nop2.loc[g, "hedges_g"])
            axC.barh(y - 0.18, g2, height=0.28, color="#F59E0B", alpha=0.82, edgecolor="none", zorder=4)

    axC.set_yticks(y_c)
    axC.set_yticklabels([x[1] for x in ms_show], fontsize=8.1)
    axC.set_xlim(-1.35, 1.42)
    axC.set_xlabel("Standardized Effect Size (Hedges' g, hEDS vs. Control)")
    axC.set_title("C. US Norris Lab DIA-MS (PXD062941): Complement MAC Depletion & Plate-2 Audit")
    axC.text(
        1.38, y_c[3],
        "Hemolysis Score: g = +0.19 (p = 0.32, null)\n"
        "Core Complement Score: g = −0.88 (p = 1.2×10⁻³)\n"
        "NoPlate2 Complement: g = −0.94 (p = 2.7×10⁻³)\n"
        "32/37 complement DOWN (Fisher p = 2.0×10⁻⁴)\n"
        "Reactome Terminal MAC: 6/8 (FDR = 2.1×10⁻⁷)",
        ha="right", va="center", fontsize=7.5, color="#1E3A8A",
        bbox=dict(boxstyle="round,pad=0.36", facecolor="white", edgecolor="#93C5FD", alpha=0.95)
    )
    legC = [
        Line2D([0], [0], color="#1D4ED8", lw=6, label="Full Cohort (35 hEDS vs 32 Ctrl): Complement"),
        Line2D([0], [0], color="#059669", lw=6, label="Full Cohort: ECM (COMP, COL18A1, COL6A3)"),
        Line2D([0], [0], color="#F59E0B", lw=6, label="NoPlate2 Sensitivity (26 hEDS vs 27 Ctrl)"),
    ]
    axC.legend(handles=legC, loc="lower left", fontsize=7.4, frameon=True, facecolor="white", edgecolor="#CBD5E1")

    # =========================================================================
    # PANEL D: 4-LAYER MULTI-OMICS CONVERGENCE MATRIX
    # =========================================================================
    axD = fig.add_subplot(gs[1, 1])
    # Rows grouped by biological theme: (Gene, Category, [GWAS_P1, US_MS, Olink_Unadj, Olink_HemoAdj, Fibro_RNA, miR388])
    # Encoding signed Z-like scores (-2 to +2) + crisp text annotation
    rows_D = [
        # 4-Layer / Stromal ECM Core
        ("COMP (THBS5)",  "ECM ★",  [(0.6, "Family:\nTHBS2/4"), (-1.1, "−0.49*"), (-1.4, "−0.39***"), (-1.5, "−0.22***"), (-1.9, "−3.23×"), (0.0, "—")]),
        ("MYOC",          "ECM ★",  [(0.0, "—"), (0.0, "ND"), (-2.0, "−0.46***"), (-2.0, "−0.49***"), (0.0, "NS"), (0.0, "—")]),
        ("EFEMP1",        "ECM",    [(1.8, "AVI 22.0\np=2.6e-4"), (-0.3, "−0.12"), (-0.1, "−0.03"), (0.1, "+0.02"), (-1.5, "−2.12×"), (0.0, "—")]),
        ("TNXB",          "ECM",    [(1.2, "Window\np=1.4e-3"), (0.4, "+0.27"), (0.1, "+0.02"), (0.1, "+0.01"), (-2.0, "−3.65×"), (0.0, "—")]),
        ("VCAN",          "ECM",    [(1.0, "p=0.047"), (0.0, "ND"), (0.0, "ND"), (0.0, "ND"), (-1.7, "−2.49×"), (0.0, "—")]),
        ("BMP4",          "TGF-β",  [(0.0, "—"), (0.0, "ND"), (-1.1, "−0.20*"), (-1.0, "−0.16*"), (-1.2, "−1.64×"), (0.0, "—")]),
        ("SMOC2 / PDGFRA","ECM",    [(0.0, "—"), (0.0, "ND"), (-1.0, "−0.14*"), (-1.2, "−0.17**"), (0.0, "NS"), (0.0, "—")]),
        ("MAN2A1 / CAVIN2","Stroma",[(0.0, "—"), (-1.2, "−0.57**"), (0.0, "ND"), (0.0, "ND"), (-1.4, "−1.6/−2.2×"), (-1.0, "miR↑")]),
        # Immune / Complement Orthogonal Axis
        ("C8B / C8G / C8A","MAC",   [(0.0, "—"), (-2.0, "−1.08***"), (0.0, "Not on\nOlink"), (0.0, "Not on\nOlink"), (0.0, "0/22\nDEGs"), (0.0, "—")]),
        ("C1QA / C3 / C9", "Comp.", [(0.0, "—"), (-1.6, "ELISA\np<0.001"), (0.0, "Not on\nOlink"), (0.0, "Not on\nOlink"), (0.0, "0/22\nDEGs"), (0.0, "—")]),
        ("CLEC10A",        "Immune",[(0.0, "—"), (0.0, "ND"), (-1.4, "−0.21***"), (-1.6, "−0.20***"), (0.0, "NS"), (0.0, "—")]),
        # Hemolysis Artifact Inversion Proof
        ("FOXO1",         "Lysis!", [(0.0, "—"), (0.0, "ND"), (1.7, "+0.57***"), (0.3, "+0.18 NS"), (-1.3, "−1.80×"), (-1.2, "miR↑")]),
        ("MAP4K5",        "Lysis!", [(0.0, "—"), (0.0, "ND"), (1.9, "+0.85***"), (0.3, "+0.24 NS"), (-1.2, "−1.71×"), (0.0, "—")]),
        ("SMAD1",         "Lysis!", [(0.0, "—"), (0.0, "ND"), (1.6, "+0.34***"), (0.2, "+0.09 NS"), (-1.2, "−1.63×"), (-1.2, "miR↑")]),
        ("CA1 / CA2 / NUDT5","Lysis!",[(0.0, "—"), (0.4, "+0.25 NS"), (2.0, "+0.77***"), (0.2, "+0.09 NS"), (0.0, "NS"), (0.0, "—")]),
    ]

    mat_D = np.array([[cell[0] for cell in r[2]] for r in rows_D], dtype=float)
    norm_D = TwoSlopeNorm(vmin=-2.1, vcenter=0.0, vmax=2.1)
    axD.imshow(mat_D, aspect="auto", cmap="RdBu_r", norm=norm_D, alpha=0.88)

    for i, r in enumerate(rows_D):
        for j, (val, txt) in enumerate(r[2]):
            tcol = "white" if abs(val) >= 1.35 else "#0F172A"
            if txt in ("—", "ND", "NS", "Not on\nOlink", "0/22\nDEGs"):
                tcol = "#64748B"
            axD.text(j, i, txt, ha="center", va="center", fontsize=6.9,
                     fontweight="bold" if (abs(val) >= 1.15 or i == 0) else "normal", color=tcol)

    # Horizontal divider lines between biological blocks
    axD.axhline(7.5, color="#0F172A", lw=1.4)
    axD.axhline(10.5, color="#0F172A", lw=1.4)

    cols_D = ["Phase 1\nGWAS/AVI", "US MS\n(PXD062941)", "Olink PEA\nUnadj (n=352)", "Olink PEA\nHemo-Adj", "Fibroblast\nRNA-seq", "2026\nmiRNome"]
    axD.set_xticks(range(len(cols_D)))
    axD.set_xticklabels(cols_D, fontsize=8.0, fontweight="bold")
    axD.set_yticks(range(len(rows_D)))
    axD.set_yticklabels([f"{r[0]}  [{r[1]}]" for r in rows_D], fontsize=7.9, fontweight="bold")
    axD.set_title("D. 4-Layer Multi-Omics Triangulation: Concordant ECM vs. Complement vs. Lysis Artifacts")

    fig.text(
        0.055, 0.012,
        "Data sources: PRIDE PXD062941 (Norris Lab DIA-MS, PMID 40972649), Clinical Proteomics Mar 2026 Olink PEA (MOESM4/5/6/8, n = 352, PMID 41794655), "
        "GEO GSE218012 dermal fibroblast RNA-seq (Cells 2022, n = 80 donors, PMID 36552803), GEO GSE341764 miRNome (IJMS 2026, PMID 42883872), and Reactome Pathway Analysis.\n"
        "Blue = downregulated/depleted in hEDS/HSD; Red = upregulated/elevated; ★ = cross-platform or top hemolysis-independent hit. Exploratory computational research only; not medical advice.",
        fontsize=7.3, color="#64748B", linespacing=1.35
    )

    fig.savefig(OUT_PNG, dpi=220)
    print("Rendered:", OUT_PNG)

if __name__ == "__main__":
    main()
