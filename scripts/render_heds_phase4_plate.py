#!/usr/bin/env python3
"""
Render Phase 4 Publication-Grade 4-Panel Mechanistic Atlas Plate:
Sex-Hormone, Soft-ECM Mechano-Blindness & NF-kB/SMAD4 Regulatory Architecture of hEDS/HSD.
"""
import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Rectangle

OUT_DIR = "/Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75"
SCRATCH = os.path.join(OUT_DIR, "scratch/heds")
PNG_OUT = os.path.join(OUT_DIR, "heds_phase4_mechanistic_atlas.png")

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 9.8,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.4,
    "xtick.labelsize": 7.6,
    "ytick.labelsize": 7.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "#FFFFFF",
    "axes.facecolor": "#FFFFFF",
})

def main():
    with open(os.path.join(SCRATCH, "phase4_gtex_sex_expression.json")) as f:
        gtex = json.load(f)
    with open(os.path.join(SCRATCH, "phase4_perturbation_phenocopy.json")) as f:
        pert = json.load(f)
    with open(os.path.join(SCRATCH, "phase4_tf_chromatin_audit.json")) as f:
        tf_aud = json.load(f)

    fig = plt.figure(figsize=(18.5, 13.0), dpi=300)
    outer = gridspec.GridSpec(
        2, 2, figure=fig, height_ratios=[1.05, 1.0], width_ratios=[1.04, 1.04],
        hspace=0.33, wspace=0.42, left=0.060, right=0.965, top=0.880, bottom=0.065
    )

    fig.text(
        0.5, 0.960,
        "Phase 4: Mechanistic Architecture — Soft-ECM Mechano-Blindness × Progesterone–NF-κB Brake in hEDS / HSD",
        ha="center", va="center", fontsize=14.0, fontweight="bold", color="#0F172A"
    )
    fig.text(
        0.5, 0.930,
        "GTEx v10 In Vivo vs Ex Vivo Sex Audit (N~200–800/tissue)  |  6 Human Perturbation Studies (12 Contrasts)  |  chrX GWAS (1.2M Variants)  |  ENCODE cCREs & Master TF ChIP/TRRUST Networks",
        ha="center", va="center", fontsize=8.8, color="#475569"
    )

    # =========================================================================
    # PANEL A: GTEx v10 IN VIVO vs EX VIVO SEX-BIASED EXPRESSION HEATMAP
    # =========================================================================
    ax_a = fig.add_subplot(outer[0, 0])
    gdf = pd.DataFrame(gtex["all_results"])
    tissues = [
        ("Skin_Sun_Exposed_Lower_leg", "Skin\nSun-Exp"),
        ("Skin_Not_Sun_Exposed_Suprapubic", "Skin\nSuprapub."),
        ("Cells_Cultured_fibroblasts", "Cultured\nFibroblasts\n(Ex Vivo)"),
        ("Artery_Tibial", "Artery\nTibial"),
        ("Nerve_Tibial", "Nerve\nTibial"),
        ("Liver", "Liver"),
    ]
    genes_a = [
        "MMP3", "COMP", "THBS4", "COL12A1", "VCAN", "PIEZO1",
        "FBLN2", "SPOCK1", "BMP4", "IGFBP7", "FOS", "C1R", "C3", "ESR1"
    ]
    mat_g = np.full((len(genes_a), len(tissues)), np.nan)
    mat_fdr = np.ones((len(genes_a), len(tissues)))
    for i, g in enumerate(genes_a):
        for j, (tk, _) in enumerate(tissues):
            sub = gdf[(gdf["gene"] == g) & (gdf["tissue"] == tk)]
            if len(sub) > 0 and bool(sub.iloc[0]["expressed"]):
                mat_g[i, j] = float(sub.iloc[0]["hedges_g_F_vs_M"])
                mat_fdr[i, j] = float(sub.iloc[0]["fdr_global"])

    norm_a = TwoSlopeNorm(vmin=-0.85, vcenter=0.0, vmax=0.65)
    cmap_a = plt.cm.RdBu_r.copy()
    cmap_a.set_bad(color="#F1F5F9")
    im_a = ax_a.imshow(mat_g, cmap=cmap_a, norm=norm_a, aspect="auto")

    for i in range(len(genes_a)):
        for j in range(len(tissues)):
            v = mat_g[i, j]
            if np.isnan(v):
                ax_a.text(j, i, "n.e.", ha="center", va="center", fontsize=6.5, color="#94A3B8")
            else:
                fdr = mat_fdr[i, j]
                st = "***" if fdr < 1e-4 else ("**" if fdr < 1e-2 else ("*" if fdr < 0.05 else ""))
                tcol = "#FFFFFF" if (v > 0.38 or v < -0.45) else "#0F172A"
                ax_a.text(j, i, f"{v:+.2f}{st}", ha="center", va="center", fontsize=6.7,
                          fontweight="bold" if st else "normal", color=tcol)

    # Highlight Ex Vivo Cultured Fibroblasts column!
    rect = Rectangle((1.5, -0.5), 1.0, len(genes_a), fill=False, edgecolor="#0F172A", lw=2.0, ls="--", zorder=5)
    ax_a.add_patch(rect)
    ax_a.set_xticks(np.arange(len(tissues)))
    ax_a.set_xticklabels([lbl for _, lbl in tissues], fontsize=7.4, fontweight="bold")
    ax_a.set_yticks(np.arange(len(genes_a)))
    ax_a.set_yticklabels(genes_a, fontsize=7.8, fontweight="bold")
    ax_a.set_title("A. GTEx v10 Sex Dimorphism: In Vivo Milieu vs Ex Vivo Null\n(Hedges' g Female vs Male; Red=F>M, Blue=F<M; * FDR<0.05, *** <1e-4)", fontsize=8.9, pad=8)
    cb_a = fig.colorbar(im_a, ax=ax_a, fraction=0.032, pad=0.025)
    cb_a.set_label("Hedges' g (F vs M)", fontsize=7.4)
    cb_a.ax.tick_params(labelsize=7.0)

    # =========================================================================
    # PANEL B: 6-STUDY HUMAN EXPERIMENTAL PHENOCOPY vs RESCUE BAR CHART
    # =========================================================================
    ax_b = fig.add_subplot(outer[0, 1])
    pick_map = {
        "Soft ECM (4 kPa) vs Rigid TCP [WT Fibroblasts, 72h]": ("Soft ECM 4 kPa vs Rigid TCP\nGSE292801 WT Fibroblasts", "PHENOCOPY"),
        "Mechanical Stretch (MS-NC) vs Static (Ctrl-NC) [Dermal Fibroblasts]": ("Mechanical Stretch vs Static\nGSE269384 Dermal Fibroblasts", "PHENOCOPY"),
        "In Vivo Mifepristone (PGR Blockade, Post vs Pre, n=8 Women RCT)": ("In Vivo Mifepristone (PGR Block)\nGSE283656 n=8 Women RCT", "NEUTRAL"),
        "In Vivo Placebo Control (Post vs Pre, n=6 Women RCT Neg Ctrl)": ("In Vivo Placebo Arm (Neg Ctrl)\nGSE283656 n=6 Women RCT", "CTRL"),
        "10% Cyclic Stretch vs Static [Human Aortic VSMCs]": ("10% Cyclic Stretch vs Static\nGSE334841 Aortic VSMCs", "NEUTRAL"),
        "Soft ECM (4 kPa) vs Stiff (25 kPa) [WT Fibroblasts, 72h]": ("Soft 4 kPa vs Stiff 25 kPa\nGSE292801 WT Fibroblasts", "NEUTRAL"),
        "CD90/THY1 Mechanoreceptor KO vs WT [Soft 4 kPa, 72h]": ("THY1/CD90 KO on Soft 4 kPa\nGSE292801 Mechano-Hub", "RESCUE"),
        "Progestin (MPA) vs Vehicle [PGR-Enhanced Human Stromal THESC, n=9v9]": ("Progestin MPA vs Vehicle\nGSE296931 Stromal THESC", "RESCUE"),
        "Pure Estradiol + Progestin Effect (EPC vs cAMP-only) [3D Primary Stromal]": ("Pure E2 + Progestin (EPC vs cAMP)\nGSE325553 3D Stromal Organoids", "RESCUE"),
    }
    p_by_name = {r["contrast"]: r for r in pert}
    ordered_keys = list(pick_map.keys())[::-1]
    y_b = np.arange(len(ordered_keys))
    g_vals = [p_by_name[k]["phenocopy_g_up_vs_dn"] for k in ordered_keys]
    p_vals = [p_by_name[k]["phenocopy_p_mwu"] for k in ordered_keys]
    lbls_b = [pick_map[k][0] for k in ordered_keys]
    cols_b = []
    for k, gv, pv in zip(ordered_keys, g_vals, p_vals):
        tag = pick_map[k][1]
        if tag == "CTRL":
            cols_b.append("#94A3B8")
        elif gv > 0.2 and pv < 1e-3:
            cols_b.append("#DC2626")
        elif gv < -0.2 and pv < 0.01:
            cols_b.append("#0D9488")
        elif gv < -0.2:
            cols_b.append("#5EEAD4")
        else:
            cols_b.append("#CBD5E1")

    ax_b.barh(y_b, g_vals, color=cols_b, height=0.64, edgecolor="#334155", linewidth=0.4)
    ax_b.axvline(0, color="#0F172A", lw=1.0)
    for yi, (gv, pv) in enumerate(zip(g_vals, p_vals)):
        p_str = f"p={pv:.1e}" if pv < 0.01 else f"p={pv:.2f}"
        if gv >= 0:
            ax_b.text(gv + 0.03, yi, f"g={gv:+.2f} ({p_str})", va="center", ha="left", fontsize=6.8,
                      fontweight="bold" if pv < 1e-3 else "normal", color="#0F172A")
        else:
            ax_b.text(gv - 0.03, yi, f"g={gv:+.2f} ({p_str})", va="center", ha="right", fontsize=6.8,
                      fontweight="bold" if pv < 1e-3 else "normal", color="#0F172A")

    ax_b.set_yticks(y_b)
    ax_b.set_yticklabels(lbls_b, fontsize=7.1)
    ax_b.set_xlim(-1.18, 1.62)
    ax_b.set_xlabel("hEDS Fibroblast Phenocopy Separation Hedges' g  (← RESCUE  |  PHENOCOPY →)")
    ax_b.set_title("B. Experimental Phenocopy vs Rescue of GSE218012 (952 hEDS DEGs)\n(Soft 4 kPa ECM Phenocopies hEDS g=+1.08; Pure E2+P4 Rescues g=-0.58)", fontsize=8.9, pad=8)

    # =========================================================================
    # PANEL C: OPPOSING MOLECULAR LEVER (SOFT 4 kPa ECM vs E2+PROGESTERONE EPC)
    # =========================================================================
    ax_c = fig.add_subplot(outer[1, 0])
    soft_anc = p_by_name["Soft ECM (4 kPa) vs Rigid TCP [WT Fibroblasts, 72h]"]["anchors_log2fc"]
    epc_anc = p_by_name["Estradiol + Progestin + cAMP (EPC) vs Control [3D Primary Stromal Organoids]"]["anchors_log2fc"]
    mpa_anc = p_by_name["Progestin (MPA) vs Vehicle [PGR-Enhanced Human Stromal THESC, n=9v9]"]["anchors_log2fc"]

    lever_genes = ["MMP3", "MMP1", "CXCL8", "CXCL1", "TNXB", "EFEMP1", "PIEZO1", "SMURF2", "ACKR3", "COMP"]
    y_c = np.arange(len(lever_genes))[::-1]
    v_soft = [soft_anc.get(g, 0.0) for g in lever_genes]
    v_epc = [epc_anc.get(g, 0.0) for g in lever_genes]

    bh = 0.37
    ax_c.barh(y_c + bh/2, v_soft, height=bh, color="#EF4444", alpha=0.90, label="Soft ECM 4 kPa vs Rigid TCP (GSE292801)")
    ax_c.barh(y_c - bh/2, v_epc, height=bh, color="#0D9488", alpha=0.90, label="E2 + Progestin EPC vs Ctrl (GSE325553)")
    ax_c.axvline(0, color="#0F172A", lw=0.9)
    ax_c.axhline(5.5, color="#64748B", lw=1.0, ls="--")

    for yi, (vs, ve) in enumerate(zip(v_soft, v_epc)):
        if abs(vs) >= 1.0:
            ax_c.text(vs + (0.14 if vs > 0 else -0.14), y_c[yi] + bh/2, f"{vs:+.1f}",
                      va="center", ha="left" if vs > 0 else "right", fontsize=6.6, color="#991B1B", fontweight="bold")
        if abs(ve) >= 1.0:
            ax_c.text(ve + (0.14 if ve > 0 else -0.14), y_c[yi] - bh/2, f"{ve:+.1f}",
                      va="center", ha="left" if ve > 0 else "right", fontsize=6.6, color="#115E59", fontweight="bold")

    ax_c.text(4.2, 6.25, "hEDS-UP:\nProteolytic /\nInflamm.", fontsize=7.2, fontweight="bold", color="#991B1B", va="center", ha="center",
              bbox=dict(boxstyle="round,pad=0.25", facecolor="#FEF2F2", edgecolor="#FECACA", lw=0.7))
    ax_c.text(4.2, 3.65, "hEDS-DN:\nStructural /\nMechano.", fontsize=7.2, fontweight="bold", color="#115E59", va="center", ha="center",
              bbox=dict(boxstyle="round,pad=0.25", facecolor="#F0FDFA", edgecolor="#99F6E4", lw=0.7))

    ax_c.set_yticks(y_c)
    ax_c.set_yticklabels(lever_genes, fontsize=7.8, fontweight="bold")
    ax_c.set_xlim(-7.2, 5.7)
    ax_c.set_xlabel("Transcriptional Response (log2 Fold Change)")
    ax_c.set_title("C. Mirror-Image Molecular Lever on Core hEDS Anchors\n(Soft ECM Drives MMP1/3/CXCL ↑ & COMP/ACKR3 ↓; E2+P4 Reverses Both)", fontsize=8.9, pad=8)
    ax_c.legend(loc="lower right", frameon=True, facecolor="#FFFFFF", edgecolor="#E2E8F0", fontsize=6.8)

    # =========================================================================
    # PANEL D: CONVERGENT UPSTREAM MASTER TF NETWORK (ChIP-seq & TRRUST)
    # =========================================================================
    ax_d = fig.add_subplot(outer[1, 1])
    tf_net = tf_aud["enrichr_tf_networks"]

    def get_fdr(set_key, lib, term_prefix):
        for r in tf_net[set_key]["enrichr"][lib]:
            if r["term"].startswith(term_prefix):
                return max(r["adj_pval"], 1e-12)
        return 1.0

    # Top opposing master TFs (Soft-ECM UP vs Hormone-Repressed UP vs Homeostatic/Soft-DN!)
    tf_rows = [
        ("RELA (NF-κB p65)",    "TRRUST", "RELA human",    "UP"),
        ("NFKBIA (NF-κB axis)", "TRRUST", "NFKBIA human",  "UP"),
        ("NFKB1 (NF-κB p50)",   "TRRUST", "NFKB1 human",   "UP"),
        ("JUN (AP-1)",          "TRRUST", "JUN human",     "UP"),
        ("ATF4 (ISR/Stress)",   "TRRUST", "ATF4 human",    "UP"),
        ("ETS2 (MMP reg.)",     "TRRUST", "ETS2 human",    "UP"),
        ("NFE2L2 (NRF2)",       "CHEA",   "NFE2L2 CHEA",   "DN"),
        ("SMAD4 (TGF-β)",       "CHEA",   "SMAD4 CHEA",    "DN"),
        ("SALL4 (Progenitor)",  "CHEA",   "SALL4 CHEA",    "DN"),
        ("UBTF (Anabolic)",     "CHEA",   "UBTF ENCODE",   "DN"),
        ("ARNTL (Clock)",       "TRRUST", "ARNTL human",   "DN"),
        ("ZMIZ1 (PGR/SMAD)",    "CHEA",   "ZMIZ1 ENCODE",  "DN"),
    ]
    tf_rows = tf_rows[::-1]
    y_d = np.arange(len(tf_rows))
    bh_d = 0.36

    for yi, (lbl, lib_tag, tkey, side) in enumerate(tf_rows):
        lib = "TRRUST_Transcription_Factors_2019" if lib_tag == "TRRUST" else "ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X"
        if side == "UP":
            f_soft = -np.log10(get_fdr("Mechano_Soft4kPa_Concordant_UP", lib, tkey))
            f_horm = -np.log10(get_fdr("Hormone_E2P4_Repressed_UP", lib, tkey))
            ax_d.barh(yi + bh_d/2, f_soft, height=bh_d, color="#DC2626", alpha=0.90,
                      label="Soft 4 kPa UP (n=53)" if yi == len(tf_rows)-1 else "")
            ax_d.barh(yi - bh_d/2, f_horm, height=bh_d, color="#7C3AED", alpha=0.90,
                      label="E2+P4 Repressed UP (n=44)" if yi == len(tf_rows)-1 else "")
            mx = max(f_soft, f_horm)
            ax_d.text(mx + 0.14, yi, f"Soft {f_soft:.1f} | E2P4 {f_horm:.1f}", va="center", fontsize=6.4, color="#334155")
        else:
            f_all = max(0.0, -np.log10(get_fdr("M4_Fibroblast_DN_All", lib, tkey)))
            f_sdn = max(0.0, -np.log10(get_fdr("Mechano_Soft4kPa_Concordant_DN", lib, tkey)))
            ax_d.barh(yi + bh_d/2, f_all, height=bh_d, color="#0284C7", alpha=0.90,
                      label="hEDS Fibroblast DN (n=826)" if yi == 0 else "")
            ax_d.barh(yi - bh_d/2, f_sdn, height=bh_d, color="#38BDF8", alpha=0.90,
                      label="Soft 4 kPa DN Core (n=510)" if yi == 0 else "")
            mx = max(f_all, f_sdn)
            ax_d.text(mx + 0.14, yi, f"All {f_all:.1f} | Soft {f_sdn:.1f}", va="center", fontsize=6.4, color="#334155")

    ax_d.axhline(5.5, color="#0F172A", lw=1.1, ls="--")
    ax_d.axvline(-np.log10(0.05), color="#64748B", lw=0.9, ls=":")
    ax_d.text(-np.log10(0.05) + 0.08, 11.65, "FDR=0.05", fontsize=6.5, color="#64748B", fontweight="bold", va="center")
    ax_d.set_yticks(y_d)
    ax_d.set_yticklabels([r[0] for r in tf_rows], fontsize=7.4, fontweight="bold")
    ax_d.set_xlim(0, 10.6)
    ax_d.set_ylim(-0.65, 12.15)
    ax_d.set_xlabel("-log10(BH-FDR) Master TF Target Enrichment (ChEA / ENCODE / TRRUST)")
    ax_d.set_title("D. Convergent Master TF Switch: SMAD4/NFE2L2/ZMIZ1 ↓ vs NF-κB/JUN ↑\n(Same RELA/NFKB1 Axis Activated by Soft ECM & Repressed by Progesterone)", fontsize=8.8, pad=8)
    ax_d.legend(loc="lower right", frameon=True, facecolor="#FFFFFF", edgecolor="#E2E8F0", fontsize=6.5)

    # Footer
    fig.text(
        0.5, 0.015,
        "Sources: GTEx v10 (gtexportal.org) • NCBI GEO GSE292801, GSE269384, GSE334841, GSE296931, GSE325553, GSE283656, GSE218012 • ENCODE cCREs (7/9 Phase 1 Direct Hits) • JASPAR • Enrichr/TRRUST • Exploratory Research Only.",
        ha="center", va="center", fontsize=7.3, color="#64748B", style="italic"
    )

    plt.savefig(PNG_OUT, dpi=300)
    print(f"Rendered Phase 4 Mechanistic Plate -> {PNG_OUT}")

if __name__ == "__main__":
    main()
