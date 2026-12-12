#!/usr/bin/env python3
"""
Render Phase 3 Publication-Grade 4-Panel Virtual Spatial & Multi-Compartment Atlas Plate
for hEDS/HSD (300 DPI, clean scientific layout, real adult human skin H&E from GSE173651).
"""
import gzip
import io
import json
import os
import numpy as np
import pandas as pd
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Patch

OUT_DIR = "/Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75"
SCRATCH = os.path.join(OUT_DIR, "scratch/heds")
VIS_DIR = "forge3d_bio/data/heds_spatial/skin_visium_173651"
PNG_OUT = os.path.join(OUT_DIR, "heds_phase3_spatial_atlas.png")

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 10,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.5,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "#FFFFFF",
    "axes.facecolor": "#FFFFFF",
})

def main():
    with open(os.path.join(SCRATCH, "phase3_hpa_deconvolution.json")) as f:
        hpa = json.load(f)
    with open(os.path.join(SCRATCH, "phase3_skin_sc.json")) as f:
        skin_sc = json.load(f)
    with open(os.path.join(SCRATCH, "phase3_acl_sc.json")) as f:
        acl_sc = json.load(f)
    with open(os.path.join(SCRATCH, "phase3_visium_disjoint_audit.json")) as f:
        vis_aud = json.load(f)

    # Load real H&E and spots for GSM5273010_P3_rep1
    sid = "GSM5273010_P3_rep1"
    with gzip.open(os.path.join(VIS_DIR, f"{sid}_tissue_hires_image.png.gz"), "rb") as f:
        he_img = np.array(Image.open(io.BytesIO(f.read())).convert("RGB"))
    spots = pd.read_csv(os.path.join(SCRATCH, f"visium_spots_{sid}.csv"))

    # Crop bounds around tissue spots with clean padding
    pad = 55
    x0 = max(0, int(spots["pxl_col_hires"].min() - pad))
    x1 = min(he_img.shape[1], int(spots["pxl_col_hires"].max() + pad))
    y0 = max(0, int(spots["pxl_row_hires"].min() - pad))
    y1 = min(he_img.shape[0], int(spots["pxl_row_hires"].max() + pad))
    he_crop = he_img[y0:y1, x0:x1]
    sx = spots["pxl_col_hires"].values - x0
    sy = spots["pxl_row_hires"].values - y0

    fig = plt.figure(figsize=(18.5, 13.0), dpi=300)
    outer = gridspec.GridSpec(
        2, 2, figure=fig, height_ratios=[1.05, 1.0], width_ratios=[1.08, 1.06],
        hspace=0.34, wspace=0.25, left=0.050, right=0.955, top=0.878, bottom=0.065
    )

    # Suptitle
    fig.text(
        0.5, 0.960,
        "Phase 3: Virtual Spatial & Multi-Compartment Anatomical Architecture of hEDS / HSD",
        ha="center", va="center", fontsize=14.5, fontweight="bold", color="#0F172A"
    )
    fig.text(
        0.5, 0.930,
        "Healthy Reference Projection (Exploratory): 155 HPA Cell Types  |  Adult Skin scRNA-seq (GSE130973, n=15,794)  |  Human ACL scRNA-seq (GSE283098, 9 Donors)  |  Skin Visium H&E (GSE173651, 6 Slides / 14,383 Spots)",
        ha="center", va="center", fontsize=8.8, color="#475569"
    )

    # =========================================================================
    # PANEL A: REAL ADULT HUMAN SKIN H&E + VISIUM SPATIAL PROJECTION (aligned 2x3)
    # =========================================================================
    gs_a = gridspec.GridSpecFromSubplotSpec(
        2, 3, subplot_spec=outer[0, 0], height_ratios=[1.0, 0.14], hspace=0.08, wspace=0.07
    )

    dom_colors = {
        "Epidermis": "#94A3B8",
        "Papillary_Dermis": "#38BDF8",
        "Reticular_Dermis": "#0284C7",
        "Perivascular_Adventitial": "#D946EF",
        "Appendage_Eccrine": "#F59E0B",
        "Subcutis_Adipose": "#FDE68A",
    }
    dom_labels_short = {
        "Epidermis": "Epidermis",
        "Papillary_Dermis": "Papillary",
        "Reticular_Dermis": "Reticular",
        "Perivascular_Adventitial": "Perivasc/Adv.",
        "Appendage_Eccrine": "Eccrine",
        "Subcutis_Adipose": "Subcutis",
    }

    # A1: Histological Domains on H&E
    ax_a1 = fig.add_subplot(gs_a[0, 0])
    ax_a1.imshow(he_crop, alpha=0.55)
    c_dom = [dom_colors.get(d, "#CBD5E1") for d in spots["domain"]]
    ax_a1.scatter(sx, sy, c=c_dom, s=5.6, alpha=0.82, edgecolors="none")
    ax_a1.set_title("A1. Adult Skin H&E\nAnatomical Domains (P3_rep1)", fontsize=8.6, pad=6)
    ax_a1.set_xticks([]); ax_a1.set_yticks([])
    for sp in ax_a1.spines.values(): sp.set_visible(True); sp.set_color("#CBD5E1")

    ax_a1_leg = fig.add_subplot(gs_a[1, 0])
    ax_a1_leg.axis("off")
    leg_patches = [Patch(facecolor=dom_colors[k], label=dom_labels_short[k]) for k in dom_colors]
    ax_a1_leg.legend(handles=leg_patches, loc="center", ncol=2, frameon=False,
                     fontsize=6.8, handlelength=1.0, columnspacing=0.9, labelspacing=0.35)

    # A2: Phase 1 GWAS ECM + Phase 2 Serum ECM Consensus on H&E
    ax_a2 = fig.add_subplot(gs_a[0, 1])
    ax_a2.imshow(he_crop, alpha=0.60)
    ecm_cons = 0.5 * (spots["M1_GWAS_ECM"].values + spots["M3_Serum_ECM_Clean"].values)
    vmin, vmax = np.percentile(ecm_cons, 10), np.percentile(ecm_cons, 97)
    sc2 = ax_a2.scatter(sx, sy, c=np.clip(ecm_cons, vmin, vmax), cmap="magma", s=6.0, alpha=0.86, edgecolors="none")
    ax_a2.set_title("A2. GWAS + Serum ECM\nConsensus (Reticular Dermis)", fontsize=8.6, pad=6)
    ax_a2.set_xticks([]); ax_a2.set_yticks([])
    for sp in ax_a2.spines.values(): sp.set_visible(True); sp.set_color("#CBD5E1")

    ax_a2_cb = fig.add_subplot(gs_a[1, 1])
    ax_a2_cb.axis("off")
    cb2 = fig.colorbar(sc2, ax=ax_a2_cb, orientation="horizontal", fraction=0.55, pad=0.05, aspect=18)
    cb2.set_label("Module Z-score", fontsize=7.1, labelpad=2)
    cb2.ax.tick_params(labelsize=6.6)

    # A3: ACKR3 Perivascular + PI16 Adventitial Niche on H&E
    ax_a3 = fig.add_subplot(gs_a[0, 2])
    ax_a3.imshow(he_crop, alpha=0.60)
    vasc_pi16 = 0.5 * (spots["Sig_ACKR3_PIEZO1_Vasc"].values + spots["Sig_PI16_Universal"].values)
    vmin3, vmax3 = np.percentile(vasc_pi16, 15), np.percentile(vasc_pi16, 97)
    sc3 = ax_a3.scatter(sx, sy, c=np.clip(vasc_pi16, vmin3, vmax3), cmap="viridis", s=6.0, alpha=0.86, edgecolors="none")
    ax_a3.set_title("A3. ACKR3+ & PI16+ Niche\n(Deep Adventitial Plexus)", fontsize=8.6, pad=6)
    ax_a3.set_xticks([]); ax_a3.set_yticks([])
    for sp in ax_a3.spines.values(): sp.set_visible(True); sp.set_color("#CBD5E1")

    ax_a3_cb = fig.add_subplot(gs_a[1, 2])
    ax_a3_cb.axis("off")
    cb3 = fig.colorbar(sc3, ax=ax_a3_cb, orientation="horizontal", fraction=0.55, pad=0.05, aspect=18)
    cb3.set_label("Niche Z-score", fontsize=7.1, labelpad=2)
    cb3.ax.tick_params(labelsize=6.6)

    # =========================================================================
    # PANEL B: DEPTH PROFILE (0 -> 1500 um) + DISJOINT 1-HOP COUPLING (6 SLIDES)
    # =========================================================================
    gs_b = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0, 1], width_ratios=[1.12, 1.0], wspace=0.68)

    # B1: Continuous Depth Profile
    ax_b1 = fig.add_subplot(gs_b[0, 0])
    dp = vis_aud["depth_profile_um"]
    bin_order = [
        ("Epidermis (0 um)", "Epi\n0 µm"),
        ("Papillary (1-200 um)", "Papill.\n1–200"),
        ("Upper Reticular (200-500 um)", "Up. Ret.\n200–500"),
        ("Deep Reticular (500-900 um)", "Deep Ret.\n500–900"),
        ("Deep Fascia (900-1500 um)", "Fascia\n900–1500"),
    ]
    x_pos = np.arange(len(bin_order))
    line_specs = [
        ("ACKR3_Vasc", "ACKR3+ Perivasc", "#9333EA", "-o", 2.1),
        ("PI16_Univ", "PI16+ Universal", "#0D9488", "-s", 2.1),
        ("M1_GWAS_Disj", "M1 GWAS ECM", "#0284C7", "-^", 2.0),
        ("M3_Serum_Disj", "M3 Serum ECM", "#EA580C", "-D", 1.9),
        ("Mast_Myeloid", "Mast / Myeloid", "#DC2626", "--v", 1.6),
        ("MAC_Hepatic_Pure", "Hepatic MAC (Neg)", "#64748B", ":x", 1.8),
    ]
    for key, lbl, col, fmt, lw in line_specs:
        ys = [dp[b[0]][key] for b in bin_order]
        ax_b1.plot(x_pos, ys, fmt, color=col, lw=lw, markersize=4.8, label=lbl)
    ax_b1.axhline(0, color="#CBD5E1", lw=0.9, ls="--", zorder=0)
    ax_b1.axvspan(2.65, 4.25, color="#F0F9FF", alpha=0.80, zorder=0)
    ax_b1.text(3.35, 0.485, "hEDS Peak\nZone", ha="center", va="top", fontsize=7.1, fontweight="bold", color="#0369A1")
    ax_b1.set_xticks(x_pos)
    ax_b1.set_xticklabels([b[1] for b in bin_order], fontsize=7.0)
    ax_b1.set_ylabel("Mean Disjoint Module Z-Score")
    ax_b1.set_title("B1. Histological Depth Gradient\n(Pooled 6 Slides, 14,383 Spots)", fontsize=8.8, pad=6)
    ax_b1.set_ylim(-0.18, 0.515)
    ax_b1.legend(loc="upper left", frameon=True, facecolor="#FFFFFF", edgecolor="#E2E8F0", fontsize=6.5, handlelength=1.5)

    # B2: Strictly Disjoint UMI-Adjusted Partial r & Stouffer 1-Hop Meta-Z
    ax_b2 = fig.add_subplot(gs_b[0, 1])
    cp = vis_aud["disjoint_coupling_and_umi_adj"]
    cp_items = [
        ("M1_GWAS_Disj__x__M3_Serum_Disj", "GWAS × Serum ECM"),
        ("ACKR3_Vasc__x__Mast_Myeloid", "ACKR3 × Mast/Myeloid"),
        ("M4_FibDN_Disj__x__M1_GWAS_Disj", "Fib DN × GWAS ECM"),
        ("M4_FibDN_Disj__x__ACKR3_Vasc", "Fib DN × ACKR3 Vasc"),
        ("PI16_Univ__x__Mast_Myeloid", "PI16+ × Mast/Myeloid"),
        ("M4_FibDN_Disj__x__M3_Serum_Disj", "Fib DN × Serum ECM"),
        ("PI16_Univ__x__ACKR3_Vasc", "PI16+ × ACKR3 Vasc"),
        ("M4_FibDN_Disj__x__MAC_Hepatic_Pure", "Fib DN × Hepatic MAC"),
    ]
    cp_items = cp_items[::-1]
    y_cp = np.arange(len(cp_items))
    r_vals = [cp[k]["mean_r_umi_adj"] for k, _ in cp_items]
    stz_vals = [cp[k]["stouffer_z"] for k, _ in cp_items]
    bar_cols = ["#94A3B8" if r < 0 else ("#D946EF" if "Mast" in lbl or "ACKR3" in lbl else "#0284C7")
                for (_, lbl), r in zip(cp_items, r_vals)]
    ax_b2.barh(y_cp, r_vals, color=bar_cols, height=0.62, alpha=0.90)
    ax_b2.axvline(0, color="#334155", lw=0.9)
    for yi, (rv, zv) in enumerate(zip(r_vals, stz_vals)):
        if rv >= 0:
            ax_b2.text(rv + 0.008, yi, f"r={rv:+.2f} (Z={zv:+.1f})", va="center", ha="left", fontsize=6.6, color="#0F172A")
        else:
            ax_b2.text(0.008, yi, f"r={rv:+.2f} (Neg Ctrl)", va="center", ha="left", fontsize=6.6, color="#64748B")
    ax_b2.set_yticks(y_cp)
    ax_b2.set_yticklabels([lbl for _, lbl in cp_items], fontsize=7.2)
    ax_b2.set_xlabel("UMI-Adjusted Dermal Partial Spearman r")
    ax_b2.set_xlim(-0.085, 0.37)
    ax_b2.set_title("B2. Disjoint Within-Dermis Coupling\n(6-Slide Stouffer 1-Hop Meta-Z)", fontsize=8.8, pad=6)

    # =========================================================================
    # PANEL C: SINGLE-CELL SUBTYPE PINPOINTING (SKIN GSE130973 + ACL GSE283098)
    # =========================================================================
    gs_c = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1, 0], width_ratios=[1.15, 1.0], wspace=0.35)

    # C1: Adult Human Skin Dermal Fibroblast Subpopulations (n=6,063 fibroblasts)
    ax_c1 = fig.add_subplot(gs_c[0, 0])
    fsub = skin_sc["fib_summary"]
    st_order = [
        ("Adventitial_Universal_PI16", "Adventitial\nPI16+ (62%)"),
        ("Secretory_Papillary_APCDD1", "Papillary\nAPCDD1+"),
        ("Mesenchymal_POSTN_ASPN", "Mesenchymal\nPOSTN+"),
        ("ProInflamm_Perivascular_CCL19", "Pro-Inflamm\nCCL19+"),
    ]
    x_st = np.arange(len(st_order))
    w = 0.21
    m1_v = [fsub[k]["modules"]["M1_GWAS_ECM"]["mean_z"] for k, _ in st_order]
    m3_v = [fsub[k]["modules"]["M3_Serum_ECM_Clean"]["mean_z"] for k, _ in st_order]
    m4d_v = [fsub[k]["modules"]["M4_Fibroblast_DN_Top100"]["mean_z"] for k, _ in st_order]
    m4u_v = [fsub[k]["modules"]["M4b_Fibroblast_UP_All"]["mean_z"] for k, _ in st_order]

    ax_c1.bar(x_st - 1.5*w, m1_v, width=w, color="#0284C7", label="M1 GWAS ECM")
    ax_c1.bar(x_st - 0.5*w, m3_v, width=w, color="#EA580C", label="M3 Serum ECM")
    ax_c1.bar(x_st + 0.5*w, m4d_v, width=w, color="#0D9488", label="M4 Fib DN (Lost)")
    ax_c1.bar(x_st + 1.5*w, m4u_v, width=w, color="#DC2626", label="M4b Fib UP (Gained)")
    ax_c1.axhline(0, color="#334155", lw=0.8)
    ax_c1.set_xticks(x_st)
    ax_c1.set_xticklabels([lbl for _, lbl in st_order], fontsize=7.0)
    ax_c1.set_ylabel("Within-Fibroblast Module Z-Score")
    ax_c1.set_ylim(-0.125, 0.185)
    ax_c1.set_title("C1. Dermal Fibroblast Priming Shift\n(GSE130973, 6,063 Fibroblasts, 5 Donors)", fontsize=8.9, pad=6)
    ax_c1.legend(loc="upper right", frameon=True, facecolor="#FFFFFF", edgecolor="#E2E8F0", fontsize=6.6, ncol=2)
    ax_c1.annotate("Priming Loss:\nDN ↓, UP ↑", xy=(3.0, 0.045), xytext=(2.25, 0.105),
                   arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.1),
                   fontsize=7.0, fontweight="bold", color="#B91C1C", ha="center")

    # C2: Human ACL Ligamentocyte Anchor Enrichment (GSE283098, n=9 donors) vs Skin Fibroblasts
    ax_c2 = fig.add_subplot(gs_c[0, 1])
    acl_lig = acl_sc["major_summary"]["Ligamentocytes_Fibroblasts"]["anchors"]
    skin_fib = skin_sc["major_summary"]["Fibroblasts"]["anchors"]
    comp_genes = ["COMP", "THBS4", "THBS2", "EFEMP1", "LOXL1", "COL12A1", "VCAN", "TNXB", "ACKR3", "PI16"]
    y_g = np.arange(len(comp_genes))[::-1]
    acl_pct = [acl_lig.get(g, {}).get("pct_pos", 0.0) for g in comp_genes]
    skin_pct = [skin_fib.get(g, {}).get("pct_pos", 0.0) for g in comp_genes]

    bh = 0.36
    ax_c2.barh(y_g + bh/2, acl_pct, height=bh, color="#7C3AED", alpha=0.90, label="ACL Ligamentocytes (GSE283098)")
    ax_c2.barh(y_g - bh/2, skin_pct, height=bh, color="#0EA5E9", alpha=0.85, label="Skin Fibroblasts (GSE130973)")
    for yi, (ap, sp) in enumerate(zip(acl_pct, skin_pct)):
        if ap >= 45:
            ax_c2.text(ap + 1.5, y_g[yi] + bh/2, f"{ap:.0f}%", va="center", fontsize=6.7, color="#5B21B6", fontweight="bold")
    ax_c2.set_yticks(y_g)
    ax_c2.set_yticklabels(comp_genes, fontsize=7.6, fontweight="bold")
    ax_c2.set_xlabel("% Cells Expressing Target Gene")
    ax_c2.set_xlim(0, 108)
    ax_c2.set_title("C2. Skin Fibroblast vs Human ACL\nLigamentocyte Anchor Detection", fontsize=8.9, pad=6)
    ax_c2.legend(loc="lower right", frameon=True, facecolor="#FFFFFF", edgecolor="#E2E8F0", fontsize=6.6)

    # =========================================================================
    # PANEL D: PAN-BODY HPA 155-CELL-TYPE THREE-COMPARTMENT HEATMAP
    # =========================================================================
    ax_d = fig.add_subplot(outer[1, 1])
    hpa_mods = [
        ("M1_GWAS_ECM", "M1: GWAS\nECM/Mechano"),
        ("M3_Serum_ECM_Clean", "M3: Clean\nSerum ECM"),
        ("M4_Fibroblast_DN_Top100", "M4: Fibroblast\nCollapse DN"),
        ("M4b_Fibroblast_UP_All", "M4b: Fibroblast\nInflamm UP"),
        ("M6_Myeloid_C1q_Mast", "M6: Myeloid/\nC1q/Mast"),
        ("M5_Complement_MAC_HDL", "M5: Serum\nMAC + HDL"),
    ]
    hpa_cts = [
        ("fibro-adipogenic progenitors", "Fibro-adipogenic progenitors (FAP)"),
        ("fibroblasts", "Fibroblasts"),
        ("bone marrow mscs", "Bone marrow MSCs"),
        ("endometrial stromal cells", "Endometrial stromal cells"),
        ("vascular endothelial cells", "Vascular endothelial cells"),
        ("lymphatic endothelial cells", "Lymphatic endothelial cells"),
        ("vascular smooth muscle cells", "Vascular smooth muscle cells"),
        ("schwann cells", "Schwann cells"),
        ("macrophages", "Macrophages"),
        ("mast cells", "Mast cells"),
        ("hepatocytes", "Hepatocytes (Liver)"),
    ]

    mat = np.zeros((len(hpa_cts), len(hpa_mods)))
    fdr_mat = np.ones((len(hpa_cts), len(hpa_mods)))
    for i, (ct_key, _) in enumerate(hpa_cts):
        for j, (m_key, _) in enumerate(hpa_mods):
            rec = hpa["modules"][m_key]["all_cell_types"].get(ct_key, {"mean_z": 0.0, "fdr": 1.0})
            mat[i, j] = rec["mean_z"]
            fdr_mat[i, j] = rec["fdr"]

    # Clip color scale cleanly at [-1.2, +3.2] so Hepatocyte +6.10 doesn't wash out stromal +2.3
    norm = TwoSlopeNorm(vmin=-1.2, vcenter=0.0, vmax=3.0)
    im = ax_d.imshow(mat, cmap="RdBu_r", norm=norm, aspect="auto")

    for i in range(len(hpa_cts)):
        for j in range(len(hpa_mods)):
            val = mat[i, j]
            fdr = fdr_mat[i, j]
            star = "***" if fdr < 1e-4 else ("**" if fdr < 1e-2 else ("*" if fdr < 0.05 else ""))
            txt = f"{val:+.2f}{star}"
            tcol = "#FFFFFF" if (val > 1.75 or val < -0.85) else "#0F172A"
            ax_d.text(j, i, txt, ha="center", va="center", fontsize=6.9,
                      fontweight="bold" if star else "normal", color=tcol)

    # Compartment separator lines
    ax_d.axhline(3.5, color="#0F172A", lw=1.2, ls="--")
    ax_d.axhline(7.5, color="#0F172A", lw=1.2, ls="--")
    ax_d.axhline(9.5, color="#0F172A", lw=1.2, ls="--")

    ax_d.set_xticks(np.arange(len(hpa_mods)))
    ax_d.set_xticklabels([lbl for _, lbl in hpa_mods], fontsize=7.3, fontweight="bold")
    ax_d.set_yticks(np.arange(len(hpa_cts)))
    ax_d.set_yticklabels([lbl for _, lbl in hpa_cts], fontsize=7.6)
    ax_d.set_title("D. Pan-Body HPA 155-Cell-Type Three-Compartment Segregation\n(Mean Within-Gene Z-Score; * FDR<0.05, ** <0.01, *** <1e-4)", fontsize=9.0, pad=8)

    cb_d = fig.colorbar(im, ax=ax_d, fraction=0.032, pad=0.025)
    cb_d.set_label("HPA Pan-Body Z-Score (clipped at +3.0)", fontsize=7.3)
    cb_d.ax.tick_params(labelsize=7.0)

    # Footer attribution
    fig.text(
        0.5, 0.015,
        "Sources: Human Protein Atlas (v24/25, proteinatlas.org/about/licence)  •  NCBI GEO GSE130973 (PMID:32327715), GSE283098 (PMID:41587266), GSE173651 (PMID:41872488), GSE218012  •  Exploratory Research Only.",
        ha="center", va="center", fontsize=7.5, color="#64748B", style="italic"
    )

    plt.savefig(PNG_OUT, dpi=300)
    print(f"Rendered Phase 3 Atlas Plate -> {PNG_OUT}")

if __name__ == "__main__":
    main()
