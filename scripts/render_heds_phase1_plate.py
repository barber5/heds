#!/usr/bin/env python3
"""
Render Publication-Grade Phase 1 hEDS Genotype Synthesis Plate
Reads outputs from:
  - scratch/heds/meta_gwas_results.json
  - scratch/heds/meta_manhattan_points.tsv.gz
  - scratch/heds/q796_fg_ukb_summary.json
  - scratch/heds/avi_*.json
  - scratch/heds/gtex_heds_summary.json (+ /tmp/gtex_heds/*_expr.json)
  - scratch/heds/gnomad_cons_*.json
Outputs:
  /Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75/heds_phase1_genotype_atlas.png
"""

import glob
import gzip
import json
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

SCRATCH = "/Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75/scratch/heds"
OUT_PNG = "/Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75/heds_phase1_genotype_atlas.png"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 11.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "#FFFFFF",
    "axes.facecolor": "#FFFFFF",
})

def load_all_avi():
    avi_map = {}
    for fn in ["avi_core16.json", "avi_finngen_haps.json", "avi_eqtl_leads.json", "avi_csmd1.json", "avi_q17_ukbb_meta.json", "avi_ecm_extra.json", "avi_col5a3_common.json"]:
        p = os.path.join(SCRATCH, fn)
        if not os.path.exists(p):
            continue
        for r in json.load(open(p)):
            ch = str(r.get("chromosome", "")).replace("chr", "")
            pos = int(r.get("position", 0))
            avi_map[(ch, pos)] = r
    return avi_map

def load_gtex_all():
    gtex = {}
    base_d = json.load(open(os.path.join(SCRATCH, "gtex_heds_summary.json")))["expression"]
    for g, v in base_d.items():
        gtex[g] = v["selected_tissues_tpm"]
    # Add extra genes fetched directly to /tmp/gtex_heds
    for g in ["EFEMP1", "COL12A1", "THBS2", "THBS4", "CSMD1", "MYBPC3", "C3", "DNMT1"]:
        p = f"/tmp/gtex_heds/{g}_expr.json"
        if os.path.exists(p):
            rows = json.load(open(p))
            em = {r["tissueSiteDetailId"]: float(r["median"]) for r in rows}
            gtex[g] = em
    return gtex

def load_loeuf():
    out = {}
    for p in glob.glob(os.path.join(SCRATCH, "gnomad_cons_*.json")):
        g = os.path.basename(p).replace("gnomad_cons_", "").replace(".json", "")
        try:
            c = json.load(open(p)).get("data", {}).get("gene", {}).get("gnomad_constraint") or {}
            if c.get("oe_lof_upper") is not None:
                out[g] = float(c["oe_lof_upper"])
        except Exception:
            pass
    return out

def main():
    meta = json.load(open(os.path.join(SCRATCH, "meta_gwas_results.json")))
    q796 = json.load(open(os.path.join(SCRATCH, "q796_fg_ukb_summary.json")))
    avi_map = load_all_avi()
    gtex = load_gtex_all()
    loeuf = load_loeuf()

    fig = plt.figure(figsize=(22, 14.5), dpi=220)
    gs = gridspec.GridSpec(
        2, 2,
        height_ratios=[1.05, 1.0],
        width_ratios=[1.22, 1.0],
        hspace=0.30, wspace=0.26,
        left=0.055, right=0.97, top=0.905, bottom=0.065
    )

    # Super-title
    lam = meta["genomic_inflation"]["lambda_meta_fe_maf1pct"]
    n_ov = meta["qc_counts"]["overlap_harmonized"]
    fig.suptitle(
        "Hypermobile EDS & Joint Hypermobility — Phase 1 Cross-Biobank Genotype & AlphaGenome Functional Atlas",
        fontsize=16, fontweight="bold", y=0.968, color="#0F172A"
    )
    fig.text(
        0.5, 0.932,
        f"Primary Meta-Analysis: FinnGen R13 M13_HYPERMOBILITY (2,199 cases / 483,310 ctrls) + UKB PheCode 728.2 (416 cases / 378,711 ctrls) = 2,615 cases / 862,021 ctrls (N = 864,636; {n_ov:,} variants; λGC = {lam:.3f})\n"
        "Clinical EDS Audit: FinnGen R12 + Pan-UKBB Q79.6 (472 cases; N = 920,890)  |  FinnGen R13 Q17_WIDE (465 cases)  |  UKB 442,634-WGS SV Audit (0 genome-wide SVs)",
        ha="center", fontsize=8.9, color="#475569", linespacing=1.35
    )

    # =========================================================================
    # PANEL A: CROSS-BIOBANK MANHATTAN PLOT
    # =========================================================================
    axA = fig.add_subplot(gs[0, 0])
    chrom_order = [str(i) for i in range(1, 23)] + ["23"]
    pts_by_chr = {c: [[], []] for c in chrom_order}
    max_pos = {c: 1 for c in chrom_order}
    manh_path = os.path.join(SCRATCH, "meta_manhattan_points.tsv.gz")
    with gzip.open(manh_path, "rt") as fh:
        fh.readline()
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            ch = cols[0]
            if ch not in pts_by_chr:
                continue
            pos = int(cols[1])
            mlp = float(cols[7])
            if pos > max_pos[ch]:
                max_pos[ch] = pos
            # Downsample low points aggressively to keep SVG/PNG crisp & fast
            if mlp < 1.5 and (pos % 7 != 0):
                continue
            pts_by_chr[ch][0].append(pos)
            pts_by_chr[ch][1].append(mlp)

    offsets = {}
    centers = []
    cur = 0
    gap = 2.5e7
    for c in chrom_order:
        offsets[c] = cur
        centers.append(cur + max_pos[c] / 2.0)
        cur += max_pos[c] + gap

    col_pair = ["#1D4ED8", "#64748B"]
    y_max = 8.8
    for idx_c, c in enumerate(chrom_order):
        xs = np.array(pts_by_chr[c][0], dtype=float) + offsets[c]
        ys = np.array(pts_by_chr[c][1], dtype=float)
        if len(ys) == 0:
            continue
        y_max = max(y_max, float(ys.max()) + 1.0)
        axA.scatter(xs, ys, s=7, color=col_pair[idx_c % 2], alpha=0.65, linewidths=0, rasterized=True)

    # Highlight prioritized & replicated loci on Manhattan plot
    targets = meta["targets"]
    callouts = []
    highlight_specs = [
        ("EFEMP1_rs3791679", "EFEMP1", "#DC2626"),
        ("SNED1_rs4417704", "SNED1", "#DC2626"),
        ("FNDC1_rs62432291", "FNDC1", "#DC2626"),
        ("KCNE2_rs1467847", "KCNE2", "#DC2626"),
        ("PIEZO1_rs78579285", "PIEZO1", "#DC2626"),
        ("SMURF2_rs6504249", "SMURF2", "#DC2626"),
        ("LOXL1_rs60071557", "LOXL1", "#DC2626"),
        ("THBS2_rs1040", "THBS2", "#DC2626"),
        ("COL12A1_rs41269313", "COL12A1", "#DC2626"),
        ("SPI1_chr11_47375454", "SPI1/PSMC3", "#7C3AED"),
        ("ACKR3_rs2708184", "ACKR3 (null)", "#0F766E"),
    ]
    for lbl, short, col in highlight_specs:
        r = targets.get(lbl, {})
        m = r.get("m13_ukb_meta")
        if not m:
            continue
        ch = r["chrom"]
        if ch not in offsets:
            continue
        x = offsets[ch] + r["pos"]
        y = m["mlog10p_fe"]
        axA.scatter([x], [y], s=42, color=col, edgecolor="white", linewidth=0.8, zorder=6)
        callouts.append((x, y, short, col))

    # Also plot top clumped novel/suggestive common meta hits (p < 1e-5)
    top_clumped = meta.get("clumped_meta_common_p1e5", [])
    gene_override = {
        ("4", 13022827): "chr4:13Mb",
        ("21", 24408437): "chr21:24Mb",
        ("4", 121659720): "ANXA5",
        ("21", 30049595): "GRIK1",
        ("1", 159950196): "IGSF9",
        ("19", 650931): "RNF126",
        ("16", 7216099): "RBFOX1",
        ("3", 45165390): "CDCP1",
    }
    for h in top_clumped[:8]:
        ch = h["chrom"]
        if ch not in offsets:
            continue
        x = offsets[ch] + h["pos"]
        y = h["mlog10p_fe"]
        g = gene_override.get((ch, h["pos"]), (h.get("gene") or f"chr{ch}").split(",")[0])
        axA.scatter([x], [y], s=52, color="#D97706", edgecolor="#1E293B", linewidth=0.7, marker="D", zorder=7)
        callouts.append((x, y, g, "#B45309"))

    # Threshold lines
    axA.axhline(-math.log10(5e-8), color="#DC2626", ls="--", lw=1.0, alpha=0.85)
    axA.axhline(-math.log10(1e-5), color="#D97706", ls=":", lw=1.0, alpha=0.85)
    axA.text(cur * 0.01, -math.log10(5e-8) + 0.16, "Genome-wide (5×10⁻⁸)", ha="left", fontsize=7.8, color="#DC2626")
    axA.text(cur * 0.01, -math.log10(1e-5) + 0.16, "Suggestive (1×10⁻⁵)", ha="left", fontsize=7.8, color="#B45309")

    # Place labels cleanly with explicit non-overlapping offsets
    custom_manh_off = {
        "chr4:13Mb": (-9e7, 0.55),
        "ANXA5": (8e7, 0.65),
        "chr21:24Mb": (-5e7, 0.95),
        "GRIK1": (5e7, 0.42),
        "IGSF9": (1e7, 0.55),
        "RNF126": (-7e7, 0.85),
        "RBFOX1": (0, 0.58),
        "CDCP1": (0, 0.55),
        "EFEMP1": (0, 0.62),
        "PIEZO1": (0, 0.62),
        "SMURF2": (4e7, 0.65),
        "THBS2": (0, 0.60),
        "SNED1": (4e7, 0.62),
        "ACKR3 (null)": (0, 0.72),
    }
    for x, y, txt, col in callouts:
        if txt not in custom_manh_off:
            continue
        dx, dy = custom_manh_off[txt]
        axA.annotate(
            txt, xy=(x, y), xytext=(x + dx, y + dy),
            fontsize=7.7, fontweight="bold", color=col, ha="center",
            arrowprops=dict(arrowstyle="-", color=col, lw=0.65, alpha=0.7),
            zorder=8
        )

    axA.set_xticks(centers)
    axA.set_xticklabels([c if c != "23" else "X" for c in chrom_order], fontsize=7.5)
    axA.set_xlim(-1.5e7, cur + 1.5e7)
    axA.set_ylim(0, max(y_max + 0.9, 9.0))
    axA.set_xlabel("Chromosome (GRCh38)")
    axA.set_ylabel("−log₁₀(Meta-Analysis P)")
    axA.set_title("A. Cross-Biobank Hypermobility GWAS Meta-Analysis (N = 864,636; MAF ≥ 0.5% Both)")
    legA = [
        Line2D([0], [0], marker="D", color="w", markerfacecolor="#D97706", markeredgecolor="#1E293B", markersize=6.5, label="Top meta-analysis loci (p < 10⁻⁵)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#DC2626", markersize=6.5, label="Replicated Beighton ECM / mechanosensor loci"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#7C3AED", markersize=6.5, label="Petrucci-Nelson 2025 chr11 locus (SPI1/PSMC3)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#0F766E", markersize=6.5, label="Petrucci-Nelson 2025 ACKR3 lead (null in EHR)"),
    ]
    axA.legend(handles=legA, loc="upper left", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.92, edgecolor="#CBD5E1")

    # =========================================================================
    # PANEL B: CROSS-COHORT REPLICATION FOREST PLOT
    # =========================================================================
    axB = fig.add_subplot(gs[0, 1])
    forest_order = [
        ("ACKR3_rs2708184", "ACKR3 (rs2708184) [PN25]", "PN25"),
        ("ACKR3_eQTL_rs1669778", "ACKR3 eQTL (rs1669778)", "PN25"),
        ("KCNV1_rs16880769", "KCNV1 (rs16880769) [PN25]", "PN25"),
        ("SPI1_chr11_47375454", "SPI1 (chr11:47.38Mb) [PN25]", "PN25_chr11"),
        ("PSMC3_rs56007045", "PSMC3 (rs56007045) [PN25]", "PN25_chr11"),
        ("FNDC1_rs62432291", "FNDC1 (rs62432291) [ECM]", "ECM"),
        ("EFEMP1_rs3791679", "EFEMP1 (rs3791679) [ECM]", "ECM"),
        ("SNED1_rs4417704", "SNED1 (rs4417704) [ECM]", "ECM"),
        ("KCNE2_rs1467847", "KCNE2 (rs1467847) [Ion]", "ECM"),
        ("PIEZO1_rs78579285", "PIEZO1 (rs78579285) [Mech]", "ECM"),
        ("SMURF2_rs6504249", "SMURF2 (rs6504249) [TGF-β]", "ECM"),
        ("LOXL1_rs60071557", "LOXL1 (rs60071557) [ECM]", "ECM"),
        ("THBS2_rs1040", "THBS2 (rs1040) [ECM]", "ECM"),
        ("COL12A1_rs41269313", "COL12A1 (rs41269313) [ECM]", "ECM"),
        ("COL5A3_C3P1_rs188814495", "COL5A3/C3P1 (rs188814495)*", "FIN"),
    ]
    y_pos = np.arange(len(forest_order))[::-1]
    axB.axvline(0.0, color="#334155", ls="--", lw=1.0, alpha=0.8)

    # Shaded category bands
    for i, (_, _, cat) in enumerate(forest_order):
        if cat == "PN25":
            axB.axhspan(y_pos[i] - 0.5, y_pos[i] + 0.5, color="#F0FDFA", alpha=0.75, zorder=0)
        elif cat == "PN25_chr11":
            axB.axhspan(y_pos[i] - 0.5, y_pos[i] + 0.5, color="#F5F3FF", alpha=0.75, zorder=0)
        elif cat == "FIN":
            axB.axhspan(y_pos[i] - 0.5, y_pos[i] + 0.5, color="#FEF3C7", alpha=0.65, zorder=0)

    # Map labels to q796 keys
    q796_key_map = {
        "SPI1_chr11_47375454": "SPI1_47375454",
    }

    for i, (lbl, disp, cat) in enumerate(forest_order):
        y = y_pos[i]
        r = targets.get(lbl, {})
        m = r.get("m13_ukb_meta")
        if m:
            # FinnGen R13 M13
            axB.errorbar(m["beta_fg"], y + 0.22, xerr=1.96 * m["se_fg"], fmt="o", ms=4.5, color="#2563EB", elinewidth=1.1, capsize=2, zorder=4)
            # UKB 728.2
            axB.errorbar(m["beta_ukb"], y, xerr=1.96 * m["se_ukb"], fmt="s", ms=4.2, color="#059669", elinewidth=1.0, capsize=2, alpha=0.85, zorder=4)
            # Primary Meta (FG R13 + UKB 728.2)
            axB.errorbar(m["beta_fe"], y - 0.22, xerr=1.96 * m["se_fe"], fmt="D", ms=5.2, color="#111827", elinewidth=1.4, capsize=2.2, zorder=5)
        elif r.get("fg_m13_raw"):
            fg0 = r["fg_m13_raw"][0]
            axB.errorbar(fg0["beta"], y + 0.15, xerr=1.96 * fg0["se"], fmt="o", ms=4.8, color="#2563EB", elinewidth=1.2, capsize=2, zorder=4)

        # Q79.6 Clinical EDS meta (FinnGen R12 + Pan-UKBB)
        qk = q796_key_map.get(lbl, lbl)
        qr = q796.get(qk)
        if qr and qr.get("meta_beta") is not None and qr.get("meta_se") is not None:
            axB.errorbar(qr["meta_beta"], y - 0.01, xerr=1.96 * qr["meta_se"], fmt="^", ms=5.0, color="#DC2626", elinewidth=1.1, capsize=2, alpha=0.9, zorder=6)

    # Mark Petrucci-Nelson reported ACKR3 OR=1.29 (beta=+0.255) reference star
    axB.scatter([0.2546], [y_pos[0] + 0.22], marker="*", s=110, color="#0F766E", edgecolor="black", lw=0.5, zorder=8)
    axB.text(0.27, y_pos[0] + 0.24, "PN25 OR=1.29", fontsize=7.2, color="#0F766E", fontweight="bold", va="center")

    axB.set_yticks(y_pos)
    axB.set_yticklabels([x[1] for x in forest_order], fontsize=8.3)
    axB.set_xlim(-1.15, 0.72)
    axB.set_xlabel("Log-Odds Effect Size β (95% CI, ALT Allele)")
    axB.set_title("B. Cross-Cohort Effect Sizes: Hypermobility Meta vs. Clinical EDS (Q79.6)")
    legB = [
        Line2D([0], [0], marker="o", color="#2563EB", ms=5, lw=1.1, label="FinnGen R13 M13 (2,199 cases)"),
        Line2D([0], [0], marker="s", color="#059669", ms=4.5, lw=1.1, label="UKB PheCode 728.2 (416 cases)"),
        Line2D([0], [0], marker="D", color="#111827", ms=5.2, lw=1.4, label="Meta M13+UKB (2,615 cases)"),
        Line2D([0], [0], marker="^", color="#DC2626", ms=5.2, lw=1.1, label="FG+UKB Q79.6 EDS (472 cases)"),
    ]
    axB.legend(handles=legB, loc="lower left", fontsize=7.5, frameon=True, facecolor="white", edgecolor="#CBD5E1")

    # =========================================================================
    # PANEL C: ALPHAGENOME AVI PHRED vs CROSS-BIOBANK -LOG10(P)
    # =========================================================================
    axC = fig.add_subplot(gs[1, 0])
    mod_colors = {
        "AlphaMissense": "#DC2626",
        "PRO-cap": "#7C3AED",
        "Splicing": "#EA580C",
        "Cactus": "#2563EB",
        "PhastCons 470": "#0284C7",
        "DNASE-seq": "#059669",
        "ChIP-Histone": "#0D9488",
    }
    axC.axhspan(20, 30, color="#FEE2E2", alpha=0.45, zorder=0)
    axC.axhspan(13, 20, color="#FEF3C7", alpha=0.38, zorder=0)
    axC.axhspan(10, 13, color="#E0F2FE", alpha=0.35, zorder=0)
    axC.axhline(20, color="#DC2626", ls="--", lw=0.8, alpha=0.6)
    axC.axhline(13, color="#D97706", ls=":", lw=0.8, alpha=0.6)
    axC.axhline(10, color="#0284C7", ls=":", lw=0.8, alpha=0.6)
    axC.text(7.75, 20.3, "Top 1% Genome (Phred ≥ 20)", fontsize=7.6, ha="right", color="#B91C1C")
    axC.text(7.75, 13.3, "Top 5% (Phred ≥ 13)", fontsize=7.6, ha="right", color="#B45309")
    axC.text(7.75, 10.3, "Top 10% (Phred ≥ 10)", fontsize=7.6, ha="right", color="#0369A1")

    # Gather points: x = best -log10(p) across primary M13+UKB meta or Q79.6 meta or FinnGen R13
    avi_pts = [
        ("FNDC1 (rs62432291)", "6", 159200055, "FNDC1_rs62432291", None),
        ("EFEMP1 (rs3791679)", "2", 55869757, "EFEMP1_rs3791679", None),
        ("SMURF2 (rs6504249)", "17", 64680031, "SMURF2_rs6504249", None),
        ("GDF5 (rs143384)", "20", 35437976, "GDF5_chr20_35437976", None),
        ("ACKR3 eQTL (rs1669778)", "2", 236642636, "ACKR3_eQTL_rs1669778", None),
        ("PIEZO1 (rs78579285)", "16", 88746652, "PIEZO1_rs78579285", None),
        ("CMYA5/THBS4 (Q79.6)", "5", 79850587, "CMYA5_THBS4_chr5_79850587", "CMYA5_THBS4_chr5_79850587"),
        ("COL12A1 (rs41269313)", "6", 75195128, "COL12A1_rs41269313", None),
        ("COL5A3 (rs12971542)", "19", 10008024, "COL5A3_common_rs12971542", None),
        ("SLC39A13 eQTL (rs2293576)", "11", 47413435, "SLC39A13_eQTL_rs2293576", None),
        ("KCNE2 (rs1467847)", "21", 34342245, "KCNE2_rs1467847", None),
        ("MYBPC3 (chr11:47.35Mb)", "11", 47351198, "MYBPC3_chr11_47351198", None),
        ("FBLN2 (R13 Q17W)", "3", 13534031, "FBLN2_chr3_13534031", None),
        ("COL5A3 splice (rs188428661)", "19", 10002008, "COL5A3_splice_rs188428661", None),
        ("TMED2 (Q79.6)", "12", 123592974, "TMED2_chr12_123592974", "TMED2_chr12_123592974"),
        ("SPI1 (chr11:47.38Mb)", "11", 47375454, "SPI1_chr11_47375454", None),
        ("COL5A3/C3P1 (rs188814495)", "19", 10037603, "COL5A3_C3P1_rs188814495", None),
        ("SNED1 (rs4417704)", "2", 240907156, "SNED1_rs4417704", None),
        ("PSMC3 (rs56007045)", "11", 47428313, "PSMC3_rs56007045", None),
        ("HTR3A (R13 M13)", "11", 113964065, "HTR3A_rs1281675641", None),
        ("ACKR3 tag (rs2708184)", "2", 236643684, "ACKR3_rs2708184", None),
        ("KCNV1 tag (rs16880769)", "8", 110513641, "KCNV1_rs16880769", None),
        ("CSMD1 (R13 Q17W)", "8", 4669970, "CSMD1_chr8_4669970", None),
    ]

    pts_plot = []
    for name, ch, pos, tkey, qkey in avi_pts:
        av = avi_map.get((ch, pos))
        if not av:
            continue
        phred = av["avi_phred"]
        mod = av.get("top_modality", "Cactus")
        # Choose strongest genetic evidence -log10(p) across M13+UKB meta, Q79.6 meta, or FinnGen R13
        best_p = 1.0
        r = targets.get(tkey, {})
        if r.get("m13_ukb_meta"):
            best_p = min(best_p, r["m13_ukb_meta"]["p_fe"])
        elif r.get("fg_m13_raw"):
            best_p = min(best_p, r["fg_m13_raw"][0]["p"])
        if r.get("fg_q17"):
            best_p = min(best_p, r["fg_q17"]["p"])
        if qkey and qkey in q796 and q796[qkey].get("meta_p") is not None:
            best_p = min(best_p, q796[qkey]["meta_p"])
        x = -math.log10(max(best_p, 1e-12))
        col = mod_colors.get(mod, "#475569")
        pts_plot.append((x, phred, name, col, mod))

    # Draw dashed connector between ACKR3 tag (rs2708184) and ACKR3 eQTL (rs1669778)
    p_tag = [p for p in pts_plot if "ACKR3 tag" in p[2]]
    p_eqtl = [p for p in pts_plot if "ACKR3 eQTL" in p[2]]
    if p_tag and p_eqtl:
        axC.annotate(
            "", xy=(p_eqtl[0][0], p_eqtl[0][1]), xytext=(p_tag[0][0], p_tag[0][1]),
            arrowprops=dict(arrowstyle="->", color="#7C3AED", lw=1.2, ls="--", alpha=0.8)
        )
        axC.text((p_tag[0][0] + p_eqtl[0][0]) / 2 + 0.08, (p_tag[0][1] + p_eqtl[0][1]) / 2, "1.05 kb\neQTL shift", fontsize=7.2, color="#6D28D9", fontweight="bold")

    # Custom label offsets to prevent any collisions
    manual_off = {
        "FNDC1 (rs62432291)": (0.14, 0.3),
        "EFEMP1 (rs3791679)": (0.14, 0.25),
        "SMURF2 (rs6504249)": (0.14, 0.45),
        "GDF5 (rs143384)": (0.14, 0.45),
        "ACKR3 eQTL (rs1669778)": (0.05, 1.35),
        "PIEZO1 (rs78579285)": (-0.14, 0.55),
        "CMYA5/THBS4 (Q79.6)": (-0.10, 1.15),
        "COL12A1 (rs41269313)": (0.14, 0.45),
        "COL5A3 (rs12971542)": (0.14, -0.35),
        "SLC39A13 eQTL (rs2293576)": (0.14, 0.45),
        "KCNE2 (rs1467847)": (0.14, -0.35),
        "MYBPC3 (chr11:47.35Mb)": (-0.08, -1.25),
        "FBLN2 (R13 Q17W)": (-0.15, 0.85),
        "COL5A3 splice (rs188428661)": (0.14, -0.35),
        "TMED2 (Q79.6)": (-0.15, 0.8),
        "SPI1 (chr11:47.38Mb)": (0.14, -0.25),
        "COL5A3/C3P1 (rs188814495)": (-0.15, 0.85),
        "SNED1 (rs4417704)": (0.14, -0.45),
        "PSMC3 (rs56007045)": (0.14, -0.45),
        "HTR3A (R13 M13)": (-0.15, 0.85),
        "ACKR3 tag (rs2708184)": (0.16, 0.7),
        "KCNV1 tag (rs16880769)": (0.16, -0.9),
        "CSMD1 (R13 Q17W)": (-0.15, 0.85),
    }

    for x, ph, name, col, mod in pts_plot:
        axC.scatter([x], [ph], s=68, color=col, edgecolor="#0F172A", linewidth=0.7, zorder=5)
        dx, dy = manual_off.get(name, (0.12, 0.35))
        ha = "right" if dx < 0 else "left"
        axC.text(x + dx, ph + dy, name, fontsize=7.4, color="#0F172A", fontweight="bold" if ph >= 14 else "normal", ha=ha, va="center", zorder=6)

    axC.set_xlim(-0.15, 8.2)
    axC.set_ylim(-0.8, 29.2)
    axC.set_xlabel("Best Cross-Biobank Genetic Evidence  −log₁₀(P)")
    axC.set_ylabel("AlphaGenome AVI Phred Score")
    axC.set_title("C. AlphaGenome Variant Impact (AVI) vs. Cross-Biobank Genetic Association")
    legC = [Line2D([0], [0], marker="o", color="w", markerfacecolor=c, markeredgecolor="#0F172A", ms=6.5, label=m) for m, c in mod_colors.items()]
    axC.legend(handles=legC, loc="upper right", fontsize=7.4, ncol=2, frameon=True, facecolor="white", edgecolor="#CBD5E1", title="Dominant AVI Modality", title_fontsize=7.6)

    # =========================================================================
    # PANEL D: GTEx v10 TISSUE EXPRESSION HEATMAP + gnomAD v4 LOEUF SIDEBAR
    # =========================================================================
    sub_gs = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 1], width_ratios=[3.6, 1.15], wspace=0.06)
    axD1 = fig.add_subplot(sub_gs[0, 0])
    axD2 = fig.add_subplot(sub_gs[0, 1], sharey=axD1)

    heat_genes = [
        "EFEMP1", "COL12A1", "FBLN2", "COL5A1", "LOXL1", "PIEZO1",
        "PSMC3", "SLC39A13", "SMURF2", "COL5A3", "THBS2", "SNED1",
        "ACKR3", "THBS4", "FNDC1", "TNXB", "SPI1", "CSMD1", "HTR3A", "KCNV1"
    ]
    tissues = [
        ("Cells_Cultured_fibroblasts", "Fibroblast"),
        ("Artery_Tibial", "Artery"),
        ("Nerve_Tibial", "Tibial\nNerve"),
        ("Skin_Sun_Exposed_Lower_leg", "Skin"),
        ("Colon_Sigmoid", "Colon"),
        ("Whole_Blood", "Blood"),
    ]
    mat = np.zeros((len(heat_genes), len(tissues)))
    raw_mat = np.zeros_like(mat)
    for i, g in enumerate(heat_genes):
        gd = gtex.get(g, {})
        for j, (tk, _) in enumerate(tissues):
            val = float(gd.get(tk) or 0.0)
            raw_mat[i, j] = val
            mat[i, j] = math.log10(val + 1.0)

    im = axD1.imshow(mat, aspect="auto", cmap="YlGnBu", vmin=0, vmax=3.0)
    for i in range(len(heat_genes)):
        for j in range(len(tissues)):
            v = raw_mat[i, j]
            txt = f"{v:.0f}" if v >= 10 else (f"{v:.1f}" if v >= 0.1 else "0")
            tcol = "white" if mat[i, j] > 1.75 else "#1E293B"
            axD1.text(j, i, txt, ha="center", va="center", fontsize=6.9, color=tcol, fontweight="bold" if v >= 50 else "normal")

    axD1.set_xticks(range(len(tissues)))
    axD1.set_xticklabels([t[1] for t in tissues], fontsize=8.2)
    axD1.set_yticks(range(len(heat_genes)))
    axD1.set_yticklabels(heat_genes, fontsize=8.4, fontweight="bold")
    axD1.set_title("D. GTEx v10 Tissue TPM & gnomAD v4 LOEUF", loc="left")

    # Sidebar: gnomAD v4 LOEUF bars
    lvals = [loeuf.get(g, np.nan) for g in heat_genes]
    bar_cols = ["#DC2626" if (not math.isnan(v) and v < 0.6) else ("#F59E0B" if (not math.isnan(v) and v < 1.0) else "#94A3B8") for v in lvals]
    y_idx = np.arange(len(heat_genes))
    axD2.barh(y_idx, [0 if math.isnan(v) else min(v, 1.6) for v in lvals], color=bar_cols, height=0.72, edgecolor="none")
    axD2.axvline(0.6, color="#DC2626", ls="--", lw=0.9, alpha=0.8)
    for i, v in enumerate(lvals):
        if not math.isnan(v):
            axD2.text(min(v, 1.6) + 0.04, i, f"{v:.2f}", va="center", fontsize=7.0, color="#1E293B")
    axD2.set_xlim(0, 1.95)
    axD2.set_xlabel("LOEUF", fontsize=8.5)
    axD2.tick_params(axis="y", left=False, labelleft=False)
    axD2.set_title("Constraint", fontsize=9.5, fontweight="bold")

    # Footer caption (2-line wrapped)
    fig.text(
        0.055, 0.010,
        "Data sources: FinnGen R13 (M13_HYPERMOBILITY, Q17_EHLER_SYNDR_WIDE), FinnGen R12 + Pan-UKBB (Q17_EHLER_SYNDR), UK Biobank SAIGE PheCode 728.2 (GCST90436689), UKB 442,634-WGS SV GWAS (GCST90936092/7377/1819),\n"
        "Beighton 64K (GCST003998), Petrucci-Nelson et al. 2025 (PMID 41001447), GTEx Portal v10, gnomAD v4, and Google DeepMind AlphaGenome AVI. *COL5A3/C3P1 rs188814495 is 31–38× Finnish-enriched. Research exploration only; not medical advice.",
        fontsize=7.3, color="#64748B", linespacing=1.35
    )

    fig.savefig(OUT_PNG, dpi=220)
    print("Rendered:", OUT_PNG)

if __name__ == "__main__":
    main()
