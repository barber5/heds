#!/usr/bin/env python3
"""
Phase 3 Stage C: Virtual Spatial Projection of hEDS Multi-Omic Modules onto
Homeostatic Adult Human Skin 10x Visium Spatial Transcriptomics WITH H&E
(GSE173651, PMID: 41872488; 6 tissue sections across 2 donors / 3 blocks, ~15,024 spots).

Computes:
  1) Anatomical skin domain annotation (Epidermis, Papillary Dermis, Reticular Dermis,
     Perivascular/Adventitial, Appendage/Eccrine, Subcutaneous/Fascia)
  2) Continuous physical depth from Epidermal boundary (micrometers)
  3) Moran's I spatial autocorrelation (6-neighbor Visium hexagonal graph, 1,000 perms)
  4) 1-Hop spatial boundary coupling Z-scores between hEDS ECM/PI16+ hotspots,
     ACKR3/PIEZO1 perivascular niches, and CLEC10A/C1QA/TPSAB1 myeloid/mast niches
  5) Negative control check of Hepatic Complement MAC (C8A/B/G/C9) in adult human skin
  6) Slide-by-slide replication across all 6 sections + export of per-spot arrays for H&E plotting
"""
import glob
import gzip
import json
import os
import numpy as np
import pandas as pd
from scipy import io as sp_io
from scipy import sparse, stats
from scipy.spatial import cKDTree
from sklearn.decomposition import TruncatedSVD
from sklearn.neighbors import NearestNeighbors
import igraph as ig
import leidenalg

OUT_DIR = "/Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75/scratch/heds"
os.makedirs(OUT_DIR, exist_ok=True)

VIS_DIR = "forge3d_bio/data/heds_spatial/skin_visium_173651"
FIB_XLSX = "forge3d_bio/data/heds_proteomics/fibroblasts/cells2022/Supplementary materials/Table S2.xlsx"

def parse_eu_float(x):
    if pd.isna(x):
        return np.nan
    if isinstance(x, (int, float)):
        return float(x)
    try:
        return float(str(x).strip().replace(",", "."))
    except Exception:
        return np.nan

def load_modules():
    df = pd.read_excel(FIB_XLSX, sheet_name="hEDS-HSD vs control", header=0)
    gene_col = [c for c in df.columns if "Gene" in str(c) and "Symbol" in str(c)][0]
    fc_col = [c for c in df.columns if "Fold" in str(c)][0]
    df["gene"] = df[gene_col].astype(str).str.strip()
    df["fc"] = df[fc_col].apply(parse_eu_float)
    df = df.dropna(subset=["gene", "fc"])
    dn = df[df["fc"] < 0].sort_values("fc", ascending=True)["gene"].tolist()
    up = df[df["fc"] > 0].sort_values("fc", ascending=False)["gene"].tolist()
    return {
        "M1_GWAS_ECM": [
            "FNDC1", "EFEMP1", "SMURF2", "PIEZO1", "LOXL1", "THBS2", "THBS4",
            "COL12A1", "COL5A3", "SNED1", "TNXB", "VCAN", "ABI3BP", "FBLN2"
        ],
        "M2_GWAS_NeuroVasc": ["ACKR3", "SLC39A13", "PSMC3", "SPI1"],
        "M3_Serum_ECM_Clean": [
            "MYOC", "COMP", "SMOC2", "SPOCK1", "PDGFRA", "BMP4",
            "COL18A1", "COL6A3", "CAVIN2", "MAN2A1", "CA14"
        ],
        "M4_Fibroblast_DN_Top100": dn[:100],
        "M4_Fibroblast_DN_All": dn,
        "M4b_Fibroblast_UP_All": up,
        "M5_Complement_MAC_HDL": [
            "C8B", "C8G", "C8A", "C9", "C3", "CFB", "CFI", "C4BPB", "PON1", "SAA4"
        ],
        "M6_Myeloid_C1q_Mast": [
            "CLEC10A", "C1QA", "C1QB", "C1QC", "C1R", "C1S", "TPSAB1", "TPSB2", "CPA3", "KIT"
        ],
        "Sig_PI16_Universal": ["PI16", "CD34", "MFAP5", "DPP4", "FBN1", "SLPI", "PCOLCE2"],
        "Sig_COMP_MYOC_Anchor": ["COMP", "MYOC", "TNXB", "EFEMP1", "LOXL1", "THBS2", "SMOC2"],
        "Sig_ACKR3_PIEZO1_Vasc": ["ACKR3", "PIEZO1", "PECAM1", "CAVIN2", "VWF", "CLDN5", "ACTA2"],
        "Sig_Mast_Myeloid": ["TPSAB1", "TPSB2", "CPA3", "CLEC10A", "C1QA", "C1QB", "CD68"],
    }

def score_modules(X_log, gene_to_idx, modules):
    X_csc = X_log.tocsc()
    n = X_log.shape[0]
    scores = {}
    detect_pct = {}
    for mname, glist in modules.items():
        idxs = [gene_to_idx[g] for g in glist if g in gene_to_idx]
        if not idxs:
            scores[mname] = np.zeros(n, dtype=np.float32)
            detect_pct[mname] = 0.0
            continue
        sub = X_csc[:, idxs].toarray().astype(np.float32)
        detect_pct[mname] = round(float((sub > 0).mean() * 100.0), 2)
        mu, sd = sub.mean(axis=0), sub.std(axis=0)
        keep = sd > 1e-6
        if not np.any(keep):
            scores[mname] = np.zeros(n, dtype=np.float32)
            continue
        z = (sub[:, keep] - mu[keep]) / sd[keep]
        scores[mname] = z.mean(axis=1)
    return scores, detect_pct

def build_visium_hex_adj(rows, cols):
    """Exact 1-hop Visium hexagonal adjacency matrix (binary symmetric, zero diagonal)."""
    # In 10x Visium hexagonal array coordinates:
    # Neighbors of (r, c) are (r, c±2) and (r±1, c±1)
    coord_to_idx = {(int(r), int(c)): i for i, (r, c) in enumerate(zip(rows, cols))}
    n = len(rows)
    rr, cc = [], []
    offsets = [(0, -2), (0, 2), (-1, -1), (-1, 1), (1, -1), (1, 1)]
    for i, (r, c) in enumerate(zip(rows, cols)):
        for dr, dc in offsets:
            j = coord_to_idx.get((int(r) + dr, int(c) + dc))
            if j is not None:
                rr.append(i)
                cc.append(j)
    W = sparse.csr_matrix((np.ones(len(rr), dtype=np.float32), (rr, cc)), shape=(n, n))
    return W

def morans_i_perm(x, W, n_perm=500, seed=42):
    x = np.asarray(x, dtype=np.float64)
    n = len(x)
    xc = x - x.mean()
    denom = np.dot(xc, xc)
    S0 = float(W.sum())
    if denom <= 1e-12 or S0 <= 0:
        return 0.0, 0.0, 1.0
    I_obs = (n / S0) * float(xc @ (W @ xc)) / denom
    rng = np.random.default_rng(seed)
    I_perm = np.empty(n_perm, dtype=np.float64)
    for k in range(n_perm):
        xp = rng.permutation(xc)
        I_perm[k] = (n / S0) * float(xp @ (W @ xp)) / denom
    mu, sd = I_perm.mean(), I_perm.std()
    z = (I_obs - mu) / sd if sd > 1e-12 else 0.0
    p = float((np.sum(I_perm >= I_obs) + 1) / (n_perm + 1))
    return round(float(I_obs), 4), round(float(z), 2), p

def boundary_coupling_z(mask_a, mask_b, W, restrict_mask=None, n_perm=1000, seed=42):
    """
    1-hop spatial boundary coupling Z-score between hotspot A and hotspot B:
    Counts 1-hop edges connecting spots in A to spots in B (optionally restricted to dermis
    so epidermal/subcutaneous tissue exclusion doesn't create spurious colocalization!).
    Compares against n_perm random permutations of B within restrict_mask.
    """
    if restrict_mask is not None:
        idx = np.where(restrict_mask)[0]
        W_sub = W[idx][:, idx].tocsr()
        a = np.asarray(mask_a[idx], dtype=np.float64)
        b = np.asarray(mask_b[idx], dtype=np.float64)
    else:
        W_sub = W.tocsr()
        a = np.asarray(mask_a, dtype=np.float64)
        b = np.asarray(mask_b, dtype=np.float64)

    if a.sum() < 5 or b.sum() < 5:
        return {"obs_edges": 0, "exp_edges": 0.0, "fold": 1.0, "z": 0.0, "p": 1.0}

    Wa = W_sub @ a  # number of A-neighbors for each spot
    obs = float(np.dot(Wa, b))
    rng = np.random.default_rng(seed)
    nulls = np.empty(n_perm, dtype=np.float64)
    for k in range(n_perm):
        bp = rng.permutation(b)
        nulls[k] = float(np.dot(Wa, bp))
    mu, sd = nulls.mean(), nulls.std()
    z = (obs - mu) / sd if sd > 1e-12 else 0.0
    p = float((np.sum(np.abs(nulls - mu) >= abs(obs - mu)) + 1) / (n_perm + 1))
    return {
        "obs_edges": int(round(obs)),
        "exp_edges": round(float(mu), 1),
        "fold": round(float(obs / max(mu, 1e-6)), 3),
        "z": round(float(z), 2),
        "p": p,
    }

def annotate_skin_domains(X_log, gene_to_idx):
    """Score canonical histological skin layer panels and assign each spot to its dominant skin domain."""
    domain_markers = {
        "Epidermis": ["KRT1", "KRT10", "KRT14", "KRT5", "DMKN", "KRTDAP", "DSP", "SBSN"],
        "Papillary_Dermis": ["APCDD1", "COL18A1", "COL6A5", "WIF1", "NKD2", "COL13A1", "COL23A1"],
        "Reticular_Dermis": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "SFRP2", "MFAP5", "FBLN1", "COMP", "LOXL1"],
        "Perivascular_Adventitial": ["PECAM1", "VWF", "ACTA2", "MYH11", "TAGLN", "RGS5", "CD34", "PI16", "ACKR3", "CCL19"],
        "Appendage_Eccrine": ["DCD", "AQP5", "KRT19", "SCGB2A2", "SCGB1D2", "MUCL1", "KRT7", "PIP"],
        "Subcutis_Adipose": ["ADIPOQ", "PLIN1", "FABP4", "LIPE", "CIDEC", "G0S2", "LPL"],
    }
    d_scores, _ = score_modules(X_log, gene_to_idx, domain_markers)
    names = list(domain_markers.keys())
    mat = np.column_stack([d_scores[n] for n in names])
    # Assign each spot to argmax domain score (clean, reproducible across all 6 slides)
    idx = np.argmax(mat, axis=1)
    domains = np.array([names[i] for i in idx])
    return domains, d_scores

def process_slide(prefix, modules):
    slide_id = os.path.basename(prefix)
    with gzip.open(prefix + "_barcodes.tsv.gz", "rt") as f:
        barcodes = [line.strip() for line in f]
    with gzip.open(prefix + "_features.tsv.gz", "rt") as f:
        genes = [line.strip().split("\t")[1] for line in f]
    with gzip.open(prefix + "_matrix.mtx.gz", "rb") as f:
        X = sp_io.mmread(f).T.tocsr()  # spots x genes
    with gzip.open(prefix + "_scalefactors_json.json.gz", "rt") as f:
        sf = json.load(f)
    pos_df = pd.read_csv(
        prefix + "_tissue_positions_list.csv.gz", header=None,
        names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]
    ).set_index("barcode")

    # Deduplicate genes
    seen, keep_g, ug = {}, [], []
    for i, g in enumerate(genes):
        if g not in seen:
            seen[g] = len(ug)
            keep_g.append(i)
            ug.append(g)
    X = X[:, keep_g].tocsr()
    gene_to_idx = seen

    # Align barcodes with tissue positions and filter in_tissue & >=200 genes
    in_pos = [b in pos_df.index for b in barcodes]
    valid_idx = []
    for i, b in enumerate(barcodes):
        if in_pos[i] and int(pos_df.loc[b, "in_tissue"]) == 1:
            valid_idx.append(i)
    X = X[valid_idx]
    barcodes = [barcodes[i] for i in valid_idx]
    ng = np.diff(X.indptr)
    keep_s = ng >= 200
    X = X[keep_s]
    barcodes = [b for b, k in zip(barcodes, keep_s) if k]
    pos = pos_df.loc[barcodes]

    # Normalize log1p(CP10K)
    X = X.astype(np.float32)
    tot = np.asarray(X.sum(axis=1)).ravel()
    tot[tot == 0] = 1.0
    X_log = sparse.diags(1e4 / tot) @ X
    X_log.data = np.log1p(X_log.data)
    X_log = X_log.tocsr()

    n_spots = X_log.shape[0]
    W = build_visium_hex_adj(pos["array_row"].values, pos["array_col"].values)
    domains, dom_scores = annotate_skin_domains(X_log, gene_to_idx)
    mod_scores, detect_pct = score_modules(X_log, gene_to_idx, modules)

    # Physical scale: spot_diameter_fullres = 55 micrometers
    um_per_px = 55.0 / float(sf["spot_diameter_fullres"])
    xy_um = np.column_stack([pos["pxl_col"].values * um_per_px, pos["pxl_row"].values * um_per_px])

    # Compute exact Euclidean distance (µm) from Epidermis spots
    epi_mask = domains == "Epidermis"
    if epi_mask.sum() >= 5:
        tree = cKDTree(xy_um[epi_mask])
        dist_epi_um, _ = tree.query(xy_um, k=1)
    else:
        dist_epi_um = np.full(n_spots, np.nan)

    # Depth bins (in µm from epidermis)
    depth_bins = [
        ("Epidermis (0 um)", (domains == "Epidermis")),
        ("Superficial (1-250 um)", (~epi_mask) & (dist_epi_um > 0) & (dist_epi_um <= 250)),
        ("Mid_Dermis (250-600 um)", (~epi_mask) & (dist_epi_um > 250) & (dist_epi_um <= 600)),
        ("Deep_Dermis (600-1200 um)", (~epi_mask) & (dist_epi_um > 600) & (dist_epi_um <= 1200)),
        ("Subcutis (>1200 um)", (~epi_mask) & (dist_epi_um > 1200)),
    ]
    depth_profile = {}
    for bname, bmask in depth_bins:
        if bmask.sum() < 5:
            continue
        depth_profile[bname] = {
            "n_spots": int(bmask.sum()),
            "means": {m: round(float(sc[bmask].mean()), 4) for m, sc in mod_scores.items()}
        }

    # Domain enrichment table
    dom_table = {}
    for d in sorted(set(domains)):
        dm = domains == d
        dom_table[d] = {
            "n_spots": int(dm.sum()),
            "pct_spots": round(100.0 * dm.sum() / n_spots, 2),
            "means": {m: round(float(sc[dm].mean()), 4) for m, sc in mod_scores.items()},
        }

    # Moran's I across all tissue spots
    moran = {}
    for m in ["M1_GWAS_ECM", "M3_Serum_ECM_Clean", "M4_Fibroblast_DN_Top100", "M4b_Fibroblast_UP_All",
              "M5_Complement_MAC_HDL", "M6_Myeloid_C1q_Mast", "Sig_PI16_Universal",
              "Sig_COMP_MYOC_Anchor", "Sig_ACKR3_PIEZO1_Vasc", "Sig_Mast_Myeloid"]:
        I_val, z_val, p_val = morans_i_perm(mod_scores[m], W, n_perm=400, seed=42)
        moran[m] = {"I": I_val, "z": z_val, "p": p_val, "detect_pct": detect_pct[m]}

    # Within-Dermis (excluding Epidermis & Subcutis so domain exclusion doesn't inflate!) correlations & 1-hop boundary coupling!
    dermis_mask = np.isin(domains, ["Papillary_Dermis", "Reticular_Dermis", "Perivascular_Adventitial", "Appendage_Eccrine"])
    corrs = {}
    pairs = [
        ("M4_Fibroblast_DN_Top100", "M1_GWAS_ECM"),
        ("M4_Fibroblast_DN_Top100", "M3_Serum_ECM_Clean"),
        ("M4_Fibroblast_DN_Top100", "Sig_PI16_Universal"),
        ("M4_Fibroblast_DN_Top100", "Sig_COMP_MYOC_Anchor"),
        ("M4_Fibroblast_DN_Top100", "Sig_ACKR3_PIEZO1_Vasc"),
        ("M4_Fibroblast_DN_Top100", "Sig_Mast_Myeloid"),
        ("M4_Fibroblast_DN_Top100", "M4b_Fibroblast_UP_All"),
        ("M1_GWAS_ECM", "M3_Serum_ECM_Clean"),
        ("M1_GWAS_ECM", "Sig_ACKR3_PIEZO1_Vasc"),
        ("Sig_PI16_Universal", "Sig_ACKR3_PIEZO1_Vasc"),
        ("Sig_PI16_Universal", "Sig_Mast_Myeloid"),
        ("Sig_ACKR3_PIEZO1_Vasc", "Sig_Mast_Myeloid"),
        ("M4_Fibroblast_DN_Top100", "M5_Complement_MAC_HDL"),
    ]
    for a, b in pairs:
        if dermis_mask.sum() >= 20:
            r, p = stats.spearmanr(mod_scores[a][dermis_mask], mod_scores[b][dermis_mask])
            corrs[f"{a}__vs__{b}"] = {"r": round(float(r), 4), "p": float(p)}

    # 1-Hop spatial boundary coupling inside Dermis (top 20% dermal hotspots for each signature!)
    coupling = {}
    if dermis_mask.sum() >= 50:
        hot = {}
        for m in ["M1_GWAS_ECM", "M3_Serum_ECM_Clean", "M4_Fibroblast_DN_Top100", "M4b_Fibroblast_UP_All",
                  "Sig_PI16_Universal", "Sig_COMP_MYOC_Anchor", "Sig_ACKR3_PIEZO1_Vasc", "Sig_Mast_Myeloid",
                  "M5_Complement_MAC_HDL"]:
            thr = np.percentile(mod_scores[m][dermis_mask], 80)
            hot[m] = (mod_scores[m] >= thr) & dermis_mask
        cpairs = [
            ("M4_Fibroblast_DN_Top100", "M1_GWAS_ECM"),
            ("M4_Fibroblast_DN_Top100", "M3_Serum_ECM_Clean"),
            ("M4_Fibroblast_DN_Top100", "Sig_PI16_Universal"),
            ("M4_Fibroblast_DN_Top100", "Sig_ACKR3_PIEZO1_Vasc"),
            ("M4_Fibroblast_DN_Top100", "Sig_Mast_Myeloid"),
            ("Sig_PI16_Universal", "Sig_ACKR3_PIEZO1_Vasc"),
            ("Sig_PI16_Universal", "Sig_Mast_Myeloid"),
            ("Sig_ACKR3_PIEZO1_Vasc", "Sig_Mast_Myeloid"),
            ("M1_GWAS_ECM", "M3_Serum_ECM_Clean"),
            ("M4_Fibroblast_DN_Top100", "M5_Complement_MAC_HDL"),
        ]
        for a, b in cpairs:
            coupling[f"{a}__x__{b}"] = boundary_coupling_z(hot[a], hot[b], W, restrict_mask=dermis_mask, n_perm=1000, seed=42)

    # Check individual anchor gene detection rates in skin spots
    key_genes = ["PI16", "COMP", "MYOC", "TNXB", "EFEMP1", "FNDC1", "SMURF2", "PIEZO1",
                 "LOXL1", "THBS2", "THBS4", "COL12A1", "ACKR3", "CLEC10A", "C1QA", "C1R",
                 "TPSAB1", "C8A", "C8B", "C8G", "C9", "PON1", "SAA4"]
    X_csc = X_log.tocsc()
    gene_det = {}
    for g in key_genes:
        if g in gene_to_idx:
            col = X_csc[:, gene_to_idx[g]].toarray().ravel()
            gene_det[g] = {
                "pct_spots": round(float((col > 0).mean() * 100.0), 2),
                "mean_expr": round(float(col.mean()), 4),
            }

    print(f"Slide {slide_id:24s} | n={n_spots:4d} (dermis={int(dermis_mask.sum()):4d}) | "
          f"Moran I: M4_DN={moran['M4_Fibroblast_DN_Top100']['I']:.3f} M1={moran['M1_GWAS_ECM']['I']:.3f} "
          f"PI16={moran['Sig_PI16_Universal']['I']:.3f} ACKR3={moran['Sig_ACKR3_PIEZO1_Vasc']['I']:.3f} "
          f"MAC={moran['M5_Complement_MAC_HDL']['I']:.3f} (det={moran['M5_Complement_MAC_HDL']['detect_pct']:.1f}%)")

    # Save per-spot CSV for plotting on H&E!
    spot_df = pd.DataFrame({
        "barcode": barcodes,
        "array_row": pos["array_row"].values,
        "array_col": pos["array_col"].values,
        "pxl_row_hires": pos["pxl_row"].values * float(sf["tissue_hires_scalef"]),
        "pxl_col_hires": pos["pxl_col"].values * float(sf["tissue_hires_scalef"]),
        "dist_epi_um": dist_epi_um,
        "domain": domains,
    })
    for m in ["M1_GWAS_ECM", "M3_Serum_ECM_Clean", "M4_Fibroblast_DN_Top100", "M4b_Fibroblast_UP_All",
              "M5_Complement_MAC_HDL", "Sig_PI16_Universal", "Sig_COMP_MYOC_Anchor",
              "Sig_ACKR3_PIEZO1_Vasc", "Sig_Mast_Myeloid"]:
        spot_df[m] = mod_scores[m]
    spot_df.to_csv(os.path.join(OUT_DIR, f"visium_spots_{slide_id}.csv"), index=False)

    return {
        "slide_id": slide_id,
        "n_spots": int(n_spots),
        "n_dermis_spots": int(dermis_mask.sum()),
        "hires_scalef": float(sf["tissue_hires_scalef"]),
        "spot_diam_fullres": float(sf["spot_diameter_fullres"]),
        "domains": dom_table,
        "depth_profile": depth_profile,
        "morans_i": moran,
        "dermis_spearman": corrs,
        "dermis_1hop_coupling": coupling,
        "gene_detection": gene_det,
    }

def main():
    mods = load_modules()
    bc_files = sorted(glob.glob(os.path.join(VIS_DIR, "*_barcodes.tsv.gz")))
    prefixes = [f[:-len("_barcodes.tsv.gz")] for f in bc_files]
    print(f"Found {len(prefixes)} Visium adult human skin sections in GSE173651")

    slides = {}
    for pref in prefixes:
        res = process_slide(pref, mods)
        slides[res["slide_id"]] = res

    # Cross-slide replication summary across all 6 slides!
    slide_ids = list(slides.keys())
    total_spots = sum(s["n_spots"] for s in slides.values())
    total_dermis = sum(s["n_dermis_spots"] for s in slides.values())

    # Aggregate domain enrichment means across 6 slides
    all_doms = ["Epidermis", "Papillary_Dermis", "Reticular_Dermis", "Perivascular_Adventitial", "Appendage_Eccrine", "Subcutis_Adipose"]
    key_mods = ["M1_GWAS_ECM", "M3_Serum_ECM_Clean", "M4_Fibroblast_DN_Top100", "M4b_Fibroblast_UP_All",
                "M5_Complement_MAC_HDL", "M6_Myeloid_C1q_Mast", "Sig_PI16_Universal",
                "Sig_COMP_MYOC_Anchor", "Sig_ACKR3_PIEZO1_Vasc", "Sig_Mast_Myeloid"]

    agg_domains = {}
    for d in all_doms:
        agg_domains[d] = {}
        for m in key_mods:
            vals = [slides[s]["domains"][d]["means"][m] for s in slide_ids if d in slides[s]["domains"]]
            if vals:
                agg_domains[d][m] = {"mean_across_slides": round(float(np.mean(vals)), 4), "sd": round(float(np.std(vals)), 4), "n_slides": len(vals)}

    # Aggregate 1-hop dermal boundary coupling Z-scores across 6 slides (Stouffer meta-Z!)
    agg_coupling = {}
    sample_cpairs = list(slides[slide_ids[0]]["dermis_1hop_coupling"].keys())
    for cp in sample_cpairs:
        zs = [slides[s]["dermis_1hop_coupling"][cp]["z"] for s in slide_ids if cp in slides[s]["dermis_1hop_coupling"]]
        folds = [slides[s]["dermis_1hop_coupling"][cp]["fold"] for s in slide_ids if cp in slides[s]["dermis_1hop_coupling"]]
        stouffer_z = float(np.sum(zs) / np.sqrt(len(zs))) if zs else 0.0
        n_pos = int(np.sum(np.array(zs) > 2.0))
        agg_coupling[cp] = {
            "mean_z": round(float(np.mean(zs)), 2),
            "stouffer_z": round(stouffer_z, 2),
            "mean_fold": round(float(np.mean(folds)), 3),
            "n_slides_z_gt_2": f"{n_pos}/{len(zs)}",
            "per_slide_z": [round(z, 2) for z in zs],
        }

    # Aggregate Moran's I across 6 slides
    agg_moran = {}
    for m in key_mods:
        Is = [slides[s]["morans_i"][m]["I"] for s in slide_ids]
        Zs = [slides[s]["morans_i"][m]["z"] for s in slide_ids]
        dets = [slides[s]["morans_i"][m]["detect_pct"] for s in slide_ids]
        agg_moran[m] = {
            "mean_I": round(float(np.mean(Is)), 4),
            "mean_z": round(float(np.mean(Zs)), 2),
            "mean_detect_pct": round(float(np.mean(dets)), 2),
            "per_slide_I": [round(x, 3) for x in Is],
        }

    print("\n" + "=" * 70)
    print(f"CROSS-SLIDE REPLICATION SUMMARY (6 slides, {total_spots} total spots, {total_dermis} dermal spots)")
    print("=" * 70)
    print("\n--- Domain Mean Z-Scores (Averaged Across All 6 Adult Human Skin Slides) ---")
    hdr = f"{'Domain':26s} | {'M1_GWAS':>8s} | {'M3_Ser':>8s} | {'M4_DN':>8s} | {'M4_UP':>8s} | {'PI16':>8s} | {'ACKR3':>8s} | {'Mast':>8s} | {'MAC_Neg':>8s}"
    print(hdr)
    for d in all_doms:
        row = agg_domains[d]
        if not row:
            continue
        print(f"{d:26s} | {row['M1_GWAS_ECM']['mean_across_slides']:+8.3f} | "
              f"{row['M3_Serum_ECM_Clean']['mean_across_slides']:+8.3f} | "
              f"{row['M4_Fibroblast_DN_Top100']['mean_across_slides']:+8.3f} | "
              f"{row['M4b_Fibroblast_UP_All']['mean_across_slides']:+8.3f} | "
              f"{row['Sig_PI16_Universal']['mean_across_slides']:+8.3f} | "
              f"{row['Sig_ACKR3_PIEZO1_Vasc']['mean_across_slides']:+8.3f} | "
              f"{row['Sig_Mast_Myeloid']['mean_across_slides']:+8.3f} | "
              f"{row['M5_Complement_MAC_HDL']['mean_across_slides']:+8.3f}")

    print("\n--- Within-Dermis 1-Hop Spatial Boundary Coupling (6-Slide Stouffer Meta-Z) ---")
    for cp, info in sorted(agg_coupling.items(), key=lambda kv: kv[1]["stouffer_z"], reverse=True):
        print(f"  {cp:52s} | fold={info['mean_fold']:.2f}x | meanZ={info['mean_z']:+6.2f} | StoufferZ={info['stouffer_z']:+6.2f} | slides(Z>2)={info['n_slides_z_gt_2']}")

    print("\n--- Hepatic Complement MAC Negative Control in Adult Human Skin ---")
    for g in ["PI16", "COMP", "MYOC", "TNXB", "EFEMP1", "ACKR3", "CLEC10A", "C1QA", "C1R", "TPSAB1", "C8A", "C8B", "C8G", "C9", "PON1", "SAA4"]:
        vals = [slides[s]["gene_detection"][g]["pct_spots"] for s in slide_ids if g in slides[s]["gene_detection"]]
        if vals:
            print(f"  {g:10s}: detected in {np.mean(vals):5.2f}% of skin Visium spots (range {min(vals):.2f}-{max(vals):.2f}%)")

    out = {
        "dataset": "GSE173651",
        "pmid": "41872488",
        "n_slides": len(slides),
        "total_spots": int(total_spots),
        "total_dermis_spots": int(total_dermis),
        "slides": slides,
        "aggregate_domains": agg_domains,
        "aggregate_morans_i": agg_moran,
        "aggregate_1hop_coupling": agg_coupling,
    }
    p = os.path.join(OUT_DIR, "phase3_visium_spatial.json")
    with open(p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved -> {p}")

if __name__ == "__main__":
    main()
