#!/usr/bin/env python3
"""
Phase 3 Stage B: Single-Cell Subtype Pinpointing in:
  1) Adult Human Sun-Protected Skin scRNA-seq (GSE130973, n=5 donors, ~16K cells)
  2) Adult Human ACL Ligament scRNA-seq (GSE283098, n=9 donors: 5F vs 4M, Feb 2026)

Uses deterministic sparse log1p(CP10K) + HVG + PCA + kNN + Leiden clustering
with donor-level (non-pseudoreplicated) replication across every individual donor.
"""
import glob
import gzip
import json
import os
import numpy as np
import pandas as pd
from scipy import io as sp_io
from scipy import sparse, stats
from sklearn.decomposition import TruncatedSVD
from sklearn.neighbors import NearestNeighbors
import igraph as ig
import leidenalg

OUT_DIR = "/Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75/scratch/heds"
os.makedirs(OUT_DIR, exist_ok=True)

FIB_XLSX = "forge3d_bio/data/heds_proteomics/fibroblasts/cells2022/Supplementary materials/Table S2.xlsx"
SKIN_DIR = "forge3d_bio/data/heds_spatial/skin_sc"
ACL_DIR = "forge3d_bio/data/heds_spatial/acl_sc"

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
    }

def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0:
        return np.array([])
    order = np.argsort(p)
    ranks = np.empty_like(order)
    ranks[order] = np.arange(1, n + 1)
    q = np.minimum(1.0, p * n / ranks)
    qs = q[order]
    for i in range(n - 2, -1, -1):
        qs[i] = min(qs[i], qs[i + 1])
    q[order] = qs
    return q

def hedges_g(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    nx, ny = len(x), len(y)
    if nx < 2 or ny < 2:
        return np.nan
    sx, sy = np.var(x, ddof=1), np.var(y, ddof=1)
    sp = np.sqrt(((nx - 1) * sx + (ny - 1) * sy) / (nx + ny - 2))
    if sp == 0:
        return 0.0
    d = (np.mean(x) - np.mean(y)) / sp
    j = 1.0 - 3.0 / (4.0 * (nx + ny - 2) - 1.0)
    return float(d * j)

def normalize_log1p_cp10k(X_csc):
    # X is cells x genes CSR
    X = X_csc.tocsr().astype(np.float32)
    totals = np.asarray(X.sum(axis=1)).ravel()
    totals[totals == 0] = 1.0
    inv = 1e4 / totals
    X = sparse.diags(inv) @ X
    X.data = np.log1p(X.data)
    return X.tocsr()

def cluster_leiden(X_log, n_hvg=2000, n_pcs=25, n_neighbors=15, resolution=0.5, seed=42):
    # Compute gene variance on sparse matrix efficiently
    n_cells, n_genes = X_log.shape
    mean = np.asarray(X_log.mean(axis=0)).ravel()
    sq = X_log.copy()
    sq.data **= 2
    mean_sq = np.asarray(sq.mean(axis=0)).ravel()
    var = np.maximum(0.0, mean_sq - mean ** 2)
    # Filter expressed genes (>0.5% of cells)
    nnz_per_gene = np.diff(X_log.tocsc().indptr)
    valid = nnz_per_gene >= max(10, int(0.005 * n_cells))
    disp = np.where((mean > 0.01) & valid, var / (mean + 1e-6), -1.0)
    k = min(n_hvg, int(np.sum(disp > 0)))
    hvg_idx = np.argsort(disp)[-k:]

    X_sub = X_log[:, hvg_idx].toarray()
    # Center & clip-scale
    mu = X_sub.mean(axis=0)
    sd = X_sub.std(axis=0)
    sd[sd == 0] = 1.0
    X_sub = np.clip((X_sub - mu) / sd, -10.0, 10.0)

    n_comp = min(n_pcs, X_sub.shape[0] - 2, X_sub.shape[1] - 2)
    svd = TruncatedSVD(n_components=n_comp, random_state=seed)
    pcs = svd.fit_transform(X_sub)

    nn = NearestNeighbors(n_neighbors=min(n_neighbors, len(pcs) - 1), metric="cosine")
    nn.fit(pcs)
    dists, indices = nn.kneighbors(pcs)
    edges = []
    weights = []
    for i in range(len(pcs)):
        for j_pos in range(1, indices.shape[1]):
            j = int(indices[i, j_pos])
            w = max(1e-4, 1.0 - float(dists[i, j_pos]))
            edges.append((i, j))
            weights.append(w)

    g = ig.Graph(n=len(pcs), edges=edges, directed=False)
    g.es["weight"] = weights
    g.simplify(combine_edges="mean")
    part = leidenalg.find_partition(
        g, leidenalg.RBConfigurationVertexPartition,
        weights="weight", resolution_parameter=resolution, seed=seed
    )
    return np.array(part.membership, dtype=int), pcs

def score_modules_cells(X_log, gene_to_idx, modules):
    """Gene-wise z-scored module average per cell (so every gene has equal weight)."""
    n_cells = X_log.shape[0]
    X_csc = X_log.tocsc()
    scores = {}
    for mname, glist in modules.items():
        idxs = [gene_to_idx[g] for g in glist if g in gene_to_idx]
        if not idxs:
            scores[mname] = np.zeros(n_cells, dtype=np.float32)
            continue
        sub = X_csc[:, idxs].toarray().astype(np.float32)
        mu = sub.mean(axis=0)
        sd = sub.std(axis=0)
        keep = sd > 1e-6
        if not np.any(keep):
            scores[mname] = np.zeros(n_cells, dtype=np.float32)
            continue
        z = (sub[:, keep] - mu[keep]) / sd[keep]
        scores[mname] = z.mean(axis=1)
    return scores

def assign_label_by_markers(X_log, gene_to_idx, labels, marker_dict):
    """Compute cluster mean z-score for canonical marker panels to label clusters."""
    X_csc = X_log.tocsc()
    uniq = sorted(np.unique(labels))
    panel_scores = {}
    for pname, glist in marker_dict.items():
        idxs = [gene_to_idx[g] for g in glist if g in gene_to_idx]
        if not idxs:
            continue
        sub = X_csc[:, idxs].toarray().astype(np.float32)
        mu, sd = sub.mean(axis=0), sub.std(axis=0)
        keep = sd > 1e-6
        if not np.any(keep):
            continue
        z = ((sub[:, keep] - mu[keep]) / sd[keep]).mean(axis=1)
        panel_scores[pname] = z

    cluster_map = {}
    cluster_diag = {}
    for c in uniq:
        mask = labels == c
        best_p, best_v = "Other", -999.0
        sc = {}
        for pname, z in panel_scores.items():
            v = float(z[mask].mean())
            sc[pname] = round(v, 3)
            if v > best_v:
                best_v, best_p = v, pname
        cluster_map[int(c)] = best_p
        cluster_diag[int(c)] = {"n_cells": int(mask.sum()), "assigned": best_p, "scores": sc}
    return cluster_map, cluster_diag

def summarize_groups(X_log, gene_to_idx, group_labels, donors, mod_scores, anchor_genes):
    X_csc = X_log.tocsc()
    uniq_groups = sorted(set(group_labels))
    uniq_donors = sorted(set(donors))
    group_labels = np.asarray(group_labels)
    donors = np.asarray(donors)

    res = {}
    for grp in uniq_groups:
        mask = group_labels == grp
        n_c = int(mask.sum())
        mod_summary = {}
        for mname, sc in mod_scores.items():
            in_v = sc[mask]
            out_v = sc[~mask]
            stat, p = stats.mannwhitneyu(in_v, out_v, alternative="two-sided") if (n_c >= 5 and (~mask).sum() >= 5) else (np.nan, np.nan)
            # Donor-level means
            d_means = {}
            for d in uniq_donors:
                dm = mask & (donors == d)
                if dm.sum() >= 3:
                    d_means[d] = round(float(sc[dm].mean()), 4)
            mod_summary[mname] = {
                "mean_z": round(float(in_v.mean()), 4),
                "median_z": round(float(np.median(in_v)), 4),
                "hedges_g_vs_rest": round(hedges_g(in_v, out_v), 3) if n_c >= 5 else None,
                "p_mwu": float(p) if not np.isnan(p) else None,
                "donor_means": d_means,
            }
        # Anchor gene detection % and mean log1p(CP10K)
        gene_stats = {}
        for g in anchor_genes:
            if g in gene_to_idx:
                col = X_csc[mask, gene_to_idx[g]].toarray().ravel()
                gene_stats[g] = {
                    "pct_pos": round(float((col > 0).mean() * 100.0), 2),
                    "mean_expr": round(float(col.mean()), 4),
                }
        res[grp] = {
            "n_cells": n_c,
            "pct_cells": round(100.0 * n_c / len(group_labels), 2),
            "modules": mod_summary,
            "anchors": gene_stats,
        }
    return res

def run_skin_scrna(modules):
    print("\n" + "=" * 70)
    print("PART B1: ADULT HUMAN SKIN scRNA-seq (GSE130973, n=5 donors)")
    print("=" * 70)
    with gzip.open(os.path.join(SKIN_DIR, "GSE130973_barcodes.tsv.gz"), "rt") as f:
        barcodes = [line.strip() for line in f]
    with gzip.open(os.path.join(SKIN_DIR, "GSE130973_genes.tsv.gz"), "rt") as f:
        genes = [line.strip().split("\t")[1] for line in f]
    with gzip.open(os.path.join(SKIN_DIR, "GSE130973_matrix.mtx.gz"), "rb") as f:
        X = sp_io.mmread(f).T.tocsr()  # cells x genes

    print(f"Raw GSE130973: {X.shape[0]} cells x {X.shape[1]} genes")
    # Deduplicate gene symbols by keeping first occurrence (or summing)
    seen = {}
    keep_g = []
    uniq_genes = []
    for i, g in enumerate(genes):
        if g not in seen:
            seen[g] = len(uniq_genes)
            keep_g.append(i)
            uniq_genes.append(g)
    X = X[:, keep_g].tocsr()
    genes = uniq_genes
    gene_to_idx = seen

    # QC
    n_genes_cell = np.diff(X.indptr)
    tot_umi = np.asarray(X.sum(axis=1)).ravel()
    mt_idx = [i for i, g in enumerate(genes) if g.startswith("MT-")]
    mt_umi = np.asarray(X[:, mt_idx].sum(axis=1)).ravel() if mt_idx else np.zeros(X.shape[0])
    mt_pct = np.where(tot_umi > 0, 100.0 * mt_umi / tot_umi, 100.0)
    keep_c = (n_genes_cell >= 200) & (mt_pct < 20.0)
    X = X[keep_c]
    barcodes = [b for b, k in zip(barcodes, keep_c) if k]
    # Donor ID from barcode suffix (-1 .. -5)
    donors = [f"Skin_D{b.split('-')[-1]}" if "-" in b else "Skin_D1" for b in barcodes]
    print(f"Post-QC GSE130973: {X.shape[0]} cells across donors {pd.Series(donors).value_counts().to_dict()}")

    X_log = normalize_log1p_cp10k(X)
    cl, _ = cluster_leiden(X_log, n_hvg=2000, n_pcs=25, n_neighbors=15, resolution=0.5)

    major_markers = {
        "Fibroblasts": ["COL1A1", "COL1A2", "DCN", "LUM", "PDGFRA"],
        "Keratinocytes": ["KRT1", "KRT10", "KRT14", "KRT5", "DSP"],
        "Vascular_Endothelial": ["PECAM1", "VWF", "ACKR1", "CLDN5", "SELE"],
        "Lymphatic_Endothelial": ["PROX1", "LYVE1", "CCL21", "TFF3"],
        "Pericytes_VSMC": ["RGS5", "ACTA2", "MYH11", "TAGLN", "MCAM"],
        "Macrophages_DCs": ["CD68", "C1QA", "C1QB", "CLEC10A", "HLA-DRA", "CD1C"],
        "T_Cells": ["CD3D", "CD3E", "TRAC", "IL7R"],
        "Mast_Cells": ["TPSAB1", "TPSB2", "CPA3", "KIT"],
        "Melanocytes_Schwann": ["PMEL", "DCT", "MLANA", "S100B", "MPZ"],
        "Secretory_Eccrine": ["DCD", "AQP5", "KRT19", "SCGB2A2"],
    }
    cmap, cdiag = assign_label_by_markers(X_log, gene_to_idx, cl, major_markers)
    major_labels = np.array([cmap[c] for c in cl])
    print("Skin Major Cell Types:", pd.Series(major_labels).value_counts().to_dict())

    anchor_genes = [
        "PI16", "COMP", "MYOC", "TNXB", "EFEMP1", "FNDC1", "SMURF2", "PIEZO1",
        "LOXL1", "THBS2", "THBS4", "COL12A1", "COL5A3", "VCAN", "SMOC2", "PDGFRA",
        "BMP4", "CAVIN2", "ACKR3", "CLEC10A", "C1QA", "C1R", "C8B", "C9", "TPSAB1",
        "MMP1", "MMP3", "CXCL1", "CXCL8", "APCDD1", "COL18A1", "CCL19", "APOE",
        "SFRP2", "MFAP5", "CD34", "POSTN", "ASPN", "WISP2", "FMO1"
    ]
    mod_scores = score_modules_cells(X_log, gene_to_idx, modules)
    major_summary = summarize_groups(X_log, gene_to_idx, major_labels, donors, mod_scores, anchor_genes)

    print("\n--- Skin Major Cell Types: M4_Fibroblast_DN_Top100 & M1_GWAS_ECM & M3_Serum_ECM_Clean ---")
    for ct, info in sorted(major_summary.items(), key=lambda kv: kv[1]["modules"]["M1_GWAS_ECM"]["mean_z"], reverse=True):
        m1 = info["modules"]["M1_GWAS_ECM"]["mean_z"]
        m3 = info["modules"]["M3_Serum_ECM_Clean"]["mean_z"]
        m4d = info["modules"]["M4_Fibroblast_DN_Top100"]["mean_z"]
        m4u = info["modules"]["M4b_Fibroblast_UP_All"]["mean_z"]
        m6 = info["modules"]["M6_Myeloid_C1q_Mast"]["mean_z"]
        print(f"  {ct:24s} (n={info['n_cells']:5d}) | M1_GWAS={m1:+.3f} | M3_Serum={m3:+.3f} | M4_DN={m4d:+.3f} | M4_UP={m4u:+.3f} | M6_Imm={m6:+.3f}")

    # Deep subclustering of Dermal Fibroblasts!
    fib_mask = major_labels == "Fibroblasts"
    X_fib = X_log[fib_mask]
    donors_fib = [d for d, m in zip(donors, fib_mask) if m]
    print(f"\nSubclustering {X_fib.shape[0]} Dermal Fibroblasts...")
    fcl, _ = cluster_leiden(X_fib, n_hvg=1500, n_pcs=20, n_neighbors=15, resolution=0.35)

    fib_sub_markers = {
        "Adventitial_Universal_PI16": ["PI16", "CD34", "MFAP5", "DPP4", "PCOLCE2", "SLPI", "FBN1"],
        "Secretory_Reticular_SFRP2_COMP": ["WISP2", "COMP", "SFRP2", "FMO1", "CTHRC1", "LOXL1", "MYOC"],
        "Secretory_Papillary_APCDD1": ["APCDD1", "COL18A1", "COL6A5", "WIF1", "NKD2", "COL23A1", "HSPB3"],
        "ProInflamm_Perivascular_CCL19": ["CCL19", "APOE", "C7", "CXCL12", "C3", "PLA2G2A", "CD74"],
        "Mesenchymal_POSTN_ASPN": ["ASPN", "POSTN", "COL11A1", "TNN", "COCH", "CRABP1"],
    }
    fcmap, fcdiag = assign_label_by_markers(X_fib, gene_to_idx, fcl, fib_sub_markers)
    # Keep distinct cluster numbers if two clusters map to same panel, or inspect scores
    print("Fibroblast raw clusters:")
    for cid, dinfo in fcdiag.items():
        print(f"  Cluster {cid} (n={dinfo['n_cells']:4d}) -> {dinfo['assigned']} | {dinfo['scores']}")

    fib_labels = np.array([fcmap[c] for c in fcl])
    fib_mod_scores = score_modules_cells(X_fib, gene_to_idx, modules)
    fib_summary = summarize_groups(X_fib, gene_to_idx, fib_labels, donors_fib, fib_mod_scores, anchor_genes)

    print("\n--- Dermal Fibroblast Subpopulations: Module Enrichment (within Fibroblasts!) ---")
    for st, info in sorted(fib_summary.items(), key=lambda kv: kv[1]["modules"]["M4_Fibroblast_DN_Top100"]["mean_z"], reverse=True):
        m1 = info["modules"]["M1_GWAS_ECM"]
        m3 = info["modules"]["M3_Serum_ECM_Clean"]
        m4d = info["modules"]["M4_Fibroblast_DN_Top100"]
        m4all = info["modules"]["M4_Fibroblast_DN_All"]
        m4u = info["modules"]["M4b_Fibroblast_UP_All"]
        pi16_p = info["anchors"].get("PI16", {}).get("pct_pos", 0)
        comp_p = info["anchors"].get("COMP", {}).get("pct_pos", 0)
        myoc_p = info["anchors"].get("MYOC", {}).get("pct_pos", 0)
        print(f"  {st:32s} (n={info['n_cells']:4d}) | M4_DN100={m4d['mean_z']:+.3f} (g={m4d['hedges_g_vs_rest']}) | M4_DN_All={m4all['mean_z']:+.3f} | M1={m1['mean_z']:+.3f} | M3={m3['mean_z']:+.3f} | M4_UP={m4u['mean_z']:+.3f} | PI16={pi16_p:.0f}% COMP={comp_p:.0f}% MYOC={myoc_p:.0f}%")

    # Check donor-level consistency of top fibroblast subcluster for M4_DN100, M1, M3
    donor_check = {}
    for mname in ["M1_GWAS_ECM", "M3_Serum_ECM_Clean", "M4_Fibroblast_DN_Top100", "M4_Fibroblast_DN_All", "M4b_Fibroblast_UP_All"]:
        by_d = {}
        for d in sorted(set(donors_fib)):
            vals = {}
            for st, info in fib_summary.items():
                if d in info["modules"][mname]["donor_means"]:
                    vals[st] = info["modules"][mname]["donor_means"][d]
            if vals:
                winner = max(vals.items(), key=lambda kv: kv[1])[0]
                by_d[d] = {"winner": winner, "values": vals}
        donor_check[mname] = by_d

    out = {
        "dataset": "GSE130973",
        "pmid": "32327715",
        "n_cells_qc": int(X_log.shape[0]),
        "n_fibroblasts": int(X_fib.shape[0]),
        "donors": pd.Series(donors).value_counts().to_dict(),
        "major_clusters_diag": cdiag,
        "major_summary": major_summary,
        "fib_clusters_diag": fcdiag,
        "fib_summary": fib_summary,
        "fib_donor_consistency": donor_check,
    }
    p = os.path.join(OUT_DIR, "phase3_skin_sc.json")
    with open(p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved -> {p}")
    return out

def load_10x_prefix(prefix):
    with gzip.open(prefix + "_barcodes.tsv.gz", "rt") as f:
        bc = [line.strip() for line in f]
    with gzip.open(prefix + "_features.tsv.gz", "rt") as f:
        feats = [line.strip().split("\t") for line in f]
    genes = [row[1] if len(row) > 1 else row[0] for row in feats]
    with gzip.open(prefix + "_matrix.mtx.gz", "rb") as f:
        X = sp_io.mmread(f).T.tocsr()  # cells x genes
    return X, bc, genes

def run_acl_scrna(modules):
    print("\n" + "=" * 70)
    print("PART B2: ADULT HUMAN ACL LIGAMENT scRNA-seq (GSE283098, 9 donors: 5F vs 4M)")
    print("=" * 70)
    bc_files = sorted(glob.glob(os.path.join(ACL_DIR, "*_barcodes.tsv.gz")))
    prefixes = [f[:-len("_barcodes.tsv.gz")] for f in bc_files]

    mats = []
    all_donors = []
    all_sex = []
    gene_lists = []

    for pref in prefixes:
        base = os.path.basename(pref)
        # Parse sex cleanly from filename
        bl = base.lower()
        if "female" in bl or bl.endswith("f"):
            sex = "Female"
        elif "male" in bl or bl.endswith("m"):
            sex = "Male"
        else:
            sex = "Unknown"
        X, bc, genes = load_10x_prefix(pref)
        # Deduplicate gene symbols per sample
        seen = {}
        keep_g = []
        ug = []
        for i, g in enumerate(genes):
            if g not in seen:
                seen[g] = len(ug)
                keep_g.append(i)
                ug.append(g)
        X = X[:, keep_g].tocsr()
        # Basic QC per donor
        ng = np.diff(X.indptr)
        tot = np.asarray(X.sum(axis=1)).ravel()
        mt_idx = [i for i, g in enumerate(ug) if g.startswith("MT-")]
        mt = np.asarray(X[:, mt_idx].sum(axis=1)).ravel() if mt_idx else np.zeros(X.shape[0])
        mt_pct = np.where(tot > 0, 100.0 * mt / tot, 100.0)
        keep_c = (ng >= 200) & (mt_pct < 20.0)
        X = X[keep_c]
        print(f"  {base:28s} sex={sex:6s} raw={len(bc):5d} -> QC={X.shape[0]:5d} cells ({len(ug)} genes)")
        mats.append((X, ug))
        all_donors.extend([base] * X.shape[0])
        all_sex.extend([sex] * X.shape[0])
        gene_lists.append(set(ug))

    # Intersect common genes across all 9 donors
    common_genes = sorted(set.intersection(*gene_lists))
    print(f"Common genes across all 9 ACL donors: {len(common_genes)}")
    aligned = []
    for X, ug in mats:
        g2i = {g: i for i, g in enumerate(ug)}
        idx = [g2i[g] for g in common_genes]
        aligned.append(X[:, idx])
    X_raw = sparse.vstack(aligned, format="csr")
    gene_to_idx = {g: i for i, g in enumerate(common_genes)}
    donors = np.array(all_donors)
    sexes = np.array(all_sex)
    print(f"Combined ACL matrix: {X_raw.shape[0]} cells x {X_raw.shape[1]} genes")

    X_log = normalize_log1p_cp10k(X_raw)
    cl, _ = cluster_leiden(X_log, n_hvg=2000, n_pcs=25, n_neighbors=15, resolution=0.45)

    acl_markers = {
        "Ligamentocytes_Fibroblasts": ["COL1A1", "COL1A2", "DCN", "LUM", "COMP", "THBS4", "PRG4", "CILP", "FMOD", "TNMD"],
        "Vascular_Endothelial": ["PECAM1", "VWF", "CLDN5", "ACKR1", "CDH5", "CAVIN2"],
        "Pericytes_VSMC": ["RGS5", "ACTA2", "MYH11", "TAGLN", "MCAM", "NOTCH3"],
        "Macrophages_DCs": ["CD68", "C1QA", "C1QB", "CLEC10A", "CD163", "HLA-DRA"],
        "T_NK_Cells": ["CD3D", "CD3E", "NKG7", "GNLY", "IL7R"],
        "Schwann_Neural": ["MPZ", "PLP1", "S100B", "SOX10", "NGFR"],
        "Mast_Cells": ["TPSAB1", "TPSB2", "CPA3", "KIT"],
    }
    cmap, cdiag = assign_label_by_markers(X_log, gene_to_idx, cl, acl_markers)
    major_labels = np.array([cmap[c] for c in cl])
    print("ACL Major Cell Types:", pd.Series(major_labels).value_counts().to_dict())

    anchor_genes = [
        "PI16", "COMP", "MYOC", "TNXB", "EFEMP1", "FNDC1", "SMURF2", "PIEZO1",
        "LOXL1", "THBS2", "THBS4", "COL12A1", "COL5A3", "VCAN", "SMOC2", "PDGFRA",
        "BMP4", "CAVIN2", "ACKR3", "CLEC10A", "C1QA", "C1R", "C8B", "C9", "TPSAB1",
        "TNMD", "SCX", "MKX", "PRG4", "CILP", "FMOD", "POSTN", "CD34", "MFAP5",
        "ESR1", "ESR2", "AR", "PGR", "MMP1", "MMP3"
    ]
    mod_scores = score_modules_cells(X_log, gene_to_idx, modules)
    major_summary = summarize_groups(X_log, gene_to_idx, major_labels, donors, mod_scores, anchor_genes)

    print("\n--- ACL Major Cell Types: Multi-Omic Module Enrichment ---")
    for ct, info in sorted(major_summary.items(), key=lambda kv: kv[1]["modules"]["M1_GWAS_ECM"]["mean_z"], reverse=True):
        m1 = info["modules"]["M1_GWAS_ECM"]["mean_z"]
        m3 = info["modules"]["M3_Serum_ECM_Clean"]["mean_z"]
        m4d = info["modules"]["M4_Fibroblast_DN_Top100"]["mean_z"]
        m4u = info["modules"]["M4b_Fibroblast_UP_All"]["mean_z"]
        m6 = info["modules"]["M6_Myeloid_C1q_Mast"]["mean_z"]
        print(f"  {ct:28s} (n={info['n_cells']:5d}) | M1={m1:+.3f} | M3={m3:+.3f} | M4_DN={m4d:+.3f} | M4_UP={m4u:+.3f} | M6={m6:+.3f}")

    # Subcluster Ligamentocytes/Fibroblasts
    lig_mask = major_labels == "Ligamentocytes_Fibroblasts"
    X_lig = X_log[lig_mask]
    X_lig_raw = X_raw[lig_mask]
    donors_lig = donors[lig_mask]
    sexes_lig = sexes[lig_mask]
    print(f"\nSubclustering {X_lig.shape[0]} ACL Ligamentocytes/Fibroblasts...")
    lcl, _ = cluster_leiden(X_lig, n_hvg=1500, n_pcs=20, n_neighbors=15, resolution=0.35)

    lig_sub_markers = {
        "Epiligament_Universal_PI16": ["PI16", "CD34", "MFAP5", "DPP4", "PCOLCE2", "FBN1", "SLPI"],
        "LoadBearing_COMP_THBS4": ["COMP", "THBS4", "CILP", "FMOD", "TNMD", "SCX", "MKX", "CHAD"],
        "Synovial_Surface_PRG4": ["PRG4", "CLU", "CRTAC1", "HTRA1", "FN1"],
        "Remodeling_POSTN_COL3A1": ["POSTN", "COL3A1", "ASPN", "THBS2", "FNDC1", "MMP2"],
        "Perivascular_Inflamm_CCL19": ["CCL19", "APOE", "CXCL12", "C7", "C3", "IL6"],
    }
    lcmap, lcdiag = assign_label_by_markers(X_lig, gene_to_idx, lcl, lig_sub_markers)
    for cid, dinfo in lcdiag.items():
        print(f"  Lig Cluster {cid} (n={dinfo['n_cells']:4d}) -> {dinfo['assigned']} | {dinfo['scores']}")
    lig_labels = np.array([lcmap[c] for c in lcl])
    lig_mod_scores = score_modules_cells(X_lig, gene_to_idx, modules)
    lig_summary = summarize_groups(X_lig, gene_to_idx, lig_labels, donors_lig, lig_mod_scores, anchor_genes)

    print("\n--- ACL Ligamentocyte Subtypes: Module Enrichment ---")
    for st, info in sorted(lig_summary.items(), key=lambda kv: kv[1]["modules"]["M4_Fibroblast_DN_Top100"]["mean_z"], reverse=True):
        m1 = info["modules"]["M1_GWAS_ECM"]
        m3 = info["modules"]["M3_Serum_ECM_Clean"]
        m4d = info["modules"]["M4_Fibroblast_DN_Top100"]
        m4u = info["modules"]["M4b_Fibroblast_UP_All"]
        pi16_p = info["anchors"].get("PI16", {}).get("pct_pos", 0)
        comp_p = info["anchors"].get("COMP", {}).get("pct_pos", 0)
        myoc_p = info["anchors"].get("MYOC", {}).get("pct_pos", 0)
        thbs4_p = info["anchors"].get("THBS4", {}).get("pct_pos", 0)
        print(f"  {st:30s} (n={info['n_cells']:5d}) | M4_DN={m4d['mean_z']:+.3f} (g={m4d['hedges_g_vs_rest']}) | M1={m1['mean_z']:+.3f} | M3={m3['mean_z']:+.3f} | M4_UP={m4u['mean_z']:+.3f} | PI16={pi16_p:.0f}% COMP={comp_p:.0f}% MYOC={myoc_p:.0f}% THBS4={thbs4_p:.0f}%")

    # Donor-level Pseudobulk Sex Comparison (n=5 Female vs n=4 Male) in Ligamentocytes!
    print("\n--- Donor-Level Pseudobulk Sex Dimorphism in ACL Ligamentocytes (5F vs 4M) ---")
    uniq_donors = sorted(set(donors_lig))
    donor_sex = {d: sexes_lig[donors_lig == d][0] for d in uniq_donors}
    pb_rows = {}
    donor_subprop = {}
    for d in uniq_donors:
        dm = donors_lig == d
        counts = np.asarray(X_lig_raw[dm].sum(axis=0)).ravel().astype(np.float64)
        tot = counts.sum()
        cpm = counts * 1e6 / max(tot, 1.0)
        pb_rows[d] = np.log2(cpm + 1.0)
        # Subtype proportions per donor
        sub_vc = pd.Series(lig_labels[dm]).value_counts(normalize=True).to_dict()
        donor_subprop[d] = {"sex": donor_sex[d], "n_lig_cells": int(dm.sum()), "props": {k: round(float(v), 4) for k, v in sub_vc.items()}}

    pb_df = pd.DataFrame(pb_rows, index=common_genes)
    f_donors = [d for d in uniq_donors if donor_sex[d] == "Female"]
    m_donors = [d for d in uniq_donors if donor_sex[d] == "Male"]

    # Test pre-registered hEDS anchor + hormone panel (donor-level, no pseudoreplication!)
    sex_panel = sorted(set(
        modules["M1_GWAS_ECM"] + modules["M2_GWAS_NeuroVasc"] + modules["M3_Serum_ECM_Clean"]
        + ["PI16", "TNMD", "SCX", "MKX", "ESR1", "ESR2", "AR", "PGR", "PGRMC1", "MMP1", "MMP3", "POSTN", "CLEC10A", "C1R"]
    ))
    sex_results = []
    for g in sex_panel:
        if g not in pb_df.index:
            continue
        fv = pb_df.loc[g, f_donors].values
        mv = pb_df.loc[g, m_donors].values
        diff = float(np.mean(fv) - np.mean(mv))  # log2 fold change F vs M
        g_eff = hedges_g(fv, mv)
        _, p_t = stats.ttest_ind(fv, mv, equal_var=False)
        _, p_u = stats.mannwhitneyu(fv, mv, alternative="two-sided")
        sex_results.append({
            "gene": g,
            "female_mean_log2cpm": round(float(np.mean(fv)), 3),
            "male_mean_log2cpm": round(float(np.mean(mv)), 3),
            "log2fc_F_vs_M": round(diff, 3),
            "hedges_g_F_vs_M": round(g_eff, 3),
            "p_welch": float(p_t) if not np.isnan(p_t) else 1.0,
            "p_mwu": float(p_u),
        })
    qs = bh_fdr([r["p_welch"] for r in sex_results])
    for r, q in zip(sex_results, qs):
        r["fdr_welch"] = float(q)
    sex_results.sort(key=lambda r: r["p_welch"])
    for r in sex_results[:15]:
        print(f"  {r['gene']:10s} F={r['female_mean_log2cpm']:5.2f} M={r['male_mean_log2cpm']:5.2f} log2FC={r['log2fc_F_vs_M']:+.2f} g={r['hedges_g_F_vs_M']:+.2f} p={r['p_welch']:.4f} FDR={r['fdr_welch']:.3f}")

    # Test subcluster proportion difference F vs M
    subprop_tests = {}
    for st in sorted(set(lig_labels)):
        fv = [donor_subprop[d]["props"].get(st, 0.0) for d in f_donors]
        mv = [donor_subprop[d]["props"].get(st, 0.0) for d in m_donors]
        _, p_u = stats.mannwhitneyu(fv, mv, alternative="two-sided")
        subprop_tests[st] = {
            "female_mean_prop": round(float(np.mean(fv)), 4),
            "male_mean_prop": round(float(np.mean(mv)), 4),
            "hedges_g": round(hedges_g(fv, mv), 3),
            "p_mwu": float(p_u),
        }
    print("ACL Ligamentocyte Subtype Proportions (F vs M):", subprop_tests)

    out = {
        "dataset": "GSE283098",
        "pmid": "41587266",
        "n_cells_qc": int(X_log.shape[0]),
        "n_ligamentocytes": int(X_lig.shape[0]),
        "n_female_donors": len(f_donors),
        "n_male_donors": len(m_donors),
        "donor_counts": pd.Series(donors).value_counts().to_dict(),
        "major_clusters_diag": cdiag,
        "major_summary": major_summary,
        "lig_clusters_diag": lcdiag,
        "lig_summary": lig_summary,
        "donor_subprop": donor_subprop,
        "subprop_sex_tests": subprop_tests,
        "pseudobulk_sex_panel": sex_results,
    }
    p = os.path.join(OUT_DIR, "phase3_acl_sc.json")
    with open(p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved -> {p}")
    return out

if __name__ == "__main__":
    mods = load_modules()
    run_skin_scrna(mods)
    run_acl_scrna(mods)
    print("\nALL STAGE B SINGLE-CELL ANALYSES COMPLETE!")
