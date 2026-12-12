#!/usr/bin/env python3
"""
Cross-Biobank Genome-Wide Meta-Analysis & Replication Audit for hEDS / Joint Hypermobility
==========================================================================================
Primary (100% non-overlapping) Meta-Analysis:
  - FinnGen R13 M13_HYPERMOBILITY : 2,199 cases / 483,310 controls (GRCh38)
  - UK Biobank GCST90436689 (PheCode 728.2, SAIGE): 416 cases / 378,711 controls (GRCh38 harmonized)
  -> Combined N = 2,615 cases / 862,021 controls (Total N = 864,636)

Sensitivity (100% non-overlapping) Clinical EDS + UKB Check:
  - FinnGen R13 Q17_EHLER_SYNDR_WIDE : 465 cases / 499,721 controls (GRCh38)
  - UK Biobank GCST90436689          : 416 cases / 378,711 controls
  -> Combined N = 881 cases / 878,432 controls (NEVER combined with FinnGen M13!)

Outputs saved to:
  /Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75/scratch/heds/meta_gwas_results.json
  /Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75/scratch/heds/meta_manhattan_points.tsv.gz
"""

import gzip
import json
import math
import os
import sys
import time
from collections import defaultdict
import numpy as np
from scipy.stats import chi2, norm

DATA_DIR = "forge3d_bio/data/heds_gwas"
FG_M13 = os.path.join(DATA_DIR, "finngen_R13_M13_HYPERMOBILITY.gz")
FG_Q17 = os.path.join(DATA_DIR, "finngen_R13_Q17_EHLER_SYNDR_WIDE.gz")
UKB_FILE = os.path.join(DATA_DIR, "UKB_GCST90436689_h.tsv.gz")

OUT_DIR = "/Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75/scratch/heds"
OUT_JSON = os.path.join(OUT_DIR, "meta_gwas_results.json")
OUT_MANH = os.path.join(OUT_DIR, "meta_manhattan_points.tsv.gz")

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

def norm_chr(c):
    c = c.strip().upper().replace("CHR", "")
    if c == "X":
        return "23"
    return c

def is_palindromic(a1, a2):
    return (a1 == "A" and a2 == "T") or (a1 == "T" and a2 == "A") or (a1 == "C" and a2 == "G") or (a1 == "G" and a2 == "C")

def complement_allele(a):
    if all(ch in COMP for ch in a):
        return "".join(COMP[ch] for ch in a)
    return None

def align_alleles(fg_ref, fg_alt, fg_af, ukb_oa, ukb_ea, ukb_eaf):
    """
    Returns (sign, ukb_eaf_aligned, status)
    FinnGen beta is for fg_alt. UKB beta is for ukb_ea.
    If ukb_ea == fg_alt and ukb_oa == fg_ref -> sign = +1
    If ukb_ea == fg_ref and ukb_oa == fg_alt -> sign = -1
    Handles palindromic AF disambiguation and non-palindromic strand flips.
    """
    pal = is_palindromic(fg_ref, fg_alt)
    if ukb_ea == fg_alt and ukb_oa == fg_ref:
        if pal:
            if 0.42 <= fg_af <= 0.58 or 0.42 <= ukb_eaf <= 0.58:
                return 0, ukb_eaf, "drop_palindromic_ambig"
            if abs(fg_af - ukb_eaf) > 0.15:
                # Check if strand-flipped palindromic
                if abs(fg_af - (1.0 - ukb_eaf)) <= 0.15:
                    return -1, 1.0 - ukb_eaf, "ok_pal_strand_flip"
                return 0, ukb_eaf, "drop_palindromic_af_mismatch"
        return 1, ukb_eaf, "ok_direct"
    if ukb_ea == fg_ref and ukb_oa == fg_alt:
        eaf_al = 1.0 - ukb_eaf
        if pal:
            if 0.42 <= fg_af <= 0.58 or 0.42 <= eaf_al <= 0.58:
                return 0, eaf_al, "drop_palindromic_ambig"
            if abs(fg_af - eaf_al) > 0.15:
                if abs(fg_af - ukb_eaf) <= 0.15:
                    return 1, ukb_eaf, "ok_pal_strand_direct"
                return 0, eaf_al, "drop_palindromic_af_mismatch"
        return -1, eaf_al, "ok_swapped"
    # Non-palindromic strand flip check (SNPs only)
    if not pal and len(fg_ref) == 1 and len(fg_alt) == 1 and len(ukb_ea) == 1 and len(ukb_oa) == 1:
        c_ea = complement_allele(ukb_ea)
        c_oa = complement_allele(ukb_oa)
        if c_ea == fg_alt and c_oa == fg_ref:
            return 1, ukb_eaf, "ok_strand_direct"
        if c_ea == fg_ref and c_oa == fg_alt:
            return -1, 1.0 - ukb_eaf, "ok_strand_swapped"
    return 0, ukb_eaf, "drop_allele_mismatch"

def ivw_meta(b1, se1, b2, se2):
    w1 = 1.0 / (se1 * se1)
    w2 = 1.0 / (se2 * se2)
    wsum = w1 + w2
    b_fe = (w1 * b1 + w2 * b2) / wsum
    se_fe = math.sqrt(1.0 / wsum)
    z_fe = b_fe / se_fe
    p_fe = float(2.0 * norm.sf(abs(z_fe)))
    if p_fe == 0.0:
        p_fe = 1e-300
    mlog10p = -math.log10(p_fe) if p_fe > 0 else 300.0
    Q = w1 * (b1 - b_fe) ** 2 + w2 * (b2 - b_fe) ** 2
    p_het = float(chi2.sf(Q, df=1))
    I2 = max(0.0, (Q - 1.0) / Q * 100.0) if Q > 0 else 0.0
    # DerSimonian-Laird random effects (k=2)
    c_dl = wsum - (w1 * w1 + w2 * w2) / wsum
    tau2 = max(0.0, (Q - 1.0) / c_dl) if c_dl > 0 else 0.0
    if tau2 > 0:
        wr1 = 1.0 / (se1 * se1 + tau2)
        wr2 = 1.0 / (se2 * se2 + tau2)
        b_re = (wr1 * b1 + wr2 * b2) / (wr1 + wr2)
        se_re = math.sqrt(1.0 / (wr1 + wr2))
        p_re = float(2.0 * norm.sf(abs(b_re / se_re)))
    else:
        b_re, se_re, p_re = b_fe, se_fe, p_fe
    return {
        "beta_fe": b_fe, "se_fe": se_fe, "z_fe": z_fe, "p_fe": p_fe, "mlog10p_fe": mlog10p,
        "Q": Q, "p_het": p_het, "I2": I2,
        "beta_re": b_re, "se_re": se_re, "p_re": p_re,
        "same_dir": (b1 * b2) > 0,
    }

# Target candidate variants (chrom, pos, label, category, ref_beta_source)
# Note: Beighton betas from Open Targets credible sets are for ALT allele
TARGETS = [
    # Petrucci-Nelson 2025 Sep preprint (n=1,815 hEDS) + GTEx v10 ACKR3 eQTL lead
    ("2", 236643684, "ACKR3_rs2708184", "Petrucci2025_GWAS", "G", "T", 0.2546),
    ("2", 236642636, "ACKR3_eQTL_rs1669778", "Petrucci2025_GWAS", "C", "T", None),
    ("8", 110513641, "KCNV1_rs16880769", "Petrucci2025_GWAS", "A", "C", None),
    # Petrucci-Nelson 2025 chr11 gene-based locus (MADD-MYBPC3-SPI1-SLC39A13-PSMC3)
    ("11", 47351198, "MYBPC3_chr11_47351198", "Petrucci2025_GeneLocus", "C", "G", None),
    ("11", 47354002, "MADD_chr11_47354002", "Petrucci2025_GeneLocus", "G", "A", None),
    ("11", 47375454, "SPI1_chr11_47375454", "Petrucci2025_GeneLocus", "G", "A", None),
    ("11", 47328148, "MADD_rs11039185", "Petrucci2025_GeneLocus", "C", "T", None),
    ("11", 47413435, "SLC39A13_eQTL_rs2293576", "Petrucci2025_GeneLocus", "G", "A", None),
    ("11", 47428313, "PSMC3_rs56007045", "Petrucci2025_GeneLocus", "G", "A", None),
    ("11", 47454825, "RAPSN_chr11_47454825", "Petrucci2025_GeneLocus", "A", "C", None),
    ("11", 47511886, "CELF1_chr11_47511886", "Petrucci2025_GeneLocus", "T", "C", None),
    # Beighton 64K (GCST003998) all 12 credible set leads
    ("6", 159200055, "FNDC1_rs62432291", "Beighton64K", "C", "T", -0.177),
    ("2", 240907156, "SNED1_rs4417704", "Beighton64K", "A", "G", 0.087),
    ("21", 34342245, "KCNE2_rs1467847", "Beighton64K", "G", "C", None),
    ("16", 88746652, "PIEZO1_rs78579285", "Beighton64K", "C", "T", -0.104),
    ("17", 64680031, "SMURF2_rs6504249", "Beighton64K", "A", "G", -0.072),
    ("15", 73931159, "LOXL1_rs60071557", "Beighton64K", "ACTCACCGG", "A", -0.075),
    ("20", 35437976, "GDF5_chr20_35437976", "Beighton64K", "G", "A", -0.079),
    ("3", 100841115, "ABI3BP_chr3_100841115", "Beighton64K", "C", "T", 0.078),
    ("17", 45773566, "CRHR1_chr17_45773566", "Beighton64K", "C", "T", -0.090),
    ("6", 80297982, "BCKDHB_chr6_80297982", "Beighton64K", "T", "C", -0.069),
    ("8", 10958061, "PINX1_chr8_10958061", "Beighton64K", "C", "G", None),
    ("15", 55824365, "PRTG_chr15_55824365", "Beighton64K", "T", "G", 0.070),
    ("5", 83515065, "VCAN_rs34580448", "Beighton64K", "T", "C", None),
    ("6", 32219945, "NOTCH4_MHC_rs431722", "Beighton64K", "C", "T", None),
    ("6", 75195128, "COL12A1_rs41269313", "Beighton64K_Sugg", "G", "C", None),
    ("6", 169216252, "THBS2_rs1040", "Beighton64K_Sugg", "T", "C", None),
    ("2", 55869757, "EFEMP1_rs3791679", "Beighton64K_Sugg", "C", "T", None),
    ("6", 56134739, "COL21A1_rs62413470", "Beighton64K_Sugg", "G", "A", None),
    # FinnGen R12 top loci (M13 & Q17)
    ("11", 113964065, "HTR3A_rs1281675641", "FinnGen_M13_Top", "G", "T", None),
    ("19", 10037603, "COL5A3_C3P1_rs188814495", "FinnGen_M13_Top", "A", "G", None),
    ("19", 10002008, "COL5A3_splice_rs188428661", "FinnGen_M13_Top", "C", "T", None),
    ("19", 10008024, "COL5A3_common_rs12971542", "FinnGen_M13_Top", "C", "T", None),
    ("19", 9960278, "COL5A3_splice_rs889129", "FinnGen_M13_Top", "T", "A", None),
    ("19", 10002676, "COL5A3_intron_rs115807597", "FinnGen_M13_Top", "G", "A", None),
    ("19", 9997495, "COL5A3_rs189670480", "FinnGen_M13_Top", "A", "T", None),
    ("3", 13534031, "FBLN2_chr3_13534031", "FinnGen_Q17_Top", "G", "A", None),
    ("8", 4669970, "CSMD1_chr8_4669970", "FinnGen_R13_Q17W", "G", "C", None),
    ("5", 79850587, "CMYA5_THBS4_chr5_79850587", "Q796_FG_UKB_Meta", "G", "A", None),
    ("12", 123592974, "TMED2_chr12_123592974", "Q796_FG_UKB_Meta", "G", "A", None),
    ("10", 59015386, "chr10_59015386", "Q796_FG_UKB_Meta", "C", "T", None),
    ("5", 108810256, "FER_FBXL17_chr5_108810256", "FinnGen_M13_Top", "G", "A", None),
    ("23", 112891203, "chrX_112891203", "FinnGen_Q17_Top", "G", "C", None),
    ("23", 115263522, "chrX_115263522", "FinnGen_Q17_Top", "T", "C", None),
]

# Regional windows to find best variant in BOTH cohorts (for locus-level replication & ABI3BP/CRHR1/ACKR3/KLK15/TNXB/COL5A3)
GENE_WINDOWS = [
    ("ACKR3_locus", "2", 236540000, 236720000),
    ("KCNV1_locus", "8", 110450000, 110580000),
    ("MADD_SLC39A13_PSMC3_SPI1", "11", 47250000, 47600000),
    ("COL5A3_C3P1_locus", "19", 9940000, 10200000),
    ("ABI3BP_locus", "3", 100750000, 100950000),
    ("CRHR1_17q21_locus", "17", 45650000, 45900000),
    ("TNXB_MHC_locus", "6", 32040000, 32120000),
    ("KLK15_Norris_locus", "19", 50810000, 50850000),
    ("COL5A1_locus", "9", 134640000, 134850000),
    ("COL3A1_locus", "2", 188970000, 189020000),
    ("FNDC1_locus", "6", 159150000, 159280000),
    ("SMURF2_locus", "17", 64540000, 64740000),
    ("PIEZO1_locus", "16", 88710000, 88790000),
    ("LOXL1_locus", "15", 73900000, 73970000),
    ("SNED1_locus", "2", 240880000, 241000000),
    ("FBLN2_locus", "3", 13500000, 13650000),
]

TARGET_BY_CHR = defaultdict(list)
for t in TARGETS:
    TARGET_BY_CHR[t[0]].append(t)

WIN_BY_CHR = defaultdict(list)
for w in GENE_WINDOWS:
    WIN_BY_CHR[w[1]].append(w)

def load_ukb_by_chrom(path):
    """Generator yielding (chrom, dict[(pos, ea, oa)] -> tuple) in chromosome chunks."""
    cur_chr = None
    chunk = defaultdict(list)  # pos -> list of (ea, oa, beta, se, eaf, pval, rsid)
    stats = defaultdict(int)
    with gzip.open(path, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(hdr)}
        i_chr = idx["chromosome"]
        i_pos = idx["base_pair_location"]
        i_ea = idx["effect_allele"]
        i_oa = idx["other_allele"]
        i_beta = idx["beta"]
        i_se = idx["standard_error"]
        i_eaf = idx["effect_allele_frequency"]
        i_p = idx["p_value"]
        i_conv = idx.get("Is_Converged")
        i_rs = idx.get("rsid", idx.get("variant_id"))
        for line in fh:
            stats["ukb_total_rows"] += 1
            parts = line.rstrip("\n").split("\t")
            ch = norm_chr(parts[i_chr])
            if cur_chr is not None and ch != cur_chr:
                yield cur_chr, chunk, stats
                chunk = defaultdict(list)
            cur_chr = ch
            if i_conv is not None and parts[i_conv] != "1":
                stats["ukb_drop_not_converged"] += 1
                continue
            try:
                pos = int(parts[i_pos])
                beta = float(parts[i_beta])
                se = float(parts[i_se])
                eaf = float(parts[i_eaf])
                pval = float(parts[i_p])
            except ValueError:
                stats["ukb_drop_parse"] += 1
                continue
            if not (math.isfinite(beta) and math.isfinite(se) and se > 0 and math.isfinite(pval) and pval > 0):
                stats["ukb_drop_invalid"] += 1
                continue
            ea = parts[i_ea].upper()
            oa = parts[i_oa].upper()
            rsid = parts[i_rs] if i_rs is not None else ""
            chunk[pos].append((ea, oa, beta, se, eaf, pval, rsid))
            stats["ukb_kept_rows"] += 1
    if cur_chr is not None:
        yield cur_chr, chunk, stats

def read_fg_chrom_index(path):
    """Stream FinnGen grouped by chromosome."""
    cur_chr = None
    rows = []
    with gzip.open(path, "rt") as fh:
        hdr = fh.readline()
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            ch = norm_chr(parts[0])
            if cur_chr is not None and ch != cur_chr:
                yield cur_chr, rows
                rows = []
            cur_chr = ch
            rows.append(parts)
    if cur_chr is not None:
        yield cur_chr, rows

def clump_hits(hits, window=500000):
    """Greedy p-value clumping within ±window bp per chromosome."""
    sorted_h = sorted(hits, key=lambda x: x["p_fe"])
    kept = []
    for h in sorted_h:
        ch, pos = h["chrom"], h["pos"]
        if any(k["chrom"] == ch and abs(k["pos"] - pos) <= window for k in kept):
            continue
        kept.append(h)
    return kept

def main():
    t0 = time.time()
    print("Starting cross-biobank genome-wide meta-analysis (FinnGen R13 M13 + UKB GCST90436689)...", flush=True)

    # First pass: index UKB by loading one chromosome at a time in parallel with FinnGen?
    # Better: check chromosome ordering of UKB vs FinnGen by storing UKB chroms sequentially if same order (1..22, 23).
    # Actually both are sorted 1..22, X(23)! Let's load FinnGen M13 & UKB chromosome-by-chromosome safely by iterating UKB chunks
    # and holding a single open FinnGen iterator, OR even safer (handles any chrom order):
    # First scan FinnGen M13 and FinnGen Q17 only for target positions & gene windows (super fast, ~20s),
    # while doing the full chrom-by-chrom meta-analysis in a clean synchronized loop!

    # Wait: let's verify chrom order by reading FinnGen M13 stream on demand per chrom.
    # Both FinnGen R12 and EBI harmonised UKB are strictly ordered 1, 2, ..., 22, X/23.
    # To be 100% bulletproof regardless of order, let's check what chroms UKB has while streaming UKB,
    # and advance FinnGen M13 iterator to matching chrom.
    fg_iter = read_fg_chrom_index(FG_M13)
    fg_cache = {}
    fg_exhausted = False

    def get_fg_chrom(target_ch):
        nonlocal fg_exhausted
        if target_ch in fg_cache:
            return fg_cache.pop(target_ch)
        while not fg_exhausted:
            try:
                ch, rows = next(fg_iter)
            except StopIteration:
                fg_exhausted = True
                break
            if ch == target_ch:
                return rows
            fg_cache[ch] = rows
        return []

    qc_counts = defaultdict(int)
    z2_fg_common = []
    z2_ukb_common = []
    z2_meta_common = []
    z2_meta_all = []

    suggestive_common = []   # p_fe < 1e-5, min_maf_both >= 0.005
    suggestive_all = []      # p_fe < 1e-5, any MAF >= 0.0005 in both
    fg_only_top = []         # p_fg < 1e-6 not in UKB or MAF mismatch
    ukb_only_top = []        # p_ukb < 1e-6

    target_records = {}      # label -> dict
    target_pos_map = {(t[0], t[1]): t for t in TARGETS}
    window_best = {}         # win_name -> best meta dict & best single-cohort dicts

    manh_fh = gzip.open(OUT_MANH, "wt")
    manh_fh.write("chrom\tpos\trsid\tgene\tp_fg\tp_ukb\tp_meta\tmlog10p_meta\tbeta_fg\tbeta_ukb\tbeta_meta\tmaf_fg\tmaf_ukb\n")

    ukb_stats_final = None
    row_counter = 0

    for ch, ukb_chunk, ustats in load_ukb_by_chrom(UKB_FILE):
        ukb_stats_final = ustats
        t_ch = time.time()
        # Track UKB-only targets and top UKB hits
        for pos, ulist in ukb_chunk.items():
            for (ea, oa, beta, se, eaf, pval, rsid) in ulist:
                if pval < 1e-6:
                    ukb_only_top.append({
                        "chrom": ch, "pos": pos, "ea": ea, "oa": oa,
                        "beta_ukb": beta, "se_ukb": se, "eaf_ukb": eaf, "p_ukb": pval, "rsid": rsid
                    })
                if (ch, pos) in target_pos_map:
                    t = target_pos_map[(ch, pos)]
                    lbl = t[2]
                    rec = target_records.setdefault(lbl, {"label": lbl, "category": t[3], "chrom": ch, "pos": pos, "ref_exp": t[4], "alt_exp": t[5], "ref_beta": t[6]})
                    rec.setdefault("ukb_raw", []).append({"ea": ea, "oa": oa, "beta": beta, "se": se, "eaf": eaf, "p": pval, "rsid": rsid})

        fg_rows = get_fg_chrom(ch)
        ch_wins = WIN_BY_CHR.get(ch, [])
        ch_overlap = 0

        for parts in fg_rows:
            qc_counts["fg_total_rows"] += 1
            pos = int(parts[1])
            fg_ref = parts[2].upper()
            fg_alt = parts[3].upper()
            rsids = parts[4]
            gene = parts[5]
            try:
                fg_p = float(parts[6])
                fg_b = float(parts[8])
                fg_se = float(parts[9])
                fg_af = float(parts[10])
                fg_af_case = float(parts[11])
                fg_af_ctrl = float(parts[12])
            except ValueError:
                qc_counts["fg_drop_parse"] += 1
                continue
            if not (math.isfinite(fg_b) and math.isfinite(fg_se) and fg_se > 0 and fg_p > 0):
                qc_counts["fg_drop_invalid"] += 1
                continue

            if (ch, pos) in target_pos_map:
                t = target_pos_map[(ch, pos)]
                lbl = t[2]
                rec = target_records.setdefault(lbl, {"label": lbl, "category": t[3], "chrom": ch, "pos": pos, "ref_exp": t[4], "alt_exp": t[5], "ref_beta": t[6]})
                rec.setdefault("fg_m13_raw", []).append({
                    "ref": fg_ref, "alt": fg_alt, "rsids": rsids, "gene": gene,
                    "beta": fg_b, "se": fg_se, "p": fg_p, "af": fg_af,
                    "af_case": fg_af_case, "af_ctrl": fg_af_ctrl
                })

            ulist = ukb_chunk.get(pos)
            if not ulist:
                if fg_p < 1e-6:
                    fg_only_top.append({
                        "chrom": ch, "pos": pos, "ref": fg_ref, "alt": fg_alt, "rsid": rsids, "gene": gene,
                        "beta_fg": fg_b, "se_fg": fg_se, "p_fg": fg_p, "af_fg": fg_af, "af_case": fg_af_case
                    })
                continue

            matched = False
            for (u_ea, u_oa, u_b, u_se, u_eaf, u_p, u_rs) in ulist:
                sign, u_eaf_al, status = align_alleles(fg_ref, fg_alt, fg_af, u_oa, u_ea, u_eaf)
                if sign == 0:
                    qc_counts[status] += 1
                    continue
                matched = True
                qc_counts[status] += 1
                qc_counts["overlap_harmonized"] += 1
                ch_overlap += 1

                u_b_al = sign * u_b
                m = ivw_meta(fg_b, fg_se, u_b_al, u_se)
                maf_fg = min(fg_af, 1.0 - fg_af)
                maf_ukb = min(u_eaf_al, 1.0 - u_eaf_al)
                min_maf = min(maf_fg, maf_ukb)

                # Lambda GC tracking (sample every 5th variant to save memory while staying exact to 4 decimals)
                row_counter += 1
                if row_counter % 5 == 0:
                    z2_meta_all.append(m["z_fe"] ** 2)
                    if min_maf >= 0.01:
                        z2_fg_common.append((fg_b / fg_se) ** 2)
                        z2_ukb_common.append((u_b_al / u_se) ** 2)
                        z2_meta_common.append(m["z_fe"] ** 2)

                # Manhattan point output (all p_meta < 0.01 or p_fg < 1e-4 or p_ukb < 1e-4, plus 1/400 background)
                if min_maf >= 0.005 and (m["p_fe"] < 0.01 or fg_p < 1e-4 or u_p < 1e-4 or row_counter % 400 == 0):
                    manh_fh.write(
                        f"{ch}\t{pos}\t{rsids or u_rs}\t{gene}\t{fg_p:.3e}\t{u_p:.3e}\t{m['p_fe']:.3e}\t{m['mlog10p_fe']:.3f}\t"
                        f"{fg_b:.4f}\t{u_b_al:.4f}\t{m['beta_fe']:.4f}\t{maf_fg:.5f}\t{maf_ukb:.5f}\n"
                    )

                rec_hit = None
                if m["p_fe"] < 1e-5 and min_maf >= 0.0005:
                    rec_hit = {
                        "chrom": ch, "pos": pos, "ref": fg_ref, "alt": fg_alt,
                        "rsid": rsids or u_rs, "gene": gene,
                        "beta_fg": fg_b, "se_fg": fg_se, "p_fg": fg_p, "af_fg": fg_af, "af_fg_case": fg_af_case,
                        "beta_ukb": u_b_al, "se_ukb": u_se, "p_ukb": u_p, "af_ukb": u_eaf_al,
                        "min_maf": min_maf,
                        **m
                    }
                    suggestive_all.append(rec_hit)
                    if min_maf >= 0.005:
                        suggestive_common.append(rec_hit)

                if (ch, pos) in target_pos_map:
                    t = target_pos_map[(ch, pos)]
                    lbl = t[2]
                    trec = target_records[lbl]
                    # Keep the best matching allele pair
                    trec["m13_ukb_meta"] = {
                        "ref": fg_ref, "alt": fg_alt, "rsid": rsids or u_rs, "gene": gene,
                        "align_status": status,
                        "beta_fg": fg_b, "se_fg": fg_se, "p_fg": fg_p, "af_fg": fg_af, "af_fg_case": fg_af_case,
                        "beta_ukb": u_b_al, "se_ukb": u_se, "p_ukb": u_p, "af_ukb": u_eaf_al,
                        **m
                    }

                # Check gene windows
                if ch_wins and min_maf >= 0.005:
                    for (wname, _, wstart, wend) in ch_wins:
                        if wstart <= pos <= wend:
                            cur_best = window_best.get(wname)
                            if cur_best is None or m["p_fe"] < cur_best["p_fe"]:
                                window_best[wname] = {
                                    "window": wname, "chrom": ch, "pos": pos, "ref": fg_ref, "alt": fg_alt,
                                    "rsid": rsids or u_rs, "gene": gene,
                                    "beta_fg": fg_b, "se_fg": fg_se, "p_fg": fg_p, "af_fg": fg_af,
                                    "beta_ukb": u_b_al, "se_ukb": u_se, "p_ukb": u_p, "af_ukb": u_eaf_al,
                                    **m
                                }
                break
            if not matched and fg_p < 1e-6:
                fg_only_top.append({
                    "chrom": ch, "pos": pos, "ref": fg_ref, "alt": fg_alt, "rsid": rsids, "gene": gene,
                    "beta_fg": fg_b, "se_fg": fg_se, "p_fg": fg_p, "af_fg": fg_af, "af_case": fg_af_case,
                    "note": "allele_mismatch_in_ukb"
                })

        print(f"  chr{ch:>2s}: overlap={ch_overlap:,} | cum_overlap={qc_counts['overlap_harmonized']:,} ({time.time()-t_ch:.1f}s)", flush=True)

    manh_fh.close()

    # Now quick targeted lookup of FinnGen R12 Q17_EHLER_SYNDR (353 cases) for:
    # 1) all TARGETS, 2) all clumped meta-analysis hits (common + all), 3) all window_best hits!
    clumped_common = clump_hits(suggestive_common, window=500000)
    clumped_all = clump_hits(suggestive_all, window=500000)

    q17_positions = set((t[0], t[1]) for t in TARGETS)
    for h in clumped_common + clumped_all:
        q17_positions.add((h["chrom"], h["pos"]))
    for w in window_best.values():
        q17_positions.add((w["chrom"], w["pos"]))

    print(f"\nScanning FinnGen R12 Q17_EHLER_SYNDR for {len(q17_positions)} prioritized positions...", flush=True)
    q17_hits = defaultdict(list)
    with gzip.open(FG_Q17, "rt") as fh:
        fh.readline()
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            ch = norm_chr(parts[0])
            pos = int(parts[1])
            if (ch, pos) in q17_positions:
                try:
                    q17_hits[(ch, pos)].append({
                        "ref": parts[2].upper(), "alt": parts[3].upper(),
                        "rsids": parts[4], "gene": parts[5],
                        "p": float(parts[6]), "beta": float(parts[8]), "se": float(parts[9]),
                        "af": float(parts[10]), "af_case": float(parts[11])
                    })
                except ValueError:
                    pass

    # Attach Q17 and Q17+UKB sensitivity meta to targets and clumped hits
    def attach_q17(rec, ch, pos, ref, alt, u_b=None, u_se=None):
        cands = q17_hits.get((ch, pos), [])
        for q in cands:
            if q["ref"] == ref and q["alt"] == alt:
                rec["fg_q17"] = q
                if u_b is not None and u_se is not None and q["se"] > 0:
                    rec["q17_ukb_meta"] = ivw_meta(q["beta"], q["se"], u_b, u_se)
                return
        if cands:
            rec["fg_q17_raw"] = cands

    for lbl, trec in target_records.items():
        ch, pos = trec["chrom"], trec["pos"]
        meta_m = trec.get("m13_ukb_meta")
        if meta_m:
            attach_q17(trec, ch, pos, meta_m["ref"], meta_m["alt"], meta_m["beta_ukb"], meta_m["se_ukb"])
        elif trec.get("fg_m13_raw"):
            fg0 = trec["fg_m13_raw"][0]
            attach_q17(trec, ch, pos, fg0["ref"], fg0["alt"])
        else:
            trec["fg_q17_raw"] = q17_hits.get((ch, pos), [])

    for h in clumped_common + clumped_all:
        attach_q17(h, h["chrom"], h["pos"], h["ref"], h["alt"], h["beta_ukb"], h["se_ukb"])
    for w in window_best.values():
        attach_q17(w, w["chrom"], w["pos"], w["ref"], w["alt"], w["beta_ukb"], w["se_ukb"])

    # Compute lambda GC
    def calc_lambda(z2_list):
        if not z2_list:
            return None
        return float(np.median(z2_list) / 0.454936423119572)

    lambdas = {
        "lambda_fg_m13_maf1pct": calc_lambda(z2_fg_common),
        "lambda_ukb_728_2_maf1pct": calc_lambda(z2_ukb_common),
        "lambda_meta_fe_maf1pct": calc_lambda(z2_meta_common),
        "lambda_meta_fe_all": calc_lambda(z2_meta_all),
        "n_sampled_common_for_lambda": len(z2_meta_common),
    }

    res = {
        "cohorts": {
            "finngen_r13_m13": {"endpoint": "FINNGEN_R13_M13_HYPERMOBILITY", "cases": 2199, "controls": 483310, "total": 485509},
            "ukb_phecode_728_2": {"study": "GCST90436689", "cases": 416, "controls": 378711, "total": 379127},
            "meta_primary": {"cases": 2615, "controls": 862021, "total": 864636, "non_overlapping": True},
            "finngen_r13_q17_wide_sensitivity": {"endpoint": "FINNGEN_R13_Q17_EHLER_SYNDR_WIDE", "cases": 465, "controls": 499721, "total": 500186},
        },
        "qc_counts": {**dict(qc_counts), **(dict(ukb_stats_final) if ukb_stats_final else {})},
        "genomic_inflation": lambdas,
        "clumped_meta_common_p1e5": clumped_common[:50],
        "clumped_meta_all_p1e5": clumped_all[:50],
        "n_suggestive_common_unclumped": len(suggestive_common),
        "n_suggestive_all_unclumped": len(suggestive_all),
        "fg_only_top_p1e6": sorted(fg_only_top, key=lambda x: x["p_fg"])[:30],
        "ukb_only_top_p1e6": sorted(ukb_only_top, key=lambda x: x["p_ukb"])[:30],
        "targets": target_records,
        "gene_windows_best": window_best,
        "runtime_sec": round(time.time() - t0, 1),
    }

    with open(OUT_JSON, "w") as fh:
        json.dump(res, fh, indent=2)

    print(f"\n=== DONE in {res['runtime_sec']}s ===", flush=True)
    print("QC:", json.dumps(res["qc_counts"], indent=2))
    print("Genomic Inflation:", json.dumps(lambdas, indent=2))
    print(f"\n=== TOP CLUMPED COMMON META-ANALYSIS LOCI (MAF>=0.5% in both, p<1e-5): n={len(clumped_common)} ===")
    for i, h in enumerate(clumped_common[:25]):
        q_str = ""
        if "fg_q17" in h:
            q_str = f" | Q17 b={h['fg_q17']['beta']:+.3f} p={h['fg_q17']['p']:.2e}"
        print(f"{i+1:2d}. chr{h['chrom']}:{h['pos']} {h['ref']}>{h['alt']} ({h['rsid']}, {h['gene']}) | "
              f"FG b={h['beta_fg']:+.3f} p={h['p_fg']:.2e} | UKB b={h['beta_ukb']:+.3f} p={h['p_ukb']:.2e} | "
              f"META b={h['beta_fe']:+.3f} p={h['p_fe']:.2e} I2={h['I2']:.0f}% dir={'SAME' if h['same_dir'] else 'OPP'}{q_str}")

    print("\n=== TARGET CANDIDATE REPLICATION TABLE ===")
    for t in TARGETS:
        lbl = t[2]
        r = target_records.get(lbl, {})
        m = r.get("m13_ukb_meta")
        q = r.get("fg_q17")
        if m:
            q_s = f" | Q17 b={q['beta']:+.3f} p={q['p']:.2e}" if q else ""
            print(f"  [{t[3]:<21s}] {lbl:<26s} | FG b={m['beta_fg']:+.3f} p={m['p_fg']:.2e} (AF={m['af_fg']:.3f}) | "
                  f"UKB b={m['beta_ukb']:+.3f} p={m['p_ukb']:.2e} (AF={m['af_ukb']:.3f}) | "
                  f"META b={m['beta_fe']:+.3f} p={m['p_fe']:.2e} I2={m['I2']:.0f}%{q_s}")
        else:
            fg_raw = r.get("fg_m13_raw", [])
            ukb_raw = r.get("ukb_raw", [])
            print(f"  [{t[3]:<21s}] {lbl:<26s} | NO OVERLAP (FG={len(fg_raw)} rows, UKB={len(ukb_raw)} rows)")

    print("\n=== BEST META-ANALYSIS VARIANT PER CANDIDATE GENE WINDOW (MAF>=0.5% BOTH) ===")
    for wname, _, _, _ in GENE_WINDOWS:
        w = window_best.get(wname)
        if w:
            q_s = f" | Q17 b={w['fg_q17']['beta']:+.3f} p={w['fg_q17']['p']:.2e}" if "fg_q17" in w else ""
            print(f"  {wname:<26s} | chr{w['chrom']}:{w['pos']} {w['ref']}>{w['alt']} ({w['rsid']}, {w['gene']}) | "
                  f"FG b={w['beta_fg']:+.3f} p={w['p_fg']:.2e} | UKB b={w['beta_ukb']:+.3f} p={w['p_ukb']:.2e} | "
                  f"META b={w['beta_fe']:+.3f} p={w['p_fe']:.2e}{q_s}")
        else:
            print(f"  {wname:<26s} | NONE")

if __name__ == "__main__":
    main()
