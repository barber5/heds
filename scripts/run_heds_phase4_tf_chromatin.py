#!/usr/bin/env python3
"""
Phase 4 Prong 4: Upstream Transcription Factor Network, ENCODE cCRE Chromatin Audit,
and JASPAR Allele-Specific Motif Disruption (Delta-PWM) at Phase 1 Lead Loci.

Uses official skill wrapper scripts:
  - encode-ccres-database/scripts/screen_api.py
  - jaspar-database/scripts/jaspar_api.py
Plus Enrichr (ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X, TRRUST_Transcription_Factors_2019)
and Ensembl GRCh38 REST API for flanking reference DNA sequences.
"""
import json
import os
import subprocess
import time
import urllib.request
import numpy as np
import pandas as pd

OUT_DIR = "/Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75/scratch/heds"
os.makedirs(OUT_DIR, exist_ok=True)

ENCODE_DIR = "/Users/rickbarber/.gemini/config/plugins/genomics/skills/encode_ccres_database"
JASPAR_DIR = "/Users/rickbarber/.gemini/config/plugins/genomics/skills/jaspar_database"
FIB_XLSX = "forge3d_bio/data/heds_proteomics/fibroblasts/cells2022/Supplementary materials/Table S2.xlsx"
MECH_DIR = "forge3d_bio/data/heds_mechanistic"

LEAD_SNPS = [
    {"gene": "FNDC1",      "rsid": "rs62432291", "chr": "chr6",  "pos": 159200055, "ref": "C", "alt": "T", "avi": 27.04},
    {"gene": "EFEMP1",     "rsid": "rs3791679",  "chr": "chr2",  "pos": 55869757,  "ref": "A", "alt": "G", "avi": 22.01},
    {"gene": "SMURF2",     "rsid": "rs6504249",  "chr": "chr17", "pos": 64680031,  "ref": "A", "alt": "G", "avi": 19.47},
    {"gene": "ACKR3",      "rsid": "rs1669778",  "chr": "chr2",  "pos": 236642636, "ref": "C", "alt": "T", "avi": 17.80},
    {"gene": "PIEZO1",     "rsid": "rs78579285", "chr": "chr16", "pos": 88746652,  "ref": "C", "alt": "T", "avi": 16.39},
    {"gene": "CMYA5/THBS4","rsid": "chr5:79850587","chr":"chr5", "pos": 79850587,  "ref": "G", "alt": "A", "avi": 15.25},
    {"gene": "COL12A1",    "rsid": "rs41269313", "chr": "chr6",  "pos": 75195128,  "ref": "G", "alt": "C", "avi": 14.11},
    {"gene": "COL5A3",     "rsid": "rs12971542", "chr": "chr19", "pos": 10008024,  "ref": "C", "alt": "T", "avi": 13.78},
    {"gene": "ABI3BP",     "rsid": "chr3:100841115","chr":"chr3","pos": 100841115, "ref": "C", "alt": "T", "avi": 12.51},
    {"gene": "FHL1 (chrX)","rsid": "rs7472980",  "chr": "chrX",  "pos": 136121870, "ref": "G", "alt": "A", "avi": None},
    {"gene": "BGN (chrX)", "rsid": "chrX:153503691","chr":"chrX","pos": 153503691, "ref": "G", "alt": "C", "avi": None},
]

TF_PANEL = ["ESR1", "ESR2", "PGR", "AR", "NR3C1", "FOS", "JUN", "RELA", "NFKB1", "TEAD1", "SMAD3", "CTCF"]

def parse_eu_float(x):
    if pd.isna(x): return np.nan
    if isinstance(x, (int, float)): return float(x)
    try: return float(str(x).strip().replace(",", "."))
    except Exception: return np.nan

def query_enrichr(gene_list, desc, libs=("ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X", "TRRUST_Transcription_Factors_2019", "ChEA_2022")):
    import requests
    r = requests.post(
        "https://maayanlab.cloud/Enrichr/addList",
        files={"list": (None, "\n".join(gene_list)), "description": (None, desc)},
        timeout=30,
    )
    r.raise_for_status()
    uid = r.json()["userListId"]
    res = {}
    for lib in libs:
        er = requests.get(
            f"https://maayanlab.cloud/Enrichr/enrich?userListId={uid}&backgroundType={lib}",
            timeout=30,
        )
        er.raise_for_status()
        rows = er.json().get(lib, [])
        top = []
        for row in rows[:15]:
            # [rank, term, pval, zscore, combined_score, overlap_genes, adj_pval, ...]
            top.append({
                "term": row[1],
                "pval": float(row[2]),
                "adj_pval": float(row[6]),
                "combined_score": round(float(row[4]), 2),
                "n_overlap": len(row[5]),
                "overlap_sample": row[5][:10],
            })
        res[lib] = top
        time.sleep(0.25)
    return res

def run_enrichr_tf_networks():
    print("\n" + "=" * 70)
    print("PART 1: UPSTREAM MASTER TF ChIP-seq & TRRUST ENRICHMENT")
    print("=" * 70)
    df = pd.read_excel(FIB_XLSX, sheet_name="hEDS-HSD vs control", header=0)
    gcol = [c for c in df.columns if "Gene" in str(c) and "Symbol" in str(c)][0]
    fcol = [c for c in df.columns if "Fold" in str(c)][0]
    df["gene"] = df[gcol].astype(str).str.strip()
    df["fc"] = df[fcol].apply(parse_eu_float)
    df = df.dropna(subset=["gene", "fc"]).drop_duplicates(subset=["gene"])
    dn_all = df[df["fc"] < 0]["gene"].tolist()
    up_all = df[df["fc"] > 0]["gene"].tolist()

    # Load Soft 4 kPa vs TCP to extract exact Mechano-Blindness Core (concordant DN & concordant UP)
    df292 = pd.read_csv(os.path.join(MECH_DIR, "GSE292801_NormCountMatrix.csv.gz"))
    df292 = df292.dropna(subset=["hgnc_symbol"]).drop_duplicates(subset=["hgnc_symbol"]).set_index("hgnc_symbol")
    soft = df292[[f"W-4-72_{i}" for i in range(1,5)]].mean(axis=1)
    tcp = df292[[f"W-T-72_{i}" for i in range(1,5)]].mean(axis=1)
    lfc_soft = np.log2((soft + 1.0) / (tcp + 1.0))

    mech_dn = [g for g in dn_all if g in lfc_soft.index and lfc_soft[g] <= -0.5]
    mech_up = [g for g in up_all if g in lfc_soft.index and lfc_soft[g] >= 0.5]

    # Load EPC vs cAMP-only to extract exact Hormone-Brake Rescued Core (hEDS-UP repressed by E2+P4)
    df325 = pd.read_csv(os.path.join(MECH_DIR, "GSE325553_rawCounts_all.csv.gz"))
    gc = df325.columns[0]
    df325 = df325.dropna(subset=[gc]).drop_duplicates(subset=[gc]).set_index(gc)
    num = df325.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    cpm = num.div(num.sum(axis=0), axis=1) * 1e6
    lfc_epc = np.log2((cpm[["E1","E2","E3","E5","E6"]].mean(axis=1) + 1.0) / (cpm[["A1","A2","A3","A4","A5"]].mean(axis=1) + 1.0))
    horm_rescued_up = [g for g in up_all if g in lfc_epc.index and lfc_epc[g] <= -0.5]

    print(f"Gene sets: M4_DN={len(dn_all)}, M4_UP={len(up_all)}, Soft_Mechano_DN={len(mech_dn)}, Soft_Mechano_UP={len(mech_up)}, Hormone_Rescued_UP={len(horm_rescued_up)}")

    sets = {
        "M4_Fibroblast_DN_All": dn_all,
        "M4b_Fibroblast_UP_All": up_all,
        "Mechano_Soft4kPa_Concordant_DN": mech_dn,
        "Mechano_Soft4kPa_Concordant_UP": mech_up,
        "Hormone_E2P4_Repressed_UP": horm_rescued_up,
    }
    tf_out = {}
    for sname, glist in sets.items():
        if len(glist) < 10:
            continue
        res = query_enrichr(glist, sname)
        tf_out[sname] = {"n_genes": len(glist), "enrichr": res}
        print(f"\n--- {sname} (n={len(glist)}) ---")
        for lib in ("ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X", "TRRUST_Transcription_Factors_2019"):
            hits = res[lib][:6]
            print(f"  [{lib}]:")
            for h in hits:
                print(f"    {h['term']:32s} n={h['n_overlap']:3d} p={h['pval']:.2e} FDR={h['adj_pval']:.2e} score={h['combined_score']:.1f}")
    return tf_out

def run_encode_ccres():
    print("\n" + "=" * 70)
    print("PART 2: ENCODE cCRE CHROMATIN AUDIT (UCSC encodeCcreCombined GRCh38)")
    print("=" * 70)
    ccre_res = []
    for snp in LEAD_SNPS:
        url = f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track=encodeCcreCombined;chrom={snp['chr']};start={snp['pos']-500};end={snp['pos']+500}"
        hits = []
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "hEDS-Encode-Audit/1.0"})
            with urllib.request.urlopen(req, timeout=20) as r:
                data = json.loads(r.read().decode("utf-8"))
            for c in data.get("encodeCcreCombined", []):
                s0, e0 = int(c.get("chromStart", 0)), int(c.get("chromEnd", 0))
                direct = (s0 <= snp["pos"] <= e0)
                dist = 0 if direct else min(abs(snp["pos"] - s0), abs(snp["pos"] - e0))
                hits.append({
                    "accession": c.get("name"),
                    "group": c.get("ucscLabel") or c.get("encodeLabel"),
                    "encode_label": c.get("encodeLabel"),
                    "start": s0, "end": e0,
                    "direct_overlap": direct,
                    "dist_bp": dist,
                    "zscore": c.get("zScore"),
                })
        except Exception as e:
            print(f"  [WARN] UCSC cCRE fetch failed for {snp['gene']}: {e}")
        hits.sort(key=lambda x: x["dist_bp"])
        ccre_res.append({**snp, "n_ccres_1kb": len(hits), "nearest_ccres": hits[:3]})
        avi_s = f"{snp['avi']:5.2f}" if snp["avi"] is not None else " chrX"
        if hits:
            h0 = hits[0]
            ov = "DIRECT HIT" if h0["direct_overlap"] else f"{h0['dist_bp']}bp away"
            print(f"  {snp['gene']:12s} {snp['rsid']:14s} (AVI={avi_s}) -> {h0['accession']} [{h0['encode_label']}] ({ov}, Z={h0['zscore']})")
        else:
            print(f"  {snp['gene']:12s} {snp['rsid']:14s} (AVI={avi_s}) -> No ENCODE cCRE within ±500bp")
        time.sleep(0.15)
    return ccre_res

def fetch_hg38_seq(chrom, start, end):
    c = chrom.replace("chr", "")
    url = f"https://rest.ensembl.org/sequence/region/human/{c}:{start}..{end}:1?content-type=text/plain"
    req = urllib.request.Request(url, headers={"User-Agent": "hEDS-Motif-Audit/1.0"})
    with urllib.request.urlopen(req, timeout=20) as r:
        return r.read().decode("utf-8").strip().upper()

def revcomp(seq):
    tr = str.maketrans("ACGTN", "TGCAN")
    return seq.translate(tr)[::-1]

def parse_jaspar_pfm_to_pwm(pfm_dict):
    # pfm_dict: {'A': [...], 'C': [...], 'G': [...], 'T': [...]}
    bases = ["A", "C", "G", "T"]
    mat = np.array([pfm_dict[b] for b in bases], dtype=float)
    # Add pseudocount 0.25 per base (Laplace +1 total) -> log2(p / 0.25)
    col_sum = mat.sum(axis=0, keepdims=True)
    probs = (mat + 0.25) / (col_sum + 1.0)
    pwm = np.log2(probs / 0.25)
    return pwm  # 4 x L

def best_motif_score(seq, pwm, snp_idx):
    """Best PWM log-odds score across all windows overlapping snp_idx (both strands)."""
    b2i = {"A": 0, "C": 1, "G": 2, "T": 3}
    L = pwm.shape[1]
    best = -999.0
    for strand_seq, s_pos in [(seq, snp_idx), (revcomp(seq), len(seq) - 1 - snp_idx)]:
        start_min = max(0, s_pos - L + 1)
        start_max = min(len(strand_seq) - L, s_pos)
        for st in range(start_min, start_max + 1):
            sub = strand_seq[st:st + L]
            if any(ch not in b2i for ch in sub):
                continue
            sc = sum(pwm[b2i[ch], k] for k, ch in enumerate(sub))
            if sc > best:
                best = sc
    return float(best)

def run_jaspar_motif_disruption():
    import re
    print("\n" + "=" * 70)
    print("PART 3: JASPAR ALLELE-SPECIFIC TF MOTIF DISRUPTION (DELTA-PWM)")
    print("=" * 70)
    tf_pwms = {}
    for tf in TF_PANEL:
        p = subprocess.run(
            ["uv", "run", "--directory", JASPAR_DIR, "scripts/jaspar_api.py", "resolve_tf_id", "--name", tf, "--tax-id", "9606"],
            capture_output=True, text=True, timeout=30
        )
        # Parse blocks "- Matrix ID: MA...\n  Name: ..."
        matches = re.findall(r"Matrix ID:\s*(MA\d+\.\d+)\s*\n\s*Name:\s*([^\n]+)", p.stdout)
        if not matches:
            print(f"  Could not resolve JASPAR ID for {tf}")
            continue
        exact = [m for m in matches if m[1].strip().upper() == tf.upper()]
        pool = exact if exact else matches
        # Take highest version (last in list)
        mid, mname = pool[-1]
        p2 = subprocess.run(
            ["uv", "run", "--directory", JASPAR_DIR, "scripts/jaspar_api.py", "get_tf_motif", "--matrix-id", mid],
            capture_output=True, text=True, timeout=30
        )
        pfm = {}
        for base in ("A", "C", "G", "T"):
            bm = re.search(rf"^{base}\s*\[\s*([^\]]+)\]", p2.stdout, re.MULTILINE)
            if bm:
                pfm[base] = [float(x) for x in bm.group(1).split()]
        if len(pfm) == 4:
            pwm = parse_jaspar_pfm_to_pwm(pfm)
            max_sc = float(pwm.max(axis=0).sum())
            tf_pwms[tf] = {"matrix_id": mid, "name": mname.strip(), "pwm": pwm, "max_score": max_sc}
            print(f"  Loaded JASPAR {tf:6s} -> {mid} ({mname.strip()}, len={pwm.shape[1]}, max_sc={max_sc:.1f})")
        else:
            print(f"  PFM parse failed for {tf} ({mid})")

    # Scan each lead SNP (±25 bp hg38 sequence from Ensembl)
    motif_hits = []
    for snp in LEAD_SNPS:
        flank = 25
        seq = fetch_hg38_seq(snp["chr"], snp["pos"] - flank, snp["pos"] + flank)
        ref_base = seq[flank]
        if ref_base != snp["ref"]:
            print(f"  [WARN] {snp['gene']} ref mismatch: expected {snp['ref']}, Ensembl hg38 has {ref_base} (swapping ref/alt)")
            snp_ref, snp_alt = ref_base, (snp["ref"] if snp["alt"] == ref_base else snp["alt"])
        else:
            snp_ref, snp_alt = snp["ref"], snp["alt"]
        alt_seq = seq[:flank] + snp_alt + seq[flank + 1:]
        snp_hits = []
        for tf, info in tf_pwms.items():
            sc_ref = best_motif_score(seq, info["pwm"], flank)
            sc_alt = best_motif_score(alt_seq, info["pwm"], flank)
            delta = sc_alt - sc_ref
            rel_max = max(sc_ref, sc_alt) / max(info["max_score"], 1.0)
            snp_hits.append({
                "tf": tf, "matrix_id": info["matrix_id"],
                "ref_score": round(sc_ref, 2), "alt_score": round(sc_alt, 2),
                "delta_bits": round(delta, 2), "rel_max": round(rel_max, 3),
            })
        snp_hits.sort(key=lambda x: abs(x["delta_bits"]), reverse=True)
        strong = [h for h in snp_hits if abs(h["delta_bits"]) >= 2.0 and h["rel_max"] >= 0.40]
        motif_hits.append({**snp, "strong_disruptions": strong, "top5_deltas": snp_hits[:5]})
        if strong:
            s_str = ", ".join(f"{h['tf']}({h['matrix_id']}): {h['ref_score']:.1f}->{h['alt_score']:.1f} ({h['delta_bits']:+.1f} bits, rel={h['rel_max']:.2f})" for h in strong[:4])
            print(f"  {snp['gene']:12s} {snp['rsid']:14s} | {s_str}")
        else:
            h0 = snp_hits[0]
            print(f"  {snp['gene']:12s} {snp['rsid']:14s} | Top: {h0['tf']} ({h0['delta_bits']:+.1f} bits, rel={h0['rel_max']:.2f})")
        time.sleep(0.15)
    return motif_hits

def main():
    tf_net = run_enrichr_tf_networks()
    ccres = run_encode_ccres()
    motifs = run_jaspar_motif_disruption()

    out = {
        "enrichr_tf_networks": tf_net,
        "encode_ccres": ccres,
        "jaspar_motif_disruption": motifs,
    }
    p = os.path.join(OUT_DIR, "phase4_tf_chromatin_audit.json")
    with open(p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved -> {p}")

if __name__ == "__main__":
    main()
