#!/usr/bin/env python3
"""
Phase 4 Prong 2A: Chromosome X (chr23) GWAS Audit of hEDS / Hypermobility
Scans chrX in FinnGen R13 M13_HYPERMOBILITY, FinnGen R13 Q17_EHLER_SYNDR_WIDE,
and FinnGen R12 + UKBB Q17/Q79.6 Meta-Analysis (which were excluded from the Phase 1 autosomal meta).
"""
import gzip
import json
import os
import subprocess
import numpy as np

OUT_DIR = "/Users/rickbarber/.gemini/antigravity/brain/23bb1ff1-4824-480d-ad65-f002bbc27f75/scratch/heds"
os.makedirs(OUT_DIR, exist_ok=True)

GWAS_DIR = "forge3d_bio/data/heds_gwas"

X_CANDIDATES = {
    "AR": (67544021, 67730619),
    "FLNA": (154348524, 154374638),
    "BGN": (153494934, 153509554),
    "TIMP1": (47582313, 47586789),
    "ATP7A": (77910656, 78050395),
    "COL4A5": (108439821, 108697545),
    "COL4A6": (108154822, 108440275),
    "TLR7": (12867072, 12890361),
    "TLR8": (12906439, 12922990),
    "FOXP3": (49250436, 49269727),
    "KDM6A": (44873188, 45112599),
    "XIST": (73820651, 73852753),
    "FHL1": (136146705, 136211359),
    "OGT": (71533112, 71575898),
    "PLP1": (103776506, 103792619),
    "L1CAM": (153861514, 153886173),
    "MAOA": (43654907, 43746824),
    "IL13RA1": (118727298, 118794684),
    "GATA1": (48786554, 48794311),
}

def scan_finngen_chrx(fn, label, p_col_idx=6, beta_col_idx=8, se_col_idx=9, af_col_idx=10, gene_col_idx=5, rsid_col_idx=4):
    path = os.path.join(GWAS_DIR, fn)
    print(f"\nScanning chr23/X in {fn}...")
    # Fast scan using awk via gzip -dc to extract ONLY chr23/X rows!
    cmd = f"gzip -dc '{path}' | awk -F'\\t' 'NR==1 || $1==\"23\" || $1==\"X\" || $1==\"chrX\"'"
    proc = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    hdr = proc.stdout.readline().strip().split("\t")
    print("  Header:", hdr[:12])
    n_x = 0
    top_hits = []
    cand_best = {g: None for g in X_CANDIDATES}

    # Resolve column indices dynamically
    hmap = {h.lstrip("#"): i for i, h in enumerate(hdr)}
    pos_i = hmap.get("pos", hmap.get("POS", 1))
    ref_i = hmap.get("ref", hmap.get("REF", 2))
    alt_i = hmap.get("alt", hmap.get("ALT", 3))
    rs_i = hmap.get("rsids", hmap.get("SNP", 4))
    ng_i = hmap.get("nearest_genes", None)
    p_i = hmap.get("pval", hmap.get("all_inv_var_meta_p", 6))
    b_i = hmap.get("beta", hmap.get("all_inv_var_meta_beta", 8))
    se_i = hmap.get("sebeta", hmap.get("all_inv_var_meta_sebeta", 9))
    af_i = hmap.get("af_alt", hmap.get("FINNGEN_af_alt", 10))
    mlogp_i = hmap.get("mlogp", hmap.get("all_inv_var_meta_mlogp", None))

    for line in proc.stdout:
        parts = line.rstrip("\n").split("\t")
        if len(parts) <= max(p_i, b_i):
            continue
        n_x += 1
        try:
            pos = int(parts[pos_i])
            p_str = parts[p_i]
            if p_str in ("NA", "", "nan"):
                continue
            pval = float(p_str)
            beta = float(parts[b_i])
            se = float(parts[se_i]) if parts[se_i] not in ("NA", "") else np.nan
            af = float(parts[af_i]) if (af_i < len(parts) and parts[af_i] not in ("NA", "")) else np.nan
        except Exception:
            continue

        if pval < 1e-4:
            top_hits.append({
                "pos": pos, "ref": parts[ref_i], "alt": parts[alt_i],
                "rsid": parts[rs_i],
                "nearest_gene": parts[ng_i] if (ng_i is not None and ng_i < len(parts)) else "",
                "beta": round(beta, 4), "se": round(se, 4) if not np.isnan(se) else None,
                "af": round(af, 4) if not np.isnan(af) else None,
                "pval": pval,
            })

        # Candidate gene window (±50 kb)
        for g, (s, e) in X_CANDIDATES.items():
            if s - 50000 <= pos <= e + 50000:
                if cand_best[g] is None or pval < cand_best[g]["pval"]:
                    cand_best[g] = {
                        "pos": pos, "rsid": parts[rs_i], "ref": parts[ref_i], "alt": parts[alt_i],
                        "beta": round(beta, 4), "af": round(af, 4) if not np.isnan(af) else None,
                        "pval": pval,
                    }

    proc.wait()
    top_hits.sort(key=lambda r: r["pval"])
    # Clump top hits by 500kb window
    clumped = []
    for h in top_hits:
        if all(abs(h["pos"] - c["pos"]) > 500000 for c in clumped):
            clumped.append(h)

    print(f"  Total chrX variants scanned: {n_x:,} | Independent loci (p<1e-4): {len(clumped)}")
    for c in clumped[:10]:
        print(f"    chrX:{c['pos']:10d} {c['rsid']:14s} {c['nearest_gene']:14s} beta={c['beta']:+.3f} af={c['af']} p={c['pval']:.2e}")

    print("  Top X-linked candidate genes (within ±50kb):")
    for g, rec in sorted([(g, r) for g, r in cand_best.items() if r is not None], key=lambda x: x[1]["pval"])[:8]:
        print(f"    {g:10s} chrX:{rec['pos']:10d} {rec['rsid']:14s} beta={rec['beta']:+.3f} af={rec['af']} p={rec['pval']:.2e}")

    return {
        "file": fn,
        "label": label,
        "n_chrx_variants": n_x,
        "n_loci_p_lt_1e4": len(clumped),
        "n_loci_p_lt_1e5": sum(1 for c in clumped if c["pval"] < 1e-5),
        "n_loci_p_lt_5e8": sum(1 for c in clumped if c["pval"] < 5e-8),
        "top_clumped_loci": clumped[:20],
        "candidate_genes": cand_best,
    }

def main():
    res = {}
    res["fg_r13_m13"] = scan_finngen_chrx("finngen_R13_M13_HYPERMOBILITY.gz", "FinnGen R13 M13_HYPERMOBILITY")
    res["fg_r13_q17"] = scan_finngen_chrx("finngen_R13_Q17_EHLER_SYNDR_WIDE.gz", "FinnGen R13 Q17_EHLER_SYNDR_WIDE")
    res["fg_r12_ukbb_q17"] = scan_finngen_chrx("finngen_R12_Q17_UKBB_meta.tsv.gz", "FinnGen R12 + UKBB Q17/Q79.6 Meta")

    # Cross-check overlap between M13_HYPERMOBILITY and Q17_EHLER_SYNDR_WIDE top chrX loci (±250kb)
    overlaps = []
    for c1 in res["fg_r13_m13"]["top_clumped_loci"]:
        for c2 in res["fg_r13_q17"]["top_clumped_loci"]:
            if abs(c1["pos"] - c2["pos"]) <= 250000:
                overlaps.append({"m13": c1, "q17": c2})
    res["cross_phenotype_chrx_overlaps"] = overlaps
    print(f"\nCross-phenotype chrX overlaps (p<1e-4 in both M13 & Q17 within 250kb): {len(overlaps)}")
    for ov in overlaps:
        print(" ", ov)

    p = os.path.join(OUT_DIR, "phase4_chrx_gwas_audit.json")
    with open(p, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved -> {p}")

if __name__ == "__main__":
    main()
