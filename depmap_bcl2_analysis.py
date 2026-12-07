"""Reproducible Broad DepMap CRISPR essentiality and lineage co-dependency audit for BCL2 via Open Targets GraphQL v4.

Stratifies verified unique Broad DepMap cell lines (N = 1,208) into:
  - Myeloid / Acute Myeloid Leukemia (AML; N = 32)
  - Lymphoid B-Cell (Non-Myeloma: Mature B-Cell Lymphoma/CLL/MCL [N = 36] + B-ALL [N = 14, incl. ROS-50]; N = 50)
  - Multiple Myeloma (Plasma Cell Myeloma; N = 17)
  - Small Cell Lung Cancer (True SCLC; N = 24, excluding NCI-H727 lung carcinoid and NCI-H2286 adenocarcinoma)
  - Pan-Solid Tumors (non-hematopoietic/non-lymphoid malignant lines)
  - Pan-Cancer Background Control (all N = 1,208 unique DepMap lines)

Excludes non-malignant EBV-transformed B-lymphoblastoid lines misbucketed under Mature B-Cell Neoplasms
(HuNS1 [ACH-000829], KE-97 [ACH-000167]) and deduplicates multi-screen depmapId rows.
"""

from __future__ import annotations

import csv
import json
import math
import ssl
import statistics
import urllib.request
from pathlib import Path

try:
    import certifi
    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except Exception:
    SSL_CTX = ssl.create_default_context()

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "depmap"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

# Verified Ensembl IDs via Open Targets Platform GraphQL v4 search
GENES = {
    "BCL2":    "ENSG00000171791",
    "MCL1":    "ENSG00000143384",
    "BCL2L1":  "ENSG00000171552",
    "BCL2A1":  "ENSG00000140379",
    "BAX":     "ENSG00000087088",
    "BAK1":    "ENSG00000030110",
    "PMAIP1":  "ENSG00000141682",
    "BBC3":    "ENSG00000105327",
    "BCL2L11": "ENSG00000153094",
    "TP53":    "ENSG00000141510",
    "MEN1":    "ENSG00000133895",
    "KMT2A":   "ENSG00000118058",
    "NPM1":    "ENSG00000181163",
    "FLT3":    "ENSG00000122025",
    "BTK":     "ENSG00000010671",
    "CDK9":    "ENSG00000136807",
    "XPO1":    "ENSG00000082898",
    "MYC":     "ENSG00000136997",
    "GPX4":    "ENSG00000167468",
    "NAMPT":   "ENSG00000105835",
    "IRF4":    "ENSG00000137265",
    "PAX5":    "ENSG00000196092",
    "CCND1":   "ENSG00000110092",
    "CDC20":   "ENSG00000117399",
}

GENE_ROLES = {
    "BCL2":    "Primary target (anti-apoptotic BH3-groove)",
    "MCL1":    "Primary venetoclax escape paralog",
    "BCL2L1":  "Platelet-limiting / erythroid escape paralog (BCL-xL)",
    "BCL2A1":  "Monocytic / NF-kB escape paralog (BFL-1)",
    "BAX":     "Apoptotic pore effector (loss drives venetoclax resistance)",
    "BAK1":    "Apoptotic pore effector (CellGemma venetoclax +BAK1)",
    "PMAIP1":  "NOXA pro-apoptotic BH3-only MCL1 antagonist",
    "BBC3":    "PUMA pro-apoptotic BH3-only p53 effector",
    "BCL2L11": "BIM pro-apoptotic BH3-only activator",
    "TP53":    "Tumor suppressor (loss blunts venetoclax apoptosis)",
    "MEN1":    "KMT2A/NPM1 AML chromatin cofactor (CellGemma venetoclax -MEN1)",
    "KMT2A":   "MLL AML/B-ALL driver (CellGemma venetoclax -KMT2A)",
    "NPM1":    "Pan-essential ribonucleoprotein / AML mutant locus",
    "FLT3":    "AML signaling driver (synergistic escape via MCL1)",
    "BTK":     "B-cell receptor kinase (CLL/MCL venetoclax combo partner)",
    "CDK9":    "Pan-essential P-TEFb transcriptional kinase (MCL1 suppressor)",
    "XPO1":    "Pan-essential nuclear exporter (CellGemma PROTAC +XPO1)",
    "MYC":     "Pan-cancer oncogenic master regulator",
    "GPX4":    "Ferroptosis/redox dependency (CellGemma KO +GPX4)",
    "NAMPT":   "NAD+ salvage metabolic dependency (AML LSC vulnerability)",
    "IRF4":    "Plasma cell / ABC-DLBCL lineage master transcription factor",
    "PAX5":    "B-cell lineage identity transcription factor",
    "CCND1":   "t(11;14) MM / MCL cyclin D1 driver",
    "CDC20":   "Pan-essential mitotic APC/C cofactor (CellGemma venetoclax +CDC20 control)",
}

# Cellosaurus-verified histology disambiguation for DepMap Mature B-Cell Neoplasms & Lung Neuroendocrine Tumor:
# 1. Verified Plasma Cell Myeloma lines bucketed under Open Targets "Mature B-Cell Neoplasms" (N = 17):
PLASMA_CELL_MM_IDS = {
    "ACH-000363",  # SK-MM-2
    "ACH-000576",  # KMS-27
    "ACH-000653",  # JJN-3
    "ACH-000426",  # KMS-20
    "ACH-000714",  # KMS-11
    "ACH-000817",  # RPMI 8226
    "ACH-000763",  # MM1-S
    "ACH-000838",  # AMO-1
    "ACH-000512",  # INA6
    "ACH-000183",  # L-363
    "ACH-000436",  # OCI-My7
    "ACH-000821",  # EJM
    "ACH-000024",  # OPM-2
    "ACH-000889",  # KMM-1
    "ACH-000204",  # LP-1
    "ACH-000588",  # KMS-26
    "ACH-000541",  # KMS-34
}

# 2. Non-malignant EBV-transformed B-lymphoblastoid lines misbucketed under Mature B-Cell Neoplasms (excluded):
NON_CANCER_MISBUCKET_IDS = {
    "ACH-000829",  # HuNS1 (Cellosaurus: Transformed cell line, derived from GM01500)
    "ACH-000167",  # KE-97 (Cellosaurus: Transformed cell line, misclassified)
}

# 3. Adult B-ALL line misbucketed under Mature B-Cell Neoplasms (reassigned to B-ALL):
REASSIGN_TO_BALL_IDS = {
    "ACH-001639",  # ROS-50 (Cellosaurus: Adult B acute lymphoblastic leukemia)
}

# 4. Non-SCLC lines inside Lung Neuroendocrine Tumor (excluded from strict SCLC):
NON_SCLC_LUNG_NE_IDS = {
    "ACH-000775",  # NCI-H727 (Cellosaurus: Lung carcinoid tumor)
    "ACH-000912",  # NCI-H2286 (Cellosaurus: Lung adenocarcinoma)
}

QUERY = """
query($id: String!) {
  target(ensemblId: $id) {
    approvedSymbol
    depMapEssentiality {
      tissueName
      screens {
        depmapId
        cellLineName
        diseaseFromSource
        geneEffect
      }
    }
  }
}
"""


def ot_query(sym: str, ensg: str):
    cache_p = CACHE_DIR / f"{sym}_{ensg}.json"
    if cache_p.exists():
        return json.loads(cache_p.read_text(encoding="utf-8"))
    payload = json.dumps({"query": QUERY, "variables": {"id": ensg}}).encode()
    req = urllib.request.Request(
        "https://api.platform.opentargets.org/api/v4/graphql",
        data=payload,
        headers={"Content-Type": "application/json", "User-Agent": "jmbailey-bio-bcl2/1.0"},
    )
    with urllib.request.urlopen(req, timeout=30, context=SSL_CTX) as r:
        data = json.loads(r.read().decode())["data"]["target"]["depMapEssentiality"] or []
    cache_p.write_text(json.dumps(data), encoding="utf-8")
    return data


def pearson(xs: list[float], ys: list[float]) -> float:
    n = len(xs)
    if n < 3:
        return 0.0
    mx, my = sum(xs) / n, sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = math.sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))
    return num / den if den else 0.0


def ess_stats(vals: list[float]) -> tuple[int, int, float, float]:
    n = len(vals)
    if not n:
        return 0, 0, 0.0, 0.0
    n_ess = sum(1 for v in vals if v < -0.5)
    return n, n_ess, round(100.0 * n_ess / n, 1), round(statistics.median(vals), 3)


def main():
    gene_scores: dict[str, dict[str, float]] = {}
    cell_meta: dict[str, tuple[str, str, str]] = {}

    for sym, ensg in GENES.items():
        smap: dict[str, float] = {}
        for t in ot_query(sym, ensg):
            tname = t.get("tissueName") or ""
            for sc in t.get("screens") or []:
                ge = sc.get("geneEffect")
                if ge is None:
                    continue
                cid = sc["depmapId"]
                smap[cid] = float(ge)
                if cid not in cell_meta:
                    cell_meta[cid] = (
                        sc.get("cellLineName") or "",
                        tname,
                        sc.get("diseaseFromSource") or "",
                    )
        gene_scores[sym] = smap

    bcl2 = gene_scores["BCL2"]
    all_lines = sorted(bcl2.keys())

    # Verified histology-clean cohorts (zero misclassifications)
    aml_lines = sorted(
        c for c in all_lines
        if cell_meta[c][1] == "hematopoietic tissue"
        and cell_meta[c][2] == "Acute Myeloid Leukemia"
    )
    mm_lines = sorted(c for c in all_lines if c in PLASMA_CELL_MM_IDS)
    mature_b_non_mm = sorted(
        c for c in all_lines
        if cell_meta[c][1] == "lymphoid tissue"
        and cell_meta[c][2] == "Mature B-Cell Neoplasms"
        and c not in PLASMA_CELL_MM_IDS
        and c not in NON_CANCER_MISBUCKET_IDS
        and c not in REASSIGN_TO_BALL_IDS
    )
    ball_lines = sorted(
        c for c in all_lines
        if (
            cell_meta[c][1] == "lymphoid tissue"
            and cell_meta[c][2] == "B-Cell Acute Lymphoblastic Leukemia"
        )
        or c in REASSIGN_TO_BALL_IDS
    )
    lymphoid_b_lines = sorted(set(mature_b_non_mm) | set(ball_lines))
    sclc_lines = sorted(
        c for c in all_lines
        if cell_meta[c][1] == "lung"
        and cell_meta[c][2] == "Lung Neuroendocrine Tumor"
        and c not in NON_SCLC_LUNG_NE_IDS
    )
    pan_solid_lines = sorted(
        c for c in all_lines
        if cell_meta[c][1] not in ("hematopoietic tissue", "lymphoid tissue")
        and cell_meta[c][2] != "Non-Cancerous"
    )
    heme_b_aml_mm = sorted(set(aml_lines) | set(lymphoid_b_lines) | set(mm_lines))

    # Sanity assertions
    assert len(aml_lines) == 32, f"Expected 32 AML lines, got {len(aml_lines)}"
    assert len(mm_lines) == 17, f"Expected 17 MM lines, got {len(mm_lines)}"
    assert len(mature_b_non_mm) == 36, f"Expected 36 Mature B non-MM lines, got {len(mature_b_non_mm)}"
    assert len(ball_lines) == 14, f"Expected 14 B-ALL lines (incl. ROS-50), got {len(ball_lines)}"
    assert len(lymphoid_b_lines) == 50, f"Expected 50 Lymphoid B-cell lines, got {len(lymphoid_b_lines)}"
    assert len(sclc_lines) == 24, f"Expected 24 strict SCLC lines, got {len(sclc_lines)}"
    assert not (set(mm_lines) & set(lymphoid_b_lines)), "Overlap between MM and Lymphoid B-cell!"

    print(f"Total unique DepMap lines (BCL2): {len(all_lines)}")
    print(f"  Myeloid/AML:              N = {len(aml_lines)} | BCL2<-0.5: {sum(bcl2[c] < -0.5 for c in aml_lines)} ({100*sum(bcl2[c] < -0.5 for c in aml_lines)/len(aml_lines):.1f}%)")
    print(f"  Lymphoid B-Cell (non-MM): N = {len(lymphoid_b_lines)} (Mature B={len(mature_b_non_mm)}, B-ALL={len(ball_lines)}) | BCL2<-0.5: {sum(bcl2[c] < -0.5 for c in lymphoid_b_lines)} ({100*sum(bcl2[c] < -0.5 for c in lymphoid_b_lines)/len(lymphoid_b_lines):.1f}%)")
    print(f"    -> Mature B-Cell:       N = {len(mature_b_non_mm)} | BCL2<-0.5: {sum(bcl2[c] < -0.5 for c in mature_b_non_mm)} ({100*sum(bcl2[c] < -0.5 for c in mature_b_non_mm)/len(mature_b_non_mm):.1f}%)")
    print(f"    -> B-ALL (incl ROS-50): N = {len(ball_lines)} | BCL2<-0.5: {sum(bcl2[c] < -0.5 for c in ball_lines)} ({100*sum(bcl2[c] < -0.5 for c in ball_lines)/len(ball_lines):.1f}%)")
    print(f"  Multiple Myeloma (PC):    N = {len(mm_lines)} | BCL2<-0.5: {sum(bcl2[c] < -0.5 for c in mm_lines)} ({100*sum(bcl2[c] < -0.5 for c in mm_lines)/len(mm_lines):.1f}%)")
    print(f"  True SCLC:                N = {len(sclc_lines)} | BCL2<-0.5: {sum(bcl2[c] < -0.5 for c in sclc_lines)} ({100*sum(bcl2[c] < -0.5 for c in sclc_lines)/len(sclc_lines):.1f}%)")
    print(f"  Pan-Solid (malignant):    N = {len(pan_solid_lines)} | BCL2<-0.5: {sum(bcl2[c] < -0.5 for c in pan_solid_lines)} ({100*sum(bcl2[c] < -0.5 for c in pan_solid_lines)/len(pan_solid_lines):.1f}%)")
    print(f"  Pan-Cancer Total:         N = {len(all_lines)} | BCL2<-0.5: {sum(bcl2[c] < -0.5 for c in all_lines)} ({100*sum(bcl2[c] < -0.5 for c in all_lines)/len(all_lines):.1f}%)")

    # Check AML erythroid/megakaryoblastic BCL2 vs BCL2L1 split
    bcl2l1 = gene_scores["BCL2L1"]
    mcl1 = gene_scores["MCL1"]
    aml_bcl2_dep = [c for c in aml_lines if bcl2[c] < -0.5]
    aml_bcl2_indep = [c for c in aml_lines if bcl2[c] >= -0.5]
    print(f"\nAML BCL2-dependent (N={len(aml_bcl2_dep)}) median BCL2={statistics.median(bcl2[c] for c in aml_bcl2_dep):.3f}, BCL2L1={statistics.median(bcl2l1[c] for c in aml_bcl2_dep):.3f}, MCL1={statistics.median(mcl1[c] for c in aml_bcl2_dep):.3f}")
    print(f"AML BCL2-independent (N={len(aml_bcl2_indep)}) median BCL2={statistics.median(bcl2[c] for c in aml_bcl2_indep):.3f}, BCL2L1={statistics.median(bcl2l1[c] for c in aml_bcl2_indep):.3f}, MCL1={statistics.median(mcl1[c] for c in aml_bcl2_indep):.3f}")
    eryth_mega = {"HEL", "HEL 92.1.7", "TF-1", "F-36P", "Set-2", "CHRF-288-11", "CMK-11-5", "OCI-M2", "M-07e"}
    em_lines = [c for c in aml_lines if cell_meta[c][0] in eryth_mega]
    print(f"AML Erythroid/Megakaryoblastic subset (N={len(em_lines)}): BCL2<-0.5={sum(bcl2[c]<-0.5 for c in em_lines)}, BCL2L1<-0.5={sum(bcl2l1[c]<-0.5 for c in em_lines)}, median BCL2L1={statistics.median(bcl2l1[c] for c in em_lines):.3f}")

    rows = []
    print("\nGene      | AML% (med)      | LymB% (med)     | MM% (med)       | SCLC% (med)     | Solid% (med)    | Pan% (med)      | r_AML  | r_LymB | r_MM   | r_Heme | r_Pan")
    print("-" * 165)
    for sym in GENES:
        smap = gene_scores[sym]
        n_aml, e_aml, p_aml, m_aml = ess_stats([smap[c] for c in aml_lines if c in smap])
        n_lym, e_lym, p_lym, m_lym = ess_stats([smap[c] for c in lymphoid_b_lines if c in smap])
        n_mb, e_mb, p_mb, m_mb = ess_stats([smap[c] for c in mature_b_non_mm if c in smap])
        n_ba, e_ba, p_ba, m_ba = ess_stats([smap[c] for c in ball_lines if c in smap])
        n_mm, e_mm, p_mm, m_mm = ess_stats([smap[c] for c in mm_lines if c in smap])
        n_sc, e_sc, p_sc, m_sc = ess_stats([smap[c] for c in sclc_lines if c in smap])
        n_so, e_so, p_so, m_so = ess_stats([smap[c] for c in pan_solid_lines if c in smap])
        n_pn, e_pn, p_pn, m_pn = ess_stats([smap[c] for c in all_lines if c in smap])

        def corr_sub(cids):
            sub = [c for c in cids if c in smap]
            return round(pearson([bcl2[c] for c in sub], [smap[c] for c in sub]), 3)

        r_aml = corr_sub(aml_lines)
        r_lym = corr_sub(lymphoid_b_lines)
        r_mm = corr_sub(mm_lines)
        r_sc = corr_sub(sclc_lines)
        r_heme = corr_sub(heme_b_aml_mm)
        r_pan = corr_sub(all_lines)

        print(
            f"{sym:9s} | {p_aml:5.1f}% ({m_aml:+.3f}) | {p_lym:5.1f}% ({m_lym:+.3f}) | "
            f"{p_mm:5.1f}% ({m_mm:+.3f}) | {p_sc:5.1f}% ({m_sc:+.3f}) | "
            f"{p_so:5.1f}% ({m_so:+.3f}) | {p_pn:5.1f}% ({m_pn:+.3f}) | "
            f"{r_aml:+.3f} | {r_lym:+.3f} | {r_mm:+.3f} | {r_heme:+.3f} | {r_pan:+.3f}"
        )

        rows.append({
            "gene": sym,
            "ensembl_id": GENES[sym],
            "role": GENE_ROLES[sym],
            "aml_n": n_aml,
            "aml_n_ess": e_aml,
            "aml_pct_ess": p_aml,
            "aml_median_ge": m_aml,
            "lymphoid_b_n": n_lym,
            "lymphoid_b_n_ess": e_lym,
            "lymphoid_b_pct_ess": p_lym,
            "lymphoid_b_median_ge": m_lym,
            "mature_b_n": n_mb,
            "mature_b_n_ess": e_mb,
            "mature_b_pct_ess": p_mb,
            "ball_n": n_ba,
            "ball_n_ess": e_ba,
            "ball_pct_ess": p_ba,
            "mm_n": n_mm,
            "mm_n_ess": e_mm,
            "mm_pct_ess": p_mm,
            "mm_median_ge": m_mm,
            "sclc_n": n_sc,
            "sclc_n_ess": e_sc,
            "sclc_pct_ess": p_sc,
            "sclc_median_ge": m_sc,
            "pan_solid_n": n_so,
            "pan_solid_n_ess": e_so,
            "pan_solid_pct_ess": p_so,
            "pan_solid_median_ge": m_so,
            "pan_cancer_n": n_pn,
            "pan_cancer_n_ess": e_pn,
            "pan_cancer_pct_ess": p_pn,
            "pan_cancer_median_ge": m_pn,
            "r_bcl2_aml": r_aml,
            "r_bcl2_lymphoid_b": r_lym,
            "r_bcl2_mm": r_mm,
            "r_bcl2_sclc": r_sc,
            "r_bcl2_heme99": r_heme,
            "r_bcl2_pancancer": r_pan,
        })

    out_csv = BASE_DIR / "depmap_bcl2_codependencies.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nWrote {len(rows)} rows to {out_csv.name}")


if __name__ == "__main__":
    main()
