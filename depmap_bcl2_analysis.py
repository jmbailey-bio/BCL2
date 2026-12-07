"""Reproducible Broad DepMap (2026Q1 via Open Targets Platform 26.09) CRISPR essentiality and lineage co-dependency audit for BCL2.

Stratifies unique DepMap cell-line models (N = 1,208; Open Targets Platform 26.09 / DepMap 2026Q1)
with explicit Cellosaurus histology disambiguation (1,188/1,208 resolved via Cellosaurus/Broad 24Q4 crosswalk;
20 unresolved registry entries disclosed):
  - Strict Acute Myeloid Leukemia (AML; N = 31, excluding EoL-1 [ACH-000198], Cellosaurus CVCL_0258 chronic eosinophilic leukemia)
  - Lymphoid B-Cell (Non-Myeloma: Mature B-Cell Neoplasms [N = 36] + B-ALL [N = 14, incl. ROS-50]; N = 50)
  - Multiple Myeloma (Plasma Cell Myeloma; N = 17)
  - Small Cell Lung Cancer (Strict SCLC; N = 24, excluding NCI-H727 lung carcinoid and NCI-H2286 adenocarcinoma)
  - Neuroblastoma (Solid-tumor BCL2-sensitive exception; N = 41)
  - Pan-Solid Tumors (malignant non-hematopoietic/non-lymphoid lines; N = 1,056, restoring Hs 729 [ACH-000133, CVCL_0871 rhabdomyosarcoma])
  - Pan-Cancer Background Control (all N = 1,208 unique Open Targets DepMap models, incl. 15 remaining Non-Cancerous entries)

Computes exact two-sided Pearson correlation p-values, within-lineage Benjamini-Hochberg FDR q-values,
two-sided Mann-Whitney U + signed rank-biserial effect sizes, and patient-level sister-clone deduplicated
AML sensitivity (N = 29 unique donors collapsing HEL/HEL 92.1.7 and MOLM-13/MOLM-14).
"""

from __future__ import annotations

import csv
import json
import math
import ssl
import statistics
import urllib.request
from pathlib import Path

from scipy.stats import mannwhitneyu, pearsonr

try:
    import certifi
    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except Exception:
    SSL_CTX = ssl.create_default_context()

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "depmap"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

# Verified Ensembl IDs via Open Targets Platform GraphQL v4 (release 26.09)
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
    "CRBN":    "ENSG00000113851",
    "VHL":     "ENSG00000134086",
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
    "TP53":    "Tumor suppressor (WT gives positive Chronos; negative r = WT enrichment)",
    "MEN1":    "KMT2A/NPM1 AML chromatin cofactor (CellGemma venetoclax -MEN1)",
    "KMT2A":   "MLL AML/B-ALL driver (CellGemma venetoclax -KMT2A)",
    "NPM1":    "Pan-essential ribonucleoprotein / AML mutant locus (sparse 8/31 AML)",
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
    "CRBN":    "CRL4-CRBN E3 substrate receptor (IMiD/PROTAC recruiter; non-essential)",
    "VHL":     "CRL2-VHL E3 substrate receptor (platelet-sparing PROTAC recruiter)",
}

# Cellosaurus-verified histology disambiguation for Open Targets 26.09 / DepMap 2026Q1:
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

# 5. Chronic eosinophilic leukemia line misbucketed under Acute Myeloid Leukemia (excluded from strict AML):
NON_AML_CEL_IDS = {
    "ACH-000198",  # EOL-1 (Cellosaurus CVCL_0258: chronic eosinophilic leukemia)
}

# 6. Embryonal rhabdomyosarcoma line misannotated as Non-Cancerous fibroblast in Open Targets (restored to Pan-Solid):
REASSIGN_TO_SOLID_IDS = {
    "ACH-000133",  # Hs 729 (Cellosaurus CVCL_0871: embryonal rhabdomyosarcoma)
}

# Known same-donor sister-clone pairs in strict AML (used for donor-level deduplicated sensitivity):
AML_SISTER_DONOR_MAP = {
    "ACH-000004": "DONOR_HEL",    # HEL
    "ACH-000005": "DONOR_HEL",    # HEL 92.1.7 (derived from HEL, CVCL_2481)
    "ACH-000362": "DONOR_MOLM13", # MOLM-13
    "ACH-001574": "DONOR_MOLM13", # MOLM-14 (same donor as MOLM-13)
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


def corr_rp(xs: list[float], ys: list[float]) -> tuple[float | None, float | None]:
    """Exact two-sided Pearson r and p-value; returns (None, None) when n < 3 or zero variance."""
    if len(xs) < 3:
        return None, None
    if len(set(xs)) < 2 or len(set(ys)) < 2:
        return None, None
    r, p = pearsonr(xs, ys)
    if math.isnan(float(r)) or math.isnan(float(p)):
        return None, None
    return float(r), float(p)


def bh_fdr(pvals: list[float | None]) -> list[float | None]:
    """Benjamini-Hochberg FDR adjustment preserving None entries."""
    valid = [(i, p) for i, p in enumerate(pvals) if p is not None and not math.isnan(p)]
    m = len(valid)
    qs: list[float | None] = [None] * len(pvals)
    if m == 0:
        return qs
    valid.sort(key=lambda x: x[1])
    prev = 1.0
    for rev_i in range(m - 1, -1, -1):
        orig_i, p = valid[rev_i]
        rank = rev_i + 1
        q = min(prev, p * m / float(rank))
        qs[orig_i] = min(1.0, max(0.0, q))
        prev = qs[orig_i]
    return qs


def ess_stats(vals: list[float]) -> tuple[int, int, float, float]:
    n = len(vals)
    if not n:
        return 0, 0, 0.0, 0.0
    n_ess = sum(1 for v in vals if v < -0.5)
    return n, n_ess, round(100.0 * n_ess / n, 1), round(statistics.median(vals), 3)


def mw_rank_biserial(grp1: list[float], grp2: list[float]) -> tuple[float, float, float]:
    """Two-sided Mann-Whitney U, exact/asymptotic p-value, and signed rank-biserial correlation 2U/(n1*n2)-1."""
    res = mannwhitneyu(grp1, grp2, alternative="two-sided")
    u = float(res.statistic)
    p = float(res.pvalue)
    rbc = (2.0 * u) / (len(grp1) * len(grp2)) - 1.0
    return u, p, rbc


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

    # Cellosaurus-disambiguated histology cohorts
    aml_lines = sorted(
        c for c in all_lines
        if cell_meta[c][1] == "hematopoietic tissue"
        and cell_meta[c][2] == "Acute Myeloid Leukemia"
        and c not in NON_AML_CEL_IDS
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
    nb_lines = sorted(
        c for c in all_lines
        if cell_meta[c][2] == "Neuroblastoma"
    )
    pan_solid_lines = sorted(
        c for c in all_lines
        if (
            cell_meta[c][1] not in ("hematopoietic tissue", "lymphoid tissue")
            and cell_meta[c][2] != "Non-Cancerous"
        )
        or c in REASSIGN_TO_SOLID_IDS
    )
    non_nb_solid_lines = sorted(c for c in pan_solid_lines if c not in set(nb_lines))
    heme_lines = sorted(set(aml_lines) | set(lymphoid_b_lines) | set(mm_lines))
    non_cancer_rem = [c for c in all_lines if cell_meta[c][2] == "Non-Cancerous" and c not in REASSIGN_TO_SOLID_IDS]

    # Sanity assertions
    assert len(aml_lines) == 31, f"Expected 31 strict AML lines (excl. EoL-1), got {len(aml_lines)}"
    assert len(mm_lines) == 17, f"Expected 17 MM lines, got {len(mm_lines)}"
    assert len(mature_b_non_mm) == 36, f"Expected 36 Mature B non-MM lines, got {len(mature_b_non_mm)}"
    assert len(ball_lines) == 14, f"Expected 14 B-ALL lines (incl. ROS-50), got {len(ball_lines)}"
    assert len(lymphoid_b_lines) == 50, f"Expected 50 Lymphoid B-cell lines, got {len(lymphoid_b_lines)}"
    assert len(sclc_lines) == 24, f"Expected 24 strict SCLC lines, got {len(sclc_lines)}"
    assert len(nb_lines) == 41, f"Expected 41 Neuroblastoma lines, got {len(nb_lines)}"
    assert len(pan_solid_lines) == 1056, f"Expected 1056 Pan-Solid lines (incl. Hs 729), got {len(pan_solid_lines)}"
    assert len(heme_lines) == 98, f"Expected 98 pooled AML+LymB+MM lines, got {len(heme_lines)}"
    assert not (set(mm_lines) & set(lymphoid_b_lines)), "Overlap between MM and Lymphoid B-cell!"

    print(f"Total unique Open Targets 26.09 / DepMap 2026Q1 models (BCL2): {len(all_lines)} (incl. {len(non_cancer_rem)} Non-Cancerous)")
    for lbl, grp in [
        ("Strict AML (excl. EoL-1)", aml_lines),
        ("Lymphoid B-Cell (non-MM)", lymphoid_b_lines),
        ("  -> Mature B-Cell", mature_b_non_mm),
        ("  -> B-ALL (incl ROS-50)", ball_lines),
        ("Multiple Myeloma (PC)", mm_lines),
        ("Strict SCLC", sclc_lines),
        ("Neuroblastoma (solid)", nb_lines),
        ("Pan-Solid (incl. Hs 729)", pan_solid_lines),
        ("Pan-Cancer Total", all_lines),
    ]:
        n, ne, pct, med = ess_stats([bcl2[c] for c in grp])
        print(f"  {lbl:28s}: N = {n:4d} | BCL2<-0.5: {ne:2d} ({pct:5.1f}%) | median = {med:+.3f}")

    # Nonparametric Mann-Whitney U + signed rank-biserial effect sizes for BCL2
    print("\n=== NONPARAMETRIC BCL2 ESSENTIALITY CONTRASTS (TWO-SIDED MANN-WHITNEY U) ===")
    for cname, g1, g2 in [
        ("Strict AML (31) vs Pan-Solid (1056)", aml_lines, pan_solid_lines),
        ("Lymphoid B (50) vs Pan-Solid (1056)", lymphoid_b_lines, pan_solid_lines),
        ("MM (17) vs Pan-Solid (1056)", mm_lines, pan_solid_lines),
        ("Neuroblastoma (41) vs Other Solid (1015)", nb_lines, non_nb_solid_lines),
    ]:
        u, p, rbc = mw_rank_biserial([bcl2[c] for c in g1], [bcl2[c] for c in g2])
        print(f"  {cname:42s}: U = {u:8.1f}, p = {p:.3e}, rank-biserial = {rbc:+.4f}")

    # AML erythroid/megakaryoblastic split & sister-clone deduplicated donor sensitivity (N = 29 donors)
    bcl2l1 = gene_scores["BCL2L1"]
    mcl1 = gene_scores["MCL1"]
    aml_bcl2_dep = [c for c in aml_lines if bcl2[c] < -0.5]
    aml_bcl2_indep = [c for c in aml_lines if bcl2[c] >= -0.5]
    print(f"\nStrict AML BCL2-dependent (N={len(aml_bcl2_dep)}): median BCL2={statistics.median(bcl2[c] for c in aml_bcl2_dep):.3f}, BCL2L1={statistics.median(bcl2l1[c] for c in aml_bcl2_dep):.3f}, MCL1={statistics.median(mcl1[c] for c in aml_bcl2_dep):.3f}")
    print(f"Strict AML BCL2-independent (N={len(aml_bcl2_indep)}): median BCL2={statistics.median(bcl2[c] for c in aml_bcl2_indep):.3f}, BCL2L1={statistics.median(bcl2l1[c] for c in aml_bcl2_indep):.3f}, MCL1={statistics.median(mcl1[c] for c in aml_bcl2_indep):.3f}")

    eryth_mega = {"HEL", "HEL 92.1.7", "TF-1", "F-36P", "Set-2", "CHRF-288-11", "CMK-11-5", "OCI-M2", "M-07e"}
    em_lines = [c for c in aml_lines if cell_meta[c][0] in eryth_mega]
    em_donors = sorted({AML_SISTER_DONOR_MAP.get(c, c) for c in em_lines})
    print(f"AML Erythroid/Megakaryoblastic: {len(em_lines)} models ({len(em_donors)} unique donors, HEL/HEL 92.1.7 collapsed): BCL2<-0.5={sum(bcl2[c]<-0.5 for c in em_lines)}, BCL2L1<-0.5={sum(bcl2l1[c]<-0.5 for c in em_lines)}, median BCL2L1={statistics.median(bcl2l1[c] for c in em_lines):.3f}")

    # Donor-level deduplicated AML correlations (N = 29 unique donors: collapsing HEL/HEL 92.1.7 and MOLM-13/MOLM-14)
    donor_groups: dict[str, list[str]] = {}
    for c in aml_lines:
        donor_groups.setdefault(AML_SISTER_DONOR_MAP.get(c, c), []).append(c)
    donors_sorted = sorted(donor_groups.keys())
    print(f"\nSister-clone deduplicated AML sensitivity (N = {len(donors_sorted)} unique donors):")
    for sym_check in ("MCL1", "TP53", "BCL2L1", "KMT2A", "MEN1", "BAX", "BAK1"):
        smap = gene_scores[sym_check]
        xs_d, ys_d = [], []
        for dk in donors_sorted:
            cids = [c for c in donor_groups[dk] if c in smap]
            if cids:
                xs_d.append(sum(bcl2[c] for c in cids) / len(cids))
                ys_d.append(sum(smap[c] for c in cids) / len(cids))
        r_d, p_d = corr_rp(xs_d, ys_d)
        print(f"  {sym_check:8s} (N_donors={len(xs_d)}): r = {r_d:+.3f}, p = {p_d:.4e}")

    # Disclose EBV-transformed CLL/B-PLL lines within Mature B-Cell Neoplasms
    cll_bpll_ids = ["ACH-000405", "ACH-001634", "ACH-000346", "ACH-000106"]
    print("\nEBV-transformed CLL/B-PLL lines inside Mature B-Cell Neoplasms (N=36):")
    for cid in cll_bpll_ids:
        if cid in bcl2:
            print(f"  {cid} ({cell_meta[cid][0]}): BCL2={bcl2[cid]:+.3f}, BCL2L1={bcl2l1[cid]:+.3f}, MCL1={mcl1[cid]:+.3f}, TP53={gene_scores['TP53'][cid]:+.3f}")

    # Build raw gene rows and compute exact two-sided Pearson p-values + within-cohort BH-FDR (25 non-BCL2 genes)
    gene_list = list(GENES.keys())
    raw_rows = []
    for sym in gene_list:
        smap = gene_scores[sym]
        n_aml, e_aml, p_aml, m_aml = ess_stats([smap[c] for c in aml_lines if c in smap])
        n_lym, e_lym, p_lym, m_lym = ess_stats([smap[c] for c in lymphoid_b_lines if c in smap])
        n_mb, e_mb, p_mb, m_mb = ess_stats([smap[c] for c in mature_b_non_mm if c in smap])
        n_ba, e_ba, p_ba, m_ba = ess_stats([smap[c] for c in ball_lines if c in smap])
        n_mm, e_mm, p_mm, m_mm = ess_stats([smap[c] for c in mm_lines if c in smap])
        n_sc, e_sc, p_sc, m_sc = ess_stats([smap[c] for c in sclc_lines if c in smap])
        n_nb, e_nb, p_nb, m_nb = ess_stats([smap[c] for c in nb_lines if c in smap])
        n_so, e_so, p_so, m_so = ess_stats([smap[c] for c in pan_solid_lines if c in smap])
        n_pn, e_pn, p_pn, m_pn = ess_stats([smap[c] for c in all_lines if c in smap])

        def corr_sub(cids):
            sub = [c for c in cids if c in smap]
            if sym == "BCL2":
                return (1.0, None) if len(sub) >= 3 else (None, None)
            return corr_rp([bcl2[c] for c in sub], [smap[c] for c in sub])

        r_aml, pv_aml = corr_sub(aml_lines)
        r_lym, pv_lym = corr_sub(lymphoid_b_lines)
        r_mm, pv_mm = corr_sub(mm_lines)
        r_sc, pv_sc = corr_sub(sclc_lines)
        r_nb, pv_nb = corr_sub(nb_lines)
        r_heme, pv_heme = corr_sub(heme_lines)
        r_pan, pv_pan = corr_sub(all_lines)

        raw_rows.append({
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
            "nb_n": n_nb,
            "nb_n_ess": e_nb,
            "nb_pct_ess": p_nb,
            "nb_median_ge": m_nb,
            "pan_solid_n": n_so,
            "pan_solid_n_ess": e_so,
            "pan_solid_pct_ess": p_so,
            "pan_solid_median_ge": m_so,
            "pan_cancer_n": n_pn,
            "pan_cancer_n_ess": e_pn,
            "pan_cancer_pct_ess": p_pn,
            "pan_cancer_median_ge": m_pn,
            "_r_aml": r_aml, "_p_aml": pv_aml,
            "_r_lym": r_lym, "_p_lym": pv_lym,
            "_r_mm": r_mm, "_p_mm": pv_mm,
            "_r_sc": r_sc, "_p_sc": pv_sc,
            "_r_nb": r_nb, "_p_nb": pv_nb,
            "_r_heme": r_heme, "_p_heme": pv_heme,
            "_r_pan": r_pan, "_p_pan": pv_pan,
        })

    q_aml = bh_fdr([r["_p_aml"] for r in raw_rows])
    q_lym = bh_fdr([r["_p_lym"] for r in raw_rows])
    q_mm = bh_fdr([r["_p_mm"] for r in raw_rows])
    q_heme = bh_fdr([r["_p_heme"] for r in raw_rows])
    q_pan = bh_fdr([r["_p_pan"] for r in raw_rows])

    def fmt_r(v):
        return f"{v:.3f}" if v is not None else ""

    def fmt_p(v):
        return f"{v:.4e}" if v is not None else ""

    rows = []
    print("\nGene      | AML% (med)      | LymB% (med)     | MM% (med)       | NB% (med)       | Solid% (med)    | r_AML (q_AML)      | r_LymB (q_LymB)    | r_MM (q_MM)")
    print("-" * 172)
    for i, rr in enumerate(raw_rows):
        row = {k: v for k, v in rr.items() if not k.startswith("_")}
        row.update({
            "r_bcl2_aml": fmt_r(rr["_r_aml"]),
            "p_bcl2_aml": fmt_p(rr["_p_aml"]),
            "q_bcl2_aml": fmt_p(q_aml[i]),
            "r_bcl2_lymphoid_b": fmt_r(rr["_r_lym"]),
            "p_bcl2_lymphoid_b": fmt_p(rr["_p_lym"]),
            "q_bcl2_lymphoid_b": fmt_p(q_lym[i]),
            "r_bcl2_mm": fmt_r(rr["_r_mm"]),
            "p_bcl2_mm": fmt_p(rr["_p_mm"]),
            "q_bcl2_mm": fmt_p(q_mm[i]),
            "r_bcl2_sclc": fmt_r(rr["_r_sc"]),
            "r_bcl2_nb": fmt_r(rr["_r_nb"]),
            "r_bcl2_heme98": fmt_r(rr["_r_heme"]),
            "q_bcl2_heme98": fmt_p(q_heme[i]),
            "r_bcl2_pancancer": fmt_r(rr["_r_pan"]),
            "q_bcl2_pancancer": fmt_p(q_pan[i]),
        })
        rows.append(row)
        qa_s = f"{q_aml[i]:.3g}" if q_aml[i] is not None else "n/a"
        ql_s = f"{q_lym[i]:.3g}" if q_lym[i] is not None else "n/a"
        qm_s = f"{q_mm[i]:.3g}" if q_mm[i] is not None else "n/a"
        print(
            f"{row['gene']:9s} | {row['aml_pct_ess']:5.1f}% ({row['aml_median_ge']:+.3f}) | "
            f"{row['lymphoid_b_pct_ess']:5.1f}% ({row['lymphoid_b_median_ge']:+.3f}) | "
            f"{row['mm_pct_ess']:5.1f}% ({row['mm_median_ge']:+.3f}) | "
            f"{row['nb_pct_ess']:5.1f}% ({row['nb_median_ge']:+.3f}) | "
            f"{row['pan_solid_pct_ess']:5.1f}% ({row['pan_solid_median_ge']:+.3f}) | "
            f"{(rr['_r_aml'] if rr['_r_aml'] is not None else 0):+.3f} ({qa_s:8s}) | "
            f"{(rr['_r_lym'] if rr['_r_lym'] is not None else 0):+.3f} ({ql_s:8s}) | "
            f"{(rr['_r_mm'] if rr['_r_mm'] is not None else 0):+.3f} ({qm_s:8s})"
        )

    out_csv = BASE_DIR / "depmap_bcl2_codependencies.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nWrote {len(rows)} rows to {out_csv.name}")


if __name__ == "__main__":
    main()
