"""Multi-cohort human BCL2 / venetoclax bulk RNA-seq empirical audit of all 5 archived CellGemma perturbation runs.

Audits 11 independent human hematologic contrasts across 8 published NCBI GEO bulk RNA-seq cohorts (N = 86 profiles):
  Acute 24-Hour Pharmacologic AML Contrasts (3 contrasts across 2 series, N = 18 profiles):
    1. GSE284469 (PMID 42918771): MOLM-13 AML TP53-WT, acute Venetoclax (3 nM) + Azacitidine (50 nM) 24 h vs DMSO (n=3 vs 3)
    2. GSE284469 (PMID 42918771): MOLM-13 AML TP53-KO, acute Venetoclax (3 nM) + Azacitidine (50 nM) 24 h vs DMSO (n=3 vs 3)
    3. GSE270318: OCI-AML3 AML, acute Venetoclax (ABT-199) monotherapy 24 h vs DMSO (n=3 vs 3)
  Multi-Day CAR-T Manufacturing Exposure (1 contrast, N = 12 profiles across 3 donors x CD4+/CD8+):
    4. GSE288296 (PMID 42036409): Primary human CD4+/CD8+ CAR-T lymphocytes dosed with 800 nM Venetoclax on days 2, 5-10
       (days 2-13 manufacturing) vs DMSO (n=6 paired subset differences; donor-level paired sensitivity n=3 donors, df=2)
  Acquired Clinical & Experimental Venetoclax Resistance (7 contrasts across 5 series, N = 56 profiles):
    5. GSE349945: MV4-11 AML (FLT3-ITD, t(4;11)), acquired Venetoclax-resistant ABT199/R3 vs parental (n=2 vs 2 registered GSMs)
    6. GSE192685 (PMID 35418613): Primary human CLL paired patients (CLL1-CLL7), >1 yr on Venetoclax (SC2) vs pre-treatment (SC1) (n=7 pairs; supplier pre-normalized matrix)
    7. GSE269245 (PMID 38861273): KMS27 t(11;14) Multiple Myeloma, acquired Venetoclax-resistant clones (3 clones x 2 = n=6) vs WT parental (n=2)
    8. GSE269245 (PMID 38861273): KMS12PE t(11;14) Multiple Myeloma, acquired Venetoclax-resistant clones (3 clones x 2 = n=6) vs WT parental (n=2)
    9. GSE252306 (PMID 38893249): SU-DHL-6 DLBCL, acquired Venetoclax-resistant (n=3) vs parental sensitive (n=3)
   10. GSE252306 (PMID 38893249): SU-DHL-16 DLBCL, acquired Venetoclax-resistant (n=3) vs parental sensitive (n=3)
   11. GSE245284 (PMID 38961053): RS4;11 B-ALL, acquired Venetoclax-resistant (n=5) vs DMSO-control sensitive (n=5)

Full-transcriptome Ensembl library sizes are computed over ALL raw Ensembl gene counts BEFORE symbol mapping or panel filtering.
Computes per-contrast BH-FDR (q_contrast), global multi-contrast BH-FDR (q_global), GSE288296 donor-level paired sensitivity
(donor_p_val, donor_q_contrast), and GSE269245 clone-averaged sensitivity diagnostics.
"""

from __future__ import annotations

import csv
import gzip
import io
import json
import math
import ssl
import tarfile
import urllib.request
from pathlib import Path

import numpy as np
from scipy.stats import ttest_1samp, ttest_ind, ttest_rel

try:
    import certifi
    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except Exception:
    SSL_CTX = ssl.create_default_context()

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "geo"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

URLS = {
    "GSE284469": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE284nnn/GSE284469/suppl/GSE284469_raw_counts_matrix.txt.gz",
    "GSE270318": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE270nnn/GSE270318/suppl/GSE270318_Raw_read_counts.txt.gz",
    "GSE288296": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE288nnn/GSE288296/suppl/GSE288296_salmon.merged.gene_counts.tsv.gz",
    "GSE349945": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE349nnn/GSE349945/suppl/GSE349945_transcripts.readcount.annot.txt.gz",
    "GSE192685": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE192nnn/GSE192685/suppl/GSE192685_CLL1-7SC1_SC2_MEC1_MEC1ROR1_normalizedExp.txt.gz",
    "GSE269245_KMS27": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE269nnn/GSE269245/suppl/GSE269245_KMS27_venetoclax_raw_counts_Deseq2.csv.gz",
    "GSE269245_KMS12": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE269nnn/GSE269245/suppl/GSE269245_KMS12PE_venetoclax_raw_counts_Deseq2.csv.gz",
    "GSE252306": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE252nnn/GSE252306/suppl/GSE252306_RAW.tar",
    "GSE245284": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE245nnn/GSE245284/suppl/GSE245284_RAW.tar",
}

# 68-gene BCL2 apoptosis/OXPHOS/resistance & CellGemma empirical audit panel
AUDIT_GENE_MODULES: dict[str, str] = {
    # Canonical BCL2 family & apoptosis/resistance
    "BCL2":     "BCL2_Axis",
    "MCL1":     "BCL2_Axis",
    "BCL2L1":   "BCL2_Axis",
    "BCL2A1":   "BCL2_Axis",
    "BAX":      "BCL2_Axis",
    "BAK1":     "BCL2_Axis",
    "PMAIP1":   "BCL2_Axis",
    "BBC3":     "BCL2_Axis",
    "BCL2L11":  "BCL2_Axis",
    "BMF":      "BCL2_Axis",
    # CellGemma venetoclax mitotic/G2-M & UP predictions
    "CDC20":    "Ven_Mitotic_UP",
    "TACC3":    "Ven_Mitotic_UP",
    "KIFC1":    "Ven_Mitotic_UP",
    "CLSPN":    "Ven_Mitotic_UP",
    "FBXO5":    "Ven_Mitotic_UP",
    "HSPA8":    "Ven_Stress_UP",
    "TP53AIP1": "Ven_Stress_UP",
    "MDM4":     "Ven_Stress_UP",
    "VEGFA":    "Ven_Stress_UP",
    # CellGemma venetoclax DOWN predictions
    "KMT2A":    "Ven_Pred_DOWN",
    "MEN1":     "Ven_Pred_DOWN",
    "SMAD2":    "Ven_Pred_DOWN",
    "TP53INP2": "Ven_Pred_DOWN",
    "JAK3":     "Ven_Pred_DOWN",
    # CellGemma sonrotoclax negative-only summary list
    "ANXA6":    "Sonro_Pred_DOWN",
    "BHLHE40":  "Sonro_Pred_DOWN",
    "BRD4":     "Sonro_Pred_DOWN",
    "NSD2":     "Sonro_Pred_DOWN",
    "MTOR":     "Sonro_Pred_DOWN",
    "CD47":     "Sonro_Pred_DOWN",
    "AVEN":     "Sonro_Pred_DOWN",
    # CellGemma navitoclax predictions
    "FTH1":     "Navi_Pred",
    "ALDOA":    "Navi_Pred",
    "ANAPC11":  "Navi_Pred",
    "TP53I3":   "Navi_Pred",
    "CENPM":    "Navi_Pred",
    "IRF8":     "Navi_Pred",
    # CellGemma BCL2 CRISPR KO nuclear OXPHOS + redox predictions
    "COX4I1":   "KO_OXPHOS_UP",
    "COX5A":    "KO_OXPHOS_UP",
    "COX6C":    "KO_OXPHOS_UP",
    "COX7C":    "KO_OXPHOS_UP",
    "UQCRB":    "KO_OXPHOS_UP",
    "UQCRH":    "KO_OXPHOS_UP",
    "NDUFA4":   "KO_OXPHOS_UP",
    "NDUFB8":   "KO_OXPHOS_UP",
    "ATP5F1E":  "KO_OXPHOS_UP",
    "GPX4":     "KO_OXPHOS_UP",
    "GDF15":    "KO_OXPHOS_UP",
    "FOS":      "KO_PROTAC_DOWN",
    # CellGemma mtDNA + PROTAC predictions
    "MT-ND4":   "mtDNA_DOWN",
    "MT-CO1":   "mtDNA_DOWN",
    "MT-CO2":   "mtDNA_DOWN",
    "MT-CYB":   "mtDNA_DOWN",
    "MT-ND5":   "mtDNA_DOWN",
    "PLK1":     "PROTAC_Pred",
    "XPO1":     "PROTAC_Pred",
    "RRM1":     "PROTAC_Pred",
    "MCM7":     "PROTAC_Pred",
    "BNIP3":    "PROTAC_Pred",
    "MFN2":     "PROTAC_Pred",
    "CDKN2A":   "PROTAC_Pred",
    "RELA":     "PROTAC_Pred",
    # Canonical proliferation / arrest / lineage resistance controls
    "MKI67":    "Prolif_Arrest",
    "TOP2A":    "Prolif_Arrest",
    "CDKN1A":   "Prolif_Arrest",
    "MYC":      "Prolif_Arrest",
    "CD14":     "Resistance_Ctrl",
    "ROR1":     "Resistance_Ctrl",
}


def load_cellgemma_audit_genes() -> dict[str, tuple[str, str, str, str, str, str]]:
    """Load the 5 tracked CellGemma perturbation runs from cellgemma_bcl2_predictions.json."""
    cg_path = BASE_DIR / "cellgemma_bcl2_predictions.json"
    if not cg_path.exists():
        raise FileNotFoundError(f"Missing tracked CellGemma predictions file: {cg_path}")
    payload = json.loads(cg_path.read_text(encoding="utf-8"))
    runs = payload["cellgemma_runs"]
    run_keys = ["venetoclax", "sonrotoclax", "navitoclax", "BCL2_CRISPR_KO", "BCL2_PROTAC_degrader"]

    def match_dir(gene: str, run_obj: dict) -> str:
        ups = {g.upper() for g in run_obj.get("key_up", [])}
        downs = {g.upper() for g in run_obj.get("key_down", [])}
        gu = gene.upper()
        if gu in ups:
            return "UP"
        if gu in downs:
            return "DOWN"
        return "NA"

    audit: dict[str, tuple[str, str, str, str, str, str]] = {}
    for gene, module in AUDIT_GENE_MODULES.items():
        dirs = tuple(match_dir(gene, runs[k]) for k in run_keys)
        audit[gene] = (module, dirs[0], dirs[1], dirs[2], dirs[3], dirs[4])
    return audit


AUDIT_GENES: dict[str, tuple[str, str, str, str, str, str]] = load_cellgemma_audit_genes()

ALIASES = {
    "ATP5E": "ATP5F1E",
    "NOXA": "PMAIP1",
    "PUMA": "BBC3",
    "BIM": "BCL2L11",
    "WHSC1": "NSD2",
    "MLL": "KMT2A",
    "ND4": "MT-ND4",
    "COX1": "MT-CO1",
    "COX2": "MT-CO2",
    "CYTB": "MT-CYB",
    "ND5": "MT-ND5",
}


def download_cached(key: str, url: str) -> Path:
    ext = ".tar" if url.endswith(".tar") else ".gz"
    p = CACHE_DIR / f"{key}{ext}"
    if not p.exists():
        req = urllib.request.Request(url, headers={"User-Agent": "jmbailey-bio-bcl2/1.0"})
        with urllib.request.urlopen(req, timeout=90, context=SSL_CTX) as r:
            p.write_bytes(r.read())
    return p


def norm_symbol(sym: str) -> str:
    s = sym.strip().strip('"').upper()
    return ALIASES.get(s, s)


def counts_to_log2cpm(
    mat: dict[str, np.ndarray],
    lib_sizes: np.ndarray | None = None,
) -> dict[str, np.ndarray]:
    """Convert raw count dict to log2(CPM + 1) using full-library denominator (explicitly passed when pre-filtered)."""
    genes = list(mat.keys())
    arr = np.vstack([mat[g] for g in genes]).astype(float)
    denom = arr.sum(axis=0) if lib_sizes is None else np.asarray(lib_sizes, dtype=float)
    denom = np.where(denom <= 0, 1.0, denom)
    cpm = (arr / denom[None, :]) * 1e6
    log_cpm = np.log2(cpm + 1.0)
    return {g: log_cpm[i] for i, g in enumerate(genes)}


def bh_fdr(pvals: list[float]) -> list[float]:
    n = len(pvals)
    if n == 0:
        return []
    indexed = sorted(enumerate(pvals), key=lambda x: (1.0 if math.isnan(x[1]) else x[1]))
    qs = [1.0] * n
    prev = 1.0
    for rank_rev in range(n - 1, -1, -1):
        orig_i, p = indexed[rank_rev]
        if math.isnan(p):
            qs[orig_i] = 1.0
        else:
            rank = rank_rev + 1
            q = min(prev, p * n / rank)
            qs[orig_i] = min(1.0, max(0.0, q))
            prev = qs[orig_i]
    return qs


def load_gse284469() -> tuple[dict[str, np.ndarray], list[str], dict[str, str]]:
    p = download_cached("GSE284469", URLS["GSE284469"])
    raw: dict[str, np.ndarray] = {}
    ensg_to_sym: dict[str, str] = {}
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
        header = f.readline().strip().split("\t")
        samples = header[2:]
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2 + len(samples):
                continue
            sym = norm_symbol(parts[0])
            ensg = parts[1].split(".")[0].strip()
            if ensg.startswith("ENSG"):
                ensg_to_sym[ensg] = sym
            vals = np.array([float(x) for x in parts[2:2 + len(samples)]], dtype=float)
            raw[sym] = raw[sym] + vals if sym in raw else vals
    return counts_to_log2cpm(raw), samples, ensg_to_sym


def load_gse270318() -> tuple[dict[str, np.ndarray], list[str]]:
    p = download_cached("GSE270318", URLS["GSE270318"])
    raw: dict[str, np.ndarray] = {}
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
        header = f.readline().strip().split("\t")
        samples = header[1:]
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 1 + len(samples):
                continue
            sym = norm_symbol(parts[0])
            vals = np.array([float(x) for x in parts[1:1 + len(samples)]], dtype=float)
            raw[sym] = raw[sym] + vals if sym in raw else vals
    return counts_to_log2cpm(raw), samples


def load_gse288296() -> tuple[dict[str, np.ndarray], list[str]]:
    p = download_cached("GSE288296", URLS["GSE288296"])
    raw: dict[str, np.ndarray] = {}
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
        header = f.readline().strip().split("\t")
        samples = header[2:]
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2 + len(samples):
                continue
            sym = norm_symbol(parts[1])
            vals = np.array([float(x) for x in parts[2:2 + len(samples)]], dtype=float)
            raw[sym] = raw[sym] + vals if sym in raw else vals
    # Internal biological sanity check: S01-S06 must be CD4+, S07-S12 must be CD8+
    assert raw["CD4"][:6].mean() > 10 * raw["CD4"][6:].mean(), "GSE288296 CD4 column check failed"
    assert raw["CD8A"][6:].mean() > 5 * raw["CD8A"][:6].mean(), "GSE288296 CD8A column check failed"
    return counts_to_log2cpm(raw), samples


def load_gse349945() -> tuple[dict[str, np.ndarray], list[str]]:
    p = download_cached("GSE349945", URLS["GSE349945"])
    raw: dict[str, np.ndarray] = {}
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
        header = f.readline().strip().split("\t")
        # Strictly restrict to the 4 registered GEO GSM columns: MV411_1, MV411_2, VenR3_1, VenR3_2
        keep = ["MV411_1", "MV411_2", "VenR3_1", "VenR3_2"]
        kidx = [header.index(c) for c in keep]
        g_col = header.index("gene_name")
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= g_col:
                continue
            sym = norm_symbol(parts[g_col])
            if not sym:
                continue
            vals = np.array([float(parts[i]) for i in kidx], dtype=float)
            raw[sym] = raw[sym] + vals if sym in raw else vals
    return counts_to_log2cpm(raw), keep


def load_gse192685() -> tuple[dict[str, np.ndarray], list[str]]:
    p = download_cached("GSE192685", URLS["GSE192685"])
    raw: dict[str, np.ndarray] = {}
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
        text = f.read().replace("\r\n", "\n").replace("\r", "\n")
    reader = csv.reader(io.StringIO(text), delimiter="\t")
    header = next(reader)
    samples = [h.strip() for h in header[4:]]
    for row in reader:
        if len(row) < 4 + len(samples):
            continue
        sym = norm_symbol(row[0])
        try:
            vals = np.array([float(x) for x in row[4:4 + len(samples)]], dtype=float)
        except ValueError:
            continue
        if sym not in raw or vals.mean() > raw[sym].mean():
            raw[sym] = vals
    return raw, samples


def load_gse269245(subkey: str) -> tuple[dict[str, np.ndarray], list[str]]:
    p = download_cached(subkey, URLS[subkey])
    raw: dict[str, np.ndarray] = {}
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
        reader = csv.reader(f)
        header = next(reader)
        samples = [h.strip().strip('"') for h in header[1:]]
        for row in reader:
            if len(row) < 1 + len(samples):
                continue
            sym = norm_symbol(row[0])
            try:
                vals = np.array([float(x) for x in row[1:1 + len(samples)]], dtype=float)
            except ValueError:
                continue
            raw[sym] = raw[sym] + vals if sym in raw else vals
    return counts_to_log2cpm(raw), samples


def load_tar_ensg_counts(key: str, ensg_to_sym: dict[str, str], has_header: bool) -> tuple[dict[str, np.ndarray], list[str]]:
    """Load Ensembl raw counts from GEO tar archive, computing total library size on ALL Ensembl counts BEFORE symbol mapping."""
    p = download_cached(key, URLS[key])
    per_sample: dict[str, dict[str, float]] = {}
    total_lib_by_sample: dict[str, float] = {}
    sample_names: list[str] = []
    with tarfile.open(p, "r:") as tf:
        for m in sorted(tf.getmembers(), key=lambda x: x.name):
            if not m.isfile():
                continue
            sname = m.name.split("_")[0]
            sample_names.append(sname)
            raw_bytes = tf.extractfile(m).read()
            if m.name.endswith(".gz"):
                raw_bytes = gzip.decompress(raw_bytes)
            d: dict[str, float] = {}
            tot_ensg_counts = 0.0
            lines = raw_bytes.decode("utf-8", errors="replace").splitlines()
            start = 1 if has_header else 0
            for ln in lines[start:]:
                parts = ln.split("\t")
                if len(parts) < 2:
                    continue
                ensg = parts[0].split(".")[0].strip()
                if not ensg.startswith("ENSG"):
                    continue
                try:
                    val = float(parts[1])
                except ValueError:
                    continue
                # Accumulate EVERY valid Ensembl gene count into the sample library denominator BEFORE symbol filtering!
                tot_ensg_counts += val
                sym = ensg_to_sym.get(ensg)
                if not sym:
                    continue
                d[sym] = d.get(sym, 0.0) + val
            per_sample[sname] = d
            total_lib_by_sample[sname] = tot_ensg_counts
    all_syms = sorted({g for d in per_sample.values() for g in d})
    mat = {g: np.array([per_sample[s].get(g, 0.0) for s in sample_names], dtype=float) for g in all_syms}
    full_libs = np.array([total_lib_by_sample[s] for s in sample_names], dtype=float)
    mapped_fracs = [sum(per_sample[s].values()) / max(1.0, total_lib_by_sample[s]) for s in sample_names]
    print(f"  [{key}] Full-Ensembl CPM denominator active ({len(sample_names)} samples; mapped symbol fraction range {min(mapped_fracs)*100:.2f}%-{max(mapped_fracs)*100:.2f}%)")
    return counts_to_log2cpm(mat, lib_sizes=full_libs), sample_names


def run_contrast(
    contrast_id: str,
    gse: str,
    pmid: str,
    disease: str,
    modality: str,
    expr_map: dict[str, np.ndarray],
    samples: list[str],
    treat_cols: list[str],
    ctrl_cols: list[str],
    paired: bool = False,
    donor_pair_groups: list[tuple[int, int]] | None = None,
) -> list[dict]:
    col_idx = {s: i for i, s in enumerate(samples)}
    t_idx = [col_idx[c] for c in treat_cols]
    c_idx = [col_idx[c] for c in ctrl_cols]

    rows = []
    pvals = []
    donor_pvals = []
    for gene, (module, cg_ven, cg_sonro, cg_navi, cg_ko, cg_protac) in AUDIT_GENES.items():
        if gene not in expr_map:
            rows.append({
                "contrast_id": contrast_id, "gse": gse, "pmid": pmid, "disease": disease,
                "modality": modality, "gene": gene, "module": module,
                "cg_ven": cg_ven, "cg_sonro": cg_sonro, "cg_navi": cg_navi, "cg_ko": cg_ko, "cg_protac": cg_protac,
                "n_treat": len(t_idx), "n_ctrl": len(c_idx),
                "mean_ctrl": "", "mean_treat": "", "log2fc": "",
                "p_val": "", "q_contrast": "", "q_global": "",
                "donor_p_val": "", "donor_q_contrast": "",
                "present": False,
            })
            continue
        vec = expr_map[gene]
        tv, cv = vec[t_idx], vec[c_idx]
        m_c, m_t = float(np.mean(cv)), float(np.mean(tv))
        lfc = m_t - m_c
        _, pval = ttest_rel(tv, cv) if paired else ttest_ind(tv, cv, equal_var=False)
        pval = 1.0 if (pval is None or math.isnan(float(pval))) else float(pval)
        pvals.append(pval)

        dpval = None
        if donor_pair_groups is not None:
            diffs = tv - cv
            donor_diffs = np.array([0.5 * (diffs[i1] + diffs[i2]) for i1, i2 in donor_pair_groups], dtype=float)
            _, dp_raw = ttest_1samp(donor_diffs, 0.0)
            dpval = 1.0 if (dp_raw is None or math.isnan(float(dp_raw))) else float(dp_raw)
            donor_pvals.append(dpval)

        rows.append({
            "contrast_id": contrast_id, "gse": gse, "pmid": pmid, "disease": disease,
            "modality": modality, "gene": gene, "module": module,
            "cg_ven": cg_ven, "cg_sonro": cg_sonro, "cg_navi": cg_navi, "cg_ko": cg_ko, "cg_protac": cg_protac,
            "n_treat": len(t_idx), "n_ctrl": len(c_idx),
            "mean_ctrl": round(m_c, 4), "mean_treat": round(m_t, 4), "log2fc": round(lfc, 4),
            "p_val": pval, "q_contrast": 1.0, "q_global": 1.0,
            "donor_p_val": dpval if dpval is not None else "",
            "donor_q_contrast": 1.0 if dpval is not None else "",
            "present": True,
        })

    q_local = bh_fdr(pvals)
    q_donor = bh_fdr(donor_pvals) if donor_pvals else []
    qi = 0
    for r in rows:
        if r["present"]:
            r["q_contrast"] = q_local[qi]
            if q_donor:
                r["donor_q_contrast"] = q_donor[qi]
            qi += 1
    return rows


def clone_avg_sensitivity(label: str, expr_map: dict[str, np.ndarray], samples: list[str], clone_pairs: list[tuple[str, str]], ctrl_cols: list[str]):
    """Clone-level sensitivity for GSE269245 (averaging duplicate libraries per resistant clone: 3 clones vs 2 parental)."""
    col_idx = {s: i for i, s in enumerate(samples)}
    c_idx = [col_idx[c] for c in ctrl_cols]
    pvals, genes_p, lfcs = [], [], {}
    for g in AUDIT_GENES:
        if g not in expr_map:
            continue
        vec = expr_map[g]
        c_means = np.array([0.5 * (vec[col_idx[a]] + vec[col_idx[b]]) for a, b in clone_pairs], dtype=float)
        cv = vec[c_idx]
        lfcs[g] = float(np.mean(c_means) - np.mean(cv))
        _, pv = ttest_ind(c_means, cv, equal_var=False)
        pvals.append(1.0 if (pv is None or math.isnan(float(pv))) else float(pv))
        genes_p.append(g)
    qs = bh_fdr(pvals)
    hits = [(g, lfcs[g], pv, q) for g, pv, q in zip(genes_p, pvals, qs) if q < 0.05]
    nom = [(g, lfcs[g], pv, q) for g, pv, q in zip(genes_p, pvals, qs) if pv < 0.05]
    print(f"  [Clone-Avg Sensitivity {label}] 3 clones vs 2 parental: local BH q<0.05 = {len(hits)}/{len(genes_p)}, nominal p<0.05 = {len(nom)}")
    for g, lfc, pv, q in hits[:8]:
        print(f"    BH hit: {g:8s} log2FC={lfc:+.3f} p={pv:.4e} q={q:.4e}")


def main():
    print("Loading 8 human GEO bulk RNA-seq cohorts (N = 86 profiles across 11 contrasts)...")
    m_284469, s_284469, ensg_to_sym = load_gse284469()
    m_270318, s_270318 = load_gse270318()
    m_288296, s_288296 = load_gse288296()
    m_349945, s_349945 = load_gse349945()
    m_192685, s_192685 = load_gse192685()
    m_kms27, s_kms27 = load_gse269245("GSE269245_KMS27")
    m_kms12, s_kms12 = load_gse269245("GSE269245_KMS12")
    m_252306, s_252306 = load_tar_ensg_counts("GSE252306", ensg_to_sym, has_header=True)
    m_245284, s_245284 = load_tar_ensg_counts("GSE245284", ensg_to_sym, has_header=False)

    contrasts = [
        ("AML_MOLM13_WT_VenAza_24h", "GSE284469", "42918771", "AML", "Acute_VenAza_24h",
         m_284469, s_284469,
         ["WT.VA14.1.1", "WT.VA14.2.1", "WT.VA14.2.2"],
         ["WT.D14.1.1", "WT.D14.2.1", "WT.D14.2.2"], False, None),
        ("AML_MOLM13_p53KO_VenAza_24h", "GSE284469", "42918771", "AML_TP53_KO", "Acute_VenAza_24h",
         m_284469, s_284469,
         ["KO.VA14.1.1", "KO.VA14.2.1", "KO.VA14.2.2"],
         ["KO.D14.1.1", "KO.D14.2.1", "KO.D14.2.2"], False, None),
        ("AML_OCIAML3_Ven_24h", "GSE270318", "", "AML", "Acute_Ven_24h",
         m_270318, s_270318,
         ["ABT199_1", "ABT199_2", "ABT199_3"],
         ["DMSO_1", "DMSO_2", "DMSO_3"], False, None),
        # Multi-day CAR-T manufacturing (days 2-13, dosed days 2, 5-10); 3 donors x (CD4+, CD8+):
        # Donor 1 = (S04-S01, S10-S07) -> idx (0, 3); Donor 2 = (1, 4); Donor 3 = (2, 5)
        ("Lymph_Primary_Ven800nM", "GSE288296", "42036409", "Primary_CART_Lymphocytes", "MultiDay_CART_Ven800nM_d2_13",
         m_288296, s_288296,
         ["NS_S04", "NS_S05", "NS_S06", "NS_S10", "NS_S11", "NS_S12"],
         ["NS_S01", "NS_S02", "NS_S03", "NS_S07", "NS_S08", "NS_S09"], True, [(0, 3), (1, 4), (2, 5)]),
        ("AML_MV411_VenR3", "GSE349945", "", "AML_MV411", "Acquired_VenRes",
         m_349945, s_349945,
         ["VenR3_1", "VenR3_2"],
         ["MV411_1", "MV411_2"], False, None),
        ("CLL_Primary_Paired_VenRes", "GSE192685", "35418613", "CLL_Primary", "Clinical_OnVen_gt1yr",
         m_192685, s_192685,
         [f"CLL{i}_SC2" for i in range(1, 8)],
         [f"CLL{i}_SC1" for i in range(1, 8)], True, None),
        ("MM_KMS27_VenRes", "GSE269245", "38861273", "MM_t11_14", "Acquired_VenRes",
         m_kms27, s_kms27,
         ["KMS27B5-1", "KMS27B5-2", "KMS27C1-1", "KMS27C1-2", "KMS27C5-1", "KMS27C5-2"],
         ["KMS27-1", "KMS27-2"], False, None),
        ("MM_KMS12PE_VenRes", "GSE269245", "38861273", "MM_t11_14", "Acquired_VenRes",
         m_kms12, s_kms12,
         ["A1", "A3", "C1", "C3", "D1", "D3"],
         ["P1", "P3"], False, None),
        ("DLBCL_SUDHL6_VenRes", "GSE252306", "38893249", "DLBCL", "Acquired_VenRes",
         m_252306, s_252306,
         ["GSM7999246", "GSM7999247", "GSM7999248"],
         ["GSM7999243", "GSM7999244", "GSM7999245"], False, None),
        ("DLBCL_SUDHL16_VenRes", "GSE252306", "38893249", "DLBCL", "Acquired_VenRes",
         m_252306, s_252306,
         ["GSM7999252", "GSM7999253", "GSM7999254"],
         ["GSM7999249", "GSM7999250", "GSM7999251"], False, None),
        ("BALL_RS411_VenRes", "GSE245284", "38961053", "B-ALL", "Acquired_VenRes",
         m_245284, s_245284,
         ["GSM7840230", "GSM7840231", "GSM7840232", "GSM7840233", "GSM7840234"],
         ["GSM7840225", "GSM7840226", "GSM7840227", "GSM7840228", "GSM7840229"], False, None),
    ]

    all_rows = []
    for cargs in contrasts:
        all_rows.extend(run_contrast(*cargs))

    present_idx = [i for i, r in enumerate(all_rows) if r["present"]]
    global_qs = bh_fdr([float(all_rows[i]["p_val"]) for i in present_idx])
    for i, qg in zip(present_idx, global_qs):
        all_rows[i]["q_global"] = qg

    out_rows = []
    for r in all_rows:
        rc = dict(r)
        if rc["present"]:
            rc["p_val"] = f"{float(rc['p_val']):.4e}"
            rc["q_contrast"] = f"{float(rc['q_contrast']):.4e}"
            rc["q_global"] = f"{float(rc['q_global']):.4e}"
            if rc["donor_p_val"] != "":
                rc["donor_p_val"] = f"{float(rc['donor_p_val']):.4e}"
                rc["donor_q_contrast"] = f"{float(rc['donor_q_contrast']):.4e}"
        del rc["present"]
        out_rows.append(rc)

    out_csv = BASE_DIR / "geo_bcl2_audit_results.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)
    n_qglob = sum(1 for i in present_idx if float(all_rows[i]["q_global"]) < 0.05)
    n_qloc = sum(1 for i in present_idx if float(all_rows[i]["q_contrast"]) < 0.05)
    print(f"Wrote {len(out_rows)} rows ({len(present_idx)} present tests; q_contrast<0.05={n_qloc}, q_global<0.05={n_qglob}) to {out_csv.name}")

    # Donor-level paired sensitivity summary for GSE288296
    cart_rows = [r for r in all_rows if r["contrast_id"] == "Lymph_Primary_Ven800nM" and r["present"]]
    cart_sub_hits = [r for r in cart_rows if float(r["q_contrast"]) < 0.05]
    cart_don_hits = [r for r in cart_rows if r["donor_q_contrast"] != "" and float(r["donor_q_contrast"]) < 0.05]
    print(f"\n=== GSE288296 CAR-T (3 DONORS x CD4+/CD8+) DONOR-AVERAGED SENSITIVITY ===")
    print(f"  Subset-paired (n=6, df=5) local BH q<0.05: {len(cart_sub_hits)}/{len(cart_rows)}")
    print(f"  Donor-averaged (n=3, df=2) local BH q<0.05: {len(cart_don_hits)}/{len(cart_rows)}")
    for r in cart_don_hits:
        print(f"    Donor-level hit: {r['gene']:8s} log2FC={r['log2fc']:+.4f} donor_p={float(r['donor_p_val']):.4e} donor_q={float(r['donor_q_contrast']):.5f}")

    # Clone-averaged sensitivity for GSE269245
    print("\n=== GSE269245 MM CLONE-AVERAGED SENSITIVITY ===")
    clone_avg_sensitivity("KMS27", m_kms27, s_kms27, [("KMS27B5-1", "KMS27B5-2"), ("KMS27C1-1", "KMS27C1-2"), ("KMS27C5-1", "KMS27C5-2")], ["KMS27-1", "KMS27-2"])
    clone_avg_sensitivity("KMS12PE", m_kms12, s_kms12, [("A1", "A3"), ("C1", "C3"), ("D1", "D3")], ["P1", "P3"])

    by_c_g = {(r["contrast_id"], r["gene"]): r for r in all_rows if r["present"]}
    cids = [c[0] for c in contrasts]
    short = ["WT_VA", "KO_VA", "OCI_V", "CART_V", "MV4_R", "CLL_P", "KMS27", "KMS12", "DHL6", "DHL16", "RS411"]
    print("\n=== KEY GENE LOG2FC MATRIX (* q_contrast<0.05; ** q_global<0.05) ===")
    hdr = f"{'Gene':9s} | " + " | ".join(f"{s:8s}" for s in short)
    print(hdr)
    print("-" * len(hdr))
    key_genes = [
        "BCL2", "MCL1", "BCL2L1", "BCL2A1", "BAX", "BAK1", "PMAIP1", "BBC3", "BCL2L11", "BMF",
        "CDC20", "TACC3", "KIFC1", "CLSPN", "FBXO5", "MKI67", "TOP2A", "CDKN1A", "MYC",
        "KMT2A", "MEN1", "SMAD2", "BRD4", "MTOR", "CD47", "BHLHE40",
        "COX4I1", "COX5A", "COX6C", "COX7C", "UQCRB", "NDUFA4", "NDUFB8", "ATP5F1E", "GPX4", "GDF15",
        "MT-ND4", "MT-CO1", "MT-CYB", "MT-ND5", "PLK1", "XPO1", "BNIP3", "CDKN2A", "CD14", "ROR1",
    ]
    for g in key_genes:
        cells = []
        for cid in cids:
            r = by_c_g.get((cid, g))
            if not r:
                cells.append(f"{'NA':>8s}")
            else:
                lfc = float(r["log2fc"])
                ql = float(r["q_contrast"])
                qg = float(r["q_global"])
                star = "**" if qg < 0.05 else ("*" if ql < 0.05 else " ")
                cells.append(f"{lfc:+5.2f}{star:2s} ")
        print(f"{g:9s} | " + " | ".join(cells))

    # Print SU-DHL-16 BCL2L1 explicitly to verify full-Ensembl CPM fix
    r_d16 = by_c_g[("DLBCL_SUDHL16_VenRes", "BCL2L1")]
    print(f"\n[Check] SU-DHL-16 BCL2L1 (full-Ensembl CPM): log2FC={r_d16['log2fc']:+.4f}, p={float(r_d16['p_val']):.4e}, q_loc={float(r_d16['q_contrast']):.5f}, q_glob={float(r_d16['q_global']):.5f}")

    # Quantify exact CellGemma concordance across Acute 24h (3), MultiDay CAR-T (1), Resistance (7), and All (11)
    print("\n=== CELLGEMMA DIRECTIONAL CONCORDANCE (|log2FC|>=0.25 & q_contrast<0.05, plus q_global<0.05) ===")
    acute24_cids = cids[:3]
    cart_cids = cids[3:4]
    res_cids = cids[4:]
    col_idx_map = {"cg_ven": 1, "cg_sonro": 2, "cg_navi": 3, "cg_ko": 4, "cg_protac": 5}
    for cg_col, label in [
        ("cg_ven", "Venetoclax"),
        ("cg_sonro", "Sonrotoclax (0 UP list)"),
        ("cg_navi", "Navitoclax"),
        ("cg_ko", "BCL2 CRISPR KO"),
        ("cg_protac", "BCL2 PROTAC"),
    ]:
        ci = col_idx_map[cg_col]
        pgenes = [g for g, tup in AUDIT_GENES.items() if tup[ci] != "NA"]
        for bname, clist in [("Acute24h_3", acute24_cids), ("CART_1", cart_cids), ("Res_7", res_cids), ("All_11", cids)]:
            n_tot = n_conc = n_inv = n_conc_g = n_inv_g = 0
            for cid in clist:
                for g in pgenes:
                    r = by_c_g.get((cid, g))
                    if not r:
                        continue
                    pred = AUDIT_GENES[g][ci]
                    lfc = float(r["log2fc"])
                    ql = float(r["q_contrast"])
                    qg = float(r["q_global"])
                    n_tot += 1
                    if ql < 0.05 and abs(lfc) >= 0.25:
                        if ("UP" if lfc > 0 else "DOWN") == pred:
                            n_conc += 1
                        else:
                            n_inv += 1
                    if qg < 0.05 and abs(lfc) >= 0.25:
                        if ("UP" if lfc > 0 else "DOWN") == pred:
                            n_conc_g += 1
                        else:
                            n_inv_g += 1
            print(f"  {label:23s} | {bname:10s} | n={n_tot:3d} | q_loc: conc={n_conc:2d} ({100*n_conc/max(1,n_tot):4.1f}%), inv={n_inv:2d} ({100*n_inv/max(1,n_tot):4.1f}%) | q_glob: conc={n_conc_g:2d}, inv={n_inv_g:2d}")


if __name__ == "__main__":
    main()
