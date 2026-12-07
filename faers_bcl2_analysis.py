"""Global and report-level indication-restricted CLL/AML OpenFDA FAERS pharmacovigilance, disjoint Fisher DDIs
(exact log-space p-values, BH-FDR q-values, Haldane 0.5-continuity CIs), strictly order-invariant pairwise
Union-Find duplicate forensics (unifying duplicatenumb + companynumb across equal-version ties, cluster-level
logical-OR severity aggregation, punctuation-normalized drug alias matching, total treatment-span timing,
separated both-ends vs. start-only co-administration overlap, venetoclax dose-text compliance audit),
and fail-fast 2026 NIH DailyMed FDA SPL XML audit (including BEQALZI / sonrotoclax)."""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import re
import ssl
import statistics
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
from datetime import datetime
from pathlib import Path

import numpy as np
from scipy.special import logsumexp
from scipy.stats import fisher_exact, hypergeom

try:
    import certifi
    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except Exception:
    SSL_CTX = ssl.create_default_context()

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "faers"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

API_EVENT = "https://api.fda.gov/drug/event.json"

# 10 clinical & investigational comparators (including BEQALZI brand & BGB-11417 / ABT-263 / APG-2575 aliases)
DRUGS = [
    ("venetoclax",    'patient.drug.openfda.generic_name:"venetoclax"'),
    ("sonrotoclax",   '(patient.drug.medicinalproduct:"sonrotoclax" OR patient.drug.medicinalproduct:"BGB-11417" OR patient.drug.medicinalproduct:"BEQALZI" OR patient.drug.openfda.generic_name:"sonrotoclax" OR patient.drug.openfda.brand_name:"BEQALZI")'),
    ("lisaftoclax",   '(patient.drug.medicinalproduct:"lisaftoclax" OR patient.drug.medicinalproduct:"APG-2575" OR patient.drug.openfda.generic_name:"lisaftoclax")'),
    ("navitoclax",    '(patient.drug.medicinalproduct:"navitoclax" OR patient.drug.medicinalproduct:"ABT-263" OR patient.drug.openfda.generic_name:"navitoclax")'),
    ("azacitidine",   'patient.drug.openfda.generic_name:"azacitidine"'),
    ("ibrutinib",     'patient.drug.openfda.generic_name:"ibrutinib"'),
    ("acalabrutinib", 'patient.drug.openfda.generic_name:"acalabrutinib"'),
    ("zanubrutinib",  'patient.drug.openfda.generic_name:"zanubrutinib"'),
    ("pirtobrutinib", 'patient.drug.openfda.generic_name:"pirtobrutinib"'),
    ("obinutuzumab",  'patient.drug.openfda.generic_name:"obinutuzumab"'),
]
DRUG_Q = dict(DRUGS)

# Normalized alias tuples (alphanumeric lowercase; matches punctuation variants such as "BGB?11417.")
DRUG_ALIASES: dict[str, tuple[str, ...]] = {
    "venetoclax":  ("venetoclax", "venclexta", "abt199"),
    "sonrotoclax": ("sonrotoclax", "bgb11417", "beqalzi"),
    "navitoclax":  ("navitoclax", "abt263"),
    "lisaftoclax": ("lisaftoclax", "apg2575"),
}

# Pure, clinically auditable MedDRA Preferred Term clusters
# Note: FAERS provides spontaneous PT mentions without CTCAE severity grading; composite labels
# reflect the exact MedDRA PTs listed below.
AE_CLUSTERS = {
    "Tumor_Lysis_Syndrome": [
        "TUMOUR LYSIS SYNDROME",
        "TUMOR LYSIS SYNDROME",
    ],
    "Febrile_Neutropenia": [
        "FEBRILE NEUTROPENIA",
        "NEUTROPENIC SEPSIS",
        "NEUTROPENIC INFECTION",
    ],
    "Severe_Cytopenias": [
        "NEUTROPENIA",
        "FEBRILE NEUTROPENIA",
        "NEUTROPHIL COUNT DECREASED",
        "AGRANULOCYTOSIS",
        "PANCYTOPENIA",
        "THROMBOCYTOPENIA",
        "PLATELET COUNT DECREASED",
        "BONE MARROW FAILURE",
    ],
    "Thrombocytopenia": [
        "THROMBOCYTOPENIA",
        "PLATELET COUNT DECREASED",
        "IMMUNE THROMBOCYTOPENIA",
    ],
    "Sepsis_Opportunistic_Fungal": [
        "SEPSIS",
        "SEPTIC SHOCK",
        "NEUTROPENIC SEPSIS",
        "PNEUMONIA",
        "ASPERGILLOSIS",
        "BRONCHOPULMONARY ASPERGILLOSIS",
        "INVASIVE ASPERGILLOSIS",
        "FUNGAL INFECTION",
        "FUNGAL PNEUMONIA",
        "CANDIDIASIS",
        "PNEUMOCYSTIS JIROVECII PNEUMONIA",
        "MUCORMYCOSIS",
        "CYTOMEGALOVIRUS INFECTION",
        "CYTOMEGALOVIRUS REACTIVATION",
    ],
    "Invasive_Fungal_Only": [
        "ASPERGILLOSIS",
        "BRONCHOPULMONARY ASPERGILLOSIS",
        "INVASIVE ASPERGILLOSIS",
        "FUNGAL INFECTION",
        "FUNGAL PNEUMONIA",
        "CANDIDIASIS",
        "MUCORMYCOSIS",
        "PNEUMOCYSTIS JIROVECII PNEUMONIA",
    ],
    "Atrial_Fibrillation": [
        "ATRIAL FIBRILLATION",
        "ATRIAL FLUTTER",
    ],
    "Major_Hemorrhage": [
        "HAEMORRHAGE",
        "GASTROINTESTINAL HAEMORRHAGE",
        "CEREBRAL HAEMORRHAGE",
        "INTRACRANIAL HAEMORRHAGE",
        "SUBDURAL HAEMATOMA",
        "EPISTAXIS",
        "HAEMATURIA",
        "RECTAL HAEMORRHAGE",
        "UPPER GASTROINTESTINAL HAEMORRHAGE",
        "MELAENA",
    ],
}

# Report-level indication-restricted strata explicitly removing competing hematologic & major solid co-malignancies.
# Note: OpenFDA queries operate at the report level; per-drug indication linkage and residual co-malignancy
# mentions are explicitly audited on every downloaded case series below.
CLL_RAW_IND = (
    '('
    'patient.drug.drugindication:"chronic lymphocytic leukaemia" OR '
    'patient.drug.drugindication:"chronic lymphocytic leukemia" OR '
    'patient.drug.drugindication:"small lymphocytic lymphoma" OR '
    'patient.drug.drugindication:"b-cell chronic lymphocytic leukaemia" OR '
    'patient.drug.drugindication:"b-cell chronic lymphocytic leukemia"'
    ')'
)

AML_RAW_IND = (
    '('
    'patient.drug.drugindication:"acute myeloid leukaemia" OR '
    'patient.drug.drugindication:"acute myeloid leukemia" OR '
    'patient.drug.drugindication:"acute myelogenous leukaemia" OR '
    'patient.drug.drugindication:"acute myelogenous leukemia" OR '
    'patient.drug.drugindication:"acute monocytic leukaemia" OR '
    'patient.drug.drugindication:"acute myelomonocytic leukaemia"'
    ')'
)

SHARED_SOLID_COMALIG_EXCL = (
    'patient.drug.drugindication:"small cell lung cancer" OR '
    'patient.drug.drugindication:"small cell lung" OR '
    'patient.drug.drugindication:"lung cancer" OR '
    'patient.drug.drugindication:"lung neoplasm" OR '
    'patient.drug.drugindication:"breast cancer" OR '
    'patient.drug.drugindication:"breast carcinoma" OR '
    'patient.drug.drugindication:"prostate cancer" OR '
    'patient.drug.drugindication:"prostate carcinoma" OR '
    'patient.drug.drugindication:"skin cancer" OR '
    'patient.drug.drugindication:"melanoma" OR '
    'patient.drug.drugindication:"kaposi"'
)

CLL_ONLY_IND = (
    f'{CLL_RAW_IND} AND NOT ('
    'patient.drug.drugindication:"acute myeloid" OR '
    'patient.drug.drugindication:"acute myelogenous" OR '
    'patient.drug.drugindication:"chronic myeloid" OR '
    'patient.drug.drugindication:"chronic myelogenous" OR '
    'patient.drug.drugindication:"chronic myelomonocytic" OR '
    'patient.drug.drugindication:"myelodysplastic" OR '
    'patient.drug.drugindication:"multiple myeloma" OR '
    'patient.drug.drugindication:"plasma cell myeloma" OR '
    'patient.drug.drugindication:"acute lymphocytic" OR '
    'patient.drug.drugindication:"acute lymphoblastic" OR '
    'patient.drug.drugindication:"diffuse large b-cell" OR '
    'patient.drug.drugindication:"mantle cell" OR '
    'patient.drug.drugindication:"richter" OR '
    f'{SHARED_SOLID_COMALIG_EXCL}'
    ')'
)

AML_ONLY_IND = (
    f'{AML_RAW_IND} AND NOT ('
    'patient.drug.drugindication:"acute promyelocytic" OR '
    'patient.drug.drugindication:"chronic myeloid" OR '
    'patient.drug.drugindication:"chronic myelogenous" OR '
    'patient.drug.drugindication:"chronic myelomonocytic" OR '
    'patient.drug.drugindication:"myelodysplastic" OR '
    'patient.drug.drugindication:"chronic lymphocytic" OR '
    'patient.drug.drugindication:"small lymphocytic" OR '
    'patient.drug.drugindication:"multiple myeloma" OR '
    'patient.drug.drugindication:"plasma cell myeloma" OR '
    'patient.drug.drugindication:"acute lymphocytic" OR '
    'patient.drug.drugindication:"acute lymphoblastic" OR '
    'patient.drug.drugindication:"diffuse large b-cell" OR '
    'patient.drug.drugindication:"mantle cell" OR '
    'patient.drug.drugindication:"follicular lymphoma" OR '
    'patient.drug.drugindication:"richter" OR '
    f'{SHARED_SOLID_COMALIG_EXCL}'
    ')'
)

POSA_Q = 'patient.drug.openfda.generic_name:"posaconazole"'
VORI_Q = 'patient.drug.openfda.generic_name:"voriconazole"'
ITRA_Q = 'patient.drug.openfda.generic_name:"itraconazole"'
FLUCO_Q = 'patient.drug.openfda.generic_name:"fluconazole"'
ISAVU_Q = 'patient.drug.openfda.generic_name:"isavuconazonium"'
STRONG_AZOLE_Q = f"({POSA_Q} OR {VORI_Q} OR {ITRA_Q})"
ANY_AZOLE_Q = f"({POSA_Q} OR {VORI_Q} OR {ITRA_Q} OR {FLUCO_Q} OR {ISAVU_Q})"

ANY_BTKI_Q = (
    f'({DRUG_Q["ibrutinib"]} OR {DRUG_Q["acalabrutinib"]} OR '
    f'{DRUG_Q["zanubrutinib"]} OR {DRUG_Q["pirtobrutinib"]})'
)

_NON_ALNUM_RE = re.compile(r"[^a-z0-9]+")


def _norm_drug_str(s: str) -> str:
    """Lowercase alphanumeric normalization catching punctuation variants like 'BGB?11417.' or 'ABT-263'."""
    return _NON_ALNUM_RE.sub("", (s or "").lower())


def _normalize_token_tuple(tokens: str | tuple[str, ...]) -> tuple[str, ...]:
    if isinstance(tokens, str):
        base = DRUG_ALIASES.get(tokens.lower(), (tokens,))
        return tuple(_norm_drug_str(t) for t in base if _norm_drug_str(t))
    return tuple(_norm_drug_str(t) for t in tokens if _norm_drug_str(t))


def _drug_entry_matches(dr: dict, norm_tokens: tuple[str, ...]) -> bool:
    gns = (dr.get("openfda") or {}).get("generic_name", []) or []
    bns = (dr.get("openfda") or {}).get("brand_name", []) or []
    mp = dr.get("medicinalproduct") or ""
    candidates = [_norm_drug_str(str(x)) for x in [*gns, *bns, mp] if x]
    for cand in candidates:
        if any(tok in cand for tok in norm_tokens):
            return True
    return False


def _with_api_key(url: str) -> str:
    """Append optional OPENFDA_API_KEY from environment (never written to cache keys or logs)."""
    key = (os.environ.get("OPENFDA_API_KEY") or "").strip()
    if not key or "api_key=" in url:
        return url
    sep = "&" if "?" in url else "?"
    return f"{url}{sep}api_key={urllib.parse.quote(key)}"


_LAST_UPDATED_DATES: set[str] = set()


def fetch_json(url: str, retries: int = 8):
    """Fail-fast cached OpenFDA fetcher: ONLY explicit HTTP 404 code=='NOT_FOUND' with 'No matches found' returns 0."""
    cfile = CACHE_DIR / f"url_{hashlib.sha256(url.encode('utf-8')).hexdigest()[:24]}.json"
    if cfile.exists():
        payload = json.loads(cfile.read_text(encoding="utf-8"))
        lu = (payload.get("meta") or {}).get("last_updated")
        if lu:
            _LAST_UPDATED_DATES.add(str(lu))
        return payload

    req_url = _with_api_key(url)
    spacing = 0.28 if (os.environ.get("OPENFDA_API_KEY") or "").strip() else 0.55
    last_err = None
    for attempt in range(retries):
        try:
            time.sleep(spacing)
            req = urllib.request.Request(req_url, headers={"User-Agent": "jmbailey-bio-bcl2/1.0"})
            with urllib.request.urlopen(req, timeout=30, context=SSL_CTX) as r:
                payload = json.loads(r.read().decode("utf-8"))
                lu = (payload.get("meta") or {}).get("last_updated")
                if lu:
                    _LAST_UPDATED_DATES.add(str(lu))
                cfile.write_text(json.dumps(payload), encoding="utf-8")
                return payload
        except urllib.error.HTTPError as e:
            if e.code == 404:
                body = ""
                try:
                    body = e.read().decode("utf-8", errors="replace")
                except Exception:
                    pass
                err_code, err_msg = "", ""
                try:
                    eb = json.loads(body)
                    err_obj = eb.get("error", {}) if isinstance(eb, dict) else {}
                    err_code = str(err_obj.get("code") or "")
                    err_msg = str(err_obj.get("message") or "")
                except Exception:
                    pass
                if err_code == "NOT_FOUND" and "no matches found" in err_msg.lower():
                    empty = {"meta": {"results": {"total": 0}}, "results": []}
                    cfile.write_text(json.dumps(empty), encoding="utf-8")
                    return empty
                last_err = RuntimeError(f"Unexpected HTTP 404 (code={err_code!r}) for {url}: {body[:200]}")
                time.sleep(1.5 * (attempt + 1))
            elif e.code == 429:
                last_err = e
                time.sleep(min(65.0, 12.0 * (attempt + 1)))
            else:
                last_err = e
                time.sleep(min(30.0, 2.0 * (attempt + 1)))
        except Exception as e:
            last_err = e
            time.sleep(min(30.0, 2.0 * (attempt + 1)))
    raise RuntimeError(f"OpenFDA request failed after {retries} attempts for {url}: {last_err}")


def faers_count(search_q: str, fetcher=None) -> int:
    """Strict OpenFDA count query rejecting missing meta.results.total OR total>0 with empty results."""
    fetch_fn = fetch_json if fetcher is None else fetcher
    url = f"{API_EVENT}?search={urllib.parse.quote(search_q)}&limit=1"
    d = fetch_fn(url)
    meta_res = d.get("meta", {}).get("results") if isinstance(d, dict) else None
    if not isinstance(meta_res, dict) or not isinstance(meta_res.get("total"), int):
        raise RuntimeError(f"Invalid OpenFDA count response (missing meta.results.total) for {url}: {str(d)[:200]}")
    total = int(meta_res["total"])
    res = d.get("results")
    if total > 0 and (not isinstance(res, list) or len(res) == 0):
        raise RuntimeError(f"Silent OpenFDA truncation in faers_count: total={total} > 0 but results is empty for {url}")
    return total


def ae_expr(terms: list[str]) -> str:
    return " OR ".join(f'patient.reaction.reactionmeddrapt.exact:"{t}"' for t in terms)


def exact_fisher_two_sided_log10p(a1: int, b1: int, a2: int, b2: int) -> float:
    """Exact two-sided Fisher's exact test in log10 space (zero underflow even below 1e-308)."""
    n1 = a1 + b1
    n2 = a2 + b2
    m1 = a1 + a2
    total = n1 + n2
    if n1 <= 0 or n2 <= 0 or m1 <= 0 or m1 >= total:
        return 0.0
    if n1 <= n2:
        k_obs, N_draw, K_succ = a1, n1, m1
    else:
        k_obs, N_draw, K_succ = a2, n2, m1
    k_lo = max(0, N_draw + K_succ - total)
    k_hi = min(N_draw, K_succ)
    ks = np.arange(k_lo, k_hi + 1, dtype=np.int64)
    lpmfs = hypergeom.logpmf(ks, total, K_succ, N_draw)
    l_obs = float(hypergeom.logpmf(k_obs, total, K_succ, N_draw))
    mask = lpmfs <= (l_obs + 1e-11)
    if not np.any(mask):
        return 0.0
    log_p = float(logsumexp(lpmfs[mask]))
    return min(0.0, log_p / math.log(10.0))


def format_log10_sci(log10_val: float) -> str:
    """Format a log10 probability as exact scientific notation without floating-point 0.0 underflow."""
    if log10_val >= 0.0:
        return "1.0000e+00"
    exp = math.floor(log10_val)
    mant = 10.0 ** (log10_val - exp)
    if round(mant, 4) >= 10.0:
        mant = 1.0
        exp += 1
    return f"{mant:.4f}e{exp:+03d}"


def bh_fdr_log10(log10_ps: list[float]) -> list[float]:
    """Benjamini-Hochberg FDR adjustment strictly in log10 space (never underflows to 0.0)."""
    m = len(log10_ps)
    if m == 0:
        return []
    indexed = sorted(enumerate(log10_ps), key=lambda x: x[1])
    log10_qs = [0.0] * m
    prev = 0.0
    for rev_i in range(m - 1, -1, -1):
        orig_i, lp = indexed[rev_i]
        rank = rev_i + 1
        lq = min(prev, lp + math.log10(m / float(rank)))
        lq = min(0.0, lq)
        log10_qs[orig_i] = lq
        prev = lq
    return log10_qs


def stats_2x2(a: int, n_drug: int, n_ae: int, n_tot: int):
    b = max(0, n_drug - a)
    c = max(0, n_ae - a)
    d = max(0, n_tot - a - b - c)
    pct = 100.0 * a / n_drug if n_drug else 0.0
    if n_drug == 0 or n_tot == 0:
        return pct, None, None, None, None, None
    if a == 0:
        aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
        ror = (aa * dd) / (bb * cc)
        se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
        lo = math.exp(math.log(ror) - 1.96 * se)
        hi = math.exp(math.log(ror) + 1.96 * se)
        e_val = (n_drug * n_ae) / n_tot if n_tot else 0.0
        ic = math.log2((a + 0.5) / (e_val + 0.5))
        ic025 = ic - 3.3 * (a + 0.5) ** (-0.5) - 2.0 * (a + 0.5) ** (-1.5)
        return pct, ror, lo, hi, 0.0, ic025
    if b == 0 or c == 0 or d == 0:
        aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(ror) - 1.96 * se)
    hi = math.exp(math.log(ror) + 1.96 * se)
    prr = (a / n_drug) / (c / (c + d)) if (n_drug and (c + d) and c) else None
    e_val = (n_drug * n_ae) / n_tot if n_tot else 0.0
    ic = math.log2((a + 0.5) / (e_val + 0.5))
    ic025 = ic - 3.3 * (a + 0.5) ** (-0.5) - 2.0 * (a + 0.5) ** (-1.5)
    return pct, ror, lo, hi, prr, ic025


def run_cohort(cohort_name: str, base_filter: str, drugs_subset=None) -> list[dict]:
    n_tot = faers_count(base_filter) if base_filter else faers_count("_exists_:safetyreportid")
    if not base_filter and n_tot < 10_000_000:
        raise RuntimeError(f"Global FAERS denominator unexpectedly small/truncated: N={n_tot:,}")
    print(f"\n=== {cohort_name} (N = {n_tot:,}) ===")
    ae_totals = {}
    for ae_name, terms in AE_CLUSTERS.items():
        q = f"({base_filter}) AND ({ae_expr(terms)})" if base_filter else f"({ae_expr(terms)})"
        ae_totals[ae_name] = faers_count(q)

    rows = []
    use_drugs = drugs_subset if drugs_subset is not None else DRUGS
    for dname, dq in use_drugs:
        # OpenFDA code 1 denotes suspect drug role (report-level join; per-entry role verified in audit_case_series)
        ps_q = f"({dq} AND patient.drug.drugcharacterization:1)"
        full_d = f"({base_filter}) AND {ps_q}" if base_filter else ps_q
        n_drug = faers_count(full_d)
        for ae_name, terms in AE_CLUSTERS.items():
            a = faers_count(f"{full_d} AND ({ae_expr(terms)})") if n_drug else 0
            pct, ror, lo, hi, prr, ic025 = stats_2x2(a, n_drug, ae_totals[ae_name], n_tot)
            sig = "STRONG" if (a >= 3 and lo is not None and lo > 1.0 and prr is not None and prr >= 2.0 and ic025 > 0) else (
                "SIGNAL" if (a >= 3 and lo is not None and lo > 1.0) else "NONE"
            )
            rstr = f"{ror:.2f} ({lo:.2f}-{hi:.2f})" if ror is not None else "n/a"
            icstr = f"{ic025:+.2f}" if ic025 is not None else "n/a"
            if n_drug >= 10:
                print(f"  {dname:13s} | {ae_name:27s} | a={a:5d}/{n_drug:6d} ({pct:5.2f}%) | ROR={rstr:20s} | IC025={icstr:6s} | {sig}")
            rows.append({
                "section": "disproportionality",
                "cohort": cohort_name,
                "drug": dname,
                "comparator": "",
                "ae": ae_name,
                "a": a,
                "n_drug": n_drug,
                "n_ae_or_comp_a": ae_totals[ae_name],
                "n_cohort_or_comp_n": n_tot,
                "pct": round(pct, 6),
                "comp_pct": "",
                "ror_or_or": round(ror, 6) if ror is not None else "",
                "ci_lo": round(lo, 6) if lo is not None else "",
                "ci_hi": round(hi, 6) if hi is not None else "",
                "prr": round(prr, 6) if prr is not None else "",
                "ic025": round(ic025, 6) if ic025 is not None else "",
                "fisher_p": "",
                "fisher_q": "",
                "signal": sig,
            })
    return rows


def fisher_ddi(cohort_label: str, label: str, comp_label: str, ae_name: str, q_exp: str, q_ref: str) -> tuple[dict, float | None]:
    ae_q = ae_expr(AE_CLUSTERS[ae_name])
    n1 = faers_count(q_exp)
    a1 = faers_count(f"({q_exp}) AND ({ae_q})") if n1 else 0
    n2 = faers_count(q_ref)
    a2 = faers_count(f"({q_ref}) AND ({ae_q})") if n2 else 0
    b1, b2 = max(0, n1 - a1), max(0, n2 - a2)
    pct1 = 100.0 * a1 / n1 if n1 else 0.0
    pct2 = 100.0 * a2 / n2 if n2 else 0.0
    log10_p = None
    if n1 == 0 or n2 == 0:
        orr, lo, hi = None, None, None
    else:
        orr, _ = fisher_exact([[a1, b1], [a2, b2]], alternative="two-sided")
        log10_p = exact_fisher_two_sided_log10p(a1, b1, a2, b2)
        if a1 > 0 and b1 > 0 and a2 > 0 and b2 > 0:
            se = math.sqrt(1.0 / a1 + 1.0 / b1 + 1.0 / a2 + 1.0 / b2)
            lo = math.exp(math.log(orr) - 1.96 * se)
            hi = math.exp(math.log(orr) + 1.96 * se)
        else:
            aa, bb, cc, dd = a1 + 0.5, b1 + 0.5, a2 + 0.5, b2 + 0.5
            r_adj = (aa * dd) / (bb * cc)
            se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
            lo = math.exp(math.log(r_adj) - 1.96 * se)
            hi = math.exp(math.log(r_adj) + 1.96 * se)
    p_str = format_log10_sci(log10_p) if log10_p is not None else ""
    or_s = f"{orr:.2f}" if (orr is not None and math.isfinite(orr)) else ("inf" if orr is not None else "n/a")
    print(f"  DDI [{cohort_label:11s}] {label:28s} vs {comp_label:26s} | {ae_name:27s} | {a1}/{n1} ({pct1:5.2f}%) vs {a2}/{n2} ({pct2:5.2f}%) | OR={or_s} p={p_str or 'n/a'}")
    row = {
        "section": "ddi_fisher",
        "cohort": cohort_label,
        "drug": label,
        "comparator": comp_label,
        "ae": ae_name,
        "a": a1,
        "n_drug": n1,
        "n_ae_or_comp_a": a2,
        "n_cohort_or_comp_n": n2,
        "pct": round(pct1, 6),
        "comp_pct": round(pct2, 6),
        "ror_or_or": round(orr, 6) if (orr is not None and math.isfinite(orr)) else ("inf" if orr is not None else ""),
        "ci_lo": round(lo, 6) if lo is not None else "",
        "ci_hi": round(hi, 6) if hi is not None else "",
        "prr": "",
        "ic025": "",
        "fisher_p": p_str,
        "fisher_q": "",
        "signal": "NS",
    }
    return row, log10_p


def parse_yyyymmdd(s) -> datetime | None:
    if not s or len(str(s)) < 8:
        return None
    try:
        return datetime.strptime(str(s)[:8], "%Y%m%d")
    except Exception:
        return None


def normalize_age_years(patient: dict) -> float | None:
    """Normalize ICH E2B patientonsetage requiring an explicit patientonsetageunit code (800=decade..805=hour)."""
    raw = patient.get("patientonsetage")
    unit = str(patient.get("patientonsetageunit") or "").strip()
    if raw is None or str(raw).strip() == "" or not unit:
        return None
    try:
        val = float(raw)
    except ValueError:
        return None
    if unit == "800":  # Decade
        years = val * 10.0
    elif unit == "801":  # Year
        years = val
    elif unit == "802":  # Month
        years = val / 12.0
    elif unit == "803":  # Week
        years = val / 52.1429
    elif unit == "804":  # Day
        years = val / 365.25
    elif unit == "805":  # Hour
        years = val / 8766.0
    else:
        return None
    return years if 0.0 <= years <= 120.0 else None


def extract_dup_keys(rec: dict) -> set[str]:
    """Extract normalized reportduplicate.duplicatenumb and companynumb identifiers for Union-Find linking."""
    bad_vals = {"", "UNKNOWN", "UNK", "NONE", "NULL", "N/A", "NA", "0"}
    keys: set[str] = set()
    cn = str(rec.get("companynumb") or "").strip().upper()
    if len(cn) >= 4 and cn not in bad_vals:
        keys.add(cn)
    rd = rec.get("reportduplicate")
    rd_list = rd if isinstance(rd, list) else ([rd] if isinstance(rd, dict) else [])
    for item in rd_list:
        if not isinstance(item, dict):
            continue
        dn = str(item.get("duplicatenumb") or "").strip().upper()
        if len(dn) >= 4 and dn not in bad_vals:
            keys.add(dn)
    return keys


def canonical_drug_sort_key(dr: dict) -> tuple:
    """Deterministic sort key for inner patient.drug[] entries so inner array permutations are order-invariant."""
    gns = tuple(sorted(str(g).upper().strip() for g in (dr.get("openfda") or {}).get("generic_name", []) if g))
    mp = str(dr.get("medicinalproduct") or "").upper().strip()
    dc = str(dr.get("drugcharacterization") or "").strip()
    st = str(dr.get("drugstartdate") or "").strip()
    en = str(dr.get("drugenddate") or "").strip()
    ind = str(dr.get("drugindication") or "").upper().strip()
    dose = str(dr.get("drugdosagetext") or "").upper().strip()
    return (gns, mp, dc, st, en, ind, dose)


def extract_course_intervals(drugs_list: list[dict], target_tokens: tuple[str, ...]) -> list[tuple[datetime, datetime | None]]:
    """Extract per-course sorted (start, end) intervals matching punctuation-normalized drug aliases."""
    norm_toks = _normalize_token_tuple(target_tokens)
    intervals: list[tuple[datetime, datetime | None]] = []
    for dr in sorted(drugs_list, key=canonical_drug_sort_key):
        if _drug_entry_matches(dr, norm_toks):
            st = parse_yyyymmdd(dr.get("drugstartdate"))
            en = parse_yyyymmdd(dr.get("drugenddate"))
            if st is not None:
                if en is not None and en < st:
                    en = None
                intervals.append((st, en))
    intervals.sort(key=lambda iv: (iv[0], iv[1] or datetime.max))
    return intervals


def classify_intervals_overlap_with_meta(
    iv1: list[tuple[datetime, datetime | None]],
    iv2: list[tuple[datetime, datetime | None]],
) -> tuple[str, bool]:
    """Strictly separate both-ends-documented overlap from start-only overlap (receipt date NEVER used),
    while also returning whether >=1 pair has both explicit end dates (for exact denominator accounting).

    Returns (overlap_class, has_both_ends_pair):
      - 'both_ends_overlap': >=1 pair with BOTH explicit end dates overlapping
      - 'start_only_overlap': no both-ends overlap, but overlapping when missing end defaults to start (same-day/in-interval)
      - 'disjoint_both_ends': no overlap, and >=1 pair has both explicit end dates (demonstrably disjoint across dated pairs)
      - 'insufficient_ends': no overlap, and no pair has both explicit end dates
    """
    has_both_ends_pair = False
    for s1, e1 in iv1:
        for s2, e2 in iv2:
            if e1 is not None and e2 is not None:
                has_both_ends_pair = True
                if max(s1, s2) <= min(e1, e2):
                    return "both_ends_overlap", True
    for s1, e1 in iv1:
        end1 = e1 or s1
        for s2, e2 in iv2:
            end2 = e2 or s2
            if max(s1, s2) <= min(end1, end2):
                return "start_only_overlap", has_both_ends_pair
    return ("disjoint_both_ends" if has_both_ends_pair else "insufficient_ends"), has_both_ends_pair


def classify_intervals_overlap(
    iv1: list[tuple[datetime, datetime | None]],
    iv2: list[tuple[datetime, datetime | None]],
) -> str:
    return classify_intervals_overlap_with_meta(iv1, iv2)[0]


_MG_DOSE_RE = re.compile(r"\b(\d+(?:\.\d+)?)\s*mg\b", re.I)


def extract_primary_daily_mg(drugs_list: list[dict], norm_tokens: tuple[str, ...]) -> list[float]:
    """Extract numeric mg doses mentioned in drugdosagetext for the primary index drug (mention-level audit)."""
    doses = []
    for dr in drugs_list:
        if not _drug_entry_matches(dr, norm_tokens):
            continue
        txt = str(dr.get("drugdosagetext") or "")
        for m in _MG_DOSE_RE.findall(txt):
            try:
                v = float(m)
                if 10.0 <= v <= 1200.0:
                    doses.append(v)
            except ValueError:
                pass
    return doses


def extract_high_dose_course_intervals(
    drugs_list: list[dict],
    norm_tokens: tuple[str, ...],
    min_mg: float = 350.0,
) -> list[tuple[datetime, datetime | None]]:
    """Extract dated (start, end) intervals specifically for primary-drug entries mentioning >= min_mg."""
    intervals: list[tuple[datetime, datetime | None]] = []
    for dr in sorted(drugs_list, key=canonical_drug_sort_key):
        if not _drug_entry_matches(dr, norm_tokens):
            continue
        txt = str(dr.get("drugdosagetext") or "")
        vals = []
        for m in _MG_DOSE_RE.findall(txt):
            try:
                v = float(m)
                if 10.0 <= v <= 1200.0:
                    vals.append(v)
            except ValueError:
                pass
        if not vals or max(vals) < min_mg:
            continue
        st = parse_yyyymmdd(dr.get("drugstartdate"))
        en = parse_yyyymmdd(dr.get("drugenddate"))
        if st is not None:
            if en is not None and en < st:
                en = None
            intervals.append((st, en))
    intervals.sort(key=lambda iv: (iv[0], iv[1] or datetime.max))
    return intervals


def parse_raw_faers_record(
    rec: dict,
    primary_drug_tokens: str | tuple[str, ...],
    co_drug_tokens: tuple[str, ...] | None = None,
    expected_ind_keywords: tuple[str, ...] | None = None,
) -> dict | None:
    """Parse one raw OpenFDA FAERS JSON record into a strictly inner-order-invariant canonical summary."""
    rid = str(rec.get("safetyreportid") or "").strip()
    if not rid:
        return None
    try:
        ver = int(rec.get("safetyreportversion") or 0)
    except ValueError:
        ver = 0

    norm_prim = _normalize_token_tuple(primary_drug_tokens)
    pat = rec.get("patient") or {}
    drugs_sorted = sorted(pat.get("drug") or [], key=canonical_drug_sort_key)
    pts_set = {(rx.get("reactionmeddrapt") or "").upper().strip() for rx in (pat.get("reaction") or []) if rx.get("reactionmeddrapt")}
    drug_set: set[str] = set()
    all_indications: set[str] = set()
    exact_suspect = False
    index_drug_has_ind = False

    for dr in drugs_sorted:
        mp = (dr.get("medicinalproduct") or "").upper().strip()
        gns = [str(g).upper().strip() for g in (dr.get("openfda") or {}).get("generic_name", []) if g]
        ind = (dr.get("drugindication") or "").upper().strip()
        if ind:
            all_indications.add(ind)
        if gns:
            drug_set.update(gns)
        elif mp:
            drug_set.add(mp)
        if _drug_entry_matches(dr, norm_prim):
            if str(dr.get("drugcharacterization") or "") == "1":
                exact_suspect = True
            if expected_ind_keywords and any(kw in ind.lower() for kw in expected_ind_keywords):
                index_drug_has_ind = True

    prim_ivs = extract_course_intervals(drugs_sorted, norm_prim)
    prim_starts = [s for s, _ in prim_ivs]
    primary_start = min(prim_starts) if prim_starts else None
    # Collect ALL full end dates on matching primary-drug entries (including entries lacking a full start date),
    # retaining those within the same [0, 1825]-day bound from primary_start.
    prim_all_ends = []
    if primary_start is not None:
        for dr in drugs_sorted:
            if _drug_entry_matches(dr, norm_prim):
                en = parse_yyyymmdd(dr.get("drugenddate"))
                if en is not None and 0 <= (en - primary_start).days <= 1825:
                    prim_all_ends.append(en)
    rec_dt_raw = str(rec.get("receiptdate") or "").strip()
    rec_dt = parse_yyyymmdd(rec_dt_raw)

    # Total recorded treatment span (max_end - min_start across all dated primary-drug endpoints within 5 yr) —
    # explicitly measures therapy span, NOT AE/TLS onset.
    explicit_durs = [(e - s).days for s, e in prim_ivs if e is not None and 0 <= (e - s).days <= 1825]
    span_days = None
    max_course_days = max(explicit_durs) if explicit_durs else None
    if primary_start is not None and prim_all_ends:
        raw_span = (max(prim_all_ends) - primary_start).days
        if 0 <= raw_span <= 1825:
            span_days = raw_span

    rec_days = None
    if span_days is None and primary_start and rec_dt and 0 <= (rec_dt - primary_start).days <= 1825:
        rec_days = (rec_dt - primary_start).days

    co_overlap_class = None
    co_has_both_ends_pair = False
    high_dose_overlap_class = None
    if co_drug_tokens:
        co_ivs = extract_course_intervals(drugs_sorted, co_drug_tokens)
        if prim_ivs and co_ivs:
            co_overlap_class, co_has_both_ends_pair = classify_intervals_overlap_with_meta(prim_ivs, co_ivs)
        hd_ivs = extract_high_dose_course_intervals(drugs_sorted, norm_prim, min_mg=350.0)
        if hd_ivs and co_ivs:
            high_dose_overlap_class, _ = classify_intervals_overlap_with_meta(hd_ivs, co_ivs)

    dose_mgs = extract_primary_daily_mg(drugs_sorted, norm_prim)
    dup_keys = extract_dup_keys(rec)
    country = (rec.get("occurcountry") or "").upper().strip()
    sex = str(pat.get("patientsex") or "").strip()
    age_y = normalize_age_years(pat)
    death = str(rec.get("seriousnessdeath") or "0") == "1"
    hosp = str(rec.get("seriousnesshospitalization") or "0") == "1"
    lt = str(rec.get("seriousnesslifethreatening") or "0") == "1"

    # Unrounded exact float representation of age_y avoids tie-break collisions (e.g., 70.00001 vs 70.00002)
    canon_blob = json.dumps(
        {
            "rid": rid,
            "ver": ver,
            "country": country,
            "sex": sex,
            "age_y": repr(age_y) if age_y is not None else None,
            "rec_dt": rec_dt_raw,
            "dup_keys": sorted(dup_keys),
            "pts": sorted(pts_set),
            "drugs": [canonical_drug_sort_key(d) for d in drugs_sorted],
            "flags": [death, hosp, lt, exact_suspect],
        },
        sort_keys=True,
    )
    digest = hashlib.sha256(canon_blob.encode("utf-8")).hexdigest()
    tie_key = (ver, len(pts_set), len(drug_set), len(dup_keys), rec_dt_raw, digest)

    return {
        "rid": rid,
        "ver": ver,
        "country": country,
        "sex": sex,
        "age_y": age_y,
        "primary_start": primary_start,
        "receipt_dt": rec_dt,
        "pts_set": pts_set,
        "drug_set": drug_set,
        "all_indications": all_indications,
        "index_drug_has_ind": index_drug_has_ind,
        "dup_keys": dup_keys,
        "exact_suspect": exact_suspect,
        "death": death,
        "hosp": hosp,
        "lt": lt,
        "span_days": span_days,
        "max_course_days": max_course_days,
        "rec_days": rec_days,
        "co_overlap_class": co_overlap_class,
        "co_has_both_ends_pair": co_has_both_ends_pair,
        "high_dose_overlap_class": high_dose_overlap_class,
        "dose_mgs": dose_mgs,
        "tie_key": tie_key,
    }


def collapse_by_safetyreportid(
    raw_records: list[dict],
    primary_drug_tokens: str | tuple[str, ...],
    co_drug_tokens: tuple[str, ...] | None = None,
    expected_ind_keywords: tuple[str, ...] | None = None,
) -> list[dict]:
    """Collapse multi-version or equal-version same-safetyreportid records deterministically while preserving
    the union of dup_keys and logical-OR severity/suspect flags across equal max-version records."""
    by_rid: dict[str, list[dict]] = {}
    for raw_rec in raw_records:
        parsed = parse_raw_faers_record(raw_rec, primary_drug_tokens, co_drug_tokens, expected_ind_keywords)
        if parsed is None:
            continue
        by_rid.setdefault(parsed["rid"], []).append(parsed)

    collapsed: list[dict] = []
    for rid in sorted(by_rid.keys()):
        recs = by_rid[rid]
        max_ver = max(r["ver"] for r in recs)
        top_recs = [r for r in recs if r["ver"] == max_ver]
        best = dict(max(top_recs, key=lambda r: r["tie_key"]))
        # Union dup_keys and OR severity/suspect flags across all equal max-version rows so linkage & fatal flags are never dropped
        best["dup_keys"] = set().union(*(r["dup_keys"] for r in top_recs))
        best["death"] = any(r["death"] for r in top_recs)
        best["hosp"] = any(r["hosp"] for r in top_recs)
        best["lt"] = any(r["lt"] for r in top_recs)
        best["exact_suspect"] = any(r["exact_suspect"] for r in top_recs)
        best["index_drug_has_ind"] = any(r["index_drug_has_ind"] for r in top_recs)
        collapsed.append(best)
    return collapsed


def are_probable_duplicates(r1: dict, r2: dict) -> bool:
    """Strictly symmetric, order-invariant probable-duplicate predicate unifying duplicatenumb/companynumb + demographics."""
    if r1.get("dup_keys") and r2.get("dup_keys") and (r1["dup_keys"] & r2["dup_keys"]):
        return True
    if not r1["country"] or not r2["country"] or r1["country"] != r2["country"]:
        return False
    if not r1["sex"] or not r2["sex"] or r1["sex"] != r2["sex"]:
        return False
    if r1["age_y"] is None or r2["age_y"] is None:
        return False
    if abs(r1["age_y"] - r2["age_y"]) > 1.0:
        return False
    pts1, pts2 = r1["pts_set"], r2["pts_set"]
    if not pts1 or not pts2:
        return False
    pt_jacc = len(pts1 & pts2) / float(len(pts1 | pts2))
    if r1["primary_start"] and r2["primary_start"] and r1["primary_start"] == r2["primary_start"] and pt_jacc >= 0.50:
        return True
    if r1["receipt_dt"] and r2["receipt_dt"] and abs((r1["receipt_dt"] - r2["receipt_dt"]).days) <= 30:
        d1, d2 = r1["drug_set"], r2["drug_set"]
        d_jacc = len(d1 & d2) / float(len(d1 | d2)) if (d1 and d2) else 0.0
        if pt_jacc >= 0.70 and d_jacc >= 0.60:
            return True
    return False


def deduplicate_union_find(records: list[dict]) -> tuple[list[dict], list[list[str]]]:
    """Order-invariant pairwise Union-Find deduplication aggregating cluster-level severity & suspect flags via logical OR."""
    n = len(records)
    if n == 0:
        return [], []
    parent = list(range(n))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(x: int, y: int) -> None:
        rx, ry = find(x), find(y)
        if rx != ry:
            parent[ry] = rx

    for i in range(n):
        for j in range(i + 1, n):
            if are_probable_duplicates(records[i], records[j]):
                union(i, j)

    comp_map: dict[int, list[dict]] = {}
    for i, rec in enumerate(records):
        comp_map.setdefault(find(i), []).append(rec)

    canonical_reps = []
    clusters_sorted = []
    for members in comp_map.values():
        rep = dict(max(
            members,
            key=lambda m: (len(m["pts_set"]), len(m["drug_set"]), m["ver"], m["tie_key"], m["rid"]),
        ))
        # Preserve BOTH representative-only flags and conservative cluster-level logical-OR flags across all members!
        rep["rep_death"] = rep["death"]
        rep["death"] = any(m["death"] for m in members)
        rep["hosp"] = any(m["hosp"] for m in members)
        rep["lt"] = any(m["lt"] for m in members)
        rep["exact_suspect"] = any(m["exact_suspect"] for m in members)
        rep["index_drug_has_ind"] = any(m["index_drug_has_ind"] for m in members)
        canonical_reps.append(rep)
        clusters_sorted.append(sorted(m["rid"] for m in members))

    canonical_reps.sort(key=lambda m: m["rid"])
    clusters_sorted.sort(key=lambda cl: cl[0])
    return canonical_reps, clusters_sorted


def _reverse_raw_and_inner(raw_records: list[dict]) -> list[dict]:
    """Deep-reverse BOTH top-level record order AND inner patient.drug[] / patient.reaction[] arrays."""
    out = []
    for rec in reversed(raw_records):
        rc = json.loads(json.dumps(rec))
        pat = rc.get("patient")
        if isinstance(pat, dict):
            if isinstance(pat.get("drug"), list):
                pat["drug"] = list(reversed(pat["drug"]))
            if isinstance(pat.get("reaction"), list):
                pat["reaction"] = list(reversed(pat["reaction"]))
        out.append(rc)
    return out


def verify_order_invariance_and_guards():
    """Automated unit tests covering order-invariance, equal-version COMP101/COMP202 bridge preservation,
    cluster-level death logical OR, unrounded age tie-breaking, punctuation-normalized BGB?11417. aliases,
    total treatment span, separated both-ends vs start-only overlap, log-space Fisher/BH-FDR, and truncation guards."""
    synthetic_raw = [
        # Equal-version 1001 copy A: fatal, 1 PT, company COMP101 (bridges to 1002!)
        {
            "safetyreportid": "1001", "safetyreportversion": "1", "occurcountry": "US",
            "receiptdate": "20250201", "companynumb": "COMP101", "seriousnessdeath": "1",
            "patient": {
                "patientsex": "1", "patientonsetage": "70.00001", "patientonsetageunit": "801",
                "reaction": [{"reactionmeddrapt": "TUMOUR LYSIS SYNDROME"}],
                "drug": [
                    {"medicinalproduct": "VENCLEXTA", "drugcharacterization": "1", "drugstartdate": "20250110", "drugenddate": "20250110", "openfda": {"generic_name": ["VENETOCLAX"]}},
                    {"medicinalproduct": "VENCLEXTA", "drugcharacterization": "1", "drugstartdate": "20250112", "drugenddate": "20250125", "openfda": {"generic_name": ["VENETOCLAX"]}},
                    {"medicinalproduct": "GAZYVA", "drugcharacterization": "2", "drugstartdate": "20250112", "drugenddate": "20250114", "openfda": {"generic_name": ["OBINUTUZUMAB"]}},
                ],
            },
        },
        # Equal-version 1001 copy B: non-fatal, 2 PTs, company COMP202 -> must preserve COMP101 linkage AND fatal=True!
        {
            "safetyreportid": "1001", "safetyreportversion": "1", "occurcountry": "US",
            "receiptdate": "20250201", "companynumb": "COMP202", "seriousnessdeath": "0",
            "patient": {
                "patientsex": "1", "patientonsetage": "70.00002", "patientonsetageunit": "801",
                "reaction": [{"reactionmeddrapt": "TUMOUR LYSIS SYNDROME"}, {"reactionmeddrapt": "HYPERKALAEMIA"}],
                "drug": [
                    {"medicinalproduct": "GAZYVA", "drugcharacterization": "2", "drugstartdate": "20250112", "drugenddate": "20250114", "openfda": {"generic_name": ["OBINUTUZUMAB"]}},
                    {"medicinalproduct": "VENCLEXTA", "drugcharacterization": "1", "drugstartdate": "20250110", "drugenddate": "20250110", "openfda": {"generic_name": ["VENETOCLAX"]}},
                    {"medicinalproduct": "VENCLEXTA", "drugcharacterization": "1", "drugstartdate": "20250112", "drugenddate": "20250125", "openfda": {"generic_name": ["VENETOCLAX"]}},
                ],
            },
        },
        # 1002 linked solely via duplicatenumb == COMP101
        {
            "safetyreportid": "1002", "safetyreportversion": "2", "occurcountry": "",
            "receiptdate": "20250205", "companynumb": "US-GENENTECH-2025-999",
            "reportduplicate": {"duplicatenumb": "COMP101", "duplicatesource": "ABBVIE"},
            "patient": {
                "patientsex": "", "reaction": [{"reactionmeddrapt": "TUMOUR LYSIS SYNDROME"}],
                "drug": [{"medicinalproduct": "VENCLEXTA", "drugcharacterization": "1", "openfda": {"generic_name": ["VENETOCLAX"]}}],
            },
        },
        # Cluster 2: 2001 (non-fatal, 3 PTs) + 2002 (fatal, 1 PT, same companynumb) -> cluster death MUST be True!
        {
            "safetyreportid": "2001", "safetyreportversion": "1", "occurcountry": "DE",
            "receiptdate": "20250320", "companynumb": "DE-HOSP-2025-002", "seriousnessdeath": "0",
            "patient": {
                "patientsex": "2", "patientonsetage": "64", "patientonsetageunit": "801",
                "reaction": [{"reactionmeddrapt": "FEBRILE NEUTROPENIA"}, {"reactionmeddrapt": "SEPSIS"}, {"reactionmeddrapt": "NEUTROPENIA"}],
                "drug": [
                    {"medicinalproduct": "VENCLEXTA", "drugcharacterization": "1", "drugstartdate": "20250301", "openfda": {"generic_name": ["VENETOCLAX"]}},
                    {"medicinalproduct": "GAZYVA", "drugcharacterization": "2", "drugstartdate": "20250301", "openfda": {"generic_name": ["OBINUTUZUMAB"]}},
                ],
            },
        },
        {
            "safetyreportid": "2002", "safetyreportversion": "1", "occurcountry": "DE",
            "receiptdate": "20250321", "companynumb": "DE-HOSP-2025-002", "seriousnessdeath": "1",
            "patient": {
                "patientsex": "2", "patientonsetage": "64", "patientonsetageunit": "801",
                "reaction": [{"reactionmeddrapt": "FEBRILE NEUTROPENIA"}],
                "drug": [{"medicinalproduct": "VENCLEXTA", "drugcharacterization": "1", "openfda": {"generic_name": ["VENETOCLAX"]}}],
            },
        },
    ]

    p_fwd = collapse_by_safetyreportid(synthetic_raw, "venetoclax", ("obinutuzumab",))
    p_rev = collapse_by_safetyreportid(_reverse_raw_and_inner(synthetic_raw), "venetoclax", ("obinutuzumab",))
    assert p_fwd == p_rev, "Equal-version / inner patient.drug[] / unrounded-age order-invariance FAILED!"

    reps_fwd, cl_fwd = deduplicate_union_find(p_fwd)
    reps_rev, cl_rev = deduplicate_union_find(list(reversed(p_rev)))
    assert cl_fwd == cl_rev == [["1001", "1002"], ["2001", "2002"]], f"Union-Find COMP101 bridge failed: {cl_fwd}"
    assert reps_fwd[0]["death"] is True and reps_fwd[1]["death"] is True, "Cluster-level logical-OR death failed!"
    assert reps_fwd[0]["span_days"] == 15, f"Total treatment span failed (expected 15d, got {reps_fwd[0]['span_days']})"
    assert reps_fwd[0]["co_overlap_class"] == "both_ends_overlap", "Both-ends overlap classification failed!"
    assert reps_fwd[1]["co_overlap_class"] == "start_only_overlap", "Start-only overlap classification failed!"

    # Test punctuation-normalized sonrotoclax alias ('BGB?11417.') & missing age unit rejection
    sonro_punct = {
        "safetyreportid": "3001", "safetyreportversion": "1", "occurcountry": "AU",
        "receiptdate": "20250401", "patient": {
            "patientsex": "1", "patientonsetage": "65", "patientonsetageunit": "",
            "reaction": [{"reactionmeddrapt": "FEBRILE NEUTROPENIA"}],
            "drug": [{"medicinalproduct": "BGB?11417.", "drugcharacterization": "1", "drugstartdate": "20250301", "drugenddate": "20250315"}],
        },
    }
    sp = parse_raw_faers_record(sonro_punct, "sonrotoclax")
    assert sp is not None and sp["exact_suspect"] is True and sp["span_days"] == 14 and sp["age_y"] is None, "Punctuation alias or missing age-unit check failed!"

    # Test global & page-N truncation guards + log-space Fisher/BH-FDR + Haldane CI
    def mock_bad_global(_url):
        return {"meta": {"results": {"total": 19500000}}, "results": []}
    raised_g = False
    try:
        faers_count("_exists_:safetyreportid", fetcher=mock_bad_global)
    except RuntimeError:
        raised_g = True
    assert raised_g, "faers_count failed to raise RuntimeError on global total>0 with empty results"

    calls = {"n": 0}
    def mock_bad_page_n(_url):
        calls["n"] += 1
        if calls["n"] in (1, 2):
            return {"meta": {"results": {"total": 350}}, "results": [{"safetyreportid": str(900 + calls["n"]), "safetyreportversion": "1", "patient": {"drug": [], "reaction": []}}]}
        return {"meta": {"results": {"total": 350}}, "results": []}
    raised_p = False
    try:
        audit_case_series("mock_test_pageN", "dummy", "venetoclax", max_pages=4, fetcher=mock_bad_page_n)
    except RuntimeError:
        raised_p = True
    assert raised_p, "audit_case_series failed to raise RuntimeError on page-N empty results"

    _, p_std = fisher_exact([[45, 955], [15, 985]], alternative="two-sided")
    lp_std = exact_fisher_two_sided_log10p(45, 955, 15, 985)
    assert abs(lp_std - math.log10(p_std)) < 1e-6
    lp_extreme = exact_fisher_two_sided_log10p(3000, 7000, 200, 19800)
    assert lp_extreme < -500.0 and format_log10_sci(lp_extreme) != "0.0000e+00"
    qs_test = bh_fdr_log10([lp_extreme, lp_std, -0.3])
    assert qs_test[0] < -500.0 and qs_test[0] <= qs_test[1] <= qs_test[2] <= 0.0
    pct0, ror0, lo0, hi0, prr0, ic0 = stats_2x2(0, 50, 100, 10000)
    assert pct0 == 0.0 and 0.0 < lo0 < ror0 < hi0

    print(
        "[PASS] Unit tests verified: COMP101/COMP202 bridge preservation, cluster-level death OR, "
        "unrounded age invariance, punctuation-normalized BGB?11417. alias, total treatment span, "
        "both-ends vs start-only overlap, log-space Fisher/BH-FDR, Haldane CIs & truncation guards."
    )


def audit_indication_exclusions() -> dict:
    """Log exact audited report counts removed by the competing-malignancy exclusion clauses (never claiming zero global co-morbidity)."""
    cll_raw = faers_count(CLL_RAW_IND)
    cll_res = faers_count(CLL_ONLY_IND)
    aml_raw = faers_count(AML_RAW_IND)
    aml_res = faers_count(AML_ONLY_IND)
    cross = faers_count(f"({CLL_ONLY_IND}) AND ({AML_ONLY_IND})")
    assert cross == 0, f"Unexpected overlap between CLL_Only and AML_Only: {cross}"
    info = {
        "cll_raw_mentions": cll_raw,
        "cll_restricted": cll_res,
        "cll_excluded_competing_malignancies": cll_raw - cll_res,
        "aml_raw_mentions": aml_raw,
        "aml_restricted": aml_res,
        "aml_excluded_competing_malignancies": aml_raw - aml_res,
        "cll_aml_mutual_overlap": cross,
    }
    print(f"  [AUDIT] CLL report-level mentions: {cll_raw:,} -> restricted CLL_Only: {cll_res:,} (excluded {cll_raw - cll_res:,} competing hematologic/solid mentions)")
    print(f"  [AUDIT] AML report-level mentions (before APL/competing exclusions): {aml_raw:,} -> restricted non-APL AML_Only: {aml_res:,} (excluded {aml_raw - aml_res:,} APL and competing hematologic/solid mentions)")
    print(f"  [AUDIT] Mutual CLL_Only AND AML_Only overlap: {cross}")
    return info


def audit_case_series(
    series_label: str,
    search_q: str,
    primary_drug_tokens: str | tuple[str, ...],
    max_pages: int = 5,
    co_drug_tokens: tuple[str, ...] | None = None,
    expected_ind_keywords: tuple[str, ...] | None = None,
    fetcher=None,
) -> dict:
    """Download up to max_pages*100 FAERS records with strict page-N guards, Union-Find dedup, cluster-OR severity,
    total treatment span, separated both-ends vs start-only overlap, and residual co-malignancy / dose audits."""
    fetch_fn = fetch_json if fetcher is None else fetcher
    raw_downloaded: list[dict] = []
    total_reported = 0

    for page in range(max_pages):
        skip = page * 100
        url = f"{API_EVENT}?search={urllib.parse.quote(search_q)}&limit=100&skip={skip}"
        d = fetch_fn(url)
        meta_res = d.get("meta", {}).get("results") if isinstance(d, dict) else None
        if not isinstance(meta_res, dict) or not isinstance(meta_res.get("total"), int):
            raise RuntimeError(f"Invalid OpenFDA pagination response for {url}: {str(d)[:200]}")
        total_reported = int(meta_res["total"])
        res = d.get("results")
        if total_reported == 0:
            break
        if not isinstance(res, list):
            raise RuntimeError(f"Invalid OpenFDA results list for {url}: {str(d)[:200]}")
        if not res:
            if skip < min(total_reported, max_pages * 100):
                raise RuntimeError(f"Silent OpenFDA pagination truncation: total={total_reported} > skip={skip} for {url}")
            break
        raw_downloaded.extend(res)
        if skip + 100 >= total_reported:
            break

    raw_recs = collapse_by_safetyreportid(raw_downloaded, primary_drug_tokens, co_drug_tokens, expected_ind_keywords)
    if total_reported > 0 and not raw_recs:
        raise RuntimeError(f"Malformed OpenFDA pagination for {series_label}: total={total_reported} > 0 but 0 records parsed")

    dedup_reps, clusters = deduplicate_union_find(raw_recs)

    # Live order-invariance verification on every real cohort
    raw_recs_rev = collapse_by_safetyreportid(_reverse_raw_and_inner(raw_downloaded), primary_drug_tokens, co_drug_tokens, expected_ind_keywords)
    dedup_rev, clusters_rev = deduplicate_union_find(list(reversed(raw_recs_rev)))
    assert raw_recs == raw_recs_rev, f"Inner patient.drug[] order-invariance violated on {series_label}!"
    assert clusters == clusters_rev and [r["rid"] for r in dedup_reps] == [r["rid"] for r in dedup_rev], f"UF invariance violated on {series_label}!"

    n_raw = len(raw_recs)
    n_dedup = len(dedup_reps)
    n_dups_removed = n_raw - n_dedup
    dup_pct = round(100.0 * n_dups_removed / n_raw, 1) if n_raw else 0.0
    n_multi_clusters = sum(1 for cl in clusters if len(cl) > 1)
    max_cluster = max((len(cl) for cl in clusters), default=0)

    def summarize_group(grp: list[dict]) -> dict:
        n = len(grp)
        spans = [g["span_days"] for g in grp if g["span_days"] is not None]
        max_cs = [g["max_course_days"] for g in grp if g["max_course_days"] is not None]
        rd = [g["rec_days"] for g in grp if g["rec_days"] is not None]
        ov_cls = [g["co_overlap_class"] for g in grp if g["co_overlap_class"] is not None]
        ov_both = sum(1 for x in ov_cls if x == "both_ends_overlap")
        ov_start = sum(1 for x in ov_cls if x == "start_only_overlap")
        ov_disj = sum(1 for x in ov_cls if x == "disjoint_both_ends")
        ov_insuf = sum(1 for x in ov_cls if x == "insufficient_ends")
        ov_both_ends_denom = sum(1 for g in grp if g.get("co_has_both_ends_pair"))
        pt_ctr = Counter(pt for g in grp for pt in g["pts_set"])
        ctry_ctr = Counter(g["country"] or "UNSPECIFIED" for g in grp)
        death_n = sum(g["death"] for g in grp)
        rep_death_n = sum(g.get("rep_death", g["death"]) for g in grp)
        hosp_n = sum(g["hosp"] for g in grp)
        lt_n = sum(g["lt"] for g in grp)
        ind_linked_n = sum(g["index_drug_has_ind"] for g in grp)
        # Mention-level dose audit on primary drug (<=100 mg vs >=350 mg mentions) + entry-specific overlap check
        dose_le100 = sum(1 for g in grp if g["dose_mgs"] and max(g["dose_mgs"]) <= 100.0)
        dose_ge350 = sum(1 for g in grp if g["dose_mgs"] and max(g["dose_mgs"]) >= 350.0)
        dose_ge350_both = sum(
            1 for g in grp if g["dose_mgs"] and max(g["dose_mgs"]) >= 350.0 and g.get("high_dose_overlap_class") == "both_ends_overlap"
        )
        dose_ge350_start = sum(
            1 for g in grp if g["dose_mgs"] and max(g["dose_mgs"]) >= 350.0 and g.get("high_dose_overlap_class") == "start_only_overlap"
        )
        dose_parsed = sum(1 for g in grp if g["dose_mgs"])
        # Audit residual non-qualifying malignancy indications present in downloaded records (incl. rare leukemias)
        mal_kw = ("CARCINOMA", "CANCER", "MELANOMA", "SARCOMA", "MYELOMA", "LYMPHOMA", "MYELODYSPLASTIC", "RICHTER", "MYELOMONOCYTIC", "MYELOFIBROSIS", "LEUKAEMIA", "LEUKEMIA")
        residual_mal = Counter()
        for g in grp:
            for ind in g["all_indications"]:
                il = ind.lower()
                if expected_ind_keywords and any(k in il for k in expected_ind_keywords):
                    continue
                if any(w in ind for w in mal_kw):
                    residual_mal[ind] += 1
        return {
            "n": n,
            "exact_suspect_n": sum(g["exact_suspect"] for g in grp),
            "index_drug_ind_linked_n": ind_linked_n,
            "all_cause_death_cluster_or_n": death_n,
            "all_cause_death_cluster_or_pct": round(100.0 * death_n / n, 1) if n else 0.0,
            "all_cause_death_rep_only_n": rep_death_n,
            "hosp_n": hosp_n,
            "hosp_pct": round(100.0 * hosp_n / n, 1) if n else 0.0,
            "lt_n": lt_n,
            "lt_pct": round(100.0 * lt_n / n, 1) if n else 0.0,
            "explicit_span_n": len(spans),
            "median_treatment_span_days": round(statistics.median(spans), 1) if spans else None,
            "median_max_course_days": round(statistics.median(max_cs), 1) if max_cs else None,
            "receipt_fallback_n": len(rd),
            "median_receipt_days": round(statistics.median(rd), 1) if rd else None,
            "co_overlap_known_n": len(ov_cls),
            "co_overlap_both_ends_n": ov_both,
            "co_overlap_both_ends_denom_n": ov_both_ends_denom,
            "co_overlap_start_only_n": ov_start,
            "co_overlap_disjoint_both_ends_n": ov_disj,
            "co_overlap_insufficient_ends_n": ov_insuf,
            "dose_parsed_n": dose_parsed,
            "dose_le100_n": dose_le100,
            "dose_ge350_n": dose_ge350,
            "dose_ge350_both_ends_overlap_n": dose_ge350_both,
            "dose_ge350_start_only_overlap_n": dose_ge350_start,
            "residual_other_malignancies": dict(residual_mal.most_common(6)),
            "top_countries": dict(ctry_ctr.most_common(5)),
            "top_pts": dict(pt_ctr.most_common(8)),
        }

    s_raw = summarize_group(raw_recs)
    s_ded = summarize_group(dedup_reps)
    print(
        f"  CASE [{series_label:24s}] api={total_reported:5d} | uniq={n_raw:3d} -> UF={n_dedup:3d} "
        f"(-{n_dups_removed} dups, {dup_pct:4.1f}%) | suspect={s_ded['exact_suspect_n']}/{n_dedup} | "
        f"death_OR={s_ded['all_cause_death_cluster_or_n']}/{n_dedup} ({s_ded['all_cause_death_cluster_or_pct']:4.1f}%, rep={s_ded['all_cause_death_rep_only_n']}) | "
        f"hosp={s_ded['hosp_n']}/{n_dedup} ({s_ded['hosp_pct']:4.1f}%) | "
        f"med_span={s_ded['median_treatment_span_days']}d (maxC={s_ded['median_max_course_days']}d, n={s_ded['explicit_span_n']})"
    )
    if co_drug_tokens:
        print(
            f"       -> Overlap (n={s_ded['co_overlap_known_n']}, both_ends_denom={s_ded['co_overlap_both_ends_denom_n']}): "
            f"both_ends={s_ded['co_overlap_both_ends_n']}, start_only={s_ded['co_overlap_start_only_n']}, "
            f"disjoint={s_ded['co_overlap_disjoint_both_ends_n']}, insuff_ends={s_ded['co_overlap_insufficient_ends_n']} | "
            f"Dose mentions: parsed={s_ded['dose_parsed_n']}, <=100mg={s_ded['dose_le100_n']}, >=350mg={s_ded['dose_ge350_n']} "
            f"(>=350mg dated overlap: both={s_ded['dose_ge350_both_ends_overlap_n']}, start_only={s_ded['dose_ge350_start_only_overlap_n']})"
        )
    if expected_ind_keywords:
        print(f"       -> Index-drug ind-linked={s_ded['index_drug_ind_linked_n']}/{n_dedup} | residual_mal={s_ded['residual_other_malignancies']}")
    return {
        "series": series_label,
        "api_total": total_reported,
        "unique_safetyreportid_n": n_raw,
        "uf_dedup_n": n_dedup,
        "probable_dups_removed": n_dups_removed,
        "probable_dup_pct": dup_pct,
        "multi_case_clusters": n_multi_clusters,
        "max_cluster_size": max_cluster,
        "raw_stats": s_raw,
        "dedup_stats": s_ded,
    }


_SPL_VERSION_RE = re.compile(r'<versionNumber[^>]*\bvalue="([^"]+)"')


def _extract_spl_xml_version(xml_path: Path) -> str | None:
    """Read the SPL <versionNumber value="..."/> header from a cached DailyMed XML file."""
    try:
        head = xml_path.read_text(encoding="utf-8", errors="ignore")[:8192]
    except OSError:
        return None
    m = _SPL_VERSION_RE.search(head)
    return m.group(1).strip() if m else None


def fetch_fda_labels() -> dict:
    """Pull full untruncated 2026 FDA SPL XMLs via NIH DailyMed v2 REST API (including BEQALZI / sonrotoclax).
    Caches by (brand, set_id) AND verifies cached XML <versionNumber> matches SPL metadata spl_version."""
    brands = ["VENCLEXTA", "BEQALZI", "BRUKINSA", "CALQUENCE", "IMBRUVICA", "JAYPIRCA", "GAZYVA"]
    labels = {}
    for b in brands:
        meta_url = f"https://dailymed.nlm.nih.gov/dailymed/services/v2/spls.json?drug_name={urllib.parse.quote(b)}&pagesize=3"
        meta_cache = CACHE_DIR / f"dailymed_meta_{b.lower()}.json"
        data = None
        try:
            req = urllib.request.Request(meta_url, headers={"User-Agent": "jmbailey-bio-bcl2/1.0"})
            with urllib.request.urlopen(req, timeout=25, context=SSL_CTX) as r:
                data = json.loads(r.read().decode("utf-8")).get("data") or []
            if data:
                meta_cache.write_text(json.dumps(data, indent=2), encoding="utf-8")
        except Exception as e:
            if meta_cache.exists():
                data = json.loads(meta_cache.read_text(encoding="utf-8"))
            else:
                raise RuntimeError(f"DailyMed SPL metadata fetch failed for required brand {b}: {e}") from e
        if not data:
            raise RuntimeError(f"No DailyMed SPL record returned for required brand {b}")
        best = data[0]
        sid = best["setid"]
        expected_ver = str(best.get("spl_version")) if best.get("spl_version") is not None else None
        xml_p = CACHE_DIR / f"dailymed_{b.lower()}_{sid}.xml"
        cached_ver = _extract_spl_xml_version(xml_p) if xml_p.exists() else None
        need_fetch = (not xml_p.exists()) or (expected_ver is not None and cached_ver != expected_ver)
        if need_fetch:
            xreq = urllib.request.Request(
                f"https://dailymed.nlm.nih.gov/dailymed/services/v2/spls/{sid}.xml",
                headers={"User-Agent": "jmbailey-bio-bcl2/1.0"},
            )
            with urllib.request.urlopen(xreq, timeout=30, context=SSL_CTX) as xr:
                xml_p.write_bytes(xr.read())
            cached_ver = _extract_spl_xml_version(xml_p)
            if expected_ver is not None and cached_ver != expected_ver:
                raise RuntimeError(
                    f"DailyMed SPL XML version mismatch for {b} ({sid}): metadata={expected_ver}, xml={cached_ver}"
                )
        labels[b] = {
            "set_id": sid,
            "spl_version": expected_ver,
            "xml_version": cached_ver,
            "published_date": best.get("published_date"),
            "title": best.get("title"),
            "xml_bytes": xml_p.stat().st_size,
        }
        print(
            f"  LABEL [{b:10s}] v{cached_ver} published={best.get('published_date')} "
            f"set_id={sid} ({xml_p.stat().st_size:,} B)"
        )
    return labels


def main():
    verify_order_invariance_and_guards()

    print("\n=== INDICATION RESTRICTION & AUDITED EXCLUSION COUNTS ===")
    ind_audit = audit_indication_exclusions()

    all_rows: list[dict] = []
    core_aes = [k for k in AE_CLUSTERS if k != "Invasive_Fungal_Only"]
    global_ae_backup = dict(AE_CLUSTERS)
    AE_CLUSTERS.clear()
    for k in core_aes:
        AE_CLUSTERS[k] = global_ae_backup[k]

    all_rows.extend(run_cohort("Global", "", DRUGS))
    cll_drugs = [d for d in DRUGS if d[0] in ("venetoclax", "sonrotoclax", "ibrutinib", "acalabrutinib", "zanubrutinib", "pirtobrutinib", "obinutuzumab")]
    all_rows.extend(run_cohort("CLL_Only", CLL_ONLY_IND, cll_drugs))
    aml_drugs = [d for d in DRUGS if d[0] in ("venetoclax", "azacitidine", "sonrotoclax", "navitoclax")]
    all_rows.extend(run_cohort("AML_Only", AML_ONLY_IND, aml_drugs))

    AE_CLUSTERS["Invasive_Fungal_Only"] = global_ae_backup["Invasive_Fungal_Only"]

    print("\n=== STRICTLY DISJOINT STRATIFIED FISHER EXACT CONTRASTS & DDIs ===")
    ven_s = f'({DRUG_Q["venetoclax"]} AND patient.drug.drugcharacterization:1)'
    aza_s = f'({DRUG_Q["azacitidine"]} AND patient.drug.drugcharacterization:1)'
    ibr_s = f'({DRUG_Q["ibrutinib"]} AND patient.drug.drugcharacterization:1)'
    aca_s = f'({DRUG_Q["acalabrutinib"]} AND patient.drug.drugcharacterization:1)'
    zan_s = f'({DRUG_Q["zanubrutinib"]} AND patient.drug.drugcharacterization:1)'

    ddi_specs = [
        # A. CLL vs AML indication divergence within Venetoclax
        ("CLL_vs_AML", "Ven_CLL_Only", "Ven_AML_Only", "Tumor_Lysis_Syndrome",
         f"({CLL_ONLY_IND}) AND {ven_s}", f"({AML_ONLY_IND}) AND {ven_s}"),
        ("CLL_vs_AML", "Ven_CLL_Only", "Ven_AML_Only", "Febrile_Neutropenia",
         f"({CLL_ONLY_IND}) AND {ven_s}", f"({AML_ONLY_IND}) AND {ven_s}"),
        ("CLL_vs_AML", "Ven_CLL_Only", "Ven_AML_Only", "Sepsis_Opportunistic_Fungal",
         f"({CLL_ONLY_IND}) AND {ven_s}", f"({AML_ONLY_IND}) AND {ven_s}"),
        ("CLL_vs_AML", "Ven_CLL_Only", "Ven_AML_Only", "Thrombocytopenia",
         f"({CLL_ONLY_IND}) AND {ven_s}", f"({AML_ONLY_IND}) AND {ven_s}"),

        # B. AML_Only Venetoclax + Strong/Moderate CYP3A4i Azoles (strictly mutually exclusive single-azole arms!)
        ("AML_Only", "Ven+StrongCYP3A4i_Azole", "Ven_NoAzole", "Febrile_Neutropenia",
         f"({AML_ONLY_IND}) AND {ven_s} AND {STRONG_AZOLE_Q}",
         f"({AML_ONLY_IND}) AND {ven_s} AND NOT {ANY_AZOLE_Q}"),
        ("AML_Only", "Ven+StrongCYP3A4i_Azole", "Ven_NoAzole", "Severe_Cytopenias",
         f"({AML_ONLY_IND}) AND {ven_s} AND {STRONG_AZOLE_Q}",
         f"({AML_ONLY_IND}) AND {ven_s} AND NOT {ANY_AZOLE_Q}"),
        ("AML_Only", "Ven+StrongCYP3A4i_Azole", "Ven_NoAzole", "Tumor_Lysis_Syndrome",
         f"({AML_ONLY_IND}) AND {ven_s} AND {STRONG_AZOLE_Q}",
         f"({AML_ONLY_IND}) AND {ven_s} AND NOT {ANY_AZOLE_Q}"),
        ("AML_Only", "Ven+StrongCYP3A4i_Azole", "Ven_NoAzole", "Invasive_Fungal_Only",
         f"({AML_ONLY_IND}) AND {ven_s} AND {STRONG_AZOLE_Q}",
         f"({AML_ONLY_IND}) AND {ven_s} AND NOT {ANY_AZOLE_Q}"),
        ("AML_Only", "Ven+Posaconazole", "Ven_NoAzole", "Febrile_Neutropenia",
         f"({AML_ONLY_IND}) AND {ven_s} AND ({POSA_Q}) AND NOT ({VORI_Q} OR {ITRA_Q} OR {FLUCO_Q})",
         f"({AML_ONLY_IND}) AND {ven_s} AND NOT {ANY_AZOLE_Q}"),
        ("AML_Only", "Ven+Voriconazole", "Ven_NoAzole", "Febrile_Neutropenia",
         f"({AML_ONLY_IND}) AND {ven_s} AND ({VORI_Q}) AND NOT ({POSA_Q} OR {ITRA_Q} OR {FLUCO_Q})",
         f"({AML_ONLY_IND}) AND {ven_s} AND NOT {ANY_AZOLE_Q}"),
        ("AML_Only", "Ven+Fluconazole_Mod", "Ven_NoAzole", "Febrile_Neutropenia",
         f"({AML_ONLY_IND}) AND {ven_s} AND ({FLUCO_Q}) AND NOT {STRONG_AZOLE_Q}",
         f"({AML_ONLY_IND}) AND {ven_s} AND NOT {ANY_AZOLE_Q}"),

        # C. AML_Only Venetoclax+Azacitidine vs Disjoint Azacitidine (excluding Venetoclax)
        ("AML_Only", "Ven+Azacitidine", "Azacitidine_NoVen", "Febrile_Neutropenia",
         f"({AML_ONLY_IND}) AND {ven_s} AND ({DRUG_Q['azacitidine']})",
         f"({AML_ONLY_IND}) AND {aza_s} AND NOT ({DRUG_Q['venetoclax']})"),
        ("AML_Only", "Ven+Azacitidine", "Azacitidine_NoVen", "Severe_Cytopenias",
         f"({AML_ONLY_IND}) AND {ven_s} AND ({DRUG_Q['azacitidine']})",
         f"({AML_ONLY_IND}) AND {aza_s} AND NOT ({DRUG_Q['venetoclax']})"),
        ("AML_Only", "Ven+Azacitidine", "Azacitidine_NoVen", "Tumor_Lysis_Syndrome",
         f"({AML_ONLY_IND}) AND {ven_s} AND ({DRUG_Q['azacitidine']})",
         f"({AML_ONLY_IND}) AND {aza_s} AND NOT ({DRUG_Q['venetoclax']})"),
        ("AML_Only", "Ven+Azacitidine", "Azacitidine_NoVen", "Sepsis_Opportunistic_Fungal",
         f"({AML_ONLY_IND}) AND {ven_s} AND ({DRUG_Q['azacitidine']})",
         f"({AML_ONLY_IND}) AND {aza_s} AND NOT ({DRUG_Q['venetoclax']})"),

        # D. CLL_Only Disjoint Venetoclax+Obinutuzumab vs Venetoclax+Ibrutinib vs Venetoclax+2G-BTKi
        ("CLL_Only", "Ven+Obinutuzumab", "Ven+Ibrutinib", "Tumor_Lysis_Syndrome",
         f"({CLL_ONLY_IND}) AND {ven_s} AND ({DRUG_Q['obinutuzumab']}) AND NOT ({ANY_BTKI_Q})",
         f"({CLL_ONLY_IND}) AND {ven_s} AND ({DRUG_Q['ibrutinib']}) AND NOT ({DRUG_Q['obinutuzumab']})"),
        ("CLL_Only", "Ven+Obinutuzumab", "Ven+Ibrutinib", "Febrile_Neutropenia",
         f"({CLL_ONLY_IND}) AND {ven_s} AND ({DRUG_Q['obinutuzumab']}) AND NOT ({ANY_BTKI_Q})",
         f"({CLL_ONLY_IND}) AND {ven_s} AND ({DRUG_Q['ibrutinib']}) AND NOT ({DRUG_Q['obinutuzumab']})"),
        ("CLL_Only", "Ven+Ibrutinib", "Ven+Obinutuzumab", "Atrial_Fibrillation",
         f"({CLL_ONLY_IND}) AND {ven_s} AND ({DRUG_Q['ibrutinib']}) AND NOT ({DRUG_Q['obinutuzumab']})",
         f"({CLL_ONLY_IND}) AND {ven_s} AND ({DRUG_Q['obinutuzumab']}) AND NOT ({ANY_BTKI_Q})"),
        ("CLL_Only", "Ven+Ibrutinib", "Ven+Obinutuzumab", "Major_Hemorrhage",
         f"({CLL_ONLY_IND}) AND {ven_s} AND ({DRUG_Q['ibrutinib']}) AND NOT ({DRUG_Q['obinutuzumab']})",
         f"({CLL_ONLY_IND}) AND {ven_s} AND ({DRUG_Q['obinutuzumab']}) AND NOT ({ANY_BTKI_Q})"),
        ("CLL_Only", "Ven+Ibrutinib", "Ven+Acala_or_Zanu", "Atrial_Fibrillation",
         f"({CLL_ONLY_IND}) AND {ven_s} AND ({DRUG_Q['ibrutinib']}) AND NOT ({DRUG_Q['acalabrutinib']} OR {DRUG_Q['zanubrutinib']})",
         f"({CLL_ONLY_IND}) AND {ven_s} AND ({DRUG_Q['acalabrutinib']} OR {DRUG_Q['zanubrutinib']}) AND NOT ({DRUG_Q['ibrutinib']})"),

        # E. CLL_Only Disjoint Venetoclax (No BTKi) vs BTKi (No Ven)
        ("CLL_Only", "Ven_NoBTKi", "Ibrutinib_NoVen", "Tumor_Lysis_Syndrome",
         f"({CLL_ONLY_IND}) AND {ven_s} AND NOT ({ANY_BTKI_Q})",
         f"({CLL_ONLY_IND}) AND {ibr_s} AND NOT ({DRUG_Q['venetoclax']})"),
        ("CLL_Only", "Ibrutinib_NoVen", "Ven_NoBTKi", "Atrial_Fibrillation",
         f"({CLL_ONLY_IND}) AND {ibr_s} AND NOT ({DRUG_Q['venetoclax']})",
         f"({CLL_ONLY_IND}) AND {ven_s} AND NOT ({ANY_BTKI_Q})"),
        ("CLL_Only", "Acalabrutinib_NoVen", "Ven_NoBTKi", "Atrial_Fibrillation",
         f"({CLL_ONLY_IND}) AND {aca_s} AND NOT ({DRUG_Q['venetoclax']})",
         f"({CLL_ONLY_IND}) AND {ven_s} AND NOT ({ANY_BTKI_Q})"),
        ("CLL_Only", "Zanubrutinib_NoVen", "Ven_NoBTKi", "Atrial_Fibrillation",
         f"({CLL_ONLY_IND}) AND {zan_s} AND NOT ({DRUG_Q['venetoclax']})",
         f"({CLL_ONLY_IND}) AND {ven_s} AND NOT ({ANY_BTKI_Q})"),

        # F. Global Platelet Selectivity Benchmark: Navitoclax vs Venetoclax & Sonrotoclax vs Venetoclax (disjoint)
        ("Global", "Navitoclax_NoVen", "Venetoclax_NoNavi", "Thrombocytopenia",
         f"({DRUG_Q['navitoclax']} AND patient.drug.drugcharacterization:1) AND NOT ({DRUG_Q['venetoclax']})",
         f"{ven_s} AND NOT ({DRUG_Q['navitoclax']})"),
        ("Global", "Sonrotoclax_NoVen", "Venetoclax_NoSonro", "Thrombocytopenia",
         f"({DRUG_Q['sonrotoclax']} AND patient.drug.drugcharacterization:1) AND NOT ({DRUG_Q['venetoclax']})",
         f"{ven_s} AND NOT ({DRUG_Q['sonrotoclax']})"),
    ]

    ddi_rows: list[dict] = []
    ddi_log10_ps: list[tuple[int, float]] = []
    for idx_d, spec in enumerate(ddi_specs):
        row, lp = fisher_ddi(*spec)
        ddi_rows.append(row)
        if lp is not None:
            ddi_log10_ps.append((idx_d, lp))

    log10_qs = bh_fdr_log10([lp for _, lp in ddi_log10_ps])
    thresh_log10 = math.log10(0.05)
    for (idx_d, lp), lq in zip(ddi_log10_ps, log10_qs):
        ddi_rows[idx_d]["fisher_q"] = format_log10_sci(lq)
        if lq < thresh_log10:
            ddi_rows[idx_d]["signal"] = "FDR_SIGNIFICANT"
        elif lp < thresh_log10:
            ddi_rows[idx_d]["signal"] = "NOMINAL_ONLY"
        else:
            ddi_rows[idx_d]["signal"] = "NS"
    all_rows.extend(ddi_rows)

    print(f"  [BH-FDR] Adjusted {len(ddi_log10_ps)} disjoint DDI Fisher tests: "
          f"{sum(1 for r in ddi_rows if r['signal'] == 'FDR_SIGNIFICANT')} FDR_SIGNIFICANT (q<0.05), "
          f"{sum(1 for r in ddi_rows if r['signal'] == 'NOMINAL_ONLY')} NOMINAL_ONLY.")

    print("\n=== CASE-LEVEL UNION-FIND DUPLICATE FORENSICS, CLUSTER-OR SEVERITY & TREATMENT SPAN ===")
    cll_kws = ("chronic lymphocytic", "small lymphocytic")
    aml_kws = ("acute myeloid", "acute myelogenous", "acute monocytic", "acute myelomonocytic")
    case_audits = [
        audit_case_series(
            "Ven_CLL_TLS",
            f"({CLL_ONLY_IND}) AND {ven_s} AND ({ae_expr(AE_CLUSTERS['Tumor_Lysis_Syndrome'])})",
            DRUG_ALIASES["venetoclax"], max_pages=3, expected_ind_keywords=cll_kws,
        ),
        audit_case_series(
            "Ven_AML_TLS",
            f"({AML_ONLY_IND}) AND {ven_s} AND ({ae_expr(AE_CLUSTERS['Tumor_Lysis_Syndrome'])})",
            DRUG_ALIASES["venetoclax"], max_pages=3, expected_ind_keywords=aml_kws,
        ),
        audit_case_series(
            "Ven_AML_FebNeutropenia",
            f"({AML_ONLY_IND}) AND {ven_s} AND ({ae_expr(AE_CLUSTERS['Febrile_Neutropenia'])})",
            DRUG_ALIASES["venetoclax"], max_pages=3, expected_ind_keywords=aml_kws,
        ),
        audit_case_series(
            "Ven_AML_StrongAzole_FN",
            f"({AML_ONLY_IND}) AND {ven_s} AND {STRONG_AZOLE_Q} AND ({ae_expr(AE_CLUSTERS['Febrile_Neutropenia'])})",
            DRUG_ALIASES["venetoclax"], max_pages=3,
            co_drug_tokens=("posaconazole", "voriconazole", "itraconazole"),
            expected_ind_keywords=aml_kws,
        ),
        audit_case_series(
            "Sonrotoclax_All_Census",
            f"({DRUG_Q['sonrotoclax']} AND patient.drug.drugcharacterization:1)",
            DRUG_ALIASES["sonrotoclax"], max_pages=2,
        ),
        audit_case_series(
            "Navitoclax_All_Census",
            f"({DRUG_Q['navitoclax']} AND patient.drug.drugcharacterization:1)",
            DRUG_ALIASES["navitoclax"], max_pages=3,
        ),
    ]
    for ca in case_audits:
        ds = ca["dedup_stats"]
        all_rows.append({
            "section": "case_audit_uf_dedup",
            "cohort": ca["series"],
            "drug": ca["series"].split("_")[0].lower(),
            "comparator": f"UF_dups_removed={ca['probable_dups_removed']}/{ca['unique_safetyreportid_n']}({ca['probable_dup_pct']}%)",
            "ae": (
                f"clusters={ca['multi_case_clusters']};max={ca['max_cluster_size']};"
                f"med_span={ds['median_treatment_span_days']}d(n={ds['explicit_span_n']});"
                f"ov_both={ds['co_overlap_both_ends_n']};ov_start={ds['co_overlap_start_only_n']}/{ds['co_overlap_known_n']}"
            ),
            "a": ds["all_cause_death_cluster_or_n"],
            "n_drug": ca["uf_dedup_n"],
            "n_ae_or_comp_a": ds["hosp_n"],
            "n_cohort_or_comp_n": ca["api_total"],
            "pct": ds["all_cause_death_cluster_or_pct"],
            "comp_pct": ds["hosp_pct"],
            "ror_or_or": ds["lt_n"],
            "ci_lo": ds["lt_pct"],
            "ci_hi": ca["unique_safetyreportid_n"],
            "prr": ds["exact_suspect_n"],
            "ic025": ds["all_cause_death_rep_only_n"],
            "fisher_p": "",
            "fisher_q": "",
            "signal": "UF_CLUSTER_OR_VERIFIED",
        })

    (CACHE_DIR / "case_audits_summary.json").write_text(
        json.dumps({"openfda_last_updated": sorted(_LAST_UPDATED_DATES), "indication_audit": ind_audit, "case_audits": case_audits}, indent=2, default=str),
        encoding="utf-8",
    )

    print(f"\nOpenFDA meta.last_updated observed: {sorted(_LAST_UPDATED_DATES)}")
    print("\n=== FETCHING FULL 2026 FDA SPL LABELS (INCL. BEQALZI) ===")
    lbls = fetch_fda_labels()
    (CACHE_DIR / "labels_meta.json").write_text(json.dumps(lbls, indent=2), encoding="utf-8")

    out_csv = BASE_DIR / "faers_bcl2_results.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)
    print(f"\nWrote {len(all_rows)} rows to {out_csv.name}")


if __name__ == "__main__":
    main()
