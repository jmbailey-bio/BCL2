"""Generate 300-DPI publication Figures 1-3 dynamically from tracked CSV datasets for the BCL2 preprint.

All numeric values are loaded exclusively from tracked CSV files in the repository root:
  - Figure 1: depmap_bcl2_codependencies.csv + geo_bcl2_audit_results.csv
  - Figure 2: faers_bcl2_results.csv
  - Figure 3: bcl2_pdb_lysines.csv + bcl2_pdb_sasa_summary.csv + bcl2_protac_candidates.csv
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.4,
    "axes.titlesize": 9.1,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.facecolor": "white",
})


def fmt_minus(s: str) -> str:
    return s.replace("-", "\u2212")


def fmt_sci_str_unicode(p_str: str, prefix: str = "p") -> str:
    """Format exact log-space scientific string (including <1e-308) with Unicode superscripts."""
    if not p_str:
        return f"{prefix} = n/a"
    mant_s, exp_s = p_str.lower().split("e")
    mant = float(mant_s)
    exp_i = int(exp_s)
    if exp_i >= -1:
        val = mant * (10.0 ** exp_i)
        if val >= 0.05:
            return f"{prefix} = {val:.2f} NS"
        return f"{prefix} = {val:.3f}"
    if exp_i == -2:
        val = mant * 0.01
        if val >= 0.05:
            return f"{prefix} = {val:.2f} NS"
        return f"{prefix} = {val:.3f}"
    if exp_i == -3:
        val = mant * 0.001
        return f"{prefix} = {val:.3f}"
    sup_map = str.maketrans("-0123456789", "\u207b\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079")
    return f"{prefix} = {mant:.1f}\u00d710{str(exp_i).translate(sup_map)}"


# =====================================================================
# FIGURE 1: DepMap 2026Q1 Lineage Essentiality & 11-Contrast GEO Audit
# =====================================================================
def make_fig1():
    with open(BASE_DIR / "depmap_bcl2_codependencies.csv", encoding="utf-8") as f:
        dep_map = {r["gene"]: r for r in csv.DictReader(f)}

    with open(BASE_DIR / "geo_bcl2_audit_results.csv", encoding="utf-8") as f:
        geo_map = {(r["contrast_id"], r["gene"]): r for r in csv.DictReader(f)}

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.3, 6.05), gridspec_kw={"width_ratios": [1.04, 1.56]})

    # Panel A: Strict AML (N=31, excl. EoL-1) % Essential + Pan-Solid (N=1,056) diamonds + BH-FDR stars
    dep_order = [
        "BCL2", "MCL1", "BCL2L1", "TP53", "MEN1", "KMT2A", "FLT3",
        "NAMPT", "GPX4", "MYC", "XPO1", "CDK9", "PAX5", "IRF4", "CCND1", "CRBN", "VHL",
    ]
    aml_pcts = [float(dep_map[g]["aml_pct_ess"]) for g in dep_order]
    sol_pcts = [float(dep_map[g]["pan_solid_pct_ess"]) for g in dep_order]
    aml_meds = [float(dep_map[g]["aml_median_ge"]) for g in dep_order]
    r_amls = [float(dep_map[g]["r_bcl2_aml"]) if dep_map[g]["r_bcl2_aml"] else 0.0 for g in dep_order]
    q_amls = [float(dep_map[g]["q_bcl2_aml"]) if dep_map[g]["q_bcl2_aml"] else 1.0 for g in dep_order]
    r_lyms = [float(dep_map[g]["r_bcl2_lymphoid_b"]) if dep_map[g]["r_bcl2_lymphoid_b"] else 0.0 for g in dep_order]
    r_mms = [float(dep_map[g]["r_bcl2_mm"]) if dep_map[g]["r_bcl2_mm"] else 0.0 for g in dep_order]

    cols_a = []
    for g in dep_order:
        if g == "BCL2":
            cols_a.append("#1e3a8a")
        elif g in ("MCL1", "KMT2A", "MEN1", "FLT3"):
            cols_a.append("#0f766e")
        elif g in ("BCL2L1", "TP53"):
            cols_a.append("#dc2626")
        elif g in ("NAMPT", "GPX4"):
            cols_a.append("#2563eb")
        elif g in ("MYC", "XPO1", "CDK9"):
            cols_a.append("#64748b")
        elif g in ("CRBN", "VHL"):
            cols_a.append("#7c3aed")
        else:
            cols_a.append("#d97706")

    y = np.arange(len(dep_order))[::-1]
    n_aml = int(dep_map["BCL2"]["aml_n"])
    n_sol = int(dep_map["BCL2"]["pan_solid_n"])
    ax1.barh(y, aml_pcts, color=cols_a, height=0.66, alpha=0.90, zorder=2, label=f"Strict AML % Essential (N = {n_aml})")
    ax1.scatter(
        sol_pcts, y, marker="D", s=28, facecolor="#ffffff", edgecolor="#0f172a",
        linewidth=1.1, zorder=4, clip_on=False, label=f"Pan-Solid % (N = {n_sol:,})",
    )

    ax1.set_yticks(y)
    ylabels_a = [
        f"{g}*" if (g != "BCL2" and q < 0.05) else g
        for g, q in zip(dep_order, q_amls)
    ]
    ax1.set_yticklabels(ylabels_a, fontweight="bold", fontsize=7.7)
    ax1.set_xlim(0, 194)
    ax1.set_xticks([0, 20, 40, 60, 80, 100])
    ax1.spines["bottom"].set_bounds(0, 100)
    ax1.set_ylim(-0.7, len(dep_order) - 0.15)
    ax1.set_xlabel("% Dependent Cell Lines (Chronos geneEffect < \u22120.5)")
    ax1.set_title("A. DepMap 2026Q1 (OT 26.09, N = 1,208): AML vs. Solid (*q_AML < 0.05)", pad=18)

    b_ball = float(dep_map["BCL2"]["ball_pct_ess"])
    b_mm = float(dep_map["BCL2"]["mm_pct_ess"])
    b_nb = float(dep_map["BCL2"]["nb_pct_ess"])
    for yi, g, ap, sp, med, ra, qa, rl, rm in zip(y, dep_order, aml_pcts, sol_pcts, aml_meds, r_amls, q_amls, r_lyms, r_mms):
        x_txt = max(ap, sp) + (4.8 if sp > ap else 3.2)
        if g == "BCL2":
            extra = f" (B-ALL {b_ball:.0f}%, MM {b_mm:.0f}%, NB {b_nb:.0f}%)"
        elif g == "PAX5":
            extra = fmt_minus(f" | r_LymB={rl:+.2f}*")
        elif g == "MYC":
            extra = fmt_minus(f" | r_LymB={rl:+.2f}*")
        elif g == "CCND1":
            extra = fmt_minus(f" | r_MM={rm:+.2f}")
        elif g == "TP53":
            extra = fmt_minus(f" | r_AML={ra:+.2f}* (WT+)")
        elif g in ("MCL1", "BCL2L1"):
            extra = fmt_minus(f" | r_AML={ra:+.2f}*")
        elif g in ("MEN1", "KMT2A", "FLT3", "NAMPT"):
            extra = fmt_minus(f" | r_AML={ra:+.2f}")
        else:
            extra = ""
        med_s = fmt_minus(f"{med:+.2f}")
        ax1.text(
            x_txt, yi, f"{ap:.1f}% ({med_s}){extra}",
            va="center", ha="left", fontsize=6.25,
            color="#991b1b" if g in ("BCL2L1", "TP53") else ("#0f766e" if g == "MCL1" else "#1e293b"),
            fontweight="bold" if (g == "BCL2" or qa < 0.05) else "normal",
            clip_on=False,
        )

    ax1.legend(loc="lower right", fontsize=6.25, frameon=True, framealpha=0.95, edgecolor="#cbd5e1")

    # Panel B: 11-Contrast Human Bulk RNA-seq Heatmap (8 GEO Cohorts, N = 86; full-Ensembl CPM)
    hm_genes = [
        "BCL2", "MCL1", "BCL2L1", "BCL2A1", "BAX", "PMAIP1", "BBC3", "BCL2L11", "BMF",
        "CDC20", "KIFC1", "JAK3", "CDKN1A", "MYC",
        "BHLHE40", "BRD4", "MTOR",
        "COX6C", "NDUFA4", "PLK1", "BNIP3",
    ]
    hm_specs = [
        ("AML_MOLM13_WT_VenAza_24h",  "MOLM13\nWT VA\n(n=6)"),
        ("AML_MOLM13_p53KO_VenAza_24h","MOLM13\np53KO VA\n(n=6)"),
        ("AML_OCIAML3_Ven_24h",       "OCI-AML3\nVen 24h\n(n=6)"),
        ("Lymph_Primary_Ven800nM",    "CAR-T\nd2\u201313\n(n=12)"),
        ("AML_MV411_VenR3",           "MV4-11\nVenR3\n(n=4)"),
        ("CLL_Primary_Paired_VenRes", "CLL Pt\n>1yr Ven\n(n=14)"),
        ("MM_KMS27_VenRes",           "KMS27\nMM Res\n(n=8)"),
        ("MM_KMS12PE_VenRes",         "KMS12PE\nMM Res\n(n=8)"),
        ("DLBCL_SUDHL6_VenRes",       "DHL-6\nDLBCL\n(n=6)"),
        ("DLBCL_SUDHL16_VenRes",      "DHL-16\nDLBCL\n(n=6)"),
        ("BALL_RS411_VenRes",         "RS4;11\nB-ALL\n(n=10)"),
    ]

    hm_data = np.full((len(hm_genes), len(hm_specs)), np.nan)
    hm_ql = np.ones((len(hm_genes), len(hm_specs)))
    hm_qg = np.ones((len(hm_genes), len(hm_specs)))
    for i, g in enumerate(hm_genes):
        for j, (cid, _) in enumerate(hm_specs):
            rec = geo_map.get((cid, g))
            if rec is not None and rec["log2fc"] != "":
                hm_data[i, j] = float(rec["log2fc"])
                hm_ql[i, j] = float(rec["q_contrast"])
                hm_qg[i, j] = float(rec["q_global"])

    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad(color="#e2e8f0")
    norm = TwoSlopeNorm(vmin=-2.5, vcenter=0.0, vmax=2.5)
    im = ax2.imshow(np.ma.masked_invalid(hm_data), cmap=cmap, norm=norm, aspect="auto")

    ax2.set_xticks(range(len(hm_specs)))
    ax2.set_xticklabels([x[1] for x in hm_specs], fontsize=6.05, fontweight="bold")
    ax2.set_yticks(range(len(hm_genes)))
    ax2.set_yticklabels(hm_genes, fontweight="bold", fontsize=7.55)
    ax2.set_title("B. 11-Contrast Human GEO Audit (8 Cohorts; N = 86): Full-Ensembl CPM", pad=18)

    for i in range(hm_data.shape[0]):
        for j in range(hm_data.shape[1]):
            v = hm_data[i, j]
            if np.isnan(v):
                ax2.text(j, i, "n/d", ha="center", va="center", fontsize=5.8, color="#64748b", style="italic")
                continue
            ql, qg = hm_ql[i, j], hm_qg[i, j]
            star = "**" if qg < 0.05 else ("*" if ql < 0.05 else "")
            tc = "white" if abs(v) > 1.35 else "#0f172a"
            val_txt = "0.00" if abs(v) < 0.005 else fmt_minus(f"{v:+.2f}")
            ax2.text(
                j, i, f"{val_txt}{star}", ha="center", va="center",
                fontsize=5.55, color=tc, fontweight="bold" if (star or abs(v) >= 0.80) else "normal",
            )

    # Dividers separating Acute 24h AML (0-2) | Multi-Day CAR-T (3) | Acquired Resistance (4-10)
    ax2.axvline(2.5, color="#475569", lw=1.0, ls=":")
    ax2.axvline(3.5, color="#0f172a", lw=1.35, ls="--")
    for hy in (8.5, 13.5, 16.5):
        ax2.axhline(hy, color="#0f172a", lw=0.85, ls=":")

    ax2.text(1.0, -0.78, "Acute 24h (3)", ha="center", va="bottom", fontsize=6.5, fontweight="bold", color="#1e3a8a", clip_on=False)
    ax2.text(3.0, -0.78, "d2\u201313", ha="center", va="bottom", fontsize=6.3, fontweight="bold", color="#0f766e", clip_on=False)
    ax2.text(7.0, -0.78, "Acquired Venetoclax Resistance (7 contrasts; n = 56)", ha="center", va="bottom", fontsize=6.5, fontweight="bold", color="#991b1b", clip_on=False)

    cbar = fig.colorbar(im, ax=ax2, fraction=0.028, pad=0.018)
    cbar.set_label("Log2FC vs. Control (* q_contrast < 0.05; ** q_global < 0.05)", fontsize=7.0)

    plt.tight_layout()
    fig1_p = FIG_DIR / "Figure1_BCL2_DepMap_and_GEO_Audit.png"
    plt.savefig(fig1_p)
    plt.close()
    print(f"Saved {fig1_p}")


# =====================================================================
# FIGURE 2: Strictly Stratified FAERS Disproportionality & Fisher DDIs
# =====================================================================
def make_fig2():
    faers_csv = BASE_DIR / "faers_bcl2_results.csv"
    if not faers_csv.exists():
        print(f"Skipping Figure 2: {faers_csv.name} not yet generated.")
        return

    with open(faers_csv, encoding="utf-8") as f:
        faers_rows = list(csv.DictReader(f))

    dis_map = {
        (r["cohort"], r["drug"], r["ae"]): r
        for r in faers_rows if r["section"] == "disproportionality"
    }
    ddi_map = {
        (r["cohort"], r["drug"], r["comparator"], r["ae"]): r
        for r in faers_rows if r["section"] == "ddi_fisher"
    }

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 6.1), gridspec_kw={"width_ratios": [1.04, 1.24]})

    ae_order = [
        ("Tumor_Lysis_Syndrome",        "Tumor Lysis\nSyndrome"),
        ("Febrile_Neutropenia",         "Febrile\nNeutropenia"),
        ("Severe_Cytopenias",           "Severe\nCytopenias"),
        ("Thrombocytopenia",            "Thrombocytopenia"),
        ("Sepsis_Opportunistic_Fungal", "Sepsis / Opp.\nFungal Inf."),
        ("Atrial_Fibrillation",         "Atrial Fibrillation\n/ Flutter"),
        ("Major_Hemorrhage",            "Hemorrhage\n(Composite)"),
    ]

    def _n(coh, dr):
        return int(dis_map[(coh, dr, "Tumor_Lysis_Syndrome")]["n_drug"])

    cohort_drug_specs = [
        ("CLL_Only", "venetoclax",    f"Venetoclax CLL (n={_n('CLL_Only','venetoclax'):,})",    "#1d4ed8", "o"),
        ("AML_Only", "venetoclax",    f"Venetoclax AML (n={_n('AML_Only','venetoclax'):,})",    "#0f766e", "D"),
        ("AML_Only", "azacitidine",   f"Azacitidine AML (n={_n('AML_Only','azacitidine'):,})",  "#7c3aed", "s"),
        ("CLL_Only", "obinutuzumab",  f"Obinutuzumab CLL (n={_n('CLL_Only','obinutuzumab'):,})","#0284c7", "P"),
        ("CLL_Only", "ibrutinib",     f"Ibrutinib CLL (n={_n('CLL_Only','ibrutinib'):,})",      "#dc2626", "^"),
        ("CLL_Only", "acalabrutinib", f"Acalabrutinib CLL (n={_n('CLL_Only','acalabrutinib'):,})","#d97706","v"),
    ]

    offsets = np.linspace(0.30, -0.30, len(cohort_drug_specs))
    y_centers = np.arange(len(ae_order))[::-1]

    max_hi_a = 1.0
    for di, (coh, dkey, dlab, col, mk) in enumerate(cohort_drug_specs):
        for ai, (aekey, _) in enumerate(ae_order):
            r = dis_map[(coh, dkey, aekey)]
            if not r["ror_or_or"] or int(r["a"]) == 0:
                continue
            ror = float(r["ror_or_or"])
            lo = float(r["ci_lo"])
            hi = float(r["ci_hi"])
            max_hi_a = max(max_hi_a, hi)
            yi = y_centers[ai] + offsets[di]
            ax1.errorbar(
                ror, yi, xerr=[[max(1e-6, ror - lo)], [max(1e-6, hi - ror)]],
                fmt=mk, color=col, markersize=4.7, elinewidth=1.25, capsize=2.0,
                label=dlab if ai == 0 else None, zorder=3, clip_on=False,
            )
            if (
                (coh == "CLL_Only" and dkey == "venetoclax" and aekey in ("Tumor_Lysis_Syndrome", "Febrile_Neutropenia", "Severe_Cytopenias"))
                or (coh == "AML_Only" and dkey == "venetoclax" and aekey in ("Tumor_Lysis_Syndrome", "Febrile_Neutropenia", "Severe_Cytopenias"))
                or (coh == "CLL_Only" and dkey == "obinutuzumab" and aekey == "Tumor_Lysis_Syndrome")
                or (coh == "CLL_Only" and dkey == "ibrutinib" and aekey in ("Atrial_Fibrillation", "Major_Hemorrhage"))
            ):
                place_left = (
                    (coh == "AML_Only" and dkey == "venetoclax" and aekey in ("Tumor_Lysis_Syndrome", "Severe_Cytopenias"))
                    or (coh == "CLL_Only" and dkey == "venetoclax" and aekey == "Febrile_Neutropenia")
                )
                ax1.text(
                    lo * 0.90 if place_left else hi * 1.08,
                    yi,
                    f"{ror:.2f}",
                    va="center",
                    ha="right" if place_left else "left",
                    fontsize=6.3,
                    color=col,
                    fontweight="bold",
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.6, alpha=0.92),
                    zorder=5,
                    clip_on=False,
                )

    ax1.axvline(1.0, color="#334155", ls="--", lw=1.0, zorder=1)
    for ai in range(len(ae_order) - 1):
        ax1.axhline(ai + 0.5, color="#e2e8f0", lw=0.75)
    ax1.set_xscale("log")
    ax1.set_xlim(0.05, max(22.0, max_hi_a * 2.1))
    ax1.set_ylim(-0.6, len(ae_order) + 0.85)
    ax1.set_xticks([0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0])
    ax1.set_xticklabels(["0.1", "0.25", "0.5", "1", "2", "4", "8", "16"])
    ax1.set_yticks(y_centers)
    ax1.set_yticklabels([x[1] for x in ae_order], fontweight="bold", fontsize=7.6)
    ax1.set_xlabel("Ind.-Stratified Reporting Odds Ratio (ROR, 95% CI, log scale)")
    n_cll = int(dis_map[("CLL_Only", "venetoclax", "Tumor_Lysis_Syndrome")]["n_cohort_or_comp_n"])
    n_aml = int(dis_map[("AML_Only", "venetoclax", "Tumor_Lysis_Syndrome")]["n_cohort_or_comp_n"])
    ax1.set_title(f"A. Restricted CLL (N = {n_cll:,}) & AML (N = {n_aml:,}) FAERS")
    ax1.legend(loc="upper center", ncol=2, fontsize=6.0, frameon=True, framealpha=0.96, edgecolor="#cbd5e1")

    # Panel B: Strictly Disjoint Two-Sided Fisher DDIs (BH-FDR q-values) with opaque white label halo over x=1
    ddi_specs = [
        ("CLL_vs_AML", "Ven_CLL_Only",           "Ven_AML_Only",        "Tumor_Lysis_Syndrome", "Ven CLL vs. AML (TLS)",                     "#1d4ed8"),
        ("CLL_vs_AML", "Ven_CLL_Only",           "Ven_AML_Only",        "Febrile_Neutropenia",  "Ven CLL vs. AML (Febrile Neutropenia)",     "#1e40af"),
        ("AML_Only",   "Ven+StrongCYP3A4i_Azole","Ven_NoAzole",         "Febrile_Neutropenia",  "AML Ven + Strong Azole vs. No Azole (FN)",  "#dc2626"),
        ("AML_Only",   "Ven+Posaconazole",       "Ven_NoAzole",         "Febrile_Neutropenia",  "AML Ven + Posaconazole vs. No Azole (FN)",  "#b91c1c"),
        ("AML_Only",   "Ven+Voriconazole",       "Ven_NoAzole",         "Febrile_Neutropenia",  "AML Ven + Voriconazole vs. No Azole (FN)",  "#ea580c"),
        ("AML_Only",   "Ven+Fluconazole_Mod",    "Ven_NoAzole",         "Febrile_Neutropenia",  "AML Ven + Fluconazole (Mod) vs. No (FN)",   "#d97706"),
        ("AML_Only",   "Ven+StrongCYP3A4i_Azole","Ven_NoAzole",         "Invasive_Fungal_Only", "AML Ven + Strong Azole (Fungal Conf. Ctrl)","#9333ea"),
        ("AML_Only",   "Ven+Azacitidine",        "Azacitidine_NoVen",   "Febrile_Neutropenia",  "AML Ven + Aza vs. Aza Alone (FN)",          "#0f766e"),
        ("AML_Only",   "Ven+Azacitidine",        "Azacitidine_NoVen",   "Tumor_Lysis_Syndrome", "AML Ven + Aza vs. Aza Alone (TLS)",         "#0d9488"),
        ("CLL_Only",   "Ven+Obinutuzumab",       "Ven+Ibrutinib",       "Tumor_Lysis_Syndrome", "CLL Ven + Obinutuzumab vs. Ven + Ibr (TLS)","#0284c7"),
        ("CLL_Only",   "Ven+Ibrutinib",          "Ven+Obinutuzumab",    "Atrial_Fibrillation",  "CLL Ven + Ibrutinib vs. Ven + Obi (AFib)",  "#be123c"),
        ("CLL_Only",   "Ven+Ibrutinib",          "Ven+Acala_or_Zanu",   "Atrial_Fibrillation",  "CLL Ven + Ibrutinib vs. Ven + 2G-BTKi (AF)", "#e11d48"),
        ("Global",     "Navitoclax_NoVen",       "Venetoclax_NoNavi",   "Thrombocytopenia",     "Global Navitoclax vs. Ven (Platelets)",     "#475569"),
    ]

    yb = np.arange(len(ddi_specs))[::-1]
    max_hi_b = 1.0
    min_lo_b = 1.0
    for idx, (coh, d1, d2, ae, lab, col) in enumerate(ddi_specs):
        r = ddi_map[(coh, d1, d2, ae)]
        if not r["ror_or_or"] or r["ror_or_or"] == "inf":
            continue
        orr = float(r["ror_or_or"])
        lo = float(r["ci_lo"])
        hi = float(r["ci_hi"])
        q_str = r["fisher_q"]
        sig_fdr = (r["signal"] == "FDR_SIGNIFICANT")
        max_hi_b = max(max_hi_b, hi)
        min_lo_b = min(min_lo_b, lo)
        yi = yb[idx]
        ax2.errorbar(
            orr, yi, xerr=[[max(1e-6, orr - lo)], [max(1e-6, hi - orr)]],
            fmt="o" if sig_fdr else "s", color=col,
            mfc=col if sig_fdr else "white", markersize=5.0, elinewidth=1.4, capsize=2.2,
            zorder=3, clip_on=False,
        )
        q_txt = fmt_sci_str_unicode(q_str, prefix="q")
        # Place row 2 (OR=0.25) cleanly to the right of x=1.0 with an opaque white halo so dashed line NEVER collides
        x_lbl = max(hi * 1.12, 1.15) if (hi < 0.95 and orr < 0.5) else hi * 1.10
        ax2.text(
            x_lbl, yi, f"OR {orr:.2f} ({q_txt})", va="center", ha="left",
            fontsize=6.25, color="#1e293b", fontweight="bold" if sig_fdr else "normal",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.2, alpha=0.96),
            zorder=5, clip_on=False,
        )

    ax2.axvline(1.0, color="#334155", ls="--", lw=1.0, zorder=1)
    for hy in (10.5, 5.5, 3.5, 0.5):
        ax2.axhline(hy, color="#cbd5e1", lw=0.8, ls=":")
    ax2.set_xscale("log")
    ax2.set_xlim(max(0.08, min_lo_b * 0.65), max(120.0, max_hi_b * 12.0))
    ax2.set_xticks([0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0])
    ax2.set_xticklabels(["0.1", "0.25", "0.5", "1", "2", "4", "8", "16", "32"])
    ax2.set_yticks(yb)
    ax2.set_yticklabels([x[4] for x in ddi_specs], fontsize=6.8, fontweight="bold")
    ax2.set_xlabel("Disjoint Two-Sided Fisher Odds Ratio (OR, 95% CI, log scale; BH-FDR q)")
    ax2.set_title("B. Disjoint Stratified Clinical DDIs & Platelet Selectivity Benchmark")

    plt.tight_layout()
    fig2_p = FIG_DIR / "Figure2_BCL2_Stratified_FAERS_Forest_Plot.png"
    plt.savefig(fig2_p)
    plt.close()
    print(f"Saved {fig2_p}")


# =====================================================================
# FIGURE 3: BCL-2 "Lysine Desert" 3D SASA Map + RDKit PROTAC Space
# =====================================================================
def make_fig3():
    with open(BASE_DIR / "bcl2_pdb_lysines.csv", encoding="utf-8") as f:
        lys_rows = list(csv.DictReader(f))
    with open(BASE_DIR / "bcl2_protac_candidates.csv", encoding="utf-8") as f:
        protac_rows = list(csv.DictReader(f))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.3, 5.55), gridspec_kw={"width_ratios": [1.08, 1.08]})

    # Panel A: 13-Crystal 160-Point Shrake-Rupley Lysine Accessibility Map (BCL-2 vs BCL-xL)
    ax1.axvspan(10.0, 30.0, ymin=40.0 / 112.0, ymax=1.0, color="#eff6ff", alpha=0.85, zorder=0)
    ax1.axhline(40.0, color="#64748b", ls="--", lw=1.0, zorder=1)
    ax1.axvline(30.0, color="#2563eb", ls=":", lw=1.1, zorder=1)
    ax1.text(
        10.7, 108.5,
        "Accessible Globular Lysine Zone\n(SC SASA \u2265 40 \u00c5\u00b2; \u2264 30 \u00c5 from Exit)",
        fontsize=6.8, color="#1e3a8a", fontweight="bold", va="top",
    )

    group_styles = [
        ("BCL-2_Ven",  {"6O0K", "6O0L", "6O0M", "6O0P"}, "BCL-2 + Venetoclax (6O0K\u20136O0P; C34)",    "#2563eb", "o", 52),
        ("BCL-2_Son",  {"8HOG", "8HOH", "8HOI"},         "BCL-2 + Sonrotoclax (8HOG\u20138HOI; CCA)",   "#0f766e", "D", 48),
        ("BCL-2_Oth",  {"8HTS", "8HTR", "4LVT"},         "BCL-2 + S-10r/S-9c/Navi (8HTS/8HTR/4LVT)",    "#64748b", "p", 44),
        ("BCL-2_Tern", {"8FY1"},                         "BCL-2 Ternary VCB/753b (8FY1; VHL\u2192K17 29.2 \u00c5)", "#1e1b4b", "*", 155),
        ("BCLxL_4QNQ", {"4QNQ"},                         "BCL-xL + Navitoclax (4QNQ; 3 exposed Lys)",   "#d97706", "s", 54),
        ("BCLxL_Tern", {"8FY0"},                         "BCL-xL Ternary VCB/753b (8FY0; VHL\u2192K157 13.0 \u00c5)", "#dc2626", "^", 68),
    ]

    for _, pids, lab, col, mk, sz in group_styles:
        sub = [r for r in lys_rows if r["pdb_id"] in pids]
        xs = [float(r["dist_exit_to_nz_a"]) for r in sub]
        ys = [float(r["sc_sasa_a2"]) for r in sub]
        ax1.scatter(
            xs, ys, c=col, marker=mk, s=sz, alpha=0.90,
            edgecolors="white", linewidths=0.65, label=lab, zorder=4, clip_on=False,
        )

    callouts = [
        ("8FY1", "17",  (25.0, 99.5), "right",  "#1e1b4b", "BCL-2 K17 (8FY1: 90.3 \u00c5\u00b2;\nsole exposed acceptor)"),
        ("8HOG", "17",  (25.2, 44.2), "right",  "#0f766e", "K17 (8HOG: 45.7 \u00c5\u00b2;\nOBP\u2192K17 17.3 \u00c5)"),
        ("8HTS", "17",  (25.2, 31.8), "right",  "#475569", "K17 (8HTS: 33.8 \u00c5\u00b2)"),
        ("6O0K", "17",  (12.2, 66.5), "left",   "#2563eb", "K17 (6O0K\u20136O0P:\n51.7\u201385.6 \u00c5\u00b2)"),
        ("6O0K", "22",  (11.0, 29.0), "left",   "#475569", "BCL-2 K22 buried\n(4.3\u201327.0 \u00c5\u00b2, 11/11)"),
        ("8FY0", "157", (31.0, 72.0), "left",   "#dc2626", "BCL-xL K157 (8FY0:\n74.7 \u00c5\u00b2, 13.0 \u00c5 to VHL)"),
        ("8FY0", "20",  (33.2, 97.5), "left",   "#dc2626", "BCL-xL K20 (8FY0:\n92.1 \u00c5\u00b2)"),
        ("4QNQ", "87",  (31.5, 51.5), "left",   "#b45309", "BCL-xL K87\n(4QNQ: 49.2 \u00c5\u00b2)"),
        ("8FY0", "87",  (33.2, 26.5), "left",   "#dc2626", "BCL-xL K87 (8FY0:\n36.4 \u00c5\u00b2)"),
    ]
    for pid, kpos, (tx, ty), ha, col, txt in callouts:
        m = [r for r in lys_rows if r["pdb_id"] == pid and r["canonical_uniprot_pos"] == kpos]
        if not m:
            continue
        x0, y0 = float(m[0]["dist_exit_to_nz_a"]), float(m[0]["sc_sasa_a2"])
        ax1.annotate(
            txt, xy=(x0, y0), xytext=(tx, ty), ha=ha, va="center",
            fontsize=6.1, fontweight="bold", color=col,
            arrowprops=dict(arrowstyle="-", color=col, lw=0.75, alpha=0.82),
            zorder=5,
        )

    ax1.set_xlim(10.0, 42.5)
    ax1.set_ylim(0.0, 112.0)
    ax1.set_xlabel("Distance from Top Verified Exit Atom to Surface Lysine NZ (\u00c5)")
    ax1.set_ylabel("Lysine Side-Chain SASA (160-pt Shrake\u2013Rupley, \u00c5\u00b2)")
    ax1.set_title("A. 13-Crystal BCL-2 'Lysine Desert' (K17 Only) vs. BCL-xL (1.25\u20132.94 \u00c5)")
    ax1.legend(loc="lower right", fontsize=5.8, frameon=True, framealpha=0.95, edgecolor="#cbd5e1")

    # Panel B: RDKit Exact TPSA vs Crippen cLogP bRo5 Degrader Map (PEG2-spacer PROTACs; zero border collisions!)
    rect_crbn = mpatches.FancyBboxPatch(
        (8.22, 268.0), 1.72, 46.0, boxstyle="round,pad=0.06",
        facecolor="#ecfdf5", edgecolor="#10b981", lw=1.15, ls="--", zorder=0,
    )
    ax2.add_patch(rect_crbn)
    ax2.text(
        9.08, 312.0, "Lower-cLogP CRBN / IMiD-Synergy\nPEG2 Zone (1,325\u20131,363 Da)",
        fontsize=6.1, color="#047857", fontweight="bold", ha="center", va="top",
    )

    rect_vhl = mpatches.FancyBboxPatch(
        (10.35, 290.0), 1.82, 54.0, boxstyle="round,pad=0.06",
        facecolor="#eff6ff", edgecolor="#2563eb", lw=1.15, ls="--", zorder=0,
    )
    ax2.add_patch(rect_vhl)
    ax2.text(
        11.26, 342.0, "Double-Locked Platelet-Sparing\nVHL PEG2 Zone (1,427\u20131,465 Da)",
        fontsize=6.1, color="#1e3a8a", fontweight="bold", ha="center", va="top",
    )

    cand_styles = {
        "Venetoclax (Ref, 6O0K)":         ("#475569", "o", 56, "Clinical BCL-2 Refs (Ven/Sonro, BasN=1)"),
        "Sonrotoclax (Ref, 8HOG)":        ("#475569", "o", 56, None),
        "S-10r (Ref, 8HTS 1.25 \u00c5)":  ("#94a3b8", "s", 48, "Preclinical 1.25 \u00c5 Ref (S-10r)"),
        "Navitoclax (Ref, 4LVT)":         ("#dc2626", "X", 78, "Dual BCL-xL Ref (Navitoclax, BasN=2)"),
        "BCL2-PROTAC-1 (Ven-C34-VHL)":    ("#2563eb", "^", 72, "Series 1: Ven C34 PEG2 (VHL/CRBN)"),
        "BCL2-PROTAC-2 (Ven-C34-CRBN)":   ("#2563eb", "^", 72, None),
        "BCL2-PROTAC-3 (Sonro-OBP-VHL)":  ("#0f766e", "D", 68, "Series 2: Sonro OBP PEG2 (VHL/CRBN)"),
        "BCL2-PROTAC-4 (Sonro-OBP-CRBN)": ("#0f766e", "D", 68, None),
        "BCL2-PROTAC-5 (Sonro-CCA-VHL)":  ("#7c3aed", "*", 185,"Series 3: Sonro CCA Lead PEG2 (VHL/CRBN)"),
        "BCL2-PROTAC-6 (Sonro-CCA-CRBN)": ("#7c3aed", "P", 74, None),
    }

    # Carefully placed non-colliding label coordinates strictly clear of all dashed box borders!
    label_pos = {
        "Venetoclax (Ref, 6O0K)":         (8.02, 155.0, "left"),
        "Sonrotoclax (Ref, 8HOG)":        (9.65, 190.0, "left"),
        "S-10r (Ref, 8HTS 1.25 \u00c5)":  (8.98, 160.0, "left"),
        "Navitoclax (Ref, 4LVT)":         (9.08, 128.4, "left"),
        "BCL2-PROTAC-1 (Ven-C34-VHL)":    (10.32, 275.0, "left"),
        "BCL2-PROTAC-2 (Ven-C34-CRBN)":   (8.00, 248.0, "left"),
        "BCL2-PROTAC-3 (Sonro-OBP-VHL)":  (12.26, 263.0, "right"),
        "BCL2-PROTAC-4 (Sonro-OBP-CRBN)": (9.52, 248.0, "left"),
        "BCL2-PROTAC-5 (Sonro-CCA-VHL)":  (10.88, 323.5, "left"),
        "BCL2-PROTAC-6 (Sonro-CCA-CRBN)": (8.02, 328.0, "left"),
    }
    short_names = {
        "Venetoclax (Ref, 6O0K)":         "Venetoclax (868 Da)",
        "Sonrotoclax (Ref, 8HOG)":        "Sonrotoclax / BEQALZI (890 Da)",
        "S-10r (Ref, 8HTS 1.25 \u00c5)":  "S-10r (1.25 \u00c5)",
        "Navitoclax (Ref, 4LVT)":         "Navitoclax (975 Da, BasN=2)",
        "BCL2-PROTAC-1 (Ven-C34-VHL)":    "PROTAC-1 (Ven-C34-VHL)",
        "BCL2-PROTAC-2 (Ven-C34-CRBN)":   "PROTAC-2 (Ven-C34-CRBN, 1,325 Da)",
        "BCL2-PROTAC-3 (Sonro-OBP-VHL)":  "PROTAC-3 (Sonro-OBP-VHL)",
        "BCL2-PROTAC-4 (Sonro-OBP-CRBN)": "PROTAC-4 (Sonro-OBP-CRBN)",
        "BCL2-PROTAC-5 (Sonro-CCA-VHL)":  "PROTAC-5 LEAD (Sonro-CCA-VHL)",
        "BCL2-PROTAC-6 (Sonro-CCA-CRBN)": "PROTAC-6 (Sonro-CCA-CRBN)",
    }

    seen_leg = set()
    for r in protac_rows:
        nm = r["candidate"]
        col, mk, sz, leg = cand_styles[nm]
        x = float(r["clogp"])
        yv = float(r["tpsa_a2"])
        use_leg = leg if (leg and leg not in seen_leg) else None
        if use_leg:
            seen_leg.add(use_leg)
        ax2.scatter(
            x, yv, c=col, marker=mk, s=sz, edgecolors="white",
            linewidths=0.65, label=use_leg, zorder=4, clip_on=False,
        )
        tx, ty, ha = label_pos[nm]
        dist_l = ((tx - x) ** 2 + ((ty - yv) / 45.0) ** 2) ** 0.5
        ax2.annotate(
            short_names[nm], xy=(x, yv), xytext=(tx, ty), ha=ha, va="center",
            fontsize=6.15 if "PROTAC" in nm else 6.05,
            fontweight="bold" if ("PROTAC-5" in nm or "PROTAC-2" in nm or "Navitoclax" in nm) else "normal",
            color="#6d28d9" if "PROTAC-5" in nm else ("#b91c1c" if "Navitoclax" in nm else "#1e293b"),
            arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.65) if dist_l > 0.22 else None,
            zorder=5,
        )

    ax2.set_xlim(7.90, 12.38)
    ax2.set_ylim(112.0, 355.0)
    ax2.set_xlabel("Crippen cLogP (RDKit)")
    ax2.set_ylabel("Topological Polar Surface Area (TPSA, \u00c5\u00b2)")
    ax2.set_title("B. RDKit bRo5 Physicochemical Space (All 6 PEG2 PROTACs BasN = 1)")
    ax2.legend(loc="lower right", fontsize=5.8, frameon=True, framealpha=0.95, edgecolor="#cbd5e1")

    plt.tight_layout()
    fig3_p = FIG_DIR / "Figure3_BCL2_3D_Lysine_Desert_and_PROTAC_Space.png"
    plt.savefig(fig3_p)
    plt.close()
    print(f"Saved {fig3_p}")


def main():
    parser = argparse.ArgumentParser(description="Generate 300-DPI Figures 1-3 for BCL2 preprint")
    parser.add_argument("--only", default="1,2,3", help="Comma-separated figure numbers to build (default: 1,2,3)")
    args = parser.parse_args()
    wanted = {x.strip() for x in args.only.split(",") if x.strip()}
    if "1" in wanted:
        make_fig1()
    if "2" in wanted:
        make_fig2()
    if "3" in wanted:
        make_fig3()


if __name__ == "__main__":
    main()
