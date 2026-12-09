# BCL-2 Translational Pharmacology, Stratified Pharmacovigilance, and 3D Exit-Vector PROTAC Blueprint

Not yet passed internal AI review.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24918993.svg)](https://doi.org/10.5281/zenodo.24918993)
[![Verified Reproducible](https://github.com/jmbailey-bio/BCL2/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/BCL2/actions/workflows/verify.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://github.com/jmbailey-bio/BCL2/blob/main/LICENSE)

**Author:** Jacob M. Bailey ([ORCID: 0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))  
**Preprint DOI:** [`10.5281/zenodo.24918993`](https://doi.org/10.5281/zenodo.24918993)  
**Preprint Manuscript:** [`BCL2_Translational_Pharmacology_Preprint.pdf`](https://github.com/jmbailey-bio/BCL2/blob/main/BCL2_Translational_Pharmacology_Preprint.pdf) | [`BCL2_Translational_Pharmacology_Preprint.md`](https://github.com/jmbailey-bio/BCL2/blob/main/BCL2_Translational_Pharmacology_Preprint.md)

---

## Executive Summary of Reproducible Findings

This repository provides a reproducible, primary-data-verified computational pharmacology study of **B-cell lymphoma 2 (`BCL2`, `ENSG00000171791`, `UniProt P10415`)** across five orthogonal analytical layers covering venetoclax, FDA-approved sonrotoclax (`BEQALZI`, May 13, 2026), and NMPA-approved lisaftoclax (July 2025):

1. **Open Targets `26.09` (`DepMap 2026Q1`, `N = 1,208` models) + Cellosaurus Disambiguation:** `BCL2` essentiality (`geneEffect < −0.5`) is strongly enriched in hematologic malignancies (`B-ALL 64.3%`, `MM 29.4%`, strict `AML 25.8%` [`8/31`, excluding `EoL-1`], `Mature B-Cell 13.9%` vs. `1.1%` malignant pan-solid [`12/1,056`]; AML vs. solid Mann–Whitney `p = 3.41×10⁻⁹`, rank-biserial `−0.622`), with a major solid-tumor exception in **neuroblastoma (`7/41`, `17.1%`)**. Within strict `AML` (`N = 31`; `29` unique donors), only three co-dependencies survive BH-FDR `< 0.05`: positive `MCL1` (`r = +0.660`, `q = 0.00133`) vs. negative `BCL2L1` (`r = −0.564`, `q = 0.0119`; `8/8` unique erythroid–megakaryoblastic donors `BCL2L1`-essential, median `−2.262`, `0/8` `BCL2`-essential) and `TP53` (`r = −0.542`, `q = 0.0137`, a functional Chronos correlation where higher positive `TP53` Chronos tracks deeper `BCL2` essentiality, while `4/8` `BCL2`-dependent AML models carry Cellosaurus *TP53* variants).
2. **Multi-Cohort Human GEO Bulk RNA-Seq Audit (`8` Series, `11` Contrasts, `N = 86` Profiles, Full-Ensembl CPM):** Empirical benchmarking of five archived CellGemma directional lists ([`cellgemma_bcl2_predictions.json`](https://github.com/jmbailey-bio/BCL2/blob/main/cellgemma_bcl2_predictions.json)) with full-transcriptome Ensembl library-size normalization (`40` global BH hits) shows `0/48` acute 24-hour AML concordance across 3 contrasts (`2` series), donor-averaged sensitivity tightening `GSE288296` (3-donor multi-day CAR-T manufacturing, days `2–13`) from `11/63` to `2/63` local BH hits (`PMAIP1`, `NDUFA4`, `donor_q = 0.0184`), and lineage-divergent acquired-resistance shifts (`MCL1`, `BCL2L1` [`SU-DHL-16 +3.34`, `KMS27 +0.40`], `BCL2A1`, `BAX`, and `PMAIP1`/`BBC3`/`BCL2L11`).
3. **Indication-Restricted `CLL_Only` (`N = 85,295`) & `AML_Only` (`N = 60,817`) OpenFDA FAERS (`21,054,159` Global, Snapshot `2026-10-28`) + Seven-Label 2026 DailyMed SPL Audit (incl. `BEQALZI`):**
   - **Indication divergence:** `Ven_CLL_Only` elevates tumor lysis syndrome (`2.76%`, `ROR 2.98`, CLL vs. AML `OR 1.68`, `q = 1.10×10⁻¹³`), while `Ven_AML_Only` shifts `3.96×` toward febrile neutropenia (`6.46%` vs. `1.71%`, CLL vs. AML `OR 0.25`, `q = 5.48×10⁻¹²⁷`).
   - **AML CYP3A4 triazoles & `Ven+Azacitidine`:** Against no-azole AML venetoclax (`5.57%` FN), single-azole arms (excluding competing queried strong/moderate azoles while permitting `isavuconazonium`) elevate FN (`posaconazole 12.57%`, `OR 2.44`, `q = 1.69×10⁻²⁵`; `voriconazole 8.17%`, `OR 1.51`, `q = 0.0089`; `fluconazole 8.09%`, `OR 1.49`, `q = 5.09×10⁻⁴`) and pooled strong azoles elevate TLS (`OR 1.98`, `q = 1.41×10⁻⁶`), calibrated against `Invasive_Fungal_Only` (`OR 2.86`) and separated temporal overlap (`42/124` both-ends [`42/49 = 85.7%` of reports with `≥1` fully dated pair] + `33/124` start-only; median treatment span `56.0 d`, `n = 139`). `Ven+Azacitidine` vs. `Azacitidine_NoVen` increases TLS `6.14`-fold (`q = 1.21×10⁻²⁷`) and severe cytopenias `1.45`-fold (`q = 3.31×10⁻¹⁹`) with null FN (`OR 0.93 NS`).
   - **CLL doublet cardio-oncology & Union-Find cluster-OR forensics:** `Ven+Ibrutinib` carries higher atrial fibrillation/flutter (`8.66%` vs. `1.67%`, `OR 5.57`, `q = 2.33×10⁻²²`) and composite hemorrhage (`OR 3.42`, `q = 4.52×10⁻⁸`) than `Ven+Obinutuzumab` (`OR 3.90` AFib vs. `Ven+2G-BTKi`, `q = 1.19×10⁻⁶`). Punctuation-normalized alias matching recovers `100/102` (`98.0%`) explicit suspect clusters and `29/102` (`28.4%`) cluster-OR death flags in the early `sonrotoclax`/`BEQALZI` census (`27.1%` duplicate rate), alongside `Navitoclax_NoVen` vs. `Venetoclax_NoNavi` thrombocytopenia (`21.93%` vs. `8.26%`, `OR 3.12`, `q = 8.71×10⁻⁶`).
4. **13-Crystal 160-Point Fibonacci Shrake–Rupley SASA Audit (`1.25–2.94 Å`):** Full-length BCL-2 (`UniProt P10415`) encodes only four lysines (`K17`, `K22`, `K218`, `K239`); on the BH4 α1 helix of 11 Δloop(`35–91`) crystals, `K22` is uniformly buried (`4.3–27.0 Å²`), leaving **`K17` (`33.8–90.3 Å²`; `45.7–90.3 Å²` across 10/11 crystals, `33.8 Å²` in `8HTS`, `90.3 Å²` in `8FY1`)** as the predominant accessible globular acceptor (vs. BCL-xL `K20`, `K87`, `K157` at `74.7 Å²`, `12.99 Å` from VHL in `8FY0`). Sonrotoclax clears `Glu152` by `5.62–5.84 Å` (`8HOG`/`8HOH`/`8HOI`, vs. venetoclax `6O0L` `3.35 Å`) and exposes wide `CCA` (`84.9–96.2%` SASA, `5.38–5.45 Å` clearance) and `K17`-proximal `OBP` (`17.25–18.02 Å` to `K17`, narrowing to `39.7%` in `8HOH`).
5. **Standalone Offline RDKit-Validated PEG2-Spacer PROTAC Blueprints:** Six crystal-anchored BCL-2-selective degraders (`BCL2-PROTAC-1`–`6`; `MW 1,324.96–1,464.82 Da`, `cLogP 8.56–11.74`, `BasN = 1`) with 8–9 atom PEG2-acetyl spacers and explicit `trans-(1r,4r)` 1,4-cyclohexane geometry pass `uniquify=False` CCD embedding (`246/246` randomized SMILES round-trip), modern CIP (`useLegacyImplementation=False`), intact glutarimide/VH032 SMARTS, and 6/6 negative-control unit tests, nominating **`BCL2-PROTAC-5` (`Sonro-CCA-VHL`)** as the wide-portal VHL lead alongside **`BCL2-PROTAC-3` (`Sonro-OBP-VHL`)** and lower-`cLogP` CRBN designs for formulation-enabled experimental testing.

---

## Repository Structure & Tracked Artifacts

| File | Description |
|---|---|
| [`BCL2_Translational_Pharmacology_Preprint.pdf`](https://github.com/jmbailey-bio/BCL2/blob/main/BCL2_Translational_Pharmacology_Preprint.pdf) | Typeset 300-DPI preprint PDF |
| [`BCL2_Translational_Pharmacology_Preprint.md`](https://github.com/jmbailey-bio/BCL2/blob/main/BCL2_Translational_Pharmacology_Preprint.md) | Full Markdown manuscript with embedded figure links & Appendix A SMILES |
| [`cellgemma_bcl2_predictions.json`](https://github.com/jmbailey-bio/BCL2/blob/main/cellgemma_bcl2_predictions.json) | Tracked archived outputs of all 5 CellGemma perturbation runs |
| [`depmap_bcl2_analysis.py`](https://github.com/jmbailey-bio/BCL2/blob/main/depmap_bcl2_analysis.py) → [`depmap_bcl2_codependencies.csv`](https://github.com/jmbailey-bio/BCL2/blob/main/depmap_bcl2_codependencies.csv) | Open Targets `26.09` (`DepMap 2026Q1`) CRISPR lineage, Mann–Whitney & BH-FDR audit (`N = 1,208`) |
| [`geo_bcl2_audit.py`](https://github.com/jmbailey-bio/BCL2/blob/main/geo_bcl2_audit.py) → [`geo_bcl2_audit_results.csv`](https://github.com/jmbailey-bio/BCL2/blob/main/geo_bcl2_audit_results.csv) | 11-contrast human GEO bulk RNA-seq audit (`8` series, `N = 86`, full-Ensembl CPM & donor sensitivity) |
| [`faers_bcl2_analysis.py`](https://github.com/jmbailey-bio/BCL2/blob/main/faers_bcl2_analysis.py) → [`faers_bcl2_results.csv`](https://github.com/jmbailey-bio/BCL2/blob/main/faers_bcl2_results.csv) | Global, `CLL_Only`, `AML_Only` FAERS, 26 disjoint Fisher DDIs, cluster-OR Union-Find & 7-label 2026 DailyMed SPL audit |
| [`pdb_bcl2_structure_sasa.py`](https://github.com/jmbailey-bio/BCL2/blob/main/pdb_bcl2_structure_sasa.py) → [`bcl2_pdb_sasa_summary.csv`](https://github.com/jmbailey-bio/BCL2/blob/main/bcl2_pdb_sasa_summary.csv), [`bcl2_pdb_lysines.csv`](https://github.com/jmbailey-bio/BCL2/blob/main/bcl2_pdb_lysines.csv) | 13-crystal 3D resistance contacts, 160-point Fibonacci SASA & BCL-2 vs. BCL-xL lysine audit |
| [`validate_bcl2_protacs_rdkit.py`](https://github.com/jmbailey-bio/BCL2/blob/main/validate_bcl2_protacs_rdkit.py) → [`bcl2_protac_candidates.csv`](https://github.com/jmbailey-bio/BCL2/blob/main/bcl2_protac_candidates.csv) | Standalone offline RDKit PEG2-PROTAC SMILES, `uniquify=False` CCD, modern CIP & Figure 4 generator |
| [`make_bcl2_figures.py`](https://github.com/jmbailey-bio/BCL2/blob/main/make_bcl2_figures.py) | Dynamic 300-DPI generator for Figures 1–3 (reads tracked CSVs only) |
| [`build_pdf.py`](https://github.com/jmbailey-bio/BCL2/blob/main/build_pdf.py) | Headless Chrome HTML-to-PDF compiler |
| [`figures/Figure1_BCL2_DepMap_and_GEO_Audit.png`](https://github.com/jmbailey-bio/BCL2/blob/main/figures/Figure1_BCL2_DepMap_and_GEO_Audit.png) | Figure 1: DepMap `2026Q1` AML vs. Pan-Solid & 11-contrast full-Ensembl CPM GEO heatmap |
| [`figures/Figure2_BCL2_Stratified_FAERS_Forest_Plot.png`](https://github.com/jmbailey-bio/BCL2/blob/main/figures/Figure2_BCL2_Stratified_FAERS_Forest_Plot.png) | Figure 2: Indication-restricted `CLL_Only`/`AML_Only` FAERS RORs & disjoint clinical DDI forest plot |
| [`figures/Figure3_BCL2_3D_Lysine_Desert_and_PROTAC_Space.png`](https://github.com/jmbailey-bio/BCL2/blob/main/figures/Figure3_BCL2_3D_Lysine_Desert_and_PROTAC_Space.png) | Figure 3: 13-crystal BCL-2 `"lysine desert"` SASA map & RDKit PEG2-PROTAC physicochemical space |
| [`figures/Figure4_BCL2_PROTAC_2D_Structures.png`](https://github.com/jmbailey-bio/BCL2/blob/main/figures/Figure4_BCL2_PROTAC_2D_Structures.png) | Figure 4: RDKit-verified 2D structures of clinical/preclinical refs & 6 PEG2-spacer PROTAC blueprints |
| [`CITATION.cff`](https://github.com/jmbailey-bio/BCL2/blob/main/CITATION.cff) | Machine-readable citation metadata |
| [`.github/workflows/verify.yml`](https://github.com/jmbailey-bio/BCL2/blob/main/.github/workflows/verify.yml) | Automated GitHub Actions syntax, portability & deliverable integrity workflow |

---

## Reproducing the Full Pipeline

All scripts run portably from the repository root with zero hardcoded local paths (local API/PDB/GEO caches are stored automatically in gitignored `.cache/`):

```bash
# 1. Open Targets 26.09 (DepMap 2026Q1) CRISPR lineage, Mann-Whitney & BH-FDR audit
uv run --with certifi --with scipy python3 depmap_bcl2_analysis.py

# 2. Multi-cohort human GEO bulk RNA-seq audit (full-Ensembl CPM & donor sensitivity)
uv run --with certifi --with numpy --with scipy python3 geo_bcl2_audit.py

# 3. Indication-restricted OpenFDA FAERS, 26 disjoint Fisher DDIs, cluster-OR Union-Find & 7-label 2026 DailyMed SPL audit
#    (Optional: export OPENFDA_API_KEY=... for higher OpenFDA rate limit)
uv run --with certifi --with numpy --with scipy python3 faers_bcl2_analysis.py

# 4. 13-crystal 160-point Fibonacci Shrake-Rupley SASA & lysine inventory
uv run --with certifi python3 pdb_bcl2_structure_sasa.py

# 5. Standalone offline RDKit PEG2-PROTAC validation & Figure 4 generation
uv run --with rdkit --with pillow python3 validate_bcl2_protacs_rdkit.py

# 6. Dynamic 300-DPI Figures 1-3 & typeset PDF compilation
uv run --with matplotlib --with numpy python3 make_bcl2_figures.py
uv run --with markdown --with pymupdf python3 build_pdf.py
```

---

## Related Studies

- **BTK (CLL/MCL Cardio-Oncology, DOAC DDIs & PH-Domain PROTACs):** `doi:10.5281/zenodo.24913422` ([`jmbailey-bio/BTK`](https://github.com/jmbailey-bio/BTK))
- **MEN1 (Menin–KMT2A AML Pharmacovigilance & Pan-Mutant PROTACs):** `doi:10.5281/zenodo.24910051` ([`jmbailey-bio/MEN1`](https://github.com/jmbailey-bio/MEN1))
