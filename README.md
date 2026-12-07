# BCL-2 Translational Pharmacology, Stratified Pharmacovigilance, and 3D Exit-Vector PROTAC Blueprint

[![Verified Reproducible](https://github.com/jmbailey-bio/BCL2/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/BCL2/actions/workflows/verify.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://github.com/jmbailey-bio/BCL2/blob/main/LICENSE)

**Author:** Jacob M. Bailey ([ORCID: 0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))  
**Preprint Manuscript:** [`BCL2_Translational_Pharmacology_Preprint.pdf`](https://github.com/jmbailey-bio/BCL2/blob/main/BCL2_Translational_Pharmacology_Preprint.pdf) | [`BCL2_Translational_Pharmacology_Preprint.md`](https://github.com/jmbailey-bio/BCL2/blob/main/BCL2_Translational_Pharmacology_Preprint.md)

---

## Executive Summary of Reproducible Findings

This repository provides a 100% reproducible, primary-data-verified computational pharmacology study of **B-cell lymphoma 2 (`BCL2`, `ENSG00000171791`, `UniProt P10415`)** across five orthogonal analytical layers:

1. **Broad DepMap (`Open Targets 26.09`, `N = 1,208` lines) + Cellosaurus Disambiguation:** `BCL2` essentiality (`geneEffect < −0.5`) is strictly hematologic (`B-ALL 64.3%`, `MM 29.4%`, `AML 28.1%`, `Mature B-Cell 13.9%` vs. `1.1%` malignant pan-solid). Within `AML` (`N = 32`), `BCL2` bifurcates into a `BCL2`/`MCL1`/`KMT2A`/`MEN1` co-dependent myeloid axis (`r = +0.671`, `+0.419`, `+0.415`) versus `BCL2L1`-addicted (`r = −0.536`; `9/9` erythroid/megakaryoblastic lines `BCL2L1`-dependent, median `−2.262`, `0/9` `BCL2`-dependent) and `TP53`-divergent (`r = −0.583`) states.
2. **Multi-Cohort Human GEO Bulk RNA-Seq Audit (`8` Cohorts, `11` Contrasts, `N = 86` Profiles):** Empirical benchmarking of five tracked CellGemma perturbation runs ([`cellgemma_bcl2_predictions.json`](https://github.com/jmbailey-bio/BCL2/blob/main/cellgemma_bcl2_predictions.json)) reveals selective OXPHOS/mitotic concordances alongside major foundation-model failure modes: complete negative-only out-of-distribution collapse for `sonrotoclax` (`0` upregulated genes; `4` FDR sign inversions vs. `1` concordant hit), `-BCL2L1` paralog conflation on `BCL2 CRISPR KO` (inverted against empirical `BCL2L1` escape upregulation in `KMS27` MM `+0.40`, `q_global = 0.0390`, and `SU-DHL-16` `+3.16`), omission of canonical `MCL1`/`BCL2A1`/`BAX`/`PMAIP1` resistance shifts, and `0/63` acute pharmacologic concordance across four acute venetoclax cohorts.
3. **Strictly Non-Leaking `CLL_Only` (`N = 85,769`) & `AML_Only` (`N = 65,554`) OpenFDA FAERS (`21,054,159` Global) + 2026 DailyMed SPL Audit:**
   - **Indication divergence:** `Ven_CLL_Only` leads tumor lysis syndrome (`2.75%`, `ROR 2.97`, CLL vs. AML `OR 1.68`, `q = 6.74×10⁻¹⁴`; UF-deduplicated median course `3.5 d`), while `Ven_AML_Only` shifts `3.85×` toward febrile neutropenia (`6.62%` vs. `1.81%`, CLL vs. AML `OR 0.26`, `q = 5.20×10⁻¹²⁸`).
   - **AML CYP3A4 azole step-gradient & `Ven+Azacitidine`:** Co-administered azoles follow a monotonic CYP3A4-potency gradient for febrile neutropenia vs. no-azole venetoclax (`5.70%`): posaconazole (`12.97%`, `OR 2.47`, `q = 4.05×10⁻²⁸`) > voriconazole (`9.44%`, `OR 1.73`, `q = 1.25×10⁻⁴`) > moderate fluconazole (`8.67%`, `OR 1.57`, `q = 3.87×10⁻⁵`), accompanied by elevated TLS (`OR 1.95`, `q = 1.93×10⁻⁶`) and `59.3%` (`73/123`) confirmed per-course temporal overlap (explicitly calibrated against `Invasive_Fungal_Only OR 2.86` confounding by indication); disjoint `Ven+Azacitidine` vs. `Azacitidine_NoVen` elevates TLS `6.44`-fold (`3.11%` vs. `0.50%`, `q = 1.40×10⁻³⁰`).
   - **CLL doublet cardio-oncology & platelet selectivity:** `Ven+Ibrutinib` carries `5.49×` higher atrial fibrillation (`8.51%` vs. `1.67%`, `q = 3.40×10⁻²²`) and `3.39×` higher major hemorrhage (`4.30%` vs. `1.31%`, `q = 5.11×10⁻⁸`) than `Ven+Obinutuzumab` (and `3.87×` higher AFib than `Ven+Acalabrutinib/Zanubrutinib`, `q = 1.77×10⁻⁶`) with equivalent TLS (`OR 1.00 NS`). Disjoint global thrombocytopenia validates platelet sparing (`navitoclax 21.93%` vs. `venetoclax 8.26%`, `OR 3.12`, `q = 8.71×10⁻⁶`; early `sonrotoclax 3.57%`, `OR 0.41`, `q = 0.048`).
   - **Union-Find duplicate forensics:** Order-invariant deduplication (unifying `companynumb` + `reportduplicate.duplicatenumb` + demographics) removed `3.4%–25.7%` probable multi-reporter duplicates across six audited case series (including lowering `sonrotoclax` raw all-cause death flags from `30.0%` to `22.1%` across `104` deduplicated reports).
4. **13-Crystal 160-Point Fibonacci Shrake–Rupley SASA Audit (`1.25–2.94 Å`):** Full-length BCL-2 (`UniProt P10415`) contains only four lysines (`K17`, `K22`, `K218`, `K239`) and only two in the globular domain, with `K22` consistently buried (`4.3–27.0 Å²` in 11/11 crystals), leaving **`K17` (`45.7–90.3 Å²`; `90.3 Å²` in `8FY1`)** as the sole exposed globular acceptor—contrasting with BCL-xL (`K20`, `K87`, `K157` at `74.7 Å²`, `12.99 Å` from VHL in `8FY0`). Sonrotoclax maintains `5.71–5.84 Å` `Glu152` clearance in WT (`8HOG`) and `G101V` (`8HOH`, vs. venetoclax `6O0L` `3.35 Å`) and exposes dual chemically validated portals (`OBP` `17.25 Å` to `K17`; `CCA` `90.0–96.2%` SASA, `5.38–5.45 Å` clearance).
5. **Offline RDKit-Validated Platelet-Sparing PROTAC Blueprints:** Six crystal-anchored BCL-2-selective degraders (`BCL2-PROTAC-1` through `BCL2-PROTAC-6`; `MW 1,236.85–1,376.71 Da`, `cLogP 8.53–11.71`, `BasN = 1`) pass bond-order-strict CCD embedding, explicit CIP stereochemistry, zero-labile-bond checks, and four negative-control `AssertionError` unit tests, nominating **`BCL2-PROTAC-3` (`Sonro-OBP-VHL`)** (double-locked `Asp103` + platelet-deficient VHL) and **`BCL2-PROTAC-4` (`Sonro-OBP-CRBN`)** / **`BCL2-PROTAC-2` (`Ven-C34-CRBN`)** (lower-`cLogP` IMiD-synergy) for parenteral/formulation-enabled evaluation.

---

## Repository Structure & Tracked Artifacts

| File | Description |
|---|---|
| [`BCL2_Translational_Pharmacology_Preprint.pdf`](https://github.com/jmbailey-bio/BCL2/blob/main/BCL2_Translational_Pharmacology_Preprint.pdf) | Typeset 16-page 300-DPI preprint PDF |
| [`BCL2_Translational_Pharmacology_Preprint.md`](https://github.com/jmbailey-bio/BCL2/blob/main/BCL2_Translational_Pharmacology_Preprint.md) | Full Markdown manuscript with embedded figure links & Appendix A SMILES |
| [`cellgemma_bcl2_predictions.json`](https://github.com/jmbailey-bio/BCL2/blob/main/cellgemma_bcl2_predictions.json) | Tracked verbatim outputs of all 5 CellGemma perturbation runs |
| [`depmap_bcl2_analysis.py`](https://github.com/jmbailey-bio/BCL2/blob/main/depmap_bcl2_analysis.py) → [`depmap_bcl2_codependencies.csv`](https://github.com/jmbailey-bio/BCL2/blob/main/depmap_bcl2_codependencies.csv) | Open Targets `26.09` Broad DepMap CRISPR lineage & co-dependency audit (`N = 1,208`) |
| [`geo_bcl2_audit.py`](https://github.com/jmbailey-bio/BCL2/blob/main/geo_bcl2_audit.py) → [`geo_bcl2_audit_results.csv`](https://github.com/jmbailey-bio/BCL2/blob/main/geo_bcl2_audit_results.csv) | 11-contrast human GEO bulk RNA-seq audit (`8` cohorts, `N = 86`) loading `cellgemma_bcl2_predictions.json` |
| [`faers_bcl2_analysis.py`](https://github.com/jmbailey-bio/BCL2/blob/main/faers_bcl2_analysis.py) → [`faers_bcl2_results.csv`](https://github.com/jmbailey-bio/BCL2/blob/main/faers_bcl2_results.csv) | Global, `CLL_Only`, `AML_Only` FAERS, 26 disjoint Fisher DDIs (BH-FDR `q`), Union-Find forensics & 2026 DailyMed SPL audit |
| [`pdb_bcl2_structure_sasa.py`](https://github.com/jmbailey-bio/BCL2/blob/main/pdb_bcl2_structure_sasa.py) → [`bcl2_pdb_sasa_summary.csv`](https://github.com/jmbailey-bio/BCL2/blob/main/bcl2_pdb_sasa_summary.csv), [`bcl2_pdb_lysines.csv`](https://github.com/jmbailey-bio/BCL2/blob/main/bcl2_pdb_lysines.csv) | 13-crystal 3D resistance contacts, 160-point Fibonacci SASA & BCL-2 vs. BCL-xL lysine audit |
| [`validate_bcl2_protacs_rdkit.py`](https://github.com/jmbailey-bio/BCL2/blob/main/validate_bcl2_protacs_rdkit.py) → [`bcl2_protac_candidates.csv`](https://github.com/jmbailey-bio/BCL2/blob/main/bcl2_protac_candidates.csv) | Standalone offline RDKit SMILES, CCD exit-atom, CIP stereochemistry & Figure 4 generator |
| [`make_bcl2_figures.py`](https://github.com/jmbailey-bio/BCL2/blob/main/make_bcl2_figures.py) | Dynamic 300-DPI generator for Figures 1–3 (reads tracked CSVs only) |
| [`build_pdf.py`](https://github.com/jmbailey-bio/BCL2/blob/main/build_pdf.py) | Headless Chrome HTML-to-PDF compiler |
| [`figures/Figure1_BCL2_DepMap_and_GEO_Audit.png`](https://github.com/jmbailey-bio/BCL2/blob/main/figures/Figure1_BCL2_DepMap_and_GEO_Audit.png) | Figure 1: Broad DepMap AML vs. Pan-Solid & 11-contrast GEO RNA-seq heatmap |
| [`figures/Figure2_BCL2_Stratified_FAERS_Forest_Plot.png`](https://github.com/jmbailey-bio/BCL2/blob/main/figures/Figure2_BCL2_Stratified_FAERS_Forest_Plot.png) | Figure 2: Strict `CLL_Only`/`AML_Only` FAERS RORs & disjoint clinical DDI forest plot |
| [`figures/Figure3_BCL2_3D_Lysine_Desert_and_PROTAC_Space.png`](https://github.com/jmbailey-bio/BCL2/blob/main/figures/Figure3_BCL2_3D_Lysine_Desert_and_PROTAC_Space.png) | Figure 3: 13-crystal BCL-2 `"lysine desert"` SASA map & RDKit bRo5 physicochemical space |
| [`figures/Figure4_BCL2_PROTAC_2D_Structures.png`](https://github.com/jmbailey-bio/BCL2/blob/main/figures/Figure4_BCL2_PROTAC_2D_Structures.png) | Figure 4: RDKit-verified 2D structures of clinical refs & 6 platelet-sparing PROTAC blueprints |
| [`CITATION.cff`](https://github.com/jmbailey-bio/BCL2/blob/main/CITATION.cff) | Machine-readable citation metadata |
| [`.github/workflows/verify.yml`](https://github.com/jmbailey-bio/BCL2/blob/main/.github/workflows/verify.yml) | Automated GitHub Actions syntax, portability & deliverable integrity workflow |

---

## Reproducing the Full Pipeline

All scripts run portably from the repository root with zero hardcoded local paths (local API/PDB/GEO caches are stored automatically in gitignored `.cache/`):

```bash
# 1. Broad DepMap (Open Targets 26.09) CRISPR lineage & co-dependency audit
uv run --with certifi python3 depmap_bcl2_analysis.py

# 2. Multi-cohort human GEO bulk RNA-seq audit (loads tracked cellgemma_bcl2_predictions.json)
uv run --with certifi --with numpy --with scipy python3 geo_bcl2_audit.py

# 3. Stratified OpenFDA FAERS, disjoint Fisher DDIs, Union-Find forensics & 2026 DailyMed SPL audit
#    (Optional: export OPENFDA_API_KEY=... for higher OpenFDA rate limit)
uv run --with certifi --with numpy --with scipy python3 faers_bcl2_analysis.py

# 4. 13-crystal 160-point Fibonacci Shrake-Rupley SASA & lysine inventory
uv run --with certifi python3 pdb_bcl2_structure_sasa.py

# 5. Standalone offline RDKit PROTAC validation & Figure 4 generation
uv run --with rdkit --with pillow python3 validate_bcl2_protacs_rdkit.py

# 6. Dynamic 300-DPI Figures 1-3 & typeset PDF compilation
uv run --with matplotlib --with numpy python3 make_bcl2_figures.py
uv run --with markdown --with pymupdf python3 build_pdf.py
```

---

## Related Studies

- **BTK (CLL/MCL Cardio-Oncology, DOAC DDIs & PH-Domain PROTACs):** `doi:10.5281/zenodo.24913422` ([`jmbailey-bio/BTK`](https://github.com/jmbailey-bio/BTK))
- **MEN1 (Menin–KMT2A AML Pharmacovigilance & Pan-Mutant PROTACs):** `doi:10.5281/zenodo.24910051` ([`jmbailey-bio/MEN1`](https://github.com/jmbailey-bio/MEN1))
