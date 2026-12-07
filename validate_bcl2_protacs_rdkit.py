"""Standalone offline RDKit physicochemical validation, embedded RCSB CCD bond-order-strict exit-atom
(automorphism-safe with uniquify=False + canonical & randomized SMILES round-trip testing), modern CIP
stereochemical verification (useLegacyImplementation=False, incl. explicit trans-(1r,4r) 1,4-cyclohexane
geometry in sonrotoclax/BEQALZI and all sonrotoclax PROTACs, intact glutarimide/VH032 SMARTS, and 6
automated negative-control AssertionError unit tests), realistic 8-9 atom PEG2 spacers, and uniformly
horizontally aligned 300-DPI 2D structure rendering (Figure 4).

Notes on computational descriptor definitions:
  - basic_amines is a structural SMARTS count (excludes sulfonamides, acylsulfonamides, amides, and aromatic N;
    does not model aqueous pKa or pH-7.4 ionization state).
  - platelet_sparing_tier is a rule-based structural design classification (Asp103 warhead + VHL/CRBN recruiter),
    NOT experimental platelet viability validation.
"""

from __future__ import annotations

import csv
import math
import random
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Draw, inchi, rdCoordGen, rdDepictor, rdMolDescriptors

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Official RCSB CCD / FDA BEQALZI SPL canonical isomeric SMILES:
#   - 6O0K/6O0L/6O0M/6O0P (LBM: venetoclax; InChIKey LQBVNQSMGBZMKD-UHFFFAOYSA-N)
#   - 8HOG/8HOH/8HOI (98I: sonrotoclax / BGB-11417 / BEQALZI, FDA May 13, 2026;
#     explicit trans-(1r,4r)-4-hydroxy-4-methylcyclohexyl per 8HOG 3D coords & BEQALZI SPL §11;
#     InChIKey ZQTKOYMWCCSKON-XKXNWSITSA-N)
#   - 8HTS (N2L: preclinical analog S-10r, 1.25 A; InChIKey IVXFXSGHRVGVIZ-WBCKFURZSA-N)
#   - 4LVT/4QNQ (1XJ: navitoclax / ABT-263; InChIKey JLYAXFNOILIKPP-KXQOOQHDSA-N)
VENETOCLAX_SMI  = "CC1(C)CCC(CN2CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NCC5CCOCC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)=C(c2ccc(Cl)cc2)C1"
SONROTOCLAX_SMI = "CC(C)c1ccccc1[C@@H]1CCCN1C1CC2(CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NC[C@H]5CC[C@](C)(O)CC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)C1"
S10R_SMI        = "O=C(NS(=O)(=O)c1ccc(NCC2CCOCC2)c([N+](=O)[O-])c1)c1ccc(N2CCC3(CC2)CC(N2CCC[C@H]2c2ccccc2C2CC2)C3)cc1Oc1cnc2[nH]ccc2c1"
NAVITOCLAX_SMI  = "CC1(C)CCC(c2ccc(Cl)cc2)=C(CN2CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(N[C@H](CCN5CCOCC5)CSc5ccccc5)c(S(=O)(=O)C(F)(F)F)c4)cc3)CC2)C1"

EXPECTED_REF_INCHIKEYS = {
    "Venetoclax (Ref, 6O0K)":    "LQBVNQSMGBZMKD-UHFFFAOYSA-N",
    "Sonrotoclax (Ref, 8HOG)":   "ZQTKOYMWCCSKON-XKXNWSITSA-N",
    "S-10r (Ref, 8HTS 1.25 Å)":  "IVXFXSGHRVGVIZ-WBCKFURZSA-N",
    "Navitoclax (Ref, 4LVT)":    "JLYAXFNOILIKPP-KXQOOQHDSA-N",
}

# Official RCSB CCD heavy-atom graphs WITH EXACT BOND ORDERS (LBM & 98I) so bond-order-strict
# and regioisomer-strict exit-atom verification runs 100% offline on a fresh git checkout.
CCD_HEAVY_GRAPHS = {
    "LBM": {
        "ref_smiles": VENETOCLAX_SMI,
        "atoms": [
            ("C11", "C"), ("C12", "C"), ("C13", "C"), ("C14", "C"), ("C15", "C"), ("C16", "C"),
            ("C17", "C"), ("C19", "C"), ("C20", "C"), ("C22", "C"), ("C23", "C"), ("C24", "C"),
            ("C25", "C"), ("C26", "C"), ("C28", "C"), ("C29", "C"), ("C31", "C"), ("N", "N"),
            ("C", "C"), ("O", "O"), ("C1", "C"), ("C10", "C"), ("C18", "C"), ("C2", "C"),
            ("C21", "C"), ("C27", "C"), ("C3", "C"), ("C30", "C"), ("C32", "C"), ("C33", "C"),
            ("C34", "C"), ("C35", "C"), ("C36", "C"), ("C37", "C"), ("C38", "C"), ("C39", "C"),
            ("C4", "C"), ("C40", "C"), ("C41", "C"), ("C42", "C"), ("C43", "C"), ("C44", "C"),
            ("C5", "C"), ("C6", "C"), ("C7", "C"), ("C8", "C"), ("C9", "C"), ("N1", "N"),
            ("N2", "N"), ("N3", "N"), ("N4", "N"), ("N5", "N"), ("N6", "N"), ("O1", "O"),
            ("O2", "O"), ("O3", "O"), ("O4", "O"), ("O5", "O"), ("O6", "O"), ("S", "S"), ("CL", "Cl"),
        ],
        "bonds": [
            (18, 20, "SING"), (23, 20, "SING"), (23, 26, "SING"), (20, 43, "SING"), (20, 41, "SING"),
            (43, 42, "SING"), (1, 0, "DOUB"), (1, 44, "SING"), (26, 36, "SING"), (42, 36, "DOUB"),
            (42, 44, "SING"), (0, 21, "SING"), (36, 2, "SING"), (44, 45, "DOUB"), (2, 17, "SING"),
            (21, 60, "SING"), (21, 46, "DOUB"), (45, 46, "SING"), (17, 6, "SING"), (17, 3, "SING"),
            (6, 5, "SING"), (3, 4, "SING"), (5, 47, "SING"), (4, 47, "SING"), (47, 22, "SING"),
            (22, 10, "DOUB"), (22, 7, "SING"), (10, 9, "SING"), (7, 8, "DOUB"), (9, 24, "DOUB"),
            (8, 58, "SING"), (8, 24, "SING"), (58, 33, "SING"), (24, 11, "SING"), (33, 38, "DOUB"),
            (33, 34, "SING"), (38, 37, "SING"), (34, 51, "DOUB"), (11, 19, "DOUB"), (11, 48, "SING"),
            (37, 35, "DOUB"), (37, 39, "SING"), (51, 35, "SING"), (35, 52, "SING"), (39, 40, "DOUB"),
            (48, 59, "SING"), (52, 40, "SING"), (59, 53, "DOUB"), (59, 54, "DOUB"), (59, 12, "SING"),
            (12, 27, "DOUB"), (12, 13, "SING"), (27, 15, "SING"), (13, 25, "DOUB"), (15, 14, "DOUB"),
            (25, 14, "SING"), (25, 50, "SING"), (57, 50, "DOUB"), (14, 49, "SING"), (50, 56, "SING"),
            (49, 16, "SING"), (16, 28, "SING"), (32, 28, "SING"), (32, 31, "SING"), (28, 29, "SING"),
            (29, 30, "SING"), (31, 55, "SING"), (55, 30, "SING"),
        ],
    },
    "98I": {
        "ref_smiles": SONROTOCLAX_SMI,
        "atoms": [
            ("CAA", "C"), ("CAB", "C"), ("CAC", "C"), ("CAD", "C"), ("CAE", "C"), ("CAF", "C"),
            ("CAH", "C"), ("CAI", "C"), ("CAJ", "C"), ("CAK", "C"), ("CAM", "C"), ("CAN", "C"),
            ("CAO", "C"), ("CAQ", "C"), ("CAW", "C"), ("CAX", "C"), ("CAY", "C"), ("CAZ", "C"),
            ("CBA", "C"), ("CBB", "C"), ("CBE", "C"), ("CBF", "C"), ("CBG", "C"), ("CBH", "C"),
            ("CBI", "C"), ("CBJ", "C"), ("CBK", "C"), ("CBO", "C"), ("CBQ", "C"), ("CBR", "C"),
            ("CBS", "C"), ("CBT", "C"), ("CBU", "C"), ("CBV", "C"), ("CBW", "C"), ("CBX", "C"),
            ("CBZ", "C"), ("CCA", "C"), ("CCB", "C"), ("CCC", "C"), ("CCD", "C"), ("CCE", "C"),
            ("CCF", "C"), ("CCG", "C"), ("CCH", "C"), ("CCI", "C"), ("CCJ", "C"), ("CCK", "C"),
            ("CCL", "C"), ("NAL", "N"), ("NAP", "N"), ("NAS", "N"), ("NBC", "N"), ("NBD", "N"),
            ("NBN", "N"), ("NBY", "N"), ("OAG", "O"), ("OAR", "O"), ("OAU", "O"), ("OAV", "O"),
            ("OBL", "O"), ("OBM", "O"), ("OBP", "O"), ("SAT", "S"),
        ],
        "bonds": [
            (60, 52, "SING"), (58, 63, "DOUB"), (52, 61, "DOUB"), (52, 18, "SING"), (19, 18, "DOUB"),
            (19, 14, "SING"), (18, 17, "SING"), (63, 14, "SING"), (63, 59, "DOUB"), (63, 51, "SING"),
            (14, 15, "DOUB"), (17, 53, "SING"), (17, 16, "DOUB"), (53, 20, "SING"), (51, 13, "SING"),
            (15, 16, "SING"), (23, 22, "SING"), (23, 24, "SING"), (21, 22, "SING"), (21, 20, "SING"),
            (21, 26, "SING"), (62, 24, "SING"), (25, 24, "SING"), (25, 26, "SING"), (24, 27, "SING"),
            (11, 12, "DOUB"), (11, 8, "SING"), (1, 0, "DOUB"), (1, 2, "SING"), (12, 50, "SING"),
            (13, 2, "SING"), (13, 57, "DOUB"), (0, 5, "SING"), (2, 3, "DOUB"), (8, 7, "DOUB"),
            (8, 9, "SING"), (50, 9, "SING"), (7, 6, "SING"), (44, 43, "DOUB"), (44, 45, "SING"),
            (9, 49, "DOUB"), (32, 54, "SING"), (32, 31, "SING"), (5, 54, "SING"), (5, 4, "DOUB"),
            (3, 4, "SING"), (3, 56, "SING"), (43, 42, "SING"), (6, 56, "SING"), (6, 10, "DOUB"),
            (54, 28, "SING"), (31, 30, "SING"), (45, 40, "DOUB"), (49, 10, "SING"), (42, 41, "DOUB"),
            (35, 30, "SING"), (35, 34, "SING"), (28, 29, "SING"), (30, 29, "SING"), (30, 33, "SING"),
            (40, 41, "SING"), (40, 39, "SING"), (41, 46, "SING"), (55, 34, "SING"), (55, 39, "SING"),
            (55, 36, "SING"), (33, 34, "SING"), (39, 38, "SING"), (38, 37, "SING"), (36, 37, "SING"),
            (46, 48, "SING"), (46, 47, "SING"),
        ],
    },
}

# E3 ligase recruiter modules (amide-capped so recruiter contributes 0 basic amines):
#  - VHL VH032 hydroxyproline amide: exact (S,R,S) stereocenters; platelet-sparing design rationale
#  - CRBN lenalidomide C5-piperazine: racemic glutarimide (physiological epimerization); IMiD MM/DLBCL synergy
VHL_AMIDE = "C(=O)N[C@@H](C(C)(C)C)C(=O)N6C[C@H](O)C[C@H]6C(=O)NCc6ccc(-c7scnc7C)cc6"
CRBN_PIP  = "N6CCN(c7ccc8c(c7)CN(C7CCC(=O)NC7=O)C8=O)CC6"

# Realistic 8-atom PEG2-acetyl spacers (clearing BCL-2 surface & matching 8FY1/DT2216 ternary linker reach;
# zero labile acetal/hemiaminal bonds; 0 added basic amines):
#   - On C-linked Ven-C34:  C + COCCOC + C(=O) = -(CH2)2-O-(CH2)2-O-CH2-C(=O)- (8 atoms incl. C=O)
#   - On O-linked Sonro:    O + C + COCCOC + C(=O) = -O-(CH2)2-O-(CH2)2-O-CH2-C(=O)- (9 atoms incl. O & C=O; standard PEG2-acetyl)
PEG2_VHL  = f"COCCOC{VHL_AMIDE}"
PEG2_CRBN = f"COCCOCC(=O){CRBN_PIP}"

# Six platelet-sparing BCL-2-selective PROTAC blueprints anchored to verified high-SASA exit atoms:
# Series 1: Venetoclax (6O0K LBM C34/C35 enantiotopic THP C2: 34.7 A2 / 90.2%, 4.44 A clr, 21.7 A to K17;
#           exact trans-(2S,4S) C-linked PEG2-acetyl THP -> 0 acetal/hemiaminal)
VEN_C34_VHL  = f"CC1(C)CCC(CN2CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NC[C@@H]5C[C@@H](C{PEG2_VHL})OCC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)=C(c2ccc(Cl)cc2)C1"
VEN_C34_CRBN = f"CC1(C)CCC(CN2CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NC[C@@H]5C[C@@H](C{PEG2_CRBN})OCC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)=C(c2ccc(Cl)cc2)C1"

# Series 2: Sonrotoclax K17-proximal P4-tail portal (8HOG OBP 60.9% / 4.35 A clr; 8HOH G101V 39.7% / 3.89 A clr;
#           17.3-18.0 A to K17; explicit trans-(1r,4r) 1,4-cyclohexane ether assembled via early-stage protected
#           trans-4-(aminomethyl)-1-methylcyclohexan-1-ol intermediate rather than late-stage tertiary-OH alkylation)
SONRO_OBP_VHL  = f"CC(C)c1ccccc1[C@@H]1CCCN1C1CC2(CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NC[C@H]5CC[C@](C)(OC{PEG2_VHL})CC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)C1"
SONRO_OBP_CRBN = f"CC(C)c1ccccc1[C@@H]1CCCN1C1CC2(CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NC[C@H]5CC[C@](C)(OC{PEG2_CRBN})CC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)C1"

# Series 3: Sonrotoclax wide-portal P2-groove vector (8HOG/8HOH/8HOI CCA pyrrolidine C4: 34.0-38.5 A2 / 84.9-96.2%,
#           5.38-5.45 A wide clearance even in G101V/D103Y, 28.6-29.8 A to K17 matching 8FY1; exact trans-(2S,4R)-4-oxypyrrolidine
#           + explicit trans-(1r,4r) cyclohexane + 9-atom PEG2-acetyl matching 8FY1/753b 39 vs 41 bond reach)
SONRO_CCA_VHL  = f"CC(C)c1ccccc1[C@@H]1C[C@@H](OC{PEG2_VHL})CN1C1CC2(CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NC[C@H]5CC[C@](C)(O)CC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)C1"
SONRO_CCA_CRBN = f"CC(C)c1ccccc1[C@@H]1C[C@@H](OC{PEG2_CRBN})CN1C1CC2(CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NC[C@H]5CC[C@](C)(O)CC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)C1"

CANDIDATES = [
    ("Venetoclax (Ref, 6O0K)",    VENETOCLAX_SMI,  "Ref Clinical (FDA CLL/AML)",       "Venetoclax (LBM)",  "None",
     None, None, None,
     "FDA-approved BCL-2-selective SOC (Asp103 2.77 A); loses G101V affinity via Glu152 flip (3.35 A); C34/C35 90.2% SASA"),
    ("Sonrotoclax (Ref, 8HOG)",   SONROTOCLAX_SMI, "Ref Clinical (FDA 2026 MCL/G101V)","Sonrotoclax (98I)", "None",
     None, None, None,
     "FDA May 2026 BEQALZI (R/R MCL); explicit trans-(1r,4r) cyclohexane; Glu152 5.62-5.84 A clearance; OBP & CCA portals"),
    ("S-10r (Ref, 8HTS 1.25 Å)",  S10R_SMI,        "Ref Preclinical (1.25 Å)",         "S-10r (N2L)",       "None",
     None, None, None,
     "Preclinical 1.25 A BCL-2 crystal reference (PMID 38695063); Asp103 2.84 A, Glu152 5.68 A; C36 portal (83.9%, 5.48 A clr)"),
    ("Navitoclax (Ref, 4LVT)",    NAVITOCLAX_SMI,  "Ref Clinical (Dual BCL-xL)",       "Navitoclax (1XJ)",  "None",
     None, None, None,
     "Dual BCL-2/BCL-xL negative control (no Asp103 azaindole); AbbVie discontinued; severe thrombocytopenia (15.05% FAERS)"),
    ("BCL2-PROTAC-1 (Ven-C34-VHL)",   VEN_C34_VHL,
     "Series 1 (WT P4-Tail PEG2)", "Venetoclax (6O0K C34)", "VHL (VH032)",
     "6O0K", "LBM", "C34",
     "Double-locked WT VHL blueprint (Asp103 + VHL); trans-(2S,4S) C-linked PEG2-acetyl THP (8-atom spacer); 21.7 A to K17"),
    ("BCL2-PROTAC-2 (Ven-C34-CRBN)",  VEN_C34_CRBN,
     "Series 1 (WT P4-Tail PEG2)", "Venetoclax (6O0K C34)", "CRBN (Lenalidomide C5)",
     "6O0K", "LBM", "C34",
     "Lowest-MW/cLogP WT BCL-2-selective CRBN blueprint (PEG2-acetyl); trans-(2S,4S) C-linked THP; IMiD synergy hypothesis"),
    ("BCL2-PROTAC-3 (Sonro-OBP-VHL)", SONRO_OBP_VHL,
     "Series 2 (K17-Proximal PEG2)", "Sonrotoclax (8HOG OBP)", "VHL (VH032)",
     "8HOG", "98I", "OBP",
     "K17-proximal G101V-clearing VHL blueprint (17.3-18.0 A to K17); trans-(1r,4r) PEG2-ether via protected intermediate"),
    ("BCL2-PROTAC-4 (Sonro-OBP-CRBN)", SONRO_OBP_CRBN,
     "Series 2 (K17-Proximal PEG2)", "Sonrotoclax (8HOG OBP)", "CRBN (Lenalidomide C5)",
     "8HOG", "98I", "OBP",
     "K17-proximal G101V-clearing CRBN blueprint; trans-(1r,4r) PEG2-ether via protected intermediate; lower cLogP vs VHL"),
    ("BCL2-PROTAC-5 (Sonro-CCA-VHL)", SONRO_CCA_VHL,
     "Series 3 (Lead Wide-Portal PEG2)", "Sonrotoclax (8HOH CCA)", "VHL (VH032)",
     "8HOH", "98I", "CCA",
     "LEAD wide-portal G101V/D103Y VHL blueprint: CCA 84.9-96.2% SASA, 5.44 A clr, 38-bond PEG2 matching 8FY1/753b reach"),
    ("BCL2-PROTAC-6 (Sonro-CCA-CRBN)", SONRO_CCA_CRBN,
     "Series 3 (Wide-Portal PEG2)", "Sonrotoclax (8HOH CCA)", "CRBN (Lenalidomide C5)",
     "8HOH", "98I", "CCA",
     "Orthogonal wide-portal CRBN blueprint (CCA 5.44 A clr, PEG2-acetyl); trans-(2S,4R)-4-oxypyrrolidine & trans-(1r,4r) cyHex"),
]

# Rule-based SMARTS checks
BASIC_AMINE_SMARTS = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=*);!$(N#*)]")
VHL_VH032_SMARTS = Chem.MolFromSmarts("O=C(N[C;H1](C(C)(C)C)C(=O)N1C[C;H1](O)C[C;H1]1C(=O)NCc2ccc(-c3scnc3C)cc2)")
CRBN_LEN_SMARTS = Chem.MolFromSmarts("O=C1[NH]C(=O)CC[C;H1]1N2Cc3cc(N4CCN(C(=O))CC4)ccc3C2=O")
THP_C34_SMARTS = Chem.MolFromSmarts("[C;R]1(CNc2ccc(S(=O)(=O)N)cc2[N+](=O)[O-])C[C;R](CCOCCOCC(=O))OCC1")
SONRO_PYRR_SMARTS = Chem.MolFromSmarts("CC(C)c1ccccc1[C;R]2C[C;R](OCCOCCOCC(=O))CN2")
SONRO_PYRR_UNSUB_SMARTS = Chem.MolFromSmarts("CC(C)c1ccccc1[C;R]2CCCN2")
CYHEX_TRANS_OH_SMARTS = Chem.MolFromSmarts("NC[C@H]1CC[C@](C)(O)CC1")
CYHEX_TRANS_OR_SMARTS = Chem.MolFromSmarts("NC[C@H]1CC[C@](C)(OCCOCCOCC(=O))CC1")

# Chemical stability / labile-bond guard SMARTS (MUST be zero matches in every candidate!)
LABILE_SMARTS = {
    "hemiaminal_or_aminal_O": Chem.MolFromSmarts("[CX4]([NX3;!$(NC=O);!$(NS=O)])([OX2])"),
    "acetal_or_ketal":        Chem.MolFromSmarts("[CX4]([OX2])([OX2])"),
    "aminal":                 Chem.MolFromSmarts("[CX4]([NX3])([NX3])"),
    "peroxide":               Chem.MolFromSmarts("[OX2][OX2]"),
    "anhydride":              Chem.MolFromSmarts("C(=O)OC(=O)"),
}


def build_exact_ccd_mol(ccd: str) -> Chem.Mol:
    """Build RDKit molecule from embedded RCSB CCD atoms + exact bond orders and self-verify isomorphism."""
    spec = CCD_HEAVY_GRAPHS[ccd]
    rw = Chem.RWMol()
    for anm, el in spec["atoms"]:
        at = Chem.Atom(el)
        at.SetProp("ccd_name", anm)
        rw.AddAtom(at)
    bmap = {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE, "TRIP": Chem.BondType.TRIPLE}
    for i, j, bo in spec["bonds"]:
        rw.AddBond(i, j, bmap[bo])
    for a in rw.GetAtoms():
        if a.GetSymbol() == "N" and a.GetDegree() == 3:
            o_sing = [nb for nb in a.GetNeighbors() if nb.GetSymbol() == "O" and rw.GetBondBetweenAtoms(a.GetIdx(), nb.GetIdx()).GetBondType() == Chem.BondType.SINGLE and nb.GetDegree() == 1]
            o_doub = [nb for nb in a.GetNeighbors() if nb.GetSymbol() == "O" and rw.GetBondBetweenAtoms(a.GetIdx(), nb.GetIdx()).GetBondType() == Chem.BondType.DOUBLE and nb.GetDegree() == 1]
            if len(o_sing) == 1 and len(o_doub) == 1:
                a.SetFormalCharge(1)
                o_sing[0].SetFormalCharge(-1)
    g = rw.GetMol()
    Chem.SanitizeMol(g)

    ref_mol = Chem.MolFromSmiles(spec["ref_smiles"])
    assert ref_mol is not None
    assert ref_mol.GetNumHeavyAtoms() == g.GetNumHeavyAtoms(), f"Atom count mismatch for {ccd}"
    assert ref_mol.HasSubstructMatch(g) and g.HasSubstructMatch(ref_mol), (
        f"Embedded bond-order-strict CCD graph for {ccd} failed isomorphism self-check against official CCD SMILES"
    )
    match = ref_mol.GetSubstructMatch(g)
    assert len(match) == g.GetNumHeavyAtoms()
    for g_i, ref_i in enumerate(match):
        ref_mol.GetAtomWithIdx(ref_i).SetProp("ccd_name", g.GetAtomWithIdx(g_i).GetProp("ccd_name"))
    Chem.AssignStereochemistry(ref_mol, cleanIt=True, force=True)
    fresh = Chem.MolFromSmiles(spec["ref_smiles"])
    assert fresh.HasSubstructMatch(ref_mol, useChirality=True), f"Chiral CCD template for {ccd} failed useChirality=True check"
    return ref_mol


def assert_no_labile_bonds(name: str, mol: Chem.Mol):
    for lname, pat in LABILE_SMARTS.items():
        if mol.HasSubstructMatch(pat):
            raise AssertionError(f"Labile chemical motif '{lname}' detected in {name}")


def verify_protac_exit_atom_strict(mol: Chem.Mol, pid: str, ccd: str, expected_exit: str) -> str:
    """Bond-order-strict AND chirality-strict (useChirality=True, uniquify=False) regioisomer exit-atom verification.

    Using uniquify=False enumerates ALL symmetry-equivalent automorphic embeddings (e.g., enantiotopic THP C34/C35
    in achiral venetoclax LBM), eliminating SMILES-ordering dependence while strictly rejecting wrong regioisomers.
    """
    ref_g = build_exact_ccd_mol(ccd)
    matches = mol.GetSubstructMatches(ref_g, useChirality=True, uniquify=False)
    if not matches:
        raise AssertionError(
            f"Bond-order/chirality-strict CCD warhead {pid}/{ccd} NOT embedded in PROTAC (useChirality=True failed)"
        )
    valid_exits = []
    for match in matches:
        mset = set(match)
        attached = set()
        for ref_i, p_i in enumerate(match):
            for nb in mol.GetAtomWithIdx(p_i).GetNeighbors():
                if nb.GetIdx() not in mset:
                    attached.add(ref_g.GetAtomWithIdx(ref_i).GetProp("ccd_name"))
        valid_exits.append(attached)
    min_len = min(len(s) for s in valid_exits)
    min_sets = [s for s in valid_exits if len(s) == min_len]
    if {expected_exit} not in min_sets:
        raise AssertionError(
            f"Exit-atom mismatch for {pid}/{ccd}: found attachments {min_sets}, expected {{{expected_exit}}}"
        )
    return expected_exit


def assert_stereochemistry(name: str, mol: Chem.Mol):
    """Modern CIP stereochemical assertions (useLegacyImplementation=False) across clinical refs and all 6 PROTACs,
    including explicit trans-(1r,4r) 1,4-cyclohexane geometry and intact VH032 / CRBN glutarimide imide motifs."""
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    cips = [c for _, c in centers]

    if name.startswith("Venetoclax"):
        assert cips == [], f"Expected achiral Venetoclax, got {centers}"
    elif name.startswith("Sonrotoclax"):
        assert "?" not in cips, f"Unspecified stereocenter in Sonrotoclax (modern CIP): {centers}"
        assert mol.HasSubstructMatch(CYHEX_TRANS_OH_SMARTS, useChirality=True), "Sonrotoclax trans-(1r,4r) 1,4-cyclohexane missing!"
        assert len(cips) == 3 and cips[0] == "S", f"Expected (2S)-pyrrolidine + trans-(1r,4r) cyclohexane in Sonrotoclax, got {centers}"
    elif name.startswith("S-10r"):
        assert cips == ["S"], f"Expected S-10r (S), got {centers}"
    elif name.startswith("Navitoclax"):
        assert cips == ["R"], f"Expected Navitoclax (R), got {centers}"
    elif "Ven-C34-" in name:
        m_thp = mol.GetSubstructMatch(THP_C34_SMARTS)
        assert m_thp, f"C34-substituted PEG2-THP motif missing in {name}"
        c4_cip = mol.GetAtomWithIdx(m_thp[0]).GetProp("_CIPCode")
        c2_cip = mol.GetAtomWithIdx(m_thp[17]).GetProp("_CIPCode")
        assert (c2_cip, c4_cip) == ("S", "S"), f"Expected trans-(2S,4S)-THP in {name}, got (2{c2_cip},4{c4_cip})"
    elif "Sonro-OBP-" in name:
        m_pyrr = mol.GetSubstructMatch(SONRO_PYRR_UNSUB_SMARTS)
        assert m_pyrr, f"Sonrotoclax pyrrolidine missing in {name}"
        c2_cip = mol.GetAtomWithIdx(m_pyrr[9]).GetProp("_CIPCode")
        assert c2_cip == "S", f"Expected native (2S)-pyrrolidine in {name}, got {c2_cip}"
        assert mol.HasSubstructMatch(CYHEX_TRANS_OR_SMARTS, useChirality=True), (
            f"Explicit trans-(1r,4r) 1,4-cyclohexane PEG2-ether missing in {name}"
        )
    elif "Sonro-CCA-" in name:
        m_pyrr = mol.GetSubstructMatch(SONRO_PYRR_SMARTS)
        assert m_pyrr, f"CCA-substituted PEG2-oxypyrrolidine motif missing in {name}"
        c2_cip = mol.GetAtomWithIdx(m_pyrr[9]).GetProp("_CIPCode")
        c4_cip = mol.GetAtomWithIdx(m_pyrr[11]).GetProp("_CIPCode")
        assert (c2_cip, c4_cip) == ("S", "R"), f"Expected trans-(2S,4R)-4-oxypyrrolidine in {name}, got (2{c2_cip},4{c4_cip})"
        assert mol.HasSubstructMatch(CYHEX_TRANS_OH_SMARTS, useChirality=True), (
            f"Explicit trans-(1r,4r) 1,4-cyclohexane missing in {name}"
        )

    if "CRBN" in name:
        assert mol.HasSubstructMatch(CRBN_LEN_SMARTS), f"Intact lenalidomide glutarimide imide C(=O)NHC(=O) + C5-piperazine missing in {name}"
        assert cips.count("?") == 1, f"Expected ONLY the 1 racemic glutarimide stereocenter unassigned in {name}, got {centers}"
    elif "VHL" in name:
        assert "?" not in cips, f"Unexpected unassigned stereocenter in VHL PROTAC {name}: {centers}"
        vhl_match = mol.GetSubstructMatch(VHL_VH032_SMARTS)
        assert vhl_match, f"VH032 motif missing in VHL PROTAC {name}"
        tleu_cip = mol.GetAtomWithIdx(vhl_match[3]).GetProp("_CIPCode")
        hyp4_cip = mol.GetAtomWithIdx(vhl_match[12]).GetProp("_CIPCode")
        hyp2_cip = mol.GetAtomWithIdx(vhl_match[15]).GetProp("_CIPCode")
        assert (tleu_cip, hyp4_cip, hyp2_cip) == ("S", "R", "S"), (
            f"VHL VH032 stereochemistry error in {name}: expected (S,R,S), got ({tleu_cip},{hyp4_cip},{hyp2_cip})"
        )


def run_negative_control_unit_tests():
    """Six automated negative-control unit tests: inverted VHL, wrong exit atom, wrong bond order,
    labile THP acetal, glutarimide imide-to-carbon substitution, and unspecified 1,4-cyclohexane MUST raise AssertionError."""
    # 1. Inverted VHL C4-OH -> (S,S,S) diastereomer
    inv_vhl = VHL_AMIDE.replace("[C@H](O)", "[C@@H](O)", 1)
    bad_vhl_mol = Chem.MolFromSmiles(SONRO_OBP_VHL.replace(VHL_AMIDE, inv_vhl))
    assert bad_vhl_mol is not None
    try:
        assert_stereochemistry("NegTest-InvertedVHL (Sonro-OBP-VHL)", bad_vhl_mol)
        raise RuntimeError("Negative test 1 FAILED: inverted VHL C4-OH was NOT rejected!")
    except AssertionError as exc:
        assert "expected (S,R,S), got (S,S,S)" in str(exc)

    # 2. Wrong exit atom: attach on LBM C33 (THP C3) instead of C34/C35 (THP C2/C6)
    wrong_exit_smi = f"CC1(C)CCC(CN2CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NC[C@@H]5[C@H](C{PEG2_VHL})COCC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)=C(c2ccc(Cl)cc2)C1"
    wrong_exit_mol = Chem.MolFromSmiles(wrong_exit_smi)
    assert wrong_exit_mol is not None
    try:
        verify_protac_exit_atom_strict(wrong_exit_mol, "6O0K", "LBM", "C34")
        raise RuntimeError("Negative test 2 FAILED: wrong exit atom C33 was NOT rejected!")
    except AssertionError as exc:
        assert "Exit-atom mismatch" in str(exc)

    # 3. Wrong bond order: saturate venetoclax cyclohexene C=C double bond to single bond C-C
    wrong_bo_smi = VEN_C34_VHL.replace(")=C(c2ccc(Cl)cc2)C1", ")C(c2ccc(Cl)cc2)C1")
    wrong_bo_mol = Chem.MolFromSmiles(wrong_bo_smi)
    assert wrong_bo_mol is not None
    try:
        verify_protac_exit_atom_strict(wrong_bo_mol, "6O0K", "LBM", "C34")
        raise RuntimeError("Negative test 3 FAILED: saturated cyclohexene bond order was NOT rejected!")
    except AssertionError as exc:
        assert "NOT embedded" in str(exc)

    # 4. Labile acetal/hemiaminal guard: attach -O- directly onto THP C2 (LBM C34) creating an acetal
    acetal_smi = f"CC1(C)CCC(CN2CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NC[C@@H]5C[C@@H](OC{PEG2_VHL})OCC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)=C(c2ccc(Cl)cc2)C1"
    acetal_mol = Chem.MolFromSmiles(acetal_smi)
    assert acetal_mol is not None
    try:
        assert_no_labile_bonds("NegTest-THP-Acetal", acetal_mol)
        raise RuntimeError("Negative test 4 FAILED: labile THP acetal was NOT rejected!")
    except AssertionError as exc:
        assert "acetal_or_ketal" in str(exc)

    # 5. Glutarimide imide NH -> CH2 carbon substitution in CRBN recruiter MUST fail CRBN_LEN_SMARTS
    bad_crbn_smi = VEN_C34_CRBN.replace("NC7=O", "CC7=O")
    bad_crbn_mol = Chem.MolFromSmiles(bad_crbn_smi)
    assert bad_crbn_mol is not None
    try:
        assert_stereochemistry("NegTest-BrokenGlutarimide (Ven-C34-CRBN)", bad_crbn_mol)
        raise RuntimeError("Negative test 5 FAILED: carbon-substituted glutarimide was NOT rejected!")
    except AssertionError as exc:
        assert "glutarimide" in str(exc).lower()

    # 6. Unspecified 1,4-cyclohexane stereocenters in sonrotoclax MUST fail modern CIP check
    flat_cyhex_smi = SONROTOCLAX_SMI.replace("NC[C@H]5CC[C@](C)(O)CC5", "NCC5CCC(C)(O)CC5")
    flat_cyhex_mol = Chem.MolFromSmiles(flat_cyhex_smi)
    assert flat_cyhex_mol is not None
    try:
        assert_stereochemistry("Sonrotoclax (NegTest-FlatCyHex)", flat_cyhex_mol)
        raise RuntimeError("Negative test 6 FAILED: unspecified 1,4-cyclohexane stereocenters were NOT rejected!")
    except AssertionError as exc:
        assert "Unspecified stereocenter" in str(exc)

    print("[PASS] All 6 negative-control assertions verified (inverted VHL, wrong exit C33, wrong bond order, labile THP acetal, broken glutarimide, flat 1,4-cyclohexane -> AssertionError).")


def platelet_sparing_tier(name: str, series: str, e3: str) -> str:
    if "Navitoclax" in name:
        return "Dual BCL2/BCL-xL (Platelet-Toxic Ref)"
    if "Preclinical" in series:
        return "BCL2-Selective Preclinical Ref (Asp103)"
    if "Ref" in series:
        return "BCL2-Selective Clinical Ref (Asp103)"
    if "VHL" in e3 and "Lead" in series:
        return "Lead Double-Locked Wide-Portal (Asp103+VHL)"
    if "VHL" in e3:
        return "Double-Locked Platelet-Sparing (Asp103+VHL)"
    return "Warhead-Selective IMiD Synergy (Asp103+CRBN)"


def load_unicode_font(size: int, bold: bool = False):
    cands = (
        (
            "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
            "/Library/Fonts/Arial Unicode.ttf",
            "/System/Library/Fonts/Helvetica.ttc",
        )
        if bold
        else (
            "/System/Library/Fonts/Supplemental/Arial.ttf",
            "/Library/Fonts/Arial Unicode.ttf",
            "/System/Library/Fonts/Helvetica.ttc",
        )
    )
    for fp in cands:
        if Path(fp).exists():
            try:
                return ImageFont.truetype(fp, size)
            except Exception:
                continue
    return ImageFont.load_default()


def render_mol_grid_unicode(
    mols_sub: list[Chem.Mol],
    legends_sub: list[str],
    mols_per_row: int,
    tile_w: int,
    mol_h: int,
    caption_h: int,
    dopts: Draw.MolDrawOptions,
) -> Image.Image:
    """Render RDKit molecules with crisp PIL TrueType Unicode legends (preserving exact Å² and Å glyphs)."""
    n_rows = (len(mols_sub) + mols_per_row - 1) // mols_per_row
    tile_h = mol_h + caption_h
    grid = Image.new("RGB", (mols_per_row * tile_w, n_rows * tile_h), (255, 255, 255))
    draw = ImageDraw.Draw(grid)
    f_name = load_unicode_font(22, bold=True)
    f_meta = load_unicode_font(19, bold=False)

    for idx, (m, leg) in enumerate(zip(mols_sub, legends_sub)):
        r_i = idx // mols_per_row
        c_i = idx % mols_per_row
        x0 = c_i * tile_w
        y0 = r_i * tile_h
        mol_img = Draw.MolToImage(m, size=(tile_w, mol_h), options=dopts)
        grid.paste(mol_img, (x0, y0))
        lines = leg.split("\n")
        line1 = lines[0]
        line2 = lines[1] if len(lines) > 1 else ""
        b1 = draw.textbbox((0, 0), line1, font=f_name)
        w1 = b1[2] - b1[0]
        draw.text((x0 + (tile_w - w1) // 2, y0 + mol_h + 4), line1, fill=(15, 23, 42), font=f_name)
        if line2:
            b2 = draw.textbbox((0, 0), line2, font=f_meta)
            w2 = b2[2] - b2[0]
            draw.text((x0 + (tile_w - w2) // 2, y0 + mol_h + 33), line2, fill=(51, 65, 85), font=f_meta)
    return grid


def normalize_2d_coords(mol: Chem.Mol, target_bond_len: float = 1.5, tile_aspect: float = 3.0):
    """Generate clean 2D coordinates and rotate continuously (0-180 deg, 1 deg steps) to maximize
    rendered scale inside a wide horizontal tile (preventing diagonal/L-shaped 2D scale shrinkage)."""
    try:
        rdCoordGen.AddCoords(mol)
    except Exception:
        rdDepictor.Compute2DCoords(mol)
    conf = mol.GetConformer()
    n_at = mol.GetNumAtoms()
    if n_at == 0:
        return
    # Normalize mean bond length first
    blens = []
    for b in mol.GetBonds():
        p1 = conf.GetAtomPosition(b.GetBeginAtomIdx())
        p2 = conf.GetAtomPosition(b.GetEndAtomIdx())
        blens.append((p1 - p2).Length())
    scale = (target_bond_len / (sum(blens) / len(blens))) if blens and (sum(blens) / len(blens)) > 1e-4 else 1.0
    pts = [(conf.GetAtomPosition(i).x * scale, conf.GetAtomPosition(i).y * scale) for i in range(n_at)]

    # Continuous 1-degree rotation search maximizing rendered uniform scale = min(tile_aspect/dx, 1.0/dy)
    best_deg = 0
    best_score = -1.0
    for deg in range(180):
        rad = math.radians(deg)
        c, s = math.cos(rad), math.sin(rad)
        rxs = [x * c - y * s for x, y in pts]
        rys = [x * s + y * c for x, y in pts]
        dx = max(rxs) - min(rxs) + 1.2
        dy = max(rys) - min(rys) + 1.2
        fit_scale = min(tile_aspect / dx, 1.0 / dy)
        if fit_scale > best_score:
            best_score = fit_scale
            best_deg = deg

    rad = math.radians(best_deg)
    c, s = math.cos(rad), math.sin(rad)
    rxs = [x * c - y * s for x, y in pts]
    rys = [x * s + y * c for x, y in pts]
    cx = 0.5 * (max(rxs) + min(rxs))
    cy = 0.5 * (max(rys) + min(rys))
    for i in range(n_at):
        conf.SetAtomPosition(i, (rxs[i] - cx, rys[i] - cy, 0.0))


def main():
    run_negative_control_unit_tests()

    # Cross-check against tracked bcl2_pdb_sasa_summary.csv when present in workspace
    sasa_map = {}
    sasa_csv = BASE_DIR / "bcl2_pdb_sasa_summary.csv"
    if sasa_csv.exists():
        with open(sasa_csv, encoding="utf-8") as f:
            for r in csv.DictReader(f):
                sasa_map[(r["pdb_id"], r["ligand_ccd"])] = (r["top_exit_atom"], float(r["top_exit_pct_exposed"]))
    else:
        print("[INFO] Standalone mode: bcl2_pdb_sasa_summary.csv not in script directory; embedded CCD verification active.")

    rows, mols, legends = [], [], []
    print(f"\n{'Candidate':31s} | {'Exit':4s} | {'Formula':22s} | {'MW':8s} | {'cLogP':5s} | {'TPSA':6s} | {'HBD':3s} | {'HBA':3s} | {'Rot':3s} | {'BasN':4s} | {'Fsp3':4s} | {'Tier'}")
    print("-" * 160)

    rng = random.Random(13)
    for name, smi, series, warhead, e3, ref_pdb, ref_ccd, expected_exit, note in CANDIDATES:
        mol = Chem.MolFromSmiles(smi)
        assert mol is not None, f"Invalid SMILES for {name}"
        can_smi = Chem.MolToSmiles(mol, isomericSmiles=True)
        mol_can = Chem.MolFromSmiles(can_smi)
        assert mol_can is not None, f"Canonical SMILES failed re-parse for {name}"

        # Independent reference InChIKey verification
        ik = inchi.MolToInchiKey(mol_can)
        if name in EXPECTED_REF_INCHIKEYS:
            assert ik == EXPECTED_REF_INCHIKEYS[name], f"InChIKey mismatch for {name}: got {ik}, expected {EXPECTED_REF_INCHIKEYS[name]}"

        # Strict assertions on BOTH original and canonical SMILES!
        for m_chk in (mol, mol_can):
            assert_no_labile_bonds(name, m_chk)
            assert_stereochemistry(name, m_chk)

        exit_verified = "n/a"
        if ref_pdb and ref_ccd and expected_exit:
            exit_verified = verify_protac_exit_atom_strict(mol, ref_pdb, ref_ccd, expected_exit)
            # Round-trip canonical SMILES + 40 randomized equivalent SMILES (seed 13) automorphism stress test!
            verify_protac_exit_atom_strict(mol_can, ref_pdb, ref_ccd, expected_exit)
            for _ in range(40):
                rand_smi = Chem.MolToSmiles(mol_can, doRandom=True, isomericSmiles=True)
                rmol = Chem.MolFromSmiles(rand_smi)
                assert rmol is not None
                verify_protac_exit_atom_strict(rmol, ref_pdb, ref_ccd, expected_exit)
            if sasa_map and expected_exit in ("C34", "CCA"):
                csv_exit, _ = sasa_map[(ref_pdb, ref_ccd)]
                assert csv_exit == expected_exit, f"CSV exit mismatch for {ref_pdb}/{ref_ccd}: {csv_exit} != {expected_exit}"

        mw = round(Descriptors.MolWt(mol_can), 2)
        clogp = round(Crippen.MolLogP(mol_can), 2)
        tpsa = round(rdMolDescriptors.CalcTPSA(mol_can), 1)
        hbd = int(rdMolDescriptors.CalcNumHBD(mol_can))
        hba = int(rdMolDescriptors.CalcNumHBA(mol_can))
        rot = int(rdMolDescriptors.CalcNumRotatableBonds(mol_can))
        bas_n = len(mol_can.GetSubstructMatches(BASIC_AMINE_SMARTS))
        fsp3 = round(rdMolDescriptors.CalcFractionCSP3(mol_can), 2)
        formula = rdMolDescriptors.CalcMolFormula(mol_can)
        tier = platelet_sparing_tier(name, series, e3)

        print(f"{name:31s} | {exit_verified:4s} | {formula:22s} | {mw:8.2f} | {clogp:5.2f} | {tpsa:6.1f} | {hbd:3d} | {hba:3d} | {rot:3d} | {bas_n:4d} | {fsp3:4.2f} | {tier}")

        rows.append({
            "candidate": name,
            "series": series,
            "warhead": warhead,
            "e3_ligase": e3,
            "ref_pdb": ref_pdb or "",
            "ref_ccd": ref_ccd or "",
            "exit_atom_verified": exit_verified,
            "formula": formula,
            "inchikey": ik,
            "mw_da": mw,
            "clogp": clogp,
            "tpsa_a2": tpsa,
            "hbd": hbd,
            "hba": hba,
            "rotatable_bonds": rot,
            "basic_amines": bas_n,
            "fsp3": fsp3,
            "platelet_sparing_tier": tier,
            "design_note": note,
            "canonical_smiles": can_smi,
        })

        m2d = Chem.MolFromSmiles(can_smi)
        normalize_2d_coords(m2d, target_bond_len=1.5, tile_aspect=1040.0 / 345.0)
        mols.append(m2d)
        short_lbl = f"{name}\nMW {mw:,.2f} Da | cLogP {clogp:.2f} | TPSA {tpsa:.1f} \u00c5\u00b2 | HBD {hbd} | BasN {bas_n}"
        legends.append(short_lbl)

    print("[PASS] Canonical + 40 randomized SMILES (seed 13) round-trip exit-atom verification passed 246/246 across all 6 PROTACs.")
    print("[PASS] All 4 clinical/crystal reference InChIKeys matched RCSB CCD / FDA BEQALZI SPL verbatim.")

    out_csv = BASE_DIR / "bcl2_protac_candidates.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nWrote {len(rows)} validated candidates to {out_csv.name}")

    # Render crisp two-panel 300-DPI 2D structure figure with uniform horizontal scale & PIL Unicode legends
    dopts = Draw.MolDrawOptions()
    dopts.bondLineWidth = 2.2
    dopts.padding = 0.05
    dopts.fixedBondLength = 25.0

    img_a = render_mol_grid_unicode(mols[:4], legends[:4], mols_per_row=2, tile_w=1040, mol_h=355, caption_h=72, dopts=dopts)
    dopts_b = Draw.MolDrawOptions()
    dopts_b.bondLineWidth = 2.0
    dopts_b.padding = 0.04
    dopts_b.fixedBondLength = 21.0
    img_b = render_mol_grid_unicode(mols[4:], legends[4:], mols_per_row=2, tile_w=1040, mol_h=355, caption_h=72, dopts=dopts_b)

    pad_top = 64
    pad_mid = 64
    W = max(img_a.width, img_b.width)
    H = pad_top + img_a.height + pad_mid + img_b.height + 24
    canvas = Image.new("RGB", (W, H), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)
    f_hdr = load_unicode_font(28, bold=True)

    draw.text((28, 18), "A. Clinical & Preclinical Crystal Reference BCL-2 BH3 Mimetics (Exact CCD & trans-(1r,4r) Stereo)", fill=(17, 24, 39), font=f_hdr)
    canvas.paste(img_a, ((W - img_a.width) // 2, pad_top))

    y_b = pad_top + img_a.height + 16
    draw.line([(24, y_b), (W - 24, y_b)], fill=(209, 213, 219), width=2)
    draw.text((28, y_b + 12), "B. Six PEG2-Spacer BCL-2-Selective PROTAC Blueprints (Offline CCD, Modern CIP & Round-Trip Verified)", fill=(17, 24, 39), font=f_hdr)
    canvas.paste(img_b, ((W - img_b.width) // 2, y_b + pad_mid - 10))

    fig_path = FIG_DIR / "Figure4_BCL2_PROTAC_2D_Structures.png"
    canvas.save(fig_path, dpi=(300, 300))
    print(f"Saved {fig_path.name} ({canvas.width}x{canvas.height} px)")


if __name__ == "__main__":
    main()
