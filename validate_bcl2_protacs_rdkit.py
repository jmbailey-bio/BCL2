"""Standalone offline RDKit physicochemical validation, embedded RCSB CCD bond-order-strict exit-atom
and CIP stereochemical verification (with automated negative-control AssertionError tests), and
uniformly scaled 300-DPI 2D structure rendering for clinical BCL2 inhibitors and 6 platelet-sparing PROTACs."""

from __future__ import annotations

import csv
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Draw, rdCoordGen, rdDepictor, rdMolDescriptors

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Official RCSB CCD canonical SMILES verified live from:
#   6O0K/6O0L/6O0M/6O0P (LBM: venetoclax), 8HOG/8HOH/8HOI (98I: sonrotoclax/BGB-11417),
#   8HTS (N2L: S-10r, 1.25 A), 4LVT/4QNQ (1XJ: navitoclax/ABT-263)
VENETOCLAX_SMI  = "CC1(C)CCC(CN2CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NCC5CCOCC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)=C(c2ccc(Cl)cc2)C1"
SONROTOCLAX_SMI = "CC(C)c1ccccc1[C@@H]1CCCN1C1CC2(CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NCC5CCC(C)(O)CC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)C1"
S10R_SMI        = "O=C(NS(=O)(=O)c1ccc(NCC2CCOCC2)c([N+](=O)[O-])c1)c1ccc(N2CCC3(CC2)CC(N2CCC[C@H]2c2ccccc2C2CC2)C3)cc1Oc1cnc2[nH]ccc2c1"
NAVITOCLAX_SMI  = "CC1(C)CCC(c2ccc(Cl)cc2)=C(CN2CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(N[C@H](CCN5CCOCC5)CSc5ccccc5)c(S(=O)(=O)C(F)(F)F)c4)cc3)CC2)C1"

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
#  - VHL VH032 hydroxyproline amide: exact (S,R,S) stereocenters; platelet-sparing (minimal platelet VHL!)
#  - CRBN lenalidomide C5-piperazine: racemic glutarimide (rapid physiological epimerization); IMiD MM/DLBCL synergy
VHL_AMIDE = "C(=O)N[C@@H](C(C)(C)C)C(=O)N6C[C@H](O)C[C@H]6C(=O)NCc6ccc(-c7scnc7C)cc6"
CRBN_PIP  = "N6CCN(c7ccc8c(c7)CN(C7CCC(=O)NC7=O)C8=O)CC6"

# Six platelet-sparing BCL2-selective PROTAC blueprints anchored strictly to verified high-SASA exit atoms:
# Series 1: Venetoclax (6O0K LBM C34, THP C2: 34.7 A2 / 90.2%, 4.44 A clr, 21.7 A to K17; C-linked trans-(2R,4S)-carboxymethyl-THP -> 0 acetal/hemiaminal)
VEN_C34_VHL  = f"CC1(C)CCC(CN2CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NC[C@@H]5C[C@H](C{VHL_AMIDE})OCC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)=C(c2ccc(Cl)cc2)C1"
VEN_C34_CRBN = f"CC1(C)CCC(CN2CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NC[C@@H]5C[C@H](CC(=O){CRBN_PIP})OCC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)=C(c2ccc(Cl)cc2)C1"

# Series 2: Sonrotoclax K17-proximal P4-tail portal (8HOG/8HOH 98I OBP -OH: 26.1 A2 / 60.9%, 4.35 A clr, 17.3 A to K17; O-alkylated ether -> 0 new chiral centers, overcomes G101V/D103Y)
SONRO_OBP_VHL  = f"CC(C)c1ccccc1[C@@H]1CCCN1C1CC2(CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NCC5CCC(C)(OC{VHL_AMIDE})CC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)C1"
SONRO_OBP_CRBN = f"CC(C)c1ccccc1[C@@H]1CCCN1C1CC2(CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NCC5CCC(C)(OCC(=O){CRBN_PIP})CC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)C1"

# Series 3: Sonrotoclax wide-portal P2-groove vector (8HOG/8HOH/8HOI 98I CCA pyrrolidine C4: 34.0-38.5 A2 / 85-96%, 5.38-5.45 A clr, 28.6-29.8 A to K17; exact trans-(2S,4R)-4-oxypyrrolidine -> 0 hemiaminal)
SONRO_CCA_VHL  = f"CC(C)c1ccccc1[C@@H]1C[C@@H](OC{VHL_AMIDE})CN1C1CC2(CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NCC5CCC(C)(O)CC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)C1"
SONRO_CCA_CRBN = f"CC(C)c1ccccc1[C@@H]1C[C@@H](OCC(=O){CRBN_PIP})CN1C1CC2(CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NCC5CCC(C)(O)CC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)C1"

CANDIDATES = [
    ("Venetoclax (Ref, 6O0K)",    VENETOCLAX_SMI,  "Ref Clinical (FDA CLL/AML)",   "Venetoclax (LBM)",  "None",
     None, None, None,
     "FDA-approved BCL2-selective SOC (Asp103 2.77A); loses G101V affinity via Glu152 flip (3.35A); C34 90.2% SASA"),
    ("Sonrotoclax (Ref, 8HOG)",   SONROTOCLAX_SMI, "Ref Clinical (Ph3 G101V/D103Y)","Sonrotoclax (98I)", "None",
     None, None, None,
     "Next-gen BCL2-selective inhibitor (Glu152 5.71-5.84A clearance in WT/G101V); dual OBP (17.3A->K17) & CCA (90-96%) portals"),
    ("S-10r (Ref, 8HTS 1.25A)",   S10R_SMI,        "Ref Preclinical (1.25A)",      "S-10r (N2L)",       "None",
     None, None, None,
     "Highest-resolution 2024 BCL2 crystal (1.25A); Asp103 2.84A, Glu152 5.68A; unobstructed C36 portal (83.9%, 5.48A clr)"),
    ("Navitoclax (Ref, 4LVT)",    NAVITOCLAX_SMI,  "Ref Clinical (Dual BCL-xL)",   "Navitoclax (1XJ)",  "None",
     None, None, None,
     "Dual BCL2/BCL-xL negative control (no Asp103 azaindole); severe clinical & FAERS thrombocytopenia (15.05%)"),
    ("BCL2-PROTAC-1 (Ven-C34-VHL)",   VEN_C34_VHL,
     "Series 1 (WT P4-Tail)", "Venetoclax (6O0K C34)", "VHL (VH032)",
     "6O0K", "LBM", "C34",
     "Double-locked platelet-sparing WT design (Asp103 warhead + platelet-deficient VHL); C-linked (2R,4S)-THP; 21.7A to K17"),
    ("BCL2-PROTAC-2 (Ven-C34-CRBN)",  VEN_C34_CRBN,
     "Series 1 (WT P4-Tail)", "Venetoclax (6O0K C34)", "CRBN (Lenalidomide C5)",
     "6O0K", "LBM", "C34",
     "Lowest-MW WT BCL2-selective CRBN degrader (1,236.9 Da); IMiD IKZF1/3 synergy for t(11;14) MM/DLBCL; C-linked THP"),
    ("BCL2-PROTAC-3 (Sonro-OBP-VHL)", SONRO_OBP_VHL,
     "Series 2 (Lead Pan-Mutant K17)", "Sonrotoclax (8HOG OBP)", "VHL (VH032)",
     "8HOG", "98I", "OBP",
     "LEAD double-locked G101V/D103Y-active VHL PROTAC; shortest 17.3A reach to sole exposed K17; O-alkylated native -OH"),
    ("BCL2-PROTAC-4 (Sonro-OBP-CRBN)", SONRO_OBP_CRBN,
     "Series 2 (Pan-Mutant K17)", "Sonrotoclax (8HOG OBP)", "CRBN (Lenalidomide C5)",
     "8HOG", "98I", "OBP",
     "Pan-mutant G101V/D103Y K17-proximal CRBN degrader (17.3A to K17); IMiD synergy; zero new ring stereocenters"),
    ("BCL2-PROTAC-5 (Sonro-CCA-VHL)", SONRO_CCA_VHL,
     "Series 3 (Pan-Mutant P2-Portal)", "Sonrotoclax (8HOH CCA)", "VHL (VH032)",
     "8HOH", "98I", "CCA",
     "Widest unobstructed G101V/D103Y P2 portal (CCA 90-96% SASA, 5.44A clr, 28.6A to K17 matching 8FY1); trans-(2S,4R)-4-oxy"),
    ("BCL2-PROTAC-6 (Sonro-CCA-CRBN)", SONRO_CCA_CRBN,
     "Series 3 (Pan-Mutant P2-Portal)", "Sonrotoclax (8HOH CCA)", "CRBN (Lenalidomide C5)",
     "8HOH", "98I", "CCA",
     "Orthogonal wide-portal pan-mutant CRBN benchmark (CCA 5.44A clr); exact trans-(2S,4R)-4-oxypyrrolidine ether"),
]

# Rule-based SMARTS checks
BASIC_AMINE_SMARTS = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=*);!$(N#*)]")
VHL_VH032_SMARTS = Chem.MolFromSmarts("O=C(N[C;H1](C(C)(C)C)C(=O)N1C[C;H1](O)C[C;H1]1C(=O)NCc2ccc(-c3scnc3C)cc2)")
THP_C34_SMARTS = Chem.MolFromSmarts("[C;R]1(CNc2ccc(S(=O)(=O)N)cc2[N+](=O)[O-])C[C;R](CC(=O))OCC1")
SONRO_PYRR_SMARTS = Chem.MolFromSmarts("CC(C)c1ccccc1[C;R]2C[C;R](OCC(=O))CN2")
SONRO_PYRR_UNSUB_SMARTS = Chem.MolFromSmarts("CC(C)c1ccccc1[C;R]2CCCN2")

# Chemical stability / labile-bond guard SMARTS (MUST be zero matches in every candidate!)
LABILE_SMARTS = {
    "hemiaminal_or_aminal_O": Chem.MolFromSmarts("[CX4]([NX3;!$(NC=O);!$(NS=O)])([OX2])"),
    "acetal_or_ketal":        Chem.MolFromSmarts("[CX4]([OX2])([OX2])"),
    "aminal":                 Chem.MolFromSmarts("[CX4]([NX3])([NX3])"),
    "peroxide":               Chem.MolFromSmarts("[OX2][OX2]"),
    "anhydride":              Chem.MolFromSmarts("C(=O)OC(=O)"),
}


def build_exact_ccd_mol(ccd: str) -> Chem.Mol:
    """Build RDKit molecule from embedded RCSB CCD atoms + exact bond orders and self-verify isomorphism with useChirality=False/True."""
    spec = CCD_HEAVY_GRAPHS[ccd]
    rw = Chem.RWMol()
    for anm, el in spec["atoms"]:
        at = Chem.Atom(el)
        at.SetProp("ccd_name", anm)
        rw.AddAtom(at)
    bmap = {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE, "TRIP": Chem.BondType.TRIPLE}
    for i, j, bo in spec["bonds"]:
        rw.AddBond(i, j, bmap[bo])
    # Fix formal charges on nitro group N(=O)O -> [N+](=O)[O-] so RDKit sanitization preserves exact bond orders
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
    # Map verified CCD atom names onto the stereochemically exact ref_mol (preserving exact bond orders & native CIP chirality)
    match = ref_mol.GetSubstructMatch(g)
    assert len(match) == g.GetNumHeavyAtoms()
    for g_i, ref_i in enumerate(match):
        ref_mol.GetAtomWithIdx(ref_i).SetProp("ccd_name", g.GetAtomWithIdx(g_i).GetProp("ccd_name"))
    Chem.AssignStereochemistry(ref_mol, cleanIt=True, force=True)
    # Self-verify useChirality=True match against a fresh parse of ref_smiles
    fresh = Chem.MolFromSmiles(spec["ref_smiles"])
    assert fresh.HasSubstructMatch(ref_mol, useChirality=True), f"Chiral CCD template for {ccd} failed useChirality=True check"
    return ref_mol


def assert_no_labile_bonds(name: str, mol: Chem.Mol):
    for lname, pat in LABILE_SMARTS.items():
        if mol.HasSubstructMatch(pat):
            raise AssertionError(f"Labile chemical motif '{lname}' detected in {name}")


def verify_protac_exit_atom_strict(mol: Chem.Mol, pid: str, ccd: str, expected_exit: str) -> str:
    """Bond-order-strict AND chirality-strict (useChirality=True) regioisomer exit-atom verification."""
    ref_g = build_exact_ccd_mol(ccd)
    # Note: for LBM C34 and 98I CCA, attaching a substituent to a prochiral CH2 creates a stereocenter on the exit atom,
    # while native warhead stereocenters (98I pyrrolidine C2 = S) MUST remain strictly matched with useChirality=True!
    matches = mol.GetSubstructMatches(ref_g, useChirality=True)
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
    # Pick minimum-attachment embedding (uniquely identifies exit atom; handles symmetric ring automorphisms)
    min_len = min(len(s) for s in valid_exits)
    min_sets = [s for s in valid_exits if len(s) == min_len]
    if {expected_exit} not in min_sets:
        raise AssertionError(
            f"Exit-atom mismatch for {pid}/{ccd}: found attachments {min_sets}, expected {{{expected_exit}}}"
        )
    return expected_exit


def assert_stereochemistry(name: str, mol: Chem.Mol):
    """Explicit RDKit CIP stereochemistry assertions across clinical references and all 6 PROTACs."""
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
    cips = [c for _, c in centers]

    if name.startswith("Venetoclax"):
        assert cips == [], f"Expected achiral Venetoclax, got {centers}"
    elif name.startswith("Sonrotoclax"):
        assert cips == ["S"], f"Expected Sonrotoclax (S), got {centers}"
    elif name.startswith("S-10r"):
        assert cips == ["S"], f"Expected S-10r (S), got {centers}"
    elif name.startswith("Navitoclax"):
        assert cips == ["R"], f"Expected Navitoclax (R), got {centers}"
    elif "Ven-C34-" in name:
        m_thp = mol.GetSubstructMatch(THP_C34_SMARTS)
        assert m_thp, f"C34-substituted THP motif missing in {name}"
        c4_cip = mol.GetAtomWithIdx(m_thp[0]).GetProp("_CIPCode")
        c2_cip = mol.GetAtomWithIdx(m_thp[17]).GetProp("_CIPCode")
        assert (c2_cip, c4_cip) == ("R", "S"), f"Expected (2R,4S)-THP in {name}, got (2{c2_cip},4{c4_cip})"
    elif "Sonro-OBP-" in name:
        m_pyrr = mol.GetSubstructMatch(SONRO_PYRR_UNSUB_SMARTS)
        assert m_pyrr, f"Sonrotoclax pyrrolidine missing in {name}"
        c2_cip = mol.GetAtomWithIdx(m_pyrr[9]).GetProp("_CIPCode")
        assert c2_cip == "S", f"Expected native (2S)-pyrrolidine in {name}, got {c2_cip}"
    elif "Sonro-CCA-" in name:
        m_pyrr = mol.GetSubstructMatch(SONRO_PYRR_SMARTS)
        assert m_pyrr, f"CCA-substituted pyrrolidine motif missing in {name}"
        c2_cip = mol.GetAtomWithIdx(m_pyrr[9]).GetProp("_CIPCode")
        c4_cip = mol.GetAtomWithIdx(m_pyrr[11]).GetProp("_CIPCode")
        assert (c2_cip, c4_cip) == ("S", "R"), f"Expected trans-(2S,4R)-4-oxypyrrolidine in {name}, got (2{c2_cip},4{c4_cip})"

    if "CRBN" in name:
        assert cips.count("?") == 1, f"Expected exactly 1 racemic glutarimide stereocenter in {name}, got {centers}"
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
    """Four automated negative-control unit tests: inverted VHL, wrong exit atom, wrong bond order, and labile acetal MUST raise AssertionError."""
    # 1. Inverted VHL C4-OH -> (S,S,S) diastereomer
    inv_vhl = VHL_AMIDE.replace("[C@H](O)", "[C@@H](O)", 1)
    bad_vhl_mol = Chem.MolFromSmiles(SONRO_OBP_VHL.replace(VHL_AMIDE, inv_vhl))
    assert bad_vhl_mol is not None
    try:
        assert_stereochemistry("NegTest-InvertedVHL (Sonro-OBP-VHL)", bad_vhl_mol)
        raise RuntimeError("Negative test 1 FAILED: inverted VHL C4-OH was NOT rejected!")
    except AssertionError as exc:
        assert "expected (S,R,S), got (S,S,S)" in str(exc)

    # 2. Wrong exit atom: attach on LBM C33 (THP C3) instead of C34 (THP C2)
    wrong_exit_smi = f"CC1(C)CCC(CN2CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NC[C@@H]5[C@H](CC{VHL_AMIDE})COCC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)=C(c2ccc(Cl)cc2)C1"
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
    acetal_smi = f"CC1(C)CCC(CN2CCN(c3ccc(C(=O)NS(=O)(=O)c4ccc(NC[C@@H]5C[C@H](OC{VHL_AMIDE})OCC5)c([N+](=O)[O-])c4)c(Oc4cnc5[nH]ccc5c4)c3)CC2)=C(c2ccc(Cl)cc2)C1"
    acetal_mol = Chem.MolFromSmiles(acetal_smi)
    assert acetal_mol is not None
    try:
        assert_no_labile_bonds("NegTest-THP-Acetal", acetal_mol)
        raise RuntimeError("Negative test 4 FAILED: labile THP acetal was NOT rejected!")
    except AssertionError as exc:
        assert "acetal_or_ketal" in str(exc)

    print("[PASS] All 4 negative-control assertions verified (inverted VHL, wrong exit C33, wrong bond order, labile THP acetal -> AssertionError).")


def platelet_sparing_tier(name: str, series: str, e3: str) -> str:
    if "Navitoclax" in name:
        return "Dual BCL2/BCL-xL (Platelet-Toxic Ref)"
    if "Ref" in series:
        return "BCL2-Selective Clinical Ref (Asp103)"
    if "VHL" in e3 and "Lead" in series:
        return "Lead Double-Locked Pan-Mutant (Asp103+VHL)"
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


def normalize_2d_coords(mol: Chem.Mol, target_bond_len: float = 1.5):
    try:
        rdCoordGen.AddCoords(mol)
    except Exception:
        rdDepictor.Compute2DCoords(mol)
    conf = mol.GetConformer()
    # Orient molecule along its horizontal principal axis so wide tiles maximize chemical legibility
    xs = [conf.GetAtomPosition(i).x for i in range(mol.GetNumAtoms())]
    ys = [conf.GetAtomPosition(i).y for i in range(mol.GetNumAtoms())]
    if xs and (max(ys) - min(ys)) > (max(xs) - min(xs)):
        for i in range(mol.GetNumAtoms()):
            p = conf.GetAtomPosition(i)
            conf.SetAtomPosition(i, (-p.y, p.x, 0.0))
    blens = []
    for b in mol.GetBonds():
        p1 = conf.GetAtomPosition(b.GetBeginAtomIdx())
        p2 = conf.GetAtomPosition(b.GetEndAtomIdx())
        blens.append((p1 - p2).Length())
    if blens:
        avg_len = sum(blens) / len(blens)
        if avg_len > 1e-4:
            scale = target_bond_len / avg_len
            for i in range(mol.GetNumAtoms()):
                p = conf.GetAtomPosition(i)
                conf.SetAtomPosition(i, (p.x * scale, p.y * scale, 0.0))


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
    print(f"\n{'Candidate':31s} | {'Exit':4s} | {'Formula':22s} | {'MW':7s} | {'cLogP':5s} | {'TPSA':6s} | {'HBD':3s} | {'HBA':3s} | {'Rot':3s} | {'BasN':4s} | {'Fsp3':4s} | {'Tier'}")
    print("-" * 158)

    for name, smi, series, warhead, e3, ref_pdb, ref_ccd, expected_exit, note in CANDIDATES:
        mol = Chem.MolFromSmiles(smi)
        assert mol is not None, f"Invalid SMILES for {name}"
        can_smi = Chem.MolToSmiles(mol, isomericSmiles=True)

        # Strict assertions
        assert_no_labile_bonds(name, mol)
        assert_stereochemistry(name, mol)

        exit_verified = "n/a"
        if ref_pdb and ref_ccd and expected_exit:
            exit_verified = verify_protac_exit_atom_strict(mol, ref_pdb, ref_ccd, expected_exit)
            # Confirm top-portal candidates match bcl2_pdb_sasa_summary.csv directly when present
            if sasa_map and expected_exit in ("C34", "CCA"):
                csv_exit, _ = sasa_map[(ref_pdb, ref_ccd)]
                assert csv_exit == expected_exit, f"CSV exit mismatch for {ref_pdb}/{ref_ccd}: {csv_exit} != {expected_exit}"

        mw = round(Descriptors.MolWt(mol), 2)
        clogp = round(Crippen.MolLogP(mol), 2)
        tpsa = round(rdMolDescriptors.CalcTPSA(mol), 1)
        hbd = int(rdMolDescriptors.CalcNumHBD(mol))
        hba = int(rdMolDescriptors.CalcNumHBA(mol))
        rot = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
        bas_n = len(mol.GetSubstructMatches(BASIC_AMINE_SMARTS))
        fsp3 = round(rdMolDescriptors.CalcFractionCSP3(mol), 2)
        formula = rdMolDescriptors.CalcMolFormula(mol)
        tier = platelet_sparing_tier(name, series, e3)

        print(f"{name:31s} | {exit_verified:4s} | {formula:22s} | {mw:7.2f} | {clogp:5.2f} | {tpsa:6.1f} | {hbd:3d} | {hba:3d} | {rot:3d} | {bas_n:4d} | {fsp3:4.2f} | {tier}")

        rows.append({
            "candidate": name,
            "series": series,
            "warhead": warhead,
            "e3_ligase": e3,
            "ref_pdb": ref_pdb or "",
            "ref_ccd": ref_ccd or "",
            "exit_atom_verified": exit_verified,
            "formula": formula,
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
        normalize_2d_coords(m2d, target_bond_len=1.5)
        mols.append(m2d)
        short_lbl = f"{name}\nMW {mw:.2f} Da | cLogP {clogp:.2f} | TPSA {tpsa:.1f} \u00c5\u00b2 | HBD {hbd} | BasN {bas_n}"
        legends.append(short_lbl)

    out_csv = BASE_DIR / "bcl2_protac_candidates.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nWrote {len(rows)} validated candidates to {out_csv.name}")

    # Render crisp two-panel 300-DPI 2D structure figure with PIL Unicode legends (Å², Å)
    dopts = Draw.MolDrawOptions()
    dopts.bondLineWidth = 2.2
    dopts.padding = 0.06
    dopts.fixedBondLength = 26.0

    img_a = render_mol_grid_unicode(mols[:4], legends[:4], mols_per_row=2, tile_w=1040, mol_h=355, caption_h=72, dopts=dopts)
    dopts_b = Draw.MolDrawOptions()
    dopts_b.bondLineWidth = 2.0
    dopts_b.padding = 0.05
    dopts_b.fixedBondLength = 22.0
    img_b = render_mol_grid_unicode(mols[4:], legends[4:], mols_per_row=2, tile_w=1040, mol_h=345, caption_h=72, dopts=dopts_b)

    pad_top = 64
    pad_mid = 64
    W = max(img_a.width, img_b.width)
    H = pad_top + img_a.height + pad_mid + img_b.height + 24
    canvas = Image.new("RGB", (W, H), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)
    f_hdr = load_unicode_font(28, bold=True)

    draw.text((28, 18), "A. Clinical & Crystal Reference BCL2-Family BH3 Mimetics (Exact RCSB CCD Structures)", fill=(17, 24, 39), font=f_hdr)
    canvas.paste(img_a, ((W - img_a.width) // 2, pad_top))

    y_b = pad_top + img_a.height + 16
    draw.line([(24, y_b), (W - 24, y_b)], fill=(209, 213, 219), width=2)
    draw.text((28, y_b + 12), "B. Six Platelet-Sparing BCL2-Selective PROTAC Blueprints (Offline CCD & CIP Verified)", fill=(17, 24, 39), font=f_hdr)
    canvas.paste(img_b, ((W - img_b.width) // 2, y_b + pad_mid - 10))

    fig_path = FIG_DIR / "Figure4_BCL2_PROTAC_2D_Structures.png"
    canvas.save(fig_path, dpi=(300, 300))
    print(f"Saved {fig_path.name} ({canvas.width}x{canvas.height} px)")


if __name__ == "__main__":
    main()
