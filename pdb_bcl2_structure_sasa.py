"""Direct 3D mmCIF coordinate, P2/P4 resistance-pocket contact (with exact closest atom pairs),
160-point Fibonacci Shrake-Rupley SASA, and BCL-2 vs. BCL-xL surface-lysine accessibility audit
across 13 experimental human X-ray crystal structures (1.25-2.94 A).

Covers:
  - Venetoclax (LBM): 6O0K (WT, 1.62 A), 6O0L (G101V, 2.20 A), 6O0M (F104L, 1.75 A), 6O0P (G101A, 1.80 A)
  - Sonrotoclax (BGB-11417 / BEQALZI, 98I): 8HOG (WT, 1.80 A), 8HOH (G101V, 1.90 A), 8HOI (D103Y, 2.25 A)
  - Preclinical 2024 BCL-2 Inhibitors: 8HTS (S-10r/N2L, 1.25 A), 8HTR (S-9c/MWH, 1.60 A)
  - Dual BCL-2/BCL-xL Benchmark (Navitoclax 1XJ): 4LVT (BCL-2 WT, 2.05 A) vs 4QNQ (BCL-xL WT, 2.30 A)
  - Experimental VHL Ternary PROTAC Complexes (753b, YF8): 8FY1 (VCB/753b/BCL-2, 2.56 A) vs 8FY0 (VCB/753b/BCL-xL, 2.94 A)

Structural construct notes:
  - All 11 BCL-2 crystals are Delta-loop(35-91) BCL-2/BCL-xL flexible-loop chimeras lacking the C-terminal
    transmembrane anchor (aa 208-239, containing K218 and K239); K17 and K22 reside on the BH4 alpha-1 helix.
  - 4LVT auth_seq_id carries a +2 offset on aa 1-34 (K17/K22) and a +3 offset on aa 92-207 (pos101-152) to UniProt P10415.
"""

from __future__ import annotations

import csv
import math
import ssl
import urllib.request
from pathlib import Path

try:
    import certifi
    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except Exception:
    SSL_CTX = ssl.create_default_context()

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "pdb"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

VDW_RADII = {
    "H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47,
    "P": 1.80, "S": 1.80, "CL": 1.75, "BR": 1.85, "I": 1.98, "SE": 1.90,
}

# Crystal definitions:
# (pdb_id, year, res_A, target_protein, variant, lig_ccd, lig_name, target_chain, pocket_map, lys_offset)
# pocket_map maps canonical label -> auth_seq_id on target_chain
# Note: 4LVT carries +2 offset on aa 1-34 (lys_offset=2) and +3 offset on aa 92-207 (pos101=98..pos152=149)
BCL2_CANON_MAP = {"pos101": 101, "pos103": 103, "pos104": 104, "pos107": 107, "pos113": 113, "pos152": 152}
BCL2_4LVT_MAP  = {"pos101": 98,  "pos103": 100, "pos104": 101, "pos107": 104, "pos113": 110, "pos152": 149}
BCLXL_MAP      = {"pos101": 94,  "pos103": 96,  "pos104": 97,  "pos107": 100, "pos113": 104, "pos152": 145}

CRYSTALS = [
    ("6O0K", 2019, 1.62, "BCL-2",  "WT",    "LBM", "Venetoclax",         "A", BCL2_CANON_MAP, 0),
    ("6O0L", 2019, 2.20, "BCL-2",  "G101V", "LBM", "Venetoclax",         "A", BCL2_CANON_MAP, 0),
    ("6O0M", 2019, 1.75, "BCL-2",  "F104L", "LBM", "Venetoclax",         "A", BCL2_CANON_MAP, 0),
    ("6O0P", 2019, 1.80, "BCL-2",  "G101A", "LBM", "Venetoclax",         "A", BCL2_CANON_MAP, 0),
    ("8HOG", 2024, 1.80, "BCL-2",  "WT",    "98I", "Sonrotoclax",        "A", BCL2_CANON_MAP, 0),
    ("8HOH", 2024, 1.90, "BCL-2",  "G101V", "98I", "Sonrotoclax",        "A", BCL2_CANON_MAP, 0),
    ("8HOI", 2024, 2.25, "BCL-2",  "D103Y", "98I", "Sonrotoclax",        "A", BCL2_CANON_MAP, 0),
    ("8HTS", 2024, 1.25, "BCL-2",  "WT",    "N2L", "S-10r (Preclinical)", "A", BCL2_CANON_MAP, 0),
    ("8HTR", 2024, 1.60, "BCL-2",  "WT",    "MWH", "S-9c (Preclinical)",  "A", BCL2_CANON_MAP, 0),
    ("4LVT", 2013, 2.05, "BCL-2",  "WT",    "1XJ", "Navitoclax",         "A", BCL2_4LVT_MAP,  2),
    ("4QNQ", 2015, 2.30, "BCL-xL", "WT",    "1XJ", "Navitoclax",         "A", BCLXL_MAP,      0),
    ("8FY1", 2024, 2.56, "BCL-2",  "WT_Ternary_VCB",  "YF8", "753b PROTAC (VHL)", "D", BCL2_CANON_MAP, 0),
    ("8FY0", 2024, 2.94, "BCL-xL", "WT_Ternary_VCB",  "YF8", "753b PROTAC (VHL)", "D", BCLXL_MAP,      0),
]


def fibonacci_sphere(n_points: int = 160) -> list[tuple[float, float, float]]:
    golden_angle = math.pi * (3.0 - math.sqrt(5.0))
    pts = []
    for i in range(n_points):
        y = 1.0 - (i / float(n_points - 1)) * 2.0
        r = math.sqrt(max(0.0, 1.0 - y * y))
        theta = golden_angle * i
        pts.append((math.cos(theta) * r, y, math.sin(theta) * r))
    return pts


UNIT_SPHERE_160 = fibonacci_sphere(160)


def compute_sasa_subset(target_indices: list[int], atoms: list[dict], probe: float = 1.40) -> dict[int, float]:
    """Exact 160-point Fibonacci Shrake-Rupley SASA (A^2) for target_indices against all heavy atoms in `atoms`."""
    coords = [(a["x"], a["y"], a["z"]) for a in atoms]
    radii = [VDW_RADII.get(a["elem"], 1.70) + probe for a in atoms]
    out: dict[int, float] = {}
    for idx in target_indices:
        x0, y0, z0 = coords[idx]
        r0 = radii[idx]
        nbrs = []
        for j, (xj, yj, zj) in enumerate(coords):
            if j == idx:
                continue
            max_d = r0 + radii[j]
            dx = xj - x0
            if abs(dx) > max_d:
                continue
            dy = yj - y0
            if abs(dy) > max_d:
                continue
            dz = zj - z0
            if abs(dz) > max_d:
                continue
            if dx * dx + dy * dy + dz * dz < max_d * max_d:
                nbrs.append((xj, yj, zj, radii[j] * radii[j]))
        exposed = 0
        for ux, uy, uz in UNIT_SPHERE_160:
            px, py, pz = x0 + r0 * ux, y0 + r0 * uy, z0 + r0 * uz
            buried = False
            for xj, yj, zj, rj2 in nbrs:
                dx, dy, dz = px - xj, py - yj, pz - zj
                if dx * dx + dy * dy + dz * dz < rj2:
                    buried = True
                    break
            if not buried:
                exposed += 1
        out[idx] = round(4.0 * math.pi * (r0 * r0) * (exposed / 160.0), 3)
    return out


def fetch_cif(pdb_id: str) -> Path:
    fp = CACHE_DIR / f"{pdb_id}.cif"
    if not fp.exists():
        url = f"https://files.rcsb.org/download/{pdb_id}.cif"
        req = urllib.request.Request(url, headers={"User-Agent": "jmbailey-bio-bcl2/1.0"})
        with urllib.request.urlopen(req, timeout=30, context=SSL_CTX) as r:
            fp.write_bytes(r.read())
    return fp


def parse_cif_atoms(fp: Path) -> list[dict]:
    txt = fp.read_text(encoding="utf-8", errors="replace")
    cols: list[str] = []
    in_atom = False
    atoms: list[dict] = []
    for line in txt.splitlines():
        if line.startswith("loop_"):
            cols = []
            in_atom = False
        elif line.startswith("_atom_site."):
            cols.append(line.strip())
            in_atom = True
        elif in_atom and line.startswith(("ATOM ", "HETATM")):
            parts = line.split()
            if len(parts) < len(cols):
                continue
            rec = dict(zip(cols, parts))
            alt = rec.get("_atom_site.label_alt_id", ".")
            if alt not in (".", "?", "A"):
                continue
            elem = (rec.get("_atom_site.type_symbol") or "").upper()
            if elem == "H" or elem == "D":
                continue
            try:
                x = float(rec["_atom_site.Cartn_x"])
                y = float(rec["_atom_site.Cartn_y"])
                z = float(rec["_atom_site.Cartn_z"])
                seq_i = int(rec["_atom_site.auth_seq_id"])
            except Exception:
                continue
            atoms.append({
                "group": rec["_atom_site.group_PDB"],
                "chain": rec["_atom_site.auth_asym_id"],
                "resn": rec["_atom_site.label_comp_id"].upper(),
                "resi": seq_i,
                "name": rec["_atom_site.label_atom_id"].strip('"'),
                "elem": elem,
                "x": x, "y": y, "z": z,
            })
        elif in_atom and line.startswith("#"):
            in_atom = False
    return atoms


def dist(a: dict, b: dict) -> float:
    return math.sqrt((a["x"] - b["x"]) ** 2 + (a["y"] - b["y"]) ** 2 + (a["z"] - b["z"]) ** 2)


def min_dist_res(lig_atoms: list[dict], prot_atoms: list[dict], resi: int) -> tuple[float | None, str, str]:
    ratoms = [a for a in prot_atoms if a["resi"] == resi]
    if not ratoms:
        return None, "-", ""
    best = 999.0
    resn = ratoms[0]["resn"]
    best_pair = ""
    for la in lig_atoms:
        for pa in ratoms:
            d = dist(la, pa)
            if d < best:
                best = d
                best_pair = f"{pa['resn']}{resi}:{pa['name']}-{la['name']}"
    return round(best, 2), resn, best_pair


def main():
    summary_rows = []
    lysine_rows = []

    print(
        f"{'PDB':4s} | {'Prot':6s} | {'Var':14s} | {'Lig':3s} | {'Res':4s} | "
        f"{'d101':5s} | {'d103':5s} | {'d104':5s} | {'d107':5s} | {'d113':5s} | {'d152':5s} | "
        f"{'Lig%Exp':7s} | {'TopExit (SASA/%)':22s} | {'ClrA':5s} | {'Target Lys (NZ dist, SC SASA)'}"
    )
    print("-" * 168)

    for pdb_id, year, res_a, prot_name, variant, lig_ccd, lig_name, t_chain, pmap, lys_off in CRYSTALS:
        fp = fetch_cif(pdb_id)
        all_atoms = parse_cif_atoms(fp)

        prot_target = [a for a in all_atoms if a["group"] == "ATOM" and a["chain"] == t_chain]
        if "Ternary" in variant:
            prot_context = [a for a in all_atoms if a["group"] == "ATOM" and a["chain"] in ("A", "B", "C", t_chain)]
        else:
            prot_context = prot_target

        lig_atoms = [a for a in all_atoms if a["group"] == "HETATM" and a["resn"] == lig_ccd and a["chain"] == t_chain]
        if not lig_atoms:
            cand_ligs = [a for a in all_atoms if a["group"] == "HETATM" and a["resn"] == lig_ccd]
            assert cand_ligs, f"No ligand {lig_ccd} found in {pdb_id}"
            lig_atoms = cand_ligs

        # 1. Exact P2/P4 pocket resistance/selectivity contacts + closest atom pairs
        contacts = {}
        for k, resi in pmap.items():
            dmin, resn, pair = min_dist_res(lig_atoms, prot_target, resi)
            contacts[k] = (dmin, resn, pair)

        # 2. 160-point Fibonacci SASA for ligand (isolated vs complex)
        iso_sasa = compute_sasa_subset(list(range(len(lig_atoms))), lig_atoms)
        cplx_atoms = prot_context + lig_atoms
        lig_offset = len(prot_context)
        lig_cplx_idx = list(range(lig_offset, lig_offset + len(lig_atoms)))
        cplx_sasa = compute_sasa_subset(lig_cplx_idx, cplx_atoms)

        tot_iso = sum(iso_sasa.values())
        tot_cplx = sum(cplx_sasa.values())
        lig_pct_exp = round(100.0 * tot_cplx / tot_iso, 1) if tot_iso else 0.0

        atom_stats = []
        atom_stat_by_name = {}
        for i, la in enumerate(lig_atoms):
            s_iso = iso_sasa[i]
            s_cplx = cplx_sasa[lig_offset + i]
            pct = 100.0 * s_cplx / s_iso if s_iso > 1.0 else 0.0
            clr = min((dist(la, pa) for pa in prot_context), default=99.0)
            lig_nbrs = [lb for j, lb in enumerate(lig_atoms) if j != i and dist(la, lb) < 1.90]
            is_terminal_oxo = (
                la["elem"] == "O"
                and len(lig_nbrs) == 1
                and (lig_nbrs[0]["elem"] in ("S", "N", "P") or dist(la, lig_nbrs[0]) < 1.32)
            )
            entry = (la["name"], la["elem"], s_iso, s_cplx, pct, clr, i, is_terminal_oxo)
            atom_stats.append(entry)
            atom_stat_by_name[la["name"]] = entry

        viable = [x for x in atom_stats if x[1] in ("C", "N", "O") and x[2] >= 12.0 and not x[7]]
        viable.sort(key=lambda x: (x[3], x[4]), reverse=True)
        top_exit = viable[0]
        top3_str = "; ".join(f"{x[0]}({x[3]:.1f}A2/{x[4]:.0f}%/{x[5]:.1f}A)" for x in viable[:4])
        exit_atom_dict = lig_atoms[top_exit[6]]

        # 3. Surface Lysine SASA & distance audit on target chain
        lys_resis = sorted({a["resi"] for a in prot_target if a["resn"] == "LYS"})
        bb_names = {"N", "CA", "C", "O", "OXT"}
        lys_sc_indices = [
            idx for idx, a in enumerate(cplx_atoms)
            if a["group"] == "ATOM" and a["chain"] == t_chain and a["resn"] == "LYS" and a["name"] not in bb_names
        ]
        lys_sasa_map = compute_sasa_subset(lys_sc_indices, cplx_atoms)
        vhl_atoms = [a for a in all_atoms if a["group"] == "ATOM" and a["chain"] == "A"] if "Ternary" in variant else []

        lys_summ_parts = []
        n_lys_exposed_30a = 0
        k17_nz_atom = None
        for l_resi in lys_resis:
            canon_resi = l_resi + lys_off
            sc_idx = [idx for idx in lys_sc_indices if cplx_atoms[idx]["resi"] == l_resi]
            sc_sasa = round(sum(lys_sasa_map[idx] for idx in sc_idx), 1)
            nz_atoms = [cplx_atoms[idx] for idx in sc_idx if cplx_atoms[idx]["name"] == "NZ"]
            if nz_atoms:
                nz = nz_atoms[0]
                nz_resolved = True
                if prot_name == "BCL-2" and canon_resi == 17:
                    k17_nz_atom = nz
                d_exit = round(dist(exit_atom_dict, nz), 2)
                d_lig_min = round(min(dist(la, nz) for la in lig_atoms), 2)
                d_vhl = round(min(dist(va, nz) for va in vhl_atoms), 2) if vhl_atoms else ""
                accessible = (sc_sasa >= 40.0 and d_exit <= 30.0)
            else:
                # Never populate NZ-labeled columns with CA coordinates when NZ is disordered
                nz_resolved = False
                d_exit = ""
                d_lig_min = ""
                d_vhl = ""
                accessible = False
            if accessible:
                n_lys_exposed_30a += 1
            d_txt = f"{d_exit:.1f}A" if isinstance(d_exit, float) else "n/a"
            lys_summ_parts.append(f"K{canon_resi}({d_txt},{sc_sasa:.0f}A2{'' if nz_resolved else '*'})")
            lysine_rows.append({
                "pdb_id": pdb_id,
                "target_protein": prot_name,
                "variant": variant,
                "ligand_ccd": lig_ccd,
                "chain": t_chain,
                "auth_seq_id": l_resi,
                "canonical_uniprot_pos": canon_resi,
                "nz_resolved": nz_resolved,
                "sc_sasa_a2": sc_sasa,
                "exit_atom": top_exit[0],
                "dist_exit_to_nz_a": d_exit,
                "dist_lig_min_to_nz_a": d_lig_min,
                "dist_vhl_min_to_nz_a": d_vhl,
                "accessible_ge40_le30a": accessible,
            })

        def fmt_d(k):
            v = contacts[k][0]
            return f"{v:5.2f}" if v is not None else "  n/a"

        print(
            f"{pdb_id:4s} | {prot_name:6s} | {variant:14s} | {lig_ccd:3s} | {res_a:4.2f} | "
            f"{fmt_d('pos101')} | {fmt_d('pos103')} | {fmt_d('pos104')} | {fmt_d('pos107')} | {fmt_d('pos113')} | {fmt_d('pos152')} | "
            f"{lig_pct_exp:6.1f}% | {top_exit[0]:4s} ({top_exit[3]:5.1f}A2/{top_exit[4]:4.0f}%) | {top_exit[5]:5.2f} | {', '.join(lys_summ_parts)}"
        )

        # Log explicit atom-pair diagnostics for 8HOI D103Y, 6O0L G101V, and sonrotoclax OBP exposure
        if lig_ccd == "98I" and "OBP" in atom_stat_by_name:
            obp = atom_stat_by_name["OBP"]
            obp_k17 = round(dist(lig_atoms[obp[6]], k17_nz_atom), 2) if k17_nz_atom else None
            print(f"       -> [98I detail {pdb_id}] pos103_pair={contacts['pos103'][2]} ({contacts['pos103'][0]} A) | pos152_pair={contacts['pos152'][2]} ({contacts['pos152'][0]} A) | OBP: {obp[3]:.1f} A2 ({obp[4]:.1f}%), clr={obp[5]:.2f} A, OBP->K17={obp_k17} A")
        elif pdb_id in ("6O0K", "6O0L"):
            print(f"       -> [LBM detail {pdb_id}] pos103_pair={contacts['pos103'][2]} ({contacts['pos103'][0]} A) | pos152_pair={contacts['pos152'][2]} ({contacts['pos152'][0]} A)")

        summary_rows.append({
            "pdb_id": pdb_id,
            "release_year": year,
            "resolution_a": res_a,
            "target_protein": prot_name,
            "variant": variant,
            "ligand_ccd": lig_ccd,
            "ligand_name": lig_name,
            "target_chain": t_chain,
            "res101_label": f"{contacts['pos101'][1]}101" if prot_name == "BCL-2" else f"{contacts['pos101'][1]}94",
            "dist_pos101_a": contacts["pos101"][0] if contacts["pos101"][0] is not None else "",
            "res103_label": f"{contacts['pos103'][1]}103" if prot_name == "BCL-2" else f"{contacts['pos103'][1]}96",
            "dist_pos103_a": contacts["pos103"][0] if contacts["pos103"][0] is not None else "",
            "pos103_closest_pair": contacts["pos103"][2],
            "res104_label": f"{contacts['pos104'][1]}104" if prot_name == "BCL-2" else f"{contacts['pos104'][1]}97",
            "dist_pos104_a": contacts["pos104"][0] if contacts["pos104"][0] is not None else "",
            "dist_pos107_a": contacts["pos107"][0] if contacts["pos107"][0] is not None else "",
            "dist_pos113_a": contacts["pos113"][0] if contacts["pos113"][0] is not None else "",
            "res152_label": f"{contacts['pos152'][1]}152" if prot_name == "BCL-2" else f"{contacts['pos152'][1]}145",
            "dist_pos152_a": contacts["pos152"][0] if contacts["pos152"][0] is not None else "",
            "pos152_closest_pair": contacts["pos152"][2],
            "lig_total_sasa_iso_a2": round(tot_iso, 1),
            "lig_total_sasa_cplx_a2": round(tot_cplx, 1),
            "lig_pct_exposed": lig_pct_exp,
            "top_exit_atom": top_exit[0],
            "top_exit_elem": top_exit[1],
            "top_exit_sasa_a2": round(top_exit[3], 1),
            "top_exit_pct_exposed": round(top_exit[4], 1),
            "top_exit_clearance_a": round(top_exit[5], 2),
            "top4_exit_atoms": top3_str,
            "total_target_lysines_in_crystal": len(lys_resis),
            "accessible_lysines_ge40_le30a": n_lys_exposed_30a,
        })

    assert all(r["nz_resolved"] for r in lysine_rows), "Unexpected unresolved NZ coordinate in 13-crystal lysine audit!"

    out_sum = BASE_DIR / "bcl2_pdb_sasa_summary.csv"
    with open(out_sum, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)

    out_lys = BASE_DIR / "bcl2_pdb_lysines.csv"
    with open(out_lys, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(lysine_rows[0].keys()))
        w.writeheader()
        w.writerows(lysine_rows)

    print(f"\nWrote {len(summary_rows)} rows to {out_sum.name} and {len(lysine_rows)} rows to {out_lys.name} (30/30 NZ resolved)")


if __name__ == "__main__":
    main()
