#!/usr/bin/env python3
"""Pillar 4: 19-Structure Dual-Pocket (Orthosteric ATP + Allosteric Myristoyl STAMP) 3D Atlas
of ABL1 (UniProt P00519-1 / P00519-2) & Dynamic gemmi Biological-Assembly / Lattice SASA.

Computes directly from 19 experimental RCSB PDB mmCIF structures (15 human P00519 + 4 murine
P00520 complexes including engineered D363N autoinhibited SH3-SH2-KD fragment 1OPK, ponatinib
WT/T315I 3OXZ/3IK3, and GNF-2 3K5V, explicitly annotated by species/UniProt accession and exact
resolved kinase-domain sequence identity over canonical 1a residues 235-510):
  1. Programmatic hinge-motif alignment ('TEFMT' / 'IEFMT' -> canonical isoform 1a T315/I315)
     eliminating all isoform 1a (P00519-1) vs isoform 1b (P00519-2, +19 residue offset; e.g.,
     T315I = T334I, D363N = D382N, A337V = A356V, P465S = P484S, V468F = V487F, I502L = I521L)
     numbering ambiguities.
  2. Conserved catalytic-core C-alpha Kabsch superposition onto 3IK3 (T315I + ponatinib) and
     5MO4 (T315I + D363N + asciminib + nilotinib), reporting BOTH native within-crystal distances
     (including native co-ligand separation and native myristoyl-hotspot contacts, e.g. 2.80 A in
     7N9G) AND cross-crystal superposed distances (explicitly separating 7N9G's 0.46 A superposed
     steric clash against 5MO4 bent-alphaI I502 from native contacts).
  3. Quantitative Modi-Dunbrack D1/D2 DFG-in/out classification (PMID: 30867294) and alphaI-helix
     bend check.
  4. Exact 160-point Fibonacci Shrake-Rupley SASA (1.40 A probe) computed explicitly on:
     (a) deposited Biological Assembly 1 constructed via gemmi.make_assembly (retaining all
         assembly polymer chains and non-water assembly constituents, occ > 0.0),
     (b) full crystallographic lattice (Biological Assembly 1 plus strictly external symmetry mates
         and non-assembly ASU copies within 14 A, occ > 0.0), and
     (c) multi-assembly / chain-B sensitivity audit (explicitly including 8SSN Assembly 2 Chain B,
         4WA9 Assembly 2 Chain A, and 6NPE/2V7A polymer-only ablations) exported to
         abl1_pdb_assembly_audit.csv.
  5. Observed-NZ (occ > 0.0) surface-lysine (BioAssembly-1 SC SASA >= 40 A^2) mapping within
     10-25 A and <= 30 A of each ligand's top exit atom, explicitly quantifying crystallographic
     NZ truncation (5MO4 disordered K508/K512 C-alpha distances) and construct truncation
     (8SSN 63-507) versus autoinhibited SH3-SH2-KD construct 1OPK (64-512, engineered D363N; resolved K512, K508, K467).

100% portable: uses Path(__file__).resolve().parent and .cache/pdb/.
"""

from __future__ import annotations

import math
import ssl
import time
import urllib.request
from pathlib import Path
from typing import Any

import gemmi
import numpy as np
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "pdb"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

try:
    import certifi
    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except Exception:
    SSL_CTX = ssl.create_default_context()

# 19 experimental crystal structures (15 human P00519 + 4 murine P00520 incl. 1OPK):
# (pdb_id, species_uniprot, variant_1a, drug_label, lig_ccd, pocket_role, binding_class)
STRUCTURES = [
    ("5MO4", "Human P00519",  "T315I+D363N", "Asciminib (STAMP) [+Nilotinib]", "AY7",   "Myristoyl_Allosteric", "STAMP Allosteric + Type II Dual"),
    ("8SSN", "Human P00519",  "WT",          "Asciminib (STAMP) [+SKI]",       "AY7",   "Myristoyl_Allosteric", "STAMP Allosteric + Type I Dual"),
    ("1OPK", "Murine P00520", "D363N_SH3SH2","Myristate (Autoinhib SH3-SH2-KD) [+P16]", "MYR", "Myristoyl_Allosteric", "Endogenous Autoinhibited SH3-SH2-KD"),
    ("2FO0", "Human P00519",  "D363N_SH3SH2","Myristic Acid (Autoinhib) [+P16]","MYR",  "Myristoyl_Allosteric", "Endogenous Autoinhibited SH3-SH2-KD"),
    ("3K5V", "Murine P00520", "WT",          "GNF-2 (Allosteric) [+Imatinib]", "STJ",   "Myristoyl_Allosteric", "Allosteric Progenitor + Type II Dual"),
    ("6NPE", "Human P00519",  "WT",          "KWD (Myristoyl Activator) [+Ima]","KWD",  "Myristoyl_Allosteric", "Allosteric Activator + Type II Dual"),
    ("7N9G", "Human P00519",  "WT",          "Imatinib (Myristoyl) [+Dasat]",  "STI",   "Myristoyl_Allosteric", "Dual-Pocket Dasatinib + Myristoyl-Ima"),
    ("2HYY", "Human P00519",  "WT",          "Imatinib (FDA 1st-gen)",         "STI",   "Orthosteric_ATP",      "Type II DFG-out"),
    ("3CS9", "Human P00519",  "WT",          "Nilotinib (FDA 2nd-gen)",        "NIL",   "Orthosteric_ATP",      "Type II DFG-out"),
    ("3OXZ", "Murine P00520", "WT",          "Ponatinib (FDA 3rd-gen WT)",     "0LI",   "Orthosteric_ATP",      "Type II DFG-out"),
    ("3IK3", "Murine P00520", "T315I",       "Ponatinib (FDA 3rd-gen T315I)",  "0LI",   "Orthosteric_ATP",      "Type II DFG-out (T315I)"),
    ("3QRI", "Human P00519",  "WT",          "Rebastinib (Switch-Ctrl WT)",    "919",   "Orthosteric_ATP",      "Type II Switch-Control"),
    ("3QRJ", "Human P00519",  "T315I",       "Rebastinib (Switch-Ctrl T315I)", "919",   "Orthosteric_ATP",      "Type II Switch-Control (T315I)"),
    ("2GQG", "Human P00519",  "WT",          "Dasatinib (FDA 2nd-gen)",        "1N1",   "Orthosteric_ATP",      "Type I DFG-in"),
    ("3UE4", "Human P00519",  "WT",          "Bosutinib (FDA 2nd-gen)",        "DB8",   "Orthosteric_ATP",      "Type I DFG-in"),
    ("4WA9", "Human P00519",  "WT",          "Axitinib (Type I WT)",           "AXI",   "Orthosteric_ATP",      "Type I DFG-in"),
    ("4TWP", "Human P00519",  "T315I",       "Axitinib (Type I T315I)",        "AXI",   "Orthosteric_ATP",      "Type I DFG-in (T315I)"),
    ("2V7A", "Human P00519",  "T315I",       "Danusertib (PHA-739358 T315I)",  "627",   "Orthosteric_ATP",      "Type I DFG-in (T315I)"),
    ("9YUB", "Human P00519",  "T315I",       "Relcobatinib (ELVN-001 T315I)",  "A1CZ6", "Orthosteric_ATP",      "2026 Next-Gen T315I"),
]

COBOUND_LIGS = {
    "5MO4": "NIL",
    "8SSN": "SKI",
    "1OPK": "P16",
    "2FO0": "P16",
    "3K5V": "STI",
    "6NPE": "STI",
    "7N9G": "1N1",
}

VDW_RADII = {
    "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80,
    "F": 1.47, "CL": 1.75, "BR": 1.85, "I": 1.98, "B": 1.92,
    "MG": 1.73, "ZN": 1.39, "CA": 1.97, "NA": 2.27, "K": 2.75,
}
PROBE_RADIUS = 1.40
AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "PTR": "Y", "TPO": "T", "SEP": "S",
}
CORE_OFFSETS = list(range(-4, 11)) + list(range(44, 53)) + list(range(115, 125)) + list(range(147, 156))


def clean_zero(val: float | int | None, ndigits: int = 3) -> float | None:
    if val is None or (isinstance(val, float) and (math.isnan(val) or math.isinf(val))):
        return None
    r = round(float(val), ndigits)
    return 0.0 if r == 0.0 else r


def fibonacci_sphere(n_pts: int = 160) -> np.ndarray:
    idx = np.arange(n_pts, dtype=float)
    phi = np.arccos(1.0 - 2.0 * (idx + 0.5) / n_pts)
    theta = math.pi * (1.0 + math.sqrt(5.0)) * idx
    return np.stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)], axis=1)


SPHERE_160 = fibonacci_sphere(160)


def compute_sasa_subset(
    target_coords: np.ndarray,
    target_radii: np.ndarray,
    env_coords: np.ndarray,
    env_radii: np.ndarray,
    self_indices_in_env: list[int] | None = None,
) -> np.ndarray:
    """Exact 160-point Fibonacci Shrake-Rupley SASA (A^2, 1.40 A probe)."""
    n_t = len(target_coords)
    out = np.zeros(n_t, dtype=float)
    env_r_ext = env_radii + PROBE_RADIUS
    env_r_ext2 = env_r_ext * env_r_ext
    for i in range(n_t):
        c_i = target_coords[i]
        r_i = target_radii[i] + PROBE_RADIUS
        diffs = env_coords - c_i
        dist2 = np.einsum("ij,ij->i", diffs, diffs)
        cutoff2 = (r_i + env_r_ext) ** 2
        nbr_mask = dist2 < cutoff2
        if self_indices_in_env is not None:
            nbr_mask[self_indices_in_env[i]] = False
        else:
            nbr_mask &= dist2 > 1e-6
        nbr_c = env_coords[nbr_mask]
        nbr_r2 = env_r_ext2[nbr_mask]
        pts = c_i + r_i * SPHERE_160
        if len(nbr_c) == 0:
            frac = 1.0
        else:
            d2 = np.sum((pts[:, None, :] - nbr_c[None, :, :]) ** 2, axis=2)
            buried = np.any(d2 < nbr_r2[None, :], axis=1)
            frac = float(np.mean(~buried))
        out[i] = 4.0 * math.pi * (r_i ** 2) * frac
    return out


def ensure_mmcif(pdb_id: str) -> Path:
    dest = CACHE_DIR / f"{pdb_id}.cif"
    if dest.exists() and dest.stat().st_size > 1000:
        return dest
    url = f"https://files.rcsb.org/download/{pdb_id}.cif"
    req = urllib.request.Request(url, headers={"User-Agent": "ABL1-Translational-Pharmacology/1.0"})
    with urllib.request.urlopen(req, context=SSL_CTX, timeout=60) as resp:
        dest.write_bytes(resp.read())
    time.sleep(0.15)
    return dest


def kabsch_align(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    pc = P.mean(axis=0)
    qc = Q.mean(axis=0)
    P0 = P - pc
    Q0 = Q - qc
    H = P0.T @ Q0
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0])
    R = U @ D @ Vt
    t = qc - pc @ R
    aligned = P @ R + t
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - Q) ** 2, axis=1))))
    return R, t, rmsd


def get_res_map(chain: gemmi.Chain) -> dict[int, gemmi.Residue]:
    return {res.seqid.num: res for res in chain.get_polymer()}


def resolve_t315_pdb_num(res_map: dict[int, gemmi.Residue]) -> tuple[int, int, str]:
    nums = sorted(res_map.keys())
    seq = "".join(AA3_TO_1.get(res_map[n].name.strip(), "X") for n in nums)
    for pat in ("TEFMT", "IEFMT", "TEYMT", "IEYMT", "TEFLT"):
        idx = seq.find(pat)
        if idx >= 0:
            pdb_num = nums[idx]
            off = pdb_num - 315
            if off == 0:
                lbl = "Isoform_1a (offset=0)"
            elif off == 19:
                lbl = "Isoform_1b (offset=+19)"
            else:
                lbl = f"Custom (offset={off:+d})"
            return pdb_num, off, lbl
    raise RuntimeError(f"ABL1 gatekeeper hinge motif TEFMT/IEFMT not found in chain sequence ({seq[:60]}...)")


def atom_pos(res: gemmi.Residue | None, atom_name: str) -> np.ndarray | None:
    if res is None:
        return None
    a = res.find_atom(atom_name, "*")
    if a is None or a.occ <= 0.0:
        return None
    return np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float)


def residue_heavy_pts(res: gemmi.Residue | None, sidechain_only: bool = False) -> np.ndarray:
    if res is None:
        return np.empty((0, 3), dtype=float)
    pts = []
    seen = set()
    for a in res:
        if a.element.name.upper() == "H" or a.occ <= 0.0 or a.name in seen:
            continue
        if sidechain_only and a.name in ("N", "CA", "C", "O"):
            continue
        seen.add(a.name)
        pts.append([a.pos.x, a.pos.y, a.pos.z])
    return np.asarray(pts, dtype=float) if pts else np.empty((0, 3), dtype=float)


def build_bioassembly_model(st: gemmi.Structure, asm_index: int = 0) -> tuple[gemmi.Model, str]:
    """Build explicit deposited Biological Assembly via gemmi.make_assembly."""
    if st.assemblies and asm_index < len(st.assemblies):
        asm = st.assemblies[asm_index]
        m = gemmi.make_assembly(asm, st[0], gemmi.HowToNameCopiedChain.AddNumber)
        return m, str(asm.name)
    return st[0].clone(), "ASU_Fallback"


def select_focal_chain_and_ligands_in_model(
    model: gemmi.Model, lig_ccd: str, cobound_ccd: str | None
) -> tuple[gemmi.Chain, gemmi.Residue, gemmi.Residue | None]:
    poly_chains = [ch for ch in model if len(ch.get_polymer()) >= 200]
    if not poly_chains:
        poly_chains = [ch for ch in model if len(ch.get_polymer()) >= 120]

    cand_ligs = [(ch, res) for ch in model for res in ch if res.name.strip().upper() == lig_ccd.upper()]
    if not cand_ligs:
        raise RuntimeError(f"Focal ligand {lig_ccd} not found in biological assembly model")

    best_chain = None
    best_lig = None
    best_score = -1e9
    for ch in poly_chains:
        poly_pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in ch.get_polymer() for a in r if a.name == "CA"], dtype=float)
        if len(poly_pts) == 0:
            continue
        for _, lres in cand_ligs:
            l_pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in lres if a.element.name != "H" and a.occ > 0.0], dtype=float)
            if len(l_pts) == 0:
                continue
            min_d = float(np.min(np.linalg.norm(poly_pts[:, None, :] - l_pts[None, :, :], axis=2)))
            score = (1000 if ch.name.startswith("A") else 500) + len(ch.get_polymer()) - min_d * 20.0
            if min_d < 8.0 and score > best_score:
                best_score = score
                best_chain = ch
                best_lig = lres

    assert best_chain is not None and best_lig is not None, f"Could not pair {lig_ccd} to polymer chain"

    best_co = None
    if cobound_ccd:
        poly_pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in best_chain.get_polymer() for a in r if a.name == "CA"], dtype=float)
        min_cd = 1e9
        for ch in model:
            for res in ch:
                if res.name.strip().upper() == cobound_ccd.upper():
                    l_pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in res if a.element.name != "H" and a.occ > 0.0], dtype=float)
                    if len(l_pts) == 0:
                        continue
                    d = float(np.min(np.linalg.norm(poly_pts[:, None, :] - l_pts[None, :, :], axis=2)))
                    if d < 8.0 and d < min_cd:
                        min_cd = d
                        best_co = res
    return best_chain, best_lig, best_co


def extract_bioassembly_heavy_atoms(
    asm_model: gemmi.Model,
    focal_chain: gemmi.Chain,
    focal_lig: gemmi.Residue,
    offset_1a: int,
    include_all_nonwater_assembly: bool = True,
    cobound_lig: gemmi.Residue | None = None,
) -> tuple[np.ndarray, np.ndarray, list[dict[str, Any]]]:
    """Extract strictly positive-occupancy (occ > 0.0) heavy atoms.

    When include_all_nonwater_assembly=True, includes 100% of non-water constituents in the
    deposited Biological Assembly (all polymer chains + ligands + ions/buffers assigned to that
    assembly). Target tags ('focal_protein', 'ligand') mark the focal chain and focal ligand.
    """
    coords: list[list[float]] = []
    radii: list[float] = []
    meta: list[dict[str, Any]] = []

    def add_residue(res: gemmi.Residue, kind: str, is_focal_poly: bool = False) -> None:
        seen: set[str] = set()
        for atom in res:
            el = atom.element.name.upper()
            if el == "H" or atom.occ <= 0.0 or atom.name in seen:
                continue
            seen.add(atom.name)
            coords.append([atom.pos.x, atom.pos.y, atom.pos.z])
            radii.append(VDW_RADII.get(el, 1.70))
            meta.append({
                "kind": kind,
                "pdb_resnum": res.seqid.num,
                "canon_1a_resnum": (res.seqid.num - offset_1a) if is_focal_poly else res.seqid.num,
                "resname": res.name.strip(),
                "atom": atom.name.strip(),
                "elem": el,
                "bfac": atom.b_iso,
                "occ": atom.occ,
            })

    # Always emit focal polymer first and focal ligand second
    focal_poly_ids = {id(r) for r in focal_chain.get_polymer()}
    for res in focal_chain.get_polymer():
        add_residue(res, "protein", is_focal_poly=True)
    add_residue(focal_lig, "ligand", is_focal_poly=False)
    focal_lig_key = (focal_chain.name, focal_lig.name, focal_lig.seqid.num, str(focal_lig.seqid.icode))

    if include_all_nonwater_assembly:
        # Add every remaining non-water residue in the deposited biological assembly
        for ch in asm_model:
            for res in ch:
                if res.is_water() or res.name.strip().upper() in {"HOH", "WAT", "DOD"}:
                    continue
                if ch.name == focal_chain.name and id(res) in focal_poly_ids:
                    continue
                if (ch.name, res.name, res.seqid.num, str(res.seqid.icode)) == focal_lig_key:
                    continue
                # Avoid exact-coordinate duplication of focal_lig if on separate het chain
                rpts = residue_heavy_pts(res)
                if len(rpts) == 0:
                    continue
                lpts = residue_heavy_pts(focal_lig)
                if res.name == focal_lig.name and len(rpts) == len(lpts) and np.allclose(rpts, lpts, atol=1e-2):
                    continue
                add_residue(res, "assembly_partner", is_focal_poly=False)
    elif cobound_lig is not None:
        add_residue(cobound_lig, "cobound_ligand", is_focal_poly=False)

    return np.asarray(coords, dtype=float), np.asarray(radii, dtype=float), meta


def build_external_lattice_environment(
    st: gemmi.Structure,
    target_coords: np.ndarray,
    base_coords: np.ndarray,
    base_radii: np.ndarray,
    cutoff_ang: float = 14.0,
) -> tuple[np.ndarray, np.ndarray, int]:
    """Generate strictly EXTERNAL crystallographic symmetry mates + non-assembly ASU copies
    within cutoff_ang via gemmi dynamic fractional-coordinate bounding boxes (occ > 0.0 only).
    Any atom already present in base_coords (Biological Assembly) within 0.05 A is excluded so
    deposited biological-assembly constituents are never double-counted as lattice packing.
    """
    model = st[0]
    asu_coords: list[list[float]] = []
    asu_radii: list[float] = []
    for ch in model:
        for res in ch:
            if res.is_water() or res.name.strip().upper() in {"HOH", "WAT", "DOD"}:
                continue
            seen: set[str] = set()
            for atom in res:
                el = atom.element.name.upper()
                if el == "H" or atom.occ <= 0.0 or atom.name in seen:
                    continue
                seen.add(atom.name)
                asu_coords.append([atom.pos.x, atom.pos.y, atom.pos.z])
                asu_radii.append(VDW_RADII.get(el, 1.70))

    asu_c = np.asarray(asu_coords, dtype=float)
    asu_r = np.asarray(asu_radii, dtype=float)

    cell = st.cell
    sg = st.find_spacegroup()
    if sg is None or not cell.is_crystal():
        return base_coords.copy(), base_radii.copy(), 0

    t_min = target_coords.min(axis=0) - cutoff_ang
    t_max = target_coords.max(axis=0) + cutoff_ang

    env_c_list = [base_coords]
    env_r_list = [base_radii]
    n_mate_atoms = 0

    frac_mat = np.array(cell.frac.mat.tolist(), dtype=float)
    frac_vec = np.array([cell.frac.vec.x, cell.frac.vec.y, cell.frac.vec.z], dtype=float)
    orth_mat = np.array(cell.orth.mat.tolist(), dtype=float)
    orth_vec = np.array([cell.orth.vec.x, cell.orth.vec.y, cell.orth.vec.z], dtype=float)
    asu_frac = asu_c @ frac_mat.T + frac_vec

    corners = np.array(
        [[x, y, z] for x in (t_min[0], t_max[0]) for y in (t_min[1], t_max[1]) for z in (t_min[2], t_max[2])],
        dtype=float,
    )
    corners_frac = corners @ frac_mat.T + frac_vec
    tf_min = corners_frac.min(axis=0)
    tf_max = corners_frac.max(axis=0)

    for op in sg.operations():
        rot = np.array(op.rot, dtype=float) / float(op.DEN)
        tran = np.array(op.tran, dtype=float) / float(op.DEN)
        base_f = asu_frac @ rot.T + tran
        is_identity = np.allclose(rot, np.eye(3)) and np.allclose(tran, np.zeros(3))
        bf_min = base_f.min(axis=0)
        bf_max = base_f.max(axis=0)
        dx_lo, dx_hi = int(math.floor(tf_min[0] - bf_max[0])), int(math.ceil(tf_max[0] - bf_min[0]))
        dy_lo, dy_hi = int(math.floor(tf_min[1] - bf_max[1])), int(math.ceil(tf_max[1] - bf_min[1]))
        dz_lo, dz_hi = int(math.floor(tf_min[2] - bf_max[2])), int(math.ceil(tf_max[2] - bf_min[2]))
        for dx in range(dx_lo, dx_hi + 1):
            for dy in range(dy_lo, dy_hi + 1):
                for dz in range(dz_lo, dz_hi + 1):
                    shift = np.array([dx, dy, dz], dtype=float)
                    if is_identity and dx == 0 and dy == 0 and dz == 0:
                        cand_c = asu_c
                    else:
                        cand_c = (base_f + shift) @ orth_mat.T + orth_vec
                    in_box = np.all((cand_c >= t_min) & (cand_c <= t_max), axis=1)
                    if not np.any(in_box):
                        continue
                    sub_c = cand_c[in_box]
                    sub_r = asu_r[in_box]
                    # Filter out atoms already belonging to base_coords (within 0.05 A -> d2 < 0.0025)
                    keep = np.ones(len(sub_c), dtype=bool)
                    for idx_s in range(len(sub_c)):
                        if np.min(np.sum((base_coords - sub_c[idx_s]) ** 2, axis=1)) < 0.0025:
                            keep[idx_s] = False
                    sub_c = sub_c[keep]
                    sub_r = sub_r[keep]
                    if len(sub_c) > 0:
                        env_c_list.append(sub_c)
                        env_r_list.append(sub_r)
                        n_mate_atoms += len(sub_c)

    return np.vstack(env_c_list), np.concatenate(env_r_list), n_mate_atoms


def get_core_anchors(res_map: dict[int, gemmi.Residue], pdb_t315: int) -> dict[int, np.ndarray]:
    out: dict[int, np.ndarray] = {}
    for off in CORE_OFFSETS:
        p = atom_pos(res_map.get(pdb_t315 + off), "CA")
        if p is not None:
            out[off] = p
    return out


def compute_kinase_seq_identity(
    ref_map: dict[int, gemmi.Residue], ref_off: int, tgt_map: dict[int, gemmi.Residue], tgt_off: int
) -> tuple[int, int, float]:
    """Compare resolved kinase domain residues (canonical 1a 235..510) between human reference and target."""
    matches, total = 0, 0
    for c_res in range(235, 511):
        r1 = ref_map.get(c_res + ref_off)
        r2 = tgt_map.get(c_res + tgt_off)
        if r1 is not None and r2 is not None:
            a1 = AA3_TO_1.get(r1.name.strip(), "X")
            a2 = AA3_TO_1.get(r2.name.strip(), "X")
            if a1 != "X" and a2 != "X":
                total += 1
                if a1 == a2:
                    matches += 1
    pct = 100.0 * matches / total if total else 0.0
    return matches, total, round(pct, 2)


def audit_assembly_variant(
    pdb_id: str,
    st: gemmi.Structure,
    lig_ccd: str,
    cobound_ccd: str | None,
    asm_index: int,
    label: str,
    include_all_nonwater_assembly: bool = True,
) -> dict[str, Any]:
    """Compute SASA and observed-NZ lysine census on any specified biological assembly / mode."""
    asm_model, asm_name = build_bioassembly_model(st, asm_index=asm_index)
    chain, lig, colig = select_focal_chain_and_ligands_in_model(asm_model, lig_ccd, cobound_ccd)
    rmap = get_res_map(chain)
    _, off, _ = resolve_t315_pdb_num(rmap)
    base_c, base_r, meta = extract_bioassembly_heavy_atoms(
        asm_model, chain, lig, off,
        include_all_nonwater_assembly=include_all_nonwater_assembly,
        cobound_lig=colig,
    )
    lig_idxs = [i for i, m in enumerate(meta) if m["kind"] == "ligand"]
    lys_idxs_by_res: dict[int, list[int]] = {}
    lys_nz_idx: dict[int, int] = {}
    for i, m in enumerate(meta):
        if m["kind"] == "protein" and m["resname"] == "LYS":
            cnum = m["canon_1a_resnum"]
            if m["atom"] not in ("N", "CA", "C", "O"):
                lys_idxs_by_res.setdefault(cnum, []).append(i)
            if m["atom"] == "NZ":
                lys_nz_idx[cnum] = i
    obs_lys_nums = sorted(cnum for cnum in lys_nz_idx if cnum in lys_idxs_by_res)
    target_idxs = list(lig_idxs) + [idx for cnum in obs_lys_nums for idx in lys_idxs_by_res[cnum]]
    target_c = base_c[target_idxs]
    target_r = base_r[target_idxs]

    sasa_asm_arr = compute_sasa_subset(target_c, target_r, base_c, base_r, self_indices_in_env=target_idxs)
    lat_c, lat_r, n_ext_atoms = build_external_lattice_environment(st, target_c, base_c, base_r, cutoff_ang=14.0)
    sasa_lat_arr = compute_sasa_subset(target_c, target_r, lat_c, lat_r, self_indices_in_env=target_idxs)
    sasa_asm_map = {target_idxs[k]: float(sasa_asm_arr[k]) for k in range(len(target_idxs))}
    sasa_lat_map = {target_idxs[k]: float(sasa_lat_arr[k]) for k in range(len(target_idxs))}

    lig_sasa_asm = sum(sasa_asm_map[i] for i in lig_idxs)
    lig_sasa_lat = sum(sasa_lat_map[i] for i in lig_idxs)
    lig_ranked = sorted([(sasa_asm_map[i], sasa_lat_map[i], i, meta[i]) for i in lig_idxs], key=lambda x: -x[0])
    top_sm, top_sl, top_idx, top_m = lig_ranked[0]
    exit_pt = base_c[top_idx]

    lys_10_25: list[str] = []
    lys_le_30: list[str] = []
    for cnum in obs_lys_nums:
        sc_m = sum(sasa_asm_map[i] for i in lys_idxs_by_res[cnum])
        d_ex = float(np.linalg.norm(base_c[lys_nz_idx[cnum]] - exit_pt))
        if sc_m >= 40.0 and d_ex <= 30.0:
            tag = f"K{cnum}({d_ex:.2f}A,{sc_m:.1f}A2)"
            lys_le_30.append(tag)
            if 10.0 <= d_ex <= 25.0:
                lys_10_25.append(tag)

    n_poly = sum(1 for ch in asm_model if len(ch.get_polymer()) >= 50)
    return {
        "pdb_id": pdb_id,
        "audit_label": label,
        "assembly_name": asm_name,
        "focal_chain": chain.name,
        "n_assembly_polymers": n_poly,
        "include_all_nonwater": include_all_nonwater_assembly,
        "lig_ccd": lig_ccd,
        "lig_sasa_bioasm_a2": clean_zero(lig_sasa_asm, 2),
        "lig_sasa_ext_lattice_a2": clean_zero(lig_sasa_lat, 2),
        "lig_ext_lattice_delta_a2": clean_zero(lig_sasa_lat - lig_sasa_asm, 2),
        "top_exit_atom": top_m["atom"],
        "top_exit_sasa_bioasm_a2": clean_zero(top_sm, 2),
        "top_exit_sasa_ext_lattice_a2": clean_zero(top_sl, 2),
        "n_ext_mate_atoms_14a": n_ext_atoms,
        "n_surf_lys_10_25a": len(lys_10_25),
        "n_surf_lys_le_30a": len(lys_le_30),
        "surf_lys_le_30a_detail": "; ".join(lys_le_30) if lys_le_30 else "None",
    }


def main() -> None:
    print("=== Pillar 4: 19-Structure Dual-Pocket ABL1 Atomic Atlas & Biological-Assembly/Lattice SASA ===")

    loaded: dict[str, dict[str, Any]] = {}
    for pdb_id, sp_up, var_1a, drug_lbl, lig_ccd, pocket_role, bclass in STRUCTURES:
        cif_path = ensure_mmcif(pdb_id)
        st = gemmi.read_structure(str(cif_path))
        st.setup_entities()
        co_ccd = COBOUND_LIGS.get(pdb_id)
        asm_model, asm_name = build_bioassembly_model(st, asm_index=0)
        chain, lig, colig = select_focal_chain_and_ligands_in_model(asm_model, lig_ccd, co_ccd)
        rmap = get_res_map(chain)
        pdb_t315, off_1a, num_scheme = resolve_t315_pdb_num(rmap)
        anchors = get_core_anchors(rmap, pdb_t315)
        n_asm_poly = sum(1 for ch in asm_model if len(ch.get_polymer()) >= 50)
        loaded[pdb_id] = {
            "st": st, "asm_model": asm_model, "asm_name": asm_name, "n_asm_poly": n_asm_poly,
            "chain": chain, "lig": lig, "colig": colig, "rmap": rmap,
            "pdb_t315": pdb_t315, "off_1a": off_1a, "num_scheme": num_scheme,
            "anchors": anchors, "species_uniprot": sp_up, "variant_1a": var_1a,
            "drug_label": drug_lbl, "lig_ccd": lig_ccd, "cobound_ccd": co_ccd or "None",
            "pocket_role": pocket_role, "binding_class": bclass,
        }

    ref_5mo4 = loaded["5MO4"]
    ref_3ik3 = loaded["3IK3"]
    ref_2hyy = loaded["2HYY"]

    ile315_3ik3 = residue_heavy_pts(ref_3ik3["rmap"].get(ref_3ik3["pdb_t315"]), sidechain_only=True)
    ile315_5mo4 = residue_heavy_pts(ref_5mo4["rmap"].get(ref_5mo4["pdb_t315"]), sidechain_only=True)
    myr_hotspots_5mo4 = {
        "A337": residue_heavy_pts(ref_5mo4["rmap"].get(337 + ref_5mo4["off_1a"]), sidechain_only=False),
        "P465": residue_heavy_pts(ref_5mo4["rmap"].get(465 + ref_5mo4["off_1a"]), sidechain_only=False),
        "V468": residue_heavy_pts(ref_5mo4["rmap"].get(468 + ref_5mo4["off_1a"]), sidechain_only=False),
        "I502": residue_heavy_pts(ref_5mo4["rmap"].get(502 + ref_5mo4["off_1a"]), sidechain_only=False),
    }

    summary_rows: list[dict[str, Any]] = []
    exit_rows: list[dict[str, Any]] = []
    lysine_rows: list[dict[str, Any]] = []

    for pdb_id, _, _, _, _, _, _ in STRUCTURES:
        info = loaded[pdb_id]
        st = info["st"]
        asm_model = info["asm_model"]
        chain = info["chain"]
        lig = info["lig"]
        colig = info["colig"]
        rmap = info["rmap"]
        off = info["off_1a"]
        anchors = info["anchors"]

        m_id, t_id, pct_id = compute_kinase_seq_identity(ref_2hyy["rmap"], ref_2hyy["off_1a"], rmap, off)

        res_ang = st.resolution if st.resolution and st.resolution > 0 else np.nan
        sg_name = st.spacegroup_hm or "Unknown"
        aloop_missing = [c for c in range(381, 406) if (c + off) not in rmap]
        aloop_res_str = f"{25 - len(aloop_missing)}/25"

        cnums = sorted(k - off for k in rmap)
        construct_span = f"{cnums[0]}-{cnums[-1]}"
        construct_type = "SH3-SH2-Kinase" if cnums[0] < 150 else "Kinase_Domain"
        f382_cz = atom_pos(rmap.get(382 + off), "CZ")
        m290_ca = atom_pos(rmap.get(290 + off), "CA")
        k271_ca = atom_pos(rmap.get(271 + off), "CA")
        d1_dun = float(np.linalg.norm(f382_cz - m290_ca)) if (f382_cz is not None and m290_ca is not None) else np.nan
        d2_dun = float(np.linalg.norm(f382_cz - k271_ca)) if (f382_cz is not None and k271_ca is not None) else np.nan
        if np.isfinite(d1_dun) and np.isfinite(d2_dun):
            if d1_dun <= 11.0 and d2_dun >= 11.0:
                dfg_state = "DFG-in"
            elif d1_dun > 11.0 and d2_dun <= 14.0:
                dfg_state = "DFG-out"
            else:
                dfg_state = "DFG-inter"
        else:
            dfg_state = "DFG-disordered"

        ca_497 = atom_pos(rmap.get(497 + off), "CA")
        ca_510 = atom_pos(rmap.get(510 + off), "CA")
        d_ai_bend = float(np.linalg.norm(ca_497 - ca_510)) if (ca_497 is not None and ca_510 is not None) else np.nan
        if np.isfinite(d_ai_bend):
            ai_state = "Bent/Autoinhib_Kink" if d_ai_bend < 17.5 else "Extended/Straight"
        else:
            ai_state = "Truncated_alphaI"

        lig_pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in lig if a.element.name != "H" and a.occ > 0.0], dtype=float)
        colig_pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in colig if a.element.name != "H" and a.occ > 0.0], dtype=float) if colig is not None else np.empty((0, 3))

        def align_to(ref_info: dict[str, Any]) -> tuple[np.ndarray, float]:
            common = sorted(set(anchors.keys()) & set(ref_info["anchors"].keys()))
            P = np.array([anchors[k] for k in common], dtype=float)
            Q = np.array([ref_info["anchors"][k] for k in common], dtype=float)
            R, t, rmsd = kabsch_align(P, Q)
            return lig_pts @ R + t, rmsd

        lig_on_3ik3, rmsd_3ik3 = align_to(ref_3ik3)
        lig_on_5mo4, rmsd_5mo4 = align_to(ref_5mo4)

        def min_dist(A: np.ndarray, B: np.ndarray) -> float:
            if len(A) == 0 or len(B) == 0:
                return np.nan
            return float(np.min(np.linalg.norm(A[:, None, :] - B[None, :, :], axis=2)))

        d_ile315_3ik3 = min_dist(lig_on_3ik3, ile315_3ik3)
        d_ile315_5mo4 = min_dist(lig_on_5mo4, ile315_5mo4)
        d_nat_315 = min_dist(lig_pts, residue_heavy_pts(rmap.get(315 + off), sidechain_only=True))
        d_nat_y253 = min_dist(lig_pts, residue_heavy_pts(rmap.get(253 + off), sidechain_only=True))
        d_nat_f317 = min_dist(lig_pts, residue_heavy_pts(rmap.get(317 + off), sidechain_only=True))
        d_nat_f359 = min_dist(lig_pts, residue_heavy_pts(rmap.get(359 + off), sidechain_only=True))
        d_a337_5mo4 = min_dist(lig_on_5mo4, myr_hotspots_5mo4["A337"])
        d_p465_5mo4 = min_dist(lig_on_5mo4, myr_hotspots_5mo4["P465"])
        d_v468_5mo4 = min_dist(lig_on_5mo4, myr_hotspots_5mo4["V468"])
        d_i502_5mo4 = min_dist(lig_on_5mo4, myr_hotspots_5mo4["I502"])
        d_min_superposed_myr = min(x for x in [d_a337_5mo4, d_p465_5mo4, d_v468_5mo4, d_i502_5mo4] if np.isfinite(x))
        nat_myr_dists = [
            min_dist(lig_pts, residue_heavy_pts(rmap.get(r + off), sidechain_only=False))
            for r in (337, 465, 468, 502)
        ]
        nat_myr_valid = [x for x in nat_myr_dists if np.isfinite(x)]
        d_min_native_myr = min(nat_myr_valid) if nat_myr_valid else np.nan
        d_native_colig = min_dist(lig_pts, colig_pts) if len(colig_pts) > 0 else np.nan

        # True Deposited Biological Assembly 1 SASA vs Strictly External Crystallographic Lattice SASA
        asm_c, asm_r, meta = extract_bioassembly_heavy_atoms(
            asm_model, chain, lig, off, include_all_nonwater_assembly=True, cobound_lig=colig
        )
        # Also compute single-chain polymer+lig sensitivity for comparison
        mono_c, mono_r, meta_m = extract_bioassembly_heavy_atoms(
            asm_model, chain, lig, off, include_all_nonwater_assembly=False, cobound_lig=colig
        )

        lig_idxs = [i for i, m in enumerate(meta) if m["kind"] == "ligand"]
        lig_idxs_m = [i for i, m in enumerate(meta_m) if m["kind"] == "ligand"]
        lys_idxs_by_res: dict[int, list[int]] = {}
        lys_nz_idx: dict[int, int] = {}
        all_lys_in_chain: set[int] = set()
        for i, m in enumerate(meta):
            if m["kind"] == "protein" and m["resname"] == "LYS":
                cnum = m["canon_1a_resnum"]
                all_lys_in_chain.add(cnum)
                if m["atom"] not in ("N", "CA", "C", "O"):
                    lys_idxs_by_res.setdefault(cnum, []).append(i)
                if m["atom"] == "NZ":
                    lys_nz_idx[cnum] = i

        obs_lys_nums = sorted(cnum for cnum in lys_nz_idx if cnum in lys_idxs_by_res)
        n_missing_nz_lys = len(all_lys_in_chain) - len(obs_lys_nums)
        target_idxs = list(lig_idxs) + [idx for cnum in obs_lys_nums for idx in lys_idxs_by_res[cnum]]
        target_c = asm_c[target_idxs]
        target_r = asm_r[target_idxs]

        sasa_asm_arr = compute_sasa_subset(target_c, target_r, asm_c, asm_r, self_indices_in_env=target_idxs)
        lat_c, lat_r, n_mate_atoms = build_external_lattice_environment(st, target_c, asm_c, asm_r, cutoff_ang=14.0)
        sasa_lat_arr = compute_sasa_subset(target_c, target_r, lat_c, lat_r, self_indices_in_env=target_idxs)
        sasa_mono_lig_arr = compute_sasa_subset(mono_c[lig_idxs_m], mono_r[lig_idxs_m], mono_c, mono_r, self_indices_in_env=lig_idxs_m)

        sasa_asm_map = {target_idxs[k]: float(sasa_asm_arr[k]) for k in range(len(target_idxs))}
        sasa_lat_map = {target_idxs[k]: float(sasa_lat_arr[k]) for k in range(len(target_idxs))}

        lig_sasa_asm = sum(sasa_asm_map[i] for i in lig_idxs)
        lig_sasa_mono_only = float(np.sum(sasa_mono_lig_arr))
        lig_sasa_lat = sum(sasa_lat_map[i] for i in lig_idxs)
        lig_dsasa = lig_sasa_lat - lig_sasa_asm

        lig_atom_ranked = sorted(
            [(sasa_asm_map[i], sasa_lat_map[i], i, meta[i]) for i in lig_idxs],
            key=lambda x: -x[0],
        )
        top_exit_sasa_m, top_exit_sasa_l, top_exit_idx, top_exit_meta = lig_atom_ranked[0]
        exit_pt = asm_c[top_exit_idx]

        # Track C-alpha and NZ distances for key C-lobe / alphaI' myristoyl-adjacent lysines (K467, K508, K512)
        def lys_atom_dist(canon_res: int, aname: str) -> float | None:
            p = atom_pos(rmap.get(canon_res + off), aname)
            return clean_zero(float(np.linalg.norm(p - exit_pt)), 2) if p is not None else None

        for rk, (sm, sl, aidx, am) in enumerate(lig_atom_ranked[:3], 1):
            exit_rows.append({
                "pdb_id": pdb_id,
                "species_uniprot": info["species_uniprot"],
                "variant_1a": info["variant_1a"],
                "drug_label": info["drug_label"],
                "lig_ccd": info["lig_ccd"],
                "pocket_role": info["pocket_role"],
                "exit_rank": rk,
                "atom_name": am["atom"],
                "element": am["elem"],
                "atom_bfactor": clean_zero(am["bfac"], 2),
                "bioasm_sasa_a2": clean_zero(sm, 2),
                "lattice_sasa_a2": clean_zero(sl, 2),
                "lattice_delta_sasa_a2": clean_zero(sl - sm, 2),
            })

        n_lys_10_25 = 0
        n_lys_le_30 = 0
        max_lys_dsasa = 0.0
        max_lys_dsasa_lbl = "None"
        for cnum in obs_lys_nums:
            sc_idxs = lys_idxs_by_res[cnum]
            sc_asm = sum(sasa_asm_map[i] for i in sc_idxs)
            sc_lat = sum(sasa_lat_map[i] for i in sc_idxs)
            ds = sc_lat - sc_asm
            if ds < max_lys_dsasa:
                max_lys_dsasa = ds
                max_lys_dsasa_lbl = f"K{cnum}"
            nz_i = lys_nz_idx[cnum]
            nz_pt = asm_c[nz_i]
            d_exit = float(np.linalg.norm(nz_pt - exit_pt))
            if sc_asm >= 40.0 and d_exit <= 30.0:
                n_lys_le_30 += 1
                in_win = 10.0 <= d_exit <= 25.0
                if in_win:
                    n_lys_10_25 += 1
                lysine_rows.append({
                    "pdb_id": pdb_id,
                    "assembly_chain": chain.name,
                    "drug_label": info["drug_label"],
                    "pocket_role": info["pocket_role"],
                    "canon_1a_lys": f"K{cnum}",
                    "canon_1b_lys": f"K{cnum + 19}",
                    "pdb_resnum": meta[nz_i]["pdb_resnum"],
                    "nz_occ": clean_zero(meta[nz_i]["occ"], 2),
                    "nz_bfactor": clean_zero(meta[nz_i]["bfac"], 2),
                    "dist_to_top_exit_a": clean_zero(d_exit, 2),
                    "in_10_25a_window": in_win,
                    "sc_sasa_bioasm_a2": clean_zero(sc_asm, 2),
                    "sc_sasa_lattice_a2": clean_zero(sc_lat, 2),
                    "lattice_delta_sasa_a2": clean_zero(ds, 2),
                    "nz_sasa_bioasm_a2": clean_zero(sasa_asm_map[nz_i], 2),
                })

        # For plotting/reporting focal myristoyl hotspot distance: use NATIVE distance for myristoyl-pocket
        # complexes (so 7N9G reports physical 2.80 A, never the 0.46 A cross-crystal superposition clash!)
        # and superposed 5MO4 hotspot distance for ATP-pocket complexes (which lack a bent alphaI-I502).
        reported_myr_dist = d_min_native_myr if info["pocket_role"] == "Myristoyl_Allosteric" else d_min_superposed_myr

        summary_rows.append({
            "pdb_id": pdb_id,
            "species_uniprot": info["species_uniprot"],
            "kinase_id_matches": m_id,
            "kinase_id_total": t_id,
            "kinase_id_vs_human_pct": pct_id,
            "numbering_scheme": info["num_scheme"],
            "variant_1a": info["variant_1a"],
            "drug_label": info["drug_label"],
            "lig_ccd": info["lig_ccd"],
            "cobound_ccd": info["cobound_ccd"],
            "pocket_role": info["pocket_role"],
            "binding_class": info["binding_class"],
            "bioasm_name": info["asm_name"],
            "n_bioasm_polymers": info["n_asm_poly"],
            "chain": chain.name,
            "construct_type": construct_type,
            "construct_1a_span": construct_span,
            "resolution_a": clean_zero(res_ang, 2),
            "spacegroup": sg_name,
            "aloop_resolved": aloop_res_str,
            "dfg_state": dfg_state,
            "dunbrack_d1_f382_m290_a": clean_zero(d1_dun, 2),
            "dunbrack_d2_f382_k271_a": clean_zero(d2_dun, 2),
            "alphaI_conformation": ai_state,
            "alphaI_497_510_a": clean_zero(d_ai_bend, 2),
            "kabsch_rmsd_3ik3_a": clean_zero(rmsd_3ik3, 3),
            "kabsch_rmsd_5mo4_a": clean_zero(rmsd_5mo4, 3),
            "min_dist_3ik3_ile315_a": clean_zero(d_ile315_3ik3, 2),
            "min_dist_5mo4_ile315_a": clean_zero(d_ile315_5mo4, 2),
            "min_dist_native_gk315_a": clean_zero(d_nat_315, 2),
            "min_dist_native_y253_a": clean_zero(d_nat_y253, 2),
            "min_dist_native_f317_a": clean_zero(d_nat_f317, 2),
            "min_dist_native_f359_a": clean_zero(d_nat_f359, 2),
            "native_coligand_min_dist_a": clean_zero(d_native_colig, 2),
            "min_dist_myr_a337_5mo4_a": clean_zero(d_a337_5mo4, 2),
            "min_dist_myr_p465_5mo4_a": clean_zero(d_p465_5mo4, 2),
            "min_dist_myr_v468_5mo4_a": clean_zero(d_v468_5mo4, 2),
            "min_dist_myr_i502_5mo4_a": clean_zero(d_i502_5mo4, 2),
            "min_dist_superposed_myr_hotspot_a": clean_zero(d_min_superposed_myr, 2),
            "min_dist_native_myr_hotspot_a": clean_zero(d_min_native_myr, 2),
            "min_dist_reported_myr_hotspot_a": clean_zero(reported_myr_dist, 2),
            "lig_sasa_mono_only_a2": clean_zero(lig_sasa_mono_only, 2),
            "lig_sasa_bioasm_a2": clean_zero(lig_sasa_asm, 2),
            "lig_sasa_lattice_a2": clean_zero(lig_sasa_lat, 2),
            "lig_lattice_delta_sasa_a2": clean_zero(lig_dsasa, 2),
            "top_exit_atom": top_exit_meta["atom"],
            "top_exit_sasa_bioasm_a2": clean_zero(top_exit_sasa_m, 2),
            "top_exit_sasa_lattice_a2": clean_zero(top_exit_sasa_l, 2),
            "n_ext_sym_mate_atoms_14a": n_mate_atoms,
            "n_total_lys_in_chain": len(all_lys_in_chain),
            "n_obs_nz_lys_total": len(obs_lys_nums),
            "n_missing_nz_lys": n_missing_nz_lys,
            "n_surf_lys_10_25a": n_lys_10_25,
            "n_surf_lys_le_30a": n_lys_le_30,
            "k467_nz_dist_a": lys_atom_dist(467, "NZ"),
            "k508_ca_dist_a": lys_atom_dist(508, "CA"),
            "k508_nz_dist_a": lys_atom_dist(508, "NZ"),
            "k512_ca_dist_a": lys_atom_dist(512, "CA"),
            "k512_nz_dist_a": lys_atom_dist(512, "NZ"),
            "max_lys_lattice_burial_a2": clean_zero(max_lys_dsasa, 2),
            "max_lys_lattice_burial_res": max_lys_dsasa_lbl,
        })

    # Explicit multi-assembly & biological-assembly ablation audit (8SSN Asm1 vs Asm2, 4WA9 Asm1 vs Asm2, 6NPE, 2V7A)
    asm_audit_rows = [
        audit_assembly_variant("8SSN", loaded["8SSN"]["st"], "AY7", "SKI", 0, "8SSN_Asm1_ChainA", True),
        audit_assembly_variant("8SSN", loaded["8SSN"]["st"], "AY7", "SKI", 1, "8SSN_Asm2_ChainB", True),
        audit_assembly_variant("4WA9", loaded["4WA9"]["st"], "AXI", None, 0, "4WA9_Asm1_ChainB", True),
        audit_assembly_variant("4WA9", loaded["4WA9"]["st"], "AXI", None, 1, "4WA9_Asm2_ChainA", True),
        audit_assembly_variant("6NPE", loaded["6NPE"]["st"], "KWD", "STI", 0, "6NPE_Asm1_2Chain_Full", True),
        audit_assembly_variant("6NPE", loaded["6NPE"]["st"], "KWD", "STI", 0, "6NPE_SingleChain_PolyOnly", False),
        audit_assembly_variant("2V7A", loaded["2V7A"]["st"], "627", None, 0, "2V7A_Asm1_WithMG", True),
        audit_assembly_variant("2V7A", loaded["2V7A"]["st"], "627", None, 0, "2V7A_SingleChain_NoMG", False),
        audit_assembly_variant("1OPK", loaded["1OPK"]["st"], "MYR", "P16", 0, "1OPK_Asm1_Autoinhib_D363N", True),
        audit_assembly_variant("5MO4", loaded["5MO4"]["st"], "AY7", "NIL", 0, "5MO4_Asm1_ChainA", True),
    ]

    sum_df = pd.DataFrame(summary_rows)
    exit_df = pd.DataFrame(exit_rows)
    lys_df = pd.DataFrame(lysine_rows)
    asm_df = pd.DataFrame(asm_audit_rows)

    sum_df.to_csv(BASE_DIR / "abl1_pdb_sasa_summary.csv", index=False)
    exit_df.to_csv(BASE_DIR / "abl1_pdb_exit_vectors.csv", index=False)
    lys_df.to_csv(BASE_DIR / "abl1_pdb_lysines.csv", index=False)
    asm_df.to_csv(BASE_DIR / "abl1_pdb_assembly_audit.csv", index=False)

    print("\n=== 19-Structure Dual-Pocket ABL1 Atlas Summary ===")
    print(sum_df[[
        "pdb_id", "species_uniprot", "kinase_id_matches", "kinase_id_total", "variant_1a",
        "chain", "dfg_state", "min_dist_3ik3_ile315_a", "min_dist_reported_myr_hotspot_a",
        "lig_sasa_bioasm_a2", "lig_lattice_delta_sasa_a2", "top_exit_atom", "n_surf_lys_10_25a",
        "n_surf_lys_le_30a", "n_missing_nz_lys",
    ]].to_string(index=False))

    print("\n=== Multi-Assembly & Biological-Assembly Ablation Audit ===")
    print(asm_df[[
        "audit_label", "focal_chain", "n_assembly_polymers", "lig_sasa_bioasm_a2",
        "lig_ext_lattice_delta_a2", "top_exit_atom", "top_exit_sasa_bioasm_a2",
        "n_surf_lys_10_25a", "n_surf_lys_le_30a", "surf_lys_le_30a_detail",
    ]].to_string(index=False))


if __name__ == "__main__":
    main()
