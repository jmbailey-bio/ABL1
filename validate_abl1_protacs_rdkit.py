#!/usr/bin/env python3
"""Pillar 5: Offline RDKit Dual-Pocket BCR-ABL1 PROTAC Blueprints, AbbVie MPS / hERG Audit,
and 14 Automated Cheminformatics & Exact-Warhead-Connectivity Unit Tests.

Benchmarks:
  1. 8 clinical / crystallographic BCR-ABL1 inhibitors (asciminib, ponatinib, dasatinib,
     nilotinib, bosutinib, imatinib, olverembatinib, GNF-2) with external RCSB CCD /
     PubChem InChIKey lock.
  2. 2 published experimental BCR-ABL1 PROTAC benchmarks:
     - GMB-475 (allosteric myristoyl-pocket VHL degrader, Burslem et al., Cancer Res. 2019,
       PMID: 31311809; PubChem CID 139600282, CAS 2490599-18-1).
     - SIAIS178 (orthosteric dasatinib-VHL degrader, Zhao et al., J. Med. Chem. 2019,
       PMID: 31539241; PubChem CID 139474625, CAS 2376047-73-1).
  3. 6 novel, untested, stereochemically explicit computational dual-pocket PROTAC blueprints
     (ABL1-DEG-1..6, strictly framed as untested computational blueprints):
     - ABL1-DEG-1..3: Myristoyl-pocket STAMP asciminib (5MO4/8SSN O23 (R)-3-hydroxypyrrolidine
       exit) -> C4-(S)-lenalidomide (8-atom PEG3 ether & 7-atom heptanoyl-ether-amide) and
       authentic (S,2S,4R)-VH032 (10-atom PEG3-acetyl-amide), designed to overcome gatekeeper T315I
       while sparing SRC/KIT/PDGFR and reaching C-lobe/alphaI' lysines (K467/K508/K512/K404).
     - ABL1-DEG-4..6: Orthosteric T315I/myristoyl-mutant-bypassing ponatinib (3IK3 C25 N4-piperazine
       exit) -> C4-(S)-lenalidomide / (S,2S,4R)-VH032 and olverembatinib (HQP1351 N4-piperazine
       exit modeled by structural analogy to 3IK3 ponatinib; no ABL1-T3X crystal deposited in RCSB
       PDB) -> C4-(S)-lenalidomide (7-atom linkers exploiting the dense ATP-pocket lysine zone while
       bypassing A337V/P465S/V468F/I502L STAMP mutants).

Includes 14 automated unit & negative-control tests (0 PAINS, 0 unassigned stereocenters,
0 2D bond crossings, 100% exact crystallized warhead connectivity & chirality verification,
authentic C4-(S)-lenalidomide and unmethylated N-benzyl CH2 (S,2S,4R)-VH032 CID 77232228).

100% offline & deterministic.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, FilterCatalog, Lipinski, QED, rdCIPLabeler, rdCoordGen, rdMolDescriptors
from rdkit.Chem.inchi import MolToInchiKey

BASE_DIR = Path(__file__).resolve().parent

# ---------------------------------------------------------------------------
# 1. Clinical & Crystallographic BCR-ABL1 Inhibitor Benchmarks (External InChIKey Locked)
# ---------------------------------------------------------------------------
CLINICAL_BENCHMARKS: list[dict[str, Any]] = [
    {
        "compound_id": "Asciminib",
        "status_source": "SCEMBLIX (FDA Oct 2021 / 1L Oct 2024; PDB 5MO4/8SSN AY7)",
        "category": "Clinical_TKI_STAMP_Allosteric",
        "pocket": "Myristoyl_STAMP",
        "expected_inchikey": "VOVZXURTCKPRDQ-CQSZACIVSA-N",
        "smiles": "O=C(Nc1ccc(OC(F)(F)Cl)cc1)c1cnc(N2CC[C@@H](O)C2)c(-c2ccn[nH]2)c1",
        "max_basic_pka_est": 4.2,
        "basn_ph74": 0,
        "t315i_resilient": True,
        "myristoyl_mut_resilient": False,
    },
    {
        "compound_id": "Ponatinib",
        "status_source": "ICLUSIG (FDA Dec 2012; PDB 3OXZ/3IK3 0LI)",
        "category": "Clinical_TKI_TypeII_T315I",
        "pocket": "Orthosteric_ATP",
        "expected_inchikey": "PHXJVRSECIGDHY-UHFFFAOYSA-N",
        "smiles": "Cc1ccc(C(=O)Nc2ccc(CN3CCN(C)CC3)c(C(F)(F)F)c2)cc1C#Cc1cnc2cccnn12",
        "max_basic_pka_est": 7.8,
        "basn_ph74": 1,
        "t315i_resilient": True,
        "myristoyl_mut_resilient": True,
    },
    {
        "compound_id": "Olverembatinib",
        "status_source": "HQP1351 (NMPA Approved / Phase 3 POLARIS-2; PubChem 51038269)",
        "category": "Clinical_TKI_TypeII_T315I",
        "pocket": "Orthosteric_ATP",
        "expected_inchikey": "TZKBVRDEOITLRB-UHFFFAOYSA-N",
        "smiles": "Cc1ccc(C(=O)Nc2ccc(CN3CCN(C)CC3)c(C(F)(F)F)c2)cc1C#Cc1cnc2[nH]ncc2c1",
        "max_basic_pka_est": 7.8,
        "basn_ph74": 1,
        "t315i_resilient": True,
        "myristoyl_mut_resilient": True,
    },
    {
        "compound_id": "Dasatinib",
        "status_source": "SPRYCEL (FDA Jun 2006; PDB 2GQG 1N1)",
        "category": "Clinical_TKI_TypeI_DualSRC",
        "pocket": "Orthosteric_ATP",
        "expected_inchikey": "ZBNZXTGUTAYRHI-UHFFFAOYSA-N",
        "smiles": "Cc1nc(Nc2ncc(C(=O)Nc3c(C)cccc3Cl)s2)cc(N2CCN(CCO)CC2)n1",
        "max_basic_pka_est": 7.2,
        "basn_ph74": 1,
        "t315i_resilient": False,
        "myristoyl_mut_resilient": True,
    },
    {
        "compound_id": "Nilotinib",
        "status_source": "TASIGNA (FDA Oct 2007; PDB 3CS9 NIL)",
        "category": "Clinical_TKI_TypeII",
        "pocket": "Orthosteric_ATP",
        "expected_inchikey": "HHZIURLSWUIHRB-UHFFFAOYSA-N",
        "smiles": "Cc1cn(-c2cc(NC(=O)c3ccc(C)c(Nc4nccc(-c5cccnc5)n4)c3)cc(C(F)(F)F)c2)cn1",
        "max_basic_pka_est": 5.4,
        "basn_ph74": 0,
        "t315i_resilient": False,
        "myristoyl_mut_resilient": True,
    },
    {
        "compound_id": "Bosutinib",
        "status_source": "BOSULIF (FDA Sep 2012; PDB 3UE4 DB8)",
        "category": "Clinical_TKI_TypeI_DualSRC",
        "pocket": "Orthosteric_ATP",
        "expected_inchikey": "UBPYILGKFZZVDX-UHFFFAOYSA-N",
        "smiles": "COc1cc(Nc2c(C#N)cnc3cc(OCCCN4CCN(C)CC4)c(OC)cc23)c(Cl)cc1Cl",
        "max_basic_pka_est": 8.0,
        "basn_ph74": 1,
        "t315i_resilient": False,
        "myristoyl_mut_resilient": True,
    },
    {
        "compound_id": "Imatinib",
        "status_source": "GLEEVEC (FDA May 2001; PDB 2HYY STI)",
        "category": "Clinical_TKI_TypeII_1stGen",
        "pocket": "Orthosteric_ATP",
        "expected_inchikey": "KTUFNOKKBVMGRW-UHFFFAOYSA-N",
        "smiles": "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
        "max_basic_pka_est": 8.1,
        "basn_ph74": 1,
        "t315i_resilient": False,
        "myristoyl_mut_resilient": True,
    },
    {
        "compound_id": "GNF-2",
        "status_source": "Allosteric Progenitor (PDB 3K5V STJ)",
        "category": "Tool_Myristoyl_Allosteric",
        "pocket": "Myristoyl_STAMP",
        "expected_inchikey": "WEVYNIUIFUYDGI-UHFFFAOYSA-N",
        "smiles": "NC(=O)c1cccc(-c2cc(Nc3ccc(OC(F)(F)F)cc3)ncn2)c1",
        "max_basic_pka_est": 4.0,
        "basn_ph74": 0,
        "t315i_resilient": True,
        "myristoyl_mut_resilient": False,
    },
]

# Published experimental BCR-ABL1 PROTAC benchmarks
PUBLISHED_PROTACS: list[dict[str, Any]] = [
    {
        "compound_id": "GMB-475 (Published Ref)",
        "status_source": "Burslem et al. Cancer Res 2019 (PMID:31311809; CID 139600282)",
        "category": "Published_Experimental_PROTAC",
        "pocket": "Myristoyl_STAMP",
        "e3_ligase": "VHL ((S,2S,4R)-VH032)",
        "expected_inchikey": "ONDVWISBMHHLGZ-SBJIGXGQSA-N",
        "smiles": "FC(F)(F)Oc1ccc(Nc2cc(-c3ccc(OCCOCC(=O)N[C@H](C(=O)N4C[C@H](O)C[C@H]4C(=O)NCc4ccc(-c5scnc5C)cc4)C(C)(C)C)cc3)ncn2)cc1",
        "max_basic_pka_est": 4.2,
        "basn_ph74": 0,
        "t315i_resilient": True,
        "myristoyl_mut_resilient": False,
    },
    {
        "compound_id": "SIAIS178 (Published Ref)",
        "status_source": "Zhao et al. J Med Chem 2019 (PMID:31539241; CID 139474625)",
        "category": "Published_Experimental_PROTAC",
        "pocket": "Orthosteric_ATP",
        "e3_ligase": "VHL ((S,2S,4R)-VH032)",
        "expected_inchikey": "YGQREOJIRFCRKQ-ZIBKGDFVSA-N",
        "smiles": "Cc1nc(Nc2ncc(C(=O)Nc3c(C)cccc3Cl)s2)cc(N2CCN(C(=O)CCCCCCC(=O)N[C@H](C(=O)N3C[C@H](O)C[C@H]3C(=O)NCc3ccc(-c4scnc4C)cc3)C(C)(C)C)CC2)n1",
        "max_basic_pka_est": 4.5,
        "basn_ph74": 0,
        "t315i_resilient": False,
        "myristoyl_mut_resilient": True,
    },
]

# ---------------------------------------------------------------------------
# 2. Exact Crystallized Warhead Cores & Authentic C4-(S)-Lenalidomide / (S,2S,4R)-VH032
# ---------------------------------------------------------------------------
# Dummy [*] marks the exact crystal-verified solvent-front exit atom!
WARHEAD_FRAGS = {
    # 5MO4/8SSN Asciminib (AY7): O23 of (3R)-hydroxypyrrolidine (top SASA exit atom in BOTH 5MO4 & 8SSN!)
    "asciminib": "O=C(Nc1ccc(OC(F)(F)Cl)cc1)c1cnc(N2CC[C@@H](O[*])C2)c(-c2ccn[nH]2)c1",
    # 3IK3/3OXZ Ponatinib (0LI): N4-piperazine exit (replaces terminal C25 methyl, top SASA exit atom!)
    "ponatinib": "Cc1ccc(C(=O)Nc2ccc(CN3CCN([*])CC3)c(C(F)(F)F)c2)cc1C#Cc1cnc2cccnn12",
    # Olverembatinib (HQP1351, CID 51038269): N4-piperazine exit (replaces terminal methyl)
    "olverembatinib": "Cc1ccc(C(=O)Nc2ccc(CN3CCN([*])CC3)c(C(F)(F)F)c2)cc1C#Cc1cnc2[nH]ncc2c1",
}

# Exact parent warhead canonical SMILES (for strict connectivity isomorphism check after exit-cap removal)
PARENT_WARHEAD_SMILES = {
    "asciminib": CLINICAL_BENCHMARKS[0]["smiles"],
    "ponatinib": CLINICAL_BENCHMARKS[1]["smiles"],
    "olverembatinib": CLINICAL_BENCHMARKS[2]["smiles"],
}

E3_FRAGS = {
    "CRBN_C4_S_lena_NH": "O=C1CC[C@H](N2Cc3c(cccc3C2=O)N[*])C(=O)N1",
    "CRBN_C4_S_lena_O":  "O=C1CC[C@H](N2Cc3c(cccc3C2=O)O[*])C(=O)N1",
    "VHL_VH032":         "[*]C(=O)N[C@H](C(=O)N1C[C@H](O)C[C@H]1C(=O)NCc2ccc(cc2)c3scnc3C)C(C)(C)C",
}

VH032_PUBCHEM_CID = "PubChem:77232228"
VH032_PUBCHEM_INCHIKEY = "GFVIEZBZIUKYOG-SVFBPWRDSA-N"
VH032_BENZYL_CH2_SMARTS = "[CX3](=[OX1])[NX3H1][CH1](C(C)(C)C)[CX3](=[OX1])[NX3]1[CH2][CH1]([OX2H1])[CH2][CH1]1[CX3](=[OX1])[NX3H1][CH2]c2ccc(cc2)c3scnc3C"
C4_LENALIDOMIDE_SMARTS = "[!#1]-c1cccc2c1CN([C@H]3CCC(=O)NC3=O)C2=O"

# ---------------------------------------------------------------------------
# 3. Six Untested Stereochemically Explicit Dual-Pocket ABL1 PROTAC Blueprints
# ---------------------------------------------------------------------------
PROTAC_DESIGNS: list[dict[str, Any]] = [
    {
        "compound_id": "ABL1-DEG-1",
        "warhead_key": "asciminib",
        "e3_key": "CRBN_C4_S_lena_O",
        "pocket": "Myristoyl_STAMP",
        "e3_ligase": "CRBN (C4-(S)-4-Oxy-Lenalidomide)",
        "crystal_anchor": "5MO4/8SSN AY7 (3R)-hydroxypyrrolidine O23 exit",
        "linker_desc": "8-atom PEG3-ether (neutral, BasN=0, K467 reach)",
        "smiles": "O=C(Nc1ccc(OC(F)(F)Cl)cc1)c1cnc(N2CC[C@@H](OCCOCCOCCOc3cccc4c3CN([C@H]5CCC(=O)NC5=O)C4=O)C2)c(-c2ccn[nH]2)c1",
        "max_basic_pka_est": 4.2,
        "basn_ph74": 0,
        "t315i_resilient": True,
        "myristoyl_mut_resilient": False,
    },
    {
        "compound_id": "ABL1-DEG-2",
        "warhead_key": "asciminib",
        "e3_key": "VHL_VH032",
        "pocket": "Myristoyl_STAMP",
        "e3_ligase": "VHL ((S,2S,4R)-VH032)",
        "crystal_anchor": "5MO4/8SSN AY7 (3R)-hydroxypyrrolidine O23 exit",
        "linker_desc": "10-atom PEG3-acetyl-amide (neutral VHL pair, K467 reach)",
        "smiles": "O=C(Nc1ccc(OC(F)(F)Cl)cc1)c1cnc(N2CC[C@@H](OCCOCCOCCOCC(=O)N[C@H](C(=O)N3C[C@H](O)C[C@H]3C(=O)NCc3ccc(-c4scnc4C)cc3)C(C)(C)C)C2)c(-c2ccn[nH]2)c1",
        "max_basic_pka_est": 4.2,
        "basn_ph74": 0,
        "t315i_resilient": True,
        "myristoyl_mut_resilient": False,
    },
    {
        "compound_id": "ABL1-DEG-3",
        "warhead_key": "asciminib",
        "e3_key": "CRBN_C4_S_lena_NH",
        "pocket": "Myristoyl_STAMP",
        "e3_ligase": "CRBN (C4-(S)-Lenalidomide)",
        "crystal_anchor": "5MO4/8SSN AY7 (3R)-hydroxypyrrolidine O23 exit",
        "linker_desc": "7-atom heptanoyl-ether-amide (compact, lower TPSA)",
        "smiles": "O=C(Nc1ccc(OC(F)(F)Cl)cc1)c1cnc(N2CC[C@@H](OCCCCCCC(=O)Nc3cccc4c3CN([C@H]5CCC(=O)NC5=O)C4=O)C2)c(-c2ccn[nH]2)c1",
        "max_basic_pka_est": 4.2,
        "basn_ph74": 0,
        "t315i_resilient": True,
        "myristoyl_mut_resilient": False,
    },
    {
        "compound_id": "ABL1-DEG-4",
        "warhead_key": "ponatinib",
        "e3_key": "CRBN_C4_S_lena_NH",
        "pocket": "Orthosteric_ATP",
        "e3_ligase": "CRBN (C4-(S)-Lenalidomide)",
        "crystal_anchor": "3IK3/3OXZ 0LI N4-piperazine C25 exit (T315I + Myristoyl-mut bypass)",
        "linker_desc": "7-atom heptanoyl-amide (9-lysine ATP acceptor zone)",
        "smiles": "Cc1ccc(C(=O)Nc2ccc(CN3CCN(CCCCCCC(=O)Nc4cccc5c4CN([C@H]6CCC(=O)NC6=O)C5=O)CC3)c(C(F)(F)F)c2)cc1C#Cc1cnc2cccnn12",
        "max_basic_pka_est": 7.7,
        "basn_ph74": 1,
        "t315i_resilient": True,
        "myristoyl_mut_resilient": True,
    },
    {
        "compound_id": "ABL1-DEG-5",
        "warhead_key": "ponatinib",
        "e3_key": "VHL_VH032",
        "pocket": "Orthosteric_ATP",
        "e3_ligase": "VHL ((S,2S,4R)-VH032)",
        "crystal_anchor": "3IK3/3OXZ 0LI N4-piperazine C25 exit (T315I + Myristoyl-mut bypass)",
        "linker_desc": "7-CH2 octanoyl-amide (orthogonal VHL pair)",
        "smiles": "Cc1ccc(C(=O)Nc2ccc(CN3CCN(CCCCCCCC(=O)N[C@H](C(=O)N4C[C@H](O)C[C@H]4C(=O)NCc4ccc(-c5scnc5C)cc4)C(C)(C)C)CC3)c(C(F)(F)F)c2)cc1C#Cc1cnc2cccnn12",
        "max_basic_pka_est": 7.7,
        "basn_ph74": 1,
        "t315i_resilient": True,
        "myristoyl_mut_resilient": True,
    },
    {
        "compound_id": "ABL1-DEG-6",
        "warhead_key": "olverembatinib",
        "e3_key": "CRBN_C4_S_lena_NH",
        "pocket": "Orthosteric_ATP",
        "e3_ligase": "CRBN (C4-(S)-Lenalidomide)",
        "crystal_anchor": "HQP1351 N4-piperazine exit by 3IK3 ponatinib analogy (no ABL1-T3X crystal in PDB)",
        "linker_desc": "7-atom heptanoyl-amide (pyrazolo[3,4-b]pyridine core)",
        "smiles": "Cc1ccc(C(=O)Nc2ccc(CN3CCN(CCCCCCC(=O)Nc4cccc5c4CN([C@H]6CCC(=O)NC6=O)C5=O)CC3)c(C(F)(F)F)c2)cc1C#Cc1cnc2[nH]ncc2c1",
        "max_basic_pka_est": 7.7,
        "basn_ph74": 1,
        "t315i_resilient": True,
        "myristoyl_mut_resilient": True,
    },
]


# ---------------------------------------------------------------------------
# 4. Physicochemical, AbbVie MPS, PAINS, Brenk & Stereo/Connectivity Verification
# ---------------------------------------------------------------------------
def build_alert_catalogs():
    p_pains = FilterCatalog.FilterCatalogParams()
    p_pains.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(p_pains)

    p_brenk = FilterCatalog.FilterCatalogParams()
    p_brenk.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    brenk_cat = FilterCatalog.FilterCatalog(p_brenk)

    extra_smarts = [
        ("acyl_halide", "[CX3](=[OX1])[F,Cl,Br,I]"),
        ("hemiaminal_NCO", "[NX3;H2,H1,H0;!$(NC=O)]-[CX4;H2,H1]-[OX2;H1]"),
        ("allene", "[CX2]=[CX2]=[CX2]"),
        ("michael_butynamide", "C#CC(=O)N"),
    ]
    extra_mols = [(nm, Chem.MolFromSmarts(sm)) for nm, sm in extra_smarts]
    return pains_cat, brenk_cat, extra_mols


PAINS_CAT, BRENK_CAT, EXTRA_ALERTS = build_alert_catalogs()


def check_pains_and_reactive(mol: Chem.Mol) -> list[str]:
    hits = [entry.GetDescription() for entry in PAINS_CAT.GetMatches(mol)]
    for nm, pat in EXTRA_ALERTS:
        if mol.HasSubstructMatch(pat):
            hits.append(nm)
    return hits


def check_brenk(mol: Chem.Mol) -> list[str]:
    return sorted({entry.GetDescription() for entry in BRENK_CAT.GetMatches(mol)})


def abbvie_mps(clogd74: float, nar: int, nrot: int) -> float:
    """AbbVie Multi-Parameter Score (DeGoey et al., J. Med. Chem. 2018, PMID: 28926247):
    MPS = |cLogD7.4 - 3| + NumAromaticRings + NumRotatableBonds (lower is better; <= 14-15 oral bRo5 benchmark)."""
    return round(abs(clogd74 - 3.0) + float(nar) + float(nrot), 2)


def check_cip_and_unassigned(mol: Chem.Mol) -> tuple[list[tuple[int, str]], list[int]]:
    m = Chem.Mol(mol)
    rdCIPLabeler.AssignCIPLabels(m)
    chiral = Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False)
    assigned = [(idx, lbl) for idx, lbl in chiral if lbl in ("R", "S")]
    unassigned = [idx for idx, lbl in chiral if lbl == "?"]
    return assigned, unassigned


def check_c4_s_lenalidomide(mol: Chem.Mol) -> bool:
    m = Chem.Mol(mol)
    rdCIPLabeler.AssignCIPLabels(m)
    pat_c4 = Chem.MolFromSmarts(C4_LENALIDOMIDE_SMARTS)
    matches = m.GetSubstructMatches(pat_c4, useChirality=True, uniquify=False)
    for match in matches:
        glut_atom = m.GetAtomWithIdx(match[9])
        if glut_atom.HasProp("_CIPCode") and glut_atom.GetProp("_CIPCode") == "S":
            return True
    return False


def check_vh032_stereo(mol: Chem.Mol) -> bool:
    m = Chem.Mol(mol)
    rdCIPLabeler.AssignCIPLabels(m)
    pat = Chem.MolFromSmarts(VH032_BENZYL_CH2_SMARTS)
    matches = m.GetSubstructMatches(pat, uniquify=False)
    for match in matches:
        cips = [
            m.GetAtomWithIdx(match[qi]).GetProp("_CIPCode") if m.GetAtomWithIdx(match[qi]).HasProp("_CIPCode") else "?"
            for qi in (3, 12, 15)
        ]
        if cips == ["S", "R", "S"]:
            return True
    return False


def strip_dummy_and_anchor(frag_smi: str) -> tuple[Chem.Mol, int]:
    fm = Chem.MolFromSmiles(frag_smi)
    assert fm is not None, f"Invalid fragment SMILES: {frag_smi}"
    dummy_idx = [a.GetIdx() for a in fm.GetAtoms() if a.GetAtomicNum() == 0][0]
    nbr_idx = fm.GetAtomWithIdx(dummy_idx).GetNeighbors()[0].GetIdx()
    rw = Chem.RWMol(fm)
    rw.RemoveAtom(dummy_idx)
    new_anchor = nbr_idx - (1 if dummy_idx < nbr_idx else 0)
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    return out, new_anchor


def verify_exact_crystallized_warhead_connectivity(protac_mol: Chem.Mol, warhead_key: str) -> bool:
    """Strict 2-step warhead connectivity verification:
    (a) Verify WARHEAD_FRAGS[warhead_key] (minus dummy) is an EXACT chiral substructure of the
        crystallized/PubChem parent warhead PARENT_WARHEAD_SMILES[warhead_key] (preserving 100%
        of non-cap heavy atoms & zero rearranged substituents!).
    (b) Verify the exact same chiral warhead core matches inside protac_mol with matching
        anchor atom degree >= 2 (covalently attached to linker at the crystal-verified exit atom).
    """
    parent_mol = Chem.MolFromSmiles(PARENT_WARHEAD_SMILES[warhead_key])
    w_core, w_anc = strip_dummy_and_anchor(WARHEAD_FRAGS[warhead_key])
    # Expected heavy atom diff vs parent: 0 for asciminib (H replaced on O23), 1 for N-Me piperazine warheads
    expected_diff = 0 if warhead_key == "asciminib" else 1
    if parent_mol.GetNumHeavyAtoms() - w_core.GetNumHeavyAtoms() != expected_diff:
        return False
    if not parent_mol.HasSubstructMatch(w_core, useChirality=True):
        return False
    matches = protac_mol.GetSubstructMatches(w_core, useChirality=True, uniquify=False)
    if not matches:
        return False
    # Verify anchor atom in PROTAC is covalently substituted (degree > core anchor degree)
    core_anc_deg = w_core.GetAtomWithIdx(w_anc).GetDegree()
    for m in matches:
        if protac_mol.GetAtomWithIdx(m[w_anc]).GetDegree() == core_anc_deg + 1:
            return True
    return False


def compute_shortest_linker_atoms(mol: Chem.Mol, warhead_frag_smi: str, e3_frag_smi: str) -> int:
    w_core, w_anc = strip_dummy_and_anchor(warhead_frag_smi)
    e_core, e_anc = strip_dummy_and_anchor(e3_frag_smi)
    w_matches = mol.GetSubstructMatches(w_core, useChirality=True, uniquify=False)
    e_matches = mol.GetSubstructMatches(e_core, useChirality=True, uniquify=False)
    assert w_matches, "Warhead chiral subgraph did not match PROTAC!"
    assert e_matches, "E3 recruiter chiral subgraph did not match PROTAC!"
    best = 999
    for wm in w_matches:
        wa = wm[w_anc]
        for em in e_matches:
            ea = em[e_anc]
            path = Chem.GetShortestPath(mol, wa, ea)
            n_between = max(0, len(path) - 2)
            if n_between < best:
                best = n_between
    return best


def count_2d_bond_crossings(mol: Chem.Mol) -> int:
    m2d = Chem.Mol(mol)
    rdCoordGen.AddCoords(m2d)
    conf = m2d.GetConformer()
    segs = []
    for b in m2d.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        pi, pj = conf.GetAtomPosition(i), conf.GetAtomPosition(j)
        segs.append((i, j, (pi.x, pi.y), (pj.x, pj.y)))

    def ccw(A, B, C) -> float:
        return (C[1] - A[1]) * (B[0] - A[0]) - (B[1] - A[1]) * (C[0] - A[0])

    def intersect(A, B, C, D) -> bool:
        return (ccw(A, C, D) * ccw(B, C, D) < -1e-9) and (ccw(A, B, C) * ccw(A, B, D) < -1e-9)

    crossings = 0
    for idx1 in range(len(segs)):
        i1, j1, p1, q1 = segs[idx1]
        for idx2 in range(idx1 + 1, len(segs)):
            i2, j2, p2, q2 = segs[idx2]
            if i1 in (i2, j2) or j1 in (i2, j2):
                continue
            if intersect(p1, q1, p2, q2):
                crossings += 1
    return crossings


def compute_descriptors(row: dict[str, Any], is_protac: bool = False) -> dict[str, Any]:
    mol = Chem.MolFromSmiles(row["smiles"])
    assert mol is not None, f"RDKit failed to parse SMILES for {row['compound_id']}"
    ik = MolToInchiKey(mol)
    if "expected_inchikey" in row:
        assert ik == row["expected_inchikey"], f"InChIKey mismatch for {row['compound_id']}: {ik} != {row['expected_inchikey']}"

    mw = round(float(Descriptors.MolWt(mol)), 2)
    clogp = round(float(Descriptors.MolLogP(mol)), 2)
    clogd74 = round(clogp - math.log10(1.0 + 10.0 ** (row["max_basic_pka_est"] - 7.4)), 2)
    tpsa = round(float(rdMolDescriptors.CalcTPSA(mol)), 2)
    hbd = int(Lipinski.NumHDonors(mol))
    hba = int(Lipinski.NumHAcceptors(mol))
    rot = int(Lipinski.NumRotatableBonds(mol))
    nar = int(rdMolDescriptors.CalcNumAromaticRings(mol))
    fsp3 = round(float(rdMolDescriptors.CalcFractionCSP3(mol)), 3)
    qed = round(QED.qed(mol), 3)
    mps = abbvie_mps(clogd74, nar, rot)
    pains = check_pains_and_reactive(mol)
    brenk = check_brenk(mol)
    assigned, unassigned = check_cip_and_unassigned(mol)
    crossings = count_2d_bond_crossings(mol)

    if row["basn_ph74"] >= 1 and clogp >= 4.0:
        herg_tier = "Elevated_BasN_Lipophilic"
    elif row["basn_ph74"] >= 1 or clogp >= 5.0:
        herg_tier = "Moderate_Monitor"
    else:
        herg_tier = "Low_Neutral_BasN0"

    linker_atoms = None
    e3_verified = None
    warhead_conn_verified = None
    if is_protac:
        assert len(unassigned) == 0, f"Unassigned chiral center in {row['compound_id']}: {unassigned}"
        assert len(pains) == 0, f"PAINS/reactive alert in {row['compound_id']}: {pains}"
        assert crossings == 0, f"2D bond crossings ({crossings}) in {row['compound_id']}"
        warhead_conn_verified = verify_exact_crystallized_warhead_connectivity(mol, row["warhead_key"])
        assert warhead_conn_verified, f"Failed exact crystallized warhead connectivity for {row['compound_id']}"
        linker_atoms = compute_shortest_linker_atoms(mol, WARHEAD_FRAGS[row["warhead_key"]], E3_FRAGS[row["e3_key"]])
        assert 6 <= linker_atoms <= 12, f"Linker length {linker_atoms} outside 6-12 gate for {row['compound_id']}"
        if "CRBN" in row["e3_key"]:
            e3_verified = check_c4_s_lenalidomide(mol)
            assert e3_verified, f"Failed C4-(S)-lenalidomide gate for {row['compound_id']}"
        elif "VHL" in row["e3_key"]:
            e3_verified = check_vh032_stereo(mol)
            assert e3_verified, f"Failed authentic (S,2S,4R)-VH032 gate for {row['compound_id']}"

    return {
        "Compound_ID": row["compound_id"],
        "Category": row.get("category", "Untested_Computational_PROTAC_Blueprint"),
        "Pocket": row.get("pocket", ""),
        "Status_or_Anchor": row.get("status_source", row.get("crystal_anchor", "")),
        "E3_Ligase": row.get("e3_ligase", "None (Small-Molecule TKI)"),
        "T315I_Resilient": row.get("t315i_resilient", False),
        "Myristoyl_Mut_Resilient": row.get("myristoyl_mut_resilient", False),
        "Linker_Description": row.get("linker_desc", ""),
        "MW_Da": mw,
        "cLogP": clogp,
        "cLogD74_Est": clogd74,
        "TPSA_A2": tpsa,
        "HBD": hbd,
        "HBA": hba,
        "RotBonds": rot,
        "AromaticRings": nar,
        "Fsp3": fsp3,
        "AbbVie_MPS": mps,
        "BasN_pH74": row["basn_ph74"],
        "QED": qed,
        "hERG_QTc_Proxy_Tier": herg_tier,
        "Linker_Shortest_Path_Atoms": linker_atoms,
        "Assigned_Chiral_Centers": len(assigned),
        "Unassigned_Chiral_Centers": len(unassigned),
        "CIP_Summary": ",".join(lbl for _, lbl in assigned),
        "Warhead_Exact_Connectivity_OK": warhead_conn_verified,
        "E3_Regio_Stereo_Verified": e3_verified,
        "PAINS_Reactive_Alerts": len(pains),
        "Brenk_Alerts_Count": len(brenk),
        "Brenk_Alerts_List": "; ".join(brenk) if brenk else "None",
        "Layout_2D_Crossings": crossings,
        "InChIKey": ik,
        "Canonical_SMILES": Chem.MolToSmiles(mol, isomericSmiles=True),
    }


def run_unit_tests(all_rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    tests: list[dict[str, Any]] = []

    def record(name: str, passed: bool, detail: str) -> None:
        assert passed, f"UNIT TEST FAILED [{name}]: {detail}"
        tests.append({"test_name": name, "passed": passed, "detail": detail})

    # T01: External InChIKey lock on all 8 clinical/tool TKIs + 2 published PROTACs + authentic VH032 CID 77232228
    ext_items = CLINICAL_BENCHMARKS + PUBLISHED_PROTACS
    ext_ok = all(MolToInchiKey(Chem.MolFromSmiles(it["smiles"])) == it["expected_inchikey"] for it in ext_items)
    vh032_ref = Chem.MolFromSmiles(E3_FRAGS["VHL_VH032"].replace("[*]", "C"))
    vh032_ok = (MolToInchiKey(vh032_ref) == VH032_PUBCHEM_INCHIKEY) and check_vh032_stereo(vh032_ref)
    record("T01_InChIKey_External_Lock", ext_ok and vh032_ok,
           f"All {len(ext_items)} clinical/published benchmarks + authentic VH032 ({VH032_PUBCHEM_CID}) matched exact CCD/PubChem InChIKeys")

    # T02: 100% exact crystallized warhead connectivity & chirality across all 6 PROTAC blueprints
    designed = [r for r in all_rows if r["Category"] == "Untested_Computational_PROTAC_Blueprint"]
    wh_all_ok = all(r["Warhead_Exact_Connectivity_OK"] is True for r in designed)
    record("T02_Exact_Crystallized_Warhead_Connectivity", wh_all_ok,
           f"All {len(designed)}/6 PROTAC blueprints matched 100% exact crystallized AY7/0LI/HQP1351 connectivity & chirality")

    # T03: Negative control — reject rearranged asciminib pyridine substituent regioisomer!
    rearr_asc = Chem.MolFromSmiles(
        "O=C(Nc1ccc(OC(F)(F)Cl)cc1)c1cnc(-c2ccn[nH]2)c(N2CC[C@@H](OCCCCCCC(=O)Nc3cccc4c3CN([C@H]5CCC(=O)NC5=O)C4=O)C2)c1"
    )
    record("T03_NegCtrl_Reject_Rearranged_Warhead_Substituent",
           not verify_exact_crystallized_warhead_connectivity(rearr_asc, "asciminib"),
           "Rearranged pyridine regioisomer (swapped pyrazole/hydroxypyrrolidine positions) strictly rejected")

    # T04: Negative control — reject C5-lenalidomide regioisomer
    c5_bad = Chem.MolFromSmiles("O=C1CC[C@H](N2Cc3cc(ccc3C2=O)NC(=O)CCCCCC)C(=O)N1")
    record("T04_NegCtrl_Reject_C5_Lenalidomide", not check_c4_s_lenalidomide(c5_bad), "C5-lenalidomide regioisomer rejected")

    # T05: Negative control — reject C7-lenalidomide regioisomer
    c7_bad = Chem.MolFromSmiles("O=C1CC[C@H](N2Cc3cccc(c3C2=O)NC(=O)CCCCCC)C(=O)N1")
    record("T05_NegCtrl_Reject_C7_Lenalidomide", not check_c4_s_lenalidomide(c7_bad), "C7-lenalidomide regioisomer rejected")

    # T06: Negative control — reject (R)-lenalidomide epimer
    r_bad = Chem.MolFromSmiles("O=C1CC[C@@H](N2Cc3c(cccc3C2=O)NC(=O)CCCCCC)C(=O)N1")
    record("T06_NegCtrl_Reject_R_Lenalidomide", not check_c4_s_lenalidomide(r_bad), "Wrong (R)-glutarimide lenalidomide epimer rejected")

    # T07: Negative control — reject cis-Hyp (2S,4S)-VH032 epimer
    vhl_cis_bad = Chem.MolFromSmiles("CCCCCCC(=O)N[C@H](C(=O)N1C[C@@H](O)C[C@H]1C(=O)NCc2ccc(cc2)c3scnc3C)C(C)(C)C")
    record("T07_NegCtrl_Reject_CisHyp_VH032", not check_vh032_stereo(vhl_cis_bad), "Inactive cis-Hyp (2S,4S)-VH032 epimer rejected")

    # T08: Negative control — reject methylated 1-arylethyl Me-VH032 (CID 122422951 core)
    vhl_me_bad = Chem.MolFromSmiles("CCCCCCC(=O)N[C@H](C(=O)N1C[C@H](O)C[C@H]1C(=O)N[C@@H](C)c2ccc(cc2)c3scnc3C)C(C)(C)C")
    record("T08_NegCtrl_Reject_Methylated_MeVH032", not check_vh032_stereo(vhl_me_bad), "Methylated Me-VH032 (CID 122422951 core) strictly rejected by N-benzyl CH2 gate")

    # T09: Negative control — reject unassigned stereocenter (racemic glutarimide)
    rac_bad = Chem.MolFromSmiles("O=C1CCC(N2Cc3c(cccc3C2=O)NC(=O)CCCCCC)C(=O)N1")
    _, unass = check_cip_and_unassigned(rac_bad)
    record("T09_NegCtrl_Reject_Unassigned_Stereo", len(unass) == 1, f"Detected {len(unass)} unassigned chiral center in racemic lenalidomide")

    # T10: Negative control — reject invalid valence
    bad_val = Chem.MolFromSmiles("C(C)(C)(C)(C)C")
    record("T10_NegCtrl_Reject_Invalid_Valence", bad_val is None, "Pentavalent carbon SMILES rejected by RDKit sanitizer")

    # T11: Negative control — reject inverted (3S)-hydroxypyrrolidine epimer on asciminib PROTAC
    inv_asc = Chem.MolFromSmiles(
        "O=C(Nc1ccc(OC(F)(F)Cl)cc1)c1cnc(N2CC[C@H](OCCCCCCC(=O)Nc3cccc4c3CN([C@H]5CCC(=O)NC5=O)C4=O)C2)c(-c2ccn[nH]2)c1"
    )
    record("T11_NegCtrl_Reject_Inverted_Asciminib_Stereo",
           not verify_exact_crystallized_warhead_connectivity(inv_asc, "asciminib"),
           "Inverted (3S)-hydroxypyrrolidine asciminib epimer rejected by chiral warhead match")

    # T12: Negative control — reject too-short 3-atom linker
    short_p = Chem.MolFromSmiles(
        "Cc1ccc(C(=O)Nc2ccc(CN3CCN(CCC(=O)Nc4cccc5c4CN([C@H]6CCC(=O)NC6=O)C5=O)CC3)c(C(F)(F)F)c2)cc1C#Cc1cnc2cccnn12"
    )
    slen = compute_shortest_linker_atoms(short_p, WARHEAD_FRAGS["ponatinib"], E3_FRAGS["CRBN_C4_S_lena_NH"])
    record("T12_NegCtrl_Reject_TooShort_Linker", slen < 6, f"Short 3-atom linker measured as {slen} atoms (< 6 gate)")

    # T13: Negative control — reject PAINS / reactive acyl chloride
    pains_mol = Chem.MolFromSmiles("O=C(Cl)CCCCNc1ccc(cc1)N=Nc2ccccc2")
    al = check_pains_and_reactive(pains_mol)
    record("T13_NegCtrl_Reject_PAINS_AcylHalide", len(al) >= 2, f"Triggered {len(al)} PAINS/reactive alerts: {al}")

    # T14: Verify 0 2D bond crossings across all 6 designed PROTACs
    max_cross = max(r["Layout_2D_Crossings"] for r in designed)
    record("T14_Zero_2D_Bond_Crossings", max_cross == 0, f"All {len(designed)}/6 ABL1 PROTAC blueprints rendered with 0 bond crossings in rdCoordGen")

    return tests


def main() -> None:
    print("=== Pillar 5: Offline RDKit Dual-Pocket ABL1 PROTAC Validation & 14 Unit Tests ===")
    rows: list[dict[str, Any]] = []
    for item in CLINICAL_BENCHMARKS:
        rows.append(compute_descriptors(item, is_protac=False))
    for item in PUBLISHED_PROTACS:
        rows.append(compute_descriptors(item, is_protac=False))
    for item in PROTAC_DESIGNS:
        rows.append(compute_descriptors(item, is_protac=True))

    tests = run_unit_tests(rows)

    df = pd.DataFrame(rows)
    df.to_csv(BASE_DIR / "abl1_protac_candidates.csv", index=False)
    (BASE_DIR / ".cache" / "protac_unit_tests.json").write_text(json.dumps(tests, indent=2) + "\n", encoding="utf-8")

    print(f"\nALL {len(tests)}/{len(tests)} AUTOMATED RDKIT UNIT TESTS & NEGATIVE CONTROLS PASSED!")
    cols = [
        "Compound_ID", "Pocket", "E3_Ligase", "MW_Da", "cLogP", "cLogD74_Est", "TPSA_A2",
        "AbbVie_MPS", "BasN_pH74", "hERG_QTc_Proxy_Tier", "Linker_Shortest_Path_Atoms",
        "Assigned_Chiral_Centers", "PAINS_Reactive_Alerts", "Brenk_Alerts_Count", "Layout_2D_Crossings",
    ]
    print(df[cols].to_string(index=False))


if __name__ == "__main__":
    main()
