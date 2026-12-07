#!/usr/bin/env python3
"""Pillar 1: Broad DepMap 24Q4, Open Targets 26.12 & PRISM 24Q2 Functional Genomics Audit for ABL1 (BCR-ABL1).

Quantifies four core translational genomics axes for ABL1 (ENSG00000097007, NM_005157.6 / NM_007313.3):
  1. Single-nucleotide sgRNA fusion-breakpoint audit mapping every Avana (n=4), KY (n=5),
     and Humagne (n=2 dual-guide pairs / 4 spacers) ABL1 guide AND every Avana/KY/Humagne
     BCR guide against canonical GRCh38 NM_005157.6 (isoform 1a, 11 exons), NM_007313.3
     (isoform 1b, 11 exons), and NM_004327.4 (BCR, 23 exons) relative to the canonical
     BCR-ABL1 a2 junction (chr9:130,854,064:+; p210 e13a2/e14a2 and p190 e1a2) and
     NUP214-ABL1 / ETV6-ABL1 breakpoints.
  2. Strict PatientID-deduplicated pan-cancer and lineage/fusion-stratified Chronos audit
     separating Broad DepMap 24Q4 (1,178 models; 1,129 unique PatientIDs; collapsing duplicate
     donor PT-y8u0p3 = K-562 + P2UR/K-562) from post-24Q4 Open Targets 26.12 additions
     (1,361 models; 16 < -0.5 including HNT-34, MSKPCA3, MG-63), while auditing HAP1
     (genotype-positive, dependency-negative BCR-ABL1 bypass control) and non-fusion outliers.
  3. Downstream BCR-ABL1 signaling co-dependencies (BCR, STAT5A/B, CRKL, GAB2, GRB2, PTPN11,
     MYC, BCL2L1, MCL1, GATA1) and E3 ligase essentiality/expression (CRBN, VHL, XIAP, MDM2),
     noting 2D-normoxia HIF1A stabilization as an untested hypothesis for VHL.
  4. Broad PRISM 24Q2 chemical selectivity across REP.1M (asciminib, imatinib, radotinib in
     868-877 deduplicated solid + suspension lines including 10-11 CML + SUP-B15 + ALL-SIL
     NUP214-ABL1) and REP.PRIMARY (dasatinib, nilotinib, bosutinib, ponatinib, imatinib,
     flumatinib, rebastinib, GNF-2, GNF-5, bafetinib, saracatinib in 465-550 non-fusion solid
     lines), reporting both all-non-fusion and annotated-solid subsets and cross-screen batch shift.

100% portable: uses Path(__file__).resolve().parent and .cache/depmap/.
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import ssl
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "depmap"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
OT_CACHE = BASE_DIR / ".cache" / "opentargets_abl1_full.json"

try:
    import certifi
    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except Exception:
    SSL_CTX = ssl.create_default_context()

FIGSHARE_URLS = {
    "CRISPRInferredGuideEfficacy.csv": "https://ndownloader.figshare.com/files/51064919",
    "Repurposing_Public_24Q2_Extended_Primary_Compound_List.csv": "https://ndownloader.figshare.com/files/46630981",
    "Repurposing_Public_24Q2_Cell_Line_Meta_Data.csv": "https://ndownloader.figshare.com/files/46630978",
    "Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv": "https://ndownloader.figshare.com/files/46630984",
    "AvanaGuideMap.csv": "https://ndownloader.figshare.com/files/51063575",
    "KYGuideMap.csv": "https://ndownloader.figshare.com/files/51065258",
    "HumagneGuideMap.csv": "https://ndownloader.figshare.com/files/51065234",
}

UCSC_URLS = {
    "ucsc_refseq_abl1.json": "https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeqCurated;chrom=chr9;start=130713000;end=130888000",
    "ucsc_refseq_bcr.json": "https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeqCurated;chrom=chr22;start=23179000;end=23320000",
}

# Canonical GRCh38 BCR-ABL1 / NUP214-ABL1 / ETV6-ABL1 junctions (from OmicsFusionFiltered.csv)
ABL1_A2_RIGHT_BP = 130854064   # chr9:130,854,064:+ (start of NM_005157.6 & NM_007313.3 Exon 2)
BCR_E1_LEFT_BP = 23182239      # chr22:23,182,239:+ (end of NM_004327.4 Exon 1; p190 e1a2)
BCR_E13_LEFT_BP = 23289621     # chr22:23,289,621:+ (end of NM_004327.4 Exon 13; p210 b2a2/e13a2)
BCR_E14_LEFT_BP = 23290413     # chr22:23,290,413:+ (end of NM_004327.4 Exon 14; p210 b3a2/e14a2)

CURATED_GENES = [
    "ABL1", "BCR", "ABL2", "STAT5A", "STAT5B", "CRKL", "GAB2", "GRB2", "SOS1",
    "PTPN11", "MYC", "BCL2L1", "MCL1", "BCL2", "CCND2", "PIM1", "GATA1", "KLF1",
    "LYN", "HCK", "SRC", "FYN", "KIT", "PDGFRA", "PDGFRB", "NUP214",
    "CRBN", "VHL", "XIAP", "MDM2", "DCAF15",
]

PRISM_ABL_PANEL = [
    ("Asciminib", "BRD:BRD-K00003456-001-01-9", "REP.1M", "STAMP Myristoyl Allosteric (FDA)"),
    ("Imatinib (REP.1M)", "BRD:BRD-K92723993-001-17-4", "REP.1M", "Type II ATP-Competitive (1st-gen FDA)"),
    ("Radotinib", "BRD:BRD-K00004716-001-01-9", "REP.1M", "Type II ATP-Competitive (2nd-gen Korea)"),
    ("Imatinib (REP.PRIMARY)", "BRD:BRD-K92723993-001-06-7", "REP.PRIMARY", "Type II ATP-Competitive (1st-gen FDA)"),
    ("Dasatinib", "BRD:BRD-K49328571-001-15-0", "REP.PRIMARY", "Type I Dual SRC/ABL (2nd-gen FDA)"),
    ("Nilotinib", "BRD:BRD-K81528515-001-13-8", "REP.PRIMARY", "Type II ATP-Competitive (2nd-gen FDA)"),
    ("Bosutinib", "BRD:BRD-K99964838-001-11-9", "REP.PRIMARY", "Type I Dual SRC/ABL (2nd-gen FDA)"),
    ("Ponatinib", "BRD:BRD-K44227013-001-06-4", "REP.PRIMARY", "Type II Pan-BCR-ABL T315I (3rd-gen FDA)"),
    ("Flumatinib", "BRD:BRD-K68870568-066-01-5", "REP.PRIMARY", "Type II ATP-Competitive (China)"),
    ("Bafetinib", "BRD:BRD-A75975749-001-01-4", "REP.PRIMARY", "Type II Dual LYN/ABL (Investigational)"),
    ("Rebastinib", "BRD:BRD-K76694128-001-05-0", "REP.PRIMARY", "Switch-Control Multi-Kinase (TIE2/ABL)"),
    ("GNF-2", "BRD:BRD-K97056771-001-13-1", "REP.PRIMARY", "Myristoyl Allosteric Progenitor (Tool)"),
    ("GNF-5", "BRD:BRD-K87632963-001-03-0", "REP.PRIMARY", "Myristoyl Allosteric Progenitor (Tool)"),
    ("Saracatinib", "BRD:BRD-K19540840-001-09-4", "REP.PRIMARY", "Type I SRC/ABL Inhibitor (Tool)"),
]


def clean_zero(val: float | int | None, ndigits: int = 4) -> float | None:
    if val is None or (isinstance(val, float) and (math.isnan(val) or math.isinf(val))):
        return None
    r = round(float(val), ndigits)
    return 0.0 if r == 0.0 else r


def ensure_opentargets_snapshot() -> Path:
    """Load cached Open Targets 26.12 snapshot or fetch paginated depMapEssentiality via GraphQL API.

    Fails loudly if the snapshot is absent and network retrieval cannot populate it, so the
    Open Targets layer is never silently dropped during reproduction.
    """
    if OT_CACHE.exists() and OT_CACHE.stat().st_size > 1000:
        return OT_CACHE
    query = """
    query Abl1DepMap($id: String!) {
      target(ensemblId: $id) {
        id
        approvedSymbol
        depMapEssentiality {
          tissueName
          screens { depmapId cellLineName geneEffect expression }
        }
      }
    }
    """
    payload = json.dumps({"query": query, "variables": {"id": "ENSG00000097007"}}).encode("utf-8")
    req = urllib.request.Request(
        "https://api.platform.opentargets.org/api/v4/graphql",
        data=payload,
        headers={
            "Content-Type": "application/json",
            "User-Agent": "ABL1-Translational-Pharmacology/1.0",
        },
    )
    try:
        with urllib.request.urlopen(req, context=SSL_CTX, timeout=60) as resp:
            raw = json.loads(resp.read().decode("utf-8"))
    except Exception as exc:
        raise FileNotFoundError(
            f"Missing required Open Targets snapshot at {OT_CACHE} and GraphQL fetch failed ({exc}). "
            "Provide .cache/opentargets_abl1_full.json (Open Targets 26.12) or run with network access."
        ) from exc
    blocks = raw.get("data", {}).get("target", {}).get("depMapEssentiality") or []
    if not blocks:
        raise RuntimeError("Open Targets GraphQL returned empty depMapEssentiality payload.")
    wrapped = {"data": {"target": {"id": "ENSG00000097007", "approvedSymbol": "ABL1", "depMapEssentiality": {"rows": blocks}}}}
    OT_CACHE.parent.mkdir(parents=True, exist_ok=True)
    OT_CACHE.write_text(json.dumps(wrapped, indent=2) + "\n", encoding="utf-8")
    return OT_CACHE


def ensure_file(filename: str, url: str) -> Path:
    dest = CACHE_DIR / filename
    if dest.exists() and dest.stat().st_size > 100:
        return dest
    req = urllib.request.Request(url, headers={"User-Agent": "ABL1-Translational-Pharmacology/1.0"})
    with urllib.request.urlopen(req, context=SSL_CTX, timeout=180) as resp:
        dest.write_bytes(resp.read())
    return dest


def load_exons(ucsc_file: Path, transcript_prefix: str, gene_sym: str) -> tuple[str, str, list[tuple[int, int, int]]]:
    data = json.loads(ucsc_file.read_text(encoding="utf-8"))
    recs = [
        x for x in data.get("ncbiRefSeqCurated", [])
        if x.get("name2", "").upper() == gene_sym.upper() and str(x.get("name", "")).startswith(transcript_prefix)
    ]
    if not recs:
        raise RuntimeError(f"Transcript {transcript_prefix} not found for {gene_sym}")
    rec = recs[0]
    starts = [int(v) + 1 for v in rec["exonStarts"].split(",") if v]
    ends = [int(v) for v in rec["exonEnds"].split(",") if v]
    strand = rec["strand"]
    pairs = list(zip(starts, ends))
    if strand == "-":
        pairs = list(reversed(pairs))
    exons = [(i + 1, a, b) for i, (a, b) in enumerate(pairs)]
    return rec["name"], strand, exons


def map_pos_to_exon(pos: int, exons: list[tuple[int, int, int]]) -> str:
    for ex_num, s, e in exons:
        if s <= pos <= e:
            return f"Exon {ex_num}"
    for idx in range(len(exons) - 1):
        e1, s1, b1 = exons[idx]
        e2, s2, b2 = exons[idx + 1]
        lo, hi = min(s1, b1, s2, b2), max(s1, b1, s2, b2)
        if lo <= pos <= hi:
            return f"Intron {e1}-{e2}"
    return "Flanking"


def abl1_domain_for_exon(exon_label: str) -> str:
    m = re.search(r"Exon (\d+)", exon_label)
    if not m:
        return "Intronic/Flanking"
    ex = int(m.group(1))
    if ex == 1:
        return "N-term Cap / Myristoylation (Exon 1a/1b, DELETED in BCR-ABL1)"
    if ex == 2:
        return "Cap-SH3 Linker / SH3 Domain (RETAINED)"
    if ex == 3:
        return "SH3-SH2 Regulatory Domain (RETAINED)"
    if ex == 4:
        return "SH2-Kinase Linker / N-lobe P-loop & ATP Site (RETAINED)"
    if ex in (5, 6):
        return "Kinase Hinge / Gatekeeper T315 & Catalytic Loop (RETAINED)"
    if ex == 7:
        return "Kinase C-lobe / DFG & Activation Loop (RETAINED)"
    if ex in (8, 9, 10):
        return "Kinase C-lobe / Myristoyl STAMP Pocket alphaI-helix (RETAINED)"
    return "C-terminal Proline-rich / NLS / F-actin Domain (RETAINED)"


def bcr_domain_for_exon(exon_label: str) -> str:
    m = re.search(r"Exon (\d+)", exon_label)
    if not m:
        return "Intronic/Flanking"
    ex = int(m.group(1))
    if ex == 1:
        return "Coiled-coil Oligomerization / Y177 GRB2-dock / Ser-Thr Kinase (RETAINED p190 & p210)"
    if 2 <= ex <= 13:
        return "DH / PH RhoGEF Regulatory Domain (RETAINED p210 only; DELETED p190)"
    if ex == 14:
        return "PH Domain Junction (RETAINED e14a2 p210 only)"
    return "C2 / RacGAP C-terminal Domain (DELETED in p190 & p210)"


def parse_alignment(aln: str) -> tuple[str, int, str] | None:
    if not aln or (isinstance(aln, float) and math.isnan(aln)):
        return None
    m = re.match(r"^(chr\w+)_(\d+)_([+-])$", str(aln).strip())
    if not m:
        return None
    return m.group(1), int(m.group(2)), m.group(3)


def main() -> None:
    for fn, url in FIGSHARE_URLS.items():
        ensure_file(fn, url)
    for fn, url in UCSC_URLS.items():
        ensure_file(fn, url)

    tx_1a, _, exons_1a = load_exons(CACHE_DIR / "ucsc_refseq_abl1.json", "NM_005157", "ABL1")
    tx_1b, _, exons_1b = load_exons(CACHE_DIR / "ucsc_refseq_abl1.json", "NM_007313", "ABL1")
    tx_bcr, _, exons_bcr = load_exons(CACHE_DIR / "ucsc_refseq_bcr.json", "NM_004327", "BCR")

    # 1. sgRNA fusion-breakpoint audit (ABL1 + BCR across Avana, KY, Humagne)
    eff_df = pd.read_csv(CACHE_DIR / "CRISPRInferredGuideEfficacy.csv")
    eff_col = [c for c in eff_df.columns if "efficacy" in c.lower()][0]
    sgrna_col = eff_df.columns[0]
    eff_map = dict(zip(eff_df[sgrna_col].astype(str), eff_df[eff_col].astype(float)))

    sgrna_rows: list[dict[str, Any]] = []
    for lib_name, fn in [("Avana", "AvanaGuideMap.csv"), ("KY", "KYGuideMap.csv"), ("Humagne", "HumagneGuideMap.csv")]:
        gm = pd.read_csv(CACHE_DIR / fn)
        for target_gene in ("ABL1", "BCR"):
            sub = gm[gm["Gene"].astype(str).str.startswith(f"{target_gene} ") | (gm["Gene"].astype(str) == target_gene)]
            for _, r in sub.iterrows():
                pairs = [(r["sgRNA"], r["GenomeAlignment"], 1)]
                if "sgRNA2" in r.index and pd.notna(r["sgRNA2"]):
                    pairs.append((r["sgRNA2"], r["GenomeAlignment2"], 2))
                for seq, aln, slot in pairs:
                    parsed = parse_alignment(aln)
                    if parsed is None:
                        sgrna_rows.append({
                            "gene": target_gene,
                            "library": lib_name,
                            "spacer_slot": slot,
                            "sgrna": str(seq),
                            "genome_alignment": "UNMAPPED_MULTI",
                            "chrom": "NA",
                            "cut_pos_grch38": None,
                            "strand": "NA",
                            "transcript": tx_1a if target_gene == "ABL1" else tx_bcr,
                            "exon": "Unmapped/Multi-hit",
                            "domain": "Unmapped/Multi-hit",
                            "retained_p210_e14a2": False,
                            "retained_p210_e13a2": False,
                            "retained_p190_e1a2": False,
                            "retained_nup214_abl1": False,
                            "used_by_chronos": bool(r.get("UsedByChronos", True)),
                            "inferred_guide_efficacy": clean_zero(eff_map.get(str(seq)), 4),
                        })
                        continue
                    chrom, pos, strand = parsed
                    if target_gene == "ABL1":
                        ex = map_pos_to_exon(pos, exons_1a)
                        dom = abl1_domain_for_exon(ex)
                        ret_a2 = pos >= ABL1_A2_RIGHT_BP
                        sgrna_rows.append({
                            "gene": "ABL1",
                            "library": lib_name,
                            "spacer_slot": slot,
                            "sgrna": str(seq),
                            "genome_alignment": str(aln),
                            "chrom": chrom,
                            "cut_pos_grch38": pos,
                            "strand": strand,
                            "transcript": tx_1a,
                            "exon": ex,
                            "domain": dom,
                            "retained_p210_e14a2": ret_a2,
                            "retained_p210_e13a2": ret_a2,
                            "retained_p190_e1a2": ret_a2,
                            "retained_nup214_abl1": ret_a2,
                            "used_by_chronos": bool(r.get("UsedByChronos", True)),
                            "inferred_guide_efficacy": clean_zero(eff_map.get(str(seq)), 4),
                        })
                    else:
                        ex = map_pos_to_exon(pos, exons_bcr)
                        dom = bcr_domain_for_exon(ex)
                        sgrna_rows.append({
                            "gene": "BCR",
                            "library": lib_name,
                            "spacer_slot": slot,
                            "sgrna": str(seq),
                            "genome_alignment": str(aln),
                            "chrom": chrom,
                            "cut_pos_grch38": pos,
                            "strand": strand,
                            "transcript": tx_bcr,
                            "exon": ex,
                            "domain": dom,
                            "retained_p210_e14a2": pos <= BCR_E14_LEFT_BP,
                            "retained_p210_e13a2": pos <= BCR_E13_LEFT_BP,
                            "retained_p190_e1a2": pos <= BCR_E1_LEFT_BP,
                            "retained_nup214_abl1": False,
                            "used_by_chronos": bool(r.get("UsedByChronos", True)),
                            "inferred_guide_efficacy": clean_zero(eff_map.get(str(seq)), 4),
                        })

    sgrna_df = pd.DataFrame(sgrna_rows)
    sgrna_df.to_csv(BASE_DIR / "depmap_abl1_sgrna_breakpoint_audit.csv", index=False)

    # Exact retention tests for sgRNA libraries (Avana/KY and all 13 spacers vs 0/9 NTRK1; paired McNemar for BCR)
    abl_ak = sgrna_df[(sgrna_df["gene"] == "ABL1") & (sgrna_df["library"].isin(["Avana", "KY"]))]
    abl_all = sgrna_df[sgrna_df["gene"] == "ABL1"]
    bcr_ak = sgrna_df[(sgrna_df["gene"] == "BCR") & (sgrna_df["library"].isin(["Avana", "KY"]))]
    # Contrast ABL1 Avana/KY retained (9/9) AND all 13/13 spacers vs canonical RTK ectodomain-deleted comparator (0/9 in NTRK1)
    _, p_abl_vs_null_rtk = stats.fisher_exact([[int(abl_ak["retained_p210_e14a2"].sum()), int((~abl_ak["retained_p210_e14a2"]).sum())], [0, 9]])
    _, p_abl_all13_vs_null_rtk = stats.fisher_exact([[int(abl_all["retained_p210_e14a2"].sum()), int((~abl_all["retained_p210_e14a2"]).sum())], [0, 9]])
    # Paired exact McNemar test on the same 9 BCR Avana/KY guides evaluated at p210 vs p190 breakpoints
    bcr_p210_only = int((bcr_ak["retained_p210_e14a2"] & (~bcr_ak["retained_p190_e1a2"])).sum())
    bcr_p190_only = int(((~bcr_ak["retained_p210_e14a2"]) & bcr_ak["retained_p190_e1a2"]).sum())
    p_bcr_p210_vs_p190_mcnemar = float(stats.binomtest(bcr_p210_only, bcr_p210_only + bcr_p190_only, 0.5, alternative="two-sided").pvalue) if (bcr_p210_only + bcr_p190_only) > 0 else 1.0

    # 2. Load Broad DepMap 24Q4 matrices (verify required files & columns loudly)
    for req_fn in ("Model.csv", "CRISPRScreenMap.csv", "OmicsFusionFiltered.csv", "CRISPRGeneEffect.csv",
                   "OmicsExpressionProteinCodingGenesTPMLogp1.csv", "OmicsAbsoluteCNGene.csv", "OmicsSomaticMutations.csv"):
        if not (CACHE_DIR / req_fn).exists():
            raise FileNotFoundError(f"Missing required Broad DepMap 24Q4 input: {CACHE_DIR / req_fn}")
    model_df = pd.read_csv(CACHE_DIR / "Model.csv")
    for col in ("ModelID", "CellLineName", "PatientID", "OncotreeLineage", "OncotreePrimaryDisease", "OncotreeSubtype"):
        assert col in model_df.columns, f"Missing required column '{col}' in Model.csv"
    screen_df = pd.read_csv(CACHE_DIR / "CRISPRScreenMap.csv")
    fus_df = pd.read_csv(CACHE_DIR / "OmicsFusionFiltered.csv")
    for col in ("ModelID", "FusionName", "LeftBreakpoint", "RightBreakpoint"):
        assert col in fus_df.columns, f"Missing required column '{col}' in OmicsFusionFiltered.csv"

    # Map screen library per ModelID
    lib_by_model: dict[str, str] = {}
    if "ModelID" in screen_df.columns and "ScreenID" in screen_df.columns:
        for mid, grp in screen_df.groupby("ModelID"):
            sids = sorted(set(grp["ScreenID"].astype(str)))
            libs = []
            for s in sids:
                sl = s.lower()
                if "avana" in sl:
                    libs.append("Avana")
                elif "ky" in sl or "score" in sl or "sanger" in sl:
                    libs.append("KY")
                elif "humagne" in sl:
                    libs.append("Humagne")
                else:
                    libs.append(s)
            lib_by_model[str(mid)] = "+".join(sorted(set(libs)))

    # Parse ABL1 fusions
    abl_fus = fus_df[fus_df["FusionName"].astype(str).str.contains("ABL1", na=False)].copy()
    fusion_summary_by_model: dict[str, dict[str, str]] = {}
    for mid, grp in abl_fus.groupby("ModelID"):
        fnames = sorted(set(grp["FusionName"].astype(str)))
        # Prioritize canonical driving fusions: BCR--ABL1, NUP214--ABL1, ETV6--ABL1
        driver_f = None
        isoform = "None"
        bp_str = ""
        for cand in ("BCR--ABL1", "NUP214--ABL1", "ETV6--ABL1"):
            sub = grp[grp["FusionName"] == cand]
            if not sub.empty:
                driver_f = cand
                lbps = sub["LeftBreakpoint"].astype(str).tolist()
                rbps = sub["RightBreakpoint"].astype(str).tolist()
                bp_str = f"{lbps[0]} -> {rbps[0]}"
                if cand == "BCR--ABL1":
                    if any("23290413" in x for x in lbps):
                        isoform = "p210 (e14a2/b3a2)"
                    elif any("23289621" in x for x in lbps):
                        isoform = "p210 (e13a2/b2a2)"
                    elif any("23182239" in x for x in lbps):
                        isoform = "p190 (e1a2)"
                    else:
                        isoform = "BCR-ABL1 (other)"
                else:
                    isoform = cand.replace("--", "-")
                break
        if driver_f is None:
            driver_f = ";".join(fnames)
            isoform = "Non-canonical/Reciprocal"
            bp_str = f"{grp.iloc[0]['LeftBreakpoint']} -> {grp.iloc[0]['RightBreakpoint']}"
        fusion_summary_by_model[str(mid)] = {
            "driver_fusion": driver_f,
            "fusion_isoform": isoform,
            "breakpoints": bp_str,
            "all_abl1_fusions": ";".join(fnames),
        }

    # Load CRISPRGeneEffect for curated genes
    eff_hdr = pd.read_csv(CACHE_DIR / "CRISPRGeneEffect.csv", nrows=0).columns.tolist()
    id_col = eff_hdr[0]
    col_map: dict[str, str] = {}
    for g in CURATED_GENES:
        matches = [c for c in eff_hdr[1:] if c.split(" ")[0] == g]
        if matches:
            col_map[g] = matches[0]
    eff_sub = pd.read_csv(CACHE_DIR / "CRISPRGeneEffect.csv", usecols=[id_col] + list(col_map.values()))
    eff_sub = eff_sub.rename(columns={id_col: "ModelID", **{v: k for k, v in col_map.items()}})

    # Load Expression (log2 TPM+1) for curated genes
    exp_hdr = pd.read_csv(CACHE_DIR / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", nrows=0).columns.tolist()
    exp_id = exp_hdr[0]
    exp_col_map: dict[str, str] = {}
    for g in CURATED_GENES:
        matches = [c for c in exp_hdr[1:] if c.split(" ")[0] == g]
        if matches:
            exp_col_map[g] = matches[0]
    exp_sub = pd.read_csv(CACHE_DIR / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", usecols=[exp_id] + list(exp_col_map.values()))
    exp_sub = exp_sub.rename(columns={exp_id: "ModelID", **{v: f"expr_{k}" for k, v in exp_col_map.items()}})

    # Load Absolute Copy Number for ABL1 and BCR
    cn_hdr = pd.read_csv(CACHE_DIR / "OmicsAbsoluteCNGene.csv", nrows=0).columns.tolist()
    cn_id = cn_hdr[0]
    cn_cols = [c for c in cn_hdr[1:] if c.split(" ")[0] in ("ABL1", "BCR")]
    cn_sub = pd.read_csv(CACHE_DIR / "OmicsAbsoluteCNGene.csv", usecols=[cn_id] + cn_cols)
    cn_sub = cn_sub.rename(columns={cn_id: "ModelID", **{c: f"cn_{c.split(' ')[0]}" for c in cn_cols}})

    # Load Somatic mutations for ABL1 and major myeloid/solid drivers on focal models
    mut_cols = ["ModelID", "HugoSymbol", "ProteinChange", "VariantInfo", "LikelyLoF", "Hotspot"]
    mut_hdr = pd.read_csv(CACHE_DIR / "OmicsSomaticMutations.csv", nrows=0).columns.tolist()
    avail_mut_cols = [c for c in mut_cols if c in mut_hdr]
    mut_df = pd.read_csv(CACHE_DIR / "OmicsSomaticMutations.csv", usecols=avail_mut_cols, low_memory=False)
    driver_genes = {"ABL1", "BCR", "TP53", "KRAS", "NRAS", "BRAF", "PIK3CA", "PTEN", "VHL", "PDGFRA", "KIT", "ASXL1", "RUNX1", "EVI1", "MECOM", "CDKN2A", "NOTCH1", "RB1"}
    mut_sub = mut_df[mut_df["HugoSymbol"].isin(driver_genes)].copy()
    mut_by_model: dict[str, str] = {}
    for mid, grp in mut_sub.groupby("ModelID"):
        entries = []
        for _, r in grp.iterrows():
            pc = str(r.get("ProteinChange", "") or "").strip()
            g = str(r["HugoSymbol"])
            if pc and pc.lower() != "nan":
                entries.append(f"{g} {pc}")
            else:
                entries.append(g)
        mut_by_model[str(mid)] = "; ".join(sorted(set(entries))[:6])

    # Load Open Targets 26.12 DepMap snapshot (fail-fast if absent/empty; record SHA-256)
    ot_path = ensure_opentargets_snapshot()
    ot_bytes = ot_path.read_bytes()
    ot_sha256 = hashlib.sha256(ot_bytes).hexdigest()
    ot_data = json.loads(ot_bytes.decode("utf-8"))
    ot_ess_obj = ot_data["data"]["target"]["depMapEssentiality"]
    ot_rows = ot_ess_obj["rows"] if isinstance(ot_ess_obj, dict) else ot_ess_obj
    ot_models: dict[str, dict[str, Any]] = {}
    for block in ot_rows:
        tname = block.get("tissueName")
        for sc in block.get("screens") or []:
            mid = sc.get("depmapId")
            val = sc.get("geneEffect")
            if mid and val is not None:
                ot_models[str(mid)] = {
                    "ot_cell_line": sc.get("cellLineName"),
                    "ot_tissue": tname,
                    "ot_chronos": float(val),
                    "ot_expr": sc.get("expression"),
                }
    assert len(ot_models) > 0, f"Open Targets snapshot {ot_path} yielded 0 DepMap models!"

    # Load PRISM 24Q2
    prism_mat = pd.read_csv(CACHE_DIR / "Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv", index_col=0)
    asc_id = "BRD:BRD-K00003456-001-01-9"
    ima1m_id = "BRD:BRD-K92723993-001-17-4"

    # Merge master table on Broad DepMap 24Q4 CRISPR models
    master = eff_sub.merge(
        model_df[["ModelID", "CellLineName", "PatientID", "OncotreeLineage", "OncotreePrimaryDisease", "OncotreeSubtype"]],
        on="ModelID",
        how="left",
    ).merge(exp_sub, on="ModelID", how="left").merge(cn_sub, on="ModelID", how="left")

    master["PatientID_resolved"] = master["PatientID"].fillna(master["ModelID"])
    master["driver_fusion"] = master["ModelID"].map(lambda m: fusion_summary_by_model.get(m, {}).get("driver_fusion", "None"))
    master["fusion_isoform"] = master["ModelID"].map(lambda m: fusion_summary_by_model.get(m, {}).get("fusion_isoform", "None"))
    master["breakpoints"] = master["ModelID"].map(lambda m: fusion_summary_by_model.get(m, {}).get("breakpoints", ""))
    master["screen_library"] = master["ModelID"].map(lambda m: lib_by_model.get(m, "Unknown"))
    master["ot_26_12_chronos"] = master["ModelID"].map(lambda m: ot_models.get(m, {}).get("ot_chronos"))
    master["prism_asciminib_log2fc"] = master["ModelID"].map(lambda m: float(prism_mat.loc[asc_id, m]) if m in prism_mat.columns and pd.notna(prism_mat.loc[asc_id, m]) else np.nan)
    master["prism_imatinib_1m_log2fc"] = master["ModelID"].map(lambda m: float(prism_mat.loc[ima1m_id, m]) if m in prism_mat.columns and pd.notna(prism_mat.loc[ima1m_id, m]) else np.nan)
    master["key_mutations"] = master["ModelID"].map(lambda m: mut_by_model.get(m, ""))

    # Strict PatientID deduplication (retain canonical / lowest-ModelID or primary non-derivative donor;
    # specifically for PT-y8u0p3 retain K-562 ACH-000551 over derivative P2UR/K-562 ACH-002061, deterministic by ModelID sort)
    master_sorted = master.sort_values("ModelID").copy()
    dedup = master_sorted.drop_duplicates(subset=["PatientID_resolved"], keep="first").copy()
    dup_patients = master_sorted[master_sorted.duplicated(subset=["PatientID_resolved"], keep=False)]

    # Build focal models summary table: all ABL1-fusion models (in 24Q4 OR PRISM OR OT< -0.5) + all < -0.5 hits in 24Q4 or OT 26.12
    focal_ids = set(master[master["ABL1"] < -0.5]["ModelID"])
    focal_ids |= set(master[master["driver_fusion"].isin(["BCR--ABL1", "NUP214--ABL1", "ETV6--ABL1"])]["ModelID"])
    # Include unscreened-in-24Q4 canonical BCR-ABL1 / NUP214-ABL1 / ETV6-ABL1 models in PRISM or OT<-0.5
    ot_ess_ids = {mid for mid, d in ot_models.items() if d["ot_chronos"] < -0.5}
    focal_ids |= ot_ess_ids
    focal_ids |= set(abl_fus[abl_fus["FusionName"].isin(["BCR--ABL1", "NUP214--ABL1", "ETV6--ABL1"])]["ModelID"])

    m_lookup = model_df.set_index("ModelID").to_dict("index")
    eff_lookup = master.set_index("ModelID").to_dict("index")
    exp_lookup = exp_sub.set_index("ModelID").to_dict("index")
    cn_lookup = cn_sub.set_index("ModelID").to_dict("index")

    model_rows: list[dict[str, Any]] = []
    for mid in sorted(focal_ids):
        er = eff_lookup.get(mid)
        mr = m_lookup.get(mid, {})
        exr = exp_lookup.get(mid, {})
        cnr = cn_lookup.get(mid, {})
        otr = ot_models.get(mid, {})
        finfo = fusion_summary_by_model.get(mid, {})
        pid = mr.get("PatientID") if pd.notna(mr.get("PatientID")) else None
        pid_source = "Broad_PatientID" if pid else "ModelID_Fallback"
        is_dup_donor = mid == "ACH-002061"  # P2UR/K-562 shares PT-y8u0p3 with K-562 ACH-000551
        asc_v = float(prism_mat.loc[asc_id, mid]) if mid in prism_mat.columns and pd.notna(prism_mat.loc[asc_id, mid]) else None
        ima_v = float(prism_mat.loc[ima1m_id, mid]) if mid in prism_mat.columns and pd.notna(prism_mat.loc[ima1m_id, mid]) else None

        abl_c = float(er["ABL1"]) if er and pd.notna(er.get("ABL1")) else None
        bcr_c = float(er["BCR"]) if er and pd.notna(er.get("BCR")) else None
        ot_c = otr.get("ot_chronos")
        dfus = finfo.get("driver_fusion", "None")
        if dfus == "BCR--ABL1" and abl_c is not None and abl_c < -0.5:
            cat = "BCR-ABL1_Dependent_Duplicate_Donor" if is_dup_donor else "BCR-ABL1_Dependent"
        elif dfus == "BCR--ABL1" and abl_c is not None and abl_c >= -0.5:
            cat = "BCR-ABL1_Bypass_Control"
        elif dfus == "BCR--ABL1" and abl_c is None:
            cat = "BCR-ABL1_OT26.12_or_PRISM_Only"
        elif dfus in ("NUP214--ABL1", "ETV6--ABL1"):
            cat = f"{dfus.replace('--', '-')}_Fusion"
        elif abl_c is not None and abl_c < -0.5:
            cat = "NonFusion_24Q4_Outlier"
        else:
            cat = "NonFusion_OT26.12_Only_Outlier"

        model_rows.append({
            "model_id": mid,
            "cell_line": mr.get("CellLineName") or otr.get("ot_cell_line") or mid,
            "patient_id": pid or mid,
            "donor_id_source": pid_source,
            "is_duplicate_donor": is_dup_donor,
            "lineage": mr.get("OncotreeLineage") or otr.get("ot_tissue") or "Unknown",
            "subtype": mr.get("OncotreeSubtype") or "Unknown",
            "category": cat,
            "driver_fusion": dfus,
            "fusion_isoform": finfo.get("fusion_isoform", "None"),
            "breakpoints": finfo.get("breakpoints", ""),
            "screen_library": lib_by_model.get(mid, "Post-24Q4/Unscreened"),
            "depmap_24q4_abl1_chronos": clean_zero(abl_c, 4),
            "depmap_24q4_bcr_chronos": clean_zero(bcr_c, 4),
            "opentargets_26_12_abl1_chronos": clean_zero(ot_c, 4),
            "abl1_expr_log2_tpm1": clean_zero(exr.get("expr_ABL1") if exr.get("expr_ABL1") is not None else otr.get("ot_expr"), 4),
            "abl1_abs_cn": clean_zero(cnr.get("cn_ABL1"), 3),
            "prism_asciminib_log2fc": clean_zero(asc_v, 4),
            "prism_imatinib_1m_log2fc": clean_zero(ima_v, 4),
            "key_somatic_mutations": mut_by_model.get(mid, ""),
        })

    models_df = pd.DataFrame(model_rows).sort_values(
        by=["depmap_24q4_abl1_chronos", "opentargets_26_12_abl1_chronos"],
        na_position="last",
    )
    models_df.to_csv(BASE_DIR / "depmap_abl1_models_summary.csv", index=False)

    # 3. PatientID-deduplicated lineage / fusion summary (Broad DepMap 24Q4)
    dedup["cohort_group"] = np.where(
        dedup["driver_fusion"] == "BCR--ABL1",
        "BCR-ABL1+ CML (All Screened)",
        np.where(
            dedup["driver_fusion"] == "NUP214--ABL1",
            "NUP214-ABL1+ T-ALL",
            dedup["OncotreeLineage"].fillna("Other"),
        ),
    )
    lin_rows: list[dict[str, Any]] = []
    # Also compute explicit BCR-ABL1+ excluding HAP1 bypass control vs all non-fusion
    non_fus_vals = dedup[dedup["driver_fusion"] == "None"]["ABL1"].dropna().values
    for grp_name, sub in dedup.groupby("cohort_group"):
        vals = sub["ABL1"].dropna().values
        if len(vals) < 1:
            continue
        bcr_vals = sub["BCR"].dropna().values
        if grp_name == "BCR-ABL1+ CML (All Screened)":
            bg = non_fus_vals
        else:
            bg = dedup[dedup["cohort_group"] != grp_name]["ABL1"].dropna().values
        if len(vals) >= 3 and len(bg) >= 3:
            _, pval = stats.mannwhitneyu(vals, bg, alternative="two-sided")
        else:
            pval = np.nan
        lin_rows.append({
            "lineage_or_group": grp_name,
            "n_unique_patients": int(len(vals)),
            "n_essential_lt_neg05": int(np.sum(vals < -0.5)),
            "pct_essential": clean_zero(100.0 * np.mean(vals < -0.5), 2),
            "median_abl1_chronos": clean_zero(np.median(vals), 4),
            "iqr_abl1_chronos": clean_zero(np.percentile(vals, 75) - np.percentile(vals, 25), 4),
            "min_abl1_chronos": clean_zero(np.min(vals), 4),
            "median_bcr_chronos": clean_zero(np.median(bcr_vals), 4) if len(bcr_vals) else None,
            "mwu_p_vs_rest": pval,
        })
    lin_df = pd.DataFrame(lin_rows)
    valid_p = lin_df["mwu_p_vs_rest"].notna()
    lin_df["bh_fdr_q"] = np.nan
    if valid_p.sum() > 0:
        _, qvals, _, _ = multipletests(lin_df.loc[valid_p, "mwu_p_vs_rest"].values, method="fdr_bh")
        lin_df.loc[valid_p, "bh_fdr_q"] = qvals
    lin_df = lin_df.sort_values("median_abl1_chronos")
    lin_df.to_csv(BASE_DIR / "depmap_abl1_lineage_summary.csv", index=False)

    # 4. Co-dependencies & E3 ligase audit (PatientID-deduplicated pan-cancer + BCR-ABL1 CML)
    cml_dedup = dedup[(dedup["driver_fusion"] == "BCR--ABL1") & (dedup["ModelID"] != "ACH-002475")].copy()  # 8 dependent unique-donor CML lines (excluding HAP1 bypass control)
    cml_all_dedup = dedup[dedup["driver_fusion"] == "BCR--ABL1"].copy()  # 9 unique-donor BCR-ABL1 lines incl HAP1
    non_cml_myeloid = dedup[(dedup["OncotreeLineage"] == "Myeloid") & (dedup["driver_fusion"] != "BCR--ABL1")].copy()

    role_map = {
        "ABL1": "Fusion Kinase Target",
        "BCR": "5' Fusion Partner",
        "ABL2": "Paralog Kinase (ARG)",
        "STAT5A": "Canonical Downstream TF",
        "STAT5B": "Canonical Downstream TF",
        "CRKL": "Direct BCR-ABL1 Substrate/Adapter",
        "GAB2": "PI3K/SHP2 Scaffolding Adapter",
        "GRB2": "Y177 BCR Docking Adapter",
        "SOS1": "RAS-GEF Effector",
        "PTPN11": "SHP2 Phosphatase Effector",
        "MYC": "Downstream Oncogene TF",
        "BCL2L1": "Anti-Apoptotic (BCL-XL)",
        "MCL1": "Anti-Apoptotic (MCL-1)",
        "BCL2": "Anti-Apoptotic (BCL-2)",
        "CCND2": "STAT5 Cell-Cycle Target",
        "PIM1": "STAT5 Survival Kinase",
        "GATA1": "Erythroid/Megakaryocytic TF",
        "KLF1": "Erythroid TF",
        "LYN": "SRC-Family Kinase",
        "HCK": "SRC-Family Kinase",
        "SRC": "SRC-Family Kinase",
        "FYN": "SRC-Family Kinase",
        "KIT": "Off-Target RTK (Imatinib/Dasatinib)",
        "PDGFRA": "Off-Target RTK",
        "PDGFRB": "Off-Target RTK",
        "NUP214": "T-ALL ABL1 Fusion Partner",
        "CRBN": "E3 Ligase (Cereblon)",
        "VHL": "E3 Ligase (VHL; 2D-normoxia HIF1A caveat)",
        "XIAP": "E3 Ligase (IAP / SNIPER)",
        "MDM2": "E3 Ligase (p53-dependent)",
        "DCAF15": "E3 Ligase (Aryl-sulfonamide)",
    }

    codep_rows: list[dict[str, Any]] = []
    for g in CURATED_GENES:
        if g not in dedup.columns:
            continue
        if g == "ABL1":
            pair_n = int(dedup["ABL1"].notna().sum())
            r_pan, p_pan, rho_pan, prho_pan = 1.0, 0.0, 1.0, 0.0
        else:
            pair = dedup[["ABL1", g]].dropna()
            pair_n = int(len(pair))
            r_pan, p_pan = stats.pearsonr(pair["ABL1"].to_numpy(), pair[g].to_numpy())
            rho_pan, prho_pan = stats.spearmanr(pair["ABL1"].to_numpy(), pair[g].to_numpy())
        cml_vals = cml_dedup[g].dropna().values
        cml_all_vals = cml_all_dedup[g].dropna().values
        mye_vals = non_cml_myeloid[g].dropna().values
        pan_vals = dedup[g].dropna().values
        expr_col = f"expr_{g}"
        cml_expr = cml_dedup[expr_col].dropna().values if expr_col in cml_dedup.columns else np.array([])
        pan_expr = dedup[expr_col].dropna().values if expr_col in dedup.columns else np.array([])
        if len(cml_vals) >= 3 and len(mye_vals) >= 3:
            _, p_cml_vs_mye = stats.mannwhitneyu(cml_vals, mye_vals, alternative="two-sided")
        else:
            p_cml_vs_mye = np.nan
        codep_rows.append({
            "gene": g,
            "functional_role": role_map.get(g, "Pathway"),
            "pan_n": pair_n,
            "pan_pearson_r": clean_zero(r_pan, 4),
            "pan_pearson_p": p_pan,
            "pan_spearman_rho": clean_zero(rho_pan, 4),
            "pan_spearman_p": prho_pan,
            "cml_dep_n": int(len(cml_vals)),
            "cml_dep_median_chronos": clean_zero(np.median(cml_vals), 4) if len(cml_vals) else None,
            "cml_all_incl_hap1_median": clean_zero(np.median(cml_all_vals), 4) if len(cml_all_vals) else None,
            "non_cml_myeloid_n": int(len(mye_vals)),
            "non_cml_myeloid_median_chronos": clean_zero(np.median(mye_vals), 4) if len(mye_vals) else None,
            "pan_median_chronos": clean_zero(np.median(pan_vals), 4),
            "cml_vs_non_cml_myeloid_p": p_cml_vs_mye,
            "cml_median_expr_log2_tpm1": clean_zero(np.median(cml_expr), 4) if len(cml_expr) else None,
            "pan_median_expr_log2_tpm1": clean_zero(np.median(pan_expr), 4) if len(pan_expr) else None,
        })

    codep_df = pd.DataFrame(codep_rows)
    # BH-FDR across non-self correlations and CML vs non-CML myeloid tests
    non_self = codep_df["gene"] != "ABL1"
    codep_df["pan_pearson_bh_q"] = np.nan
    _, q_r, _, _ = multipletests(codep_df.loc[non_self, "pan_pearson_p"].values, method="fdr_bh")
    codep_df.loc[non_self, "pan_pearson_bh_q"] = q_r
    valid_mwu = codep_df["cml_vs_non_cml_myeloid_p"].notna()
    codep_df["cml_vs_myeloid_bh_q"] = np.nan
    _, q_m, _, _ = multipletests(codep_df.loc[valid_mwu, "cml_vs_non_cml_myeloid_p"].values, method="fdr_bh")
    codep_df.loc[valid_mwu, "cml_vs_myeloid_bh_q"] = q_m
    codep_df = codep_df.sort_values("pan_pearson_r", ascending=False)
    codep_df.to_csv(BASE_DIR / "depmap_abl1_codependencies.csv", index=False)

    # 5. Broad PRISM 24Q2 Chemical Selectivity Audit (PatientID-deduplicated!)
    pid_map = model_df.set_index("ModelID")["PatientID"].to_dict()
    lin_map = model_df.set_index("ModelID")["OncotreeLineage"].to_dict()
    heme_lineages = {"Myeloid", "Lymphoid", "B lymphoblast"}
    bcr_cml_mids = set(
        model_df[
            (model_df["ModelID"].isin(abl_fus[abl_fus["FusionName"] == "BCR--ABL1"]["ModelID"]))
            & (model_df["OncotreeSubtype"].astype(str).str.contains("Chronic Myeloid Leukemia", na=False))
        ]["ModelID"]
    )
    all_abl_driver_mids = set(abl_fus[abl_fus["FusionName"].isin(["BCR--ABL1", "NUP214--ABL1", "ETV6--ABL1"])]["ModelID"])

    prism_rows: list[dict[str, Any]] = []
    for label, cid, screen, drug_class in PRISM_ABL_PANEL:
        if cid not in prism_mat.index:
            continue
        raw_s = prism_mat.loc[cid].dropna()
        # Strict PatientID deduplication across PRISM columns
        tmp = pd.DataFrame({"ModelID": raw_s.index, "viab": raw_s.values})
        tmp["PatientID"] = tmp["ModelID"].map(lambda m: pid_map.get(m) if pd.notna(pid_map.get(m)) else m)
        tmp["Lineage"] = tmp["ModelID"].map(lambda m: lin_map.get(m) if pd.notna(lin_map.get(m)) else None)
        tmp = tmp.sort_values("ModelID").drop_duplicates(subset=["PatientID"], keep="first")

        cml_s = tmp[tmp["ModelID"].isin(bcr_cml_mids)]["viab"].values
        non_fus_df = tmp[~tmp["ModelID"].isin(all_abl_driver_mids)]
        non_fus_s = non_fus_df["viab"].values
        non_fus_solid_s = non_fus_df[non_fus_df["Lineage"].notna() & (~non_fus_df["Lineage"].isin(heme_lineages))]["viab"].values
        sup_v = float(raw_s["ACH-000059"]) if "ACH-000059" in raw_s.index else None
        allsil_v = float(raw_s["ACH-000105"]) if "ACH-000105" in raw_s.index else None
        mg63_v = float(raw_s["ACH-000359"]) if "ACH-000359" in raw_s.index else None
        scc3_v = float(raw_s["ACH-001642"]) if "ACH-001642" in raw_s.index else None

        if len(cml_s) >= 3 and len(non_fus_s) >= 3:
            _, p_sel = stats.mannwhitneyu(cml_s, non_fus_s, alternative="less")
            med_diff = float(np.median(cml_s) - np.median(non_fus_s))
            iqr_bg = float(np.percentile(non_fus_s, 75) - np.percentile(non_fus_s, 25))
            robust_z = (float(np.median(cml_s)) - float(np.median(non_fus_s))) / (iqr_bg / 1.349) if iqr_bg > 0 else np.nan
        else:
            p_sel = np.nan
            med_diff = np.nan
            robust_z = np.nan

        prism_rows.append({
            "drug_name": label,
            "prism_id": cid,
            "screen": screen,
            "drug_class": drug_class,
            "n_unique_patients_total": int(len(tmp)),
            "n_cml_bcr_abl1": int(len(cml_s)),
            "cml_median_log2fc": clean_zero(np.median(cml_s), 4) if len(cml_s) else None,
            "cml_min_log2fc": clean_zero(np.min(cml_s), 4) if len(cml_s) else None,
            "non_fusion_n": int(len(non_fus_s)),
            "non_fusion_median_log2fc": clean_zero(np.median(non_fus_s), 4),
            "non_fusion_iqr_log2fc": clean_zero(np.percentile(non_fus_s, 75) - np.percentile(non_fus_s, 25), 4),
            "non_fusion_pct_lt_neg1": clean_zero(100.0 * np.mean(non_fus_s < -1.0), 2),
            "non_fusion_pct_lt_neg2": clean_zero(100.0 * np.mean(non_fus_s < -2.0), 2),
            "non_fusion_solid_n": int(len(non_fus_solid_s)),
            "non_fusion_solid_pct_lt_neg1": clean_zero(100.0 * np.mean(non_fus_solid_s < -1.0), 2) if len(non_fus_solid_s) else None,
            "cml_minus_non_fusion_delta": clean_zero(med_diff, 4),
            "cml_robust_z": clean_zero(robust_z, 3),
            "mwu_p_cml_vs_non_fusion": p_sel,
            "sup_b15_p190_log2fc": clean_zero(sup_v, 4),
            "all_sil_nup214_log2fc": clean_zero(allsil_v, 4),
            "mg63_nonfusion_log2fc": clean_zero(mg63_v, 4),
            "scc3_nonfusion_log2fc": clean_zero(scc3_v, 4),
        })

    prism_df = pd.DataFrame(prism_rows)
    vp = prism_df["mwu_p_cml_vs_non_fusion"].notna()
    prism_df["bh_fdr_q"] = np.nan
    if vp.sum() > 0:
        _, q_pr, _, _ = multipletests(prism_df.loc[vp, "mwu_p_cml_vs_non_fusion"].values, method="fdr_bh")
        prism_df.loc[vp, "bh_fdr_q"] = q_pr
    prism_df.to_csv(BASE_DIR / "depmap_abl1_prism_drug_audit.csv", index=False)

    # Save metadata JSON for quick verification
    meta = {
        "tx_abl1_1a": tx_1a,
        "tx_abl1_1b": tx_1b,
        "tx_bcr": tx_bcr,
        "abl1_sgrna_total": int(len(abl_all)),
        "abl1_sgrna_retained_a2": int(abl_all["retained_p210_e14a2"].sum()),
        "abl1_avana_ky_retained": f"{int(abl_ak['retained_p210_e14a2'].sum())}/{len(abl_ak)}",
        "fisher_p_abl1_avana_ky_9v0_ntrk1": p_abl_vs_null_rtk,
        "fisher_p_abl1_all13_13v0_ntrk1": p_abl_all13_vs_null_rtk,
        "bcr_avana_ky_retained_p210": f"{int(bcr_ak['retained_p210_e14a2'].sum())}/{len(bcr_ak)}",
        "bcr_avana_ky_retained_p190": f"{int(bcr_ak['retained_p190_e1a2'].sum())}/{len(bcr_ak)}",
        "bcr_paired_discordant_p210_only": bcr_p210_only,
        "mcnemar_exact_p_bcr_p210_vs_p190": p_bcr_p210_vs_p190_mcnemar,
        "depmap_24q4_models": int(len(master)),
        "depmap_24q4_unique_patients": int(len(dedup)),
        "depmap_24q4_duplicate_patient_rows": int(len(dup_patients)),
        "depmap_24q4_essential_lt_neg05_raw": int((master["ABL1"] < -0.5).sum()),
        "depmap_24q4_essential_lt_neg05_dedup": int((dedup["ABL1"] < -0.5).sum()),
        "opentargets_snapshot_sha256": ot_sha256,
        "opentargets_26_12_models": len(ot_models),
        "opentargets_26_12_essential_lt_neg05": len(ot_ess_ids),
    }
    (CACHE_DIR / "depmap_abl1_meta.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(meta, indent=2))
    print("\n--- Top Models ---")
    print(models_df[["model_id", "cell_line", "category", "driver_fusion", "fusion_isoform", "depmap_24q4_abl1_chronos", "depmap_24q4_bcr_chronos", "opentargets_26_12_abl1_chronos", "prism_asciminib_log2fc", "prism_imatinib_1m_log2fc"]].to_string(index=False))
    print("\n--- Top Co-Dependencies ---")
    print(codep_df[["gene", "functional_role", "pan_pearson_r", "pan_pearson_bh_q", "cml_dep_median_chronos", "non_cml_myeloid_median_chronos", "cml_vs_myeloid_bh_q", "cml_median_expr_log2_tpm1"]].head(18).to_string(index=False))
    print("\n--- PRISM 24Q2 Selectivity ---")
    print(prism_df[["drug_name", "screen", "n_unique_patients_total", "n_cml_bcr_abl1", "cml_median_log2fc", "non_fusion_median_log2fc", "non_fusion_pct_lt_neg1", "cml_robust_z", "bh_fdr_q", "all_sil_nup214_log2fc", "sup_b15_p190_log2fc", "mg63_nonfusion_log2fc"]].to_string(index=False))


if __name__ == "__main__":
    main()
