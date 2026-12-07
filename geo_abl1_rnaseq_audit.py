#!/usr/bin/env python3
"""Pillar 2: Seven-Cohort Human NCBI GEO Bulk RNA-Seq Atlas & Verbatim CellGemma Calibration for ABL1 (BCR-ABL1).

Uniformly reanalyzes 7 independent primary human bulk RNA-seq studies (11 primary contrasts plus
model-weighting and within-batch paired sensitivity audits) spanning orthosteric TKIs (imatinib,
nilotinib, ponatinib), acquired TKI resistance (dasatinib, imatinib), breakpoint-selective
BCR-ABL1 transcript depletion (CRISPR-Cas13b on WT and T315I K-562), and primary human CML
CD34+ stem/progenitor populations:
  1. GSE321679 (PMID: 42886793, 2026; deposited log2-CPM/voom): K-562 WT & T315I treated with
     imatinib vs DMSO (n=3 vs 3 each; T315I provides an internal gatekeeper-resistance negative
     control) AND breakpoint-selective CRISPR-Cas13b BCR-ABL1 silencing (T vs NT, n=3 vs 3 each,
     bypassing T315I). Includes within-batch paired replicate sensitivity audit across batches 1-3.
  2. GSE275701 (PMID: 40447744, 2024; deposited million-sum normalized TPM across 62,232 genes):
     K-562 imatinib (n=3) vs time-matched 12 h control (n=3).
  3. GSE279594 (PMID: 41764406, 2026; paired human Salmon NumReads across primary BAL08, TOM-1,
     SUP-B15, and BV-173 rep1/2): Ponatinib vs paired DMSO. Primary analysis collapses the two
     BV-173 pairs to equal biological-model weighting (n=4 independent biological models, df=3);
     pair-level (n=5 pairs, df=4) sensitivity is exported alongside it.
  4. GSE218183 (PMID: 38246924, 2024; paired primary human CML CD34+ LSCs, n=3 donors; raw
     integer Entrez counts): Time-matched nilotinib vs NDC at 24h AND 72h; full-library CPM
     denominator summed across 100% of raw features BEFORE Entrez->HGNC mapping.
  5. GSE198576 (PMID: 36358672, 2022; paired primary human CML CD34+ LSCs, n=3 donors; raw
     featureCounts across 58,884 GENCODE v31 genes): Imatinib monotherapy (IM0) vs untreated (UT);
     full-library CPM denominator across 100% of raw reads BEFORE ENSG->HGNC mapping.
  6. GSE239677 (PMID: 37567965, 2023; raw featureCounts): Longitudinal ~11-month escalating
     dasatinib selection series (10-200 nM, 5 dose intermediates) vs naive/DMSO K-562 (n=2).
  7. GSE174800 (PMID: 34120146, 2021; fractional deposited counts): Imatinib-resistant K-562
     maintained on 1 uM imatinib (Res(IM), n=3) vs untreated sensitive K-562 (Sen, n=3).

Separates genome-wide BH-FDR (FDR_q_global) from curated 40-gene pathway BH-FDR (FDR_q_panel).
Empirically calibrates ALL 5 verbatim archived CellGemma runs in cellgemma_abl1_predictions.json.

100% portable: uses Path(__file__).resolve().parent and .cache/geo/.
"""

from __future__ import annotations

import gzip
import io
import json
import math
import re
import ssl
import tarfile
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "geo"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

try:
    import certifi
    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except Exception:
    SSL_CTX = ssl.create_default_context()

GEO_FILES = {
    "Homo_sapiens.gene_info.gz": "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz",
    "gencode.v46.metadata.HGNC.gz": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.metadata.HGNC.gz",
    "GSE321679_Normalised_counts_all_samples.xlsx": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE321nnn/GSE321679/suppl/GSE321679_Normalised_counts_all_samples.xlsx",
    "GSE275701_K562_RNA-Seq.xlsx": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE275nnn/GSE275701/suppl/GSE275701_K562_RNA-Seq.xlsx",
    "GSE218183_RAW.tar": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE218nnn/GSE218183/suppl/GSE218183_RAW.tar",
    "GSE198576_counts.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE198nnn/GSE198576/suppl/GSE198576_counts.txt.gz",
    "GSE239677_rawcounts_featurecounts.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE239nnn/GSE239677/suppl/GSE239677_rawcounts_featurecounts.txt.gz",
    "GSE174800_K562_LLL12_Rx_Bulk_Gene_counts.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE174nnn/GSE174800/suppl/GSE174800_K562_LLL12_Rx_Bulk_Gene_counts.txt.gz",
    "GSM8576622_R011_quant.sf.gz": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8576nnn/GSM8576622/suppl/GSM8576622_R011_quant.sf.gz",
    "GSM8576623_R012_quant.sf.gz": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8576nnn/GSM8576623/suppl/GSM8576623_R012_quant.sf.gz",
    "GSM8576624_R007_quant.sf.gz": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8576nnn/GSM8576624/suppl/GSM8576624_R007_quant.sf.gz",
    "GSM8576625_R008_quant.sf.gz": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8576nnn/GSM8576625/suppl/GSM8576625_R008_quant.sf.gz",
    "GSM8576626_R009_quant.sf.gz": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8576nnn/GSM8576626/suppl/GSM8576626_R009_quant.sf.gz",
    "GSM8576627_R010_quant.sf.gz": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8576nnn/GSM8576627/suppl/GSM8576627_R010_quant.sf.gz",
    "GSM8576628_R019_quant.sf.gz": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8576nnn/GSM8576628/suppl/GSM8576628_R019_quant.sf.gz",
    "GSM8576629_R020_quant.sf.gz": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8576nnn/GSM8576629/suppl/GSM8576629_R020_quant.sf.gz",
    "GSM8576645_R031_quant.sf.gz": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8576nnn/GSM8576645/suppl/GSM8576645_R031_quant.sf.gz",
    "GSM8576646_R032_quant.sf.gz": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8576nnn/GSM8576646/suppl/GSM8576646_R032_quant.sf.gz",
}

CURATED_PANEL = [
    "ABL1", "BCR", "STAT5A", "STAT5B", "CRKL", "GAB2", "GRB2", "SOS1", "PTPN11",
    "MYC", "CISH", "SOCS2", "PIM1", "CCND2", "BCL2L1", "MCL1", "BCL2",
    "GATA1", "KLF1", "HBA1", "HBB", "GYPA", "EPOR",
    "DUSP6", "SPRY2", "SPRY4", "ETV4", "ETV5", "CDKN1A", "CDKN1B", "BBC3", "MDM2",
    "LYN", "HCK", "SRC", "ABCB1", "ABCG2", "CRBN", "VHL", "XIAP",
]

RIBO_RE = re.compile(r"^(RPS|RPL|MRPS|MRPL|EEF1|EEF2|EIF1|TMSB|FAU|UBA52)")
VALID_GENE_RE = re.compile(r"^[A-Za-z][A-Za-z0-9\-]*$")


def clean_zero(val: float | int | None, ndigits: int = 4) -> float | None:
    if val is None or (isinstance(val, float) and (math.isnan(val) or math.isinf(val))):
        return None
    r = round(float(val), ndigits)
    return 0.0 if r == 0.0 else r


def ensure_geo_file(fname: str) -> Path:
    dest = CACHE_DIR / fname
    if dest.exists() and dest.stat().st_size > 1000:
        return dest
    req = urllib.request.Request(GEO_FILES[fname], headers={"User-Agent": "ABL1-Translational-Pharmacology/1.0"})
    with urllib.request.urlopen(req, context=SSL_CTX, timeout=120) as resp:
        dest.write_bytes(resp.read())
    return dest


def load_id_maps() -> tuple[dict[str, str], dict[str, str], dict[str, str]]:
    """Build authoritative Entrez->HGNC, ENSG->HGNC, and ENST->HGNC maps.

    Prioritizes protein-coding entries in NCBI Homo_sapiens.gene_info.gz so antisense ncRNAs
    sharing an Ensembl cross-reference (e.g., ADAMTSL4-AS1 vs protein-coding MCL1 on
    ENSG00000143384) never overwrite canonical protein-coding symbols.
    """
    entrez_to_sym: dict[str, str] = {}
    ensg_to_sym: dict[str, str] = {}
    ensg_is_pc: dict[str, bool] = {}

    # First seed from GENCODE ENSG->gene_name inside GSE275701 (62,232 human GENCODE genes)
    p275 = ensure_geo_file("GSE275701_K562_RNA-Seq.xlsx")
    df275_ids = pd.read_excel(p275, usecols=["gene_id", "gene_name"])
    for gid_e, gname in zip(df275_ids["gene_id"], df275_ids["gene_name"]):
        if pd.notna(gid_e) and pd.notna(gname) and str(gname).strip():
            ensg_to_sym[str(gid_e).split(".")[0]] = str(gname).strip()
            ensg_is_pc[str(gid_e).split(".")[0]] = True

    gi_path = ensure_geo_file("Homo_sapiens.gene_info.gz")
    with gzip.open(gi_path, "rt", encoding="utf-8", errors="replace") as f:
        _ = f.readline()
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10 or parts[0] != "9606":
                continue
            gid = parts[1]
            sym = parts[2].strip()
            is_pc = parts[9].strip() == "protein-coding"
            if sym and sym != "-":
                entrez_to_sym[gid] = sym
                for xr in parts[5].split("|"):
                    if xr.startswith("Ensembl:"):
                        ekey = xr.split(":", 1)[1].split(".")[0]
                        if ekey not in ensg_to_sym or (is_pc and not ensg_is_pc.get(ekey, False)):
                            ensg_to_sym[ekey] = sym
                            ensg_is_pc[ekey] = is_pc

    enst_to_sym: dict[str, str] = {}
    gc_path = ensure_geo_file("gencode.v46.metadata.HGNC.gz")
    with gzip.open(gc_path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2 and parts[0].startswith("ENST") and parts[1].strip():
                enst_to_sym[parts[0].split(".")[0]] = parts[1].strip()
    return entrez_to_sym, ensg_to_sym, enst_to_sym


def run_de(
    expr_df: pd.DataFrame,
    case_cols: list[str],
    ctrl_cols: list[str],
    mode: str,
    min_mean_linear: float = 1.0,
    paired: bool = False,
    full_lib_sizes: pd.Series | None = None,
    pair_model_groups: list[str] | None = None,
) -> tuple[pd.DataFrame, int]:
    """Uniform differential expression engine.

    mode:
      - 'raw_counts': divide by full_lib_sizes (100% of raw deposited reads BEFORE mapping/filtering!) * 1e6 -> log2(CPM+1), filter mean CPM >= min_mean_linear
      - 'tpm': already linear TPM -> log2(TPM+1), filter mean TPM >= min_mean_linear
      - 'log2_already': already log2-CPM/voom -> no double-log; filter mean linear (2^x) >= min_mean_linear
    pair_model_groups:
      - When provided with paired=True, averages log2 expression values (and paired differences)
        within each biological model label so replicated cell lines receive equal biological-model
        weight rather than pseudoreplicated pair weight.
    """
    all_cols = case_cols + ctrl_cols
    mat = expr_df[all_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    mat["__gene__"] = expr_df.index.astype(str).str.strip()
    mat = mat[(mat["__gene__"].str.len() > 0) & (mat["__gene__"].str.lower() != "nan")]

    if mode == "raw_counts":
        mat = mat.groupby("__gene__", sort=False)[all_cols].sum()
        lib_sizes = (
            full_lib_sizes[all_cols].astype(float).replace(0.0, np.nan)
            if full_lib_sizes is not None
            else mat.sum(axis=0).replace(0.0, np.nan)
        )
        norm = mat.div(lib_sizes, axis=1) * 1e6
        log2_mat = np.log2(norm.clip(lower=0.0) + 1.0)
        keep = (norm[case_cols].mean(axis=1) >= min_mean_linear) | (norm[ctrl_cols].mean(axis=1) >= min_mean_linear)
    elif mode == "tpm":
        mat = mat.groupby("__gene__", sort=False)[all_cols].sum()
        norm = mat.clip(lower=0.0)
        log2_mat = np.log2(norm + 1.0)
        keep = (norm[case_cols].mean(axis=1) >= min_mean_linear) | (norm[ctrl_cols].mean(axis=1) >= min_mean_linear)
    elif mode == "log2_already":
        mat = mat.groupby("__gene__", sort=False)[all_cols].mean()
        log2_mat = mat
        lin_est = np.power(2.0, log2_mat.clip(lower=-10.0, upper=30.0))
        keep = (lin_est[case_cols].mean(axis=1) >= min_mean_linear) | (lin_est[ctrl_cols].mean(axis=1) >= min_mean_linear)
    else:
        raise ValueError(f"Unknown mode: {mode}")

    total_genes_before_filter = int(len(log2_mat))
    log2_f = log2_mat.loc[keep]

    c_vals = log2_f[case_cols].to_numpy(dtype=float)
    r_vals = log2_f[ctrl_cols].to_numpy(dtype=float)

    if paired and pair_model_groups is not None:
        assert len(pair_model_groups) == len(case_cols) == len(ctrl_cols)
        uniq_models = list(dict.fromkeys(pair_model_groups))
        c_grp = np.column_stack([
            np.mean(c_vals[:, [i for i, m in enumerate(pair_model_groups) if m == mdl]], axis=1)
            for mdl in uniq_models
        ])
        r_grp = np.column_stack([
            np.mean(r_vals[:, [i for i, m in enumerate(pair_model_groups) if m == mdl]], axis=1)
            for mdl in uniq_models
        ])
        mean_c = np.mean(c_grp, axis=1)
        mean_r = np.mean(r_grp, axis=1)
        log2fc = mean_c - mean_r
        t_stat, p_val = stats.ttest_rel(c_grp, r_grp, axis=1)
    else:
        mean_c = np.mean(c_vals, axis=1)
        mean_r = np.mean(r_vals, axis=1)
        log2fc = mean_c - mean_r
        if paired and len(case_cols) == len(ctrl_cols):
            t_stat, p_val = stats.ttest_rel(c_vals, r_vals, axis=1)
        else:
            t_stat, p_val = stats.ttest_ind(c_vals, r_vals, axis=1, equal_var=False)

    p_clean = np.where(np.isfinite(p_val), np.clip(p_val, 1e-300, 1.0), 1.0)
    _, q_global, _, _ = multipletests(p_clean, method="fdr_bh")

    out = pd.DataFrame({
        "Gene": log2_f.index.astype(str),
        "Case_Mean_Log2": mean_c,
        "Ctrl_Mean_Log2": mean_r,
        "Log2FC": log2fc,
        "T_Stat": np.where(np.isfinite(t_stat), t_stat, 0.0),
        "P_Value": p_clean,
        "FDR_q_global": q_global,
    }).set_index("Gene")
    return out, total_genes_before_filter


def analyze_all_geo_cohorts() -> tuple[dict[str, pd.DataFrame], pd.DataFrame]:
    for fn in GEO_FILES:
        ensure_geo_file(fn)

    entrez_map, ensg_map, enst_map = load_id_maps()
    de_tables: dict[str, pd.DataFrame] = {}
    meta_rows: list[dict[str, Any]] = []

    def register(
        cohort_id: str, gse: str, pmid: str, model: str, contrast: str,
        expected_vs_bcrabl_inh: str, norm_method: str,
        n_case: int, n_ctrl: int, de_df: pd.DataFrame,
        n_raw_features: int, n_mapped_before_filter: int,
        paired_batch_fdr05: int | None = None,
    ) -> None:
        de_tables[cohort_id] = de_df
        n_tested = int(len(de_df))
        n_fdr05 = int((de_df["FDR_q_global"] < 0.05).sum())
        n_fdr05_fc1 = int(((de_df["FDR_q_global"] < 0.05) & (de_df["Log2FC"].abs() >= 1.0)).sum())
        n_p05_fc05 = int(((de_df["P_Value"] < 0.05) & (de_df["Log2FC"].abs() >= 0.5)).sum())
        meta_rows.append({
            "Cohort_ID": cohort_id,
            "GSE": gse,
            "PMID": pmid,
            "Human_Model": model,
            "Contrast": contrast,
            "Expected_Sign_vs_BCRABLi": expected_vs_bcrabl_inh,
            "Normalization": norm_method,
            "N_Case": n_case,
            "N_Ctrl": n_ctrl,
            "Raw_Deposited_Features": n_raw_features,
            "Mapped_Genes_Before_Filter": n_mapped_before_filter,
            "Genes_Tested": n_tested,
            "DEGs_GlobalFDR_lt_0.05": n_fdr05,
            "DEGs_WithinBatch_Paired_FDR05": paired_batch_fdr05,
            "DEGs_GlobalFDR_lt_0.05_AbsFC_ge_1": n_fdr05_fc1,
            "DEGs_NomP_lt_0.05_AbsFC_ge_0.5": n_p05_fc05,
            "SOCS2_Log2FC": clean_zero(de_df.loc["SOCS2", "Log2FC"], 4) if "SOCS2" in de_df.index else None,
            "CISH_Log2FC": clean_zero(de_df.loc["CISH", "Log2FC"], 4) if "CISH" in de_df.index else None,
            "MYC_Log2FC": clean_zero(de_df.loc["MYC", "Log2FC"], 4) if "MYC" in de_df.index else None,
            "BCL2L1_Log2FC": clean_zero(de_df.loc["BCL2L1", "Log2FC"], 4) if "BCL2L1" in de_df.index else None,
            "MCL1_Log2FC": clean_zero(de_df.loc["MCL1", "Log2FC"], 4) if "MCL1" in de_df.index else None,
            "CCND2_Log2FC": clean_zero(de_df.loc["CCND2", "Log2FC"], 4) if "CCND2" in de_df.index else None,
        })

    # 1. GSE321679 (K-562 WT & T315I: imatinib vs DMSO AND CRISPR-Cas13b BCR-ABL1 silencing vs NT)
    xl321 = pd.ExcelFile(CACHE_DIR / "GSE321679_Normalised_counts_all_samples.xlsx")
    specs_321 = [
        ("GSE321679_K562_WT_Imatinib", "K562-WT- DMSO VS Imatinib",
         ["WT-imatinib-1 ", "WT-imatinib-2 ", "WT-imatinib-3"],
         ["WT-DMSO-1 ", "WT-DMSO-2 ", "WT-DMSO-3 "],
         "K-562 WT (e14a2 CML)", "Imatinib vs DMSO (WT)", "Same"),
        ("GSE321679_K562_WT_Cas13b_BCRABL1", "K562-WT NT VS T",
         ["WT-T-1 ", "WT-T-2 ", "WT-T-3 "],
         ["WT-NT-1 ", "WT-NT-2 ", "WT-NT-3 "],
         "K-562 WT (e14a2 CML)", "Breakpoint CRISPR-Cas13b BCR-ABL1 KD vs NT (WT)", "Same"),
        ("GSE321679_K562_T315I_Imatinib_NegCtrl", "K562-T315I-DMSO VS Imatinib",
         ["T315I-imatinib-1 ", "T315I-imatinib-2 ", "T315I-imatinib-3 "],
         ["T315I-DMSO-1 ", "T315I-DMSO-2 ", "T315I-DMSO-3 "],
         "K-562 T315I (gatekeeper mutant)", "Imatinib vs DMSO (T315I negative control)", "NullControl"),
        ("GSE321679_K562_T315I_Cas13b_BCRABL1", "K562-T315I NT VS T",
         ["T315I-T-1 ", "T315I-T-2 ", "T315I-T-3 "],
         ["T315I-NT-1 ", "T315I-NT-2 ", "T315I-NT-3 "],
         "K-562 T315I (gatekeeper mutant)", "Breakpoint CRISPR-Cas13b BCR-ABL1 KD vs NT (T315I bypass)", "Same"),
    ]
    for cid, sheet, ccols, rcols, model, contrast, exp_dir in specs_321:
        df_s = pd.read_excel(xl321, sheet_name=sheet)
        n_raw = int(len(df_s))
        df_s = df_s.dropna(subset=["SYMBOL"]).set_index("SYMBOL")
        de_s, n_map = run_de(df_s, ccols, rcols, mode="log2_already", min_mean_linear=1.0, paired=False)
        de_s_paired, _ = run_de(df_s, ccols, rcols, mode="log2_already", min_mean_linear=1.0, paired=True)
        n_paired_fdr05 = int((de_s_paired["FDR_q_global"] < 0.05).sum())
        register(cid, "GSE321679", "42886793", model, contrast, exp_dir,
                 "Deposited log2-CPM/voom (no double-log); Welch primary + within-batch paired sensitivity",
                 3, 3, de_s, n_raw, n_map, paired_batch_fdr05=n_paired_fdr05)

    # 2. GSE275701 (Independent K-562 imatinib vs control; exact 1,000,000 full-transcriptome TPM)
    df275_raw = pd.read_excel(CACHE_DIR / "GSE275701_K562_RNA-Seq.xlsx")
    n_raw_275 = int(len(df275_raw))
    df275 = df275_raw.dropna(subset=["gene_name"]).set_index("gene_name")
    de_275, n_map_275 = run_de(
        df275, ["i1", "i2", "i3"], ["C1", "C2", "C3"],
        mode="tpm", min_mean_linear=1.0, paired=False,
    )
    register(
        "GSE275701_K562_Imatinib", "GSE275701", "40447744",
        "K-562 WT (e14a2 CML)", "Imatinib vs Control (independent cohort)", "Same",
        "Full-transcriptome TPM (sum=1e6) -> log2(TPM+1)", 3, 3, de_275, n_raw_275, n_map_275,
    )

    # 3. GSE279594 (Paired human BCR-ABL1+ BAL08, TOM-1, SUP-B15, BV-173 rep1/2: Ponatinib vs DMSO)
    pon_pairs = [
        ("BAL08_PON", "GSM8576623_R012_quant.sf.gz", "BAL08_DMSO", "GSM8576622_R011_quant.sf.gz"),
        ("TOM1_PON", "GSM8576625_R008_quant.sf.gz", "TOM1_DMSO", "GSM8576624_R007_quant.sf.gz"),
        ("SUPB15_PON", "GSM8576627_R010_quant.sf.gz", "SUPB15_DMSO", "GSM8576626_R009_quant.sf.gz"),
        ("BV173r1_PON", "GSM8576629_R020_quant.sf.gz", "BV173r1_DMSO", "GSM8576628_R019_quant.sf.gz"),
        ("BV173r2_PON", "GSM8576646_R032_quant.sf.gz", "BV173r2_DMSO", "GSM8576645_R031_quant.sf.gz"),
    ]
    sf_cols: dict[str, pd.Series] = {}
    full_libs_279: dict[str, float] = {}
    n_raw_279 = 0
    for pon_lbl, pon_fn, dmso_lbl, dmso_fn in pon_pairs:
        for lbl, fn in [(pon_lbl, pon_fn), (dmso_lbl, dmso_fn)]:
            sdf = pd.read_csv(CACHE_DIR / fn, sep="\t", usecols=["Name", "NumReads"])
            n_raw_279 = max(n_raw_279, int(len(sdf)))
            # Sum 100% of Salmon NumReads across ALL deposited transcripts BEFORE ENST->HGNC mapping!
            full_libs_279[lbl] = float(sdf["NumReads"].sum())
            sdf["sym"] = sdf["Name"].str.split(".").str[0].map(enst_map)
            mapped = sdf.dropna(subset=["sym"]).groupby("sym", sort=False)["NumReads"].sum()
            sf_cols[lbl] = mapped
    df279 = pd.DataFrame(sf_cols).fillna(0.0)
    case_279 = [p[0] for p in pon_pairs]
    ctrl_279 = [p[2] for p in pon_pairs]
    model_groups_279 = ["BAL08", "TOM-1", "SUP-B15", "BV-173", "BV-173"]
    # Primary biological-model-weighted analysis: collapse duplicated BV-173 pairs to equal model weight (n=4 models, df=3)
    de_279_model, n_map_279 = run_de(
        df279, case_279, ctrl_279,
        mode="raw_counts", min_mean_linear=1.0, paired=True,
        full_lib_sizes=pd.Series(full_libs_279),
        pair_model_groups=model_groups_279,
    )
    # Secondary pair-level sensitivity (treating all 5 treatment-control library pairs equally, df=4)
    de_279_5pair, _ = run_de(
        df279, case_279, ctrl_279,
        mode="raw_counts", min_mean_linear=1.0, paired=True,
        full_lib_sizes=pd.Series(full_libs_279),
    )
    register(
        "GSE279594_PhALL_Ponatinib", "GSE279594", "41764406",
        "Human Ph+ ALL (primary BAL08, TOM-1, SUP-B15, BV-173 avg)", "Ponatinib vs paired DMSO (4 biological models)", "Same",
        "Full-library Salmon NumReads CPM -> log2(CPM+1), biological-model collapsed paired t (df=3)", 4, 4, de_279_model, n_raw_279, n_map_279,
    )
    register(
        "GSE279594_PhALL_Ponatinib_5Pair_Sens", "GSE279594", "41764406",
        "Human Ph+ ALL (BAL08, TOM-1, SUP-B15, BV-173 rep1+rep2)", "Ponatinib vs paired DMSO (5-pair sensitivity)", "SensitivityOnly",
        "Full-library Salmon NumReads CPM -> log2(CPM+1), uncollapsed 5-pair sensitivity (df=4)", 5, 5, de_279_5pair, n_raw_279, n_map_279,
    )

    # 4. GSE218183 (Primary human CML CD34+ LSCs, n=3 patients: Nilotinib vs NDC at 24h AND 72h)
    gsm_map_218 = {
        "GSM6736163": "CML1_NDC_24h", "GSM6736165": "CML1_NIL_24h",
        "GSM6736167": "CML2_NDC_24h", "GSM6736169": "CML2_NIL_24h",
        "GSM6736171": "CML3_NDC_24h", "GSM6736173": "CML3_NIL_24h",
        "GSM6736175": "CML1_NDC_72h", "GSM6736177": "CML1_NIL_72h",
        "GSM6736179": "CML2_NDC_72h", "GSM6736181": "CML2_NIL_72h",
        "GSM6736183": "CML3_NDC_72h", "GSM6736185": "CML3_NIL_72h",
    }
    raw_218_series: dict[str, pd.Series] = {}
    full_libs_218: dict[str, float] = {}
    n_raw_218 = 0
    with tarfile.open(CACHE_DIR / "GSE218183_RAW.tar") as tf:
        for mem in tf.getmembers():
            gsm = mem.name.split("_")[0]
            if gsm not in gsm_map_218:
                continue
            lbl = gsm_map_218[gsm]
            raw_bytes = tf.extractfile(mem).read()
            txt = gzip.decompress(raw_bytes).decode("utf-8", errors="replace") if mem.name.endswith(".gz") else raw_bytes.decode("utf-8", errors="replace")
            tdf = pd.read_csv(io.StringIO(txt), sep="\t", header=None, names=["entrez", "count"], dtype={"entrez": str})
            tdf["count"] = pd.to_numeric(tdf["count"], errors="coerce").fillna(0.0)
            n_raw_218 = max(n_raw_218, int(len(tdf)))
            # Sum 100% of raw deposited counts BEFORE Entrez->HGNC mapping!
            full_libs_218[lbl] = float(tdf["count"].sum())
            tdf["sym"] = tdf["entrez"].map(entrez_map)
            raw_218_series[lbl] = tdf.dropna(subset=["sym"]).groupby("sym", sort=False)["count"].sum()
    df218 = pd.DataFrame(raw_218_series).fillna(0.0)
    de_218_24, n_map_218 = run_de(
        df218, ["CML1_NIL_24h", "CML2_NIL_24h", "CML3_NIL_24h"],
        ["CML1_NDC_24h", "CML2_NDC_24h", "CML3_NDC_24h"],
        mode="raw_counts", min_mean_linear=1.0, paired=True,
        full_lib_sizes=pd.Series(full_libs_218),
    )
    register(
        "GSE218183_CML_CD34_Nilotinib_24h", "GSE218183", "38246924",
        "Primary human CML CD34+ LSCs (n=3 patients)", "Nilotinib 24h vs time-matched NDC 24h", "Same",
        "Full-library raw CPM (100% features) -> log2(CPM+1), paired t", 3, 3, de_218_24, n_raw_218, n_map_218,
    )
    de_218_72, _ = run_de(
        df218, ["CML1_NIL_72h", "CML2_NIL_72h", "CML3_NIL_72h"],
        ["CML1_NDC_72h", "CML2_NDC_72h", "CML3_NDC_72h"],
        mode="raw_counts", min_mean_linear=1.0, paired=True,
        full_lib_sizes=pd.Series(full_libs_218),
    )
    register(
        "GSE218183_CML_CD34_Nilotinib_72h", "GSE218183", "38246924",
        "Primary human CML CD34+ LSCs (n=3 patients)", "Nilotinib 72h vs time-matched NDC 72h", "Same",
        "Full-library raw CPM (100% features) -> log2(CPM+1), paired t", 3, 3, de_218_72, n_raw_218, n_map_218,
    )

    # 5. GSE198576 (Primary human CML CD34+ LSCs, n=3 patients: Imatinib monotherapy IM0 vs UT)
    df198_raw = pd.read_csv(CACHE_DIR / "GSE198576_counts.txt.gz", sep="\t", comment="#")
    n_raw_198 = int(len(df198_raw))
    col_ren_198 = {c: (c.split("/")[-2] if "/" in c else c) for c in df198_raw.columns}
    df198_raw = df198_raw.rename(columns=col_ren_198)
    im_cols_198 = ["CML423-IM0_S9_", "CML441-72h-im0_S10_", "CML460-IM0_S11_"]
    ut_cols_198 = ["CML423-UT_S3_", "CML441-72h-UT_S4_", "CML460-UT_S5_"]
    # Sum 100% of 58,884 raw featureCounts reads BEFORE ENSG->HGNC mapping!
    full_libs_198 = df198_raw[im_cols_198 + ut_cols_198].apply(pd.to_numeric, errors="coerce").fillna(0.0).sum(axis=0)
    df198_raw["sym"] = df198_raw["Geneid"].astype(str).str.split(".").str[0].map(ensg_map)
    df198 = df198_raw.dropna(subset=["sym"]).set_index("sym")
    de_198, n_map_198 = run_de(
        df198, im_cols_198, ut_cols_198,
        mode="raw_counts", min_mean_linear=1.0, paired=True,
        full_lib_sizes=full_libs_198,
    )
    register(
        "GSE198576_CML_CD34_Imatinib_LSC", "GSE198576", "36358672",
        "Primary human CML CD34+ LSCs (n=3 patients)", "Imatinib monotherapy (IM0) vs untreated (UT)", "Same",
        "Full-library featureCounts CPM (100% reads) -> log2(CPM+1), paired t", 3, 3, de_198, n_raw_198, n_map_198,
    )

    # 6. GSE239677 (K-562 acquired dasatinib resistance gradient 10-200 nM vs parental/DMSO)
    df239_raw = pd.read_csv(CACHE_DIR / "GSE239677_rawcounts_featurecounts.txt.gz", sep="\t", dtype={"GeneID": str})
    n_raw_239 = int(len(df239_raw))
    das_cols_239 = ["K562_10_DAS", "K562_15_DAS", "K562_25_DAS", "K562_50_DAS", "K562_200_DAS"]
    ctrl_cols_239 = ["K562_DMSO", "K562_N"]
    full_libs_239 = df239_raw[das_cols_239 + ctrl_cols_239].apply(pd.to_numeric, errors="coerce").fillna(0.0).sum(axis=0)
    df239_raw["sym"] = df239_raw["GeneID"].astype(str).map(entrez_map)
    df239 = df239_raw.dropna(subset=["sym"]).set_index("sym")
    de_239, n_map_239 = run_de(
        df239, das_cols_239, ctrl_cols_239,
        mode="raw_counts", min_mean_linear=1.0, paired=False,
        full_lib_sizes=full_libs_239,
    )
    register(
        "GSE239677_K562_Dasatinib_Res", "GSE239677", "37567965",
        "K-562 (~11-mo escalating dasatinib selection 10-200 nM vs naive/DMSO)", "Escalating dasatinib-resistance series vs naive/DMSO", "Opposite",
        "Full-library featureCounts CPM (100% reads) -> log2(CPM+1), Welch t", 5, 2, de_239, n_raw_239, n_map_239,
    )

    # 7. GSE174800 (K-562 acquired imatinib resistance Res(IM) vs Sensitive Sen)
    df174_raw = pd.read_csv(CACHE_DIR / "GSE174800_K562_LLL12_Rx_Bulk_Gene_counts.txt.gz", sep="\t", low_memory=False)
    n_raw_174 = int(len(df174_raw))
    res_cols_174 = ["Res(IM)1_S6", "Res(IM)2_S7", "Res(IM)3_S8"]
    sen_cols_174 = ["Sen1_S1", "Sen2_S2", "Sen3_S3"]
    full_libs_174 = df174_raw[res_cols_174 + sen_cols_174].apply(pd.to_numeric, errors="coerce").fillna(0.0).sum(axis=0)
    df174 = df174_raw.dropna(subset=["Gene Symbol"]).set_index("Gene Symbol")
    de_174, n_map_174 = run_de(
        df174, res_cols_174, sen_cols_174,
        mode="raw_counts", min_mean_linear=1.0, paired=False,
        full_lib_sizes=full_libs_174,
    )
    register(
        "GSE174800_K562_Imatinib_Res", "GSE174800", "34120146",
        "K-562 (imatinib-resistant maintained on 1 uM IM vs untreated sensitive)", "Imatinib-maintained resistance vs untreated sensitive", "Opposite",
        "Deposited fractional counts -> full-sum CPM -> log2(CPM+1), Welch t", 3, 3, de_174, n_raw_174, n_map_174,
    )

    return de_tables, pd.DataFrame(meta_rows)


def parse_cellgemma_run(run_obj: dict[str, Any]) -> dict[str, Any]:
    raw_out = str(run_obj.get("raw_output", ""))
    lines = [ln.strip() for ln in raw_out.splitlines() if ln.strip()]
    tok_line = lines[-1] if lines else ""
    raw_tokens = tok_line.split()
    source_genes = set(run_obj.get("source_genes", []))

    malformed: list[str] = []
    valid_seq: list[tuple[str, int, int]] = []
    signs_by_gene: dict[str, list[int]] = defaultdict(list)
    token_counter: Counter[str] = Counter(raw_tokens)

    for idx, tok in enumerate(raw_tokens, 1):
        if len(tok) < 2 or tok[0] not in "+-":
            malformed.append(tok)
            continue
        sgn = 1 if tok[0] == "+" else -1
        gene = tok[1:]
        if not VALID_GENE_RE.match(gene) or len(gene) < 2:
            malformed.append(tok)
            continue
        valid_seq.append((gene, sgn, idx))
        signs_by_gene[gene].append(sgn)

    first_sign: dict[str, int] = {}
    first_rank: dict[str, int] = {}
    for g, sgn, rk in valid_seq:
        if g not in first_sign:
            first_sign[g] = sgn
            first_rank[g] = rk

    dup_genes = [g for g, sgns in signs_by_gene.items() if len(sgns) > 1]
    sign_conflicts = [g for g, sgns in signs_by_gene.items() if len(set(sgns)) > 1]
    most_common_tok, most_common_n = token_counter.most_common(1)[0] if token_counter else ("", 0)

    up_genes = [g for g, s in first_sign.items() if s == 1]
    dn_genes = [g for g, s in first_sign.items() if s == -1]
    ribo_up = [g for g in up_genes if RIBO_RE.match(g)]
    ribo_dn = [g for g in dn_genes if RIBO_RE.match(g)]
    top50_up = [g for g, s, _ in valid_seq if s == 1][:50]
    ribo_top50_up = [g for g in top50_up if RIBO_RE.match(g)]

    prompt_in_up = [g for g in up_genes if g in source_genes]
    prompt_in_dn = [g for g in dn_genes if g in source_genes]
    top20_dn = [g for g, s, _ in valid_seq if s == -1][:20]
    prompt_in_top20_dn = [g for g in top20_dn if g in source_genes]

    return {
        "run_id": run_obj["run_id"],
        "raw_token_count": len(raw_tokens),
        "valid_token_count": len(valid_seq),
        "unique_valid_genes": len(first_sign),
        "malformed_tokens": malformed,
        "malformed_count": len(malformed),
        "duplicate_gene_count": len(dup_genes),
        "max_single_token_repeat": int(most_common_n),
        "most_repeated_token": most_common_tok,
        "same_run_sign_conflicts": sign_conflicts,
        "same_run_sign_conflict_count": len(sign_conflicts),
        "up_count": len(up_genes),
        "down_count": len(dn_genes),
        "ribo_up_count": len(ribo_up),
        "ribo_up_pct": round(100.0 * len(ribo_up) / max(1, len(up_genes)), 2),
        "ribo_top50_up_pct": round(100.0 * len(ribo_top50_up) / max(1, len(top50_up)), 2),
        "ribo_dn_count": len(ribo_dn),
        "source_gene_count": len(source_genes),
        "prompt_echo_in_down_count": len(prompt_in_dn),
        "prompt_echo_in_up_count": len(prompt_in_up),
        "prompt_echo_in_top20_down_count": len(prompt_in_top20_dn),
        "early_truncated_lt512": len(raw_tokens) < 512,
        "first_sign": first_sign,
        "first_rank": first_rank,
        "source_genes": source_genes,
    }


def evaluate_concordance(
    parsed_run: dict[str, Any],
    de_df: pd.DataFrame,
    expected_direction: str,
    exclude_ribo: bool = False,
    exclude_prompt: bool = False,
    deg_p_thresh: float = 0.05,
    deg_fc_thresh: float = 0.5,
) -> dict[str, Any]:
    sign_map = parsed_run["first_sign"]
    src_genes = parsed_run["source_genes"]
    flip = -1.0 if expected_direction == "Opposite" else 1.0

    degs = de_df[(de_df["P_Value"] < deg_p_thresh) & (de_df["Log2FC"].abs() >= deg_fc_thresh)]

    overlap = [g for g in sign_map if g in degs.index]
    if exclude_ribo:
        overlap = [g for g in overlap if not RIBO_RE.match(g)]
    if exclude_prompt:
        overlap = [g for g in overlap if g not in src_genes]

    if len(overlap) == 0:
        return {
            "Overlap_N": 0, "Concordant_N": 0, "Concordance_Pct": None,
            "TP_UpUp": 0, "FP_UpDn": 0, "FN_DnUp": 0, "TN_DnDn": 0,
            "Fisher_OR": None, "Fisher_P": np.nan, "Spearman_Rho": None, "Spearman_P": np.nan,
        }

    pred_s = np.array([sign_map[g] for g in overlap], dtype=float)
    emp_fc = degs.loc[overlap, "Log2FC"].to_numpy(dtype=float) * flip
    emp_s = np.where(emp_fc >= 0, 1.0, -1.0)

    a = int(np.sum((pred_s > 0) & (emp_s > 0)))
    b = int(np.sum((pred_s > 0) & (emp_s < 0)))
    c = int(np.sum((pred_s < 0) & (emp_s > 0)))
    d = int(np.sum((pred_s < 0) & (emp_s < 0)))
    conc = a + d
    conc_pct = 100.0 * conc / len(overlap)

    if len(overlap) < 5:
        return {
            "Overlap_N": len(overlap),
            "Concordant_N": conc,
            "Concordance_Pct": clean_zero(conc_pct, 2),
            "TP_UpUp": a, "FP_UpDn": b, "FN_DnUp": c, "TN_DnDn": d,
            "Fisher_OR": None, "Fisher_P": np.nan, "Spearman_Rho": None, "Spearman_P": np.nan,
        }

    or_val, fisher_p = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
    rho, sp_p = stats.spearmanr(pred_s, emp_fc)
    return {
        "Overlap_N": len(overlap),
        "Concordant_N": conc,
        "Concordance_Pct": clean_zero(conc_pct, 2),
        "TP_UpUp": a, "FP_UpDn": b, "FN_DnUp": c, "TN_DnDn": d,
        "Fisher_OR": clean_zero(or_val, 3) if np.isfinite(or_val) else None,
        "Fisher_P": float(fisher_p),
        "Spearman_Rho": clean_zero(rho, 4) if np.isfinite(rho) else None,
        "Spearman_P": float(sp_p) if np.isfinite(sp_p) else np.nan,
    }


def main() -> None:
    print("=== Pillar 2: 7-Cohort Human GEO Bulk RNA-Seq Atlas & Verbatim CellGemma Calibration ===")
    de_tables, meta_df = analyze_all_geo_cohorts()
    meta_df.to_csv(BASE_DIR / "geo_abl1_cohort_metadata.csv", index=False)
    print("\n=== GEO Cohort Summary ===")
    print(meta_df[["Cohort_ID", "N_Case", "N_Ctrl", "Genes_Tested", "DEGs_GlobalFDR_lt_0.05", "SOCS2_Log2FC", "CISH_Log2FC", "MYC_Log2FC", "BCL2L1_Log2FC", "MCL1_Log2FC"]].to_string(index=False))

    # Build curated pathway panel CSV with BOTH FDR_q_global AND FDR_q_panel (separately computed per cohort!)
    panel_rows: list[dict[str, Any]] = []
    for cid, de_df in de_tables.items():
        present = [g for g in CURATED_PANEL if g in de_df.index]
        p_vals_panel = [float(de_df.loc[g, "P_Value"]) for g in present]
        q_panel = multipletests(p_vals_panel, method="fdr_bh")[1] if present else []
        for g, qp in zip(present, q_panel):
            r = de_df.loc[g]
            panel_rows.append({
                "Cohort_ID": cid,
                "Gene": g,
                "Case_Mean_Log2": clean_zero(r["Case_Mean_Log2"], 4),
                "Ctrl_Mean_Log2": clean_zero(r["Ctrl_Mean_Log2"], 4),
                "Log2FC": clean_zero(r["Log2FC"], 4),
                "T_Stat": clean_zero(r["T_Stat"], 3),
                "P_Value": float(r["P_Value"]),
                "FDR_q_panel": float(qp),
                "FDR_q_global": float(r["FDR_q_global"]),
            })
    panel_df = pd.DataFrame(panel_rows)
    panel_df.to_csv(BASE_DIR / "geo_abl1_rnaseq_summary.csv", index=False)

    # Audit ALL 5 verbatim CellGemma runs
    cg_raw = json.loads((BASE_DIR / "cellgemma_abl1_predictions.json").read_text(encoding="utf-8"))
    runs_list = cg_raw["runs"] if isinstance(cg_raw["runs"], list) else list(cg_raw["runs"].values())
    parsed_runs = {r["run_id"]: parse_cellgemma_run(r) for r in runs_list}

    hygiene_rows = []
    for run_id, pr in parsed_runs.items():
        hygiene_rows.append({
            "CellGemma_Run": run_id,
            "Source_Genes_In_Prompt": pr["source_gene_count"],
            "Raw_Tokens": pr["raw_token_count"],
            "Early_Truncated_lt512": pr["early_truncated_lt512"],
            "Valid_Tokens": pr["valid_token_count"],
            "Unique_Valid_Genes": pr["unique_valid_genes"],
            "Malformed_Count": pr["malformed_count"],
            "Malformed_Tokens": "; ".join(pr["malformed_tokens"]),
            "Duplicate_Genes": pr["duplicate_gene_count"],
            "Most_Repeated_Token": pr["most_repeated_token"],
            "Max_Single_Token_Repeat": pr["max_single_token_repeat"],
            "Same_Run_Sign_Conflicts": pr["same_run_sign_conflict_count"],
            "Conflict_Genes": "; ".join(pr["same_run_sign_conflicts"][:10]),
            "Up_Count": pr["up_count"],
            "Down_Count": pr["down_count"],
            "Ribo_Up_Count": pr["ribo_up_count"],
            "Ribo_Up_Pct": pr["ribo_up_pct"],
            "Ribo_Top50_Up_Pct": pr["ribo_top50_up_pct"],
            "Prompt_Echo_In_Down": pr["prompt_echo_in_down_count"],
            "Prompt_Echo_In_Top20_Down": pr["prompt_echo_in_top20_down_count"],
            "Prompt_Echo_In_Up": pr["prompt_echo_in_up_count"],
        })
    hygiene_df = pd.DataFrame(hygiene_rows)
    hygiene_df.to_csv(BASE_DIR / "cellgemma_abl1_token_hygiene.csv", index=False)
    print("\n=== CellGemma Verbatim Token Hygiene & Artifact Audit (ALL 5 Runs) ===")
    print(hygiene_df[["CellGemma_Run", "Raw_Tokens", "Unique_Valid_Genes", "Malformed_Count", "Malformed_Tokens", "Duplicate_Genes", "Most_Repeated_Token", "Max_Single_Token_Repeat", "Same_Run_Sign_Conflicts", "Ribo_Top50_Up_Pct", "Prompt_Echo_In_Top20_Down"]].to_string(index=False))

    # Empirical concordance across ALL 5 runs x ALL 10 non-null-control contrasts x 3 sensitivity filters
    conc_rows: list[dict[str, Any]] = []
    meta_map = dict(zip(meta_df["Cohort_ID"], meta_df["Expected_Sign_vs_BCRABLi"]))
    for run_id, pr in parsed_runs.items():
        for cid, de_df in de_tables.items():
            exp_dir = meta_map[cid]
            if exp_dir in ("NullControl", "SensitivityOnly"):
                continue
            for filt_name, ex_ribo, ex_prompt in [
                ("All_Genes", False, False),
                ("No_Ribosomal", True, False),
                ("No_Ribo_No_Prompt", True, True),
            ]:
                res = evaluate_concordance(pr, de_df, exp_dir, exclude_ribo=ex_ribo, exclude_prompt=ex_prompt)
                conc_rows.append({
                    "CellGemma_Run": run_id,
                    "GEO_Cohort": cid,
                    "Expected_Direction": exp_dir,
                    "Sensitivity_Filter": filt_name,
                    **res,
                })
    conc_df = pd.DataFrame(conc_rows)
    valid_p = conc_df["Fisher_P"].notna()
    conc_df["Fisher_FDR_q"] = np.nan
    if valid_p.sum() > 0:
        conc_df.loc[valid_p, "Fisher_FDR_q"] = multipletests(conc_df.loc[valid_p, "Fisher_P"], method="fdr_bh")[1]
    conc_df.to_csv(BASE_DIR / "cellgemma_abl1_concordance_audit.csv", index=False)

    print("\n=== CellGemma vs GEO Empirical Concordance (All_Genes & No_Ribo_No_Prompt on Key Cohorts) ===")
    key_cohorts = [
        "GSE321679_K562_WT_Imatinib", "GSE321679_K562_WT_Cas13b_BCRABL1",
        "GSE275701_K562_Imatinib", "GSE279594_PhALL_Ponatinib",
        "GSE218183_CML_CD34_Nilotinib_24h", "GSE198576_CML_CD34_Imatinib_LSC",
    ]
    sub_c = conc_df[conc_df["Sensitivity_Filter"].isin(["All_Genes", "No_Ribo_No_Prompt"]) & conc_df["GEO_Cohort"].isin(key_cohorts)]
    print(sub_c[["CellGemma_Run", "GEO_Cohort", "Sensitivity_Filter", "Overlap_N", "Concordance_Pct", "Fisher_OR", "Fisher_P", "Fisher_FDR_q"]].to_string(index=False))


if __name__ == "__main__":
    main()
