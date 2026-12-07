#!/usr/bin/env python3
"""Compile ABL1_Translational_Pharmacology_Preprint.md into a publication-grade 300-DPI PDF.

Rewrites all relative repository links to public GitHub HTTPS URLs, embeds all five 300-DPI
figures as inline base64 PNGs, enforces non-wrapping exponents/CIs/PMIDs/InChIKeys strictly
on HTML text nodes, uses offline headless Chrome teardown flags, and asserts via PyMuPDF that
ZERO local filesystem (file:// or user-home) URIs remain and all text spans are >= 5.5 pt.
"""

from __future__ import annotations

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "ABL1_Translational_Pharmacology_Preprint.md"
PDF_PATH = BASE_DIR / "ABL1_Translational_Pharmacology_Preprint.pdf"
TMP_HTML = BASE_DIR / ".cache" / "manuscript_build.html"
TMP_HTML.parent.mkdir(parents=True, exist_ok=True)

GITHUB_BLOB_BASE = "https://github.com/jmbailey-bio/ABL1/blob/main/"
PAPER_TITLE = (
    "Dual-Pocket Translational Pharmacology of Oncogenic ABL1: Genomics, "
    "Transcriptomics, Stratified Pharmacovigilance, and Structure-Guided Degrader Design"
)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]

FIGURE_CAPTIONS = {
    "figures/fig1_abl1_depmap_prism.png": (
        "Figure 1. Broad DepMap 24Q4 Breakpoint sgRNA Retention Positive Control, Coupled BCR–ABL1 Co-Essentiality, "
        "and PRISM 24Q2 Chemical Selectivity. (A) GRCh38 exon map of ABL1 (NM_005157.6, 11 exons) and BCR (NM_004327.4) "
        "relative to canonical a2 (chr9:130,854,064:+) and BCR p210 (e13a2/e14a2) versus p190 (e1a2) junctions: 13/13 "
        "(100%) Avana (4/4), KY (5/5), and Humagne (4/4) ABL1 sgRNAs cut strictly downstream inside retained SH3–SH2–SH1 "
        "kinase and C-terminal exons (Fisher p = 4.11 × 10⁻⁵ vs. TPM3–NTRK1 0/9 retention), whereas BCR guides drop from "
        "9/9 in p210 to 6/9 in p190. (B) Coupled ABL1 vs. BCR Chronos co-essentiality (r = 0.5221, q = 1.77 × 10⁻⁷⁸) "
        "separating 8/9 BCR–ABL1+ CML donors (with duplicate PT-y8u0p3 P2UR/K-562 collapsed), bypass control HAP1 (+0.0233), "
        "NUP214–ABL1 T-ALL PEER (-0.4527), and four BCR-neutral non-fusion outliers. (C) PRISM 24Q2 off-target solid-tumor "
        "cytotoxicity (% < -1.0) contrasting multi-kinase ATP TKIs (rebastinib 100%, ponatinib 85.0%, dasatinib 72.6%) "
        "against selective myristoyl inhibitors (asciminib 9.5%, CML median -1.72, q = 1.39 × 10⁻⁷; GNF-2 0.4%)."
    ),
    "figures/fig2_abl1_geo_cellgemma.png": (
        "Figure 2. Seven-Cohort Human NCBI GEO Bulk RNA-Seq Atlas and Verbatim CellGemma Empirical Calibration. "
        "(A) Empirical log₂ fold-change heatmap (TwoSlopeNorm vcenter = 0.0; † genome-wide BH-FDR q < 0.05) across "
        "K-562 WT imatinib (GSE321679, GSE275701), WT and T315I breakpoint-directed BCR–ABL1 Cas13b knockdown (GSE321679: "
        "5,242 DEGs in T315I vs. 0 DEGs for T315I imatinib negative control), paired Ph+ ALL ponatinib (GSE279594), "
        "primary human CML CD34+ LSCs showing zero global FDR collapse under nilotinib (GSE218183) or imatinib (GSE198576), "
        "and dasatinib-resistant K-562 (GSE239677). (B) Verbatim CellGemma artifact audit across all 5 K-562 runs (50 source "
        "genes/prompt), documenting ponatinib early truncation at 213 tokens (18% top-50 ribosomal up-inflation, 35% prompt-echo) "
        "and an ABL1 KO 9× -LY6G6C loop (27 duplicates). (C) Ribosomal- and prompt-stripped (Clean) sign concordance across "
        "all 5 runs (* nominal Fisher p < 0.05; 0/132 testable run×cohort×filter pairs survive BH-FDR, min q = 0.226)."
    ),
    "figures/fig3_abl1_faers_pharmacovigilance.png": (
        "Figure 3. Primary 27-Quarter FDA FAERS Pharmacovigilance (2020Q1–2026Q3, N = 9,779,939 Surviving Cases After "
        "Purging 60,429 Deleted Cases) Across Six Approved ABL1 TKIs. (A) CML_Restricted (N = 30,201) within-CML ROR matrix "
        "(† BH-FDR q < 0.05 and ROR > 1.0) highlighting asciminib pancreatitis/lipase (ROR = 4.94, 5.29%), ponatinib "
        "hypertension (4.19) and pancreatitis (3.02), nilotinib AOE (5.86), QTc (5.80), and hyperglycemia/dyslipidemia (4.42), "
        "dasatinib pleural effusion (3.76) and PAH (1.70), and bosutinib diarrhea (5.72) and hepatotoxicity (2.01). "
        "(B) Strictly disjoint (0-overlap) CML active-comparator ORs and co-reporting DDIs (95% CI), including ponatinib + "
        "CYP3A4i hepatotoxicity (OR = 3.49, q = 0.0026), dasatinib + PPI failure (OR = 2.00, q = 0.0044), pH-independent "
        "asciminib + PPI nullity (OR = 0.53), and null asciminib + Statin negative control. (C) Annual CML PS report volume "
        "showing post-ASC4FIRST asciminib growth (*2026 covers Q1–Q3 only)."
    ),
    "figures/fig4_abl1_structure_sasa.png": (
        "Figure 4. Eighteen-Crystal Dual-Pocket Atomic Atlas of ABL1 (15 Human P00519, 3 Murine P00520 at 99.6% Kinase "
        "Identity) and Dynamic gemmi Lattice-Packing SASA Ablation. (A) Minimum heavy-atom distance to 3IK3 gatekeeper "
        "Ile315 versus 5MO4 myristoyl-pocket hotspots (A337/P465/V468/I502), demonstrating strict >22 Å dual-pocket "
        "orthogonality, T315I steric clashes (<3.0 Å) for bosutinib/dasatinib/imatinib, and clean clearance by ponatinib "
        "(3.38 Å), axitinib (3.76 Å), and 2026 relcobatinib (9YUB, 3.17 Å native Ile315). (B) Dynamic-unit-cell gemmi "
        "lattice-packing burial (ΔSASA, occ > 0.0) reaching -73.2 Å² on 8SSN asciminib (collapsing O23 exit from 41.5 to "
        "2.7 Å²) and -74.5 to -116.2 Å² on surface lysines. (C) The Myristoyl-Pocket Surface-Lysine Scarcity Paradox: "
        "asciminib O23 accesses only 1 observed surface lysine (K467) within 10–25 Å (and ≤30 Å) versus 6–9 around Type II ATP exits."
    ),
    "figures/fig5_abl1_protac_design.png": (
        "Figure 5. Dual-Pocket bRo5 AbbVie MPS Physicochemical Trade-Off and Six RDKit-Validated ABL1 PROTAC Blueprints. "
        "(A) AbbVie Multi-Parameter Score (MPS) versus TPSA (Å²) across 8 clinical/tool TKIs (MPS 8.88–14.36), published "
        "degraders GMB-475 (MPS 24.42) and SIAIS178 (MPS 27.43), and 6 untested dual-pocket computational blueprints "
        "(ABL1-DEG-1..6), distinguishing neutral STAMP designs (BasN = 0; ABL1-DEG-1 cLogP 4.36, MPS 23.36) from basic "
        "T315I + myristoyl-mutant rescue ATP designs (BasN = 1; ABL1-DEG-4/6 MPS 20.70–20.93). (B) Single-pass uniform-scale "
        "(fixedBondLength = 30 px, fixedFontSize = 34 px) rdCoordGen 2D structures rendered with crisp black heteroatoms "
        "over pastel atom-only warhead (teal STAMP / blue ATP) and E3 recruiter (amber C4-(S)-lenalidomide / violet "
        "(S,2S,4R)-VH032) highlights (14/14 RDKit unit tests passed; 0 PAINS, 0 unassigned stereocenters, 0 bond crossings)."
    ),
}


def img_to_data_uri(rel_path: str) -> str:
    b64 = base64.b64encode((BASE_DIR / rel_path).read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def make_figure_html(rel_path: str, max_h_in: float) -> str:
    cap = FIGURE_CAPTIONS[rel_path]
    return (
        f'<figure class="pub-fig">\n'
        f'  <img src="{img_to_data_uri(rel_path)}" style="width:100%;max-height:{max_h_in}in;object-fit:contain;" alt="{cap[:60]}" />\n'
        f'  <figcaption>{cap}</figcaption>\n'
        f'</figure>\n'
    )


def inject_figures(html: str) -> str:
    reps = [
        (r"<p><em>\(See <strong>Figure 1</strong>, <a[^>]*>fig1_abl1_depmap_prism\.png</a>\.\)</em></p>",
         make_figure_html("figures/fig1_abl1_depmap_prism.png", 4.75)),
        (r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>fig2_abl1_geo_cellgemma\.png</a>\.\)</em></p>",
         make_figure_html("figures/fig2_abl1_geo_cellgemma.png", 4.80)),
        (r"<p><em>\(See <strong>Figure 3</strong>, <a[^>]*>fig3_abl1_faers_pharmacovigilance\.png</a>\.\)</em></p>",
         make_figure_html("figures/fig3_abl1_faers_pharmacovigilance.png", 4.85)),
        (r"<p><em>\(See <strong>Figure 4</strong>, <a[^>]*>fig4_abl1_structure_sasa\.png</a>\.\)</em></p>",
         make_figure_html("figures/fig4_abl1_structure_sasa.png", 4.80)),
        (r"<p><em>\(See <strong>Figure 5</strong>, <a[^>]*>fig5_abl1_protac_design\.png</a>\.\)</em></p>",
         make_figure_html("figures/fig5_abl1_protac_design.png", 6.95)),
    ]
    for pat, rep in reps:
        html, n = re.subn(pat, rep, html)
        assert n == 1, f"Expected 1 match for {pat}, got {n}"
    return html


def rewrite_relative_links_to_github(html: str) -> str:
    def _repl(m: re.Match[str]) -> str:
        href = m.group(1).strip()
        if href.startswith(("http://", "https://", "mailto:", "#")):
            return f'href="{href}"'
        cleaned = href.lstrip("./")
        return f'href="{GITHUB_BLOB_BASE}{cleaned}"'
    return re.sub(r'href="([^"]+)"', _repl, html)


def apply_text_node_transforms(html: str) -> str:
    parts = re.split(r"(<[^>]+>)", html)
    in_anchor = False
    for idx in range(len(parts)):
        tok = parts[idx]
        if tok.startswith("<"):
            tl = tok.lower()
            if tl.startswith("<a "):
                in_anchor = True
            elif tl.startswith("</a>"):
                in_anchor = False
            continue
        if in_anchor and ("http://" in tok or "https://" in tok or "orcid" in tok.lower()):
            continue
        tok = re.sub(r"(\d+(?:\.\d+)?)\s*×\s*10([⁻⁺⁰¹²³⁴⁵⁶⁷⁸⁹]+)", r'<span class="ci-nowrap">\1&nbsp;×&nbsp;10\2</span>', tok)
        tok = re.sub(r"\b(PMID:|PMID|Table|Figure)\s+(\d+)", r"\1&nbsp;\2", tok)
        tok = re.sub(r"\b(ROR|OR)\s*=\s*", r"\1&nbsp;=&nbsp;", tok)
        tok = re.sub(r"\b(ROR|OR)\s+(\d)", r"\1&nbsp;\2", tok)
        tok = re.sub(r"\b([pq])\s*([=≤≥])\s*", r"\1&nbsp;\2&nbsp;", tok)
        tok = re.sub(r"(\d)\s+(Å²|Å|Da|nM|µM|bp|kb|yr|h\b)", r"\1&nbsp;\2", tok)
        tok = re.sub(r"\(N\s*=\s*(\d[\d,]*)\)", r"(N&nbsp;=&nbsp;\1)", tok)
        tok = re.sub(r"(\d+(?:\.\d+)?)\s+\[(\d+(?:\.\d+)?–\d+(?:\.\d+)?)\]", r'<span class="ci-nowrap">\1&nbsp;[\2]</span>', tok)
        tok = re.sub(r"(\[?\d+(?:\.\d+)?–\d+(?:\.\d+)?\]?)", r'<span class="ci-nowrap">\1</span>', tok)
        parts[idx] = tok
    return "".join(parts)


def postprocess_html(html: str) -> str:
    html = rewrite_relative_links_to_github(html)
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    html = re.sub(r"<p><em>(\*?Source:)", r'<p class="table-footnote"><em>\1', html)
    html = re.sub(r"(<h2>5\. Data &amp; Code Availability</h2>\s*)<p>", r'\1<p class="left-p">', html, count=1)
    html = re.sub(r'(<p class="left-p">.*?</p>\s*)<ul>', r'\1<ul class="data-list">', html, count=1, flags=re.DOTALL)
    html = re.sub(r"(<h2>6\. References</h2>\s*)<ol>", r'\1<ol class="refs-list">', html, count=1)

    idx = [0]
    def repl_tbl(_):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'
    html = re.sub(r"<table>", repl_tbl, html)
    html = re.sub(r"<strong>(Table|Figure)\s+(\d+[^<]*)</strong>", r"<strong>\1&nbsp;\2</strong>", html)
    html = apply_text_node_transforms(html)

    def wrap_short_code(m):
        inner = m.group(1)
        plain = re.sub(r"<[^>]+>", "", inner).replace("\u00a0", "").replace("&nbsp;", "")
        if len(plain) <= 30 and (" " not in plain or re.match(r"^(p\s*=|q\s*=|r\s*=|N\s*=|n\s*=|OR[\s&]|ROR[\s&]|PMID:|NCT)", plain)):
            return f'<code class="nowrap">{inner}</code>'
        return f"<code>{inner}</code>"

    html = re.sub(r"<code>(.*?)</code>", wrap_short_code, html)
    return html


CSS = """
@page {
  size: letter;
  margin: 0.44in 0.46in 0.48in 0.46in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    color: #64748b;
  }
}
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", "Segoe UI", Arial, sans-serif;
  font-size: 7.95pt;
  line-height: 1.30;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 12.0pt;
  line-height: 1.24;
  color: #0f172a;
  margin: 0 0 6pt 0;
  padding-bottom: 5pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 10.0pt;
  color: #0f172a;
  margin: 9pt 0 3.8pt 0;
  padding-bottom: 2pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 8.9pt;
  color: #1e3a8a;
  margin: 7.0pt 0 2.8pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
p { margin: 0 0 4.6pt 0; text-align: justify; hyphens: none; }
p.meta-block { text-align: left; hyphens: none; line-height: 1.38; font-size: 8.0pt; }
p.left-p { text-align: left; hyphens: none; }
p.table-title { margin: 5.8pt 0 2.4pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; }
p.table-footnote { font-size: 6.7pt; line-height: 1.24; color: #334155; text-align: left; hyphens: none; margin: -3.6pt 0 5.8pt 0; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 6pt 0; }
ul, ol { margin: 2pt 0 4.4pt 0; padding-left: 14pt; }
li { margin-bottom: 2.1pt; text-align: justify; hyphens: none; }
ul.data-list li { text-align: left; hyphens: none; font-size: 7.55pt; }
ol.refs-list { font-size: 7.70pt; line-height: 1.40; margin-top: 2.8pt; }
ol.refs-list li { margin-bottom: 2.75pt; text-align: left; hyphens: none; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 6.75pt;
  background: #f1f5f9;
  padding: 0.25pt 1.3pt;
  border-radius: 2pt;
  color: #0f172a;
  overflow-wrap: anywhere;
  hyphens: none;
  -webkit-hyphens: none;
}
code.nowrap { white-space: nowrap; overflow-wrap: normal; hyphens: none; }
span.ci-nowrap { white-space: nowrap; }
a { color: #1d4ed8; text-decoration: none; hyphens: none; }

table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 2.4pt 0 5.4pt 0;
  font-size: 5.95pt;
  line-height: 1.20;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 2.2pt 2.0pt;
  border-top: 1.1pt solid #334155;
  border-bottom: 0.8pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl td {
  padding: 1.9pt 2.0pt;
  border-bottom: 0.5pt solid #cbd5e1;
  vertical-align: top;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl tr { break-inside: avoid; page-break-inside: avoid; }
table.tbl tbody tr:nth-child(even) { background: #f8fafc; }
table.tbl td em { white-space: nowrap; }

/* Table 1: DepMap + PRISM 8 cols */
table.tbl-1 th:nth-child(1) { width: 15.5%; }
table.tbl-1 th:nth-child(2) { width: 14.0%; }
table.tbl-1 th:nth-child(3) { width: 8.5%; text-align: center; }
table.tbl-1 th:nth-child(4) { width: 9.5%; text-align: center; }
table.tbl-1 th:nth-child(5) { width: 10.0%; text-align: center; }
table.tbl-1 th:nth-child(6) { width: 15.5%; text-align: center; }
table.tbl-1 th:nth-child(7) { width: 7.5%; text-align: center; }
table.tbl-1 th:nth-child(8) { width: 19.5%; }
table.tbl-1 td:nth-child(n+3):nth-child(-n+7) { text-align: center; }

/* Table 2: GEO + CellGemma 5 cols */
table.tbl-2 th:nth-child(1) { width: 22.0%; }
table.tbl-2 th:nth-child(2) { width: 21.0%; }
table.tbl-2 th:nth-child(3) { width: 7.5%; text-align: center; }
table.tbl-2 th:nth-child(4) { width: 9.5%; text-align: center; }
table.tbl-2 th:nth-child(5) { width: 40.0%; }
table.tbl-2 td:nth-child(3), table.tbl-2 td:nth-child(4) { text-align: center; }

/* Table 3: FAERS 7 cols */
table.tbl-3 { font-size: 5.85pt; }
table.tbl-3 th:nth-child(1) { width: 11.0%; }
table.tbl-3 th:nth-child(2) { width: 16.0%; }
table.tbl-3 th:nth-child(3) { width: 13.5%; }
table.tbl-3 th:nth-child(4) { width: 13.5%; text-align: center; }
table.tbl-3 th:nth-child(5) { width: 14.5%; text-align: center; }
table.tbl-3 th:nth-child(6) { width: 9.5%; text-align: center; }
table.tbl-3 th:nth-child(7) { width: 22.0%; }
table.tbl-3 td:nth-child(4), table.tbl-3 td:nth-child(5), table.tbl-3 td:nth-child(6) { text-align: center; }

/* Table 4: 18-PDB Structural Atlas 11 cols */
table.tbl-4 { font-size: 5.65pt; }
table.tbl-4 th, table.tbl-4 td { padding: 1.7pt 1.3pt; }
table.tbl-4 th:nth-child(1) { width: 5.2%; }
table.tbl-4 th:nth-child(2) { width: 14.5%; }
table.tbl-4 th:nth-child(3) { width: 14.5%; }
table.tbl-4 th:nth-child(4) { width: 4.8%; text-align: center; }
table.tbl-4 th:nth-child(5) { width: 7.2%; text-align: center; }
table.tbl-4 th:nth-child(6) { width: 7.2%; text-align: center; }
table.tbl-4 th:nth-child(7) { width: 7.2%; text-align: center; }
table.tbl-4 th:nth-child(8) { width: 10.0%; text-align: center; }
table.tbl-4 th:nth-child(9) { width: 9.0%; text-align: center; }
table.tbl-4 th:nth-child(10) { width: 10.4%; text-align: center; }
table.tbl-4 th:nth-child(11) { width: 10.0%; text-align: center; }
table.tbl-4 td:nth-child(n+4) { text-align: center; }

/* Table 5: RDKit TKIs & PROTACs 10 cols */
table.tbl-5 { font-size: 5.65pt; }
table.tbl-5 th, table.tbl-5 td { padding: 1.7pt 1.3pt; }
table.tbl-5 th:nth-child(1) { width: 10.5%; }
table.tbl-5 th:nth-child(2) { width: 16.0%; }
table.tbl-5 th:nth-child(3) { width: 4.0%; text-align: center; }
table.tbl-5 th:nth-child(4) { width: 5.8%; text-align: center; }
table.tbl-5 th:nth-child(5) { width: 4.8%; text-align: center; }
table.tbl-5 th:nth-child(6) { width: 5.8%; text-align: center; }
table.tbl-5 th:nth-child(7) { width: 5.5%; text-align: center; }
table.tbl-5 th:nth-child(8) { width: 10.6%; text-align: center; }
table.tbl-5 th:nth-child(9) { width: 15.0%; }
table.tbl-5 th:nth-child(10) { width: 22.0%; }
table.tbl-5 td:nth-child(n+3):nth-child(-n+8) { text-align: center; }
table.tbl-5 td:nth-child(10) {
  white-space: nowrap;
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 5.58pt;
  letter-spacing: -0.10pt;
}

figure.pub-fig {
  margin: 4.0pt 0 5.4pt 0;
  padding: 3.4pt 4.4pt;
  border: 0.6pt solid #e2e8f0;
  border-radius: 3pt;
  background: #ffffff;
  text-align: center;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.pub-fig img { width: 100%; max-width: 100%; height: auto; display: block; margin: 0 auto 3.0pt auto; }
figure.pub-fig figcaption { font-size: 6.65pt; line-height: 1.23; color: #334155; text-align: left; hyphens: none; }
"""


def find_chrome() -> str:
    for c in CHROME_CANDIDATES:
        if c and Path(c).exists():
            return str(c)
    raise FileNotFoundError("Google Chrome / Chromium not found.")


def main() -> None:
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = markdown.markdown(md_text, extensions=["tables", "fenced_code", "sane_lists"])
    body = inject_figures(body)
    body = postprocess_html(body)
    TMP_HTML.write_text(
        f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8" />'
        f'<meta name="author" content="Jacob M. Bailey" />'
        f"<title>ABL1 Translational Pharmacology Preprint</title><style>{CSS}</style></head>"
        f"<body>{body}</body></html>",
        encoding="utf-8",
    )
    cmd = [
        find_chrome(), "--headless=new", "--disable-gpu", "--no-sandbox",
        "--disable-background-networking", "--disable-component-update",
        "--disable-default-apps", "--disable-sync", "--no-first-run",
        "--disable-extensions", "--no-pdf-header-footer",
        f"--print-to-pdf={PDF_PATH}", TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(res.stdout, res.stderr, file=sys.stderr)
        sys.exit(1)

    import pymupdf
    doc = pymupdf.open(PDF_PATH)
    bad_prefixes = ("file://", "/" + "Users/", "/" + "home/", "/.cache/")
    bad_links: list[str] = []
    total_links = 0
    min_font_size = 999.0
    for pno in range(len(doc)):
        page = doc[pno]
        for lnk in page.get_links():
            uri = lnk.get("uri", "")
            if uri:
                total_links += 1
                if any(bp in uri for bp in bad_prefixes):
                    bad_links.append(f"p.{pno+1}: {uri}")
        for blk in page.get_text("dict").get("blocks", []):
            for ln in blk.get("lines", []):
                for sp in ln.get("spans", []):
                    if sp.get("text", "").strip():
                        min_font_size = min(min_font_size, float(sp["size"]))
    if bad_links:
        doc.close()
        raise RuntimeError(f"PDF link hygiene FAILED ({len(bad_links)} local URIs): {bad_links[:5]}")
    if min_font_size < 5.5:
        doc.close()
        raise RuntimeError(f"PDF font floor FAILED: min text span = {min_font_size:.2f} pt < 5.5 pt")

    doc.set_metadata(
        {
            "title": PAPER_TITLE,
            "author": "Jacob M. Bailey (ORCID: 0009-0000-6433-5772)",
            "subject": "Dual-Pocket Translational Pharmacology of Oncogenic ABL1 / BCR-ABL1 (ENSG00000097007)",
            "keywords": "ABL1, BCR-ABL1, CML, asciminib, ponatinib, dasatinib, nilotinib, bosutinib, imatinib, DepMap, PRISM, GEO RNA-seq, FDA FAERS, T315I, myristoyl pocket, PROTAC",
        }
    )
    n_pages = len(doc)
    tmp_out = PDF_PATH.with_suffix(".tmp.pdf")
    doc.save(tmp_out, deflate=True, garbage=3)
    doc.close()
    tmp_out.replace(PDF_PATH)
    print(
        f"[PDF Build] Compiled {PDF_PATH.name} ({n_pages} pages, {PDF_PATH.stat().st_size:,} bytes, "
        f"{total_links} HTTPS links verified, 0 local URIs, min PDF text span = {min_font_size:.2f} pt)."
    )


if __name__ == "__main__":
    main()
