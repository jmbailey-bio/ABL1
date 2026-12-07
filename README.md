# ABL1 (BCR–ABL1) Translational Pharmacology

[![Verified Reproducible](https://github.com/jmbailey-bio/ABL1/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/ABL1/actions/workflows/verify.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Dual-Pocket Translational Pharmacology of Oncogenic *ABL1*: Genomics, Transcriptomics, Stratified Pharmacovigilance, and Structure-Guided Degrader Design**

- **Author:** Jacob M. Bailey (`Independent Researcher`, ORCID: [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))
- **Preprint:** [ABL1_Translational_Pharmacology_Preprint.pdf](ABL1_Translational_Pharmacology_Preprint.pdf) | [ABL1_Translational_Pharmacology_Preprint.md](ABL1_Translational_Pharmacology_Preprint.md)
- **Target:** *ABL1* / BCR–ABL1 (`ENSG00000097007`, UniProt `P00519`, RefSeq `NM_005157.6`)

## Key Findings

1. **Broad DepMap `24Q4` Breakpoint Positive Control & PRISM `24Q2` Selectivity (`depmap_abl1_analysis.py`):**
   - Unlike ectodomain-deleted RTKs (*TPM3*–*NTRK1* `0/9` retained), **13/13 (`100%`)** Avana (`4/4`), KY (`5/5`), and Humagne (`4/4`) *ABL1* sgRNAs map strictly downstream of the canonical `a2` junction (`chr9:130,854,064:+`) inside retained SH3–SH2–SH1 kinase exons (Fisher *p* = `4.11 × 10⁻⁵`).
   - Across `1,129` patient-deduplicated DepMap `24Q4` donors (collapsing duplicate `PT-y8u0p3` linking `K-562` and `P2UR/K-562`), `8/9` (`88.9%`) screened *BCR*–*ABL1*+ CML donors score `< -0.5` (median `-1.4800`, *q* = `2.73 × 10⁻⁴`), tightly coupled with *BCR* (*r* = `0.5221`, *q* = `1.77 × 10⁻⁷⁸`), *GAB2*, *STAT5B*, *GRB2*, and *SOS1*, while `HAP1` (`+0.0233`) acts as an established bypass control.
   - Broad PRISM `24Q2` confirms allosteric selectivity for **asciminib** (CML median `-1.7241`, *q* = `1.39 × 10⁻⁷`; `9.46%` non-fusion `< -1.0`; kills *NUP214*–*ABL1* `ALL-SIL` at `-2.91`) and **GNF-2** (`0.36%`), versus `72.64–100%` solid-tumor off-target killing for dasatinib, ponatinib, and rebastinib.
2. **Seven-Cohort Human NCBI GEO Bulk RNA-Seq Atlas & `CellGemma` Calibration (`geo_abl1_rnaseq_audit.py`):**
   - Full-library CPM/voom analysis across `11` contrasts confirms STAT5-axis collapse under imatinib (`GSE321679`, `GSE275701`), complete *T315I* imatinib resistance (`0` DEGs) rescued by *BCR*–*ABL1* Cas13b knockdown (`5,242` DEGs), Ph+ ALL ponatinib response (`GSE279594`), and transcriptional quiescence in primary CML CD34+ LSCs (`GSE218183`, `GSE198576`: `0` global FDR DEGs).
   - Verbatim calibration of five archived `CellGemma` K-562 runs reveals premature `ponatinib` truncation (`213` tokens, dangling `+`), an *ABL1* KO `9×` `-LY6G6C` hallucination loop, and **0/132** FDR-significant empirical overlaps (min *q* = `0.226`).
3. **27-Quarter Primary FDA FAERS (`2020Q1–2026Q3`, `N = 9,779,939`) & DailyMed SPL Audit (`faers_abl1_analysis.py`):**
   - Exact `60,429` FDA-deleted cases purged from `9,840,368` → `N = 9,779,939` surviving cases (`30,201` PS-linked CML, `19,240` contemporaneous `2022–2026Q3`, `17,218` monotherapy, `17,964` Ph+ ALL).
   - **Asciminib** (`SCEMBLIX` v13) shows the highest pancreatitis/lipase ROR (`4.94`, *q* = `1.02 × 10⁻²⁸`) while exhibiting lower disjoint AOE vs. nilotinib (`OR = 0.291`), pleural effusion vs. dasatinib (`OR = 0.185`), hypertension vs. ponatinib (`OR = 0.408`), and diarrhea vs. bosutinib (`OR = 0.135`).
   - DDI screening confirms **ponatinib + CYP3A4i → hepatotoxicity** (`OR = 3.49`, *q* = `0.0026`) and **dasatinib + PPI → treatment failure** (`OR = 2.00`, *q* = `0.0044`) versus pH-independent **asciminib + PPI** (`OR = 0.53`, *q* = `0.56`); `9/10` Statin/Levothyroxine negative controls remain FDR-null (`1` marginal bosutinib + Statin diarrhea signal flagging residual polypharmacy confounding).
4. **18-Crystal Dual-Pocket Atlas & Myristoyl Lysine Scarcity Paradox (`pdb_abl1_structure_sasa.py`):**
   - Sixteen-coordinate Kabsch alignment across `15` human (`P00519`) and `3` murine (`P00520`, `99.6%` kinase identity) crystals confirms `>22 Å` pocket orthogonality, Modi–Dunbrack DFG-out/DFG-in asciminib binding (`5MO4`/`8SSN`), dynamic `gemmi` lattice burial up to `-73.25 Å²` (`8SSN` asciminib) and `-116.16 Å²` (`3UE4 K454`), and a **Myristoyl-Pocket Surface-Lysine Scarcity Paradox**: only `1` observed surface lysine (`K467`) lies within `30 Å` of asciminib's `O23` exit versus `6–9` within `10–25 Å` of Type II ATP exits.
5. **Offline RDKit Validation & Six Dual-Pocket PROTAC Blueprints (`validate_abl1_protacs_rdkit.py`):**
   - `14/14` automated RDKit unit and negative-control tests pass across `8` clinical/tool TKIs, `GMB-475`/`SIAIS178`, authentic `(S,2S,4R)`-VH032 (`CID 77232228`), and `6` untested computational blueprints (`ABL1-DEG-1..6`) spanning allosteric STAMP (`BasN = 0`) and T315I + myristoyl-mutant rescue ATP (`BasN = 1`) series.

## Reproducibility

Place primary Broad DepMap `24Q4` and PRISM `24Q2` CSVs in `.cache/depmap/` and FDA FAERS `2020Q1–2026Q3` ASCII QDE ZIPs in `.cache/faers_zips/` (all UCSC RefSeq, GEO, DailyMed SPL XML, and RCSB mmCIF files auto-cache in `.cache/`, and every script replays 100% offline once cached):

```bash
python3 depmap_abl1_analysis.py
python3 geo_abl1_rnaseq_audit.py
python3 faers_abl1_analysis.py
python3 pdb_abl1_structure_sasa.py
python3 validate_abl1_protacs_rdkit.py
python3 make_abl1_figures.py
python3 build_pdf.py
```
