# ABL1 (BCR–ABL1) Translational Pharmacology

Not yet passed internal AI review.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24943881.svg)](https://doi.org/10.5281/zenodo.24943881)
[![Source and artifact checks](https://github.com/jmbailey-bio/ABL1/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/ABL1/actions/workflows/verify.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Dual-Pocket Translational Pharmacology of Oncogenic *ABL1*: Genomics, Transcriptomics, Stratified Pharmacovigilance, and Structure-Guided Degrader Design**

- **Author:** Jacob M. Bailey (`Independent Researcher`, ORCID: [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))
- **DOI:** [10.5281/zenodo.24943881](https://doi.org/10.5281/zenodo.24943881)
- **Preprint:** [ABL1_Translational_Pharmacology_Preprint.pdf](ABL1_Translational_Pharmacology_Preprint.pdf) | [ABL1_Translational_Pharmacology_Preprint.md](ABL1_Translational_Pharmacology_Preprint.md)
- **Target:** *ABL1* / BCR–ABL1 (`ENSG00000097007`, UniProt `P00519`, RefSeq `NM_005157.6`)

## Key Findings

1. **Broad DepMap `24Q4` Breakpoint Positive Control & PRISM `24Q2` Selectivity (`depmap_abl1_analysis.py`):**
   - Unlike ectodomain-deleted RTKs (*TPM3*–*NTRK1* `0/9` retained), **9/9 (`100%`)** Avana (`4/4`) and KY (`5/5`) *ABL1* guides (Fisher *p* = `4.11 × 10⁻⁵`), and **13/13** spacers including four Humagne spacers across two dual-guide constructs (*p* = `2.01 × 10⁻⁶`), cut strictly downstream of the `a2` junction (`chr9:130,854,064:+`). *BCR* Avana/KY guides drop from `9/9` in p210 to `6/9` in p190 (exact paired McNemar *p* = `0.25`, `3` discordant guides).
   - Across `1,129` patient-deduplicated DepMap `24Q4` donors (collapsing duplicate `PT-y8u0p3` linking `K-562` and `P2UR/K-562`), `8/9` (`88.9%`) screened *BCR*–*ABL1*+ CML donors score `< -0.5` (median `-1.4800`, *q* = `2.73 × 10⁻⁴`), coupled with *BCR* (pan *r* = `0.5221`, *q* = `1.77 × 10⁻⁷⁸`; dependent CML median `-1.3613`), *GAB2*, *STAT5B*, *GRB2*, and *SOS1*, with `HAP1` (`+0.0233`) as a bypass control.
   - Broad PRISM `24Q2` (`2.5 µM` preaggregated matrix) shows selective CML viability reduction for **asciminib** (`REP.1M` CML median `-1.7241`, *q* = `1.39 × 10⁻⁷`; `9.46%` of `856` all non-fusion / `9.64%` of `757` annotated solid `< -1.0`; *NUP214*–*ABL1* `ALL-SIL` `-2.91`), while transparently flagging the `REP.1M` vs. `REP.PRIMARY` cross-screen shift (`imatinib` `24.55%` annotated solid in `REP.PRIMARY` vs. `3.12%` all non-fusion [`7.9`-fold] and `2.76%` annotated solid [`8.9`-fold] in `REP.1M`) alongside `72.64–100%` solid-tumor viability drops for dasatinib, ponatinib, and rebastinib.
2. **Seven-Cohort Human NCBI GEO Bulk RNA-Seq Atlas & `CellGemma` Calibration (`geo_abl1_rnaseq_audit.py`):**
   - Uniform reanalysis across `11` primary contrasts plus biological-model weighting and within-batch paired sensitivity confirms STAT5 collapse under imatinib (`GSE321679`, `GSE275701`), T315I imatinib resistance (`0` DEGs) rescued by *BCR*–*ABL1* Cas13b knockdown (`5,242` Welch / `3,793` within-batch paired DEGs), Ph+ ALL ponatinib response (`GSE279594`: `0` global FDR DEGs when collapsed to `n = 4` independent biological models vs. `1,930` in the `5`-pair sensitivity, retaining panel-FDR *DUSP6* `-3.42` and *MYC* `-1.40`), and `0` global FDR DEGs in `n = 3` (`df = 2`) primary CML CD34+ stem/progenitor cohorts (`GSE218183`, `GSE198576`).
   - Verbatim calibration of five archived `CellGemma` K-562 runs reveals premature `ponatinib` truncation (`213` tokens, dangling `+`, `1` conflict `GSDMD`), an *ABL1* KO `9×` `-LY6G6C` repetition (`27` duplicates), and **0/132** FDR-significant empirical overlaps (min *q* = `0.226`).
3. **27-Quarter Primary FDA FAERS (`2020Q1–2026Q3`, `N = 9,779,939`) & DailyMed SPL Audit (`faers_abl1_analysis.py`):**
   - Exact `60,429` FDA-deleted cases purged from `9,840,368` → `N = 9,779,939` surviving cases with strict per-`(PRIMARYID, PS DRUG_SEQ)` competing-diagnosis exclusion: `30,050` pure CML (`151` mixed-indication reports excluded; `30,201` inclusive sensitivity), `19,097` contemporaneous `2022–2026Q3`, `17,188` monotherapy, `1,134` pure explicit Ph+ ALL (`15` mixed reports excluded; `0` overlap with CML), and `17,860` secondary broad-ALL sensitivity across `15` MedDRA clusters.
   - **Asciminib** (`SCEMBLIX` v13 `§5.2`, `§5.3`, `§5.5`) shows the highest composite pancreatitis/lipase ROR (`4.97`), splitting evenly (`45`/`45`) into clinical pancreatitis codes (`ROR = 3.09`, `q = 1.86 × 10⁻⁹`) and isolated lipase/amylase laboratory-code elevations (`ROR = 11.32`, `q = 2.49 × 10⁻²⁶`), while showing lower disjoint AOE vs. nilotinib (`OR = 0.288`), pleural effusion vs. dasatinib (`OR = 0.185`, `81%` lower odds; `SPRYCEL` v50 `§5.3`/`§5.5`), hypertension vs. ponatinib (`OR = 0.415`), and diarrhea vs. bosutinib (`OR = 0.135`). Explicit Ph+ ALL disjoint asciminib vs. dasatinib pancreatitis is sparse and FDR-null (`1/14` vs. `0/161`, corrected `OR = 35.89`, *p* = `0.080`, *q* = `0.141`).
   - Observational DDI screening flags **ponatinib + CYP3A4i → hepatotoxicity** (`OR = 3.10`, *q* = `0.012`; `2/11` `THER`-evaluable, `10/11` co-reported with triazole antifungals) and **dasatinib + PPI/H2 → treatment failure** (`OR = 2.01`, *q* = `0.0049`; `0/33` `THER`-evaluable; overlapping negative control dasatinib + levothyroxine `OR = 1.75`, *q* = `0.074`) versus underpowered **asciminib + PPI/H2** (`4/74`, `OR = 0.53`, *q* = `0.56`, `0/1` `THER` overlap).
4. **19-Crystal Dual-Pocket Biological-Assembly Atlas & Surface-Lysine Asymmetry (`pdb_abl1_structure_sasa.py`):**
   - Covers `15` human (`P00519`) and `4` murine (`P00520`: `1OPK` engineered `D363N` autoinhibited SH3–SH2–KD construct `64–512`, `261/263` [`99.2%`]; `3K5V` `261/262` [`99.6%`]; `3OXZ` `247/248` [`99.6%`]; `3IK3` `255/257` [`99.2%`]) crystals using explicit `gemmi.make_assembly` Biological Assembly 1 vs. strictly external crystallographic lattice ablation, plus `8SSN` Assembly 2 (Chain B) and `4WA9`/`6NPE`/`2V7A` assembly audits (`abl1_pdb_assembly_audit.csv`).
   - Quantifies dual-pocket separation (`19.66–22.16 Å` native co-ligands; `7N9G` native myristoyl-hotspot contact `2.80 Å` vs. `0.46 Å` cross-crystal clash with `5MO4` bent-αI `I502`), heavy external lattice burial on `8SSN` asciminib (`-73.25 Å²`), and structure-specific proximal surface-lysine asymmetry (`1–4` myristoyl lysines across `5MO4`/`8SSN` Chain A [`1`, `K467`], `8SSN` Asm2 Chain B [`2`, `3 ≤ 30 Å`], and autoinhibited SH3–SH2–KD construct `1OPK` [`4`: `K512`, `K508`, `K404`, `K467`] vs. `6–9` within `10–25 Å` around Type II ATP exits `3IK3`, `3CS9`, `3QRI`, `3QRJ`, `2HYY`).
5. **Offline RDKit Validation & Six Dual-Pocket PROTAC Blueprints (`validate_abl1_protacs_rdkit.py`):**
   - `14/14` automated RDKit unit and negative-control tests pass across `8` clinical/tool TKIs, `GMB-475`/`SIAIS178`, authentic `(S,2S,4R)`-VH032 (`CID 77232228`), and `6` untested computational blueprints (`ABL1-DEG-1..6`; AbbVie MPS `20.70–31.78`), transparently detailing IMiD neosubstrate, wild-type c-ABL1/ABL2 toxicity, CRBN vs. VHL BCR–ABL1 precedent, pan-kinome warhead liabilities vs. relcobatinib (`9YUB`/`ELVN-001`), and absence of an experimental `ABL1–T3X` crystal.

## Reproducibility

Place primary Broad DepMap `24Q4` and PRISM `24Q2` CSVs in `.cache/depmap/`, FDA FAERS `2020Q1–2026Q3` ASCII QDE ZIPs in `.cache/faers_zips/`, and the Open Targets `26.12` snapshot in `.cache/opentargets_abl1_full.json` (SHA-256 `e6e15a1ce2cf838000226d9456defc6f8a157d57d3b0b5d959a396aa56f341d6`; if absent online, `depmap_abl1_analysis.py` queries the public Open Targets GraphQL API and fails loudly if unreachable — note the public endpoint release may lag the `26.12` snapshot). All UCSC RefSeq, GEO, DailyMed SPL XML, and RCSB mmCIF files auto-cache in `.cache/`, and every script replays `100%` offline once cached:

```bash
python3 depmap_abl1_analysis.py
python3 geo_abl1_rnaseq_audit.py
python3 faers_abl1_analysis.py
python3 pdb_abl1_structure_sasa.py
python3 validate_abl1_protacs_rdkit.py
python3 make_abl1_figures.py
python3 build_pdf.py
```
