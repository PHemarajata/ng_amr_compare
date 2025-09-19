# Neisseria gonorrhoeae Workflow Comparator
**NF (Neissflow) vs TP/PW (TheiaProk + Pathogenwatch)**

This project provides a single script to merge and compare results from two NG workflows:

- **NF**: final aggregated report from Neissflow (`complete_final_report.tsv`).
- **TP/PW**: full TheiaProk table exported from Terra (first column is `entity:*_id`), plus an optional **AMRsearch/Pathogenwatch JSON ZIP** built from the TP column **`amr_search_results`** (see below).

Outputs are a TSV and an XLSX with side-by-side **AMR calls**, **NG typing (NG-MAST/NG-STAR)**, and focused **QC** (Depth of coverage, Percent coverage, BUSCO, N50). Unrelated or inaccessible columns (e.g., `gs://…`, docker/image/registry, and a hard deny-list) are removed.

---

## 1) Environment (venv + pip)

```bash
python3 -m venv venv-ng
source venv-ng/bin/activate
python -m pip install --upgrade pip
pip install pandas xlsxwriter tomli
```
> `tomli` allows reading TOML on Python < 3.11 (safe to install on 3.11+).

---

## 2) Required files (place **in the same folder** as the script)

- `ng_workflow_compare.py`  *(the script)*
- **NF**: `complete_final_report.tsv` *(Neissflow final aggregated report)*
- **TP export**: the full TheiaProk TSV from Terra (first column is `entity:*_id`)
  - You can reuse this same TSV as the **FASTQ manifest** input.
- **PW JSON ZIP (recommended)**: built from TP’s `amr_search_results` column (see §3)
- **Rule files (“databases”)**:
  - `485.toml` *(required; canonical rules/mechanisms for NF/PW evaluation)*
  - `pw_rules.toml` *(optional; aliases/shims to improve matching)*

---

## 3) Building the PW JSON ZIP from TheiaProk (Terra)

Your TP table includes a column **`amr_search_results`** with one PW JSON per sample.
Create a ZIP of that column using the **Zip_Column_Content_PHB** WDL:
- Workflow: `Zip_Column_Content_PHB`
- Repo: https://github.com/theiagen/public_health_bioinformatics/blob/v3.1.1/workflows/utilities/file_handling/wf_zip_column.wdl
- Column name to zip: **`amr_search_results`**
- Resulting file (e.g. `AMR_search_JSON.zip`) will be used as `--pathogenwatch-zip`

> The script prefers PW’s **per-drug `resistanceProfile`** when the ZIP is provided.
> Without it, NF evidence is still evaluated against `485.toml` and compared.

---

## 4) How to run

### With PW JSON (recommended)
```bash
python3 ng_workflow_compare.py   --neissflow-tsv complete_final_report.tsv   --theiaprok-tsv NG_Bangrak_250909.tsv   --fastq-tsv   NG_Bangrak_250909.tsv   --pathogenwatch-zip AMR_search_JSON.zip   --pw-rules-toml pw_rules.toml   --config-toml  485.toml   --out-xlsx NG_compare.xlsx   --out-tsv  NG_compare.tsv   --verbose
```

### Without PW JSON
```bash
python3 ng_workflow_compare.py   --neissflow-tsv complete_final_report.tsv   --theiaprok-tsv NG_Bangrak_250909.tsv   --fastq-tsv   NG_Bangrak_250909.tsv   --config-toml 485.toml   --out-xlsx NG_compare.xlsx   --out-tsv  NG_compare.tsv   --verbose
```

---

## 5) What the script does

- **Sample ID handling (Terra-aware):** detects `entity:*_id`, normalizes to `Sample_ID`, and builds `sample_key` for robust joins.
- **TP pruning:** keeps NG typing (NG-MAST/NG-STAR/MLST) and QC limited to **Depth**, **Percent coverage**, **BUSCO**, **N50**; drops empties, `gs://…`, docker/image/registry, and a long hard-exclude list.
- **PW parsing (if provided):** reads **`resistanceProfile`** per drug and creates
  - `PW_AMR_*` (R when PW says RESISTANT), `PW_State_*`, `PW_Evidence_*` (determinants), `PW_Rules_*` (rule triggers).
- **NF evidence:** extracts elements from NF (gyrA, parC, rpsJ, 23S; penA, ponA1; porB; mtrR promoter) and evaluates against **`485.toml`** → `NF_AMR_*`, `NF_State_*`, `NF_Evidence_*`.
- **AMR comparison:** per drug (AZM, CRO, CFM, CIP, PEN, SMX, SPT, TCY) → `Concordance_*` + concise `Evidence_*`.
  - **Cephalosporins (CRO/CFM):** if PW doesn’t call **RESISTANT**, but ESC-relevant elements exist (e.g., penA mosaic/A501*, porB G120/A121, mtrR promoter), the PW state is **“POTENTIAL DECREASED S (SEE EVIDENCE)”** (never forced to R).
- **Output order:** `Sample_ID` → NG-MAST/NG-STAR → per-drug blocks (PW_State, NF_State, Concordance, PW_Rules, Evidence) → other typing → QC.
- **Outputs:** `NG_compare.tsv` and `NG_compare.xlsx` (auto-filter, frozen header, `Concordance = N/A` greyed).

---

## 6) Troubleshooting

- **No `sample_id` column**: OK. The script auto-detects Terra-style `entity:*_id`. Use `--verbose` to see which column was chosen.
- **PW columns empty**: Check `--pathogenwatch-zip` points to the ZIP made from `amr_search_results`.
- **CRO/CFM look alarming**: The script only sets **R** if PW says **RESISTANT**. Otherwise it uses the cautious **“POTENTIAL DECREASED S (SEE EVIDENCE)”** when ESC markers exist.
- **Too many irrelevant columns**: A deny-list and automatic rules remove docker, `gs://`, and unrelated tools. Ask to extend the deny-list if needed.

---

## 7) Acknowledgements

- PW rules interpretation follows your canonical **`485.toml`** plus optional aliases in **`pw_rules.toml`**.
- The `Zip_Column_Content_PHB` utility belongs to the theiagen/public_health_bioinformatics project.
