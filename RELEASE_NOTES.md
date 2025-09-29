# Neisseria gonorrhoeae Workflow Comparator – Release Notes

**Tag:** v0.1.0  
**Date:** 2025-09-29

## Highlights
- Side-by-side comparison of **Neissflow (NF)** vs **TheiaProk/Pathogenwatch (TP/PW)** for *N. gonorrhoeae*.
- AMR state derivation:
  - **PW**: reads per-drug `resistanceProfile` when PW JSON ZIP is provided (zipped from TP `amr_search_results` via Zip_Column_Content_PHB).
  - **NF**: parses evidence and evaluates with canonical **`485.toml`**.
- Careful handling for **CRO/CFM** (cephalosporins):
  - If PW doesn’t call **RESISTANT**, but ESC-relevant markers exist, show **“POTENTIAL DECREASED S (SEE EVIDENCE)”** (do not force R).
- NG typing surfaced first (NG-MAST/NG-STAR), then per-drug blocks:
  - `PW_State_*`, `NF_State_*`, `Concordance_*`, `PW_Rules_*`, `Evidence_*`.
- QC columns limited to: **Depth of coverage**, **Percent coverage**, **BUSCO**, **N50**.
- Terra ID support: auto-detect `entity:*_id` → `Sample_ID` and `sample_key`.
- Strong pruning: drop empty-only columns, `gs://…`, docker/image/registry, and a hard deny-list.

## Inputs
- **NF**: `complete_final_report.tsv` (Neissflow final aggregated report)
- **TP**: full TheiaProk TSV export (first column `entity:*_id`) — can also serve as FASTQ manifest
- **PW JSON ZIP (recommended)**: ZIP of TP column **`amr_search_results`** via `Zip_Column_Content_PHB`
- **Rules**: `485.toml` (required), `pw_rules.toml` (optional)

## Outputs
- `NG_compare.tsv` and `NG_compare.xlsx` (auto-filtered; header frozen; `Concordance=N/A` greyed)

## Install
```bash
python3 -m venv venv-ng
source venv-ng/bin/activate
python -m pip install --upgrade pip
pip install pandas xlsxwriter tomli
```

## Run (with PW JSON)
```bash
python3 ng_workflow_compare.py   --neissflow-tsv complete_final_report.tsv   --theiaprok-tsv NG_Bangrak_250909.tsv   --fastq-tsv   NG_Bangrak_250909.tsv   --pathogenwatch-zip AMR_search_JSON.zip   --pw-rules-toml pw_rules.toml   --config-toml  485.toml   --out-xlsx NG_compare.xlsx   --out-tsv  NG_compare.tsv   --verbose
```

## Notes
- Keep private rule files (e.g., `485.toml`) out of public repos unless approved.
- Ensure `gh` is authenticated before using the release script.
