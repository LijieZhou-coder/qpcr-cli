# qPCR CLI SOP (Lab Internal Use)

## 1) Purpose and Scope

This SOP defines the practical workflow for running this qPCR CLI on another computer (especially WSL/Linux) in a reproducible way.

- Use `README.md` for project overview and quick command reference.
- Use this SOP for actual setup, execution, and result handoff rules.

## 2) Environment Setup (Recommended: Miniconda on WSL)

Conda is recommended for environment isolation, but not mandatory.

```bash
# 1) create isolated environment (example name)
conda create -n qpcr-cli python=3.11 -y

# 2) activate
conda activate qpcr-cli

# 3) upgrade pip
python -m pip install --upgrade pip

# 4) install project from local clone
python -m pip install -e ".[dev]"

# 5) verify CLI
qpcr --help
```

If `qpcr` is not found immediately, run:

```bash
python -m qpcr_cli.cli --help
```

## 3) Start from YAML Templates

Always start from these templates:

- `templates/project_template.yaml`
- `templates/analysis_template.yaml`

Recommended steps:

1. Copy both templates to your working location.
2. Edit project config:
   - input file paths
   - column mappings (`ct/cq/cp` exactly one)
   - naming patterns (especially `bio_replicate_pattern`)
3. Edit analysis config:
   - `reference_genes`
   - `calibrator_groups`
   - `statistical_control_group`
   - `normalization_mode`
4. Run analysis:

```bash
qpcr analyze-project path/to/project.yaml --analysis-config path/to/analysis.yaml --output out/analysis
```

## 4) Key Output Files (by Purpose)

Primary result inspection:

- `relative_expression.csv`: eligible biological replicate-level expression rows.
- `group_summary.csv`: eligible group-level summary (plot/table-level aggregate).

Statistical interpretation check:

- `stats_results.csv`: eligible inferential statistics only.
- `comparison_decisions.csv`: significance-annotation permission truth table.
- `blocked_comparison_stats.csv`: blocked-for-stats details.

QC/audit traceability:

- `analysis_workbook.xlsx`: integrated workbook (raw/summary/audit/prism sheets).
- `audit_log` (sheet inside workbook): unified blocked/issues overview.
- `analysis_issues.jsonl`: structured issues.
- `analysis_metadata.yaml`: run metadata/provenance.

## 5) GraphPad Prism Export (Important)

For GraphPad Prism copy/paste, use Prism-ready data from:

- `analysis_workbook.xlsx` -> `prism_<calibrator_group>` sheet(s)

Do **not** manually rebuild Prism input tables by hand.

Copy the Prism-ready table block into Prism Column or Grouped table, then finalize figure layout in Prism.

Statistical annotation rule (strict):

- Any manual star (`*`) annotation in Prism must follow `stats_results.csv`, `comparison_decisions.csv`, and blocked/QC outputs such as `blocked_comparison_stats.csv`, `blocked_comparison_audit.csv`, `blocked_target_audit.csv`, plus the `audit_log` sheet in `analysis_workbook.xlsx`.
- Never add stars only from Prism re-computed p-values.

If your analysis config contains multiple calibrator groups, choose the `prism_<calibrator_group>` sheet that matches the current plotting context.

Note on file naming:

- I checked this repository and did **not** find a default `prism_ready_wide.csv` export in the current CLI outputs.
- Prism-ready export is currently provided through workbook Prism sheets.

## 6) Interpretation Guardrails / Common Mistakes

- Do not bypass template YAMLs and run from ad hoc configs.
- Do not manually reassemble Prism input from mixed files.
- Do not treat Prism-side re-analysis as final statistical truth.
- Before sharing any figure, cross-check:
  - `stats_results.csv`
  - `comparison_decisions.csv`
  - `blocked_comparison_audit.csv` and `blocked_target_audit.csv`
  - `analysis_workbook.xlsx` -> `audit_log` sheet.
- If a comparison is blocked, do not add significance markers for it.
