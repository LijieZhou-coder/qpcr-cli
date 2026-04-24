# Reporting Contract (Excel/Plot Preparation)

This document defines what export/report layers may consume and how to gate significance annotation.

## 0) Workbook Scope

`analysis_workbook.xlsx` is an intermediate artifact.

- It does not replace analysis decision truth.
- It must not redefine eligibility.

## 1) Single Source of Annotation Permission

For stars/p-values/significance annotations, use only:

- `comparison_decisions.allow_significance_annotation`

Do **not** infer permission from:

- `stats_results` row presence
- p-value null/non-null
- `significance_label`
- Prism-ready sheets

## 2) Eligible vs Blocked Surfaces

Eligible inferential outputs:

- `eligible_relative_expression_records`
- `eligible_group_summary_records`
- `eligible_stats_results`

Blocked/audit outputs:

- `blocked_target_audit_rows`
- `blocked_comparison_audit_rows`
- `blocked_comparison_stats_rows` (supplementary blocked detail only)

Decision outputs:

- `project_decision`
- `target_decisions`
- `comparison_decisions`

## 3) stats_results Semantics

`stats_results` (from `eligible_stats_results`) contains eligible inferential estimates only.

- It is not a permission table.
- It should be combined with `comparison_decisions` for annotation behavior.

## 4) Plotting Rules

Bars/error bars:

- may be rendered from eligible summary data when target-level context is eligible.

Significance annotations:

- allowed only when matching comparison decision has `allow_significance_annotation = true`.
- suppressed otherwise, even if summary bars exist.

## 5) Prism-ready Constraints

`prism_<calibrator_group>` sheets are convenience exports.

- They are never an authority for statistical eligibility.
- They must not drive significance annotation decisions.
- Use `comparison_decisions` + `stats_results` + audit surfaces together.

## 6) Required Invariants

- Main outputs never include blocked targets/comparisons.
- Comparison-blocked contexts are visible in decision and blocked audit/detail outputs.
- `blocked_comparison_stats` is supplementary blocked detail, not eligible inferential output.
- CLI exit semantics remain unchanged:
  - project-blocked only -> failure
  - target/comparison blocked with remaining eligible contexts -> success with warnings
