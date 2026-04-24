# Analysis Contract (Developer-Facing)

This document defines the stable decision-first analysis contract.

## 1) Data Flow (Decision-First)

Pipeline order:

1. canonical records
2. technical replicate summary
3. reference components and reference baseline
4. deltaCt
5. deltaDeltaCt expansion by calibrator
6. relative expression records
7. target-level eligibility decisions
8. comparison-level eligibility decisions
9. eligible result projection (group summary + stats)
10. blocked audit/detail projection

The analysis math is unchanged:

- technical replicates summarized first
- deltaCt / deltaDeltaCt / 2^-deltaDeltaCt unchanged
- statistical space remains `delta_ct`
- biological replicate policy remains `explicit_only`

## 2) Decision Layer vs Result Layer

Decision layer (truth for eligibility):

- `project_decision`
- `target_decisions`
- `comparison_decisions`

Result layer (eligible numeric outputs):

- `eligible_relative_expression_records`
- `eligible_group_summary_records`
- `eligible_stats_results`

`comparison_decisions` is the single source of truth for significance annotation eligibility.

## 3) Comparison Decision Contract

Each comparison decision carries:

- comparison identity (`target_gene`, `calibrator_group`, `comparison`, `control_group`, `treatment_group`)
- decision state (`status`, `comparison_status`)
- eligibility booleans (`allow_significance_annotation`, `eligible_for_stats_results`, `allow_stats_export`)
- blocking provenance (`blocking_reason_codes`, `blocking_reason_text`, `blocked_stage`, `decision_source`)

Required invariant:

- stars/p-value annotation permission comes only from `comparison_decisions.allow_significance_annotation`

## 4) stats_results Contract

`eligible_stats_results` is an inferential result table for eligible comparisons only.

- It is **not** an annotation-permission table.
- It must not be used as a proxy for annotation permission.
- Export/report layers must not infer permission from:
  - row presence in `stats_results`
  - p-value null/non-null
  - `significance_label`

`blocked_comparison_stats_rows` is a transitional blocked-detail surface for audit/debug convenience.
It is not a permission authority.

## 5) Gate Boundaries

### Project gate

Global interpretability failures only.  
Only project gate may force CLI failure (`exit code 1`).

### Target gate

Minimal blocking unit: `target_gene x calibrator_group`.  
Used only when target-level main interpretation is invalid.

### Comparison gate

Used for "summary exists, stats invalid" contexts.

Comparison-blocked rows:

- must be excluded from `eligible_stats_results`
- must appear in `comparison_decisions` with:
  - `allow_significance_annotation = false`
  - `eligible_for_stats_results = false`
- must appear in blocked comparison audit/detail surfaces

## 6) Downstream Contract Rules

Downstream reporting/export layers must:

- consume decision truth from `comparison_decisions`
- consume inferential estimates from `eligible_stats_results`
- never infer significance eligibility from result tables
- treat `template_audit_long` and `prism_<calibrator_group>` sheets as derived exports only

## 7) Non-Goals

This contract does not define:

- full Excel template styling
- plotting aesthetics
- advanced statistical model extensions
