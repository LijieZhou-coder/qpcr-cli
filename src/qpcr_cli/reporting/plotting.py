"""Basic plotting exports constrained by decision-first analysis contracts."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import matplotlib
import pandas as pd
import seaborn as sns

from qpcr_cli.analysis.models import (
    AnalysisRunResult,
    ComparisonEligibilityDecision,
    GroupSummaryRecord,
    StatsResultRecord,
)


@dataclass(frozen=True)
class PlannedAnnotation:
    """Significance annotation plan for one comparison on one plot."""

    comparison: str
    control_group: str
    treatment_group: str
    label: str


@dataclass(frozen=True)
class PlotPlan:
    """Plot plan for one target_gene x calibrator_group figure."""

    target_gene: str
    calibrator_group: str
    group_order: list[str]
    summary_rows: list[GroupSummaryRecord]
    annotations: list[PlannedAnnotation]
    replicate_points: list[PlannedReplicatePoint]
    blocked_comparisons: list[str]
    skipped_allowed_without_stats: list[str]


@dataclass(frozen=True)
class PlotExportResult:
    """Result of writing plot files and plot manifest."""

    plot_files: list[Path]
    manifest_path: Path
    plans: list[PlotPlan]


@dataclass(frozen=True)
class PlannedReplicatePoint:
    """Biological replicate point prepared for overlay rendering."""

    sample_group: str
    fold_change: float
    sample_id: str
    bio_replicate: str | None


def build_plot_plans(analysis_result: AnalysisRunResult) -> list[PlotPlan]:
    """Build plotting plans using decision layer for annotation permissions."""
    summary_rows = analysis_result.eligible_group_summary_records
    if not summary_rows:
        return []

    summary_by_key: dict[tuple[str, str], list[GroupSummaryRecord]] = {}
    for row in summary_rows:
        summary_by_key.setdefault((row.target_gene, row.calibrator_group), []).append(row)
    relative_by_key: dict[tuple[str, str], list[PlannedReplicatePoint]] = {}
    for relative_row in analysis_result.eligible_relative_expression_records:
        if relative_row.sample_group is None:
            continue
        key = (relative_row.target_gene, relative_row.calibrator_group)
        relative_by_key.setdefault(key, []).append(
            PlannedReplicatePoint(
                sample_group=relative_row.sample_group,
                fold_change=relative_row.fold_change,
                sample_id=relative_row.sample_id,
                bio_replicate=relative_row.bio_replicate,
            )
        )

    decision_map, decisions_by_target_key = _build_decision_maps(
        analysis_result.comparison_decisions
    )
    eligible_decisions = [
        decision for decision in decision_map.values() if decision.allow_significance_annotation
    ]
    eligible_decision_map = {
        (decision.target_gene, decision.calibrator_group, decision.comparison): decision
        for decision in eligible_decisions
    }
    stats_map = {
        (
            row.target_gene,
            row.calibrator_group,
            f"{row.control_group}_vs_{row.treatment_group or 'none'}",
        ): row
        for row in analysis_result.eligible_stats_results
        if row.comparison_scope == "treatment_vs_control" and row.treatment_group is not None
    }
    blocked_by_key: dict[tuple[str, str], list[str]] = {}
    for decision in analysis_result.comparison_decisions:
        if decision.allow_significance_annotation:
            continue
        blocked_by_key.setdefault(
            (decision.target_gene, decision.calibrator_group),
            [],
        ).append(decision.comparison)

    plans: list[PlotPlan] = []
    for key in sorted(summary_by_key):
        target_gene, calibrator_group = key
        rows = summary_by_key[key]
        control_group = _control_group_for_plot_key(
            key=key,
            decisions=decisions_by_target_key.get(key, []),
        )
        group_order = _group_order(
            rows,
            fallback_group=calibrator_group,
            control_group=control_group,
        )
        present_groups = {row.sample_group for row in rows}

        annotations: list[PlannedAnnotation] = []
        skipped_allowed_without_stats: list[str] = []
        replicate_points = sorted(
            relative_by_key.get(key, []),
            key=lambda point: (
                point.sample_group,
                point.bio_replicate is None,
                str(point.bio_replicate),
                point.sample_id,
            ),
        )
        for decision_key, decision in sorted(eligible_decision_map.items()):
            if decision_key[:2] != key:
                continue
            stats_row = stats_map.get(decision_key)
            if stats_row is None:
                skipped_allowed_without_stats.append(decision.comparison)
                continue
            if not _is_drawable_significance_label(stats_row):
                skipped_allowed_without_stats.append(decision.comparison)
                continue
            if (
                decision.control_group not in present_groups
                or decision.treatment_group not in present_groups
                or decision.treatment_group is None
            ):
                continue
            annotations.append(
                PlannedAnnotation(
                    comparison=decision.comparison,
                    control_group=decision.control_group,
                    treatment_group=decision.treatment_group,
                    label=stats_row.significance_label,
                )
            )

        plans.append(
            PlotPlan(
                target_gene=target_gene,
                calibrator_group=calibrator_group,
                group_order=group_order,
                summary_rows=rows,
                annotations=annotations,
                replicate_points=replicate_points,
                blocked_comparisons=sorted(blocked_by_key.get(key, [])),
                skipped_allowed_without_stats=sorted(skipped_allowed_without_stats),
            )
        )
    return plans


def write_expression_plots(
    *,
    analysis_result: AnalysisRunResult,
    output_dir: Path,
) -> PlotExportResult:
    """Write per-target/calibrator bar plots and a plotting manifest."""
    output_dir.mkdir(parents=True, exist_ok=True)
    matplotlib.use("Agg", force=True)
    sns.set_theme(style="whitegrid")

    plans = build_plot_plans(analysis_result)
    files: list[Path] = []
    manifest_rows: list[dict[str, str | int]] = []
    for plan in plans:
        out_path = output_dir / (
            f"{_safe_name(plan.target_gene)}__cal_{_safe_name(plan.calibrator_group)}.png"
        )
        _render_plot(plan, out_path)
        files.append(out_path)
        manifest_rows.append(
            {
                "target_gene": plan.target_gene,
                "calibrator_group": plan.calibrator_group,
                "plot_file": str(out_path.name),
                "n_groups": len(plan.group_order),
                "n_annotations_drawn": len(plan.annotations),
                "total_replicate_points_plotted": len(plan.replicate_points),
                "blocked_comparisons": "; ".join(plan.blocked_comparisons),
                "skipped_allowed_without_stats": "; ".join(plan.skipped_allowed_without_stats),
                "annotation_permission_source": (
                    "comparison_decisions.allow_significance_annotation"
                ),
            }
        )

    manifest_path = output_dir / "plot_manifest.csv"
    pd.DataFrame(manifest_rows).to_csv(manifest_path, index=False)
    return PlotExportResult(plot_files=files, manifest_path=manifest_path, plans=plans)


def _render_plot(plan: PlotPlan, output_path: Path) -> None:
    import matplotlib.pyplot as plt

    row_map = {row.sample_group: row for row in plan.summary_rows}
    x_labels = plan.group_order
    y_values = [row_map[group].mean_fold_change for group in x_labels]
    error_values = [_error_for_row(row_map[group]) for group in x_labels]

    fig, axis = plt.subplots(figsize=(8, 5))
    palette = sns.color_palette("deep", n_colors=len(x_labels))
    group_to_color = {group: palette[idx] for idx, group in enumerate(x_labels)}
    bars = axis.bar(
        x=range(len(x_labels)),
        height=y_values,
        yerr=error_values,
        capsize=4,
        color=palette,
        edgecolor="black",
        linewidth=0.7,
    )
    axis.set_xticks(range(len(x_labels)), labels=x_labels, rotation=20, ha="right")
    axis.set_ylabel("Fold change")
    axis.set_xlabel("Sample group")
    axis.set_title(f"{plan.target_gene} | calibrator={plan.calibrator_group}")
    group_to_idx = {group: idx for idx, group in enumerate(x_labels)}
    _draw_replicate_points(
        axis=axis,
        group_to_idx=group_to_idx,
        group_to_color=group_to_color,
        points=plan.replicate_points,
    )

    visible_top = _visible_data_top(
        y_values=y_values,
        error_values=error_values,
        replicate_points=plan.replicate_points,
    )
    base_height = visible_top + max(0.05 * max(visible_top, 1.0), 0.1)
    height_step = max(0.07 * max(base_height, 1.0), 0.08)
    for i, annotation in enumerate(plan.annotations):
        left = group_to_idx[annotation.control_group]
        right = group_to_idx[annotation.treatment_group]
        if left == right:
            continue
        if left > right:
            left, right = right, left
        y = base_height + i * height_step
        axis.plot([left, left, right, right], [y, y + 0.02, y + 0.02, y], color="black")
        axis.text(
            (left + right) / 2,
            y + 0.025,
            annotation.label,
            ha="center",
            va="bottom",
            fontsize=10,
        )

    if plan.annotations:
        axis.set_ylim(top=base_height + (len(plan.annotations) + 1) * height_step)

    for bar in bars:
        bar.set_alpha(0.9)
    fig.tight_layout()
    fig.savefig(output_path, dpi=150)
    plt.close(fig)


def _draw_replicate_points(
    *,
    axis: Any,
    group_to_idx: dict[str, int],
    group_to_color: dict[str, tuple[float, float, float]],
    points: list[PlannedReplicatePoint],
) -> None:
    by_group: dict[str, list[PlannedReplicatePoint]] = {}
    for point in points:
        if point.sample_group not in group_to_idx:
            continue
        by_group.setdefault(point.sample_group, []).append(point)

    for group, group_points in by_group.items():
        center = group_to_idx[group]
        x_values = _deterministic_jitter(center, len(group_points), width=0.18)
        y_values = [point.fold_change for point in group_points]
        axis.scatter(
            x_values,
            y_values,
            s=30,
            alpha=0.65,
            color=group_to_color[group],
            edgecolors="black",
            linewidths=0.4,
            zorder=4,
        )


def _deterministic_jitter(center: int, n: int, *, width: float) -> list[float]:
    if n <= 1:
        return [float(center)]
    step = (2 * width) / (n - 1)
    return [center - width + step * idx for idx in range(n)]


def _visible_data_top(
    *,
    y_values: list[float],
    error_values: list[float],
    replicate_points: list[PlannedReplicatePoint],
) -> float:
    summary_top = max(
        (value + err for value, err in zip(y_values, error_values, strict=True)),
        default=0.0,
    )
    replicate_top = max((point.fold_change for point in replicate_points), default=0.0)
    return max(summary_top, replicate_top)


def _error_for_row(row: GroupSummaryRecord) -> float:
    if row.error_bar_type == "se":
        return row.se_fold_change or 0.0
    return row.sd_fold_change or 0.0


def _group_order(
    rows: list[GroupSummaryRecord],
    *,
    fallback_group: str,
    control_group: str | None,
) -> list[str]:
    groups = sorted({row.sample_group for row in rows})
    anchor = control_group if control_group is not None else fallback_group
    if anchor in groups:
        return [anchor, *[group for group in groups if group != anchor]]
    return groups


def _safe_name(value: str) -> str:
    cleaned = "".join(
        char if char.isalnum() or char in ("_", "-", ".") else "_"
        for char in value
    )
    compact = "_".join(part for part in cleaned.split("_") if part)
    return compact or "unknown"


def _build_decision_maps(
    decisions: list[ComparisonEligibilityDecision],
) -> tuple[
    dict[tuple[str, str, str], ComparisonEligibilityDecision],
    dict[tuple[str, str], list[ComparisonEligibilityDecision]],
]:
    decision_map: dict[tuple[str, str, str], ComparisonEligibilityDecision] = {}
    decisions_by_target_key: dict[tuple[str, str], list[ComparisonEligibilityDecision]] = {}
    for decision in decisions:
        key = (decision.target_gene, decision.calibrator_group, decision.comparison)
        if key in decision_map:
            raise RuntimeError(
                "internal contract violation: duplicate comparison decision key: "
                f"target={decision.target_gene}, calibrator={decision.calibrator_group}, "
                f"comparison={decision.comparison}"
            )
        decision_map[key] = decision
        decisions_by_target_key.setdefault(
            (decision.target_gene, decision.calibrator_group),
            [],
        ).append(decision)
    return decision_map, decisions_by_target_key


def _control_group_for_plot_key(
    *,
    key: tuple[str, str],
    decisions: list[ComparisonEligibilityDecision],
) -> str | None:
    if not decisions:
        return None
    controls = sorted({decision.control_group for decision in decisions})
    if len(controls) != 1:
        raise RuntimeError(
            "internal contract violation: multiple control groups found for plot key "
            f"target={key[0]}, calibrator={key[1]}: {controls}"
        )
    return controls[0]


def _is_drawable_significance_label(row: StatsResultRecord) -> bool:
    label = row.significance_label
    if label is None:
        return False
    lowered = label.strip().lower()
    return lowered not in {"", "blocked", "na"}
