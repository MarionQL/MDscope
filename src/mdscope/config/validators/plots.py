"""Validate the sole production reporting selection contract."""


def validate_plots(cfg):
    from ...contracts.reporting import publication_plan
    from ...contracts.sequence_annotations import sequence_annotations

    plots = cfg.get("plots", {})
    if not isinstance(plots.get("enabled", False), bool):
        raise ValueError("plots.enabled must be boolean")
    reports = plots.get("reports", ["scientific", "quality_control"])
    if (not isinstance(reports, list) or any(name not in {"scientific", "quality_control"}
            for name in reports) or len(set(reports)) != len(reports)):
        raise ValueError("plots.reports must be a unique list of scientific and quality_control")
    publication_plan(cfg)
    sequence_annotations(plots)
