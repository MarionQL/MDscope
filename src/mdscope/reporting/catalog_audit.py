"""Check registered analysis coverage against the canonical catalog."""

from .catalog import COMPOSITIONS

CONTROLS = {
    "alignment": "Execution control; fitting provenance stays in numerical exports and structural QC.",
    "lifetimes": "Cross-cutting duration control; saved duration metrics remain in interaction owner compositions.",
}


def analysis_coverage(cfg):
    """Require all supported analyses to have an implemented owner or explicit control role."""
    from ..config.defaults import DEFAULTS
    from ..config_schema import option_schema

    owners = {name.split(".", 1)[0] for name in COMPOSITIONS}
    return [{"analysis": analysis,
             "compositions": sorted(name for name in COMPOSITIONS if name.split(".", 1)[0] == analysis),
             "status": "implemented" if analysis in owners else "control" if analysis in CONTROLS else "missing",
             "reason": CONTROLS.get(analysis)}
            for analysis in sorted(option_schema(DEFAULTS)["analyses"])]


