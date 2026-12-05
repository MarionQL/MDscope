"""SASA execution defaults that do not alter resolved YAML or persisted identity."""

SASA_DEFAULTS = {'algorithm': 'shrake_rupley', 'periodic': False, 'probe_radius_A': 1.4}

# Required target membership of each residue or bonded lipid: every topology
# atom ("all") or every non-hydrogen atom ("heavy"). Atoms the policy
# excludes never make a group incomplete.
ELIGIBLE_ATOMS = ("all", "heavy")


def sasa_algorithm(value) -> str:
    """Use the same algorithm identity for execution and request fingerprints."""
    name = str(value).lower()
    if name in {"shrake_rupley", "shrake-rupley", "sr"}:
        return "shrake_rupley"
    if name in {"lee_richards", "lee-richards", "lr"}:
        return "lee_richards"
    raise ValueError("sasa.algorithm must be shrake_rupley or lee_richards")
