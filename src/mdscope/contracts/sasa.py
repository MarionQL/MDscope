"""SASA eligibility policies and the canonical surface algorithm name.

Defaults of SASA options are declared once in ``config.options``.
"""

# Required target membership of each residue or bonded lipid: every topology
# atom ("all") or every non-hydrogen atom ("heavy"). Atoms the policy
# excludes never make a group incomplete.
ELIGIBLE_ATOMS = ("all", "heavy")
# Surface geometry: each target atom's overlap neighborhood is the minimum image of every occluder in the
# frame's recorded cell (the frame is isolated without one), so neither molecule reconstruction nor a
# periodic switch is needed; a cell too narrow for a unique neighborhood leaves the frame unsupported.
SASA_GEOMETRY = "minimum-image-neighborhoods/recorded-cell"


def sasa_algorithm(value) -> str:
    """Use the same algorithm identity for execution and request fingerprints."""
    name = str(value).lower()
    if name in {"shrake_rupley", "shrake-rupley", "sr"}:
        return "shrake_rupley"
    if name in {"lee_richards", "lee-richards", "lr"}:
        return "lee_richards"
    raise ValueError("sasa.algorithm must be shrake_rupley or lee_richards")
