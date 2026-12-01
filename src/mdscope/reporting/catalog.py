"""Canonical selection and rendering bindings for the replacement catalog."""

from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory

from ..core.persistence import atomic_json, publish_directory
from .density_review import publish_density_review
from .dssp_diversity_review import publish_diversity_review
from .prototype_review import publish_lipid_review, publish_reference
from .scalar_review import publish_scalar_review
from .sequence_review import publish_sequence_review
from .interaction_review import publish_interaction_review

# The owner is part of the stable ID. Keep the legacy production registry live
# until cutover; the replacement dispatcher and its clients use this catalog.
COMPOSITIONS = {
    "bilayer_normal.angle_effects": partial(publish_reference, figure_id="bilayer_normal.angle_effects"),
    "density_1d.profiles": publish_density_review,
    "dssp.state_profiles": partial(publish_reference, figure_id="dssp.state_profiles"),
    "dssp.diversity_regions": publish_diversity_review,
    "lipid_contacts.enrichment_atlas": partial(publish_lipid_review, figure_id="lipid_contacts.enrichment_atlas"),
    "lipid_contacts.neighbor_count_atlas": partial(publish_lipid_review, figure_id="lipid_contacts.neighbor_count_atlas"),
    **{identifier: partial(publish_scalar_review, figure_id=identifier) for identifier in (
        "rmsd.distribution_effects", "radius_of_gyration.distribution_effects", "membrane.geometry",
    )},
    **{identifier: partial(publish_sequence_review, figure_id=identifier) for identifier in (
        "rmsf.residue_profile", "sasa.residue_accessibility", "sasa.burial", "membrane_order.tail_profiles",
        "residue_membrane_distance.sequence_profile",
    )},
    **{identifier: partial(publish_interaction_review, figure_id=identifier) for identifier in (
        "salt_bridges.interaction_atlas", "lipid_hydrogen_bonds.interaction_atlas",
        "hydrogen_bonds.atomic_effects", "ligand_contacts.residue_atlas", "ligand_contacts.atom_atlas",
    )},
}


def publish_catalog(cfg, statistics, destination, systems, figure_ids, *, synthetic=False):
    """Resolve exact IDs and publish the selected compositions as one review."""
    figure_ids = tuple(figure_ids)
    if len(set(figure_ids)) != len(figure_ids):
        raise ValueError("Duplicate composition ID")
    unknown = set(figure_ids) - COMPOSITIONS.keys()
    if unknown:
        raise ValueError(f"Unknown composition IDs: {sorted(unknown)}")
    destination = Path(destination).resolve()
    statistics = Path(statistics).resolve()
    if (destination == statistics or destination in statistics.parents
            or statistics in destination.parents):
        raise ValueError("Review destination must be outside the saved statistics generation")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".catalog-review-", dir=destination.parent) as temporary:
        staging = Path(temporary) / "figures"
        staging.mkdir()
        for identifier in figure_ids:
            owner, _ = identifier.split(".", 1)
            COMPOSITIONS[identifier](cfg, statistics, staging / owner / identifier,
                                     systems, synthetic=synthetic)
        atomic_json(staging / "catalog.json", {"figure_ids": figure_ids})
        with publish_directory(staging, destination, destination.parent / ".archives", destination.name):
            pass
    return destination
