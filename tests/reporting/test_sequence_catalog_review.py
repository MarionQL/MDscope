"""Independent profile identity and gap fixtures for five catalog compositions."""

import numpy as np
import pandas as pd

from mdscope.config.defaults import DEFAULTS, merge
from mdscope.core.persistence import atomic_parquet
from mdscope.reporting.catalog import publish_catalog
from mdscope.reporting.prototype_data import D, LOW, HIGH


def test_sequence_catalog_keeps_named_profiles_and_exact_saved_values(tmp_path):
    systems = ("film", "solution")
    cfg = merge(DEFAULTS, {"systems": dict.fromkeys(systems, {}), "analyses": {
        "rmsf": {"enabled": True}, "sasa": {"enabled": True},
        "residue_membrane_distance": {"enabled": True},
    }})
    specs = {
        "residue_environment.occlusion_hydration": "residue_occlusion__protein",
        "protein_interface.contact_atlas": "interprotomer_contact_occupancy",
        "rmsf.residue_profile": "rmsf",
        "sasa.residue_accessibility": "sasa_mean",
        "sasa.burial": "sasa_buried_nm2__local",
        "membrane_order.tail_profiles": "lipid_order__sn1",
        "residue_membrane_distance.sequence_profile": "residue_membrane_distance__default__mean_min_distance_A",
    }
    means, contrasts, replicas = [], [], []
    for profile in specs.values():
        cardinality = 18 if profile.startswith("lipid_order") else 155 if profile == "rmsf" else 65
        for pos in range(cardinality):
            if pos == 3:
                continue
            key = dict(profile=profile, position=float(pos), position_label=f"site {pos}", ci_level=.95)
            value = .18 + .04 * np.cos(pos / 15.)
            delta = .03 * np.sin(pos / 12.)
            for system, point in zip(systems, (value, value + delta)):
                means.append(dict(**key, system=system, mean=point, mean_ci_low=point - .01,
                                  mean_ci_high=point + .01, n_replicates=3))
                replicas.append(dict(**key, system=system, replicate="r1", value=point))
            contrasts.append({**key, "system_1": systems[0], "system_2": systems[1],
                              D: delta, LOW: delta - .01, HIGH: delta + .02})
    root = tmp_path / "saved"
    for filename, rows in [("system_profiles", means), ("system_comparisons", contrasts), ("replicate_profiles", replicas)]:
        atomic_parquet(root / f"profiles/{filename}.parquet", pd.DataFrame(rows))
    out = publish_catalog(cfg, root, tmp_path / "sequence-review", systems[::-1], specs, synthetic=True)
    assert len(list(out.rglob("*.png"))) == 8
    # Only page one contains the full-profile descriptive replica distribution.
    # Directory iteration order is not guaranteed on hosted runners.
    rmsf_pages = sorted((out / "rmsf/rmsf.residue_profile").glob("*.svg"))
    assert len(rmsf_pages) == 2
    title = "Within-replica profile value distributions"
    assert rmsf_pages[0].name.endswith("__page-1.svg")
    assert rmsf_pages[1].name.endswith("__page-2.svg")
    assert title in rmsf_pages[0].read_text()
    assert title not in rmsf_pages[1].read_text()
    for identifier, profile in specs.items():
        folder = out / identifier.split(".")[0] / identifier
        values = pd.read_csv(folder / "contrast_values.csv")
        assert set(values.profile) == {profile}
        np.testing.assert_allclose(values.effect, -values[D])
        assert 3 not in values.position.to_numpy()
        assert set(pd.read_csv(folder / "replica_values.csv").replicate) == {"r1"}
