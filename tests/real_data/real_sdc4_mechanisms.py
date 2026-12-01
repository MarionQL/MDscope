"""Four-frame SDC4 geometry/lipid-map smoke on the published real TPR/XTCs.

HS attachment mapping is intentionally *not* guessed. The synthetic suite
covers HS hydration/contact semantics; real HS analysis requires verified
per-chain attachment-site selections from the user's actual topology.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import MDAnalysis as mda
import numpy as np
import pandas as pd

from mdscope.mechanisms.fused import FusedMechanisms
from mdscope.contracts.outputs import MECHANISM_ANALYSES
from mdscope.core.mechanism_products import mechanism_product, read_mechanism_timeseries

DATA = Path(os.environ.get("MDSCOPE_REAL_DATA", "examples/data")).resolve()
ROOT = Path(os.environ.get("MDSCOPE_REAL_OUTPUT", "real_test_results")).resolve()

SYSTEMS = {
    "carb_sdc4": ("carb-sdc4-step7_production.tpr", "carb-sdc4-rep1_test.xtc"),
    "nocarb_sdc4": ("nocarb-sdc4-step7_production.tpr", "nocarb-sdc4-rep1_test.xtc"),
}


def run():
    for system, (top, traj) in SYSTEMS.items():
        u = mda.Universe(str(DATA / top), str(DATA / traj))
        u.trajectory[0]
        species = {}
        for name, selection in (
            ("POPC", "resname POPC and name P"),
            ("POPE", "resname POPE and name P"),
            ("POPI", "resname POPI and name P"),
            ("DOPC", "resname DOPC and name P"),
            ("DPPC", "resname DPPC and name P"),
            ("PSM", "resname PSM and name P"),
            ("CHL1", "resname CHL1 and name O3"),
            ("GM1a", "chainID GM1a and resname CER160 and name NF"),
            ("BGAL", "chainID BGAL and resname CER160 and name NF"),
            ("CER160", "chainID CER160 and resname CER160 and name NF"),
        ):
            if len(u.select_atoms(selection)):
                species[name] = selection
        assert len(species) >= 3, species
        tm = {
            "A": "protein and chainID PROA and resid 150:170 and name CA",
            "B": "protein and chainID PROB and resid 420:440 and name CA",
        }
        ecto = {
            "A": "protein and chainID PROA and resid 1:149 and name CA",
            "B": "protein and chainID PROB and resid 270:419 and name CA",
        }
        for selection in list(tm.values()) + list(ecto.values()):
            assert len(u.select_atoms(selection)) >= 4, (
                f"{system}: missing real SDC4 selection {selection}"
            )
        for chain in ("A", "B"):
            ecto_atoms = u.select_atoms(ecto[chain])
            tm_atoms = u.select_atoms(tm[chain])
            assert len(tm_atoms) == 21, (system, chain, len(tm_atoms))
            assert len(ecto_atoms) >= 140, (system, chain, len(ecto_atoms))
            assert not np.intersect1d(ecto_atoms.resindices, tm_atoms.resindices).size, (
                system, chain, "overlapping ectodomain / TM selections"
            )
        # Check the independent residue-membrane distance selection uses
        # precisely the configured ectodomain residues and no TM residues.
        rmd = u.select_atoms(
            "protein and name CA and ((chainID PROA and resid 1:149) "
            "or (chainID PROB and resid 270:419))"
        )
        ecto_ids = np.union1d(
            u.select_atoms(ecto["A"]).resindices,
            u.select_atoms(ecto["B"]).resindices,
        )
        np.testing.assert_array_equal(
            np.unique(rmd.resindices), ecto_ids,
            err_msg=f"{system}: residue_membrane_distance target drift",
        )
        # Release-data diagnostic: report the complete SDC4 chain sequence and
        # selected TM segment independently, so a missing GGIVG cannot be
        # confused with zero physical interhelical contacts.
        for chain, sel in tm.items():
            ca_tm = u.select_atoms(sel)
            ca_full = u.select_atoms(
                f"protein and chainID PRO{chain} and name CA"
            )
            from mdscope.core.sequence import AA3
            tm_seq = "".join(AA3.get(a.resname.upper(), "X") for a in ca_tm)
            full_seq = "".join(AA3.get(a.resname.upper(), "X") for a in ca_full)
            print(
                f"REAL GGIVG {system}/{chain}: TM={tm_seq!r} "
                f"TM_resids={ca_tm.resids.tolist()} "
                f"full_GGIVG_offsets={[i for i in range(len(full_seq)-4) if full_seq[i:i+5] == 'GGIVG']}",
                flush=True,
            )
            ca_ecto = u.select_atoms(ecto[chain])
            ecto_seq = "".join(AA3.get(a.resname.upper(), "X") for a in ca_ecto)
            if not ecto_seq.endswith("TEVLAA"):
                raise AssertionError(
                    f"{system}/{chain}: ectodomain does not end in TEVLAA; "
                    f"observed ending={ecto_seq[-15:]!r}"
                )
            if tm_seq != "LIVGGIVGILFAVFLILLLMY":
                raise AssertionError(
                    f"{system}/{chain}: TM sequence {tm_seq!r} does not match "
                    "the user-verified domain boundary LIVGGIVGILFAVFLILLLMY"
                )
        from mdscope.core.sequence import sequence_matches
        for chain in ("A", "B"):
            ca = u.select_atoms(f"protein and chainID PRO{chain} and name CA")
            pro_hits = sequence_matches(ca, {"proline_hydrophobic": "VVHPLVPL"})
            nxip_hits = sequence_matches(ca, {"NxIP": "N.IP"})
            assert len(pro_hits) == 1, (
                system, chain, "VVHPLVPL mapping", list(pro_hits)
            )
            assert len(nxip_hits) >= 1, (
                system, chain, "NxIP mapping", list(nxip_hits)
            )
            print(
                f"REAL EXTRACELLULAR MOTIFS {system}/{chain}: "
                f"VVHPLVPL={list(pro_hits.values())[0].tolist()} "
                f"NxIP={[v.tolist() for v in nxip_hits.values()]}",
                flush=True,
            )
        spec = {
            "enabled": True, "axis": "z",
            "tm_chains": tm, "ectodomains": ecto,
            "hs_chains": {}, "hs_attachment_sites": {},
            "hs_auto": {
                "enabled": True,
                "glycan_selection": "resname AGLCNA AIDOA BGLCA BGAL BXYL and chainID PROA PROB",
                "attachment_selection": "protein and resname SER and name OG",
                "expected_chains": 6,
            },
            "water_oxygen_selection": "resname TIP3 and name OH2",
            "ion_selections": {"K": "resname POT", "Cl": "resname CLA"},
            "lipid_anchors": species,
            # Use only headgroup anchors for this small smoke, not a full
            # membrane-contact definition.
            "lipid_contact_selection": "(resname POPC POPE POPI POPS DOPC DPPC PSM CHL1) or (chainID GM1a BGAL CER160)",
            "motif_selection": "protein and name CA",
            "motifs": {"NxIP": "N.IP", "proline_hydrophobic": "VVHPLVPL"},
            "require_motifs": False, "require_gxxxg": True,
            "motif_lipid_residence": True,
            "map_extent_A": 40., "map_bin_A": 4.,
            "local_radius_A": 25., "local_min_lipids": 8,
            "local_order": {"enabled": False},
        }
        from mdscope.config import load_config
        from mdscope.config.mechanisms import mechanism_settings
        production = mechanism_settings(load_config("synd4_full_mechanisms.yaml", check_paths=False))
        spec["lipid_moiety_selections"] = production["lipid_moiety_selections"]
        chemical = {
            label: u.select_atoms(selection)
            for label, selection in spec["lipid_moiety_selections"].items()
        }
        required_groups = ("ceramide_head", "ceramide_tail") + (
            ("glycan",) if system == "carb_sdc4" else ()
        )
        assert all(len(chemical[key]) for key in required_groups), (
            system, {k: len(v) for k, v in chemical.items()}
        )
        if system == "nocarb_sdc4":
            assert len(chemical["glycan"]) == 0
        for left, left_group in chemical.items():
            for right, right_group in chemical.items():
                if left < right:
                    assert not np.intersect1d(
                        left_group.indices, right_group.indices
                    ).size, (system, left, right)
        assert set(chemical["ceramide_tail"].resnames) == {"CER160"}
        assert set(chemical["ceramide_head"].resnames) == {"CER160"}
        assert not (set(chemical["glycan"].resnames) & {"CER160"})
        spec.pop("enabled", None)
        spec.pop("motif_lipid_residence", None)
        spec.update(helix_motif_pattern="GGIVG", motif_roles=production["motif_roles"],
                    proline_positions=production["proline_positions"])
        cfg = {
            "analyses": {name: {"enabled": name != "residue_environment"} for name in MECHANISM_ANALYSES},
            "selections": {"protein": "protein", "mechanisms": spec},
            "trajectory": {"start": 0, "stop": 4, "stride": 1, "chunk_frames": 2},
            "time": {"dt_ps": None, "origin_ps": 0.},
        }
        out = ROOT / "sdc4_mechanisms_smoke" / system
        # Inspect force-field-specific CER160 chemistry before choosing
        # tail versus polar-head selections; avoid name-prefix guesses.
        ceramide = u.select_atoms("resname CER160")
        if len(ceramide):
            first_ceramide = ceramide.residues[0]
            print(
                f"REAL CER160 ATOM NAMES {system}: "
                f"{first_ceramide.atoms.names.tolist()}",
                flush=True,
            )
        observer = FusedMechanisms(u, cfg, out)
        observer.prune_from(0)
        from mdscope.observables.lipid_contacts import LipidContacts
        lipid_contacts = LipidContacts(u, {
            'selection': 'same fragment as (' + ' or '.join(f'({query})' for query in spec['lipid_anchors'].values()) + ')',
            'species_selections': spec['lipid_anchors'],
            'allow_absent_species': True, 'batch_atoms': 4096,
        }, out)
        lipid_contacts.prune_from(0)
        def independent_residue_pairs(left, right, cutoff=5.0):
            # Independent brute-force orthorhombic minimum-image oracle for
            # the real released TPR; not the production neighbor search.
            pairs = set()
            xyz_b = right.positions.astype(float)
            box = u.dimensions[:3].astype(float)
            for atom, resid in zip(left.positions, left.resindices):
                delta = xyz_b - atom
                delta -= np.rint(delta / box) * box
                neighbors = np.flatnonzero(np.einsum("ij,ij->i", delta, delta) <= cutoff**2)
                pairs.update((int(resid), int(right.resindices[k])) for k in neighbors)
            return len(pairs)

        reference = []
        for i in range(4):
            u.trajectory[i]
            reference.append((
                independent_residue_pairs(observer.tm_heavy["A"], observer.tm_heavy["B"]),
                independent_residue_pairs(observer.gxxxg["A"], observer.gxxxg["B"]),
            ))
            observer.update(u.trajectory[i], i)
            lipid_contacts.update(u.trajectory[i], i, float(u.trajectory.ts.time))
            if i % 2 == 1:
                observer.flush(i // 2)
                lipid_contacts.flush(i // 2)
        result = observer.finalize()
        lipid_contacts.finalize()
        matrix = pd.read_parquet(out/'extensions/lipid_contacts/matrix.parquet')
        assert matrix.time_ps.nunique() == 4
        assert (matrix.pair_count_undirected <= matrix.possible_pairs).all()
        assert matrix.loc[matrix.molecules_a.eq(0), 'neighbors_per_molecule'].isna().all()
        print(f'REAL LIPID CONTACT MATRIX {system}: rows={len(matrix)}, molecule_pairs_validated=True', flush=True)
        df = read_mechanism_timeseries(out)
        assert len(df) == 4
        assert np.all(np.isfinite(df["sdc4_tm_crossing_angle_deg"]))
        assert np.all(np.isfinite(df["sdc4_ectodomain_A_height_A"]))
        assert result["n_hs_chains"] == 6
        # Assert the persisted schema independently of the episode implementation.
        required_residence_columns = {
            "motif", "species", "molecule_id", "start_ps", "end_ps", "duration_ps",
            "n_frames", "left_censored", "right_censored", "occupancy_fraction",
            "episode_contact_fraction", "observed_span_ps", "duration_convention",
        }
        events_path = mechanism_product(out, "motif_lipid_contact_events.parquet")
        residence_path = mechanism_product(out, "motif_lipid_residence.parquet")
        assert events_path.exists() and residence_path.exists()
        intermittent_path = (
            mechanism_product(out, "motif_lipid_residence_intermittent.parquet")
        )
        assert intermittent_path.exists()
        intermittent = pd.read_parquet(intermittent_path)
        assert required_residence_columns.issubset(intermittent.columns)
        assert (intermittent["n_frames"] > 0).all()

        assert required_residence_columns.issubset(pd.read_parquet(residence_path).columns)
        residence_audit = json.loads(
            (out / "extensions/protein_interface/selection_audit.json").read_text()
        )
        assert residence_audit["motif_lipid_residence_unmapped_fragments"] >= 0
        molecule_counts = residence_audit["motif_lipid_residence_molecules_by_species"]
        if system == "carb_sdc4":
            assert molecule_counts.get("GM1a", 0) > 0
            assert molecule_counts.get("BGAL", 0) > 0
        else:
            assert molecule_counts.get("CER160", 0) > 0
        contact_events = pd.read_parquet(events_path)
        assert set(contact_events["species"]).issubset(molecule_counts)


        specificity = pd.read_parquet(
            mechanism_product(out, "lipid_region_specificity.parquet")
        )
        assert not specificity.empty
        residue_map = pd.read_parquet(
            mechanism_product(out, "lipid_residue_contacts.parquet")
        )
        assert {"time_ps", "region", "topology_residue_index",
                "lipid_molecule_id", "species", "leaflet"}.issubset(residue_map)
        assert not residue_map.duplicated(
            ["time_ps", "region", "topology_residue_index", "lipid_molecule_id"]
        ).any()

        assert {"GM1a", "BGAL"}.issubset(
            set(specificity.species)
        ) if system == "carb_sdc4" else "CER160" in set(specificity.species)
        assert (specificity.contacted_molecules <=
                specificity.available_molecules).all()
        available = specificity.available_molecules > 0
        assert specificity.loc[~available, "contact_fraction"].isna().all()
        assert specificity.loc[available, "contact_fraction"].between(0, 1).all()
        assert len(specificity.time_ps.unique()) == 4
        assert {"locally_available_molecules", "min_contact_distance_A",
                "local_composition_enrichment"}.issubset(specificity.columns)
        assert (specificity["locally_available_molecules"] >= 0).all()
        assert {"locally_contacted_molecules",
                "matched_local_contact_fraction",
                "matched_local_composition_enrichment"}.issubset(specificity.columns)
        assert (specificity.loc[:, "locally_contacted_molecules"]
                <= specificity.loc[:, "locally_available_molecules"]).all()
        assert (specificity.loc[:, "locally_contacted_molecules"]
                <= specificity.loc[:, "contacted_molecules"]).all()
        local_absent = specificity["locally_available_molecules"].eq(0)
        assert specificity.loc[local_absent, "matched_local_contact_fraction"].isna().all()
        assert specificity.loc[local_absent, "matched_local_composition_enrichment"].isna().all()
        # Numerical impact on *any*-moiety species/region/frame rows;
        # moiety subclasses must not be counted as independent populations.
        any_rows = specificity.loc[specificity.moiety.eq("any")]
        delta = (any_rows.matched_local_composition_enrichment
                 - any_rows.local_composition_enrichment)
        impact = {
            "any_moiety_rows": len(any_rows),
            "legacy_finite": int(delta.index.size - any_rows.local_composition_enrichment.isna().sum()),
            "matched_finite": int(any_rows.matched_local_composition_enrichment.notna().sum()),
            "contacted_outside_local_population": int(
                (any_rows.contacted_molecules > any_rows.locally_contacted_molecules).sum()),
            "finite_enrichment_rows_changed": int((delta.abs() > 1e-12).sum()),
            "max_absolute_enrichment_change": float(delta.abs().max()),
            "max_absolute_contact_fraction_change": float(
                (any_rows.matched_local_contact_fraction - any_rows.contact_fraction).abs().max()),
        }
        (mechanism_product(out, "matched_local_impact.json")).write_text(json.dumps(impact, indent=2))
        print(f"REAL MATCHED CONTACT AUDIT {system}: {impact}", flush=True)

        assert {"local_accessible_area_nm2",
                "local_number_density_per_nm2"}.issubset(specificity)
        assert (specificity["min_contact_distance_A"].dropna() <= 5.0 + 1e-5).all()
        zero_local = specificity.loc[
            specificity["moiety"].eq("any")
            & specificity["locally_available_molecules"].eq(0)
        ]
        assert zero_local["local_composition_enrichment"].isna().all()
        assert "composition_enrichment" in specificity
        absent = specificity.available_molecules.eq(0)
        assert specificity.loc[absent, "composition_enrichment"].isna().all()
        assert (specificity["moiety"] == "any").any()
        chemistry = {"ceramide_head", "ceramide_tail"}
        assert set(specificity.loc[specificity.species.eq("GM1a"), "moiety"]) == (
            {"any", "glycan", "ceramide"} | chemistry
            if system == "carb_sdc4" else set()
        )
        assert set(specificity.loc[specificity.species.eq("BGAL"), "moiety"]) == (
            {"any", "glycan", "ceramide"} | chemistry
            if system == "carb_sdc4" else set()
        )
        assert set(specificity.loc[specificity.species.eq("CER160"), "moiety"]) == (
            {"any", "ceramide"} | chemistry
            if system == "nocarb_sdc4" else set()
        )

        assert any(col.endswith("_P4_phi_deg") for col in df.columns)
        assert any(col.endswith("_P7_psi_deg") for col in df.columns)

        actual_tm = df["sdc4_tm_interface_residue_pairs"].to_numpy()
        actual_motif = df["sdc4_gxxxg_interface_residue_pairs"].to_numpy()
        np.testing.assert_array_equal(actual_tm, np.asarray(reference)[:, 0])
        np.testing.assert_array_equal(actual_motif, np.asarray(reference)[:, 1])
        print(f"REAL TM GEOMETRY {system}: TM pairs={actual_tm.tolist()} "
              f"GGIVG pairs={actual_motif.tolist()}", flush=True)
        assert "sdc4_motif_proline_hydrophobic_PROA_1_steric_occlusion_fraction" in df
        assert "sdc4_motif_proline_hydrophobic_PROB_1_steric_occlusion_fraction" in df
        # Issue #101: chain-resolved NxIP and ectodomain signals must be
        # present in the same frame-indexed table for conditional analyses.
        for chain in ("PROA", "PROB"):
            for motif in ("NxIP", "proline_hydrophobic"):
                prefix = f"sdc4_motif_{motif}_{chain}_1_"
                for endpoint in (
                    "protein_occluded_atom_fraction",
                    "glycan_occluded_atom_fraction",
                    "lipid_occluded_atom_fraction",
                    "hydration_water_count",
                ):
                    col = prefix + endpoint
                    assert col in df, (system, col)
                    assert df[col].notna().all(), (system, col)
                    if endpoint.endswith("fraction"):
                        assert df[col].between(0, 1).all(), (system, col)
            col = f"sdc4_motif_proline_hydrophobic_{chain}_1_to_NxIP_min_distance_A"
            assert col in df and (df[col] > 0).all(), (system, col)
            for suffix in ("leaflet_relative_height_A", "axis_normal_cos",
                           "to_HS_min_distance_A"):
                prop = f"sdc4_motif_proline_hydrophobic_{chain}_1_" + suffix
                assert prop in df, (system, prop)
                assert np.isfinite(df[prop]).all(), (system, prop)
            orient = df[f"sdc4_motif_proline_hydrophobic_{chain}_1_axis_normal_cos"]
            assert orient.between(-1.00001, 1.00001).all()

        assert "sdc4_ectodomain_B_height_A" in df
        assert "sdc4_motif_NxIP_PROB_1_steric_occlusion_fraction" in df
        assert df["time_ps"].is_unique
        assert "sdc4_hs_PROA_S39_hydration_water_count" in df
        assert "sdc4_hs_PROB_S333_lipid_contact_lipids" in df
        with np.load(mechanism_product(out, "lipid_density_maps.npz")) as maps:
            assert int(maps["nframes"]) == 4
            assert maps["counts"].sum() > 0
        print(f"REAL SDC4 SMOKE {system}: PASS {result}", flush=True)
        print(f"REAL SDC4 AUDIT {system}: " +
              (out / "extensions/protein_interface/selection_audit.json").read_text(),
              flush=True)


if __name__ == "__main__":
    run()

