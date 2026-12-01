"""Exact-ID coverage audit accepts both catalog and legacy review wrappers."""

import json

from mdscope.reporting.catalog import COMPOSITIONS
from scripts.catalog_acceptance import summarize


def test_catalog_acceptance_accounts_for_direct_and_wrapped_compositions(tmp_path):
    direct = tmp_path / "lipid"
    direct.mkdir()
    (direct / "lipid_contacts.neighbor_count_atlas__class__neighbors_per_molecule_1.png").write_bytes(b"png")
    (direct / "values.csv").write_text("value\n1\n")
    wrapped = tmp_path / "selected"
    identifier = "rmsd.distribution_effects"
    figure = wrapped / "rmsd" / identifier
    figure.mkdir(parents=True)
    (figure / "rmsd.distribution_effects__page-1.png").write_bytes(b"png")
    (figure / "contrast_values.csv").write_text("value\n1\n")
    (wrapped / "catalog.json").write_text(json.dumps({"figure_ids": [identifier]}))
    receipt = summarize(tmp_path)
    assert set(receipt["executed_ids"]) == {
        identifier, "lipid_contacts.neighbor_count_atlas"}
    assert receipt["totals"]["unique_logical_ids"] == 2
    assert receipt["totals"]["png_pages"] == 2
    assert len(receipt["missing_ids"]) == len(COMPOSITIONS) - 2
