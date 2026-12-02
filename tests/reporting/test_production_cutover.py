"""Production publication requests preserve exact empty and condition order."""

from mdscope.reporting.production import publication_plan, publish_project


def test_disabled_and_empty_requests_require_no_saved_inputs(tmp_path):
    cfg = {"systems": {"film": {}, "solution": {}}, "plots": {"enabled": False}}
    assert publish_project(cfg, tmp_path) == tmp_path / "project_summary/figures"
    cfg["plots"] = {"enabled": True, "include": [], "tables": []}
    assert publish_project(cfg, tmp_path) == tmp_path / "project_summary/figures"
    assert not (tmp_path / "project_summary").exists()


def test_planning_and_execution_use_exact_selection_order():
    cfg = {"systems": {"film": {}, "solution": {}, "third": {}},
           "analyses": {"rmsd": {}},
           "plots": {"enabled": True, "include": ["rmsd.temporal", "rmsd.distribution_effects"],
                     "tables": ["rmsd"]}}
    plan = publication_plan(cfg)
    assert plan["figure_ids"] == cfg["plots"]["include"]
    assert plan["comparisons"] == [["film", "solution"], ["film", "third"], ["solution", "third"]]
    assert plan["table_analyses"] == ["rmsd"]
