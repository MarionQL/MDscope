"""The diffusion qualification against analytic MSD curves and one saved synthetic NPT study."""

import os
import shutil
import subprocess
import sys

import numpy as np
import pytest

from scripts.qualification import diffusion as q
from tests.membrane_motion_fixture import CAGE_A, CAGE_PS, system_d, true_msd, write_study

LAGS = np.arange(0., 400_001., 1000.)  # ps


def curve(msd, origins=None):
    origins = np.arange(len(LAGS), 0, -1) if origins is None else origins
    return LAGS, np.asarray(msd, float), origins


def replicas(*values):
    """Three replicas and their mean, each a (lag, msd, origins) curve."""
    out = {f"r{i}": curve(v) for i, v in enumerate(values, 1)}
    out[q.MEAN] = curve(np.mean(values, axis=0))
    return out


@pytest.mark.parametrize("alpha", [.5, .8, 1., 1.3])
def test_local_alpha_recovers_power_laws(alpha):
    at = np.geomspace(5e3, 3e5, 12)  # below ~5 ns a factor-of-2 log window holds fewer than 3 lags
    assert q.local_alpha(LAGS, 7. * LAGS ** alpha, at) == pytest.approx(np.full(12, alpha), abs=1e-9)


def test_linear_msd_gives_the_slope_over_four_in_nm2_per_ns():
    d = np.array([.008, .010, .012])  # nm²/ns; 1 nm²/ns = 0.1 Å²/ps
    cell = q.assess(replicas(*(4 * .1 * x * LAGS + 3. for x in d)), (20_000., 80_000.))
    assert cell["passes"] and cell["alpha"] == pytest.approx(1., abs=.03)
    assert list(cell["replicas"].values()) == pytest.approx(d, rel=1e-9)
    assert cell["mean"] == pytest.approx(d.mean()) and cell["se"] == pytest.approx(d.std(ddof=1) / np.sqrt(3))
    assert cell["halves"] == pytest.approx(0., abs=1e-9)


def test_subdiffusion_fails_both_the_alpha_and_halves_criteria():
    cell = q.assess(replicas(*(k * LAGS ** .6 for k in (1., 1.1, .9))), (20_000., 80_000.))
    assert not cell["passes"]
    assert cell["alpha"] == pytest.approx(.6, abs=1e-6) and cell["halves"] > q.HALVES


def test_a_window_past_half_the_origins_fails():
    d = 4 * .1 * .01 * LAGS
    cell = q.assess(replicas(d, d, d), (100_000., 400_000.))
    assert cell["origin_fraction"] < q.ORIGINS and not cell["passes"]


def test_the_earliest_window_after_the_cage_qualifies_and_recovers_d():
    d = .01
    cells = {(("lower",), name): replicas(*(true_msd(LAGS, d * f) for f in (.95, 1., 1.05))) for name in "ab"}
    ladder, table, chosen = q.qualify(cells)
    assert ladder[0] == (1000., 4000.) and all(w[1] <= LAGS[-1] for w in ladder)
    # Before the cage relaxes the curve is subdiffusive; afterwards the slope is exactly 4D.
    assert not any(cell["passes"] for cell in table[ladder[0]].values())
    assert chosen is not None and chosen[0] >= 3 * CAGE_PS
    assert table[chosen][("lower",), "a"]["mean"] == pytest.approx(d, rel=.02)
    assert 4 * CAGE_A ** 2 > 0  # the offset that keeps log-log alpha below 1 at the window


def test_factorial_effects_and_welch_intervals():
    means = {"a": .007, "b": .009, "c": .0085, "d": .0115}
    sds = {"a": .0004, "b": .0006, "c": .0005, "d": .0008}
    cells = {s: {"mean": means[s], "sd": sds[s], "n": 3} for s in means}
    out = q.effects(cells, ("a", "b", "c", "d"))
    interaction = out["(a − b) − (c − d)"]
    assert interaction["value"] == pytest.approx((.007 - .009) - (.0085 - .0115))
    variances = [sds[s] ** 2 / 3 for s in "abcd"]
    assert interaction["se"] == pytest.approx(np.sqrt(sum(variances)))
    df = sum(variances) ** 2 / sum(v ** 2 / 2 for v in variances)
    assert interaction["df"] == pytest.approx(df)
    simple = out["a − b"]
    assert simple["value"] == pytest.approx(-.002) and simple["ci95"][0] < simple["value"] < simple["ci95"][1]
    assert q.effects({**cells, "d": {"absent": True}}, ("a", "b", "c", "d")) == {}


def test_saved_synthetic_npt_study_is_qualified_from_its_records(tmp_path):
    """Execute, infer and qualify a short 2 x 2 NPT study; D at the qualified window recovers the model."""
    config = write_study(tmp_path, frames=1600, start_ns=10, stride_ns=2)
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(filter(None, (os.getcwd(), os.environ.get("PYTHONPATH")))))
    for command in (["execute"], ["statistics"]):
        subprocess.run([sys.executable, "-m", "mdscope.cli", *command, str(config)], check=True, cwd=tmp_path,
                       env=env, capture_output=True)
    report = q.analyse(tmp_path / "results" / "statistics", config, tmp_path / "qualification",
                       ("sdc4_gl", "membrane_gl", "sdc4_nogl", "membrane_nogl"))
    run = report["runs"]["leaflet_membrane"]
    window = run["reported_window_ps"]
    assert run["grouping"] == "leaflet" and run["reference_frame"] == "membrane"
    for system in ("membrane_nogl", "sdc4_gl"):
        expected = np.mean([system_d(system, s) for s in ("POPC",) * 30 + ("PSM",) * 10 + ("CHL1",) * 12
                            + ("GLYCO",) * 8])
        assert run["cells"][f"lower · {system}"]["mean"] == pytest.approx(expected, rel=.25)
    # The bilayer's collective drift is in the laboratory frame only.
    ratios = report["frame_ratios_lab_over_membrane"]["leaflet"]
    assert all(ratio > 1.3 for ratio in ratios.values())
    assert run["effects"]["lower"] and window[1] == 4 * window[0]
    for name in ("msd_leaflet_membrane", "alpha_leaflet_membrane", "fit_window_leaflet_membrane",
                 "diffusion_leaflet_membrane", "effects_leaflet_membrane", "msd_species_membrane",
                 "frames_leaflet", "frames_molecular_type"):
        assert (tmp_path / "qualification" / f"{name}.png").stat().st_size > 0
    assert "Qualified window" in (tmp_path / "qualification" / "qualification.md").read_text()


def test_factorial_names_must_be_study_systems(tmp_path):
    config = write_study(tmp_path, frames=10)
    with pytest.raises(ValueError, match="absent from .*: sdc4"):
        q.analyse(tmp_path / "missing", config, tmp_path / "out", ("sdc4", "membrane_gl", "sdc4_nogl", "membrane_nogl"))


def test_example_figures_match_their_receipt(tmp_path):
    from scripts.qualification import diffusion_examples as examples

    examples.check(examples.ROOT)
    assets = tmp_path / examples.ASSETS
    shutil.copytree(examples.ROOT / examples.ASSETS, assets)
    (assets / "extra.png").write_bytes(b"")
    with pytest.raises(ValueError, match="differ from their receipt"):
        examples.check(tmp_path)
    (assets / "extra.png").unlink()
    (assets / "frames_leaflet.png").write_bytes(b"stale")
    with pytest.raises(ValueError, match="Stale diffusion example frames_leaflet"):
        examples.check(tmp_path)
