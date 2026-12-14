"""Smoke-test the two one-body replays through the tester's preset interface."""
import json
from pathlib import Path

import pytest

from met import preset
from met.runner import run

PRESETS = Path(__file__).resolve().parents[1] / "presets"


@pytest.mark.parametrize("protocol", ["coverage", "benchmark", "success", "shared_total"])
def test_seeded_replay(tmp_path, protocol):
    source = PRESETS / f"ours37e_{protocol}.yaml"
    folder, first = run(source, tmp_path, replicates=2, progress=None, workers=1)
    other, second = run(folder / "preset.yaml", tmp_path, progress=None)
    assert folder != other
    assert first["effective"] == second["preset"]
    assert json.loads((folder / "run.json").read_text(encoding="utf8")) == first
    assert (folder / "summary.md").read_bytes() == (other / "summary.md").read_bytes()
    if protocol == "coverage":
        assert len(first["cells"]) == 27
        assert first["cells"] == second["cells"]
        assert all(row["series"] == 2 for row in first["cells"])
    elif protocol == "shared_total":
        assert first["cells"] == second["cells"]
        assert {row["total"] for row in first["cells"]} == {.8, 1., 1.2}
        assert all(row["series"] == 2 for row in first["cells"])
    elif protocol == "success":
        assert len(first["cells"]) == 54
        assert first["cells"] == second["cells"]
        assert set(first["cells"][0]["coverage"]) == {"ours37c", "ours37d", "ours37e"}
    else:
        assert first["arc_series"] == first["mixed_series"] == 2
        assert "REGIME 4:" in first["table"] and "REGIME 5:" not in first["table"]


@pytest.mark.parametrize("overrides", [{"seed": -1}, {"replicates": True}, {"protocol": "typo"}, {"other": 1}])
def test_invalid_study(overrides):
    spec = preset.load(PRESETS / "ours37e_coverage.yaml")
    with pytest.raises(ValueError):
        preset.validate(dict(spec, **overrides))


def test_success_test_decisions_match_direct_candidate_evaluation():
    import math
    import numpy as np

    from met.ours37e import isotropic, prepare_p_value
    from tools import success_test as t88

    rng = np.random.default_rng(2026121202)
    for n, phi, push in [(2, 0.2, 0.), (10, math.pi/4, 2.), (2, 1.3, 1000.)]:
        forces, accels = t88.draw(rng, 12, n, 3, phi, push)
        state = t88.read(forces, accels)
        # Include false masses so the test exercises both possible decisions.
        for angle in (0.2, math.pi/4, 1.3):
            batch = t88.keeps("ours37e", state, angle)
            for f, a, kept in zip(forces, accels, batch):
                readings = [isotropic(x, y, 1., 1.) for x, y in zip(f, a)]
                assert kept == (prepare_p_value(readings)(math.tan(angle)) > .05)
