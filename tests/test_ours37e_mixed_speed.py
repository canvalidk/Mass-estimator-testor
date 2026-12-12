"""The batched refits preserve seeded tail counts from the scalar path."""
import math
import random
import sys

import pytest

from met.ours37e import Reading, Evidence, _heterogeneous_clr_p, isotropic, p_value, scalar


@pytest.mark.parametrize("push", [0.0, 3.0, 1000.0])
def test_seeded_mixed_refits(monkeypatch, push):
    pytest.importorskip("numpy")
    anisotropic = ((1.0, 0.3, 0.0, 0.1), (0.3, 1.6, 0.2, 0.1),
                   (0.0, 0.2, 0.8, 0.3), (0.1, 0.1, 0.3, 1.4))
    readings = [scalar(2 * push + 0.1, push - 0.3, 0.4, 1.3),
                Reading((2 * push - 0.5, 1.3), (push + 0.4, -0.2), anisotropic),
                isotropic((2 * push + 0.3, -0.6, 0.2), (push, 0.1, -0.3), 1.5, 0.5)]
    ev = Evidence.from_readings(readings, grid=41)
    k_min = ev.extrema()[1]
    mass = 2.0 + 2.0 / (push + 1)
    args = ev, ev.angle_of(mass), k_min
    geom = {}
    actual = [_heterogeneous_clr_p(*args, geom, draws=101, seed=seed) for seed in (827, 827, 913)]
    assert actual[0] == actual[1]
    with monkeypatch.context() as patch:
        patch.setitem(sys.modules, "met.ours37e_mixed", None)
        expected = [_heterogeneous_clr_p(*args, draws=101, seed=seed) for seed in (827, 913)]
    assert actual[::2] == expected


def test_repeated_mixed_instruments_keep_draw_order(monkeypatch):
    pytest.importorskip("numpy")
    readings = [scalar(5.2, 2.7, 0.4, 0.8), scalar(4.3, 2.3, 0.7, 0.3)] * 5
    kwargs = {"draws": 31, "seed": 541, "grid": 31}
    accelerated = p_value(readings, 1.8, **kwargs)
    monkeypatch.setitem(sys.modules, "met.ours37e_mixed", None)
    assert accelerated == p_value(readings, 1.8, **kwargs)


@pytest.mark.parametrize("use_arrays", [True, False])
def test_high_push_off_grid_refit_includes_two_nearby_competitors(monkeypatch, use_arrays):
    if not use_arrays:
        monkeypatch.setitem(sys.modules, "met.ours37e_mixed", None)
    # Both observed readings agree at m=2, so the observed minimum is exactly 0.
    inputs = [(2000., 1000., 1., 1.), (2000., 1000., 2., 1.)]
    candidate, seed, draws = 2.001, 7341, 99

    def cost(readings, mass):
        return sum((f - mass * a)**2 / (sf**2 + (mass * sa)**2)
                   for f, a, sf, sa in readings)

    observed = cost(inputs, candidate)
    rng = random.Random(seed)
    hits = 0
    for _ in range(draws):
        sample = []
        for f, a, sf, sa in inputs:
            # Resolve the whitened scalar pair along/outward from the candidate's line.
            length = math.hypot(candidate / sf, 1 / sa)
            u, v = candidate / sf / length, 1 / sa / length
            along = u * f / sf + v * a / sa
            residual = rng.gauss(0., 1.)
            sample.append(((u * along + v * residual) * sf, (v * along - u * residual) * sa, sf, sa))
        two_fits = min(cost(sample, candidate - 0.001), cost(sample, candidate + 0.001))
        hits += cost(sample, candidate) - two_fits >= observed - 1e-9
    # Full minimization must achieve at least these improvements, draw by draw.
    lower_bound = (1 + hits) / (1 + draws)
    measured = p_value([scalar(*item) for item in inputs], candidate, draws=draws, seed=seed)
    assert measured >= lower_bound  # PR #8: 0.01 versus 0.58
