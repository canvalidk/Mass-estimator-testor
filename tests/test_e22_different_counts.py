"""A physical mass distinguishes two ordered E22 sets with identical (K,c)."""

import math

import pytest
from scipy.optimize import brentq
from scipy.special import betaincc
from scipy.stats import chi2

from explore.e21_positive_sublevel import State, scalar


def test_distinct_final_cutoff_at_identical_cost_curve_and_effective_count():
    scatter = -2*math.log(4/81)
    shared = 8*math.sqrt(scatter/2)
    states = []
    for weights in [(2/9, 2/9), (2/3, 2/3, 1/9)]:
        rows = [scalar(shared, shared, 1, 1)]
        for weight in weights:
            component = math.sqrt(-math.log(weight))
            rows.append(scalar(component, -component, 1, 1))
        states.append(State.from_readings(rows))

    three, four = states
    assert three.M_eff == pytest.approx(four.M_eff, abs=2e-14)
    assert three.K == pytest.approx(four.K, abs=2e-13)
    angle = math.pi/4+math.asin(1/3)
    observed = three.eval_k(angle)
    fitted = 65*scatter-observed
    assert observed == pytest.approx(8*scatter)

    # Independently minimize each realized conditional curve over the physical
    # arc, then invert that minimum separately for each sign of its cosine.
    def rank_contribution(max_shift):
        def residual_above_minimum(cosine):
            cross = math.sqrt(observed*fitted)*cosine
            optimum = .5*math.atan2(2*cross, fitted-observed)
            shift = min(optimum, max_shift)
            return (observed*math.cos(shift)**2 + fitted*math.sin(shift)**2
                    - cross*math.sin(2*shift) - scatter)

        critical_cosine = brentq(residual_above_minimum, 0, 1)
        return .5*betaincc(.5, 1, critical_cosine**2)

    three_rank = rank_contribution(angle)+rank_contribution(math.pi/2-angle)
    assert three_rank == pytest.approx(1-7/math.sqrt(57))
    assert three_rank > .05

    # The four-row whole-line rank at 7B is an upper bound for the physical
    # rank at every cost >= 7B, including any larger cost in the ordered cut.
    critical_squared = (1-1/7)*(1-1/58)
    assert betaincc(.5, 1.5, critical_squared) < .048
    assert scatter+chi2.ppf(.95, 1) < 7*scatter < observed
