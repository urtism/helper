"""Independent R qbeta oracles for exact, one-sided population upper bounds."""
import math

import pytest

from helper_next.core.acmg_population_statistics import binomial_upper
from helper_next.core.acmg_population_statistics import poisson_faf_interval


@pytest.mark.parametrize("ac,an,expected", [
    (0, 120001, 2.4963915973983817e-5),
    (1, 120000, 3.9531587645207524e-5),
    (2, 160000, 3.9348181908976452e-5),
    (3, 195000, 3.9761856513496630e-5),
    (4, 230000, 3.9797462945109424e-5),
    (4, 20, .40102811733197463),
    (10, 1000000, 1.6962160188380929e-5),
    (1000, 1000000, .0010535748774544362),
    (500000, 1000000, .50082292605052303),
    (1, 2000000000, 2.3719322569752402e-9),
    (999, 1000, .99994870802109104),
])
def test_matches_independent_r_qbeta_95_percent_quantiles(ac, an, expected):
    # Base R: qbeta(.95, ac + 1, an - ac). No optional dependency in production.
    assert binomial_upper(ac, an) == pytest.approx(expected, rel=1e-10, abs=2e-15)


def test_endpoint_formula_and_one_sided_tail_probability():
    assert binomial_upper(20, 20) == 1
    assert binomial_upper(0, 20) == pytest.approx(1 - .05 ** (1 / 20))
    ac, an = 4, 20
    upper = binomial_upper(ac, an)
    tail = sum(math.comb(an, k) * upper ** k * (1 - upper) ** (an - k) for k in range(ac + 1))
    assert tail == pytest.approx(.05, abs=1e-13)  # Not a two-sided 97.5% bound.
    assert binomial_upper(ac, an, .975) > upper


def test_bound_increases_with_ac_and_decreases_with_an():
    assert binomial_upper(1, 120000) < binomial_upper(2, 120000)
    assert binomial_upper(1, 120001) < binomial_upper(1, 120000)


@pytest.mark.parametrize("ac,an,confidence", [
    (True, 120000, .95), (1.0, 120000, .95), (1, 120000.0, .95),
    (-1, 10, .95), (11, 10, .95), (0, 0, .95), (1, 10, True),
    (1, 10, 0), (1, 10, 1), (1, 10, float("nan")), (1, 10, "0.95"),
])
def test_invalid_inputs_cannot_reuse_cached_valid_integer_counts(ac, an, confidence):
    binomial_upper(1, 120000, .95)
    with pytest.raises(ValueError):
        binomial_upper(ac, an, confidence)


@pytest.mark.parametrize("ac,an,expected", [
    (2, 100000, 3.5536151069866207e-6),
    (3, 200000, 4.0884572358197668e-6),
    (10, 1000000, 5.4254056970912919e-6),
    (200, 91078, .001946908002295189),
    (500000, 1000000, .49883748163823688),
])
def test_poisson_reconstruction_encloses_independent_r_qgamma_boundary(ac, an, expected):
    # R qgamma(.05, shape=ac)/an, before Hail's AF stepping precision.
    lower, upper = poisson_faf_interval(ac, an)
    assert lower <= expected <= upper
    assert upper == pytest.approx(expected, rel=1e-10, abs=2e-14)
    assert upper - lower == pytest.approx(1e-6, abs=4e-14)


def test_poisson_singletons_are_zero_not_a_standard_lower_confidence_limit():
    assert poisson_faf_interval(0, 100000) == (0, 0)
    assert poisson_faf_interval(1, 100000) == (0, 0)


@pytest.mark.parametrize("ac,an", [(True, 100000), (2.0, 100000), (2, 100000.0), (-1, 1000), (1001, 1000), (0, 0), (2, 2147483648)])
def test_poisson_reconstruction_rejects_invalid_or_unreviewed_count_range(ac, an):
    poisson_faf_interval(2, 100000)
    with pytest.raises(ValueError):
        poisson_faf_interval(ac, an)
