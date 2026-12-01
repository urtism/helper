"""Exact binomial bounds and Poisson FAF reconstruction for population policies.

The upper Clopper-Pearson bound is Beta(confidence; AC+1, AN-AC).
The lower bound is Beta(1-confidence; AC, AN-AC+1).
Implementation uses a continued fraction for the regularized incomplete beta
and bracketed inversion; no normal/Poisson approximation or runtime dependency.
Reference: NIST e-Handbook, exact binomial confidence bounds, section 7.2.4.
"""
from functools import lru_cache
import math


VERSION = "helper-binomial-upper-1.0"
METHOD = "CLOPPER_PEARSON_ONE_SIDED"
SOURCE = "https://www.itl.nist.gov/div898/handbook/prc/section2/prc241.htm"


def _log_beta(a, b):
    # Both parameters are positive integers. Avoid subtracting nearly equal
    # lgamma values for rare alleles in very large population samples.
    small, large = min(a, b), max(a, b)
    if small <= 256:
        return math.lgamma(small) - math.fsum(math.log(large + i) for i in range(small))
    return math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b)


def _fraction(a, b, x):
    tiny, epsilon = 1e-300, 3e-14
    def nonzero(value):
        return value if abs(value) >= tiny else math.copysign(tiny, value)
    c = 1.0
    d = 1.0 / nonzero(1.0 - (a + b) * x / (a + 1))
    value = d
    for step in range(1, 1001):
        twice = 2 * step
        coefficients = (step * (b - step) * x / ((a - 1 + twice) * (a + twice)),
                        -(a + step) * (a + b + step) * x / ((a + twice) * (a + 1 + twice)))
        for coefficient in coefficients:
            d = 1.0 / nonzero(1.0 + coefficient * d)
            c = nonzero(1.0 + coefficient / c)
            delta = d * c
            value *= delta
        if abs(delta - 1.0) <= epsilon:
            return value
    raise ValueError("Il calcolo dell'intervallo binomiale non converge")


def _cdf(x, a, b, log_beta):
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    front = math.exp(a * math.log(x) + b * math.log1p(-x) - log_beta)
    if x < (a + 1) / (a + b + 2):
        return front * _fraction(a, b, x) / a
    return 1.0 - front * _fraction(b, a, 1.0 - x) / b


@lru_cache(maxsize=8192, typed=True)
def binomial_upper(ac, an, confidence=.95):
    """Return a conservative upper bracket of the one-sided exact bound."""
    if type(ac) is not int or type(an) is not int or not 0 <= ac <= an or an < 1:
        raise ValueError("AC/AN non validi per l'intervallo binomiale")
    if (not isinstance(confidence, (int, float)) or isinstance(confidence, bool)
            or not math.isfinite(confidence) or not 0 < confidence < 1):
        raise ValueError("Livello di confidenza non valido")
    if ac == an:
        return 1.0
    if ac == 0:
        return -math.expm1(math.log1p(-confidence) / an)
    a, b = ac + 1, an - ac
    log_beta = _log_beta(a, b)
    lower, upper = ac / an, 1.0
    for _ in range(80):
        midpoint = (lower + upper) / 2
        if _cdf(midpoint, a, b, log_beta) < confidence:
            lower = midpoint
        else:
            upper = midpoint
        if upper - lower <= 1e-15:
            break
    return upper


@lru_cache(maxsize=8192, typed=True)
def binomial_lower(ac, an, confidence=.95):
    """Conservative lower bracket, without subtracting a near-one quantile."""
    if type(ac) is not int or type(an) is not int or not 0 <= ac <= an or an < 1:
        raise ValueError("AC/AN non validi per l'intervallo binomiale")
    if (not isinstance(confidence, (int, float)) or isinstance(confidence, bool)
            or not math.isfinite(confidence) or not 0 < confidence < 1):
        raise ValueError("Livello di confidenza non valido")
    if ac == 0:
        return 0.0
    if ac == an:
        return math.exp(math.log1p(-confidence) / an)
    a, b = ac, an - ac + 1
    log_beta = _log_beta(a, b)
    lower, upper = 0.0, ac / an
    for _ in range(100):
        midpoint = (lower + upper) / 2
        if _cdf(midpoint, a, b, log_beta) < 1 - confidence:
            lower = midpoint
        else:
            upper = midpoint
        if upper - lower <= 1e-16:
            break
    return lower


FAF_VERSION = "helper-poisson-faf-1.0"
FAF_SOURCE = "https://github.com/hail-is/hail/blob/1361ae083631a5da2f40cd75a43bc4d87399d65c/hail/hail/src/is/hail/experimental/package.scala"
FAF_PRECISION = 1e-6  # Hail calcFilterAlleleFreq's AF stepping precision.


def _gamma_lower(a, x):
    """Regularized lower gamma for x <= a, used to invert the Poisson bound."""
    if x == 0:
        return 0.0
    if a > 256:
        delta = (x - a) / a
        if delta <= -1:
            return 0.0
        # Stirling form avoids cancellation of a*log(x), x and lgamma(a).
        log_front = (a * math.log1p(delta) - (x - a) + .5 * math.log(a)
                     - .5 * math.log(2 * math.pi) - 1 / (12 * a) + 1 / (360 * a ** 3))
    else:
        log_front = a * math.log(x) - x - math.lgamma(a)
    term = total = 1 / a
    for step in range(1, 100001):
        term *= x / (a + step)
        total += term
        if term <= total * 2e-15:
            return math.exp(log_front) * total
    raise ValueError("Il calcolo della FAF Poisson non converge")


@lru_cache(maxsize=8192, typed=True)
def poisson_faf_interval(ac, an):
    """Enclose Hail FAF95 without claiming to reproduce its rounded point value.

    The continuous boundary is qgamma(.05, shape=AC)/AN. Hail's stepping
    returns a point up to 1e-6 below it; AC<=1 is explicitly zero in Hail.
    Return the whole reconstruction interval so thresholds near a boundary
    remain non-evaluable rather than depending on implementation rounding.
    """
    if type(ac) is not int or type(an) is not int or not 0 <= ac <= an or not 0 < an <= 2147483647:
        raise ValueError("AC/AN non validi per la FAF95 Poisson")
    if ac <= 1:
        return 0.0, 0.0
    lower, upper = 0.0, float(ac)
    for _ in range(80):
        midpoint = (lower + upper) / 2
        if _gamma_lower(ac, midpoint) < .05:
            lower = midpoint
        else:
            upper = midpoint
        if upper - lower <= 2e-14 * max(1, midpoint):
            break
    # Small numerical margin is distinct from the much larger Hail AF step.
    return max(0.0, lower / an - FAF_PRECISION - 1e-14), min(ac / an, upper / an + 1e-14)
