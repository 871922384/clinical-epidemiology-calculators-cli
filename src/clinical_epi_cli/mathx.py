"""Special functions used by the epidemiology engines.

Everything here is implemented with the Python standard library only.  The
routines are deliberately written as small, auditable numerical kernels so that
each published estimate can be traced back to a formula rather than to an
opaque third-party dependency.

Accuracy targets
----------------
* Regularised incomplete gamma / beta: ~1e-15 relative error.
* Quantile functions: bisection on the CDF to ~1e-14 relative error.
* Normal quantiles: :class:`statistics.NormalDist`, accurate to ~1e-15.
"""

from __future__ import annotations

import math
from statistics import NormalDist

__all__ = [
    "normal_cdf",
    "normal_ppf",
    "gamma_p",
    "gamma_q",
    "gamma_ppf",
    "chi2_cdf",
    "chi2_sf",
    "chi2_ppf",
    "betainc",
    "binom_cdf",
    "poisson_cdf",
    "poisson_sf",
]

_TINY = 1e-300
_EPS = 1e-16
_MAX_ITER = 100000

_NORM = NormalDist()


def normal_cdf(x: float) -> float:
    """Standard normal CDF."""

    return _NORM.cdf(x)


def normal_ppf(p: float) -> float:
    """Standard normal quantile (inverse CDF)."""

    if not 0.0 < p < 1.0:
        raise ValueError("p must be in (0, 1)")
    return _NORM.inv_cdf(p)


def _gamma_series(a: float, x: float) -> float:
    """Regularised lower incomplete gamma via the power series."""

    ap = a
    term = 1.0 / a
    total = term
    for _ in range(_MAX_ITER):
        ap += 1.0
        term *= x / ap
        total += term
        if abs(term) < abs(total) * _EPS:
            break
    return total * math.exp(-x + a * math.log(x) - math.lgamma(a))


def _gamma_cf(a: float, x: float) -> float:
    """Regularised upper incomplete gamma via the Lentz continued fraction."""

    b = x + 1.0 - a
    c = 1.0 / _TINY
    d = 1.0 / b
    h = d
    for i in range(1, _MAX_ITER):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < _TINY:
            d = _TINY
        c = b + an / c
        if abs(c) < _TINY:
            c = _TINY
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < _EPS:
            break
    return math.exp(-x + a * math.log(x) - math.lgamma(a)) * h


def gamma_p(a: float, x: float) -> float:
    """Regularised lower incomplete gamma ``P(a, x)``."""

    if a <= 0.0:
        raise ValueError("shape parameter a must be positive")
    if x <= 0.0:
        return 0.0
    if math.isinf(x):
        return 1.0
    if x < a + 1.0:
        return _gamma_series(a, x)
    return 1.0 - _gamma_cf(a, x)


def gamma_q(a: float, x: float) -> float:
    """Regularised upper incomplete gamma ``Q(a, x) = 1 - P(a, x)``."""

    if a <= 0.0:
        raise ValueError("shape parameter a must be positive")
    if x <= 0.0:
        return 1.0
    if math.isinf(x):
        return 0.0
    if x < a + 1.0:
        return 1.0 - _gamma_series(a, x)
    return _gamma_cf(a, x)


def gamma_ppf(p: float, a: float) -> float:
    """Gamma quantile for shape ``a`` and unit scale.

    Uses a Wilson-Hilferty starting bracket followed by bisection on the CDF,
    which keeps the result monotone and accurate to roughly 1e-14 relative even
    for very large shape parameters (e.g. ``2 * cases`` in Poisson limits).
    """

    if a <= 0.0:
        raise ValueError("shape parameter a must be positive")
    if not 0.0 < p < 1.0:
        raise ValueError("p must be in (0, 1)")

    z = normal_ppf(p)
    guess = a * (1.0 - 1.0 / (9.0 * a) + z / (3.0 * math.sqrt(a))) ** 3
    if guess <= 0.0:
        guess = 1e-12

    lo = 0.0
    hi = max(guess * 2.0, a, 1.0)
    while gamma_p(a, hi) < p:
        hi *= 2.0

    for _ in range(220):
        mid = 0.5 * (lo + hi)
        if gamma_p(a, mid) < p:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def chi2_cdf(x: float, df: float) -> float:
    """Chi-square CDF."""

    if df <= 0.0:
        raise ValueError("df must be positive")
    return gamma_p(df / 2.0, x / 2.0)


def chi2_sf(x: float, df: float) -> float:
    """Chi-square survival function (upper tail)."""

    if df <= 0.0:
        raise ValueError("df must be positive")
    return gamma_q(df / 2.0, x / 2.0)


def chi2_ppf(p: float, df: float) -> float:
    """Chi-square quantile."""

    if df <= 0.0:
        raise ValueError("df must be positive")
    return 2.0 * gamma_ppf(p, df / 2.0)


def _betacf(a: float, b: float, x: float) -> float:
    """Continued fraction for the incomplete beta function (Lentz)."""

    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < _TINY:
        d = _TINY
    d = 1.0 / d
    h = d
    for m in range(1, _MAX_ITER):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < _TINY:
            d = _TINY
        c = 1.0 + aa / c
        if abs(c) < _TINY:
            c = _TINY
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < _TINY:
            d = _TINY
        c = 1.0 + aa / c
        if abs(c) < _TINY:
            c = _TINY
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < _EPS:
            break
    return h


def betainc(a: float, b: float, x: float) -> float:
    """Regularised incomplete beta function ``I_x(a, b)``."""

    if a <= 0.0 or b <= 0.0:
        raise ValueError("a and b must be positive")
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    log_front = (
        a * math.log(x)
        + b * math.log1p(-x)
        - (math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b))
    )
    front = math.exp(log_front)
    if x < (a + 1.0) / (a + b + 2.0):
        return front * _betacf(a, b, x) / a
    return 1.0 - front * _betacf(b, a, 1.0 - x) / b


def binom_cdf(k: int, n: int, p: float) -> float:
    """``P(X <= k)`` for ``X ~ Binomial(n, p)``."""

    if n < 0:
        raise ValueError("n must be non-negative")
    if p < 0.0 or p > 1.0:
        raise ValueError("p must be in [0, 1]")
    if k < 0:
        return 0.0
    if k >= n:
        return 1.0
    if p == 0.0:
        return 1.0
    if p == 1.0:
        return 0.0
    return betainc(n - k, k + 1.0, 1.0 - p)


def poisson_cdf(k: int, mu: float) -> float:
    """``P(X <= k)`` for ``X ~ Poisson(mu)``."""

    if mu < 0.0:
        raise ValueError("mu must be non-negative")
    if k < 0:
        return 0.0
    if mu == 0.0:
        return 1.0
    return gamma_q(k + 1.0, mu)


def poisson_sf(k: int, mu: float) -> float:
    """``P(X >= k)`` for ``X ~ Poisson(mu)``."""

    if mu < 0.0:
        raise ValueError("mu must be non-negative")
    if k <= 0:
        return 1.0
    if mu == 0.0:
        return 0.0
    return gamma_p(k, mu)
