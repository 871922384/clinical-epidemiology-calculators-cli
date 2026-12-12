"""Person-time incidence density, rate ratios and rate differences."""

from __future__ import annotations

import math
from typing import Any

from .mathx import binom_cdf, gamma_p, gamma_ppf, normal_ppf, poisson_cdf

__all__ = ["person_time", "rate_ci", "binomial_ci"]


def _bisect(func, target: float, low: float, high: float, increasing: bool) -> float:
    for _ in range(200):
        mid = 0.5 * (low + high)
        value = func(mid)
        if (value < target) == increasing:
            low = mid
        else:
            high = mid
    return 0.5 * (low + high)


def rate_ci(events: int | float, person_time: float, alpha: float = 0.05) -> dict[str, Any]:
    """Exact and mid-P confidence intervals for a single incidence rate."""

    if events < 0:
        raise ValueError("events must be non-negative")
    if person_time <= 0:
        raise ValueError("person time must be positive")
    if not 0.0 < alpha < 1.0:
        raise ValueError("alpha must be in (0, 1)")

    d = float(events)
    rate = d / person_time

    if d > 0:
        exact_lower = gamma_ppf(alpha / 2.0, d) / person_time
    else:
        exact_lower = 0.0
    exact_upper = gamma_ppf(1.0 - alpha / 2.0, d + 1.0) / person_time

    def pmf(mu: float) -> float:
        if mu <= 0.0:
            return 1.0 if d == 0 else 0.0
        return math.exp(-mu + d * math.log(mu) - math.lgamma(d + 1.0))

    def lower_eq(mu: float) -> float:
        return gamma_p(d + 1.0, mu) + 0.5 * pmf(mu)

    def upper_eq(mu: float) -> float:
        return poisson_cdf(int(d) - 1, mu) + 0.5 * pmf(mu)

    if d == 0:
        mid_lower = 0.0
    else:
        hi = max(4.0 * (d + 1.0), 10.0)
        while lower_eq(hi) < alpha / 2.0:
            hi *= 2.0
        mid_lower = _bisect(lower_eq, alpha / 2.0, 0.0, hi, increasing=True) / person_time

    hi = max(4.0 * (d + 1.0), 10.0)
    while upper_eq(hi) > alpha / 2.0:
        hi *= 2.0
    mid_upper = _bisect(upper_eq, alpha / 2.0, 0.0, hi, increasing=False) / person_time

    return {
        "estimate": rate,
        "events": d,
        "person_time": person_time,
        "exact_ci": {"lower": exact_lower, "upper": exact_upper},
        "mid_p_ci": {"lower": mid_lower, "upper": mid_upper},
    }


def binomial_ci(x: int, n: int, alpha: float = 0.05) -> dict[str, float]:
    """Clopper-Pearson exact interval for a binomial proportion."""

    if n <= 0:
        raise ValueError("n must be positive")
    if x < 0 or x > n:
        raise ValueError("x must be between 0 and n")
    if not 0.0 < alpha < 1.0:
        raise ValueError("alpha must be in (0, 1)")
    if x == 0:
        lower = 0.0
    else:
        lower = _bisect(
            lambda p: binom_cdf(x - 1, n, p),
            1.0 - alpha / 2.0,
            0.0,
            1.0,
            increasing=False,
        )
    if x == n:
        upper = 1.0
    else:
        upper = _bisect(
            lambda p: binom_cdf(x, n, p),
            alpha / 2.0,
            0.0,
            1.0,
            increasing=False,
        )
    return {"lower": lower, "upper": upper}


def person_time(
    events1: int,
    time1: float,
    events2: int,
    time2: float,
    alpha: float = 0.05,
) -> dict[str, Any]:
    """Two-group incidence density analysis with IRR and IRD intervals."""

    group1 = rate_ci(events1, time1, alpha)
    group2 = rate_ci(events2, time2, alpha)

    rate1 = group1["estimate"]
    rate2 = group2["estimate"]
    z = normal_ppf(1.0 - alpha / 2.0)

    if rate2 > 0.0:
        irr = rate1 / rate2
        log_se = math.sqrt((1.0 / events1 if events1 > 0 else float("inf")) + (1.0 / events2 if events2 > 0 else float("inf")))
        if math.isfinite(log_se) and events1 > 0 and events2 > 0:
            wald = {
                "lower": math.exp(math.log(irr) - z * log_se),
                "upper": math.exp(math.log(irr) + z * log_se),
            }
        else:
            wald = {"lower": None, "upper": None}
    else:
        irr = float("nan")
        log_se = float("nan")
        wald = {"lower": None, "upper": None}

    total = events1 + events2
    if total > 0 and time1 > 0 and time2 > 0:
        p_hat = events1 / total
        pi_ci = binomial_ci(events1, total, alpha)

        def to_ratio(pi: float) -> float:
            if pi <= 0.0:
                return 0.0
            if pi >= 1.0:
                return float("inf")
            return pi * time2 / ((1.0 - pi) * time1)

        exact = {"lower": to_ratio(pi_ci["lower"]), "upper": to_ratio(pi_ci["upper"])}
    else:
        p_hat = float("nan")
        exact = {"lower": None, "upper": None}

    ird = rate1 - rate2
    ird_var = (events1 / (time1 * time1) if time1 > 0 else 0.0) + (
        events2 / (time2 * time2) if time2 > 0 else 0.0
    )
    ird_ci = {
        "lower": ird - z * math.sqrt(ird_var),
        "upper": ird + z * math.sqrt(ird_var),
    }

    return {
        "engine": "person-time",
        "alpha": alpha,
        "groups": [
            {"label": "group1", **group1},
            {"label": "group2", **group2},
        ],
        "irr": {
            "estimate": irr,
            "log_se": log_se,
            "ci_lower": wald["lower"],
            "ci_upper": wald["upper"],
            "ci_lower_exact": exact["lower"],
            "ci_upper_exact": exact["upper"],
            "method": "Wald log and exact conditional binomial",
        },
        "ird": {
            "estimate": ird,
            "variance": ird_var,
            "ci_lower": ird_ci["lower"],
            "ci_upper": ird_ci["upper"],
            "method": "Wald",
        },
        "conditional_probability": p_hat,
    }
