"""McNemar paired binary analysis."""

from __future__ import annotations

import math
from typing import Any

from .mathx import binom_cdf, chi2_sf, normal_ppf
from .person_time import binomial_ci

__all__ = ["mcnemar"]


def mcnemar(b: int, c: int, alpha: float = 0.05, correct: bool = True) -> dict[str, Any]:
    """McNemar odds ratio, asymptotic and exact intervals, and exact binomial p.

    ``b`` and ``c`` are the two discordant pair counts.
    """

    b = int(b)
    c = int(c)
    if b < 0 or c < 0:
        raise ValueError("discordant counts must be non-negative")
    if not 0.0 < alpha < 1.0:
        raise ValueError("alpha must be in (0, 1)")

    n = b + c
    z = normal_ppf(1.0 - alpha / 2.0)

    if c > 0:
        odds_ratio = b / c
        if b > 0:
            se = math.sqrt(1.0 / b + 1.0 / c)
            wald = {
                "lower": math.exp(math.log(odds_ratio) - z * se),
                "upper": math.exp(math.log(odds_ratio) + z * se),
            }
        else:
            wald = {"lower": 0.0, "upper": None}
    else:
        odds_ratio = float("inf") if b > 0 else float("nan")
        wald = {"lower": None, "upper": None}

    if n > 0:
        pi_ci = binomial_ci(b, n, alpha)

        def to_or(pi: float) -> float | None:
            if pi <= 0.0:
                return 0.0
            if pi >= 1.0:
                return None
            return pi / (1.0 - pi)

        exact_ci = {"lower": to_or(pi_ci["lower"]), "upper": to_or(pi_ci["upper"])}
        tail_low = binom_cdf(b, n, 0.5)
        tail_high = 1.0 - binom_cdf(b - 1, n, 0.5)
        exact_p = min(1.0, 2.0 * min(tail_low, tail_high))
        if b + c >= 1:
            diff = abs(b - c)
            statistic_cc = max(diff - 1.0, 0.0) ** 2 / n
            statistic = diff * diff / n
        else:
            statistic = statistic_cc = float("nan")
    else:
        exact_ci = {"lower": None, "upper": None}
        exact_p = 1.0
        statistic = statistic_cc = float("nan")

    chi2_p = chi2_sf(statistic, 1.0) if math.isfinite(statistic) else float("nan")
    chi2_p_cc = chi2_sf(statistic_cc, 1.0) if math.isfinite(statistic_cc) else float("nan")

    return {
        "engine": "mcnemar",
        "alpha": alpha,
        "discordant": {"b": b, "c": c, "pairs": n},
        "odds_ratio": {
            "estimate": odds_ratio,
            "ci_lower_wald": wald["lower"],
            "ci_upper_wald": wald["upper"],
            "ci_lower_exact": exact_ci["lower"],
            "ci_upper_exact": exact_ci["upper"],
            "method": "Wald log and exact conditional binomial",
        },
        "chi_square": {
            "statistic": statistic,
            "p_value": chi2_p,
            "statistic_continuity": statistic_cc,
            "p_value_continuity": chi2_p_cc,
            "df": 1,
        },
        "exact_binomial_p": exact_p,
        "continuity_correction": bool(correct),
    }
