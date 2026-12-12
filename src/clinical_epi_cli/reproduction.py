"""Reproduction-number conversions from exponential growth rates."""

from __future__ import annotations

import math
from typing import Any

__all__ = ["reproduction_number"]

_METHODS = {"fixed-generation", "gamma", "exponential"}


def _r0_from_r(r: float, mean: float, sd: float, method: str) -> float:
    if method == "fixed-generation":
        return math.exp(r * mean)
    if method == "exponential":
        return 1.0 + r * mean
    # Gamma generation interval with shape mean^2 / sd^2.
    shape = (mean * mean) / (sd * sd)
    return (1.0 + r * sd * sd / mean) ** shape


def _r_from_r0(r0: float, mean: float, sd: float, method: str) -> float:
    if r0 <= 0.0:
        raise ValueError("R0 must be positive")
    if method == "fixed-generation":
        return math.log(r0) / mean
    if method == "exponential":
        return (r0 - 1.0) / mean
    shape = (mean * mean) / (sd * sd)
    return (r0 ** (1.0 / shape) - 1.0) * mean / (sd * sd)


def reproduction_number(
    mean_interval: float,
    sd_interval: float | None = None,
    r: float | None = None,
    r0: float | None = None,
    method: str = "gamma",
    r_ci_lower: float | None = None,
    r_ci_upper: float | None = None,
) -> dict[str, Any]:
    """Wallinga-Lipsitch conversion between the growth rate and ``R0``.

    ``R0 = 1 / E[exp(-r * T)]`` where ``T`` follows the generation-interval
    distribution.  A fixed interval gives ``exp(r * mean)``; a gamma interval
    with mean ``mu`` and standard deviation ``sigma`` gives
    ``(1 + r * sigma^2 / mu) ** (mu^2 / sigma^2)``.
    """

    if method not in _METHODS:
        raise ValueError(f"method must be one of {sorted(_METHODS)}")
    if mean_interval <= 0.0:
        raise ValueError("mean generation interval must be positive")
    if sd_interval is None:
        sd_interval = 0.0
    if sd_interval < 0.0:
        raise ValueError("generation interval SD must be non-negative")
    if method in {"gamma", "exponential"} and sd_interval <= 0.0:
        raise ValueError("gamma and exponential methods require a positive SD")
    if (r is None) == (r0 is None):
        raise ValueError("provide exactly one of r or r0")

    effective_method = method
    if method == "gamma" and sd_interval == 0.0:
        effective_method = "fixed-generation"

    if r is not None:
        growth = float(r)
        r0_value = _r0_from_r(growth, mean_interval, sd_interval, effective_method)
    else:
        r0_value = float(r0)  # type: ignore[arg-type]
        growth = _r_from_r0(r0_value, mean_interval, sd_interval, effective_method)

    if growth == 0.0:
        doubling = None
    else:
        doubling = math.log(2.0) / growth

    r0_ci = {"lower": None, "upper": None}
    if r_ci_lower is not None and r_ci_upper is not None:
        lo = _r0_from_r(float(r_ci_lower), mean_interval, sd_interval, effective_method)
        hi = _r0_from_r(float(r_ci_upper), mean_interval, sd_interval, effective_method)
        r0_ci = {"lower": min(lo, hi), "upper": max(lo, hi)}

    return {
        "engine": "reproduction-number",
        "method": effective_method,
        "generation_interval": {"mean": mean_interval, "sd": sd_interval},
        "growth_rate": growth,
        "doubling_time": doubling,
        "r0": r0_value,
        "r0_ci_from_r": r0_ci,
        "formula": (
            "R0 = exp(r * mu)"
            if effective_method == "fixed-generation"
            else (
                "R0 = 1 + r * mu"
                if effective_method == "exponential"
                else "R0 = (1 + r * sigma^2 / mu)^(mu^2 / sigma^2)"
            )
        ),
    }
