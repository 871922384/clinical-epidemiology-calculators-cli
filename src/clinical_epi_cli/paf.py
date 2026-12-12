"""Population attributable fraction (PAF) and exposure-attributable fraction."""

from __future__ import annotations

import math
from typing import Any

from .mathx import normal_ppf

__all__ = ["attributable_fraction"]


def _log_ci_paf(paf: float, variance: float, z: float) -> dict[str, float | None]:
    """Delta-method interval on ``log(1 - PAF)``, keeping PAF below one."""

    if not math.isfinite(paf) or not math.isfinite(variance) or variance < 0.0:
        return {"lower": None, "upper": None}
    if paf >= 1.0:
        return {"lower": None, "upper": 1.0}
    if paf <= 0.0:
        return {"lower": 0.0, "upper": None}
    se = math.sqrt(variance) / (1.0 - paf)
    base = math.log1p(-paf)
    return {
        "lower": 1.0 - math.exp(base + z * se),
        "upper": 1.0 - math.exp(base - z * se),
    }


def attributable_fraction(a: int, b: int, c: int, d: int, alpha: float = 0.05) -> dict[str, Any]:
    """Levin and Miettinen PAF, AF among the exposed, with delta-method intervals.

    ``a`` and ``c`` are exposed and unexposed cases; ``b`` and ``d`` are exposed
    and unexposed non-cases.  The exposure odds ratio approximates the risk
    ratio under the rare-outcome assumption used by case-control designs.
    """

    counts = [int(v) for v in (a, b, c, d)]
    if any(v < 0 for v in counts):
        raise ValueError("cell counts must be non-negative")
    if b + d <= 0:
        raise ValueError("at least one non-case is required to estimate exposure prevalence")
    if a + c <= 0:
        raise ValueError("at least one case is required")
    if not 0.0 < alpha < 1.0:
        raise ValueError("alpha must be in (0, 1)")

    a, b, c, d = counts
    z = normal_ppf(1.0 - alpha / 2.0)

    if b == 0 or c == 0:
        rr = float("inf") if a * d > 0 else float("nan")
    else:
        rr = (a * d) / (b * c)

    p_pop = b / (b + d)
    p_case = a / (a + c)

    if all(v > 0 for v in counts):
        var_ln_rr = 1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d
    else:
        var_ln_rr = float("nan")

    finite_rr = math.isfinite(rr) and rr > 0.0

    if finite_rr:
        k = rr - 1.0
        denom = 1.0 + p_pop * k
        paf_levin = p_pop * k / denom
        if math.isfinite(var_ln_rr):
            var_levin = ((k / (denom * denom)) ** 2) * (p_pop * (1.0 - p_pop) / (b + d)) + (
                (p_pop * rr / (denom * denom)) ** 2
            ) * var_ln_rr
        else:
            var_levin = float("nan")
        levin_ci = _log_ci_paf(paf_levin, var_levin, z)

        af_e = k / rr
        if math.isfinite(var_ln_rr):
            af_lower = 1.0 - math.exp(-math.log(rr) + z * math.sqrt(var_ln_rr))
            af_upper = 1.0 - math.exp(-math.log(rr) - z * math.sqrt(var_ln_rr))
        else:
            af_lower = af_upper = None

        paf_miettinen = p_case * k / rr
        if math.isfinite(var_ln_rr):
            var_miet = (((rr - 1.0) / rr) ** 2) * (p_case * (1.0 - p_case) / (a + c)) + (
                (p_case / rr) ** 2
            ) * var_ln_rr
        else:
            var_miet = float("nan")
        miet_ci = _log_ci_paf(paf_miettinen, var_miet, z)
    else:
        paf_levin = paf_miettinen = af_e = float("nan")
        var_levin = var_miet = float("nan")
        levin_ci = miet_ci = {"lower": None, "upper": None}
        af_lower = af_upper = None

    return {
        "engine": "paf",
        "alpha": alpha,
        "cells": {"a": a, "b": b, "c": c, "d": d},
        "risk_ratio": rr,
        "var_log_rr": var_ln_rr,
        "exposure_prevalence_population": p_pop,
        "exposure_prevalence_cases": p_case,
        "paf_levin": {
            "estimate": paf_levin,
            "variance": var_levin,
            "ci_lower": levin_ci["lower"],
            "ci_upper": levin_ci["upper"],
            "method": "Levin (1953) with delta-method interval",
        },
        "paf_miettinen": {
            "estimate": paf_miettinen,
            "variance": var_miet,
            "ci_lower": miet_ci["lower"],
            "ci_upper": miet_ci["upper"],
            "method": "Miettinen (1974) with delta-method interval",
        },
        "attributable_fraction_exposed": {
            "estimate": af_e,
            "ci_lower": af_lower,
            "ci_upper": af_upper,
            "method": "AF_e = (RR - 1) / RR",
        },
    }
