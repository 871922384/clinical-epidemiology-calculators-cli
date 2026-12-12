"""Direct and indirect age/disease standardisation."""

from __future__ import annotations

import math
from typing import Any, Iterable, Mapping

from .mathx import gamma_ppf, normal_ppf

__all__ = ["direct_standardize", "indirect_standardize"]


def _rows(rows: Iterable[Mapping[str, float]]) -> list[dict[str, float]]:
    clean = []
    for index, row in enumerate(rows):
        try:
            cases = float(row["cases"])
            pop = float(row["population"])
        except KeyError as exc:  # pragma: no cover - defensive
            raise ValueError(f"row {index} needs cases and population") from exc
        if cases < 0 or pop < 0:
            raise ValueError(f"row {index} has a negative count")
        clean.append({**row, "cases": cases, "population": pop})
    if not clean:
        raise ValueError("at least one age group is required")
    return clean


def direct_standardize(
    rows: Iterable[Mapping[str, float]],
    alpha: float = 0.05,
) -> dict[str, Any]:
    """Directly age-standardised rate with a Fay-Feuer gamma interval."""

    if not 0.0 < alpha < 1.0:
        raise ValueError("alpha must be in (0, 1)")
    clean = _rows(rows)
    for index, row in enumerate(clean):
        if "weight" not in row:
            raise ValueError(f"row {index} needs a standard-population weight")
        if row["weight"] < 0:
            raise ValueError(f"row {index} has a negative weight")

    total_w = sum(r["weight"] for r in clean)
    if total_w <= 0.0:
        raise ValueError("standard weights must sum to a positive value")

    weighted = 0.0
    variance_num = 0.0
    total_cases = 0.0
    total_pop = 0.0
    groups = []
    for row in clean:
        cases = row["cases"]
        pop = row["population"]
        weight = row["weight"]
        total_cases += cases
        total_pop += pop
        rate = cases / pop if pop > 0 else 0.0
        weighted += weight * rate
        if pop > 0:
            variance_num += weight * weight * cases / (pop * pop)
        groups.append(
            {
                "label": row.get("label", ""),
                "cases": cases,
                "population": pop,
                "weight": weight,
                "rate": rate,
            }
        )

    asr = weighted / total_w
    variance = variance_num / (total_w * total_w)
    crude = total_cases / total_pop if total_pop > 0 else float("nan")

    if variance > 0.0 and asr > 0.0:
        shape = asr * asr / variance
        scale = variance / asr
        lower = gamma_ppf(alpha / 2.0, shape) * scale
        upper = gamma_ppf(1.0 - alpha / 2.0, shape + 1.0) * scale
    else:
        lower = upper = asr

    return {
        "engine": "age-standardize",
        "mode": "direct",
        "alpha": alpha,
        "groups": groups,
        "total_weight": total_w,
        "total_cases": total_cases,
        "total_population": total_pop,
        "crude_rate": crude,
        "asr": {
            "estimate": asr,
            "variance": variance,
            "standard_error": math.sqrt(variance) if variance >= 0 else float("nan"),
            "ci_lower": lower,
            "ci_upper": upper,
            "method": "Fay-Feuer gamma (1997)",
        },
    }


def _byar_ci(observed: float, z: float) -> tuple[float, float] | None:
    if observed <= 0.0:
        return None
    lower = observed * (1.0 - 1.0 / (9.0 * observed) - z / (3.0 * math.sqrt(observed))) ** 3
    o1 = observed + 1.0
    upper = o1 * (1.0 - 1.0 / (9.0 * o1) + z / (3.0 * math.sqrt(o1))) ** 3
    return max(lower, 0.0), upper


def indirect_standardize(
    rows: Iterable[Mapping[str, float]],
    alpha: float = 0.05,
) -> dict[str, Any]:
    """Indirect standardisation (SMR) with Byar and exact Poisson intervals."""

    if not 0.0 < alpha < 1.0:
        raise ValueError("alpha must be in (0, 1)")
    clean = _rows(rows)
    for index, row in enumerate(clean):
        if "reference_rate" not in row:
            raise ValueError(f"row {index} needs a reference_rate")

    observed = 0.0
    expected = 0.0
    groups = []
    for row in clean:
        ref = float(row["reference_rate"])
        if ref < 0:
            raise ValueError("reference_rate must be non-negative")
        exp_i = row["population"] * ref
        observed += row["cases"]
        expected += exp_i
        groups.append(
            {
                "label": row.get("label", ""),
                "observed": row["cases"],
                "population": row["population"],
                "reference_rate": ref,
                "expected": exp_i,
            }
        )

    if expected <= 0.0:
        raise ValueError("expected count must be positive")
    smr = observed / expected
    z = normal_ppf(1.0 - alpha / 2.0)

    byar = _byar_ci(observed, z)
    byar_ci = (
        {"lower": byar[0] / expected, "upper": byar[1] / expected} if byar else {"lower": 0.0, "upper": None}
    )

    if observed > 0.0:
        exact_lower = gamma_ppf(alpha / 2.0, observed) / expected
    else:
        exact_lower = 0.0
    exact_upper = gamma_ppf(1.0 - alpha / 2.0, observed + 1.0) / expected

    return {
        "engine": "age-standardize",
        "mode": "indirect",
        "alpha": alpha,
        "groups": groups,
        "observed": observed,
        "expected": expected,
        "smr": {
            "estimate": smr,
            "variance": observed / (expected * expected),
            "ci_lower_byar": byar_ci["lower"],
            "ci_upper_byar": byar_ci["upper"],
            "ci_lower_exact": exact_lower,
            "ci_upper_exact": exact_upper,
            "method": "Byar (1966) and exact Poisson",
        },
    }
