"""Stratified Mantel-Haenszel analysis (OR, RR, CMH and Breslow-Day)."""

from __future__ import annotations

import math
from typing import Any, Iterable, Sequence

from .mathx import chi2_sf, normal_ppf

__all__ = ["mantel_haenszel", "breslow_day"]

Table = Sequence[int]


def _validate(strata: Iterable[Table]) -> list[tuple[int, int, int, int]]:
    clean: list[tuple[int, int, int, int]] = []
    for index, row in enumerate(strata):
        if len(row) != 4:
            raise ValueError(f"stratum {index} must have four counts (a, b, c, d)")
        values = [int(v) for v in row]
        if any(v < 0 for v in values):
            raise ValueError(f"stratum {index} has a negative cell count")
        a, b, c, d = values
        if a + b + c + d <= 0:
            raise ValueError(f"stratum {index} is empty")
        clean.append((a, b, c, d))
    if not clean:
        raise ValueError("at least one stratum is required")
    return clean


def _rbg_or_variance(strata: Sequence[tuple[int, int, int, int]]) -> float:
    """Robins-Breslow-Greenland variance of ``log OR_MH``."""

    p_term = q_term = r_term = 0.0
    s_sum = t_sum = 0.0
    for a, b, c, d in strata:
        n = a + b + c + d
        ad = a * d
        bc = b * c
        p_term += (a + d) * ad / (n * n)
        q_term += ((a + d) * bc + (b + c) * ad) / (n * n)
        r_term += (b + c) * bc / (n * n)
        s_sum += ad / n
        t_sum += bc / n
    if s_sum <= 0.0 or t_sum <= 0.0:
        return float("nan")
    return (
        p_term / (2.0 * s_sum * s_sum)
        + q_term / (2.0 * s_sum * t_sum)
        + r_term / (2.0 * t_sum * t_sum)
    )


def _gr_rr_variance(strata: Sequence[tuple[int, int, int, int]]) -> float:
    """Greenland-Robins variance of ``log RR_MH``.

    This reproduces the arithmetic used by ``metafor::rma.mh`` so that the
    published interval is bit-for-bit comparable with the R reference.
    """

    numerator = 0.0
    r_sum = 0.0
    s_sum = 0.0
    for a, b, c, d in strata:
        n1 = a + b
        n2 = c + d
        n = n1 + n2
        numerator += (n1 / n) * (n2 / n) * (a + c) - (a / n) * c
        r_sum += a * n2 / n
        s_sum += c * n1 / n
    if r_sum <= 0.0 or s_sum <= 0.0:
        return float("nan")
    return numerator / (r_sum * s_sum)


def _rr_mh(strata: Sequence[tuple[int, int, int, int]]) -> tuple[float, float, float]:
    r_sum = 0.0
    s_sum = 0.0
    for a, b, c, d in strata:
        n = a + b + c + d
        r_sum += a * (c + d) / n
        s_sum += c * (a + b) / n
    if s_sum <= 0.0:
        return float("nan"), r_sum, s_sum
    return r_sum / s_sum, r_sum, s_sum


def _cmh(strata: Sequence[tuple[int, int, int, int]], correct: bool) -> tuple[float, float, float]:
    observed = 0.0
    expected = 0.0
    variance = 0.0
    for a, b, c, d in strata:
        n1 = a + b
        n2 = c + d
        m1 = a + c
        m0 = b + d
        n = n1 + n2
        if n < 2:
            continue
        observed += a
        expected += n1 * m1 / n
        variance += n1 * n2 * m1 * m0 / (n * n * (n - 1.0))
    if variance <= 0.0:
        return float("nan"), observed, expected
    delta = abs(observed - expected)
    if correct:
        delta = max(delta - 0.5, 0.0)
    stat = delta * delta / variance
    return stat, observed, expected


def breslow_day(
    strata: Sequence[tuple[int, int, int, int]],
    common_or: float,
) -> dict[str, Any]:
    """Breslow-Day test of homogeneity of the odds ratio.

    The expected cell count in each stratum is the root of the standard
    quadratic that keeps the table margins fixed while imposing ``common_or``.
    """

    statistic = 0.0
    used = 0
    contributions: list[dict[str, Any]] = []
    for a, b, c, d in strata:
        n1 = a + b
        n2 = c + d
        m1 = a + c
        low = max(0, m1 - n2)
        high = min(n1, m1)
        if high <= low:
            continue
        expected = _bd_expected(a, b, c, d, common_or)
        if expected is None:
            continue
        e1 = expected
        e2 = n1 - expected
        e3 = m1 - expected
        e4 = n2 - m1 + expected
        if min(e1, e2, e3, e4) <= 0.0:
            continue
        var = 1.0 / (1.0 / e1 + 1.0 / e2 + 1.0 / e3 + 1.0 / e4)
        contribution = (a - expected) ** 2 / var
        statistic += contribution
        used += 1
        contributions.append(
            {
                "expected_a": expected,
                "variance": var,
                "contribution": contribution,
            }
        )
    df = max(used - 1, 0)
    statistic = max(statistic, 0.0)
    p_value = chi2_sf(statistic, df) if df > 0 and statistic >= 0 else float("nan")
    return {
        "statistic": statistic,
        "df": df,
        "p_value": p_value,
        "strata_used": used,
        "contributions": contributions,
    }


def _bd_expected(a: int, b: int, c: int, d: int, psi: float) -> float | None:
    n1 = a + b
    n2 = c + d
    m1 = a + c
    low = float(max(0, m1 - n2))
    high = float(min(n1, m1))
    if high <= low:
        return None
    if abs(psi - 1.0) < 1e-12:
        # Limit case: expected cell is the margin product over n.
        expected = n1 * m1 / (n1 + n2)
        return min(max(expected, low), high)
    aa = psi - 1.0
    bb = -(psi * (n1 + m1) + (n2 - m1))
    cc = psi * n1 * m1
    disc = bb * bb - 4.0 * aa * cc
    if disc < 0.0:
        return None
    root = math.sqrt(disc)
    candidates = [(-bb + root) / (2.0 * aa), (-bb - root) / (2.0 * aa)]
    inside = [x for x in candidates if low - 1e-9 <= x <= high + 1e-9]
    if not inside:
        return None
    return min(max(inside[0], low), high)


def _ci(estimate: float, variance: float, z: float) -> dict[str, float] | None:
    if not math.isfinite(estimate) or estimate <= 0.0:
        return None
    if not math.isfinite(variance) or variance <= 0.0:
        return None
    se = math.sqrt(variance)
    return {
        "lower": math.exp(math.log(estimate) - z * se),
        "upper": math.exp(math.log(estimate) + z * se),
    }


def mantel_haenszel(
    strata: Iterable[Table],
    alpha: float = 0.05,
    correct: bool = True,
) -> dict[str, Any]:
    """Pooled Mantel-Haenszel OR / RR with RBG and Greenland-Robins intervals."""

    if not 0.0 < alpha < 1.0:
        raise ValueError("alpha must be in (0, 1)")
    clean = _validate(strata)
    z = normal_ppf(1.0 - alpha / 2.0)

    s_sum = 0.0
    t_sum = 0.0
    for a, b, c, d in clean:
        n = a + b + c + d
        s_sum += a * d / n
        t_sum += b * c / n

    or_mh = s_sum / t_sum if t_sum > 0.0 else float("nan")
    var_or = _rbg_or_variance(clean)
    ci_or = _ci(or_mh, var_or, z)

    rr_mh, _, _ = _rr_mh(clean)
    var_rr = _gr_rr_variance(clean)
    ci_rr = _ci(rr_mh, var_rr, z)

    cmh_stat, observed, expected = _cmh(clean, correct)
    cmh_p = chi2_sf(cmh_stat, 1.0) if math.isfinite(cmh_stat) else float("nan")
    bd = breslow_day(clean, or_mh)

    per_stratum = []
    for a, b, c, d in clean:
        n = a + b + c + d
        or_i = (a * d) / (b * c) if b * c > 0 else float("nan")
        rr_i = (a / (a + b)) / (c / (c + d)) if a + b > 0 and c > 0 and c + d > 0 else float("nan")
        per_stratum.append(
            {
                "a": a,
                "b": b,
                "c": c,
                "d": d,
                "n": n,
                "odds_ratio": or_i,
                "risk_ratio": rr_i,
                "weight_ad": a * d / n,
                "weight_bc": b * c / n,
            }
        )

    return {
        "engine": "mantel-haenszel",
        "alpha": alpha,
        "continuity_correction": bool(correct),
        "strata": per_stratum,
        "k": len(clean),
        "odds_ratio": {
            "estimate": or_mh,
            "ci_lower": ci_or["lower"] if ci_or else None,
            "ci_upper": ci_or["upper"] if ci_or else None,
            "log_variance": var_or,
            "method": "Robins-Breslow-Greenland (1986)",
        },
        "risk_ratio": {
            "estimate": rr_mh,
            "ci_lower": ci_rr["lower"] if ci_rr else None,
            "ci_upper": ci_rr["upper"] if ci_rr else None,
            "log_variance": var_rr,
            "method": "Greenland-Robins (1985)",
        },
        "cmh": {
            "statistic": cmh_stat,
            "df": 1,
            "p_value": cmh_p,
            "observed_a": observed,
            "expected_a": expected,
        },
        "breslow_day": bd,
        "sum_ad_over_n": s_sum,
        "sum_bc_over_n": t_sum,
    }
