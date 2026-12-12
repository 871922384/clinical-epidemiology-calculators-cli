"""Markdown rendering and runnable R reproduction snippets."""

from __future__ import annotations

import math
from typing import Any

__all__ = ["markdown_report", "r_snippet", "format_value"]


def format_value(value: Any, digits: int = 6) -> str:
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        if not math.isfinite(value):
            return "NA"
        if value != 0.0 and (abs(value) < 1e-4 or abs(value) >= 1e6):
            return f"{value:.{digits}e}"
        return f"{value:.{digits}f}"
    return str(value)


def _fnum(value: Any) -> str:
    """Format a number as an R literal."""

    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "TRUE" if value else "FALSE"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        if not math.isfinite(value):
            return "NA"
        return repr(value)
    return repr(value)


def _vec(values: list[Any]) -> str:
    return "c(" + ", ".join(_fnum(v) for v in values) + ")"


def _table(rows: list[tuple[str, str]], headers: tuple[str, str]) -> str:
    lines = [f"| {headers[0]} | {headers[1]} |", "| --- | --- |"]
    lines.extend(f"| {left} | {right} |" for left, right in rows)
    return "\n".join(lines)


def _ci(estimate: Any, lower: Any, upper: Any) -> str:
    return f"{format_value(estimate)} ({format_value(lower)} to {format_value(upper)})"


def markdown_report(payload: dict[str, Any]) -> str:
    """Render a compact bilingual report table for any engine payload."""

    engine = payload.get("engine", "unknown")
    titles = {
        "mantel-haenszel": "Mantel-Haenszel stratified analysis / 分层 Mantel-Haenszel 分析",
        "age-standardize": "Age standardisation / 年龄标化",
        "person-time": "Person-time incidence analysis / 人时发病密度分析",
        "paf": "Population attributable fraction / 人群归因分值",
        "mcnemar": "McNemar paired analysis / 配对 McNemar 分析",
        "reproduction-number": "Reproduction number conversion / 再生数换算",
    }
    lines = [f"# {titles.get(engine, engine)}", ""]

    if engine == "mantel-haenszel":
        or_block = payload["odds_ratio"]
        rr_block = payload["risk_ratio"]
        rows = [
            ("Pooled OR_MH (95% CI)", _ci(or_block["estimate"], or_block["ci_lower"], or_block["ci_upper"])),
            ("Pooled RR_MH (95% CI)", _ci(rr_block["estimate"], rr_block["ci_lower"], rr_block["ci_upper"])),
            ("CMH chi-square (df = 1)", format_value(payload["cmh"]["statistic"])),
            ("CMH p-value", format_value(payload["cmh"]["p_value"])),
            ("Breslow-Day statistic", format_value(payload["breslow_day"]["statistic"])),
            ("Breslow-Day p-value", format_value(payload["breslow_day"]["p_value"])),
            ("Strata", str(payload["k"])),
        ]
        lines.append(_table(rows, ("Statistic", "Value")))
        lines.append("")
        lines.append("Stratum-level estimates:")
        lines.append("")
        lines.append("| Stratum | a | b | c | d | OR | RR |")
        lines.append("| --- | --- | --- | --- | --- | --- | --- |")
        for index, row in enumerate(payload["strata"], 1):
            lines.append(
                f"| {index} | {row['a']} | {row['b']} | {row['c']} | {row['d']} | "
                f"{format_value(row['odds_ratio'])} | {format_value(row['risk_ratio'])} |"
            )

    elif engine == "age-standardize":
        if payload["mode"] == "direct":
            block = payload["asr"]
            rows = [
                ("Crude rate", format_value(payload["crude_rate"])),
                ("Standardised rate (95% CI)", _ci(block["estimate"], block["ci_lower"], block["ci_upper"])),
                ("Variance", format_value(block["variance"])),
                ("Groups", str(len(payload["groups"]))),
                ("Interval", block["method"]),
            ]
        else:
            block = payload["smr"]
            rows = [
                ("Observed", format_value(payload["observed"])),
                ("Expected", format_value(payload["expected"])),
                ("SMR (Byar 95% CI)", _ci(block["estimate"], block["ci_lower_byar"], block["ci_upper_byar"])),
                ("SMR (exact 95% CI)", _ci(block["estimate"], block["ci_lower_exact"], block["ci_upper_exact"])),
            ]
        lines.append(_table(rows, ("Statistic", "Value")))

    elif engine == "person-time":
        g1, g2 = payload["groups"]
        rows = [
            (
                "Group 1 rate, exact CI",
                _ci(g1["estimate"], g1["exact_ci"]["lower"], g1["exact_ci"]["upper"]),
            ),
            (
                "Group 1 rate, mid-P CI",
                _ci(g1["estimate"], g1["mid_p_ci"]["lower"], g1["mid_p_ci"]["upper"]),
            ),
            (
                "Group 2 rate, exact CI",
                _ci(g2["estimate"], g2["exact_ci"]["lower"], g2["exact_ci"]["upper"]),
            ),
            (
                "Group 2 rate, mid-P CI",
                _ci(g2["estimate"], g2["mid_p_ci"]["lower"], g2["mid_p_ci"]["upper"]),
            ),
            (
                "IRR, Wald CI",
                _ci(payload["irr"]["estimate"], payload["irr"]["ci_lower"], payload["irr"]["ci_upper"]),
            ),
            (
                "IRR, exact CI",
                _ci(
                    payload["irr"]["estimate"],
                    payload["irr"]["ci_lower_exact"],
                    payload["irr"]["ci_upper_exact"],
                ),
            ),
            (
                "IRD, Wald CI",
                _ci(payload["ird"]["estimate"], payload["ird"]["ci_lower"], payload["ird"]["ci_upper"]),
            ),
        ]
        lines.append(_table(rows, ("Statistic", "Value")))

    elif engine == "paf":
        levin = payload["paf_levin"]
        miet = payload["paf_miettinen"]
        afe = payload["attributable_fraction_exposed"]
        rows = [
            ("Risk ratio", format_value(payload["risk_ratio"])),
            ("Exposure prevalence, population", format_value(payload["exposure_prevalence_population"])),
            ("Exposure prevalence, cases", format_value(payload["exposure_prevalence_cases"])),
            ("PAF, Levin (95% CI)", _ci(levin["estimate"], levin["ci_lower"], levin["ci_upper"])),
            ("PAF, Miettinen (95% CI)", _ci(miet["estimate"], miet["ci_lower"], miet["ci_upper"])),
            (
                "AF among exposed (95% CI)",
                _ci(afe["estimate"], afe["ci_lower"], afe["ci_upper"]),
            ),
        ]
        lines.append(_table(rows, ("Statistic", "Value")))

    elif engine == "mcnemar":
        block = payload["odds_ratio"]
        rows = [
            ("Discordant b / c", f"{payload['discordant']['b']} / {payload['discordant']['c']}"),
            (
                "OR, Wald 95% CI",
                _ci(block["estimate"], block["ci_lower_wald"], block["ci_upper_wald"]),
            ),
            (
                "OR, exact 95% CI",
                _ci(block["estimate"], block["ci_lower_exact"], block["ci_upper_exact"]),
            ),
            ("McNemar chi-square", format_value(payload["chi_square"]["statistic"])),
            ("McNemar p-value", format_value(payload["chi_square"]["p_value"])),
            ("Exact binomial p-value", format_value(payload["exact_binomial_p"])),
        ]
        lines.append(_table(rows, ("Statistic", "Value")))

    else:
        r0 = payload["r0"]
        growth = payload["growth_rate"]
        rows = [
            ("Method", payload["method"]),
            ("Generation interval mean", format_value(payload["generation_interval"]["mean"])),
            ("Generation interval SD", format_value(payload["generation_interval"]["sd"])),
            ("Growth rate r", format_value(growth)),
            ("Basic reproduction number R0", format_value(r0)),
            (
                "R0 interval from r interval",
                _ci(r0, payload["r0_ci_from_r"]["lower"], payload["r0_ci_from_r"]["upper"])
                if payload["r0_ci_from_r"]["lower"] is not None
                else "NA",
            ),
            ("Doubling time", format_value(payload["doubling_time"])),
            ("Formula", payload["formula"]),
        ]
        lines.append(_table(rows, ("Quantity", "Value")))

    lines.append("")
    lines.append(
        "> Teaching and research calculation aid only. Estimates depend on the study design "
        "and the assumptions stated in the README; they are not a clinical recommendation."
    )
    return "\n".join(lines)


def r_snippet(payload: dict[str, Any]) -> str:
    """Return a standalone R reproduction of the same calculation."""

    engine = payload.get("engine")

    if engine == "mantel-haenszel":
        strata = payload["strata"]
        a = [row["a"] for row in strata]
        b = [row["b"] for row in strata]
        c = [row["c"] for row in strata]
        d = [row["d"] for row in strata]
        level = int(round((1.0 - payload["alpha"]) * 100))
        return "\n".join(
            [
                "# Mantel-Haenszel OR / RR with Robins-Breslow-Greenland intervals",
                "library(metafor)",
                f"ai <- {_vec(a)}",
                f"bi <- {_vec(b)}",
                f"ci <- {_vec(c)}",
                f"di <- {_vec(d)}",
                f'rma.mh(ai = ai, bi = bi, ci = ci, di = di, measure = "OR", level = {level})',
                f'rma.mh(ai = ai, bi = bi, ci = ci, di = di, measure = "RR", level = {level})',
                "# CMH test: stats::mantelhaen.test(array(c(...), dim = c(2, 2, k)))",
            ]
        )

    if engine == "age-standardize":
        if payload["mode"] == "direct":
            cases = [int(row["cases"]) for row in payload["groups"]]
            pops = [float(row["population"]) for row in payload["groups"]]
            weights = [float(row["weight"]) for row in payload["groups"]]
            alpha = payload["alpha"]
            return "\n".join(
                [
                    "# Direct age standardisation with a Fay-Feuer gamma interval",
                    f"cases <- {_vec(cases)}",
                    f"pop <- {_vec(pops)}",
                    f"w <- {_vec(weights)}",
                    "rate <- cases / pop",
                    "asr <- sum(w * rate) / sum(w)",
                    "v <- sum(w^2 * cases / pop^2) / sum(w)^2",
                    "shape <- asr^2 / v",
                    f"c(lower = qgamma({alpha / 2}, shape) * v / asr,",
                    f"  upper = qgamma({1 - alpha / 2}, shape + 1) * v / asr)",
                ]
            )
        obs = int(payload["observed"])
        exp_total = float(payload["expected"])
        alpha = payload["alpha"]
        return "\n".join(
            [
                "# Indirect standardisation (SMR) with Byar and exact Poisson intervals",
                f"observed <- {obs}",
                f"expected <- {_fnum(exp_total)}",
                "smr <- observed / expected",
                "z <- qnorm(0.975)",
                "byar <- c(observed * (1 - 1/(9*observed) - z/(3*sqrt(observed)))^3,",
                "          (observed + 1) * (1 - 1/(9*(observed + 1)) + z/(3*sqrt(observed + 1)))^3) / expected",
                f"exact <- c(qgamma({alpha / 2}, observed), qgamma({1 - alpha / 2}, observed + 1)) / expected",
                "c(smr = smr, byar_lower = byar[1], byar_upper = byar[2],",
                "  exact_lower = exact[1], exact_upper = exact[2])",
            ]
        )

    if engine == "person-time":
        g1, g2 = payload["groups"]
        alpha = payload["alpha"]
        return "\n".join(
            [
                "# Person-time incidence densities with exact and mid-P Poisson intervals",
                f"e1 <- {int(g1['events'])}; t1 <- {_fnum(g1['person_time'])}",
                f"e2 <- {int(g2['events'])}; t2 <- {_fnum(g2['person_time'])}",
                "r1 <- e1 / t1; r2 <- e2 / t2",
                "exact1 <- c(qgamma(alpha/2, e1), qgamma(1 - alpha/2, e1 + 1)) / t1",
                "exact2 <- c(qgamma(alpha/2, e2), qgamma(1 - alpha/2, e2 + 1)) / t2",
                "midp <- function(e, t) {",
                "  lower <- uniroot(function(mu) ppois(e, mu, lower.tail = FALSE) + 0.5*dpois(e, mu) - alpha/2,",
                "                    c(1e-9, 10*(e + 1)))$root / t",
                "  upper <- uniroot(function(mu) ppois(e - 1, mu) + 0.5*dpois(e, mu) - alpha/2,",
                "                    c(1e-9, 10*(e + 1)))$root / t",
                "  c(lower, upper)",
                "}",
                f"alpha <- {alpha}",
                "irr <- r1 / r2",
                "irr_ci <- exp(log(irr) + c(-1, 1) * qnorm(1 - alpha/2) * sqrt(1/e1 + 1/e2))",
                "ird <- r1 - r2",
                "ird_ci <- ird + c(-1, 1) * qnorm(1 - alpha/2) * sqrt(e1/t1^2 + e2/t2^2)",
                "list(exact1 = exact1, exact2 = exact2, midp1 = midp(e1, t1), midp2 = midp(e2, t2),",
                "     irr = irr, irr_ci = irr_ci, ird = ird, ird_ci = ird_ci)",
            ]
        )

    if engine == "paf":
        cells = payload["cells"]
        alpha = payload["alpha"]
        return "\n".join(
            [
                "# Levin and Miettinen PAF with delta-method intervals",
                f"a <- {cells['a']}; b <- {cells['b']}; c_ <- {cells['c']}; d <- {cells['d']}",
                "rr <- a * d / (b * c_)",
                "pe <- b / (b + d); pc <- a / (a + c_)",
                "levin <- pe * (rr - 1) / (1 + pe * (rr - 1))",
                "miettinen <- pc * (rr - 1) / rr",
                "af_exposed <- (rr - 1) / rr",
                "vlog <- 1/a + 1/b + 1/c_ + 1/d",
                "z <- qnorm(1 - alpha/2)",
                "alpha <- " + _fnum(alpha),
                "ci_from_paf <- function(paf, variance) {",
                "  se <- sqrt(variance) / (1 - paf)",
                "  1 - exp(log(1 - paf) + c(1, -1) * z * se)",
                "}",
                "v_levin <- ((rr - 1)/(1 + pe*(rr - 1))^2)^2 * pe*(1 - pe)/(b + d) +",
                "           (pe*rr/(1 + pe*(rr - 1))^2)^2 * vlog",
                "v_miet <- ((rr - 1)/rr)^2 * pc*(1 - pc)/(a + c_) + (pc/rr)^2 * vlog",
                "list(levin = levin, levin_ci = ci_from_paf(levin, v_levin),",
                "     miettinen = miettinen, miettinen_ci = ci_from_paf(miettinen, v_miet),",
                "     af_exposed = af_exposed, af_ci = 1 - exp(-log(rr) + c(1, -1) * z * sqrt(vlog)))",
            ]
        )

    if engine == "mcnemar":
        disc = payload["discordant"]
        return "\n".join(
            [
                "# McNemar paired analysis",
                f"b <- {disc['b']}; c_ <- {disc['c']}",
                "tab <- matrix(c(0, b, c_, 0), nrow = 2)",
                "# rows: pair member 1; columns: pair member 2",
                "mcnemar.test(tab, correct = TRUE)",
                "binom.test(b, b + c_, 0.5)$p.value",
                "ci <- binom.test(b, b + c_, 0.5)$conf.int",
                "c(odds_ratio = b / c_, exact_lower = ci[1] / (1 - ci[1]),",
                "  exact_upper = ci[2] / (1 - ci[2]))",
            ]
        )

    if engine == "reproduction-number":
        gi = payload["generation_interval"]
        return "\n".join(
            [
                "# Wallinga-Lipsitch growth-rate to R0 conversion",
                f"mu <- {_fnum(gi['mean'])}; sigma <- {_fnum(gi['sd'])}",
                f"r <- {_fnum(payload['growth_rate'])}",
                "r0 <- (1 + r * sigma^2 / mu)^(mu^2 / sigma^2)  # gamma generation interval",
                "r0_fixed <- exp(r * mu)                        # fixed generation interval",
                "doubling <- log(2) / r",
                "c(r0_gamma = r0, r0_fixed = r0_fixed, doubling_time = doubling)",
            ]
        )

    return "# No R snippet available for this payload."
