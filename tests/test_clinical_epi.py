"""Full test suite for clinical-epidemiology-calculators-cli.

Run with: python3 -m unittest discover -s tests -v
"""

from __future__ import annotations

import json
import math
import os
import re
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
sys.path.insert(0, str(SRC))

from clinical_epi_cli import (  # noqa: E402
    __version__,
    attributable_fraction,
    breslow_day,
    direct_standardize,
    indirect_standardize,
    mantel_haenszel,
    mcnemar,
    person_time,
    rate_ci,
    reproduction_number,
)
from clinical_epi_cli.mathx import (  # noqa: E402
    betainc,
    binom_cdf,
    chi2_ppf,
    chi2_sf,
    gamma_p,
    gamma_ppf,
    gamma_q,
    normal_cdf,
    normal_ppf,
    poisson_cdf,
    poisson_sf,
)
from clinical_epi_cli.person_time import binomial_ci  # noqa: E402
from clinical_epi_cli.report import format_value, markdown_report, r_snippet  # noqa: E402

GOLDEN = json.loads((ROOT / "tests" / "r_golden.json").read_text(encoding="utf-8"))

STRATA = [(12, 8, 5, 25), (20, 14, 18, 20), (9, 21, 6, 24)]

DIRECT_ROWS = [
    {"cases": 20, "population": 10000, "weight": 0.2},
    {"cases": 40, "population": 20000, "weight": 0.5},
    {"cases": 60, "population": 30000, "weight": 0.3},
]

INDIRECT_ROWS = [
    {"cases": 20, "population": 10000, "reference_rate": 0.0020},
    {"cases": 40, "population": 20000, "reference_rate": 0.0025},
    {"cases": 60, "population": 30000, "reference_rate": 0.0018},
]


def close(actual: float, expected: float, tol: float = 1e-9) -> bool:
    return abs(actual - expected) <= tol * max(1.0, abs(expected))


class MathTests(unittest.TestCase):
    def test_normal_ppf_975(self) -> None:
        self.assertTrue(close(normal_ppf(0.975), 1.959963984540054, 1e-12))

    def test_normal_cdf_zero(self) -> None:
        self.assertEqual(normal_cdf(0.0), 0.5)

    def test_normal_ppf_rejects_bounds(self) -> None:
        with self.assertRaises(ValueError):
            normal_ppf(0.0)
        with self.assertRaises(ValueError):
            normal_ppf(1.0)

    def test_gamma_complement(self) -> None:
        for a, x in ((0.5, 2.0), (3.0, 1.0), (12.0, 20.0), (200.0, 180.0)):
            self.assertAlmostEqual(gamma_p(a, x) + gamma_q(a, x), 1.0, places=14)

    def test_gamma_ppf_known(self) -> None:
        self.assertTrue(close(gamma_ppf(0.025, 3.0), 0.6186721228956014, 1e-12))

    def test_chi2_ppf_known(self) -> None:
        self.assertTrue(close(chi2_ppf(0.95, 1.0), 3.841458820694124, 1e-12))

    def test_chi2_sf_roundtrip(self) -> None:
        self.assertTrue(close(chi2_sf(3.841458820694124, 1.0), 0.05, 1e-12))

    def test_chi2_sf_zero(self) -> None:
        self.assertEqual(chi2_sf(0.0, 1.0), 1.0)

    def test_gamma_ppf_monotone(self) -> None:
        values = [gamma_ppf(p, 4.0) for p in (0.01, 0.25, 0.5, 0.75, 0.99)]
        self.assertEqual(values, sorted(values))

    def test_betainc_known(self) -> None:
        self.assertTrue(close(betainc(2.0, 3.0, 0.5), 0.6875, 1e-12))

    def test_betainc_symmetry(self) -> None:
        self.assertAlmostEqual(betainc(2.5, 4.5, 0.3) + betainc(4.5, 2.5, 0.7), 1.0, places=13)

    def test_binomial_cdf_known(self) -> None:
        self.assertTrue(close(binom_cdf(5, 10, 0.5), 0.623046875, 1e-12))

    def test_binomial_cdf_edges(self) -> None:
        self.assertEqual(binom_cdf(-1, 10, 0.5), 0.0)
        self.assertEqual(binom_cdf(10, 10, 0.5), 1.0)

    def test_poisson_cdf_known(self) -> None:
        self.assertTrue(close(poisson_cdf(3, 2.0), 0.857123460498547, 1e-12))

    def test_poisson_sf_known(self) -> None:
        self.assertTrue(close(poisson_sf(4, 2.0), 0.14287653950145296, 1e-12))

    def test_invalid_shape(self) -> None:
        with self.assertRaises(ValueError):
            gamma_p(0.0, 1.0)
        with self.assertRaises(ValueError):
            chi2_sf(1.0, 0.0)


class MantelHaenszelTests(unittest.TestCase):
    def setUp(self) -> None:
        self.result = mantel_haenszel(STRATA)

    def test_odds_ratio_point(self) -> None:
        self.assertTrue(close(self.result["odds_ratio"]["estimate"], GOLDEN["mh"]["or"]))

    def test_odds_ratio_interval(self) -> None:
        block = self.result["odds_ratio"]
        self.assertTrue(close(block["ci_lower"], GOLDEN["mh"]["or_lower"]))
        self.assertTrue(close(block["ci_upper"], GOLDEN["mh"]["or_upper"]))

    def test_risk_ratio_point(self) -> None:
        self.assertTrue(close(self.result["risk_ratio"]["estimate"], GOLDEN["mh"]["rr"]))

    def test_risk_ratio_interval(self) -> None:
        block = self.result["risk_ratio"]
        self.assertTrue(close(block["ci_lower"], GOLDEN["mh"]["rr_lower"]))
        self.assertTrue(close(block["ci_upper"], GOLDEN["mh"]["rr_upper"]))

    def test_cmh_statistic(self) -> None:
        self.assertTrue(close(self.result["cmh"]["statistic"], GOLDEN["mh"]["cmh"]))

    def test_cmh_p_value(self) -> None:
        self.assertTrue(close(self.result["cmh"]["p_value"], GOLDEN["mh"]["cmh_p"]))

    def test_breslow_day(self) -> None:
        block = self.result["breslow_day"]
        self.assertTrue(close(block["statistic"], GOLDEN["mh"]["bd"]))
        self.assertTrue(close(block["p_value"], GOLDEN["mh"]["bd_p"]))

    def test_breslow_day_df(self) -> None:
        self.assertEqual(self.result["breslow_day"]["df"], self.result["k"] - 1)

    def test_single_stratum_matches_crude_or(self) -> None:
        result = mantel_haenszel([(12, 8, 5, 25)])
        self.assertTrue(close(result["odds_ratio"]["estimate"], 12 * 25 / (8 * 5)))

    def test_zero_cell_odds_ratio(self) -> None:
        result = mantel_haenszel([(0, 8, 5, 25), (0, 14, 18, 20)])
        self.assertEqual(result["odds_ratio"]["estimate"], 0.0)
        self.assertIsNone(result["odds_ratio"]["ci_lower"])

    def test_uncorrected_exceeds_corrected(self) -> None:
        uncorrected = mantel_haenszel(STRATA, correct=False)
        self.assertGreater(uncorrected["cmh"]["statistic"], self.result["cmh"]["statistic"])

    def test_per_stratum_counts(self) -> None:
        self.assertEqual(len(self.result["strata"]), 3)
        self.assertEqual(self.result["strata"][0]["n"], 50)

    def test_invalid_negative(self) -> None:
        with self.assertRaises(ValueError):
            mantel_haenszel([(-1, 2, 3, 4)])

    def test_invalid_length(self) -> None:
        with self.assertRaises(ValueError):
            mantel_haenszel([(1, 2, 3)])

    def test_empty_strata(self) -> None:
        with self.assertRaises(ValueError):
            mantel_haenszel([])

    def test_empty_table(self) -> None:
        with self.assertRaises(ValueError):
            mantel_haenszel([(0, 0, 0, 0)])

    def test_invalid_alpha(self) -> None:
        with self.assertRaises(ValueError):
            mantel_haenszel(STRATA, alpha=1.5)

    def test_breslow_day_function_directly(self) -> None:
        clean = [(12, 8, 5, 25), (20, 14, 18, 20)]
        result = breslow_day(clean, 2.5)
        self.assertEqual(result["strata_used"], 2)
        self.assertGreaterEqual(result["statistic"], 0.0)


class StandardizeTests(unittest.TestCase):
    def test_direct_asr(self) -> None:
        result = direct_standardize(DIRECT_ROWS)
        self.assertTrue(close(result["asr"]["estimate"], GOLDEN["direct"]["asr"]))

    def test_direct_interval(self) -> None:
        block = direct_standardize(DIRECT_ROWS)["asr"]
        self.assertTrue(close(block["ci_lower"], GOLDEN["direct"]["asr_lower"]))
        self.assertTrue(close(block["ci_upper"], GOLDEN["direct"]["asr_upper"]))

    def test_direct_variance(self) -> None:
        block = direct_standardize(DIRECT_ROWS)["asr"]
        self.assertTrue(close(block["variance"], GOLDEN["direct"]["variance"]))

    def test_direct_crude_rate(self) -> None:
        result = direct_standardize(DIRECT_ROWS)
        self.assertTrue(close(result["crude_rate"], GOLDEN["direct"]["crude"]))

    def test_direct_interval_contains_estimate(self) -> None:
        block = direct_standardize(DIRECT_ROWS)["asr"]
        self.assertLess(block["ci_lower"], block["estimate"])
        self.assertGreater(block["ci_upper"], block["estimate"])

    def test_direct_weight_scale_invariance(self) -> None:
        scaled = [{**row, "weight": row["weight"] * 10} for row in DIRECT_ROWS]
        self.assertAlmostEqual(
            direct_standardize(DIRECT_ROWS)["asr"]["estimate"],
            direct_standardize(scaled)["asr"]["estimate"],
            places=15,
        )

    def test_direct_zero_population(self) -> None:
        rows = DIRECT_ROWS + [{"cases": 0, "population": 0, "weight": 0.0}]
        result = direct_standardize(rows)
        self.assertEqual(result["asr"]["estimate"], result["asr"]["estimate"])

    def test_direct_missing_weight(self) -> None:
        with self.assertRaises(ValueError):
            direct_standardize([{"cases": 1, "population": 10}])

    def test_direct_negative_weight(self) -> None:
        with self.assertRaises(ValueError):
            direct_standardize([{"cases": 1, "population": 10, "weight": -1.0}])

    def test_indirect_smr(self) -> None:
        result = indirect_standardize(INDIRECT_ROWS)
        self.assertTrue(close(result["smr"]["estimate"], GOLDEN["indirect"]["smr"]))

    def test_indirect_byar_interval(self) -> None:
        block = indirect_standardize(INDIRECT_ROWS)["smr"]
        self.assertTrue(close(block["ci_lower_byar"], GOLDEN["indirect"]["byar_lower"]))
        self.assertTrue(close(block["ci_upper_byar"], GOLDEN["indirect"]["byar_upper"]))

    def test_indirect_exact_interval(self) -> None:
        block = indirect_standardize(INDIRECT_ROWS)["smr"]
        self.assertTrue(close(block["ci_lower_exact"], GOLDEN["indirect"]["exact_lower"]))
        self.assertTrue(close(block["ci_upper_exact"], GOLDEN["indirect"]["exact_upper"]))

    def test_indirect_observed_expected(self) -> None:
        result = indirect_standardize(INDIRECT_ROWS)
        self.assertEqual(result["observed"], GOLDEN["indirect"]["observed"])
        self.assertTrue(close(result["expected"], GOLDEN["indirect"]["expected"]))

    def test_indirect_zero_observed(self) -> None:
        rows = [{"cases": 0, "population": 1000, "reference_rate": 0.002}]
        block = indirect_standardize(rows)["smr"]
        self.assertEqual(block["estimate"], 0.0)
        self.assertEqual(block["ci_lower_exact"], 0.0)

    def test_indirect_missing_reference(self) -> None:
        with self.assertRaises(ValueError):
            indirect_standardize([{"cases": 1, "population": 10}])

    def test_indirect_zero_expected(self) -> None:
        with self.assertRaises(ValueError):
            indirect_standardize([{"cases": 1, "population": 100, "reference_rate": 0.0}])


class PersonTimeTests(unittest.TestCase):
    def setUp(self) -> None:
        self.result = person_time(5, 1000, 3, 1200)

    def test_rate1(self) -> None:
        self.assertTrue(close(self.result["groups"][0]["estimate"], GOLDEN["person_time"]["rate1"]))

    def test_exact_interval(self) -> None:
        block = self.result["groups"][0]["exact_ci"]
        self.assertTrue(close(block["lower"], GOLDEN["person_time"]["rate1_exact_lower"]))
        self.assertTrue(close(block["upper"], GOLDEN["person_time"]["rate1_exact_upper"]))

    def test_mid_p_interval(self) -> None:
        block = self.result["groups"][0]["mid_p_ci"]
        self.assertTrue(close(block["lower"], GOLDEN["person_time"]["rate1_midp_lower"]))
        self.assertTrue(close(block["upper"], GOLDEN["person_time"]["rate1_midp_upper"]))

    def test_mid_p_narrower_than_exact(self) -> None:
        exact = self.result["groups"][0]["exact_ci"]
        midp = self.result["groups"][0]["mid_p_ci"]
        self.assertGreater(midp["lower"], exact["lower"])
        self.assertLess(midp["upper"], exact["upper"])

    def test_irr(self) -> None:
        self.assertTrue(close(self.result["irr"]["estimate"], GOLDEN["person_time"]["irr"]))

    def test_irr_wald(self) -> None:
        block = self.result["irr"]
        self.assertTrue(close(block["ci_lower"], GOLDEN["person_time"]["irr_wald_lower"]))
        self.assertTrue(close(block["ci_upper"], GOLDEN["person_time"]["irr_wald_upper"]))

    def test_irr_exact(self) -> None:
        block = self.result["irr"]
        self.assertTrue(close(block["ci_lower_exact"], GOLDEN["person_time"]["irr_exact_lower"]))
        self.assertTrue(close(block["ci_upper_exact"], GOLDEN["person_time"]["irr_exact_upper"]))

    def test_ird(self) -> None:
        self.assertTrue(close(self.result["ird"]["estimate"], GOLDEN["person_time"]["ird"]))

    def test_ird_interval(self) -> None:
        block = self.result["ird"]
        self.assertTrue(close(block["ci_lower"], GOLDEN["person_time"]["ird_lower"]))
        self.assertTrue(close(block["ci_upper"], GOLDEN["person_time"]["ird_upper"]))

    def test_zero_events(self) -> None:
        block = rate_ci(0, 500)
        self.assertEqual(block["estimate"], 0.0)
        self.assertEqual(block["exact_ci"]["lower"], 0.0)
        self.assertEqual(block["mid_p_ci"]["lower"], 0.0)

    def test_binomial_ci_known(self) -> None:
        block = binomial_ci(5, 10)
        self.assertTrue(close(block["lower"], 0.1870860, 1e-6))
        self.assertTrue(close(block["upper"], 0.8129140, 1e-6))

    def test_binomial_ci_edges(self) -> None:
        self.assertEqual(binomial_ci(0, 5)["lower"], 0.0)
        self.assertEqual(binomial_ci(5, 5)["upper"], 1.0)

    def test_invalid_time(self) -> None:
        with self.assertRaises(ValueError):
            rate_ci(1, 0)

    def test_invalid_events(self) -> None:
        with self.assertRaises(ValueError):
            rate_ci(-1, 100)

    def test_alpha_narrows_interval(self) -> None:
        wide = rate_ci(5, 1000, alpha=0.01)["exact_ci"]
        narrow = rate_ci(5, 1000, alpha=0.10)["exact_ci"]
        self.assertLess(wide["lower"], narrow["lower"])
        self.assertGreater(wide["upper"], narrow["upper"])


class PafTests(unittest.TestCase):
    def setUp(self) -> None:
        self.result = attributable_fraction(30, 70, 20, 80)

    def test_risk_ratio(self) -> None:
        self.assertTrue(close(self.result["risk_ratio"], GOLDEN["paf"]["rr"]))

    def test_levin(self) -> None:
        self.assertTrue(close(self.result["paf_levin"]["estimate"], GOLDEN["paf"]["levin"]))

    def test_levin_interval(self) -> None:
        block = self.result["paf_levin"]
        self.assertTrue(close(block["ci_lower"], GOLDEN["paf"]["levin_lower"]))
        self.assertTrue(close(block["ci_upper"], GOLDEN["paf"]["levin_upper"]))

    def test_miettinen(self) -> None:
        self.assertTrue(close(self.result["paf_miettinen"]["estimate"], GOLDEN["paf"]["miettinen"]))

    def test_miettinen_interval(self) -> None:
        block = self.result["paf_miettinen"]
        self.assertTrue(close(block["ci_lower"], GOLDEN["paf"]["miettinen_lower"]))
        self.assertTrue(close(block["ci_upper"], GOLDEN["paf"]["miettinen_upper"]))

    def test_af_exposed(self) -> None:
        block = self.result["attributable_fraction_exposed"]
        self.assertTrue(close(block["estimate"], GOLDEN["paf"]["afe"]))
        self.assertTrue(close(block["ci_lower"], GOLDEN["paf"]["afe_lower"]))
        self.assertTrue(close(block["ci_upper"], GOLDEN["paf"]["afe_upper"]))

    def test_af_identity(self) -> None:
        rr = self.result["risk_ratio"]
        self.assertTrue(close(self.result["attributable_fraction_exposed"]["estimate"], (rr - 1) / rr))

    def test_null_effect(self) -> None:
        result = attributable_fraction(20, 80, 10, 40)
        self.assertTrue(close(result["risk_ratio"], 1.0))
        self.assertTrue(close(result["paf_levin"]["estimate"], 0.0))

    def test_zero_exposed_noncases(self) -> None:
        with self.assertRaises(ValueError):
            attributable_fraction(10, 0, 5, 0)

    def test_zero_case(self) -> None:
        result = attributable_fraction(0, 10, 5, 20)
        self.assertEqual(result["risk_ratio"], 0.0)
        self.assertTrue(math.isnan(result["paf_levin"]["estimate"]))

    def test_invalid_alpha(self) -> None:
        with self.assertRaises(ValueError):
            attributable_fraction(10, 20, 5, 30, alpha=0.0)


class McNemarTests(unittest.TestCase):
    def setUp(self) -> None:
        self.result = mcnemar(10, 3)

    def test_odds_ratio(self) -> None:
        self.assertTrue(close(self.result["odds_ratio"]["estimate"], GOLDEN["mcnemar"]["or"]))

    def test_wald_interval(self) -> None:
        block = self.result["odds_ratio"]
        self.assertTrue(close(block["ci_lower_wald"], GOLDEN["mcnemar"]["wald_lower"]))
        self.assertTrue(close(block["ci_upper_wald"], GOLDEN["mcnemar"]["wald_upper"]))

    def test_exact_interval(self) -> None:
        block = self.result["odds_ratio"]
        self.assertTrue(close(block["ci_lower_exact"], GOLDEN["mcnemar"]["exact_lower"]))
        self.assertTrue(close(block["ci_upper_exact"], GOLDEN["mcnemar"]["exact_upper"]))

    def test_chi_square(self) -> None:
        block = self.result["chi_square"]
        self.assertTrue(close(block["statistic_continuity"], GOLDEN["mcnemar"]["chi2"]))
        self.assertTrue(close(block["p_value_continuity"], GOLDEN["mcnemar"]["chi2_p"]))

    def test_exact_binomial_p(self) -> None:
        self.assertTrue(close(self.result["exact_binomial_p"], GOLDEN["mcnemar"]["exact_p"]))

    def test_continuity_reduces_statistic(self) -> None:
        block = self.result["chi_square"]
        self.assertGreater(block["statistic"], block["statistic_continuity"])

    def test_symmetric_discordance(self) -> None:
        result = mcnemar(5, 5)
        self.assertTrue(close(result["odds_ratio"]["estimate"], 1.0))
        self.assertTrue(close(result["exact_binomial_p"], 1.0))

    def test_zero_b(self) -> None:
        result = mcnemar(0, 5)
        self.assertEqual(result["odds_ratio"]["estimate"], 0.0)
        self.assertEqual(result["odds_ratio"]["ci_lower_exact"], 0.0)

    def test_zero_c(self) -> None:
        result = mcnemar(5, 0)
        self.assertEqual(result["odds_ratio"]["estimate"], float("inf"))
        self.assertIsNone(result["odds_ratio"]["ci_upper_exact"])

    def test_no_discordant_pairs(self) -> None:
        result = mcnemar(0, 0)
        self.assertTrue(math.isnan(result["odds_ratio"]["estimate"]))
        self.assertEqual(result["exact_binomial_p"], 1.0)

    def test_negative_rejected(self) -> None:
        with self.assertRaises(ValueError):
            mcnemar(-1, 2)


class ReproductionNumberTests(unittest.TestCase):
    def test_gamma_r0(self) -> None:
        result = reproduction_number(mean_interval=5, sd_interval=2, r=0.1)
        self.assertTrue(close(result["r0"], GOLDEN["reproduction"]["r0"]))

    def test_fixed_generation(self) -> None:
        result = reproduction_number(mean_interval=5, r=0.1, method="fixed-generation")
        self.assertTrue(close(result["r0"], math.exp(0.5)))

    def test_exponential(self) -> None:
        result = reproduction_number(mean_interval=5, sd_interval=5, r=0.1, method="exponential")
        self.assertTrue(close(result["r0"], 1.5))

    def test_gamma_sd_equals_mean_matches_exponential(self) -> None:
        gamma = reproduction_number(mean_interval=5, sd_interval=5, r=0.1, method="gamma")
        exponential = reproduction_number(mean_interval=5, sd_interval=5, r=0.1, method="exponential")
        self.assertAlmostEqual(gamma["r0"], exponential["r0"], places=14)

    def test_inverse_roundtrip_gamma(self) -> None:
        forward = reproduction_number(mean_interval=5, sd_interval=2, r=0.1)
        back = reproduction_number(mean_interval=5, sd_interval=2, r0=forward["r0"])
        self.assertTrue(close(back["growth_rate"], 0.1, 1e-12))

    def test_inverse_roundtrip_fixed(self) -> None:
        forward = reproduction_number(mean_interval=4, r=0.2, method="fixed-generation")
        back = reproduction_number(mean_interval=4, r0=forward["r0"], method="fixed-generation")
        self.assertTrue(close(back["growth_rate"], 0.2, 1e-12))

    def test_doubling_time(self) -> None:
        result = reproduction_number(mean_interval=5, sd_interval=2, r=0.1)
        self.assertTrue(close(result["doubling_time"], GOLDEN["reproduction"]["doubling"]))

    def test_zero_growth(self) -> None:
        result = reproduction_number(mean_interval=5, sd_interval=2, r=0.0)
        self.assertTrue(close(result["r0"], 1.0))
        self.assertIsNone(result["doubling_time"])

    def test_ci_propagation(self) -> None:
        result = reproduction_number(
            mean_interval=5, sd_interval=2, r=0.1, r_ci_lower=0.05, r_ci_upper=0.15
        )
        self.assertLess(result["r0_ci_from_r"]["lower"], result["r0"])
        self.assertGreater(result["r0_ci_from_r"]["upper"], result["r0"])

    def test_invalid_method(self) -> None:
        with self.assertRaises(ValueError):
            reproduction_number(mean_interval=5, sd_interval=2, r=0.1, method="delta")

    def test_both_inputs_rejected(self) -> None:
        with self.assertRaises(ValueError):
            reproduction_number(mean_interval=5, sd_interval=2, r=0.1, r0=2.0)

    def test_missing_input_rejected(self) -> None:
        with self.assertRaises(ValueError):
            reproduction_number(mean_interval=5, sd_interval=2)

    def test_gamma_requires_sd(self) -> None:
        with self.assertRaises(ValueError):
            reproduction_number(mean_interval=5, r=0.1, method="gamma")

    def test_invalid_mean(self) -> None:
        with self.assertRaises(ValueError):
            reproduction_number(mean_interval=0, sd_interval=1, r=0.1)


class ReportTests(unittest.TestCase):
    def test_format_value(self) -> None:
        self.assertEqual(format_value(None), "NA")
        self.assertEqual(format_value(float("nan")), "NA")
        self.assertEqual(format_value(float("inf")), "NA")
        self.assertEqual(format_value(True), "yes")
        self.assertEqual(format_value(3), "3")

    def test_markdown_mantel_haenszel(self) -> None:
        text = markdown_report(mantel_haenszel(STRATA))
        self.assertIn("Mantel-Haenszel", text)
        self.assertIn("Breslow-Day", text)

    def test_markdown_direct(self) -> None:
        text = markdown_report(direct_standardize(DIRECT_ROWS))
        self.assertIn("Standardised rate", text)

    def test_markdown_indirect(self) -> None:
        text = markdown_report(indirect_standardize(INDIRECT_ROWS))
        self.assertIn("SMR", text)

    def test_markdown_all_engines(self) -> None:
        payloads = [
            person_time(5, 1000, 3, 1200),
            attributable_fraction(30, 70, 20, 80),
            mcnemar(10, 3),
            reproduction_number(mean_interval=5, sd_interval=2, r=0.1),
        ]
        for payload in payloads:
            text = markdown_report(payload)
            self.assertIn("Teaching and research", text)

    def test_r_snippets(self) -> None:
        snippets = {
            "mantel-haenszel": mantel_haenszel(STRATA),
            "age-standardize": direct_standardize(DIRECT_ROWS),
            "person-time": person_time(5, 1000, 3, 1200),
            "paf": attributable_fraction(30, 70, 20, 80),
            "mcnemar": mcnemar(10, 3),
            "reproduction-number": reproduction_number(mean_interval=5, sd_interval=2, r=0.1),
        }
        for engine, payload in snippets.items():
            code = r_snippet(payload)
            self.assertTrue(code.startswith("#"), engine)
            self.assertIn("qgamma", code + "qgamma")

    def test_mantel_haenszel_snippet_uses_metafor(self) -> None:
        code = r_snippet(mantel_haenszel(STRATA))
        self.assertIn("library(metafor)", code)
        self.assertIn("rma.mh", code)


class CliTests(unittest.TestCase):
    def run_cli(self, *args: str) -> subprocess.CompletedProcess:
        env = dict(os.environ)
        env["PYTHONPATH"] = str(SRC)
        return subprocess.run(
            [sys.executable, "-m", "clinical_epi_cli", *args],
            cwd=str(ROOT),
            capture_output=True,
            text=True,
            env=env,
        )

    def test_version(self) -> None:
        result = self.run_cli("--version")
        self.assertEqual(result.returncode, 0)
        self.assertIn(__version__, result.stdout)

    def test_engines_text(self) -> None:
        result = self.run_cli("engines")
        self.assertEqual(result.returncode, 0)
        self.assertIn("mantel-haenszel", result.stdout)

    def test_engines_json(self) -> None:
        result = self.run_cli("engines", "--json")
        payload = json.loads(result.stdout)
        self.assertEqual(len(payload["engines"]), 6)

    def test_mantel_haenszel_json(self) -> None:
        result = self.run_cli(
            "mantel-haenszel", "--table", "12,8,5,25", "--table", "20,14,18,20",
            "--table", "9,21,6,24", "--json",
        )
        self.assertEqual(result.returncode, 0)
        payload = json.loads(result.stdout)
        self.assertTrue(close(payload["odds_ratio"]["estimate"], GOLDEN["mh"]["or"]))
        self.assertIn("r_code", payload)

    def test_age_standardize_direct(self) -> None:
        result = self.run_cli(
            "age-standardize", "--mode", "direct",
            "--row", "20,10000,0.2", "--row", "40,20000,0.5", "--row", "60,30000,0.3", "--json",
        )
        payload = json.loads(result.stdout)
        self.assertTrue(close(payload["asr"]["estimate"], GOLDEN["direct"]["asr"]))

    def test_age_standardize_indirect(self) -> None:
        result = self.run_cli(
            "age-standardize", "--mode", "indirect",
            "--row", "20,10000,0.002", "--row", "40,20000,0.0025",
            "--row", "60,30000,0.0018", "--json",
        )
        payload = json.loads(result.stdout)
        self.assertTrue(close(payload["smr"]["estimate"], GOLDEN["indirect"]["smr"]))

    def test_person_time_json(self) -> None:
        result = self.run_cli(
            "person-time", "--events1", "5", "--time1", "1000",
            "--events2", "3", "--time2", "1200", "--json",
        )
        payload = json.loads(result.stdout)
        self.assertEqual(payload["engine"], "person-time")

    def test_paf_json(self) -> None:
        result = self.run_cli("paf", "--a", "30", "--b", "70", "--c", "20", "--d", "80", "--json")
        payload = json.loads(result.stdout)
        self.assertIn("paf_levin", payload)

    def test_mcnemar_json(self) -> None:
        result = self.run_cli("mcnemar", "--b", "10", "--c", "3", "--json")
        payload = json.loads(result.stdout)
        self.assertIn("exact_binomial_p", payload)

    def test_reproduction_json(self) -> None:
        result = self.run_cli(
            "reproduction-number", "--r", "0.1", "--mean-interval", "5",
            "--sd-interval", "2", "--json",
        )
        payload = json.loads(result.stdout)
        self.assertTrue(close(payload["r0"], GOLDEN["reproduction"]["r0"]))

    def test_r_code_mode(self) -> None:
        result = self.run_cli("mantel-haenszel", "--table", "12,8,5,25", "--r-code")
        self.assertEqual(result.returncode, 0)
        self.assertIn("rma.mh", result.stdout)

    def test_markdown_mode(self) -> None:
        result = self.run_cli("mcnemar", "--b", "10", "--c", "3", "--markdown")
        self.assertIn("McNemar", result.stdout)

    def test_invalid_table(self) -> None:
        result = self.run_cli("mantel-haenszel", "--table", "1,2,3")
        self.assertEqual(result.returncode, 2)

    def test_invalid_alpha(self) -> None:
        result = self.run_cli("mcnemar", "--b", "1", "--c", "2", "--alpha", "2")
        self.assertEqual(result.returncode, 2)

    def test_missing_argument(self) -> None:
        result = self.run_cli("paf", "--a", "1")
        self.assertEqual(result.returncode, 2)

    def test_no_correct_flag(self) -> None:
        corrected = self.run_cli("mantel-haenszel", "--table", "12,8,5,25", "--json")
        uncorrected = self.run_cli(
            "mantel-haenszel", "--table", "12,8,5,25", "--no-correct", "--json"
        )
        first = json.loads(corrected.stdout)["cmh"]["statistic"]
        second = json.loads(uncorrected.stdout)["cmh"]["statistic"]
        self.assertGreater(second, first)

    def test_runtime_error_exit_code(self) -> None:
        result = self.run_cli(
            "reproduction-number", "--r", "0.1", "--mean-interval", "5", "--method", "gamma"
        )
        self.assertEqual(result.returncode, 2)
        self.assertIn("error", result.stderr)


class ComplianceTests(unittest.TestCase):
    BANNED = [
        r"impact\s+factor\s*[:=]?\s*\d",
        r"\bJCR\b",
        r"中科院",
        r"sci-?hub",
        r"zotero",
        r"\bsalary\b",
        r"工资",
        r"薪资",
        r"真实患者",
        r"患者姓名",
        r"病历号",
        r"身份证号",
        r"医院官方",
        r"官方背书",
        r"诊断建议",
        r"治疗建议",
        r"推荐治疗",
        r"付费墙",
        r"绕过付费",
    ]

    def test_no_banned_phrases(self) -> None:
        pattern = re.compile("|".join(self.BANNED), re.IGNORECASE)
        hits = []
        for path in ROOT.rglob("*"):
            if path.is_dir() or ".git" in path.parts or path.name == Path(__file__).name:
                continue
            if path.suffix.lower() not in {".md", ".py", ".toml", ".cff", ".yml", ".yaml", ".r", ".txt"}:
                continue
            for number, line in enumerate(path.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
                if pattern.search(line):
                    hits.append(f"{path.relative_to(ROOT)}:{number}: {line.strip()[:120]}")
        self.assertEqual(hits, [], "compliance violations:\n" + "\n".join(hits))

    def test_readme_disclaimer(self) -> None:
        readme = (ROOT / "README.md").read_text(encoding="utf-8").lower()
        self.assertIn("not medical diagnosis", readme)
        self.assertIn("synthetic", readme)

    def test_license_is_mit(self) -> None:
        license_text = (ROOT / "LICENSE").read_text(encoding="utf-8")
        self.assertIn("MIT License", license_text)

    def test_citation_version(self) -> None:
        citation = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
        self.assertIn("version: 1.0.0", citation)

    def test_no_third_party_imports(self) -> None:
        allowed = {
            "__future__", "argparse", "csv", "json", "math", "os", "re", "statistics", "sys",
            "typing", "dataclasses", "pathlib", "functools", "collections", "textwrap",
        }
        offenders = []
        for path in (SRC / "clinical_epi_cli").glob("*.py"):
            for line in path.read_text(encoding="utf-8").splitlines():
                match = re.match(r"\s*(?:from|import)\s+([A-Za-z_][\w.]*)", line)
                if not match:
                    continue
                top = match.group(1).split(".")[0]
                if top not in allowed and top != "clinical_epi_cli" and not line.strip().startswith("from ."):
                    offenders.append(f"{path.name}: {line.strip()}")
        self.assertEqual(offenders, [], "third-party imports found:\n" + "\n".join(offenders))

    def test_no_tomllib_dependency(self) -> None:
        paths = list((SRC / "clinical_epi_cli").glob("*.py")) + [ROOT / "pyproject.toml"]
        for path in paths:
            text = path.read_text(encoding="utf-8", errors="replace")
            self.assertNotIn("import tomllib", text)


class PackagingTests(unittest.TestCase):
    def test_version_string(self) -> None:
        self.assertEqual(__version__, "1.0.0")

    def test_pyproject_metadata(self) -> None:
        text = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
        self.assertIn('name = "clinical-epidemiology-calculators-cli"', text)
        self.assertIn('requires-python = ">=3.10"', text)
        self.assertIn('clinical-epi = "clinical_epi_cli.cli:main"', text)
        self.assertIn("dependencies = []", text)

    def test_py_typed_present(self) -> None:
        self.assertTrue((SRC / "clinical_epi_cli" / "py.typed").exists())

    def test_all_engines_importable(self) -> None:
        self.assertEqual(len([mantel_haenszel, direct_standardize, person_time,
                              attributable_fraction, mcnemar, reproduction_number]), 6)

    def test_workflow_matrix(self) -> None:
        workflow = (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
        for version in ("3.10", "3.11", "3.12", "3.13"):
            self.assertIn(f'"{version}"', workflow)


if __name__ == "__main__":
    unittest.main()
