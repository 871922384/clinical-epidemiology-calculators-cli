# clinical-epidemiology-calculators-cli

**Zero-dependency Python CLI for six core clinical epidemiology calculations, numerically cross-checked against R 4.6.1.**

A small, auditable calculator for the analyses that appear in almost every cohort, case-control and outbreak report: stratified Mantel-Haenszel pooling, age standardisation, person-time incidence, population attributable fractions, paired McNemar tests and reproduction-number conversion. Every engine returns structured JSON, a Markdown report table and a runnable R reproduction snippet.

**零依赖的临床流行病学核心计算引擎，六大分析全部与本机 R 4.6.1 数值交叉校验。** 每个引擎同时输出结构化 JSON、Markdown 报告表与可直接运行的 R 复现代码片段。仅用于教学、科研与方法学验证，不构成任何医疗诊疗建议。

---

## Why this exists / 为什么做这个

Epidemiology calculations are usually spread across a textbook formula, a spreadsheet, and a remembered R snippet. This package puts the formula, the interval, the heterogeneity test and the reproducible R code in one place, with no third-party dependencies:

- **Auditable arithmetic.** Each kernel is written from the published formula in plain Python, so a reviewer can read the exact operation order.
- **R parity where it matters.** Point estimates, 95% intervals and p-values are checked against R 4.6.1 at `1e-9` tolerance; the current maximum absolute difference is **9.9e-14**.
- **One command, three outputs.** `--json` for pipelines, the default Markdown table for reports, `--r-code` for the R equivalent.
- **Teaching boundary.** The tools calculate; they do not recommend diagnosis or treatment.

---

## The six engines / 六大引擎

| Engine | What it computes | Key methods |
| --- | --- | --- |
| `mantel-haenszel` | Pooled OR and RR across strata, with a heterogeneity test | Robins-Breslow-Greenland OR interval, Greenland-Robins RR interval, CMH chi-square, Breslow-Day |
| `age-standardize` | Direct standardised rate (ASR) or indirect standardised ratio (SMR) | Fay-Feuer gamma interval; Byar and exact Poisson intervals |
| `person-time` | Incidence density, rate ratio and rate difference | Exact and mid-P Poisson intervals; Wald and exact conditional IRR |
| `paf` | Population attributable fraction and exposed-group fraction | Levin, Miettinen, delta-method intervals |
| `mcnemar` | 1:1 paired binary comparison | Wald and exact conditional OR, continuity-corrected chi-square, exact binomial p |
| `reproduction-number` | Growth rate ↔ basic reproduction number | Wallinga-Lipsitch moment-generating-function conversion for fixed, gamma and exponential generation intervals |

---

## Install / 安装

Python 3.10 or newer. No third-party runtime dependencies.

```bash
pip install clinical-epidemiology-calculators-cli
```

From a checkout:

```bash
git clone https://github.com/871922384/clinical-epidemiology-calculators-cli.git
cd clinical-epidemiology-calculators-cli
python3 -m pip install -e .
clinical-epi --version
```

The module can also be used without installation:

```bash
PYTHONPATH=src python3 -m clinical_epi_cli engines
```

---

## Quick start / 快速开始

### 1. Stratified Mantel-Haenszel

```bash
clinical-epi mantel-haenszel \
  --table 12,8,5,25 \
  --table 20,14,18,20 \
  --table 9,21,6,24 \
  --json
```

Each `--table` is `a,b,c,d` for one stratum: exposed cases, exposed non-cases, unexposed cases, unexposed non-cases. The payload reports the pooled OR and RR with their intervals, the CMH statistic and p-value, and the Breslow-Day statistic with `k - 1` degrees of freedom. A large Breslow-Day p-value is consistent with a common effect; a small one suggests effect modification, so the stratum-specific estimates should be reported instead of a single pooled value.

### 2. Direct and indirect standardisation

```bash
clinical-epi age-standardize --mode direct \
  --row 20,10000,0.2 --row 40,20000,0.5 --row 60,30000,0.3 --json

clinical-epi age-standardize --mode indirect \
  --row 20,10000,0.002 --row 40,20000,0.0025 --row 60,30000,0.0018 --json
```

Direct rows are `cases,population,standard_weight`. Indirect rows are `cases,population,reference_rate`. The direct interval uses the Fay-Feuer gamma construction; the indirect SMR reports both the Byar approximation and the exact Poisson interval.

### 3. Person-time incidence

```bash
clinical-epi person-time --events1 5 --time1 1000 --events2 3 --time2 1200 --json
```

Returns each group's incidence density with exact and mid-P intervals, the incidence rate ratio with Wald and exact conditional intervals, and the incidence rate difference with a Wald interval. Mid-P intervals are narrower than exact intervals by construction and are useful when sparse strata make exact limits overly conservative.

### 4. Population attributable fraction

```bash
clinical-epi paf --a 30 --b 70 --c 20 --d 80 --json
```

`a` and `c` are exposed and unexposed cases; `b` and `d` are exposed and unexposed non-cases. The exposure odds ratio approximates the risk ratio under the rare-outcome assumption. Levin's formula uses exposure prevalence in the population; Miettinen's formula uses exposure prevalence among cases. Both carry delta-method intervals on the `log(1 - PAF)` scale, and the exposed-group fraction `AF_e = (RR - 1) / RR` is reported with its own interval.

### 5. Paired McNemar

```bash
clinical-epi mcnemar --b 10 --c 3 --json
```

Reports the discordant-pair odds ratio `b / c`, a Wald interval, an exact conditional interval obtained by transforming the Clopper-Pearson interval for the discordant proportion, the continuity-corrected McNemar chi-square, and the exact two-sided binomial p-value.

### 6. Reproduction number

```bash
clinical-epi reproduction-number --r 0.1 --mean-interval 5 --sd-interval 2 --json
clinical-epi reproduction-number --r0 1.62 --mean-interval 5 --sd-interval 2 --json
```

For a gamma generation interval with mean `mu` and standard deviation `sigma`:

```text
R0 = (1 + r * sigma^2 / mu) ^ (mu^2 / sigma^2)
```

`--method fixed-generation` reduces this to `exp(r * mu)`; `--method exponential` gives `1 + r * mu`. Supplying `--r0` inverts the relation. The output also includes the doubling time `ln(2) / r` and an optional interval propagated from `--r-ci-lower` / `--r-ci-upper`.

### Output formats

All engines accept:

| Flag | Effect |
| --- | --- |
| `--json` | Structured JSON, with a top-level `r_code` string |
| `--markdown` | Markdown report table (also the default) |
| `--r-code` | Print only the runnable R reproduction snippet |
| `--alpha` | Two-sided alpha, default `0.05` |

Non-finite values are emitted as `null` in JSON so that downstream parsers never see `NaN` or `Infinity`.

---

## R cross-check / R 数值校验

The repository ships `examples/r_cross_check.R`, which recomputes every estimate in R and compares it with the Python CLI for the same inputs:

```bash
Rscript examples/r_cross_check.R
```

The reference side uses `metafor::rma.mh` for the Mantel-Haenszel fits, `stats::mantelhaen.test` for the CMH test, and `qgamma` / `uniroot` / `binom.test` for the interval work. Current result on R 4.6.1:

| Engine | Maximum absolute difference |
| --- | --- |
| mantel-haenszel | 9.8e-15 |
| age-standardize (direct) | 9.9e-18 |
| age-standardize (indirect) | 4.0e-15 |
| person-time | 0.0 |
| paf | 0.0 |
| mcnemar | 9.9e-14 |
| reproduction-number | 0.0 |

Global maximum: **9.95e-14**, well inside the `1e-9` gate and close to double-precision round-off.

The same reference values are frozen in `tests/r_golden.json` and replayed by the unit tests, so CI does not need R installed:

```bash
Rscript examples/r_cross_check.R --emit tests/r_golden.json
python3 -m unittest discover -s tests -v
```

---

## Design notes / 方法说明

- **Mantel-Haenszel OR.** `OR_MH = Σ(ad/n) / Σ(bc/n)` with the Robins-Breslow-Greenland variance
  `P/(2S²) + Q/(2ST) + R/(2T²)`, where `P = Σ(a+d)ad/n²`, `Q = Σ((a+d)bc + (b+c)ad)/n²`, `R = Σ(b+c)bc/n²`, `S = Σad/n`, `T = Σbc/n`.
- **Mantel-Haenszel RR.** The Greenland-Robins variance is implemented in the same arithmetic order as `metafor::rma.mh`, including the `(a + c)` and `(a/n)c` terms, so the interval matches R rather than a textbook variant.
- **CMH.** `(Σa - ΣE)² / ΣV` with the optional 0.5 continuity correction and `V` using the `n - 1` denominator, matching `stats::mantelhaen.test`.
- **Breslow-Day.** The expected cell is the root of `(ψ-1)x² - (ψ(n1+m1) + (n2-m1))x + ψ n1 m1 = 0` inside the feasible margin range, with `Var = 1 / Σ(1/Ej)`. Strata with a zero expected cell are skipped.
- **Fay-Feuer.** `shape = ASR² / Var`, `scale = Var / ASR`; the lower limit uses `Gamma(shape)` and the upper limit uses `Gamma(shape + 1)`.
- **SMR.** `O / E` with Byar's cube-root approximation and the exact interval `(qgamma(α/2, O), qgamma(1-α/2, O+1)) / E`.
- **Person-time.** Exact intervals use the gamma/Poisson duality; mid-P limits solve `P(X > D) + 0.5 P(X = D) = α/2` and `P(X < D) + 0.5 P(X = D) = α/2` numerically.
- **PAF.** Delta method on `(p, log RR)`; the interval is built on `log(1 - PAF)` to keep the upper bound below one.
- **McNemar.** Exact interval from `Clopper-Pearson(b; b+c)` transformed by `OR = π / (1 - π)`.
- **Reproduction number.** `R0 = 1 / E[exp(-rT)]`; the gamma moment generating function gives the closed form above.

All special functions (regularised incomplete gamma and beta, their inverses, normal and chi-square quantiles) are implemented in `mathx.py` with the standard library only.

---

## Testing and CI / 测试与持续集成

- `unittest` suite covering the six engines, mathematical identities, boundary and zero-cell cases, the frozen R 4.6.1 reference values, CLI exit codes and compliance scanning.
- `.github/workflows/ci.yml` runs Python 3.10, 3.11, 3.12 and 3.13, then builds a wheel and smoke-tests the installed `clinical-epi` command.

```bash
python3 -m unittest discover -s tests -v
python3 -m build
```

---

## Compliance boundaries / 合规边界

These boundaries are part of the tool, not a disclaimer bolted on afterwards.

- **Synthetic and aggregate inputs only.** Examples and tests use invented counts. The package ships no patient records and no protected health information, and it is not a chart-review or record-linkage system.
- **Teaching and research aid.** Outputs are statistical estimates. They are not medical diagnosis, treatment advice or a substitute for a qualified analyst.
- **No commercial citation metrics.** The project publishes no journal ranking, citation index score or publisher metric.
- **No access-control circumvention.** Nothing here retrieves or reconstructs restricted full text.
- **No institutional claim.** Nothing here implies hospital, journal or society endorsement.

以上边界属于产品定义：仅使用合成或聚合计数；不含患者记录与受保护健康信息；输出为统计估计，不用于诊断或治疗决策；不发布商业引文指标；不规避任何访问控制；不宣称机构背书。

---

## Related open tools / 生态互链

- [Jikeyan biostatistics guides](https://global.jikeyan.cn/en/biostatistics/) · [中文生物统计指南](https://jikeyan.cn/biostatistics/) — formula sheets and worked examples for the methods implemented here.
- [`jikeyan-research-mcp`](https://github.com/871922384/jikeyan-research-mcp) — 27 no-auth MCP tools for clinical research, including Table 1, regression, survival, competing risks and network meta-analysis.
- [`jikeyan-agent-skills`](https://github.com/871922384/jikeyan-agent-skills) — 20 cross-platform agent skills for biomedical writing and biostatistics.
- [`clinical-biostatistics-r-templates`](https://github.com/871922384/clinical-biostatistics-r-templates) — 16 independent R 4.x scripts with synthetic datasets for the same analysis families.

---

## Citation and license / 引用与许可

Code is released under the MIT License. See `CITATION.cff` for the machine-readable citation. If you use the package in a methods section, cite the software version and the original methodological references listed in `docs/methods.md`-style comments inside each engine (Levin 1953; Miettinen 1974; Greenland & Robins 1985; Robins, Breslow & Greenland 1986; Breslow & Day 1980; Fay & Feuer 1997; Wallinga & Lipsitch 2007).
