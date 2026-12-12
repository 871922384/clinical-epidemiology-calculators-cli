#!/usr/bin/env Rscript
# R 4.6.1 cross-check for clinical-epidemiology-calculators-cli.
#
# Every reference value below is computed independently in R (metafor for the
# Mantel-Haenszel fits, stats for the CMH test, uniroot/qgamma for the Poisson
# limits).  The script then runs the Python CLI for the same inputs and reports
# the largest absolute difference per engine.
#
# Usage (from the repository root):
#   Rscript examples/r_cross_check.R                 # compare and print a table
#   Rscript examples/r_cross_check.R --emit tests/r_golden.json
#
# Requires: R >= 4.0, metafor, jsonlite.

suppressPackageStartupMessages({
  library(metafor)
  library(jsonlite)
})

alpha <- 0.05
z <- qnorm(1 - alpha / 2)

cli <- function(...) {
  args <- c("-m", "clinical_epi_cli", ...)
  out <- system2("python3", args, stdout = TRUE, stderr = TRUE,
                 env = "PYTHONPATH=src")
  status <- attr(out, "status")
  if (!is.null(status) && status != 0) {
    stop(paste(out, collapse = "\n"))
  }
  fromJSON(paste(out, collapse = "\n"), simplifyVector = TRUE, simplifyDataFrame = FALSE)
}

# ---------------------------------------------------------------- 1. MH ----
mh_tables <- list(c(12, 8, 5, 25), c(20, 14, 18, 20), c(9, 21, 6, 24))
ai <- vapply(mh_tables, `[`, 0, 1)
bi <- vapply(mh_tables, `[`, 0, 2)
ci_counts <- vapply(mh_tables, `[`, 0, 3)
di <- vapply(mh_tables, `[`, 0, 4)

or_fit <- rma.mh(ai = ai, bi = bi, ci = ci_counts, di = di, measure = "OR", add = 0)
rr_fit <- rma.mh(ai = ai, bi = bi, ci = ci_counts, di = di, measure = "RR", add = 0)

arr <- array(0, dim = c(2, 2, length(ai)))
for (i in seq_along(ai)) {
  arr[, , i] <- matrix(c(ai[i], bi[i], ci_counts[i], di[i]), nrow = 2, byrow = TRUE)
}
cmh <- mantelhaen.test(arr, correct = TRUE)

mh_ref <- list(
  or = exp(or_fit$b[1]),
  or_lower = exp(or_fit$ci.lb),
  or_upper = exp(or_fit$ci.ub),
  rr = exp(rr_fit$b[1]),
  rr_lower = exp(rr_fit$ci.lb),
  rr_upper = exp(rr_fit$ci.ub),
  cmh = as.numeric(cmh$statistic),
  cmh_p = cmh$p.value,
  bd = or_fit$BD,
  bd_p = or_fit$BDp
)

# ------------------------------------------------------- 2. direct ASR ----
asr_cases <- c(20, 40, 60)
asr_pop <- c(10000, 20000, 30000)
asr_w <- c(0.2, 0.5, 0.3)

asr <- sum(asr_w * asr_cases / asr_pop) / sum(asr_w)
asr_var <- sum(asr_w^2 * asr_cases / asr_pop^2) / sum(asr_w)^2
asr_shape <- asr^2 / asr_var

direct_ref <- list(
  asr = asr,
  asr_lower = qgamma(alpha / 2, asr_shape) * asr_var / asr,
  asr_upper = qgamma(1 - alpha / 2, asr_shape + 1) * asr_var / asr,
  crude = sum(asr_cases) / sum(asr_pop),
  variance = asr_var
)

# ----------------------------------------------------- 3. indirect SMR ----
ind_cases <- c(20, 40, 60)
ind_pop <- c(10000, 20000, 30000)
ind_ref_rate <- c(0.0020, 0.0025, 0.0018)

observed <- sum(ind_cases)
expected <- sum(ind_pop * ind_ref_rate)
snr_byar <- c(
  observed * (1 - 1 / (9 * observed) - z / (3 * sqrt(observed)))^3,
  (observed + 1) * (1 - 1 / (9 * (observed + 1)) + z / (3 * sqrt(observed + 1)))^3
) / expected
snr_exact <- c(qgamma(alpha / 2, observed), qgamma(1 - alpha / 2, observed + 1)) / expected

indirect_ref <- list(
  observed = observed,
  expected = expected,
  smr = observed / expected,
  byar_lower = snr_byar[1],
  byar_upper = snr_byar[2],
  exact_lower = snr_exact[1],
  exact_upper = snr_exact[2]
)

# ------------------------------------------------------ 4. person-time ----
e1 <- 5; t1 <- 1000
e2 <- 3; t2 <- 1200
rate1 <- e1 / t1
rate2 <- e2 / t2

midp <- function(e, t) {
  lower_mu <- uniroot(
    function(mu) ppois(e, mu, lower.tail = FALSE) + 0.5 * dpois(e, mu) - alpha / 2,
    c(1e-10, 20 * (e + 1)), tol = 1e-14
  )$root
  upper_mu <- uniroot(
    function(mu) ppois(e - 1, mu) + 0.5 * dpois(e, mu) - alpha / 2,
    c(1e-10, 20 * (e + 1)), tol = 1e-14
  )$root
  c(lower_mu / t, upper_mu / t)
}

mp1 <- midp(e1, t1)
mp2 <- midp(e2, t2)

irr <- rate1 / rate2
irr_wald <- exp(log(irr) + c(-1, 1) * z * sqrt(1 / e1 + 1 / e2))
cond_ci <- binom.test(e1, e1 + e2)$conf.int
irr_exact <- cond_ci * t2 / ((1 - cond_ci) * t1)

ird <- rate1 - rate2
ird_ci <- ird + c(-1, 1) * z * sqrt(e1 / t1^2 + e2 / t2^2)

pt_ref <- list(
  rate1 = rate1,
  rate1_exact_lower = qgamma(alpha / 2, e1) / t1,
  rate1_exact_upper = qgamma(1 - alpha / 2, e1 + 1) / t1,
  rate1_midp_lower = mp1[1],
  rate1_midp_upper = mp1[2],
  rate2_midp_lower = mp2[1],
  rate2_midp_upper = mp2[2],
  irr = irr,
  irr_wald_lower = irr_wald[1],
  irr_wald_upper = irr_wald[2],
  irr_exact_lower = irr_exact[1],
  irr_exact_upper = irr_exact[2],
  ird = ird,
  ird_lower = ird_ci[1],
  ird_upper = ird_ci[2]
)

# --------------------------------------------------------------- 5. PAF ----
pa <- 30; pb <- 70; pc <- 20; pd <- 80
paf_rr <- pa * pd / (pb * pc)
paf_pe <- pb / (pb + pd)
paf_pc <- pa / (pa + pc)
paf_levin <- paf_pe * (paf_rr - 1) / (1 + paf_pe * (paf_rr - 1))
paf_miet <- paf_pc * (paf_rr - 1) / paf_rr
paf_afe <- (paf_rr - 1) / paf_rr
vlog <- 1 / pa + 1 / pb + 1 / pc + 1 / pd

ci_from_paf <- function(paf, variance) {
  se <- sqrt(variance) / (1 - paf)
  1 - exp(log(1 - paf) + c(1, -1) * z * se)
}

v_levin <- ((paf_rr - 1) / (1 + paf_pe * (paf_rr - 1))^2)^2 * paf_pe * (1 - paf_pe) / (pb + pd) +
  (paf_pe * paf_rr / (1 + paf_pe * (paf_rr - 1))^2)^2 * vlog
v_miet <- ((paf_rr - 1) / paf_rr)^2 * paf_pc * (1 - paf_pc) / (pa + pc) +
  (paf_pc / paf_rr)^2 * vlog
levin_ci <- ci_from_paf(paf_levin, v_levin)
miet_ci <- ci_from_paf(paf_miet, v_miet)
afe_ci <- 1 - exp(-log(paf_rr) + c(1, -1) * z * sqrt(vlog))

paf_ref <- list(
  rr = paf_rr,
  levin = paf_levin,
  levin_lower = levin_ci[1],
  levin_upper = levin_ci[2],
  miettinen = paf_miet,
  miettinen_lower = miet_ci[1],
  miettinen_upper = miet_ci[2],
  afe = paf_afe,
  afe_lower = afe_ci[1],
  afe_upper = afe_ci[2]
)

# ----------------------------------------------------------- 6. McNemar ----
mb <- 10; mc <- 3
mn <- mb + mc
mc_or <- mb / mc
mc_wald <- exp(log(mc_or) + c(-1, 1) * z * sqrt(1 / mb + 1 / mc))
mc_ci <- binom.test(mb, mn)$conf.int
mc_exact <- mc_ci / (1 - mc_ci)
mc_test <- mcnemar.test(matrix(c(0, mb, mc, 0), nrow = 2), correct = TRUE)

mcnemar_ref <- list(
  or = mc_or,
  wald_lower = mc_wald[1],
  wald_upper = mc_wald[2],
  exact_lower = mc_exact[1],
  exact_upper = mc_exact[2],
  chi2 = as.numeric(mc_test$statistic),
  chi2_p = mc_test$p.value,
  exact_p = binom.test(mb, mn, 0.5)$p.value
)

# -------------------------------------------------- 7. reproduction no. ----
gi_mu <- 5; gi_sigma <- 2; growth <- 0.1
r0_gamma <- (1 + growth * gi_sigma^2 / gi_mu)^(gi_mu^2 / gi_sigma^2)

repro_ref <- list(
  r0 = r0_gamma,
  r0_fixed = exp(growth * gi_mu),
  doubling = log(2) / growth
)

golden <- list(
  alpha = alpha,
  mh = mh_ref,
  direct = direct_ref,
  indirect = indirect_ref,
  person_time = pt_ref,
  paf = paf_ref,
  mcnemar = mcnemar_ref,
  reproduction = repro_ref
)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 2 && args[1] == "--emit") {
  write_json(golden, args[2], auto_unbox = TRUE, digits = 17, pretty = TRUE)
  cat("wrote", args[2], "\n")
  quit(status = 0)
}

# --------------------------------------------------------- compare block ----
mh_py <- cli("mantel-haenszel", "--table", "12,8,5,25", "--table", "20,14,18,20",
             "--table", "9,21,6,24", "--json")
direct_py <- cli("age-standardize", "--mode", "direct",
                 "--row", "20,10000,0.2", "--row", "40,20000,0.5", "--row", "60,30000,0.3", "--json")
indirect_py <- cli("age-standardize", "--mode", "indirect",
                   "--row", "20,10000,0.002", "--row", "40,20000,0.0025",
                   "--row", "60,30000,0.0018", "--json")
pt_py <- cli("person-time", "--events1", "5", "--time1", "1000",
             "--events2", "3", "--time2", "1200", "--json")
paf_py <- cli("paf", "--a", "30", "--b", "70", "--c", "20", "--d", "80", "--json")
mc_py <- cli("mcnemar", "--b", "10", "--c", "3", "--json")
repro_py <- cli("reproduction-number", "--r", "0.1", "--mean-interval", "5",
                "--sd-interval", "2", "--method", "gamma", "--json")

pairs <- list(
  c("mh.or", mh_ref$or, mh_py$odds_ratio$estimate),
  c("mh.or_lower", mh_ref$or_lower, mh_py$odds_ratio$ci_lower),
  c("mh.or_upper", mh_ref$or_upper, mh_py$odds_ratio$ci_upper),
  c("mh.rr", mh_ref$rr, mh_py$risk_ratio$estimate),
  c("mh.rr_lower", mh_ref$rr_lower, mh_py$risk_ratio$ci_lower),
  c("mh.rr_upper", mh_ref$rr_upper, mh_py$risk_ratio$ci_upper),
  c("mh.cmh", mh_ref$cmh, mh_py$cmh$statistic),
  c("mh.cmh_p", mh_ref$cmh_p, mh_py$cmh$p_value),
  c("mh.bd", mh_ref$bd, mh_py$breslow_day$statistic),
  c("mh.bd_p", mh_ref$bd_p, mh_py$breslow_day$p_value),
  c("direct.asr", direct_ref$asr, direct_py$asr$estimate),
  c("direct.asr_lower", direct_ref$asr_lower, direct_py$asr$ci_lower),
  c("direct.asr_upper", direct_ref$asr_upper, direct_py$asr$ci_upper),
  c("direct.crude", direct_ref$crude, direct_py$crude_rate),
  c("indirect.smr", indirect_ref$smr, indirect_py$smr$estimate),
  c("indirect.byar_lower", indirect_ref$byar_lower, indirect_py$smr$ci_lower_byar),
  c("indirect.byar_upper", indirect_ref$byar_upper, indirect_py$smr$ci_upper_byar),
  c("indirect.exact_lower", indirect_ref$exact_lower, indirect_py$smr$ci_lower_exact),
  c("indirect.exact_upper", indirect_ref$exact_upper, indirect_py$smr$ci_upper_exact),
  c("pt.rate1", pt_ref$rate1, pt_py$groups[[1]]$estimate),
  c("pt.exact_lower", pt_ref$rate1_exact_lower, pt_py$groups[[1]]$exact_ci$lower),
  c("pt.exact_upper", pt_ref$rate1_exact_upper, pt_py$groups[[1]]$exact_ci$upper),
  c("pt.midp_lower", pt_ref$rate1_midp_lower, pt_py$groups[[1]]$mid_p_ci$lower),
  c("pt.midp_upper", pt_ref$rate1_midp_upper, pt_py$groups[[1]]$mid_p_ci$upper),
  c("pt.irr", pt_ref$irr, pt_py$irr$estimate),
  c("pt.irr_wald_lower", pt_ref$irr_wald_lower, pt_py$irr$ci_lower),
  c("pt.irr_wald_upper", pt_ref$irr_wald_upper, pt_py$irr$ci_upper),
  c("pt.irr_exact_lower", pt_ref$irr_exact_lower, pt_py$irr$ci_lower_exact),
  c("pt.irr_exact_upper", pt_ref$irr_exact_upper, pt_py$irr$ci_upper_exact),
  c("pt.ird", pt_ref$ird, pt_py$ird$estimate),
  c("pt.ird_lower", pt_ref$ird_lower, pt_py$ird$ci_lower),
  c("pt.ird_upper", pt_ref$ird_upper, pt_py$ird$ci_upper),
  c("paf.rr", paf_ref$rr, paf_py$risk_ratio),
  c("paf.levin", paf_ref$levin, paf_py$paf_levin$estimate),
  c("paf.levin_lower", paf_ref$levin_lower, paf_py$paf_levin$ci_lower),
  c("paf.levin_upper", paf_ref$levin_upper, paf_py$paf_levin$ci_upper),
  c("paf.miettinen", paf_ref$miettinen, paf_py$paf_miettinen$estimate),
  c("paf.miettinen_lower", paf_ref$miettinen_lower, paf_py$paf_miettinen$ci_lower),
  c("paf.miettinen_upper", paf_ref$miettinen_upper, paf_py$paf_miettinen$ci_upper),
  c("paf.afe", paf_ref$afe, paf_py$attributable_fraction_exposed$estimate),
  c("paf.afe_lower", paf_ref$afe_lower, paf_py$attributable_fraction_exposed$ci_lower),
  c("paf.afe_upper", paf_ref$afe_upper, paf_py$attributable_fraction_exposed$ci_upper),
  c("mcnemar.or", mcnemar_ref$or, mc_py$odds_ratio$estimate),
  c("mcnemar.wald_lower", mcnemar_ref$wald_lower, mc_py$odds_ratio$ci_lower_wald),
  c("mcnemar.wald_upper", mcnemar_ref$wald_upper, mc_py$odds_ratio$ci_upper_wald),
  c("mcnemar.exact_lower", mcnemar_ref$exact_lower, mc_py$odds_ratio$ci_lower_exact),
  c("mcnemar.exact_upper", mcnemar_ref$exact_upper, mc_py$odds_ratio$ci_upper_exact),
  c("mcnemar.chi2", mcnemar_ref$chi2, mc_py$chi_square$statistic_continuity),
  c("mcnemar.chi2_p", mcnemar_ref$chi2_p, mc_py$chi_square$p_value_continuity),
  c("mcnemar.exact_p", mcnemar_ref$exact_p, mc_py$exact_binomial_p),
  c("repro.r0", repro_ref$r0, repro_py$r0),
  c("repro.doubling", repro_ref$doubling, repro_py$doubling_time)
)

rows <- do.call(rbind, lapply(pairs, function(item) {
  r_value <- as.numeric(item[2])
  py_value <- as.numeric(item[3])
  data.frame(key = item[1], r = r_value, python = py_value,
             abs_diff = abs(r_value - py_value), stringsAsFactors = FALSE)
}))

print(rows, row.names = FALSE, digits = 12)

by_engine <- sub("\\..*$", "", rows$key)
summary <- aggregate(rows$abs_diff, by = list(engine = by_engine), max)
names(summary)[2] <- "max_abs_diff"
cat("\nLargest absolute difference per engine:\n")
print(summary, row.names = FALSE, digits = 12)

tolerance <- 1e-9
worst <- max(rows$abs_diff)
cat(sprintf("\nGlobal maximum absolute difference: %.3e (tolerance %.0e)\n", worst, tolerance))
if (!is.finite(worst) || worst > tolerance) {
  cat("RESULT: FAIL\n")
  quit(status = 1)
}
cat("RESULT: PASS\n")
