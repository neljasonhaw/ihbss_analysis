# ==============================================================================
# HIV Testing and Pre-Exposure Prophylaxis Use among Youth aged 15-24 Years 
# in the Philippines, 2015-2022
# Code by: Nel Jason Haw, PhD
# Date last modified: 2026-12-08
# ==============================================================================

library(tidyverse)

# ==============================================================================
# Helper functions to estimate Wilson score method 95% CI for prevalence,
# Katz log method 95% CI for prevalence ratio (PR)
# Newcombe-Wilson 95% CI for prevalence differences (PD)
# ==============================================================================

# Design-effect-adjusted Wilson score 95% CI
wilson_ci <- function(p, N, deff = 2.0, conf = 0.95) {
  z     <- qnorm(1 - (1 - conf) / 2)
  N_eff <- round(N / deff)
  x_eff <- round(p * N_eff)
  p_hat <- x_eff / N_eff
  
  denom  <- 1 + z^2 / N_eff
  center <- (p_hat + z^2 / (2 * N_eff)) / denom
  half   <- (z * sqrt((p_hat * (1 - p_hat) + z^2 / (4 * N_eff)) / N_eff)) / denom
  
  tibble(
    x_eff = x_eff,
    N_eff = N_eff,
    ci_lo = pmax(0, center - half),
    ci_hi = pmin(1, center + half)
  )
}

# Prevalence Ratio (Katz log method) & Prevalence Difference (Newcombe-Wilson)
# Compares 15-17 years (group 1) vs. 18-24 years (group 2, reference)
calc_disparity <- function(p1, N1, p2, N2, deff = 2.0, conf = 0.95) {
  z  <- qnorm(1 - (1 - conf) / 2)
  w1 <- wilson_ci(p1, N1, deff, conf)
  w2 <- wilson_ci(p2, N2, deff, conf)
  
  # Katz log method for PR
  pr     <- p1 / p2
  se_log <- sqrt((1 - p1) / w1$x_eff + (1 - p2) / w2$x_eff)
  pr_lo  <- exp(log(pr) - z * se_log)
  pr_hi  <- exp(log(pr) + z * se_log)
  
  # Newcombe-Wilson hybrid score interval for PD = p1 - p2
  p1_hat <- w1$x_eff / w1$N_eff
  p2_hat <- w2$x_eff / w2$N_eff
  pd     <- p1 - p2
  pd_lo  <- pmax(-1, pd - sqrt((p1_hat - w1$ci_lo)^2 + (w2$ci_hi - p2_hat)^2))
  pd_hi  <- pmin( 1, pd + sqrt((w1$ci_hi - p1_hat)^2 + (p2_hat - w2$ci_lo)^2))
  
  tibble(
    PR = pr, PR_lo = pr_lo, PR_hi = pr_hi,
    PD = pd, PD_lo = pd_lo, PD_hi = pd_hi
  )
}

# ==============================================================================
# Source aggregate data (from FOI request)
# ==============================================================================

# HIV Testing (2015, 2018, 2022)
# In 2022, DOH-EB reported past 12-month testing conditionally among ever-tested;
# unconditional prevalence = p(Ever) * p(Past 12m | Ever).
testing_raw <- tribble(
  ~Year, ~Age,          ~Ever_p, ~Ever_n, ~Ever_N, ~p12m_EB_p, ~p12m_n, ~p12m_N_EB, ~p12m_cond,
  2015,  "15-17 years", 0.0675,  118,     1743,    0.0567,     98,      1743,       FALSE,
  2015,  "18-24 years", 0.2087,  941,     4595,    0.1626,     730,     4595,       FALSE,
  2018,  "15-17 years", 0.1550,  85,      572,     0.1229,     65,      571,        FALSE,
  2018,  "18-24 years", 0.3982,  762,     1968,    0.3131,     602,     1966,       FALSE,
  2022,  "15-17 years", 0.1049,  154,     1337,    0.7924,     110,     154,        TRUE,
  2022,  "18-24 years", 0.3062,  933,     3140,    0.6497,     578,     933,        TRUE
) |>
  mutate(
    Sampling      = if_else(Year <= 2018, "TLS", "RDS"),
    p12m_uncond_p = if_else(p12m_cond, Ever_p * p12m_EB_p, p12m_EB_p),
    p12m_N_uncond = if_else(p12m_cond, Ever_N, p12m_N_EB)
  )

# 2022 PrEP Cascade
# Conditional proportions multiplied sequentially to unconditional prevalence.
# Unweighted counts <5 suppressed as NA_integer_ to prevent disclosure.
prep_raw <- tribble(
  ~Stage,                           ~Age,          ~Cond_p, ~n,          ~N_cond,     ~N_total,
  "Aware of PrEP",                  "15-17 years", 0.0556,  87L,         1337L,       1337L,
  "Aware of PrEP",                  "18-24 years", 0.1771,  477L,        3140L,       3140L,
  "Ever offered PrEP by a provider","15-17 years", 0.1168,  19L,         87L,         1337L,
  "Ever offered PrEP by a provider","18-24 years", 0.2927,  134L,        477L,        3140L,
  "Ever taken PrEP",                "15-17 years", 0.3002,  NA_integer_, 19L,         1337L,
  "Ever taken PrEP",                "18-24 years", 0.2496,  30L,         134L,        3140L,
  "Currently taking PrEP",          "15-17 years", 0.8576,  NA_integer_, NA_integer_, 1337L,
  "Currently taking PrEP",          "18-24 years", 0.6307,  17L,         30L,         3140L
) |>
  mutate(Stage = factor(Stage, levels = c(
    "Aware of PrEP",
    "Ever offered PrEP by a provider",
    "Ever taken PrEP",
    "Currently taking PrEP"
  ))) |>
  group_by(Age) |>
  arrange(Stage, .by_group = TRUE) |>
  mutate(Uncond_p = cumprod(Cond_p)) |>
  ungroup()

# ==============================================================================
# Primary analysis (at design effect = 2.0)
# ==============================================================================

testing_est <- testing_raw |>
  pivot_longer(
    cols = c(p12m_uncond_p, Ever_p),
    names_to = "Outcome", values_to = "p"
  ) |>
  mutate(
    N_use   = if_else(Outcome == "Ever_p", Ever_N, p12m_N_uncond),
    n_raw   = if_else(Outcome == "Ever_p", Ever_n, p12m_n),
    Outcome = factor(
      if_else(Outcome == "Ever_p", "Lifetime HIV testing", "Past 12-month HIV testing"),
      levels = c("Past 12-month HIV testing", "Lifetime HIV testing")
    )
  ) |>
  rowwise() |>
  mutate(ci = list(wilson_ci(p, N_use, deff = 2.0))) |>
  unnest(ci) |>
  ungroup()

prep_est <- prep_raw |>
  rowwise() |>
  mutate(ci = list(wilson_ci(Uncond_p, N_total, deff = 2.0))) |>
  unnest(ci) |>
  ungroup()

# ==============================================================================
# Age group disparities (15-17 vs. 18-24, DEFF = 2.0)
# ==============================================================================

disp_testing <- testing_est |>
  select(Year, Outcome, Age, p, N_use) |>
  pivot_wider(names_from = Age, values_from = c(p, N_use)) |>
  rowwise() |>
  mutate(res = list(calc_disparity(
    `p_15-17 years`, `N_use_15-17 years`,
    `p_18-24 years`, `N_use_18-24 years`,
    deff = 2.0
  ))) |>
  unnest(res) |>
  ungroup()

disp_prep <- prep_raw |>
  select(Stage, Age, Uncond_p, N_total) |>
  pivot_wider(names_from = Age, values_from = c(Uncond_p, N_total)) |>
  rowwise() |>
  mutate(res = list(calc_disparity(
    `Uncond_p_15-17 years`, `N_total_15-17 years`,
    `Uncond_p_18-24 years`, `N_total_18-24 years`,
    deff = 2.0
  ))) |>
  unnest(res) |>
  ungroup()

# ==============================================================================
# Sensitivity analysis at design effects 1.5, 2.0, 3.0)
# ==============================================================================

deff_grid <- c(1.5, 2.0, 3.0)

sens_disp_testing <- map(deff_grid, function(d) {
  testing_est |>
    select(Year, Outcome, Age, p, N_use) |>
    pivot_wider(names_from = Age, values_from = c(p, N_use)) |>
    rowwise() |>
    mutate(DEFF = d, res = list(calc_disparity(
      `p_15-17 years`, `N_use_15-17 years`,
      `p_18-24 years`, `N_use_18-24 years`,
      deff = d
    ))) |>
    unnest(res) |>
    ungroup()
}) |>
  list_rbind()

sens_disp_prep <- map(deff_grid, function(d) {
  prep_raw |>
    select(Stage, Age, Uncond_p, N_total) |>
    pivot_wider(names_from = Age, values_from = c(Uncond_p, N_total)) |>
    rowwise() |>
    mutate(DEFF = d, res = list(calc_disparity(
      `Uncond_p_15-17 years`, `N_total_15-17 years`,
      `Uncond_p_18-24 years`, `N_total_18-24 years`,
      deff = d
    ))) |>
    unnest(res) |>
    ungroup()
}) |>
  list_rbind()

# Optional: prevalence CI sensitivity across DEFF = 1.5, 2.0, 3.0
sens_testing_ci <- map(deff_grid, function(d) {
  testing_est |>
    select(Year, Outcome, Age, p, N_use) |>
    rowwise() |>
    mutate(DEFF = d, ci = list(wilson_ci(p, N_use, deff = d))) |>
    unnest(ci) |>
    ungroup()
}) |>
  list_rbind()

sens_prep_ci <- map(deff_grid, function(d) {
  prep_raw |>
    select(Stage, Age, Uncond_p, N_total) |>
    rowwise() |>
    mutate(DEFF = d, ci = list(wilson_ci(Uncond_p, N_total, deff = d))) |>
    unnest(ci) |>
    ungroup()
}) |>
  list_rbind()

# ==============================================================================
# Outputs
# ==============================================================================

print(testing_est |> select(Outcome, Year, Sampling, Age, n_raw, N_use, p, x_eff, N_eff, ci_lo, ci_hi))
print(prep_est |> select(Stage, Age, n, N_cond, N_total, Cond_p, Uncond_p, x_eff, N_eff, ci_lo, ci_hi))
print(disp_testing)
print(disp_prep)
print(sens_disp_testing)
print(sens_disp_prep)