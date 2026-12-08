# =====================================================================
# PfK13 WHO-validated mutations, Kenya (2020-2024)
#   Objective 1: Bayesian prevalence estimates
#   Objective 2: Held-out predictive check
#
# Model: hierarchical binomial-logistic regression (brms / Stan)
#   Mutant_Count ~ Binomial(N_sequenced, p)
#   logit(p) = b0 + b_year * year_c
#              + u_mutation + u_county + e_obs
#   u_mutation, u_county, e_obs ~ Normal(0, sigma)
#   (e_obs = row-level effect that absorbs extra-binomial
#    overdispersion between studies)
# =====================================================================

# ---- 0. Packages ----------------------------------------------------
pkgs <- c("readxl", "dplyr", "tidyr", "ggplot2", "brms", "loo")
new  <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(new)) install.packages(new)
invisible(lapply(pkgs, library, character.only = TRUE))

options(mc.cores = parallel::detectCores())
set.seed(2026)

# ---- 1. Data --------------------------------------------------------
# Change the path to where the file sits on your machine
file <- "PfK13_Mutations_Aggregated.xlsx"
raw  <- read_excel(file, sheet = 1)

d <- raw %>%
  transmute(
    county   = factor(County),
    year     = Collection_Year,
    mutation = factor(WHO_Validated_K13_Mutation),
    n        = Independent_Denominator_Sequenced,
    y        = Mutant_Count,
    obs      = factor(row_number())
  ) %>%
  mutate(year_c = year - 2022)          # centre year (2022 = median)

stopifnot(all(d$y <= d$n))
str(d)

# Raw (crude) pooled prevalence by mutation, for comparison
crude <- d %>%
  group_by(mutation) %>%
  summarise(rows = n(), mutants = sum(y), sequenced = sum(n),
            crude_prev_pct = 100 * mutants / sequenced, .groups = "drop")
print(crude)

# ---- 2. Priors ------------------------------------------------------
# Intercept on the logit scale: Normal(-3, 1.5) puts ~95% of prior mass
# on a typical prevalence between ~0.3% and ~35%: weakly informative.
pri <- c(
  prior(normal(-3, 1.5), class = "Intercept"),
  prior(normal(0, 1),    class = "b"),        # year trend (log-odds / yr)
  prior(exponential(1),  class = "sd")        # all random-effect SDs
)

# Prior predictive check (optional but recommended)
fit_prior <- brm(
  y | trials(n) ~ year_c + (1 | mutation) + (1 | county) + (1 | obs),
  data = d, family = binomial(), prior = pri,
  sample_prior = "only", chains = 2, iter = 1000, refresh = 0, seed = 1
)
pp_check(fit_prior, ndraws = 100) + ggtitle("Prior predictive check")

# ---- 3. Fit the model -----------------------------------------------
fit <- brm(
  y | trials(n) ~ year_c + (1 | mutation) + (1 | county) + (1 | obs),
  data    = d,
  family  = binomial(),
  prior   = pri,
  chains  = 4, iter = 4000, warmup = 1000,
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  seed    = 2026, refresh = 0,
  save_pars = save_pars(all = TRUE)
)

# Convergence diagnostics: want Rhat < 1.01, Bulk/Tail ESS > 400,
# and no divergent transitions
summary(fit)
rhat_max <- max(rhat(fit), na.rm = TRUE); cat("Max Rhat:", rhat_max, "\n")
np <- nuts_params(fit)
cat("Divergent transitions:", sum(subset(np, Parameter == "divergent__")$Value), "\n")
plot(fit, variable = c("b_Intercept", "b_year_c",
                       "sd_mutation__Intercept", "sd_county__Intercept",
                       "sd_obs__Intercept"))

# =====================================================================
# OBJECTIVE 1: BAYESIAN PREVALENCE ESTIMATES
# =====================================================================
summ <- function(x, digits = 2) {
  c(mean   = mean(x),
    median = median(x),
    lo95   = unname(quantile(x, 0.025)),
    hi95   = unname(quantile(x, 0.975)))
}

# 1a. Overall prevalence in a typical county, for a typical
#     WHO-validated mutation, at 2022 (year_c = 0)
post <- as_draws_df(fit)
overall <- plogis(post$b_Intercept)
overall_tab <- round(100 * summ(overall), 2)
cat("\nOverall prevalence (%), typical county & mutation, 2022:\n")
print(overall_tab)

# Annual change in odds of a mutant
or_year <- exp(post$b_year_c)
cat("\nOdds ratio per year:\n"); print(round(summ(or_year), 3))
cat("P(OR > 1) =", round(mean(or_year > 1), 3), "\n")

# 1b. Prevalence by mutation (typical county, county effect set to 0),
#     for each collection year
nd_mut <- expand_grid(mutation = levels(d$mutation),
                      year = 2020:2024, n = 1) %>%
  mutate(year_c = year - 2022)

ep_mut <- posterior_epred(fit, newdata = nd_mut,
                          re_formula = ~ (1 | mutation))   # 0 county & obs effect
prev_mutation <- nd_mut %>%
  bind_cols(t(apply(ep_mut, 2, summ)) %>% as.data.frame()) %>%
  mutate(across(mean:hi95, ~ round(100 * .x, 2))) %>%
  select(-n, -year_c)
cat("\nPrevalence (%) by mutation and year (typical county):\n")
print(prev_mutation, n = Inf)

# 1c. Smoothed (partially pooled) prevalence for each observed
#     county x year x mutation row, next to the raw estimate
ep_row <- posterior_epred(fit, newdata = mutate(d, n = 1))  # p for each row
prev_row <- d %>%
  mutate(raw_prev_pct = round(100 * y / n, 2)) %>%
  bind_cols(t(apply(ep_row, 2, summ)) %>% as.data.frame()) %>%
  mutate(across(mean:hi95, ~ round(100 * .x, 2))) %>%
  select(county, year, mutation, y, n, raw_prev_pct,
         bayes_median = median, bayes_lo95 = lo95, bayes_hi95 = hi95)
cat("\nRow-level raw vs Bayesian (shrunken) prevalence (%):\n")
print(prev_row, n = Inf)

# 1d. County-level prevalence (any one validated mutation, typical
#     mutation, 2022), averaged over the obs-level effect = 0
nd_cty <- tibble(county = levels(d$county), year_c = 0, n = 1)
ep_cty <- posterior_epred(fit, newdata = nd_cty, re_formula = ~ (1 | county))
prev_county <- nd_cty %>%
  bind_cols(t(apply(ep_cty, 2, summ)) %>% as.data.frame()) %>%
  mutate(across(mean:hi95, ~ round(100 * .x, 2))) %>%
  select(-n, -year_c) %>% arrange(desc(median))
cat("\nCounty prevalence (%) for a typical mutation, 2022:\n")
print(prev_county, n = Inf)

# Plot: raw vs Bayesian estimates
ggplot(prev_row, aes(x = reorder(paste(county, year, mutation), bayes_median))) +
  geom_pointrange(aes(y = bayes_median, ymin = bayes_lo95, ymax = bayes_hi95),
                  colour = "steelblue") +
  geom_point(aes(y = raw_prev_pct), shape = 4, colour = "firebrick") +
  coord_flip() +
  labs(x = NULL, y = "Prevalence (%)",
       title = "PfK13 prevalence: Bayesian posterior (blue, 95% CrI) vs raw (red x)") +
  theme_minimal(base_size = 10)

# In-sample posterior predictive check (fit to the data used)
pp_check(fit, type = "bars", ndraws = 200)
pp_check(fit, type = "stat_2d", stat = c("mean", "sd"))

# =====================================================================
# OBJECTIVE 2: HELD-OUT PREDICTIVE CHECK
# =====================================================================
# Helper: score held-out predictions given y_rep draws (S x N_test)
score_holdout <- function(yrep, y, n, level = 0.90) {
  a  <- (1 - level) / 2
  lo <- apply(yrep, 2, quantile, a)
  hi <- apply(yrep, 2, quantile, 1 - a)
  # Randomised PIT for discrete outcomes (uniform if calibrated)
  pit <- sapply(seq_along(y), function(i)
    mean(yrep[, i] < y[i]) + runif(1) * mean(yrep[, i] == y[i]))
  list(
    table = tibble(y = y, n = n,
                   pred_median = apply(yrep, 2, median),
                   lo = lo, hi = hi,
                   covered = y >= lo & y <= hi,
                   pit = round(pit, 3)),
    coverage = mean(y >= lo & y <= hi),
    mae_prev_pct = 100 * mean(abs(apply(yrep, 2, mean) - y) / n),
    pit = pit
  )
}

# --- 2a. Leave-one-row-out cross-validation (exact refits) ----------
# Each of the 29 rows is held out in turn, the model is refitted on the
# other 28, and the held-out count is predicted. The held-out row gets a
# NEW obs-level effect drawn from its fitted distribution, so this is a
# genuine out-of-sample check. (Lighter sampler settings keep 29 refits
# fast; takes a few minutes.)
N      <- nrow(d)
S_cv   <- 4000                                  # 4 chains x 1000 draws
yrep_cv <- matrix(NA_integer_, S_cv, N)
elpd_i  <- numeric(N)

for (i in seq_len(N)) {
  cat("Fold", i, "of", N, "\n")
  fit_i <- update(fit, newdata = d[-i, ], chains = 4, iter = 2000,
                  warmup = 1000, refresh = 0, seed = 100 + i)
  yrep_cv[, i] <- posterior_predict(fit_i, newdata = d[i, ],
                                    allow_new_levels = TRUE,
                                    sample_new_levels = "gaussian")[, 1]
  ll <- log_lik(fit_i, newdata = d[i, ], allow_new_levels = TRUE,
                sample_new_levels = "gaussian")[, 1]
  elpd_i[i] <- log(mean(exp(ll)))               # held-out log score
}

cv <- score_holdout(yrep_cv, d$y, d$n)
cv_table <- bind_cols(select(d, county, year, mutation), cv$table) %>%
  mutate(elpd = round(elpd_i, 2))
cat("\nLOO-CV: held-out elpd =", round(sum(elpd_i), 2),
    "(SE", round(sqrt(N * var(elpd_i)), 2), ")\n")
cat("LOO-CV: 90% predictive-interval coverage =",
    round(cv$coverage, 3), "(target 0.90)\n")
cat("LOO-CV: mean absolute error in prevalence =",
    round(cv$mae_prev_pct, 2), "percentage points\n")
print(cv_table, n = Inf)

# PIT histogram: flat = well calibrated; U-shape = over-confident;
# hump = under-confident
ggplot(tibble(pit = cv$pit), aes(pit)) +
  geom_histogram(breaks = seq(0, 1, 0.1), fill = "grey70", colour = "white") +
  geom_hline(yintercept = N / 10, linetype = 2) +
  labs(title = "LOO-CV randomised PIT", x = "PIT", y = "Count") +
  theme_minimal()

# Fast approximate check with PSIS-LOO for comparison
# (Pareto k > 0.7 flags rows where the approximation is unreliable,
#  which is why exact refits were used above)
loo_fit <- loo(fit, moment_match = TRUE)
print(loo_fit)

# --- 2b. Temporal hold-out: train 2020-2023, predict 2024 -----------
train <- filter(d, year <  2024)
test  <- filter(d, year == 2024)
cat("\nTraining rows:", nrow(train), " Test rows (2024):", nrow(test), "\n")

fit_tr <- update(fit, newdata = train, refresh = 0, seed = 2026)

yrep_te <- posterior_predict(fit_tr, newdata = test,
                             allow_new_levels = TRUE,
                             sample_new_levels = "gaussian")
tv <- score_holdout(yrep_te, test$y, test$n)
tv_table <- bind_cols(select(test, county, mutation), tv$table)
cat("\nTemporal hold-out (2024): 90% PI coverage =",
    round(tv$coverage, 3), "\n")
cat("Temporal hold-out: MAE in prevalence =",
    round(tv$mae_prev_pct, 2), "percentage points\n")
print(tv_table, n = Inf)

# Held-out log predictive density for the 2024 rows
ll_te <- log_lik(fit_tr, newdata = test, allow_new_levels = TRUE,
                 sample_new_levels = "gaussian")
elpd_te <- sum(log(colMeans(exp(ll_te))))
cat("Temporal hold-out elpd =", round(elpd_te, 2), "\n")

# Plot observed vs predicted (90% PI) for the 2024 rows
ggplot(tv_table, aes(x = paste(county, mutation))) +
  geom_linerange(aes(ymin = 100 * lo / n, ymax = 100 * hi / n),
                 colour = "steelblue", linewidth = 1) +
  geom_point(aes(y = 100 * pred_median / n), colour = "steelblue") +
  geom_point(aes(y = 100 * y / n), colour = "firebrick", shape = 4, size = 3) +
  coord_flip() +
  labs(x = NULL, y = "Prevalence (%)",
       title = "2024 hold-out: predicted 90% interval (blue) vs observed (red x)") +
  theme_minimal()

# ---- 4. Save results ------------------------------------------------
write.csv(prev_mutation, "bayes_prevalence_by_mutation_year.csv", row.names = FALSE)
write.csv(prev_county,   "bayes_prevalence_by_county.csv",        row.names = FALSE)
write.csv(prev_row,      "bayes_prevalence_by_row.csv",           row.names = FALSE)
write.csv(cv_table,      "heldout_loo_cv.csv",                    row.names = FALSE)
write.csv(tv_table,      "heldout_2024.csv",                      row.names = FALSE)
