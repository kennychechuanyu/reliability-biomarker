# Model comparison for the misspecifications of Problem 4 (SI Appendix).
# Problem 4 fitted a wrong learning rule (Fig. 5) or left out a process (Fig. 6) on purpose, with
# the generating model known. Here the generating model is treated as unknown. For each
# misspecification the two candidate models are fitted to the same responses, and two checks ask
# which of them the responses support: an information criterion (BIC; AIC as a sensitivity check),
# and a check of each fitted model against the response pattern the misspecification should disturb.
# The learning-rate estimates of the candidates are then compared with the true learning rate
# (squared correlation) and across sessions (ICC). Unlike in Figs. 5 and 6, nothing is fixed at its
# generating value: every model estimates the learning rate, both response traits and the noise SD
# from one session.
#
# Candidate pairs (each misspecification on its own):
#   rule     Rescorla-Wagner against Pearce-Hall, the two rules of Fig. 5
#   carry    Rescorla-Wagner from zero associative strength against the same rule with the starting
#            strengths of the session estimated, the two models of Fig. 6
#   gen      Rescorla-Wagner against the same rule with a generalization rate estimated (Fig. 6)
# The family (stage family) crosses the three: either rule, with or without the starting strengths
# (C) and with or without the generalization rate (G), eight models in all.
#
# Stages, each cached in results/:
#   fig5     the 500 participants of Fig. 5: the stored estimates must be reproduced with the
#            response traits and the noise SD fixed (to within 1e-8, else stop); then both rules are
#            fitted with everything estimated
#   rule     both rules generate and both are fitted, two sessions per participant, in the 49
#            designs of Fig. 7 (response traits vary) and in the standard 20-trial protocol with the
#            learning rate-only population; the five summaries are computed under both rules
#   omitted  carry-over (retention 0 to 1) and generalization (rate 0 to 0.25) in the protocol and
#            population of Fig. 6
#   starts   the first replications of a subset of conditions refitted from random starting values
#   family   each of the eight models generates responses in the protocol of Fig. 6 and all eight
#            are fitted to every second session (the four without carry-over to every first
#            session): which model BIC selects, for a session and for a group; what happens to the
#            comparison of the two rules when a process is present that no candidate includes; and
#            the learning rate of the naive model, of the selected model and of the generating model
#   hybrid   responses from a rule between the two, in the protocol of Fig. 6: after every trial the
#            associability moves a share eta of the way to the absolute prediction error (0 is
#            Rescorla-Wagner, 1 Pearce-Hall). The two rules are compared as the only candidates and
#            together with a model that estimates eta and so contains both; groups whose members
#            follow different rules are formed from the two ends
#   figure   the summary table (model_comparison_summary.csv) and a diagnostic figure
#            (si_model_comparison.pdf and .png)
# Run from inside analysis/:
#   Rscript model_comparison.R [test|fig5|rule|omitted|starts|family|hybrid|figure|all]
# `all` skips stages whose cache exists. On 9 cores rule takes about 35 minutes, omitted about 25,
# family about 140 and hybrid about 20.

library(tidyverse)
library(future.apply)
library(patchwork)

res_dir <- file.path(dirname(getwd()), "results")
fig_dir <- file.path(dirname(getwd()), "figures")

# ==== settings ====
SIGMA <- 5
A_PARAM <- 0
K_PARAM <- 100
LOWER <- c(0.001, -5, 0.5)    # alpha, w0, w1: the bounds of Fig. 7a (design_recovery.R)
UPPER <- c(0.999, 4, 15)
STARTS <- list(c(0.3, -1, 4), c(0.5, 0, 5), c(0.7, -2, 3))   # and its starting values
# the additional parameters of the two extended models, with the bounds and starting values of
# Fig. 6 (carryover_generalization.R); `null` is the value at which the process is absent
EXTRA <- list(
  carry = list(lower = c(-0.5, -1.5), upper = c(1.5, 0.5), null = c(0, 0),
               starts = list(c(0, 0), c(0.5, -0.8), c(0.3, -0.5))),
  gen = list(lower = 0, upper = 0.49, null = 0, starts = list(0.10, 0.20, 0.05)))
N_PAR <- c(rw = 3, ph = 3, carry = 5, gen = 4, hybrid = 4)   # parameters of the expected response
Z_CRIT <- qnorm(0.975)

# rule: the design grid of Fig. 7 (design_recovery.R) and the standard protocol
TRIALS <- c(10, 20, 30, 40, 60, 70, 80)
RATES <- c(0.20, 0.30, 0.40, 0.55, 0.70, 0.85, 1.00)
N_PART_RULE <- 100
N_REP_RULE <- 50
GROUP_SIZES <- c(10, 20, 50)  # sessions whose BIC values are summed
SEED_RULE <- 20261118

# omitted: the protocol of Fig. 6 (20 trials, 8 of the 10 CS+ trials reinforced)
N_TRIALS <- 20
N_SHOCKS <- 8
N_PART <- 200
N_REP <- 200
RETENTION <- c(0, 0.2, 0.4, 0.6, 0.8, 1)        # the levels of Fig. 6c
GAMMA <- c(0, 0.05, 0.10, 0.15, 0.20, 0.25)     # 0.15 is the value of Fig. 6
SEED_OMITTED <- 20261119

N_REP_STARTS <- 5
N_RANDOM_STARTS <- 10
SEED_FIG5 <- 42               # the seed of misspecification.R

# family: the protocol of Fig. 6 again, with the processes at the strength at which Fig. 6 shows
# them (full retention between sessions; a generalization rate of 0.15)
FAMILY_RETENTION <- 1
FAMILY_GAMMA <- 0.15
N_PART_FAMILY <- 200
N_REP_FAMILY <- 100
SEED_FAMILY <- 20261120

# hybrid: the same protocol, with neither process. ETA is the share of the way the associability
# moves to the absolute prediction error after every trial.
ETA <- c(0, 0.25, 0.5, 0.75, 1)
HYBRID_MODELS <- c("rw", "ph", "hybrid")
N_PART_HYBRID <- 200
N_REP_HYBRID <- 100
SEED_HYBRID <- 20261122

f_fig5_cache <- file.path(res_dir, "cross_model_recovery_results.RData")
f_fig7_cache <- file.path(res_dir, "alpha_identifiability_summary.csv")
f_fig5 <- file.path(res_dir, "model_comparison_fig5.rds")
f_rule <- file.path(res_dir, "model_comparison_rule.rds")
f_omitted <- file.path(res_dir, "model_comparison_omitted.rds")
f_starts <- file.path(res_dir, "model_comparison_starts.rds")
f_family <- file.path(res_dir, "model_comparison_family.rds")
f_hybrid <- file.path(res_dir, "model_comparison_hybrid.rds")
f_summary <- file.path(res_dir, "model_comparison_summary.csv")

# ==== functions copied from noise_sensitivity.R ====

# ICC(2,1), as in noise_sensitivity.R
icc_2_1 <- function(x, y) {
  ok <- complete.cases(x, y)
  if (sum(ok) < 3) return(NA_real_)
  x <- x[ok]; y <- y[ok]
  if (sd(x) < 1e-10 && sd(y) < 1e-10) return(NA_real_)
  n <- length(x); k <- 2
  dat <- cbind(x, y)
  grand_mean <- mean(dat)
  SS_subj <- k * sum((rowMeans(dat) - grand_mean)^2)
  SS_sess <- n * sum((colMeans(dat) - grand_mean)^2)
  SS_err  <- sum((dat - grand_mean)^2) - SS_subj - SS_sess
  MS_subj <- SS_subj / (n - 1)
  MS_sess <- SS_sess / (k - 1)
  MS_err  <- SS_err / ((n - 1) * (k - 1))
  num <- MS_subj - MS_err
  den <- MS_subj + (k - 1) * MS_err + k * (MS_sess - MS_err) / n
  if (abs(den) < 1e-15) return(NA_real_)
  num / den
}

# the five summaries, as in noise_sensitivity.R, with the cue sequence as a vector
summaries <- function(responses, cs) {
  csp <- responses[cs == 1]
  csm <- responses[cs == 0]
  n <- length(csp)
  x <- seq_len(n) - (n + 1) / 2
  c(slope = sum(x * (csp - mean(csp))) / sum(x^2),
    first_to_last = csp[n] - csp[1],
    final_cs_plus = csp[n],
    differential = mean(csp) - mean(csm),
    mean_response = mean(responses))
}

# ==== models ====

# one session with a random order: half of the trials CS+, n_shocks of them reinforced
make_session <- function(n_trials, n_shocks) {
  cs <- sample(rep(c(1, 0), each = n_trials / 2))
  us <- rep(0, n_trials)
  us[sample(which(cs == 1), n_shocks)] <- 1
  list(cs = cs, us = us)
}

# The expected response on each trial, and the two associative strengths after the last trial. rule
# "rw": Rescorla-Wagner. rule "ph": Pearce-Hall as simulated for Fig. 5 (misspecification.R), with
# one associability for both cues, equal to the absolute prediction error of the previous trial and
# to 1 on the first trial. v_plus, v_minus: the strengths at the start of the session (carry-over).
# gamma: the share of each strength exchanged with the other after every trial (generalization).
# Both as simulate_session (carryover_generalization.R). eta (rule "ph" only): the share of the way
# the associability moves to the absolute prediction error after a trial. With 1 it equals that
# error (the rule of Fig. 5); with 0 it stays at 1, which is Rescorla-Wagner; in between lies the
# hybrid of stage hybrid.
session_curve <- function(cs, us, alpha, w0, w1, rule = "rw", v_plus = 0, v_minus = 0, gamma = 0,
                          eta = 1) {
  n <- length(cs)
  ph <- rule == "ph"
  kappa <- 1
  g <- numeric(n)
  for (t in seq_len(n)) {
    if (cs[t] == 1) {
      g[t] <- v_plus
      pe <- us[t] - v_plus
      v_plus <- v_plus + (if (ph) alpha * kappa else alpha) * pe
    } else {
      g[t] <- v_minus
      pe <- -1 - v_minus
      v_minus <- v_minus + (if (ph) alpha * kappa else alpha) * pe
    }
    kappa <- eta * abs(pe) + (1 - eta) * kappa
    if (gamma > 0) {
      mixed <- (1 - gamma) * v_plus + gamma * v_minus
      v_minus <- (1 - gamma) * v_minus + gamma * v_plus
      v_plus <- mixed
    }
  }
  list(theta = A_PARAM + (K_PARAM - A_PARAM) / (1 + exp(-(w0 + w1 * g))),
       v_plus = v_plus, v_minus = v_minus)
}

# the expected responses of a candidate model; par = alpha, w0, w1, then the model's own parameters
model_theta <- function(par, cs, us, model) {
  switch(model,
    rw = session_curve(cs, us, par[1], par[2], par[3])$theta,
    ph = session_curve(cs, us, par[1], par[2], par[3], rule = "ph")$theta,
    carry = session_curve(cs, us, par[1], par[2], par[3], v_plus = par[4], v_minus = par[5])$theta,
    gen = session_curve(cs, us, par[1], par[2], par[3], gamma = par[4])$theta)
}

random_start <- function(model) {
  ex <- EXTRA[[model]]
  c(runif(1, 0.05, 0.95), runif(1, -4, 3), runif(1, 1, 10),
    if (!is.null(ex)) runif(length(ex$lower), ex$lower, ex$upper))
}

# Least-squares fit of one candidate model to one session, which is the maximum-likelihood fit under
# Gaussian noise whatever its SD. Starting values: the three of Fig. 7a, the same for every
# participant (the first has the response traits of the learning rate-only population, -1 and 4;
# stage starts refits from random values). For an extended model the additional parameters start at
# the values of Fig. 6, and a fourth run starts from the estimates of the simpler model (`simpler`)
# with the process absent, so that the extended model cannot fit worse than the model it contains.
# random = TRUE draws N_RANDOM_STARTS starting values instead. at_bound: alpha, w0 or w1 on a bound
# (the additional parameter of an extended model lies on its bound whenever the process is absent).
fit_model <- function(y, cs, us, model, simpler = NULL, random = FALSE) {
  rss <- function(par) sum((y - model_theta(par, cs, us, model))^2)
  ex <- EXTRA[[model]]
  lower <- c(LOWER, ex$lower)
  upper <- c(UPPER, ex$upper)
  starts <- if (random) {
    replicate(N_RANDOM_STARTS, random_start(model), simplify = FALSE)
  } else if (is.null(ex)) {
    STARTS
  } else {
    Map(c, STARTS, ex$starts)
  }
  if (!is.null(simpler)) starts <- c(starts, list(c(simpler, ex$null)))
  sols <- lapply(starts, function(s) tryCatch(
    optim(s, rss, method = "L-BFGS-B", lower = lower, upper = upper), error = function(e) NULL))
  sols <- Filter(function(s) !is.null(s) && is.finite(s$value), sols)
  if (length(sols) == 0) {
    return(list(par = rep(NA_real_, length(lower)), rss = NA_real_, converged = NA, at_bound = NA,
                theta = rep(NA_real_, length(y))))
  }
  best <- sols[[which.min(vapply(sols, function(s) s$value, numeric(1)))]]
  list(par = best$par, rss = best$value, converged = best$convergence == 0,
       at_bound = any(best$par[1:3] - LOWER < 1e-6 | UPPER - best$par[1:3] < 1e-6),
       theta = model_theta(best$par, cs, us, model))
}

# information criteria with the noise SD at its maximum-likelihood value, so that the noise SD
# counts as one more parameter: -2 log L = n log(rss / n) + constant
bic <- function(rss, n, model) n * log(rss / n) + (N_PAR[[model]] + 1) * log(n)
aic <- function(rss, n, model) n * log(rss / n) + 2 * (N_PAR[[model]] + 1)

resid_sd <- function(rss, n, model) sqrt(rss / (n - N_PAR[[model]]))

# ---- the family of eight models (stage family) ---- Rescorla-Wagner (RW) or Pearce-Hall (PH), with
# or without the starting strengths of the session (C, carry-over) and with or without a
# generalization rate (G). A Pearce-Hall session starts with an associability of 1 whatever it
# starts from, as in Fig. 5.
FAMILY <- expand.grid(carry = c(FALSE, TRUE), gen = c(FALSE, TRUE), rule = c("rw", "ph"),
                      stringsAsFactors = FALSE)
FAMILY$name <- paste0(toupper(FAMILY$rule), ifelse(FAMILY$carry, "+C", ""),
                      ifelse(FAMILY$gen, "+G", ""))
FAMILY$n_par <- 3 + 2 * FAMILY$carry + FAMILY$gen
PATTERNS <- c("savings", "transfer", "surprise")

# model i is contained in model j: the same rule and no process that j lacks
contained_in <- function(i, j) {
  i != j && FAMILY$rule[i] == FAMILY$rule[j] &&
    FAMILY$carry[i] <= FAMILY$carry[j] && FAMILY$gen[i] <= FAMILY$gen[j]
}

# Least-squares fit of family model j to one session; par = alpha, w0, w1, then the two starting
# strengths (C) and the generalization rate (G) where the model has them. Starting values: the three
# of Fig. 7a with those of Fig. 6 for the additional parameters, and the estimates of the fitted
# models that j contains (`inside`, a list of parameter vectors by model number) with the added
# process absent, so that a model cannot fit worse than a model it contains. For the four models of
# the pairs above this is the fit of fit_model.
fit_family <- function(y, cs, us, j, inside = list()) {
  rule <- FAMILY$rule[j]
  carry <- FAMILY$carry[j]
  gen <- FAMILY$gen[j]
  theta <- function(par) {
    v <- if (carry) par[4:5] else c(0, 0)
    session_curve(cs, us, par[1], par[2], par[3], rule = rule, v_plus = v[1], v_minus = v[2],
                  gamma = if (gen) par[length(par)] else 0)$theta
  }
  rss <- function(par) sum((y - theta(par))^2)
  lower <- c(LOWER, if (carry) EXTRA$carry$lower, if (gen) EXTRA$gen$lower)
  upper <- c(UPPER, if (carry) EXTRA$carry$upper, if (gen) EXTRA$gen$upper)
  starts <- lapply(seq_along(STARTS), function(s)
    c(STARTS[[s]], if (carry) EXTRA$carry$starts[[s]], if (gen) EXTRA$gen$starts[[s]]))
  for (i in seq_along(inside)) {
    p <- inside[[i]]
    if (is.null(p) || anyNA(p)) next
    starts[[length(starts) + 1]] <- c(
      p[1:3],
      if (carry) (if (FAMILY$carry[i]) p[4:5] else EXTRA$carry$null),
      if (gen) (if (FAMILY$gen[i]) p[length(p)] else EXTRA$gen$null))
  }
  sols <- lapply(starts, function(s) tryCatch(
    optim(s, rss, method = "L-BFGS-B", lower = lower, upper = upper), error = function(e) NULL))
  sols <- Filter(function(s) !is.null(s) && is.finite(s$value), sols)
  if (length(sols) == 0) return(list(par = rep(NA_real_, length(lower)), rss = NA_real_,
                                     theta = rep(NA_real_, length(y))))
  best <- sols[[which.min(vapply(sols, function(s) s$value, numeric(1)))]]
  list(par = best$par, rss = best$value, theta = theta(best$par))
}

# The candidates `cands` (model numbers) fitted to one session, the smaller models first. One row
# per model of the family, NA for a model that is not a candidate: the BIC (as bic above), the
# learning-rate estimate, and the three pattern checks (as check_z).
fit_candidates <- function(y, cs, us, cands) {
  n <- length(y)
  w <- list(savings = savings_contrast(cs, us), transfer = transfer_contrast(cs, us),
            surprise = surprise_contrast(cs, us))
  out <- matrix(NA_real_, nrow(FAMILY), 2 + length(PATTERNS),
                dimnames = list(FAMILY$name, c("bic", "alpha", PATTERNS)))
  pars <- vector("list", nrow(FAMILY))
  for (j in cands[order(FAMILY$n_par[cands])]) {
    inside <- lapply(seq_len(nrow(FAMILY)), function(i) if (contained_in(i, j)) pars[[i]])
    f <- fit_family(y, cs, us, j, inside)
    if (is.na(f$rss)) next
    pars[[j]] <- f$par
    k <- FAMILY$n_par[j]
    sd_hat <- sqrt(f$rss / (n - k))
    out[j, "bic"] <- n * log(f$rss / n) + (k + 1) * log(n)
    out[j, "alpha"] <- f$par[1]
    for (p in PATTERNS) {
      if (!is.null(w[[p]])) out[j, p] <-
        sum(w[[p]] * (y - f$theta)) / (sd_hat * sqrt(sum(w[[p]]^2)))
    }
  }
  out
}

# ---- the hybrid rule (stage hybrid) ----
# Least-squares fit of the hybrid to one session; par = alpha, w0, w1, eta. The hybrid contains both
# rules, so it also starts from their estimates (`rw`, `ph`) with eta at 0 and at 1 and cannot fit
# worse than either.
fit_hybrid <- function(y, cs, us, rw, ph) {
  theta <- function(par) session_curve(cs, us, par[1], par[2], par[3], rule = "ph",
                                       eta = par[4])$theta
  rss <- function(par) sum((y - theta(par))^2)
  starts <- Map(c, STARTS, c(0.5, 0.2, 0.8))
  if (!anyNA(rw)) starts <- c(starts, list(c(rw, 0)))
  if (!anyNA(ph)) starts <- c(starts, list(c(ph, 1)))
  sols <- lapply(starts, function(s) tryCatch(
    optim(s, rss, method = "L-BFGS-B", lower = c(LOWER, 0), upper = c(UPPER, 1)),
    error = function(e) NULL))
  sols <- Filter(function(s) !is.null(s) && is.finite(s$value), sols)
  if (length(sols) == 0) return(list(par = rep(NA_real_, 4), rss = NA_real_,
                                     theta = rep(NA_real_, length(y))))
  best <- sols[[which.min(vapply(sols, function(s) s$value, numeric(1)))]]
  list(par = best$par, rss = best$value, theta = theta(best$par))
}

# Both rules and the hybrid fitted to one session. One row per model: the BIC, the learning-rate
# estimate, the check of the pattern for the learning rule (check_z) and, for the hybrid, eta.
fit_rules <- function(y, cs, us) {
  w <- surprise_contrast(cs, us)
  fits <- list(rw = fit_model(y, cs, us, "rw"), ph = fit_model(y, cs, us, "ph"))
  fits$hybrid <- fit_hybrid(y, cs, us, fits$rw$par, fits$ph$par)
  out <- matrix(NA_real_, 3, 4,
                dimnames = list(HYBRID_MODELS, c("bic", "alpha", "surprise", "eta")))
  for (m in HYBRID_MODELS) {
    f <- fits[[m]]
    if (is.na(f$rss)) next
    out[m, ] <- c(bic(f$rss, length(y), m), f$par[1], check_z(y, f, w, m),
                  if (m == "hybrid") f$par[4] else NA_real_)
  }
  out
}

# ==== pattern checks ====
# Each misspecification should disturb one pattern in the responses. A pattern is a contrast of the
# responses whose weights depend only on the order of the trials:
#   savings    (carry-over) the first CS+ response minus the first CS- response of the session
#   transfer   (generalization) the mean response on CS- trials that follow a CS+ trial minus the
#              mean response on CS+ trials that follow a CS- trial
#   surprise   (learning rule) the change from a CS+ trial to the next CS+ presentation, signed so
#              that a reinforced trial should raise the response and a non-reinforced one lower it,
#              averaged over CS+ trials that follow a CS+ trial, minus the same average over CS+
#              trials that follow a CS- trial. Under Pearce-Hall a trial changes more after a
#              surprising trial, and the CS+ outcomes are the uncertain ones; under Rescorla-Wagner
#              the preceding trial does not matter.
# NULL when a session has no trial of one of the two kinds.
savings_contrast <- function(cs, us) {
  w <- numeric(length(cs))
  w[which(cs == 1)[1]] <- 1
  w[which(cs == 0)[1]] <- -1
  w
}

transfer_contrast <- function(cs, us) {
  n <- length(cs)
  minus_after_plus <- which(cs[-1] == 0 & cs[-n] == 1) + 1
  plus_after_minus <- which(cs[-1] == 1 & cs[-n] == 0) + 1
  if (length(minus_after_plus) == 0 || length(plus_after_minus) == 0) return(NULL)
  w <- numeric(n)
  w[minus_after_plus] <- 1 / length(minus_after_plus)
  w[plus_after_minus] <- -1 / length(plus_after_minus)
  w
}

surprise_contrast <- function(cs, us) {
  plus <- which(cs == 1)
  from <- plus[-length(plus)]          # CS+ trials with a later CS+ presentation ...
  to <- plus[-1]
  keep <- from > 1                     # ... and a preceding trial
  from <- from[keep]
  to <- to[keep]
  after_plus <- cs[from - 1] == 1
  if (length(from) == 0 || all(after_plus) || !any(after_plus)) return(NULL)
  direction <- ifelse(us[from] == 1, 1, -1)
  share <- ifelse(after_plus, 1 / sum(after_plus), -1 / sum(!after_plus)) * direction
  w <- numeric(length(cs))
  for (j in seq_along(from)) {
    w[to[j]] <- w[to[j]] + share[j]
    w[from[j]] <- w[from[j]] - share[j]
  }
  w
}

# the observed contrast minus the one the fitted model expects, in units of the SD the model implies
# for it (its residual SD times the norm of the weights); NA without a contrast or a fit
check_z <- function(y, fit, w, model) {
  if (is.null(w) || is.na(fit$rss)) return(NA_real_)
  sum(w * (y - fit$theta)) / (resid_sd(fit$rss, length(y), model) * sqrt(sum(w^2)))
}

# ==== shared helpers ====

# share of groups of `size` sessions for which f(values of the group) is TRUE; groups are
# consecutive participants of one replication
group_share <- function(x, size, f) {
  groups <- split(x, ceiling(seq_along(x) / size))
  groups <- groups[lengths(groups) == size]
  mean(vapply(groups, f, logical(1)))
}

# the check of a group: the sum of its z values over the root of their number
group_fails <- function(z) {
  z <- z[!is.na(z)]
  length(z) > 0 && abs(sum(z)) / sqrt(length(z)) > Z_CRIT
}

rows <- function(measure, ...) {
  v <- c(...)
  tibble(measure = measure, metric = names(v), value = unname(v))
}

# squared correlation with the true learning rate, averaged over the sessions (columns of est)
r2_sessions <- function(alpha, est) {
  mean(apply(est, 2, function(x) suppressWarnings(cor(alpha, x, use = "complete.obs"))^2))
}

# the correlation itself, averaged in the same way, for its sign
r_sessions <- function(alpha, est) {
  mean(apply(est, 2, function(x) suppressWarnings(cor(alpha, x, use = "complete.obs"))))
}

# the squared rank correlation, averaged in the same way: whether an estimate orders participants as
# the true learning rate does, whatever the scale on which a rule defines its learning rate
rho2_sessions <- function(alpha, est) {
  mean(apply(est, 2, function(x)
    suppressWarnings(cor(alpha, x, method = "spearman", use = "complete.obs"))^2))
}

summarise_reps <- function(d, keys) {
  d %>%
    group_by(across(all_of(c(keys, "measure", "metric")))) %>%
    summarise(mean = mean(value, na.rm = TRUE),
              mc_se = sd(value, na.rm = TRUE) / sqrt(sum(!is.na(value))),
              lo = quantile(value, 0.025, na.rm = TRUE),
              hi = quantile(value, 0.975, na.rm = TRUE),
              n = sum(!is.na(value)), .groups = "drop")
}

run_parallel <- function(reps, fun, seed, ...) {
  workers <- max(1, parallel::detectCores() - 1)
  old_plan <- future::plan(future::multisession, workers = workers)
  on.exit(future::plan(old_plan), add = TRUE)
  set.seed(seed)
  bind_rows(future_lapply(seq_len(reps), fun, ..., future.seed = TRUE,
                          future.packages = c("tibble", "dplyr")))
}

# ==== stage fig5: the participants of Fig. 5 ====

# the learning rate alone, with the response traits and the noise SD fixed at their generating
# values (the estimator of Fig. 5 in misspecification.R)
fit_alpha_only <- function(y, cs, us, w0, w1, rule) {
  optimize(function(a) sum((y - session_curve(cs, us, a, w0, w1, rule = rule)$theta)^2),
           interval = c(0.001, 0.999), tol = 1e-6)$minimum
}

# the draws of run_cross_model_recovery (misspecification.R) in the same order, so that the same
# participants, trial orders and responses result
fig5_data <- function() {
  set.seed(SEED_FIG5)
  n <- 500
  alpha <- runif(n, 0.1, 0.9)
  w0 <- pmin(pmax(rnorm(n, -1, 1.5), -5), 4)
  w1 <- runif(n, 2, 8)
  sessions <- lapply(seq_len(n), function(i) {
    cs <- sample(rep(c(1, 0), c(20, 20)))
    us <- numeric(40)
    us[sample(which(cs == 1), 10)] <- 1
    y_ph <- session_curve(cs, us, alpha[i], w0[i], w1[i], rule = "ph")$theta + SIGMA * rnorm(40)
    y_rw <- session_curve(cs, us, alpha[i], w0[i], w1[i])$theta + SIGMA * rnorm(40)
    list(cs = cs, us = us, y = list(ph = y_ph, rw = y_rw))
  })
  list(alpha = alpha, w0 = w0, w1 = w1, sessions = sessions)
}

stage_fig5 <- function() {
  load(f_fig5_cache)                      # results: the estimates behind Fig. 5
  d <- fig5_data()
  n <- length(d$alpha)
  cells <- expand.grid(data = c("ph", "rw"), fit = c("ph", "rw"), stringsAsFactors = FALSE)
  fixed <- sapply(seq_len(nrow(cells)), function(k) vapply(seq_len(n), function(i) {
    s <- d$sessions[[i]]
    fit_alpha_only(s$y[[cells$data[k]]], s$cs, s$us, d$w0[i], d$w1[i], cells$fit[k])
  }, numeric(1)))
  colnames(fixed) <- paste0(cells$data, "_data_", cells$fit, "_fit")
  largest <- max(abs(fixed - as.matrix(results[, colnames(fixed)])))
  message(sprintf("Fig. 5 estimates reproduced; largest difference %.1e", largest))
  if (!isTRUE(all.equal(d$alpha, results$alpha_true)) || largest > 1e-8) {
    stop("the stored Fig. 5 estimates are not reproduced: report before using this stage")
  }

  workers <- max(1, parallel::detectCores() - 1)
  old_plan <- future::plan(future::multisession, workers = workers)
  on.exit(future::plan(old_plan), add = TRUE)
  free <- bind_rows(future_lapply(seq_len(n), function(i) {
    s <- d$sessions[[i]]
    bind_rows(lapply(c("ph", "rw"), function(g) {
      f <- lapply(c(rw = "rw", ph = "ph"), function(m) fit_model(s$y[[g]], s$cs, s$us, m))
      w <- surprise_contrast(s$cs, s$us)
      tibble(participant = i, data = g, fit = names(f),
             alpha_hat = vapply(f, function(x) x$par[1], numeric(1)),
             rss = vapply(f, function(x) x$rss, numeric(1)),
             z = vapply(names(f), function(m) check_z(s$y[[g]], f[[m]], w, m), numeric(1)),
             at_bound = vapply(f, function(x) x$at_bound, logical(1)),
             converged = vapply(f, function(x) x$converged, logical(1)))
    }))
  }, future.packages = c("tibble", "dplyr")))
  free$alpha <- d$alpha[free$participant]
  free$own <- free$data == free$fit

  metrics <- bind_rows(lapply(c("ph", "rw"), function(g) {
    own <- free %>% filter(data == g, own)
    oth <- free %>% filter(data == g, !own)
    dbic <- bic(oth$rss, 40, "rw") - bic(own$rss, 40, "rw")   # the rules have the same parameters
    bind_rows(
      rows("comparison", prefer = mean(dbic > 0), prefer_by6 = mean(dbic > 6),
           against_by6 = mean(dbic < -6), dbic_median = median(dbic),
           prefer_10 = group_share(dbic, 10, function(x) sum(x) > 0)),
      rows("generating", r2 = cor(own$alpha, own$alpha_hat)^2, r = cor(own$alpha, own$alpha_hat),
           r2_fixed = cor(d$alpha, fixed[, paste0(g, "_data_", g, "_fit")])^2,
           resid_sd = mean(resid_sd(own$rss, 40, "rw")),
           check_fail = mean(abs(own$z) > Z_CRIT, na.rm = TRUE),
           at_bound = mean(own$at_bound), not_converged = mean(!own$converged)),
      rows("other", r2 = cor(oth$alpha, oth$alpha_hat)^2, r = cor(oth$alpha, oth$alpha_hat),
           r2_fixed = cor(d$alpha,
                          fixed[, paste0(g, "_data_", setdiff(c("ph", "rw"), g), "_fit")])^2,
           resid_sd = mean(resid_sd(oth$rss, 40, "rw")),
           check_fail = mean(abs(oth$z) > Z_CRIT, na.rm = TRUE),
           at_bound = mean(oth$at_bound), not_converged = mean(!oth$converged)),
      rows("agreement", spearman = cor(own$alpha_hat, oth$alpha_hat, method = "spearman"))) %>%
      mutate(rule = g, .before = 1)
  }))
  saveRDS(list(largest_difference = largest, fixed = fixed, free = free, metrics = metrics), f_fig5)
  print(as.data.frame(metrics %>% mutate(value = round(value, 3))), row.names = FALSE)
  invisible(metrics)
}

# ==== stage rule: Rescorla-Wagner against Pearce-Hall across designs ====

rule_conditions <- function() {
  grid <- expand.grid(trials = TRIALS, rate = RATES, stringsAsFactors = FALSE)
  grid$population <- "secondary"
  # the standard protocol of Figs. 3 and 6 in the learning rate-only population (the 85% cell of the
  # grid is the same protocol with varying response traits: 8.5 reinforced trials round to 8)
  bind_rows(grid, tibble(trials = N_TRIALS, rate = 0.85, population = "primary")) %>%
    # as in design_recovery.R
    mutate(n_shocks = round(round(trials / 2) * rate), condition = row_number())
}

# One replication of one design. All random numbers are drawn before the first fit: learning rates,
# response traits (as in Fig. 7; fixed at -1 and 4 in the primary population), two trial orders and
# two noise vectors per participant. Both rules generate responses from these same draws.
rule_replication <- function(r, n_trials, n_shocks, population, random = FALSE) {
  n <- N_PART_RULE
  alpha <- runif(n, 0.05, 0.95)
  w0 <- pmin(pmax(rnorm(n, -1, 1.5), -5), 4)
  w1 <- runif(n, 2, 8)
  if (population == "primary") {
    w0 <- rep(-1, n)
    w1 <- rep(4, n)
  }
  designs <- lapply(seq_len(n), function(i) list(A = make_session(n_trials, n_shocks),
                                                 B = make_session(n_trials, n_shocks)))
  z <- lapply(seq_len(n), function(i) list(A = rnorm(n_trials), B = rnorm(n_trials)))

  blank <- matrix(NA_real_, n, 2, dimnames = list(NULL, c("A", "B")))
  out <- list()
  for (g in c("rw", "ph")) {
    est <- rss <- zc <- bound <- conv <- list(rw = blank, ph = blank)
    summ <- array(NA_real_, c(n, 2, 5),
                  list(NULL, c("A", "B"), names(summaries(1:4, c(1, 0, 1, 0)))))
    for (i in seq_len(n)) for (s in c("A", "B")) {
      d <- designs[[i]][[s]]
      y <- session_curve(d$cs, d$us, alpha[i], w0[i], w1[i], rule = g)$theta + SIGMA * z[[i]][[s]]
      w <- surprise_contrast(d$cs, d$us)
      for (m in c("rw", "ph")) {
        f <- fit_model(y, d$cs, d$us, m, random = random)
        est[[m]][i, s] <- f$par[1]
        rss[[m]][i, s] <- f$rss
        zc[[m]][i, s] <- check_z(y, f, w, m)
        bound[[m]][i, s] <- f$at_bound
        conv[[m]][i, s] <- f$converged
      }
      summ[i, s, ] <- summaries(y, d$cs)
    }
    o <- setdiff(c("rw", "ph"), g)
    dbic <- bic(rss[[o]], n_trials, o) - bic(rss[[g]], n_trials, g)   # above 0: the generating rule
    fit_rows <- function(m, label) rows(label,
      r2 = r2_sessions(alpha, est[[m]]), r = r_sessions(alpha, est[[m]]),
      icc = icc_2_1(est[[m]][, "A"], est[[m]][, "B"]),
      resid_sd = mean(resid_sd(rss[[m]], n_trials, m), na.rm = TRUE),
      check_fail = mean(abs(zc[[m]]) > Z_CRIT, na.rm = TRUE),
      check_fail_50 = group_share(zc[[m]][, "A"], 50, group_fails),
      check_missing = mean(is.na(zc[[m]])),
      at_bound = mean(bound[[m]], na.rm = TRUE), not_converged = mean(conv[[m]] == 0, na.rm = TRUE),
      failed = mean(is.na(est[[m]])))
    group <- vapply(GROUP_SIZES, function(k) group_share(dbic[, "A"], k, function(x) sum(x) > 0),
                    numeric(1))
    out[[g]] <- bind_rows(
      rows("comparison", prefer = mean(dbic > 0, na.rm = TRUE),
           prefer_by6 = mean(dbic > 6, na.rm = TRUE),
           against_by6 = mean(dbic < -6, na.rm = TRUE), dbic_median = median(dbic, na.rm = TRUE),
           setNames(group, paste0("prefer_", GROUP_SIZES))),
      fit_rows(g, "generating"),
      fit_rows(o, "other"),
      rows("agreement", spearman = mean(vapply(c("A", "B"), function(s)
        cor(est[[g]][, s], est[[o]][, s], method = "spearman", use = "complete.obs"), numeric(1)))),
      bind_rows(lapply(dimnames(summ)[[3]], function(k) rows(k,
        r2 = r2_sessions(alpha, summ[, , k]), r = r_sessions(alpha, summ[, , k]),
        icc = icc_2_1(summ[, "A", k], summ[, "B", k]))))) %>%
      mutate(rep = r, rule = g, .before = 1)
  }
  bind_rows(out)
}

run_rule <- function(conditions, reps, random = FALSE) {
  bind_rows(lapply(seq_len(nrow(conditions)), function(k) {
    cnd <- conditions[k, ]
    t0 <- Sys.time()
    d <- run_parallel(reps, rule_replication, SEED_RULE + cnd$condition, n_trials = cnd$trials,
                      n_shocks = cnd$n_shocks, population = cnd$population, random = random)
    message(sprintf("design %d of %d (%d trials, %d of %d CS+ reinforced, %s): %.0f s",
                    k, nrow(conditions), cnd$trials, cnd$n_shocks, cnd$trials / 2, cnd$population,
                    as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    mutate(d, condition = cnd$condition, trials = cnd$trials, rate = cnd$rate,
           population = cnd$population, .before = 1)
  }))
}

# the Rescorla-Wagner fits to Rescorla-Wagner responses repeat Fig. 7a with other random numbers
compare_fig7 <- function(d) {
  new <- d %>%
    filter(population == "secondary", rule == "rw", measure == "generating", metric == "r2") %>%
    group_by(trials, rate) %>%
    summarise(new = mean(value), new_se = sd(value) / sqrt(n()), .groups = "drop")
  old <- read_csv(f_fig7_cache, show_col_types = FALSE) %>% select(trials, rate, fig7a = R2)
  inner_join(old, new, by = c("trials", "rate")) %>% mutate(difference = new - fig7a)
}

stage_rule <- function() {
  conditions <- rule_conditions()
  d <- run_rule(conditions, N_REP_RULE)
  cmp <- compare_fig7(d)
  saveRDS(list(rows = d, conditions = conditions, fig7 = cmp), f_rule)
  message(sprintf(
    "Rescorla-Wagner recovery against Fig. 7a over %d designs: mean difference %.3f, largest %.3f",
    nrow(cmp), mean(cmp$difference), max(abs(cmp$difference))))
  invisible(cmp)
}

# ==== stage omitted: carry-over and generalization ====

# One replication: N_PART participants of the learning rate-only population, two sessions each. All
# conditions use the same learning rates, trial orders and noise. Carry-over starts the second
# session from a share (retention) of the strengths at the end of the first; the first session
# always starts from zero and is fitted with the simple model. Generalization acts in both sessions,
# and both are fitted with both models.
omitted_replication <- function(r, retention = RETENTION, gamma = GAMMA, random = FALSE) {
  n <- N_PART
  alpha <- runif(n, 0.05, 0.95)
  w0 <- -1
  w1 <- 4
  designs <- lapply(seq_len(n), function(i) list(A = make_session(N_TRIALS, N_SHOCKS),
                                                 B = make_session(N_TRIALS, N_SHOCKS)))
  z <- lapply(seq_len(n), function(i) list(A = rnorm(N_TRIALS), B = rnorm(N_TRIALS)))

  # the two fits of one session and their comparison; `contrast` gives the pattern of the process
  fit_pair <- function(y, d, ext, contrast) {
    simple <- fit_model(y, d$cs, d$us, "rw", random = random)
    extended <- fit_model(y, d$cs, d$us, ext, simpler = simple$par, random = random)
    w <- contrast(d$cs, d$us)
    c(alpha_simple = simple$par[1], alpha_ext = extended$par[1],
      # above 0: extended
      dbic = bic(simple$rss, N_TRIALS, "rw") - bic(extended$rss, N_TRIALS, ext),
      daic = aic(simple$rss, N_TRIALS, "rw") - aic(extended$rss, N_TRIALS, ext),
      sd_simple = resid_sd(simple$rss, N_TRIALS, "rw"),
      sd_ext = resid_sd(extended$rss, N_TRIALS, ext),
      z_simple = check_z(y, simple, w, "rw"), z_ext = check_z(y, extended, w, ext),
      bound_simple = simple$at_bound, bound_ext = extended$at_bound,
      conv_simple = simple$converged, conv_ext = extended$converged)
  }
  # metrics of one condition; a and b: participant x value matrices of the first and second session
  # (a = NULL: the first session is fitted with the simple model only)
  condition_rows <- function(a, b, first_simple) {
    both <- if (is.null(a)) b else rbind(a, b)
    pick <- function(m, by) ifelse(m[, by] > 0, m[, "alpha_ext"], m[, "alpha_simple"])
    first <- function(col, by = NULL)
      if (is.null(a)) first_simple else if (is.null(by)) a[, col] else pick(a, by)
    est <- list(simple = cbind(first("alpha_simple"), b[, "alpha_simple"]),
                extended = cbind(first("alpha_ext"), b[, "alpha_ext"]),
                selected = cbind(first(NULL, "dbic"), pick(b, "dbic")),
                selected_aic = cbind(first(NULL, "daic"), pick(b, "daic")))
    # sessions the process acts on
    scored <- function(x) if (is.null(a)) x[, 2, drop = FALSE] else x
    bind_rows(
      rows("comparison", prefer_bic = mean(both[, "dbic"] > 0, na.rm = TRUE),
           prefer_aic = mean(both[, "daic"] > 0, na.rm = TRUE)),
      bind_rows(lapply(names(est), function(k) rows(k, r2 = r2_sessions(alpha, scored(est[[k]])),
                                                    icc = icc_2_1(est[[k]][, 1], est[[k]][, 2])))),
      bind_rows(lapply(c(simple = "simple", extended = "ext"), function(k) rows("fit",
        resid_sd = mean(both[, paste0("sd_", k)], na.rm = TRUE),
        check_fail = mean(abs(both[, paste0("z_", k)]) > Z_CRIT, na.rm = TRUE),
        check_fail_50 = group_share(b[, paste0("z_", k)], 50, group_fails),
        at_bound = mean(both[, paste0("bound_", k)], na.rm = TRUE),
        not_converged = mean(both[, paste0("conv_", k)] == 0, na.rm = TRUE),
        failed = mean(is.na(both[, paste0("alpha_", k)])))), .id = "model") %>%
        mutate(measure = model, model = NULL))
  }

  first_simple <- vapply(seq_len(n), function(i) {
    d <- designs[[i]]$A
    y <- session_curve(d$cs, d$us, alpha[i], w0, w1)$theta + SIGMA * z[[i]]$A
    fit_model(y, d$cs, d$us, "rw", random = random)$par[1]
  }, numeric(1))
  end_of_first <- lapply(seq_len(n), function(i)
    session_curve(designs[[i]]$A$cs, designs[[i]]$A$us, alpha[i], w0, w1))

  out <- list()
  for (ret in retention) {
    b <- t(vapply(seq_len(n), function(i) {
      d <- designs[[i]]$B
      y <- session_curve(d$cs, d$us, alpha[i], w0, w1, v_plus = ret * end_of_first[[i]]$v_plus,
                         v_minus = ret * end_of_first[[i]]$v_minus)$theta + SIGMA * z[[i]]$B
      fit_pair(y, d, "carry", savings_contrast)
    }, numeric(12)))
    out[[length(out) + 1]] <- condition_rows(NULL, b, first_simple) %>%
      mutate(rep = r, process = "carry", level = ret, .before = 1)
  }
  for (gam in gamma) {
    ab <- lapply(c(A = "A", B = "B"), function(s) t(vapply(seq_len(n), function(i) {
      d <- designs[[i]][[s]]
      y <- session_curve(d$cs, d$us, alpha[i], w0, w1, gamma = gam)$theta + SIGMA * z[[i]][[s]]
      fit_pair(y, d, "gen", transfer_contrast)
    }, numeric(12))))
    out[[length(out) + 1]] <- condition_rows(ab$A, ab$B, NULL) %>%
      mutate(rep = r, process = "gen", level = gam, .before = 1)
  }
  bind_rows(out)
}

stage_omitted <- function() {
  d <- run_parallel(N_REP, omitted_replication, SEED_OMITTED)
  saveRDS(list(rows = d), f_omitted)
  message("carry-over and generalization saved: ", f_omitted)
}

# ==== stage family: the eight models crossed ====

# the model with the lowest BIC in each row of a participant x model matrix (NA: not a candidate)
lowest <- function(b) max.col(-replace(b, is.na(b), Inf), ties.method = "first")

# Metrics of one generating model g in one replication. first, second: participant x model x value
# arrays of the first and second sessions (fit_candidates). A first session has no carry-over, so
# its candidates are the four models without C and its generating model is g without C.
family_metrics <- function(g, alpha, first, second) {
  n <- length(alpha)
  who <- seq_len(n)
  g_first <- which(FAMILY$rule == FAMILY$rule[g] & FAMILY$gen == FAMILY$gen[g] & !FAMILY$carry)
  bic1 <- first[, , "bic"]
  bic2 <- second[, , "bic"]
  win1 <- lowest(bic1)
  win2 <- lowest(bic2)
  in_20 <- seq_len(20 * (n %/% 20))            # groups of 20 consecutive participants
  group_win <- lowest(rowsum(bic2[in_20, , drop = FALSE], ceiling(in_20 / 20)))
  share <- function(win) setNames(tabulate(win, nrow(FAMILY)) / length(win), FAMILY$name)
  identified <- function(win) c(exact = mean(win == g),
                                rule = mean(FAMILY$rule[win] == FAMILY$rule[g]),
                                carry = mean(FAMILY$carry[win] == FAMILY$carry[g]),
                                gen = mean(FAMILY$gen[win] == FAMILY$gen[g]))

  # the pattern checks of the model `model` (one number, or one per participant) in second sessions:
  # the share of sessions flagged, and the share of groups of 50 flagged (as group_fails)
  checks <- function(model) {
    z <- sapply(PATTERNS, function(p) second[cbind(who, model, match(p, dimnames(second)[[3]]))])
    c(setNames(colMeans(abs(z) > Z_CRIT, na.rm = TRUE), PATTERNS),
      setNames(apply(z, 2, function(x) group_share(x, 50, group_fails)), paste0(PATTERNS, "_50")))
  }

  # the two rules without processes as the only candidates: above 0, the generating rule is
  # preferred
  simple <- which(!FAMILY$carry & !FAMILY$gen)
  own <- simple[FAMILY$rule[simple] == FAMILY$rule[g]]
  other <- setdiff(simple, own)
  d_rule <- bic2[, other] - bic2[, own]
  rule_win <- ifelse(d_rule > 0, own, other)

  # the learning rate of both sessions under a choice of model (one number or one per participant)
  rate <- function(m1, m2) cbind(first[cbind(who, m1, 2)], second[cbind(who, m2, 2)])
  scored <- function(label, est) rows(
    label, r2 = r2_sessions(alpha, est),
    r2_second = suppressWarnings(cor(alpha, est[, 2], use = "complete.obs"))^2,
    icc = icc_2_1(est[, 1], est[, 2]))
  naive <- which(FAMILY$name == "RW")
  bind_rows(
    rows("selected", share(win2)),
    rows("selected_20", share(group_win)),
    rows("identified", identified(win2), exact_first = mean(win1 == g_first),
         exact_all = as.numeric(lowest(rbind(colSums(bic2))) == g)),
    rows("identified_20", identified(group_win)),
    rows("rules_only", prefer = mean(d_rule > 0, na.rm = TRUE),
         prefer_20 = group_share(d_rule, 20, function(x) sum(x) > 0),
         prefer_all = as.numeric(sum(d_rule, na.rm = TRUE) > 0), checks(rule_win)),
    rows("check_naive", checks(naive)),
    rows("check_selected", checks(win2)),
    scored("naive", rate(naive, naive)),
    scored("selected_session", rate(win1, win2)),
    scored("selected_group", rate(lowest(rbind(colSums(bic1))), lowest(rbind(colSums(bic2))))),
    scored("generating", rate(g_first, g)),
    rows("fit", failed = mean(is.na(bic2))))
}

# One replication: N_PART_FAMILY participants with two sessions in the protocol of Fig. 6. All eight
# generating models use the same learning rates, response traits (fixed at -1 and 4 in the primary
# population, as in Fig. 6), trial orders and noise. A generating model with carry-over starts the
# second session from the strengths at the end of the first (FAMILY_RETENTION); one with
# generalization has the rate FAMILY_GAMMA in both sessions. First sessions do not depend on
# carry-over, so they are fitted once for each rule with and without generalization.
family_replication <- function(r, population) {
  n <- N_PART_FAMILY
  alpha <- runif(n, 0.05, 0.95)
  w0 <- pmin(pmax(rnorm(n, -1, 1.5), -5), 4)
  w1 <- runif(n, 2, 8)
  if (population == "primary") {
    w0 <- rep(-1, n)
    w1 <- rep(4, n)
  }
  designs <- lapply(seq_len(n), function(i) list(A = make_session(N_TRIALS, N_SHOCKS),
                                                 B = make_session(N_TRIALS, N_SHOCKS)))
  z <- lapply(seq_len(n), function(i) list(A = rnorm(N_TRIALS), B = rnorm(N_TRIALS)))
  blank <- array(NA_real_, c(n, nrow(FAMILY), 2 + length(PATTERNS)),
                 list(NULL, FAMILY$name, c("bic", "alpha", PATTERNS)))
  no_carry <- which(!FAMILY$carry)

  first <- list()
  end_of_first <- list()
  for (g in no_carry) {
    gam <- if (FAMILY$gen[g]) FAMILY_GAMMA else 0
    first[[g]] <- blank
    end_of_first[[g]] <- vector("list", n)
    for (i in seq_len(n)) {
      d <- designs[[i]]$A
      s <- session_curve(d$cs, d$us, alpha[i], w0[i], w1[i], rule = FAMILY$rule[g], gamma = gam)
      end_of_first[[g]][[i]] <- s
      first[[g]][i, , ] <- fit_candidates(s$theta + SIGMA * z[[i]]$A, d$cs, d$us, no_carry)
    }
  }
  bind_rows(lapply(seq_len(nrow(FAMILY)), function(g) {
    g_first <- which(FAMILY$rule == FAMILY$rule[g] & FAMILY$gen == FAMILY$gen[g] & !FAMILY$carry)
    ret <- if (FAMILY$carry[g]) FAMILY_RETENTION else 0
    gam <- if (FAMILY$gen[g]) FAMILY_GAMMA else 0
    second <- blank
    for (i in seq_len(n)) {
      d <- designs[[i]]$B
      e <- end_of_first[[g_first]][[i]]
      y <- session_curve(d$cs, d$us, alpha[i], w0[i], w1[i], rule = FAMILY$rule[g],
                         v_plus = ret * e$v_plus,
                         v_minus = ret * e$v_minus, gamma = gam)$theta + SIGMA * z[[i]]$B
      second[i, , ] <- fit_candidates(y, d$cs, d$us, seq_len(nrow(FAMILY)))
    }
    family_metrics(g, alpha, first[[g_first]], second) %>%
      mutate(rep = r, generating = FAMILY$name[g], .before = 1)
  }))
}

# the values this stage shares with stage omitted (the Rescorla-Wagner models of Fig. 6 at full
# retention and at a generalization rate of 0.15), side by side
compare_omitted <- function(d) {
  here <- d %>%
    filter(population == "primary", (generating == "RW+C") | (generating == "RW+G"),
           (measure %in% c("naive", "generating") & metric == "icc")) %>%
    group_by(generating, measure) %>%
    summarise(family = mean(value), .groups = "drop") %>%
    mutate(process = ifelse(generating == "RW+C", "carry", "gen"),
           measure = ifelse(measure == "naive", "simple", "extended"))
  there <- readRDS(f_omitted)$rows %>%
    filter((process == "carry" & level == FAMILY_RETENTION) |
             (process == "gen" & level == FAMILY_GAMMA),
           measure %in% c("simple", "extended"), metric == "icc") %>%
    group_by(process, measure) %>%
    summarise(omitted = mean(value), .groups = "drop")
  inner_join(here, there, by = c("process", "measure")) %>% mutate(difference = family - omitted)
}

# the population of Fig. 6 first, then the one in which the response traits vary; the rows are saved
# after each, so that an interrupted run keeps the first
stage_family <- function() {
  d <- NULL
  for (p in c("primary", "secondary")) {
    t0 <- Sys.time()
    out <- run_parallel(N_REP_FAMILY, family_replication, SEED_FAMILY + (p == "secondary"),
                        population = p)
    d <- bind_rows(d, mutate(out, population = p, .before = 1))
    saveRDS(list(rows = d), f_family)
    message(sprintf("family, %s population: %.0f min", p,
                    as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  cmp <- compare_omitted(d)
  saveRDS(list(rows = d, omitted = cmp), f_family)
  print(as.data.frame(cmp %>% mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
  message("the eight models saved: ", f_family)
}

# ==== stage hybrid: a rule between the two candidates ====

# Metrics at one level of eta in one replication. fit: participant x session x model x value array
# (fit_rules).
hybrid_metrics <- function(alpha, fit) {
  n <- length(alpha)
  bic <- fit[, , , "bic"]
  d <- bic[, , "rw"] - bic[, , "ph"]             # above 0: BIC prefers Pearce-Hall
  in_20 <- seq_len(20 * (n %/% 20))              # groups of 20 consecutive participants
  # a value (by name) of the model chosen for each session; model: one number or one per session
  chosen <- function(model, value) {
    matrix(fit[cbind(rep(seq_len(n), 2), rep(1:2, each = n), as.vector(matrix(model, n, 2)),
                     match(value, dimnames(fit)[[4]]))], n, 2)
  }
  scored <- function(label, est) rows(label, r2 = r2_sessions(alpha, est),
                                      rho2 = rho2_sessions(alpha, est),
                                      icc = icc_2_1(est[, 1], est[, 2]))

  # the two rules as the only candidates
  two <- ifelse(d > 0, 2, 1)
  two_sample <- if (sum(d, na.rm = TRUE) > 0) 2 else 1
  z <- chosen(two, "surprise")
  # the two rules and the hybrid
  three <- apply(bic, c(1, 2), function(b) if (anyNA(b)) NA_integer_ else which.min(b))
  three_20 <- unlist(lapply(1:2, function(s) lowest(rowsum(bic[in_20, s, ], ceiling(in_20 / 20)))))
  three_sample <- which.min(apply(bic, 3, sum))
  share <- function(win) setNames(tabulate(win, 3) / sum(!is.na(win)), HYBRID_MODELS)

  bind_rows(
    rows("rules", prefer_ph = mean(d > 0, na.rm = TRUE), ph_by6 = mean(d > 6, na.rm = TRUE),
         rw_by6 = mean(d < -6, na.rm = TRUE),
         prefer_ph_20 = mean(apply(d, 2, function(x) group_share(x, 20, function(g) sum(g) > 0))),
         prefer_ph_sample = as.numeric(two_sample == 2),
         check = mean(abs(z) > Z_CRIT, na.rm = TRUE),
         check_50 = mean(apply(z, 2, function(x) group_share(x, 50, group_fails))),
         agreement = mean(vapply(1:2, function(s)
           cor(fit[, s, "rw", "alpha"], fit[, s, "ph", "alpha"], method = "spearman",
               use = "complete.obs"), numeric(1)))),
    rows("candidates", share(three)),
    rows("candidates_20", share(three_20)),
    rows("candidates_sample", share(three_sample)),
    rows("eta", mean = mean(fit[, , "hybrid", "eta"], na.rm = TRUE),
         sd = sd(fit[, , "hybrid", "eta"], na.rm = TRUE)),
    scored("rw", fit[, , "rw", "alpha"]),
    scored("ph", fit[, , "ph", "alpha"]),
    scored("hybrid", fit[, , "hybrid", "alpha"]),
    scored("preferred", chosen(two, "alpha")),
    scored("preferred_sample", chosen(two_sample, "alpha")),
    scored("selected_session", chosen(three, "alpha")),
    scored("selected_sample", chosen(three_sample, "alpha")),
    rows("fit", failed = mean(is.na(bic))))
}

# One replication: N_PART_HYBRID participants with two sessions in the protocol of Fig. 6. At every
# level of ETA the responses come from the same learning rates, response traits (fixed at -1 and 4
# in the primary population, as in Fig. 6), trial orders and noise, and both rules and the hybrid
# are fitted to every session.
hybrid_replication <- function(r, population) {
  n <- N_PART_HYBRID
  alpha <- runif(n, 0.05, 0.95)
  w0 <- pmin(pmax(rnorm(n, -1, 1.5), -5), 4)
  w1 <- runif(n, 2, 8)
  if (population == "primary") {
    w0 <- rep(-1, n)
    w1 <- rep(4, n)
  }
  designs <- lapply(seq_len(n), function(i) list(A = make_session(N_TRIALS, N_SHOCKS),
                                                 B = make_session(N_TRIALS, N_SHOCKS)))
  z <- lapply(seq_len(n), function(i) list(A = rnorm(N_TRIALS), B = rnorm(N_TRIALS)))
  fits <- lapply(ETA, function(eta) {
    out <- array(NA_real_, c(n, 2, 3, 4),
                 list(NULL, c("A", "B"), HYBRID_MODELS, c("bic", "alpha", "surprise", "eta")))
    for (i in seq_len(n)) for (s in c("A", "B")) {
      d <- designs[[i]][[s]]
      y <- session_curve(d$cs, d$us, alpha[i], w0[i], w1[i], rule = "ph",
                         eta = eta)$theta + SIGMA * z[[i]][[s]]
      out[i, s, , ] <- fit_rules(y, d$cs, d$us)
    }
    out
  })

  # Groups of 20 whose members follow different rules: the first k of each group respond by
  # Pearce-Hall (eta = 1) and the others by Rescorla-Wagner (eta = 0). The share of groups for which
  # the BIC summed over the group prefers Pearce-Hall.
  d_rw <- fits[[which(ETA == 0)]][, , "rw", "bic"] - fits[[which(ETA == 0)]][, , "ph", "bic"]
  d_ph <- fits[[which(ETA == 1)]][, , "rw", "bic"] - fits[[which(ETA == 1)]][, , "ph", "bic"]
  mixed <- function(k) {
    by_ph <- (seq_len(n) - 1) %% 20 < k
    d <- d_rw
    d[by_ph, ] <- d_ph[by_ph, ]
    mean(apply(d, 2, function(x) group_share(x, 20, function(g) sum(g) > 0)))
  }
  bind_rows(
    bind_rows(lapply(seq_along(ETA), function(k)
      mutate(hybrid_metrics(alpha, fits[[k]]), eta = ETA[k], .before = 1))),
    mutate(rows("mixed", ph_5 = mixed(5), ph_10 = mixed(10), ph_15 = mixed(15)),
           eta = NA_real_, .before = 1)) %>%
    mutate(rep = r, .before = 1)
}

# the population of Fig. 6 first, then the one in which the response traits vary
stage_hybrid <- function() {
  d <- NULL
  for (p in c("primary", "secondary")) {
    t0 <- Sys.time()
    out <- run_parallel(N_REP_HYBRID, hybrid_replication, SEED_HYBRID + (p == "secondary"),
                        population = p)
    d <- bind_rows(d, mutate(out, population = p, .before = 1))
    saveRDS(list(rows = d), f_hybrid)
    message(sprintf("hybrid, %s population: %.0f min", p,
                    as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  message("the hybrid rule saved: ", f_hybrid)
}

# ==== stage starts: robustness to the starting values ====
stage_starts <- function() {
  conditions <- rule_conditions() %>%
    filter((population == "secondary" & trials == 20 & rate %in% c(0.85, 1)) |
             (population == "secondary" & trials == 80 & rate == 0.55) | population == "primary")
  rule_random <- run_rule(conditions, N_REP_STARTS, random = TRUE)
  omitted_random <- run_parallel(N_REP_STARTS, omitted_replication, SEED_OMITTED, random = TRUE)
  shown <- c("prefer", "prefer_bic", "r2", "icc")
  cmp_rule <- readRDS(f_rule)$rows %>%
    filter(rep <= N_REP_STARTS, metric %in% shown,
           measure %in% c("comparison", "generating", "other")) %>%
    inner_join(rule_random %>% rename(random = value),
               by = c("condition", "trials", "rate", "population", "rep", "rule", "measure",
                      "metric")) %>%
    group_by(trials, rate, population, rule, measure, metric) %>%
    summarise(fixed = mean(value), random = mean(random), difference = mean(value - random),
              .groups = "drop")
  cmp_omitted <- readRDS(f_omitted)$rows %>%
    filter(rep <= N_REP_STARTS, metric %in% shown) %>%
    inner_join(omitted_random %>% rename(random = value),
               by = c("rep", "process", "level", "measure", "metric")) %>%
    group_by(process, level, measure, metric) %>%
    summarise(fixed = mean(value), random = mean(random), difference = mean(value - random),
              .groups = "drop")
  saveRDS(list(rule = cmp_rule, omitted = cmp_omitted), f_starts)
  message(sprintf(
    "largest difference between fixed and random starting values: rule %.3f, omitted %.3f",
    max(abs(cmp_rule$difference)), max(abs(cmp_omitted$difference))))
  invisible(list(rule = cmp_rule, omitted = cmp_omitted))
}

# ==== stage figure: summary table and diagnostic figure ====

# every stage in one long table: single values for the Fig. 5 data, means over replications
# elsewhere
summary_table <- function() {
  bind_rows(
    readRDS(f_fig5)$metrics %>% transmute(part = "fig5", rule, measure, metric, mean = value),
    summarise_reps(readRDS(f_rule)$rows, c("trials", "rate", "population", "rule")) %>%
      mutate(part = "rule", .before = 1),
    summarise_reps(readRDS(f_omitted)$rows, c("process", "level")) %>%
      mutate(part = "omitted", .before = 1),
    summarise_reps(readRDS(f_family)$rows, c("population", "generating")) %>%
      mutate(part = "family", .before = 1),
    summarise_reps(readRDS(f_hybrid)$rows, c("population", "eta")) %>%
      mutate(part = "hybrid", .before = 1))
}

FIG_THEME <- theme_bw(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 9, hjust = 0.5),
        plot.tag = element_text(face = "bold", size = 9), plot.tag.position = c(0.01, 0.99),
        panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        legend.title = element_blank(), legend.text = element_text(size = 8),
        legend.key.size = unit(0.32, "cm"), legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(3, 8, 3, 4))

# a: the model BIC selects (columns) for the responses of each generating model (rows), as shares of
# single second sessions; the lines separate the two rules
recovery_panel <- function(d) {
  d$generating <- factor(d$generating, levels = rev(FAMILY$name))
  d$selected <- factor(d$metric, levels = FAMILY$name)
  half <- nrow(FAMILY) / 2 + 0.5
  ggplot(d, aes(selected, generating, fill = mean)) +
    geom_tile(colour = "white", linewidth = 0.7) +
    geom_text(aes(label = ifelse(mean < 0.005, "", sprintf("%.2f", mean))), fontface = "bold",
              size = 2.25, colour = ifelse(d$mean > 0.5, "white", "gray20")) +
    annotate("segment", x = half, xend = half, y = 0.5, yend = nrow(FAMILY) + 0.5,
             colour = "gray35", linewidth = 0.35) +
    annotate("segment", x = 0.5, xend = nrow(FAMILY) + 0.5, y = half, yend = half,
             colour = "gray35", linewidth = 0.35) +
    scale_fill_gradient(low = "white", high = "gray20", limits = c(0, 1), guide = "none") +
    labs(x = "Model selected by BIC", y = "Generating model",
         title = "Model selected for a single session\n(share of sessions)", tag = "a") +
    theme_minimal(base_size = 9) +
    theme(panel.grid = element_blank(),
          plot.title = element_text(face = "bold", size = 9, hjust = 0.5),
          plot.tag = element_text(face = "bold", size = 9), plot.tag.position = c(0.01, 0.99),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          plot.margin = margin(3, 3, 3, 3)) +
    coord_fixed()
}

# b, c: reliability of the learning rate estimated with the naive model (in the colour of Fig. 6c)
# and with the model BIC selects, at each size of the process, with the 2.5th to 97.5th percentiles
# over replications. The lines are labelled in the panel; `at` gives the x of the labels and the y
# of each. f: the R2 of the rule that BIC prefers of the two and of the hybrid, drawn in the same
# way (`labels` names the two measures).
relia_panel <- function(d, levels, x_lab, at, title, tag, y_lab = "Reliability (ICC)",
                        labels = c(simple = "Naive model", selected = "Model selected by BIC")) {
  d$series <- factor(labels[d$measure], levels = labels)
  note <- tibble(series = factor(labels, levels = labels), level = at[1], mean = at[2:3])
  ggplot(d, aes(level, mean, colour = series, fill = series, shape = series)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA, show.legend = FALSE) +
    geom_line(linewidth = 0.7, show.legend = FALSE) +
    geom_point(size = 1.6, show.legend = FALSE) +
    geom_text(data = note, aes(label = series), hjust = 1, size = 2.8, fontface = "bold",
              show.legend = FALSE) +
    scale_colour_manual(values = setNames(c("#D55E00", "#0072B2"), labels)) +
    scale_fill_manual(values = setNames(c("#D55E00", "#0072B2"), labels)) +
    scale_shape_manual(values = setNames(c(16, 15), labels)) +
    scale_x_continuous(breaks = levels) +
    scale_y_continuous(breaks = seq(0, 1, 0.25), limits = c(0, 1),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(x = x_lab, y = y_lab, title = title, tag = tag) +
    FIG_THEME
}

# d: one panel of the design grid, drawn as the panels of Fig. 7 (design_recovery.R)
heat <- function(d, title, tag) {
  d$trials <- factor(d$trials, levels = TRIALS)
  d$rate_lab <- factor(sprintf("%d%%", round(d$rate * 100)),
                       levels = sprintf("%d%%", round(RATES * 100)))
  ggplot(d, aes(trials, rate_lab, fill = value)) +
    geom_tile(colour = "white", linewidth = 0.7) +
    geom_text(aes(label = sprintf("%.2f", value)), fontface = "bold", size = 2.25,
              colour = ifelse(as.numeric(sprintf("%.2f", d$value)) < 0.5, "white", "gray20")) +
    scale_fill_gradient2(low = "#D32F2F", mid = "#FF9800", high = "#4CAF50", midpoint = 0.5,
                         limits = c(0, 1), breaks = seq(0, 1, 0.25), name = NULL) +
    labs(x = "Trials per session", y = "Reinforcement rate", title = title, tag = tag) +
    theme_minimal(base_size = 9) +
    theme(panel.grid = element_blank(),
          plot.title = element_text(face = "bold", size = 9, hjust = 0.5),
          plot.tag = element_text(face = "bold", size = 9), plot.tag.position = c(0.01, 0.99),
          legend.key.height = unit(0.9, "cm"), legend.key.width = unit(0.22, "cm"),
          legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(4, "pt"),
          plot.margin = margin(3, 3, 3, 3)) +
    coord_fixed()
}

# The designs of the grid in one table: the share of sessions in which BIC prefers the generating
# rule and the R2 of the learning rate estimated with the generating rule and with the other rule
# (each averaged over the two generating rules); `loss` is what the other rule costs.
design_table <- function(grid) {
  grid %>%
    filter((measure == "comparison" & metric == "prefer") |
             (measure %in% c("generating", "other") & metric == "r2")) %>%
    transmute(trials, rate, key = ifelse(measure == "comparison", "prefer", measure), value) %>%
    pivot_wider(names_from = key, values_from = value) %>%
    mutate(loss = generating - other)
}

# e: every design once: the share of sessions in which BIC prefers the generating rule against what
# the choice of rule costs there, the R2 of the learning rate estimated with the generating rule
# minus that with the other rule
loss_panel <- function(d) {
  labels <- c("Partial reinforcement", "Full reinforcement")
  d$schedule <- factor(ifelse(d$rate == 1, labels[2], labels[1]), levels = labels)
  ggplot(d, aes(prefer, loss, shape = schedule)) +
    geom_point(size = 1.7, colour = "gray20", stroke = 0.5) +
    scale_shape_manual(values = setNames(c(16, 1), labels)) +
    scale_x_continuous(breaks = seq(0.6, 1, 0.1), limits = c(0.63, 1)) +
    scale_y_continuous(breaks = seq(0, 0.75, 0.25), limits = c(0, 0.8),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Share of sessions in which BIC\nprefers the generating rule",
         y = "Loss of R² with\nthe other rule",
         title = "Cost of choosing the other rule,\nby design", tag = "e") +
    FIG_THEME + theme(legend.position = c(0.03, 0.97), legend.justification = c(0, 1),
                      legend.background = element_rect(fill = "white", colour = NA))
}

stage_figure <- function() {
  s <- summary_table()
  write_csv(s, f_summary)

  # a: the eight models in the protocol and population of Fig. 6
  recovery <- recovery_panel(s %>% filter(part == "family", population == "primary",
                                          measure == "selected"))

  # b, c: the omitted processes at each size, in the same protocol
  relia <- s %>% filter(part == "omitted", measure %in% c("simple", "selected"), metric == "icc")
  processes <- relia_panel(relia %>% filter(process == "carry"), RETENTION,
                           "Between-session memory retention", c(1, 0.47, 0.97),
                           "Memory carry-over", "b") /
    relia_panel(relia %>% filter(process == "gen"), GAMMA, "Generalization rate",
                c(0.25, 0.17, 0.97), "Generalization between cues", "c")

  # d, e: the learning rule over the designs of Fig. 7, averaged over the two generating rules
  grid <- s %>%
    filter(part == "rule", population == "secondary") %>%
    group_by(trials, rate, measure, metric) %>%
    summarise(value = mean(mean), .groups = "drop")
  designs <- design_table(grid)
  message(sprintf(paste("share of sessions preferring the generating rule against loss of R2,",
                        "across %d designs: r = %.2f"),
                  nrow(designs), cor(designs$prefer, designs$loss)))
  rules <- heat(grid %>% filter(measure == "comparison", metric == "prefer"),
                "BIC prefers the generating rule\n(share of sessions)", "d")

  # f: a rule between the two, in the protocol of panels a to c; the rule preferred for the sample
  between <- s %>%
    filter(part == "hybrid", population == "primary", measure %in% c("preferred_sample", "hybrid"),
           metric == "r2") %>%
    mutate(level = eta)
  mixture <- relia_panel(between, ETA, "Generating rule, from RW (0) to PH (1)", c(1, 0.36, 0.985),
                         "A learning rule between the two", "f", y_lab = "Recovery (R\u00b2)",
                         labels = c(preferred_sample = "Rule that BIC prefers",
                                    hybrid = "Model containing both rules"))

  fig <- (wrap_elements(recovery) | wrap_elements(processes)) /
    (wrap_elements(rules) | wrap_elements(loss_panel(designs) / mixture)) +
    plot_layout(heights = c(3.3, 3.9))
  ggsave(file.path(fig_dir, "si_model_comparison.pdf"), fig, width = 7, height = 7.5, bg = "white",
         device = cairo_pdf, units = "in")
  ggsave(file.path(fig_dir, "si_model_comparison.png"), fig, width = 7, height = 7.5, bg = "white",
         dpi = 300, units = "in")
  message("summary table and diagnostic figure saved")
}

# ==== smoke tests ====
stage_test <- function() {
  # an extended model with its process absent is the simple model
  set.seed(1)
  d <- make_session(N_TRIALS, N_SHOCKS)
  par <- c(0.4, -1, 4)
  base <- model_theta(par, d$cs, d$us, "rw")
  stopifnot(identical(base, model_theta(c(par, EXTRA$carry$null), d$cs, d$us, "carry")),
            identical(base, model_theta(c(par, EXTRA$gen$null), d$cs, d$us, "gen")))
  # the contrasts sum to zero, so a constant shift of the responses leaves them unchanged
  for (f in list(savings_contrast, transfer_contrast, surprise_contrast)) {
    stopifnot(abs(sum(f(d$cs, d$us))) < 1e-12)
  }
  # an extended model started from the simple fit cannot fit worse
  y <- base + SIGMA * rnorm(N_TRIALS)
  simple <- fit_model(y, d$cs, d$us, "rw")
  stopifnot(fit_model(y, d$cs, d$us, "carry", simpler = simple$par)$rss <= simple$rss + 1e-8,
            fit_model(y, d$cs, d$us, "gen", simpler = simple$par)$rss <= simple$rss + 1e-8)

  # Fig. 6c: with the response traits and the noise SD fixed at their generating values, as there,
  # the mean reliabilities of six replications must lie within 3.5 standard errors of the stored
  # means (retention 0 and 1, gamma 0 and 0.15)
  stored <- readRDS(file.path(res_dir, "carryover_results.rds"))
  fixed_fit <- function(y, d, free_start, free_gamma) {
    f <- function(p) {
      v <- if (free_start) p[2:3] else c(0, 0)
      gam <- if (free_gamma) p[length(p)] else 0
      sum((y - session_curve(d$cs, d$us, p[1], -1, 4, v_plus = v[1], v_minus = v[2],
                             gamma = gam)$theta)^2)
    }
    if (!free_start && !free_gamma) return(optimize(f, c(1e-6, 0.999))$minimum)
    lower <- c(0.001, if (free_start) EXTRA$carry$lower, if (free_gamma) 0)
    upper <- c(0.999, if (free_start) EXTRA$carry$upper, if (free_gamma) 0.49)
    starts <- list(c(0.3, if (free_start) c(0, 0), if (free_gamma) 0.10),
                   c(0.5, if (free_start) c(0.5, -0.8), if (free_gamma) 0.20),
                   c(0.7, if (free_start) c(0.3, -0.5), if (free_gamma) 0.05))
    sols <- lapply(starts, function(s)
      optim(s, f, method = "L-BFGS-B", lower = lower, upper = upper, control = list(maxit = 500)))
    sols[[which.min(vapply(sols, function(s) s$value, numeric(1)))]]$par[1]
  }
  fig6_replication <- function(r) {
    alpha <- runif(N_PART, 0.05, 0.95)
    des <- lapply(seq_len(N_PART), function(i) list(A = make_session(N_TRIALS, N_SHOCKS),
                                                    B = make_session(N_TRIALS, N_SHOCKS)))
    z <- lapply(seq_len(N_PART), function(i) list(A = rnorm(N_TRIALS), B = rnorm(N_TRIALS)))
    bind_rows(lapply(list(c(0, 0), c(1, 0), c(0, 0.15), c(1, 0.15)), function(cond) {
      est <- t(vapply(seq_len(N_PART), function(i) {
        a <- session_curve(des[[i]]$A$cs, des[[i]]$A$us, alpha[i], -1, 4, gamma = cond[2])
        y_a <- a$theta + SIGMA * z[[i]]$A
        y_b <- session_curve(des[[i]]$B$cs, des[[i]]$B$us, alpha[i], -1, 4,
                             v_plus = cond[1] * a$v_plus,
                             v_minus = cond[1] * a$v_minus,
                             gamma = cond[2])$theta + SIGMA * z[[i]]$B
        c(naive_a = fixed_fit(y_a, des[[i]]$A, FALSE, FALSE),
          naive_b = fixed_fit(y_b, des[[i]]$B, FALSE, FALSE),
          aware_b = fixed_fit(y_b, des[[i]]$B, TRUE, FALSE),
          gen_a = if (cond[2] > 0) fixed_fit(y_a, des[[i]]$A, FALSE, TRUE) else NA_real_,
          gen_b = if (cond[2] > 0) fixed_fit(y_b, des[[i]]$B, TRUE, TRUE) else NA_real_)
      }, numeric(5)))
      tibble(retention = cond[1], gamma = cond[2],
             metric = c("naive_trt", "correct_trt", "gen_aware_trt"),
             here = c(icc_2_1(est[, "naive_a"], est[, "naive_b"]),
                      icc_2_1(est[, "naive_a"], est[, "aware_b"]),
                      icc_2_1(est[, "gen_a"], est[, "gen_b"])))
    }))
  }
  check <- run_parallel(6, fig6_replication, 2) %>%
    filter(!is.na(here)) %>%
    group_by(retention, gamma, metric) %>%
    summarise(here = mean(here), .groups = "drop") %>%
    left_join(bind_rows(mutate(stored$pure, gamma = 0), mutate(stored$with_gen, gamma = 0.15)) %>%
                select(retention = decay_factor, gamma, metric, fig6 = mean_r, sd = sd_r),
              by = c("retention", "gamma", "metric")) %>%
    mutate(pass = abs(here - fig6) <= 3.5 * sd / sqrt(6))
  print(as.data.frame(check %>% mutate(across(c(here, fig6, sd), ~ round(.x, 3)))),
        row.names = FALSE)
  stopifnot(all(check$pass))

  # the family: a model cannot fit worse than a model it contains, and the four models of the pairs
  # are fitted as by fit_model
  fam <- fit_candidates(y, d$cs, d$us, seq_len(nrow(FAMILY)))
  rss_of <- function(j)
    N_TRIALS * exp((fam[j, "bic"] - (FAMILY$n_par[j] + 1) * log(N_TRIALS)) / N_TRIALS)
  for (j in seq_len(nrow(FAMILY))) for (i in seq_len(nrow(FAMILY))) {
    if (contained_in(i, j)) stopifnot(rss_of(j) <= rss_of(i) * (1 + 1e-8))
  }
  pairs <- c(RW = "rw", PH = "ph", `RW+C` = "carry", `RW+G` = "gen")
  for (k in names(pairs)) {
    f <- fit_model(y, d$cs, d$us, pairs[[k]],
                   simpler = if (pairs[[k]] %in% c("carry", "gen")) simple$par)
    stopifnot(abs(fam[k, "alpha"] - f$par[1]) < 1e-10,
              abs(fam[k, "bic"] - bic(f$rss, N_TRIALS, pairs[[k]])) < 1e-8)
  }

  # the hybrid: with eta at 0 it is Rescorla-Wagner, and it cannot fit worse than either rule
  stopifnot(identical(session_curve(d$cs, d$us, par[1], par[2], par[3], rule = "ph",
                                    eta = 0)$theta, base))
  three <- fit_rules(y, d$cs, d$us)
  rss_three <-
    N_TRIALS * exp((three[, "bic"] - (N_PAR[HYBRID_MODELS] + 1) * log(N_TRIALS)) / N_TRIALS)
  stopifnot(rss_three[["hybrid"]] <= min(rss_three[c("rw", "ph")]) * (1 + 1e-8))

  # one replication of each simulation stage, timed
  set.seed(SEED_RULE)
  tm <- system.time(a <- rule_replication(1, N_TRIALS, N_SHOCKS, "secondary"))
  message(sprintf("one replication, stage rule, 20 trials: %.0f s, %d rows", tm[["elapsed"]],
                  nrow(a)))
  set.seed(SEED_OMITTED)
  tm <- system.time(b <- omitted_replication(1))
  message(sprintf("one replication, stage omitted: %.0f s, %d rows", tm[["elapsed"]], nrow(b)))
}

# ==== main ====
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  stage <- if (length(args)) args[1] else "all"
  if (stage == "test") stage_test()
  cached <- function(f) stage == "all" && file.exists(f) &&
    { message("cached, skipped: ", f); TRUE }
  if (stage == "fig5" || (stage == "all" && !cached(f_fig5))) stage_fig5()
  if (stage == "rule" || (stage == "all" && !cached(f_rule))) stage_rule()
  if (stage == "omitted" || (stage == "all" && !cached(f_omitted))) stage_omitted()
  if (stage == "starts" || (stage == "all" && !cached(f_starts))) stage_starts()
  if (stage == "family" || (stage == "all" && !cached(f_family))) stage_family()
  if (stage == "hybrid" || (stage == "all" && !cached(f_hybrid))) stage_hybrid()
  if (stage %in% c("figure", "all")) stage_figure()
}
