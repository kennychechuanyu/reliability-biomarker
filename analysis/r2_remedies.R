# Bounded responses and three remedies for the descriptive summaries (SI Table S2).
# Applies the paper's test (test-retest ICC, and the squared correlation with the true learning
# rate) to a logit transformation, to de-trended volatility measures and to fixed trial sequences;
# computes the measures on the latent associative strength and on the noise-free expected response,
# to check whether the bounded response scale is why the summaries track it weakly; refits the
# model with responses truncated to the 0-100 scale; and checks how often each measure orders the
# four learners of Fig. 2 correctly. Everything else as in the noise sweep at sigma = 5
# (noise_sensitivity.R; Fig. 3, condition C1).
#
# Conditions (all share the learning rates, response traits and standardized noise z):
#   R0  baseline: unbounded responses theta + 5 z, a new random order for each participant and
#       session
#   R1  R0's responses truncated to 0-100; the model fitted with the Gaussian likelihood
#       ("model_gaussian", misspecified at the bounds) and with a censored likelihood
#       ("model_censored")
#   R2  no noise: the measures computed on the associative strength entering each trial ("V") and on
#       the expected response ("theta")
#   R3  the logit of the truncated responses, boundary constant c = 0.5 (primary), 0.05 and 2.5, and
#       logit(theta / 100) as the noise-free reference ("theta_ref")
#   R4  the volatility measures on R0's ("unbounded") and R1's ("truncated") responses
#   R5  fixed sequences: one common design for every participant, the same in both sessions ("same")
#       or a different one in the second session ("different"); new common designs in each
#       replication, so the replications give the spread over sequences
#
# Stages, each cached in results/:
#   repro   R0 only; must equal results/noise_sensitivity_repro.rds to within 1e-10, else stop
#   full    R1 to R5 (the same replication streams; stops if they differ from stage 1)
#   p1p4    the ordering check on the four participants of Fig. 2
#   figure  the summary table (r2_remedies_summary.csv), a LaTeX table of the main comparisons
#           (r2_remedies_table_rows.tex) and a diagnostic figure (si_r2_remedies.pdf and .png);
#           SI Table S2 reports a selection of these values
# Follow-up computations reported with these results: r2_remedies_followup.R.
# Run from inside analysis/:  Rscript r2_remedies.R [test|testcheck|repro|full|p1p4|figure|all]
# `all` skips stages whose cache exists. repro and full take about an hour on 9 cores.

library(tidyverse)
library(future.apply)
library(patchwork)

res_dir <- file.path(dirname(getwd()), "results")
fig_dir <- file.path(dirname(getwd()), "figures")

# ==== settings (as in noise_sensitivity.R, at sigma = 5) ====
SIGMA <- 5
N_PART <- 200
N_REP <- 200
N_TRIALS <- 20
N_SHOCKS <- 8                 # 8 of the 10 CS+ trials reinforced (80%)
A_PARAM <- 0
K_PARAM <- 100
SEED <- 20261110              # the noise sweep's seed, so that R0 reproduces it
SEED_P1P4 <- 20261112
LOWER <- c(0.01, -5, 0.5)
UPPER <- c(0.99, 4, 15)
LOGIT_C <- c(0.5, 0.05, 2.5)  # boundary constants of the logit; the first is the primary one
LOESS_SPAN <- 0.75
LOESS_DEGREE <- 2
N_DRAWS_P1P4 <- 1000
REPRO_TOL <- 1e-10

f_noise_repro <- file.path(res_dir, "noise_sensitivity_repro.rds")
f_repro <- file.path(res_dir, "r2_remedies_repro.rds")
f_full <- file.path(res_dir, "r2_remedies_results.rds")
f_p1p4 <- file.path(res_dir, "r2_remedies_p1p4.rds")
f_summary <- file.path(res_dir, "r2_remedies_summary.csv")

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

# one session with a random order and random reinforcement, as in noise_sensitivity.R
make_random_session <- function(n_trials = N_TRIALS, n_shocks = N_SHOCKS) {
  cs_sequence <- sample(rep(c(1, 0), each = n_trials / 2))
  cs_plus_idx <- which(cs_sequence == 1)
  us <- rep(0, n_trials)
  us[sample(cs_plus_idx, n_shocks)] <- 1
  data.frame(cs_plus = cs_sequence, cs_minus = 1 - cs_sequence, us_plus = us)
}

# a new random order for each participant and session, as in noise_sensitivity.R
draw_designs <- function(n_part) {
  lapply(seq_len(n_part), function(i) list(A = make_random_session(), B = make_random_session()))
}

# the expected response theta on each trial, as in noise_sensitivity.R
expected_responses <- function(design, alpha, w0, w1, A = A_PARAM, K = K_PARAM) {
  n <- nrow(design)
  v_plus <- 0
  v_minus <- 0
  theta <- numeric(n)
  for (t in seq_len(n)) {
    g <- design$cs_plus[t] * v_plus + design$cs_minus[t] * v_minus
    theta[t] <- A + (K - A) / (1 + exp(-(w0 + w1 * g)))
    if (design$cs_plus[t] == 1) v_plus <- v_plus + alpha * (design$us_plus[t] - v_plus)
    if (design$cs_minus[t] == 1) v_minus <- v_minus + alpha * (-1 - v_minus)
  }
  theta
}

# the five summaries, as in noise_sensitivity.R
summaries <- function(responses, design) {
  csp <- responses[design$cs_plus == 1]
  csm <- responses[design$cs_minus == 1]
  n <- length(csp)
  x <- seq_len(n) - (n + 1) / 2
  c(slope = sum(x * (csp - mean(csp))) / sum(x^2),
    first_to_last = csp[n] - csp[1],
    final_cs_plus = csp[n],
    differential = mean(csp) - mean(csm),
    mean_response = mean(responses))
}

# the free estimator of noise_sensitivity.R (alpha, w0, w1 by maximum likelihood, sigma fixed);
# censored = TRUE (R1) replaces the density of a response at 0 or 100 by the probability that the
# unbounded response lies at or beyond that bound
fit_free <- function(responses, design, sigma_fit, starts, censored = FALSE) {
  neg_log_lik <- function(params) {
    alpha <- params[1]
    w0 <- params[2]
    w1 <- params[3]
    v_plus <- 0
    v_minus <- 0
    total_ll <- 0
    for (t in seq_len(nrow(design))) {
      g <- design$cs_plus[t] * v_plus + design$cs_minus[t] * v_minus
      theta <- A_PARAM + (K_PARAM - A_PARAM) / (1 + exp(-(w0 + w1 * g)))
      total_ll <- total_ll + if (!censored) {
        dnorm(responses[t], theta, sigma_fit, log = TRUE)
      } else if (responses[t] <= A_PARAM) {
        pnorm(A_PARAM, theta, sigma_fit, log.p = TRUE)
      } else if (responses[t] >= K_PARAM) {
        pnorm(K_PARAM, theta, sigma_fit, lower.tail = FALSE, log.p = TRUE)
      } else {
        dnorm(responses[t], theta, sigma_fit, log = TRUE)
      }
      if (design$cs_plus[t] == 1) v_plus <- v_plus + alpha * (design$us_plus[t] - v_plus)
      if (design$cs_minus[t] == 1) v_minus <- v_minus + alpha * (-1 - v_minus)
    }
    -total_ll
  }
  sols <- lapply(starts, function(s) tryCatch(
    optim(s, neg_log_lik, method = "L-BFGS-B", lower = LOWER, upper = UPPER),
    error = function(e) NULL))
  sols <- Filter(function(s) !is.null(s) && is.finite(s$value), sols)
  if (length(sols) == 0) {
    return(c(alpha = NA_real_, converged = 0, at_bound = NA_real_, start_spread = NA_real_))
  }
  best <- sols[[which.min(vapply(sols, function(s) s$value, numeric(1)))]]
  alphas <- vapply(sols, function(s) s$par[1], numeric(1))
  c(alpha = best$par[1],
    converged = as.numeric(best$convergence == 0),
    at_bound = as.numeric(any(best$par - LOWER < 1e-6 | UPPER - best$par < 1e-6)),
    start_spread = max(alphas) - min(alphas))
}

# ==== new measures ====

# the associative strength entering each trial for the cue shown (V+ on CS+ trials, V- on CS-
# trials): expected_responses without the response function
latent_values <- function(design, alpha) {
  n <- nrow(design)
  v_plus <- 0
  v_minus <- 0
  g <- numeric(n)
  for (t in seq_len(n)) {
    g[t] <- design$cs_plus[t] * v_plus + design$cs_minus[t] * v_minus
    if (design$cs_plus[t] == 1) v_plus <- v_plus + alpha * (design$us_plus[t] - v_plus)
    if (design$cs_minus[t] == 1) v_minus <- v_minus + alpha * (-1 - v_minus)
  }
  g
}

# logit of a truncated response with boundary constant c: p = (y + c) / (100 + 2c)
logit_response <- function(y_clip, c) {
  p <- (y_clip - A_PARAM + c) / (K_PARAM - A_PARAM + 2 * c)
  log(p / (1 - p))
}

rmssd <- function(csp) sqrt(mean(diff(csp)^2))

# a loess fit with the Gaussian family and exact local fits (surface = "direct") is linear in the
# responses, so for the fixed CS+ trial index 1..10 its fitted values are one 10 x 10 matrix times
# the responses. The matrix is built from loess() itself with the design's settings; stage `test`
# checks it against direct loess() calls.
loess_smoother <- function(n = N_TRIALS / 2) {
  x <- seq_len(n)
  vapply(seq_len(n), function(j) {
    e <- as.numeric(x == j)
    fitted(loess(e ~ x, span = LOESS_SPAN, degree = LOESS_DEGREE,
                 control = loess.control(surface = "direct")))
  }, numeric(n))
}
LOESS_L <- loess_smoother()

# RMSSD, and the SD and the MAD (constant 1.4826) of the loess residuals, on the CS+ responses
volatility <- function(csp) {
  res <- csp - drop(LOESS_L %*% csp)
  c(rmssd = rmssd(csp), loess_sd = sd(res), loess_mad = mad(res))
}

MEASURE_GROUPS <- list(
  summaries = c("slope", "first_to_last", "final_cs_plus", "differential", "mean_response"),
  volatility = c("rmssd", "loess_sd", "loess_mad"),
  rmssd = "rmssd")

session_measures <- function(y, design, groups) {
  csp <- y[design$cs_plus == 1]
  out <- NULL
  if ("summaries" %in% groups) out <- c(out, summaries(y, design))
  if ("volatility" %in% groups) out <- c(out, volatility(csp))
  if ("rmssd" %in% groups) out <- c(out, rmssd = rmssd(csp))
  out
}

# ys: one list(A = , B = ) of response vectors per participant; dsg(i, s): the design of participant
# i in session s. Returns list(A = , B = ), each a participant x measure matrix.
measure_matrix <- function(ys, dsg, groups) {
  k <- length(unlist(MEASURE_GROUPS[groups]))
  lapply(c(A = "A", B = "B"), function(s) t(vapply(seq_len(N_PART), function(i)
    session_measures(ys[[i]][[s]], dsg(i, s), groups), numeric(k))))
}

fit_matrix <- function(ys, dsg, starts_i, censored = FALSE, sessions = c("A", "B")) {
  sapply(sessions, function(s) t(vapply(seq_len(N_PART), function(i)
    fit_free(ys[[i]][[s]], dsg(i, s), SIGMA, starts_i(i), censored = censored), numeric(4))),
    simplify = FALSE)
}

add_model <- function(m, f, name) {
  lapply(c(A = "A", B = "B"), function(s) {
    x <- cbind(m[[s]], f[[s]][, "alpha"])
    colnames(x)[ncol(x)] <- name
    x
  })
}

# ICC, R2 (squared correlation with alpha, averaged over the sessions) and mean |r|, as in
# noise_sensitivity.R
metric_rows <- function(m, alpha) {
  bind_rows(lapply(colnames(m$A), function(k) {
    a <- m$A[, k]
    b <- m$B[, k]
    r_a <- suppressWarnings(cor(alpha, a, use = "complete.obs"))
    r_b <- suppressWarnings(cor(alpha, b, use = "complete.obs"))
    tibble(measure = k,
           metric = c("icc", "r2", "abs_r"),
           value = c(icc_2_1(a, b), mean(c(r_a^2, r_b^2)), mean(abs(c(r_a, r_b)))))
  }))
}

# fit diagnostics, as in noise_sensitivity.R
fit_rows <- function(f, measure) {
  f_all <- rbind(f$A, f$B)
  tibble(measure = measure,
         metric = c("failed", "not_converged", "at_bound", "starts_disagree"),
         value = c(mean(is.na(f_all[, "alpha"])),
                   mean(f_all[, "converged"] == 0),
                   mean(f_all[, "at_bound"] == 1, na.rm = TRUE),
                   mean(f_all[, "start_spread"] > 0.05, na.rm = TRUE)))
}

# shares of all responses (both sessions) outside 0-100, by cue and direction
share_rows <- function(resp, dsg) {
  cnt <- c(csp_below0 = 0, csp_above100 = 0, csm_below0 = 0, csm_above100 = 0)
  for (i in seq_len(N_PART)) for (s in c("A", "B")) {
    y <- resp[[i]][[s]]
    csp <- dsg(i, s)$cs_plus == 1
    cnt <- cnt + c(sum(csp & y < A_PARAM), sum(csp & y > K_PARAM),
                   sum(!csp & y < A_PARAM), sum(!csp & y > K_PARAM))
  }
  tibble(measure = "responses", metric = c(names(cnt), "out_of_bounds"),
         value = c(cnt, sum(cnt)) / (2 * N_PART * N_TRIALS))
}

design_string <- function(d) {
  paste0(paste(d$cs_plus, collapse = ""), "/", paste(d$us_plus[d$cs_plus == 1], collapse = ""))
}

# ==== one replication ====
# the draws of noise_sensitivity.R come first and in the same order, so that R0 reproduces the
# noise sweep at sigma = 5; R5's common designs are drawn after them
run_replication <- function(r, stage) {
  alpha <- runif(N_PART, 0.05, 0.95)
  w0_sec <- pmin(pmax(rnorm(N_PART, -1, 1.5), -5), 4)
  w1_sec <- runif(N_PART, 2, 8)
  designs <- draw_designs(N_PART)
  z <- lapply(seq_len(N_PART), function(i) list(A = rnorm(N_TRIALS), B = rnorm(N_TRIALS)))
  common <- list(D1 = make_random_session(), D2 = make_random_session())
  # "same": D1 in both sessions; "different": D1, then D2 (the variants differ only at retest)
  fixed <- list(same = list(A = common$D1, B = common$D1),
                different = list(A = common$D1, B = common$D2))

  own <- function(i, s) designs[[i]][[s]]
  latent <- lapply(seq_len(N_PART), function(i) list(A = latent_values(designs[[i]]$A, alpha[i]),
                                                     B = latent_values(designs[[i]]$B, alpha[i])))
  pops <- list(primary = list(w0 = rep(-1, N_PART), w1 = rep(4, N_PART)),
               secondary = list(w0 = w0_sec, w1 = w1_sec))
  out <- list()
  keep <- function(rows, pop, condition, variant) {
    out[[length(out) + 1]] <<- mutate(rows, rep = r, population = pop, condition = condition,
                                      variant = variant, .before = 1)
  }
  for (pop in names(pops)) {
    w0 <- pops[[pop]]$w0
    w1 <- pops[[pop]]$w1
    starts_i <- function(i) list(c(0.3, w0[i], w1[i]), c(0.5, 0, 5), c(0.7, -2, 3))
    responses_for <- function(dsg) lapply(seq_len(N_PART), function(i) {
      th <- list(A = expected_responses(dsg(i, "A"), alpha[i], w0[i], w1[i]),
                 B = expected_responses(dsg(i, "B"), alpha[i], w0[i], w1[i]))
      list(theta = th, y = list(A = th$A + SIGMA * z[[i]]$A, B = th$B + SIGMA * z[[i]]$B))
    })
    own_r <- responses_for(own)
    theta <- lapply(own_r, `[[`, "theta")
    resp <- lapply(own_r, `[[`, "y")

    if (stage == "repro") {
      # R0, with the rows of the noise sweep
      f0 <- fit_matrix(resp, own, starts_i)
      m0 <- add_model(measure_matrix(resp, own, "summaries"), f0, "model")
      oob <- sum(vapply(resp, function(x) sum(x$A < 0 | x$A > 100) + sum(x$B < 0 | x$B > 100),
                        numeric(1)))
      keep(bind_rows(metric_rows(m0, alpha), fit_rows(f0, "fit"),
                     tibble(measure = "fit", metric = "out_of_bounds",
                            value = oob / (2 * N_PART * N_TRIALS))),
           pop, "R0", "unbounded")
      next
    }

    clip <- lapply(resp, function(x) lapply(x, function(y) pmin(pmax(y, A_PARAM), K_PARAM)))
    # R1: truncated responses
    f1g <- fit_matrix(clip, own, starts_i, censored = FALSE)
    f1c <- fit_matrix(clip, own, starts_i, censored = TRUE)
    m1 <- add_model(add_model(measure_matrix(clip, own, "summaries"), f1g, "model_gaussian"),
                    f1c, "model_censored")
    keep(bind_rows(metric_rows(m1, alpha), fit_rows(f1g, "fit_gaussian"),
                   fit_rows(f1c, "fit_censored"), share_rows(resp, own)),
         pop, "R1", "truncated")
    # R2: no noise
    keep(metric_rows(measure_matrix(latent, own, c("summaries", "volatility")), alpha),
         pop, "R2", "V")
    keep(metric_rows(measure_matrix(theta, own, c("summaries", "volatility")), alpha),
         pop, "R2", "theta")
    # R3: logit
    for (cc in LOGIT_C) {
      lg <- lapply(clip, function(x) lapply(x, logit_response, c = cc))
      keep(metric_rows(measure_matrix(lg, own, c("summaries", "rmssd")), alpha), pop, "R3",
           paste0("c", cc))
    }
    lt <- lapply(theta, function(x)
      lapply(x, function(th) qlogis((th - A_PARAM) / (K_PARAM - A_PARAM))))
    keep(metric_rows(measure_matrix(lt, own, c("summaries", "rmssd")), alpha),
         pop, "R3", "theta_ref")
    # R4: volatility
    keep(metric_rows(measure_matrix(resp, own, "volatility"), alpha), pop, "R4", "unbounded")
    keep(metric_rows(measure_matrix(clip, own, "volatility"), alpha), pop, "R4", "truncated")
    # R5: fixed sequences; session A is the same in both variants, so its fits are reused
    f5_same_A <- NULL
    for (v in names(fixed)) {
      dsg <- function(i, s) fixed[[v]][[s]]
      y5 <- lapply(responses_for(dsg), `[[`, "y")
      f5 <- if (v == "same") fit_matrix(y5, dsg, starts_i) else
        list(A = f5_same_A, B = fit_matrix(y5, dsg, starts_i, sessions = "B")$B)
      if (v == "same") f5_same_A <- f5$A
      m5 <- add_model(measure_matrix(y5, dsg, c("summaries", "volatility")), f5, "model")
      keep(bind_rows(metric_rows(m5, alpha), fit_rows(f5, "fit")), pop, "R5", v)
    }
  }
  list(rows = bind_rows(out),
       common = tibble(rep = r, D1 = design_string(common$D1), D2 = design_string(common$D2)))
}

run_stage <- function(reps, stage) {
  workers <- max(1, parallel::detectCores() - 1)
  old_plan <- future::plan(future::multisession, workers = workers)
  on.exit(future::plan(old_plan), add = TRUE)
  set.seed(SEED)
  res <- future_lapply(seq_len(reps), run_replication, stage = stage,
                       future.seed = TRUE, future.packages = c("tibble", "dplyr"))
  list(rows = bind_rows(lapply(res, `[[`, "rows")),
       common = bind_rows(lapply(res, `[[`, "common")))
}

summarise_reps <- function(d) {
  d %>%
    group_by(population, condition, variant, measure, metric) %>%
    summarise(mean = mean(value, na.rm = TRUE),
              mc_se = sd(value, na.rm = TRUE) / sqrt(sum(!is.na(value))),
              lo = quantile(value, 0.025, na.rm = TRUE),
              hi = quantile(value, 0.975, na.rm = TRUE),
              n = sum(!is.na(value)), .groups = "drop")
}

# ==== stage 1: R0 must reproduce the noise sweep at sigma = 5 ====
check_repro <- function(rows) {
  keys <- c("rep", "population", "measure", "metric")
  new <- rows %>% filter(condition == "R0") %>% select(all_of(keys), new = value)
  old <- readRDS(f_noise_repro)$reps %>%
    filter(sigma == SIGMA, starts == "oracle", rep %in% unique(new$rep)) %>%
    select(all_of(keys), old = value)
  m <- inner_join(old, new, by = keys)
  same <- (is.na(m$old) & is.na(m$new)) |
    (!is.na(m$old) & !is.na(m$new) & abs(m$old - m$new) <= REPRO_TOL)
  diffs <- abs(m$old - m$new)
  tibble(reps = length(unique(new$rep)), rows_stored = nrow(old), rows_new = nrow(new),
         rows_matched = nrow(m), stored_without_new = nrow(anti_join(old, new, by = keys)),
         new_without_stored = nrow(anti_join(new, old, by = keys)), values_differing = sum(!same),
         largest_difference = if (any(!is.na(diffs))) max(diffs, na.rm = TRUE) else NA_real_,
         pass = nrow(m) == nrow(old) && nrow(m) == nrow(new) && all(same))
}

stage_repro <- function(reps = N_REP, file = f_repro) {
  d <- run_stage(reps, "repro")
  saveRDS(d, file)                         # keep the simulations even if the check fails
  ck <- check_repro(d$rows)
  saveRDS(c(d, list(check = ck)), file)
  print(as.data.frame(ck), row.names = FALSE)
  if (!ck$pass) stop("reproduction check failed: report before running stage 2")
  message("reproduction check passed")
  invisible(ck)
}

# ==== stage 2: R1 to R5 ====
stage_full <- function() {
  rp <- readRDS(f_repro)
  if (!isTRUE(rp$check$pass)) stop("the reproduction check has not passed")
  d <- run_stage(N_REP, "full")
  if (!identical(d$common, rp$common)) stop("the replication streams differ from stage 1")
  rows <- bind_rows(rp$rows, d$rows) %>% arrange(population, condition, variant, rep)
  saveRDS(list(rows = rows, common = d$common), f_full)
  message("R0 to R5 saved: ", f_full)
}

# ==== stage 3: the four participants of Fig. 2 ====

# rebuilt by the deterministic enumeration and search of non_invertibility.R (the code is copied;
# only the global names A and K are A_PARAM and K_PARAM here)
fig2_participants <- function() {
  w0_fixed <- -1
  w1_fixed <- 4
  n_trials <- 20
  n_cs_plus <- 10
  TRUE_ALPHAS <- c(0.10, 0.25, 0.40, 0.55)
  simulate_trajectory <- function(design, alpha, w0 = w0_fixed, w1 = w1_fixed,
                                  A_ = A_PARAM, K_ = K_PARAM) {
    n <- nrow(design)
    v_plus  <- 0
    v_minus <- 0
    resp <- numeric(n)
    for (t in seq_len(n)) {
      g <- design$cs_plus[t] * v_plus + design$cs_minus[t] * v_minus
      resp[t] <- A_ + (K_ - A_) / (1 + exp(-(w0 + w1 * g)))
      if (design$cs_plus[t] == 1) {
        v_plus  <- v_plus  + alpha * (design$us_plus[t] - v_plus)
      }
      if (design$cs_minus[t] == 1) {
        v_minus <- v_minus + alpha * (-1 - v_minus)
      }
    }
    list(responses = resp)
  }
  behavioral_metrics <- function(responses, cs_plus_indicator) {
    csp <- responses[cs_plus_indicator == 1]
    nc <- length(csp)
    slope <- unname(coef(lm(csp ~ seq_len(nc)))[2])
    list(slope = slope, first_last = csp[nc] - csp[1], last_trial = csp[nc])
  }
  cs_plus_positions <- seq(1, n_trials, by = 2)
  make_design <- function(reinforced_cs_plus_idx) {
    cs_plus  <- as.numeric(seq_len(n_trials) %in% cs_plus_positions)
    cs_minus <- 1 - cs_plus
    us_plus  <- numeric(n_trials)
    us_plus[cs_plus_positions[reinforced_cs_plus_idx]] <- 1
    data.frame(cs_plus = cs_plus, cs_minus = cs_minus, us_plus = us_plus)
  }
  SCHEDULES <- as.matrix(expand.grid(replicate(n_cs_plus, c(FALSE, TRUE), simplify = FALSE)))
  summaries_for_alpha <- function(alpha) {
    out <- matrix(NA_real_, nrow = nrow(SCHEDULES), ncol = 3)
    colnames(out) <- c("slope", "first_last", "last_trial")
    for (i in seq_len(nrow(SCHEDULES))) {
      design <- make_design(SCHEDULES[i, ])
      sim <- simulate_trajectory(design, alpha)
      m <- behavioral_metrics(sim$responses, design$cs_plus)
      out[i, ] <- c(m$slope, m$first_last, m$last_trial)
    }
    out
  }
  SUMMARY_TABLES <- lapply(TRUE_ALPHAS, summaries_for_alpha)
  N_REINF_FIXED <- 7
  LAST_MIN  <- 45
  valid_idx_per_alpha <- lapply(seq_along(TRUE_ALPHAS), function(a_idx) {
    n_reinf <- rowSums(SCHEDULES)
    last_trial <- SUMMARY_TABLES[[a_idx]][, "last_trial"]
    which(n_reinf == N_REINF_FIXED & last_trial >= LAST_MIN)
  })
  score_target_constrained <- function(target, tables, valid_lists) {
    nearest <- list()
    for (a_idx in seq_along(tables)) {
      tbl <- tables[[a_idx]]
      valid <- valid_lists[[a_idx]]
      scale <- pmax(abs(target), 1e-6)
      diffs <- sweep(tbl[valid, , drop = FALSE], 2, target, FUN = "-")
      d <- rowSums(diffs^2 / matrix(scale^2, length(valid), 3, byrow = TRUE))
      k <- which.min(d)
      row_idx <- valid[k]
      nearest[[a_idx]] <- list(row = row_idx, summary = tbl[row_idx, ])
    }
    summ <- do.call(rbind, lapply(nearest, `[[`, "summary"))
    means <- colMeans(summ)
    spreads <- apply(summ, 2, function(x) (max(x) - min(x)) / max(abs(means), 1e-6))
    list(nearest = nearest, summaries = summ,
         score = max(abs(spreads)), spreads = spreads, means = means)
  }
  best <- list(score = Inf)
  for (a_idx in seq_along(TRUE_ALPHAS)) {
    tbl <- SUMMARY_TABLES[[a_idx]]
    for (i in valid_idx_per_alpha[[a_idx]]) {
      res <- score_target_constrained(tbl[i, ], SUMMARY_TABLES, valid_idx_per_alpha)
      if (res$score < best$score) {
        best <- res
      }
    }
  }
  lapply(seq_along(TRUE_ALPHAS), function(i) {
    schedule <- SCHEDULES[best$nearest[[i]]$row, ]
    design <- make_design(schedule)
    sim <- simulate_trajectory(design, TRUE_ALPHAS[i])
    m <- behavioral_metrics(sim$responses, design$cs_plus)
    list(id = paste0("P", i), true_alpha = TRUE_ALPHAS[i], schedule = schedule,
         n_reinforced = sum(schedule), design = design, responses = sim$responses,
         slope = m$slope, first_last = m$first_last, last_trial = m$last_trial)
  })
}

# the summaries of the four participants as non_invertibility.R prints them (4 significant digits)
FIG2_PRINTED <- rbind(slope = c(4.727, 4.753, 4.328, 4.663),
                      first_last = c(41.21, 41.49, 40.78, 40.98),
                      last_trial = c(68.11, 68.39, 67.68, 67.88))

check_fig2 <- function(P) {
  got <- rbind(slope = vapply(P, `[[`, numeric(1), "slope"),
               first_last = vapply(P, `[[`, numeric(1), "first_last"),
               last_trial = vapply(P, `[[`, numeric(1), "last_trial"))
  ok <- isTRUE(all.equal(unname(signif(got, 4)), unname(FIG2_PRINTED))) &&
    all(vapply(P, `[[`, numeric(1), "n_reinforced") == 7) &&
    max(apply(got, 1, function(x) diff(range(x)))) < 1
  if (!ok) stop("the rebuilt Fig. 2 participants differ from non_invertibility.R")
  invisible(got)
}

# the joint least-squares estimator of Fig. 2c, as in non_invertibility.R
recover_joint <- function(noisy_responses, design, A_ = A_PARAM, K_ = K_PARAM) {
  neg_ss <- function(par) {
    a <- par[1]; w0 <- par[2]; w1 <- par[3]
    n <- nrow(design); v_plus <- 0; v_minus <- 0; ss <- 0
    for (t in seq_len(n)) {
      g <- design$cs_plus[t] * v_plus + design$cs_minus[t] * v_minus
      theta <- A_ + (K_ - A_) / (1 + exp(-(w0 + w1 * g)))
      ss <- ss + (noisy_responses[t] - theta)^2
      if (design$cs_plus[t] == 1)
        v_plus <- v_plus + a * (design$us_plus[t] - v_plus)
      if (design$cs_minus[t] == 1)
        v_minus <- v_minus + a * (-1 - v_minus)
    }
    ss
  }
  starts <- list(c(0.3, -2, 3), c(0.5, -1, 4), c(0.7, 0, 5))
  best_val <- Inf; best_par <- starts[[1]]
  for (s in starts) {
    tryCatch({
      opt <- optim(s, neg_ss, method = "L-BFGS-B",
                   lower = c(0.01, -5, 0.5),
                   upper = c(0.99,  4, 15),
                   control = list(maxit = 500))
      if (opt$value < best_val) { best_val <- opt$value; best_par <- opt$par }
    }, error = function(e) NULL)
  }
  c(alpha = best_par[1], w0 = best_par[2], w1 = best_par[3])
}

p1p4_measures <- function(y, design) {
  csp <- y[design$cs_plus == 1]
  c(summaries(y, design)[c("slope", "first_to_last", "final_cs_plus")], volatility(csp),
    model = unname(recover_joint(y, design)["alpha"]))
}

stage_p1p4 <- function() {
  P <- fig2_participants()
  check_fig2(P)
  alphas <- vapply(P, `[[`, numeric(1), "true_alpha")
  stopifnot(!is.unsorted(alphas, strictly = TRUE))       # P1 to P4 in increasing learning rate
  noise_free <- t(vapply(P, function(p) p1p4_measures(p$responses, p$design), numeric(7)))
  set.seed(SEED_P1P4)
  z <- array(rnorm(N_TRIALS * length(P) * N_DRAWS_P1P4), dim = c(N_TRIALS, length(P), N_DRAWS_P1P4))
  draws <- lapply(seq_len(N_DRAWS_P1P4), function(d) t(vapply(seq_along(P), function(i)
    p1p4_measures(P[[i]]$responses + SIGMA * z[, i, d], P[[i]]$design), numeric(7))))
  ordering <- bind_rows(lapply(colnames(noise_free), function(k) {
    v <- vapply(draws, function(m) m[, k], numeric(length(P)))      # participant x draw
    tau <- apply(v, 2, function(x) cor(x, alphas, method = "kendall"))
    tibble(measure = k,
           share_correct_order = mean(apply(v, 2, function(x) all(diff(x) > 0))),
           share_reverse_order = mean(apply(v, 2, function(x) all(diff(x) < 0))),
           mean_tau = mean(tau), mc_se_tau = sd(tau) / sqrt(length(tau)),
           noise_free_tau = cor(noise_free[, k], alphas, method = "kendall"),
           noise_free_correct_order = all(diff(noise_free[, k]) > 0))
  }))
  saveRDS(list(participants = P, noise_free = noise_free, draws = draws, ordering = ordering,
               chance_exact_order = 1 / factorial(length(P))), f_p1p4)
  print(as.data.frame(ordering %>% mutate(across(where(is.numeric), ~ round(.x, 3)))),
        row.names = FALSE)
  print(round(noise_free, 4))
  invisible(ordering)
}

# ==== stage 4: summary table, LaTeX table and diagnostic figure ====
# shown in the LaTeX table: the responses as simulated, clipped (model fitted with the Gaussian
# likelihood) and logit-transformed (c = 0.5); the two shared-sequence variants; associative
# strength and the expected response without noise. The figure shows them in the four comparisons of
# FIG_BLOCKS. The censored fit, the other logit constants and logit(theta / 100) are in the summary
# table (r2_remedies_summary.csv) only.
FIG_CONDITIONS <- tribble(
  ~key, ~label,
  "base", "Responses as simulated",
  "clipped", "Clipped to 0–100",
  "logit", "Logit of clipped responses",
  "same", "Shared sequence, repeated at retest",
  "new", "Shared sequence, new at retest",
  "V", "Associative strength, no noise",
  "theta", "Expected response, no noise")
MEASURE_LABELS <- c(slope = "Slope", first_to_last = "First-to-last change",
                    final_cs_plus = "Final CS+ response", differential = "CS+ minus CS−",
                    mean_response = "Mean response", rmssd = "RMSSD",
                    loess_sd = "Loess residual SD",
                    loess_mad = "Loess residual MAD", model = "Model-based")

# the condition, variant and measure behind each shown cell (NULL where the measure was not
# computed)
condition_source <- function(key, measure) {
  vol <- measure %in% MEASURE_GROUPS$volatility
  switch(key,
    base = if (vol) c("R4", "unbounded", measure) else c("R0", "unbounded", measure),
    clipped = if (vol) c("R4", "truncated", measure) else
      c("R1", "truncated", if (measure == "model") "model_gaussian" else measure),
    logit = if (measure %in% c(MEASURE_GROUPS$summaries, "rmssd"))
      c("R3", "c0.5", measure) else NULL,
    same = c("R5", "same", measure),
    new = c("R5", "different", measure),
    V = if (measure != "model") c("R2", "V", measure) else NULL,
    theta = if (measure != "model") c("R2", "theta", measure) else NULL)
}

shown_values <- function(s) {
  grid <- expand.grid(key = FIG_CONDITIONS$key, measure = names(MEASURE_LABELS),
                      stringsAsFactors = FALSE)
  bind_rows(lapply(seq_len(nrow(grid)), function(j) {
    src <- condition_source(grid$key[j], grid$measure[j])
    if (is.null(src)) return(NULL)
    s %>% filter(condition == src[1], variant == src[2], measure == src[3],
                 metric %in% c("icc", "r2")) %>%
      mutate(key = grid$key[j], measure = grid$measure[j])
  }))
}

# the rows of the LaTeX table, written to results/
write_table_rows <- function(v, file) {
  pops <- c(primary = "Learning rate only", secondary = "Response traits vary")
  blocks <- c(icc = "Test--retest reliability (ICC)",
              r2 = "Squared correlation with the true learning rate ($R^2$)")
  tex_label <- c(slope = "Slope", first_to_last = "First-to-last change",
                 final_cs_plus = "Final CS$+$ response", differential = "Differential",
                 mean_response = "Mean response", rmssd = "RMSSD", loess_sd = "Loess residual SD",
                 loess_mad = "Loess residual MAD", model = "Model-based")
  fmt <- function(x) {
    if (is.na(x)) return("--")
    x <- round(x, 2)
    if (x == 0) x <- 0
    sub("^-", "$-$", sprintf("%.2f", x))
  }
  out <- character(0)
  for (met in names(blocks)) {
    out <- c(out, if (met == "r2") "\\midrule",
             sprintf("\\multicolumn{%d}{l}{\\textit{%s}} \\\\", 2 + nrow(FIG_CONDITIONS),
                     blocks[[met]]))
    for (p in names(pops)) {
      if (p == "secondary") out <- c(out, "\\addlinespace")
      for (k in seq_along(tex_label)) {
        m <- names(tex_label)[k]
        vals <- vapply(FIG_CONDITIONS$key, function(key) {
          x <- v$mean[v$population == p & v$metric == met & v$key == key & v$measure == m]
          fmt(if (length(x)) x else NA)
        }, character(1))
        out <- c(out, paste0(if (k == 1) pops[[p]] else "", " & ", tex_label[[k]], " & ",
                             paste(vals, collapse = " & "), " \\\\"))
      }
    }
  }
  writeLines(out, file)
}

# The figure shows four comparisons, in the order of the SI text. In each block black is the
# reference (the responses as simulated; in b the clipped responses that the logit transforms),
# blue the change under test and grey a further variant (in c the model-based estimate, for
# comparison).
CORE <- MEASURE_GROUPS$summaries[1:3]
fig_block <- function(block, keys, labels, measures = CORE) {
  tibble(block = block, key = keys, label = labels,
         role = c("reference", "change", "variant")[seq_along(keys)]) %>%
    crossing(measure = measures)
}
FIG_BLOCKS <- bind_rows(
  fig_block("a", c("base", "V", "theta"),
            c("Responses as simulated", "Associative strength, no noise",
              "Expected response, no noise")),
  fig_block("b", c("clipped", "logit"), c("Clipped responses", "Logit of clipped responses"),
            measures = c(CORE, "differential", "mean_response")),
  tibble(block = "c", key = "base", measure = c(CORE, MEASURE_GROUPS$volatility, "model"),
         role = rep(c("reference", "change", "variant"), c(3, 3, 1)),
         label = rep(c("Summaries", "Volatility measures", "Model-based estimate"), c(3, 3, 1))),
  fig_block("d", c("base", "same", "new"),
            c("New sequence for each participant and session",
              "Shared sequence, repeated at retest", "Shared sequence, new at retest")))
BLOCK_TITLES <- c(a = "Without the response function or noise", b = "Logit transformation",
                  c = "Volatility measures", d = "Shared trial sequence")
POPULATIONS <- c(primary = "Only learning rates differ",
                 secondary = "Learning rates and response traits differ")
METRICS <- c(icc = "Test–retest reliability (ICC)",
             r2 = "Squared correlation with\ntrue learning rate (R²)")
ROLE_COLOURS <- c(reference = "black", change = "#0072B2", variant = "grey60")
# the figure is drawn at the SI text width (505.7 pt), so these sizes are the printed sizes
FIGURE_THEME <- theme_bw(base_size = 7) +
  theme(axis.text = element_text(size = 6.5, colour = "black"),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = "grey70"),
        strip.text = element_text(size = 7),
        plot.title = element_text(size = 7.5, face = "bold", margin = margin(b = 3, l = 10)),
        plot.title.position = "plot",
        plot.tag = element_text(size = 9, face = "bold"),
        plot.tag.position = c(0, 1),
        plot.tag.location = "plot",
        legend.position = "top",
        legend.justification = "left",
        legend.text = element_text(size = 6.5),
        legend.key.size = unit(8, "pt"),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(2, "pt"),
        plot.margin = margin(4, 4, 2, 2))

# one block for one population: the measures (rows) against ICC and R2 (columns); the
# right-hand population shares the rows of the left-hand one and so needs no labels or key
block_plot <- function(d, block, left, top) {
  key <- distinct(d, role, label) %>% arrange(role)
  dodge <- position_dodge(width = 0.75, orientation = "y", reverse = TRUE)
  p <- ggplot(d, aes(mean, measure, colour = role)) +
    geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.3) +
    geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.4, position = dodge) +
    geom_point(size = 1.1, position = dodge) +
    facet_grid(. ~ metric) +
    scale_colour_manual(values = ROLE_COLOURS, breaks = key$role, labels = key$label,
                        name = NULL) +
    scale_x_continuous(limits = c(-0.32, 1), breaks = c(0, 0.5, 1),
                       labels = c("0", "0.5", "1")) +
    labs(x = NULL, y = NULL) +
    FIGURE_THEME
  if (left) {
    p <- p +
      labs(title = BLOCK_TITLES[[block]], tag = block) +
      theme(plot.margin = margin(4, 12, 2, 2))
  } else {
    p <- p +
      labs(title = " ") +
      theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
            legend.position = "none")
  }
  if (!top) p <- p + theme(strip.text = element_blank(), strip.background = element_blank())
  p
}

# a population name over its two columns, with a rule as wide as its panels
population_header <- function(population) {
  ggplot() +
    annotate("segment", x = 0, xend = 1, y = 0, yend = 0, colour = "grey60", linewidth = 0.3) +
    scale_x_continuous(expand = c(0, 0)) +
    labs(title = POPULATIONS[[population]]) +
    theme_void() +
    theme(plot.title = element_text(size = 7.5, face = "bold", hjust = 0.5),
          plot.title.position = "panel",
          plot.margin = margin(0, if (population == "primary") 12 else 4, 0, 2))
}

diagnostic_figure <- function(v) {
  d <- FIG_BLOCKS %>%
    inner_join(v, by = c("key", "measure"), relationship = "many-to-many") %>%
    mutate(measure = factor(MEASURE_LABELS[measure], levels = rev(MEASURE_LABELS)),
           role = factor(role, levels = names(ROLE_COLOURS)),
           metric = factor(METRICS[metric], levels = METRICS))
  plots <- lapply(names(POPULATIONS), population_header)
  for (block in names(BLOCK_TITLES)) {
    for (population in names(POPULATIONS)) {
      plots[[length(plots) + 1]] <- block_plot(d[d$block == block & d$population == population, ],
                                               block, left = population == "primary",
                                               top = block == "a")
    }
  }
  # each block is as tall as its rows of measures, plus its title and key (and the strips in a)
  rows <- vapply(names(BLOCK_TITLES), function(b) n_distinct(d$measure[d$block == b]), numeric(1))
  wrap_plots(plots, ncol = 2, byrow = TRUE,
             heights = unit(c(12, rows + c(2.2, 1.4, 1.4, 1.4)), c("pt", rep("null", 4))))
}

stage_figure <- function() {
  d <- readRDS(f_full)$rows
  s <- summarise_reps(d)
  write_csv(s, f_summary)
  v <- shown_values(s)
  write_table_rows(v, file.path(res_dir, "r2_remedies_table_rows.tex"))
  fig <- diagnostic_figure(v)
  ggsave(file.path(fig_dir, "si_r2_remedies.pdf"), fig, width = 505.7 / 72, height = 7.1,
         bg = "white", device = cairo_pdf, units = "in")
  ggsave(file.path(fig_dir, "si_r2_remedies.png"), fig, width = 505.7 / 72, height = 7.1,
         bg = "white", dpi = 300, units = "in")
  message("summary table, LaTeX table and diagnostic figure saved")
}

# ==== smoke tests ====
stage_test <- function() {
  # the loess smoother matrix against direct loess() calls
  set.seed(1)
  x <- seq_len(N_TRIALS / 2)
  ys <- c(list(c(10, 30, 45, 60, 62, 70, 68, 75, 80, 79)),
          replicate(200, rnorm(N_TRIALS / 2, 50, 20), simplify = FALSE))
  dmax <- max(vapply(ys, function(y) {
    direct <- residuals(loess(y ~ x, span = LOESS_SPAN, degree = LOESS_DEGREE,
                              control = loess.control(surface = "direct")))
    max(abs(unname(direct) - (y - drop(LOESS_L %*% y))))
  }, numeric(1)))
  message(sprintf("loess smoother matrix vs loess(): largest difference in residuals %.1e", dmax))
  stopifnot(dmax < 1e-10)
  # the Fig. 2 participants
  P <- fig2_participants()
  print(round(check_fig2(P), 3))
  # one replication of each stage, timed
  set.seed(SEED)
  for (st in c("repro", "full")) {
    tm <- system.time(d <- run_replication(1, st))
    message(sprintf("one replication, stage %s: %.0f s, %d rows", st, tm[["elapsed"]],
                    nrow(d$rows)))
  }
  print(as.data.frame(d$rows %>% filter(metric %in% c("icc", "r2")) %>%
    select(population, condition, variant, measure, metric, value) %>%
    pivot_wider(names_from = metric, values_from = value) %>%
    mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
}

# ==== main ====
args <- commandArgs(trailingOnly = TRUE)
stage <- if (length(args)) args[1] else "all"
if (stage == "test") stage_test()
if (stage == "testcheck") stage_repro(reps = 4, file = file.path(tempdir(), "r2_repro_test.rds"))
cached <- function(f) stage == "all" && file.exists(f) && { message("cached, skipped: ", f); TRUE }
if (stage == "repro" || (stage == "all" && !cached(f_repro))) stage_repro()
if (stage == "full" || (stage == "all" && !cached(f_full))) stage_full()
if (stage == "p1p4" || (stage == "all" && !cached(f_p1p4))) stage_p1p4()
if (stage %in% c("figure", "all")) stage_figure()
