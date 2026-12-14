# Noise sensitivity (SI Table S1): test-retest reliability and learning-rate recovery
# as the observation-noise SD varies from 0 to 20, with everything else as in Fig. 3 (condition C1:
# 20 trials, 80% reinforcement, a new random order for each participant and session).
#
# Stages, each cached in results/:
#   repro   sigma = 5 only; checks against the Fig. 3 and Fig. 4 caches with criteria fixed in
#           advance
#   full    the other sigma levels (same replication streams, so repro supplies sigma = 5)
#   starts  the first 20 replications at sigma = 0, 5, 20 refitted with random starting values
#   figure  the values of SI Table S1 (noise_sensitivity_summary.csv) and a diagnostic figure
# Run from inside analysis/:  Rscript noise_sensitivity.R [repro|full|starts|figure|all]

library(tidyverse)
library(future.apply)

res_dir <- file.path(dirname(getwd()), "results")
fig_dir <- file.path(dirname(getwd()), "figures")

# ==== settings ====
SIGMAS <- c(0, 1.25, 2.5, 5, 10, 20)
SIGMAS_STARTS <- c(0, 5, 20)
N_PART <- 200
N_REP <- 200
N_REP_STARTS <- 20
N_TRIALS <- 20
N_SHOCKS <- 8                 # 8 of the 10 CS+ trials reinforced (80%)
A_PARAM <- 0
K_PARAM <- 100
SEQUENCE <- "rerandomized"    # a new order for each participant and session (Fig. 3, C1)
SEED <- 20261110
LOWER <- c(0.01, -5, 0.5)
UPPER <- c(0.99, 4, 15)

f_repro <- file.path(res_dir, "noise_sensitivity_repro.rds")
f_full <- file.path(res_dir, "noise_sensitivity_results.rds")
f_starts <- file.path(res_dir, "noise_sensitivity_starts.rds")

# ==== functions copied from reliability_paradox.R and decomposition.R ====

# ICC(2,1), as in reliability_paradox.R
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

# one session with a random order and random reinforcement, as make_one_design in
# reliability_paradox.R does with n_shocks
make_random_session <- function(n_trials = N_TRIALS, n_shocks = N_SHOCKS) {
  cs_sequence <- sample(rep(c(1, 0), each = n_trials / 2))
  cs_plus_idx <- which(cs_sequence == 1)
  us <- rep(0, n_trials)
  us[sample(cs_plus_idx, n_shocks)] <- 1
  data.frame(cs_plus = cs_sequence, cs_minus = 1 - cs_sequence, us_plus = us)
}

# only re-randomized trial orders are simulated here
draw_designs <- function(n_part, sequence = SEQUENCE) {
  if (sequence != "rerandomized") {
    stop("only re-randomized trial orders are implemented")
  }
  lapply(seq_len(n_part), function(i) list(A = make_random_session(), B = make_random_session()))
}

# the expected response theta on each trial (simulate_conditioning_session in reliability_paradox.R
# without the noise), so that responses at every sigma are theta + sigma * z (common random numbers)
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

# the five summaries, as calculate_behavioral_metrics (reliability_paradox.R) and
# compute_all_summaries (decomposition.R); the slope is the least-squares slope, as coef(lm(...))[2]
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

# the free estimator (recover_alpha_free_session in reliability_paradox.R), with the starting
# points as an argument and fit diagnostics returned alongside the estimate
fit_free <- function(responses, design, sigma_fit, starts) {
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
      total_ll <- total_ll + dnorm(responses[t], theta, sigma_fit, log = TRUE)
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

# ==== one replication ====
# all draws come first and in the same order, whatever sigmas or starts are requested, so every
# stage sees the same participants, orders and noise in replication r
run_replication <- function(r, sigmas, starts_mode = "oracle") {
  alpha <- runif(N_PART, 0.05, 0.95)
  w0_sec <- pmin(pmax(rnorm(N_PART, -1, 1.5), -5), 4)
  w1_sec <- runif(N_PART, 2, 8)
  designs <- draw_designs(N_PART)
  z <- lapply(seq_len(N_PART), function(i) list(A = rnorm(N_TRIALS), B = rnorm(N_TRIALS)))
  random_starts <- if (starts_mode == "random") {
    lapply(seq_len(N_PART), function(i) lapply(c("A", "B"), function(s) lapply(1:3, function(k)
      c(runif(1, 0.05, 0.95), runif(1, -4.5, 3.5), runif(1, 1, 14)))))
  } else NULL

  pops <- list(primary = list(w0 = rep(-1, N_PART), w1 = rep(4, N_PART)),
               secondary = list(w0 = w0_sec, w1 = w1_sec))
  out <- list()
  for (pop in names(pops)) {
    w0 <- pops[[pop]]$w0
    w1 <- pops[[pop]]$w1
    theta <- lapply(seq_len(N_PART), function(i) list(
      A = expected_responses(designs[[i]]$A, alpha[i], w0[i], w1[i]),
      B = expected_responses(designs[[i]]$B, alpha[i], w0[i], w1[i])))
    for (sigma in sigmas) {
      sigma_fit <- if (sigma > 0) sigma else 1
      summ <- list(A = NULL, B = NULL)
      fits <- list(A = NULL, B = NULL)
      oob <- 0
      for (s in c("A", "B")) {
        resp <- lapply(seq_len(N_PART), function(i) theta[[i]][[s]] + sigma * z[[i]][[s]])
        oob <- oob + sum(vapply(resp, function(y) sum(y < 0 | y > 100), numeric(1)))
        summ[[s]] <- t(vapply(seq_len(N_PART), function(i) summaries(resp[[i]], designs[[i]][[s]]),
                              numeric(5)))
        fits[[s]] <- t(vapply(seq_len(N_PART), function(i) {
          starts <- if (starts_mode == "oracle") {
            list(c(0.3, w0[i], w1[i]), c(0.5, 0, 5), c(0.7, -2, 3))
          } else random_starts[[i]][[match(s, c("A", "B"))]]
          fit_free(resp[[i]], designs[[i]][[s]], sigma_fit, starts)
        }, numeric(4)))
      }
      measures <- c(colnames(summ$A), "model")
      vals <- function(s, m) if (m == "model") fits[[s]][, "alpha"] else summ[[s]][, m]
      rows <- lapply(measures, function(m) {
        a <- vals("A", m)
        b <- vals("B", m)
        r_a <- suppressWarnings(cor(alpha, a, use = "complete.obs"))
        r_b <- suppressWarnings(cor(alpha, b, use = "complete.obs"))
        tibble(measure = m,
               metric = c("icc", "r2", "abs_r"),
               value = c(icc_2_1(a, b), mean(c(r_a^2, r_b^2)), mean(abs(c(r_a, r_b)))))
      })
      f_all <- rbind(fits$A, fits$B)
      diag_rows <- tibble(measure = "fit",
                          metric = c("failed", "not_converged", "at_bound", "starts_disagree",
                                     "out_of_bounds"),
                          value = c(mean(is.na(f_all[, "alpha"])),
                                    mean(f_all[, "converged"] == 0),
                                    mean(f_all[, "at_bound"] == 1, na.rm = TRUE),
                                    mean(f_all[, "start_spread"] > 0.05, na.rm = TRUE),
                                    oob / (2 * N_PART * N_TRIALS)))
      out[[length(out) + 1]] <- bind_rows(rows, diag_rows) %>%
        mutate(rep = r, population = pop, sigma = sigma, starts = starts_mode, .before = 1)
    }
  }
  bind_rows(out)
}

run_stage <- function(reps, sigmas, starts_mode = "oracle") {
  workers <- max(1, parallel::detectCores() - 1)
  old_plan <- future::plan(future::multisession, workers = workers)
  on.exit(future::plan(old_plan), add = TRUE)
  set.seed(SEED)
  res <- future_lapply(seq_len(reps), run_replication, sigmas = sigmas, starts_mode = starts_mode,
                       future.seed = TRUE, future.packages = c("tibble", "dplyr"))
  bind_rows(res)
}

summarise_reps <- function(d) {
  d %>%
    group_by(starts, population, sigma, measure, metric) %>%
    summarise(mean = mean(value, na.rm = TRUE),
              mc_se = sd(value, na.rm = TRUE) / sqrt(sum(!is.na(value))),
              lo = quantile(value, 0.025, na.rm = TRUE),
              hi = quantile(value, 0.975, na.rm = TRUE),
              n = sum(!is.na(value)), .groups = "drop")
}

# ==== stage 1: reproduction at sigma = 5 ====
check_repro <- function(d) {
  s <- summarise_reps(d)
  # primary population: Fig. 3 cache, C1, 20 trials (values of all 200 replications stored)
  load(file.path(res_dir, "pure_simulation_results.RData"))
  orig <- all_bootstrap_results[["20trials_random_sequences"]]$correlations
  map_p <- c(model = "alpha_free_trt", slope = "slope", first_to_last = "delta_first_last",
             final_cs_plus = "last_trial")
  chk_p <- map_dfr(names(map_p), function(m) {
    nw <- s %>% filter(population == "primary", measure == m, metric == "icc")
    o <- orig[, map_p[[m]]]
    o_mean <- mean(o, na.rm = TRUE)
    o_se <- sd(o, na.rm = TRUE) / sqrt(sum(!is.na(o)))
    tol <- 3 * sqrt(nw$mc_se^2 + o_se^2)
    tibble(population = "primary", measure = m, metric = "icc", original = o_mean,
           new_mean = nw$mean, difference = nw$mean - o_mean,
           criterion = sprintf("|difference| <= %.4f (3 combined MC SE)", tol),
           pass = abs(nw$mean - o_mean) <= tol)
  })
  # secondary population: Fig. 4 cache (one fixed sample of 300 participants; means only)
  nui <- readRDS(file.path(res_dir, "nuisance_decomposition_results.rds"))
  map_s <- c(slope = "slope", first_to_last = "delta_fl", final_cs_plus = "last_trial",
             differential = "diff_score", mean_response = "mean_all")
  chk_s <- map_dfr(names(map_s), function(m) {
    map_dfr(c("icc", "abs_r"), function(met) {
      o <- if (met == "icc") nui$icc[[map_s[[m]]]] else nui$alpha_sens[[map_s[[m]]]]
      nw <- s %>% filter(population == "secondary", measure == m, metric == met)
      tibble(population = "secondary", measure = m, metric = met, original = o,
             new_mean = nw$mean, difference = nw$mean - o,
             criterion = sprintf("original inside [%.3f, %.3f] (replication interval)",
                                 nw$lo, nw$hi),
             pass = o >= nw$lo & o <= nw$hi)
    })
  })
  list(summary = s, checks = bind_rows(chk_p, chk_s))
}

stage_repro <- function(reps = N_REP, file = f_repro) {
  d <- run_stage(reps, 5)
  saveRDS(list(reps = d), file)             # keep the simulations even if a later step fails
  ck <- check_repro(d)
  saveRDS(list(reps = d, summary = ck$summary, checks = ck$checks), file)
  write_csv(ck$checks, sub("\\.rds$", ".csv", file))
  print(as.data.frame(ck$checks %>% mutate(across(where(is.numeric), ~ round(.x, 4)))),
        row.names = FALSE)
  diag <- ck$summary %>% filter(measure == "fit") %>% select(population, metric, mean)
  print(as.data.frame(diag %>% mutate(mean = round(mean, 4))), row.names = FALSE)
  if (!all(ck$checks$pass)) stop("reproduction check failed: report before running the full sweep")
  message("reproduction check passed")
  invisible(ck$checks)
}

# ==== stage 2: the full sweep ====
stage_full <- function() {
  rp <- readRDS(f_repro)
  if (!all(rp$checks$pass)) stop("the reproduction check has not passed")
  d <- run_stage(N_REP, setdiff(SIGMAS, 5))
  d <- bind_rows(rp$reps, d) %>% arrange(population, sigma, rep)
  saveRDS(d, f_full)
  message("full sweep saved: ", f_full)
}

# ==== stage 3: robustness to the starting values ====
stage_starts <- function() {
  d_rand <- run_stage(N_REP_STARTS, SIGMAS_STARTS, starts_mode = "random")
  main <- readRDS(f_full) %>% filter(rep <= N_REP_STARTS, sigma %in% SIGMAS_STARTS)
  cmp <- main %>%
    filter(measure == "model", metric %in% c("icc", "r2")) %>%
    select(rep, population, sigma, metric, oracle = value) %>%
    inner_join(d_rand %>% filter(measure == "model", metric %in% c("icc", "r2")) %>%
                 select(rep, population, sigma, metric, random = value),
               by = c("rep", "population", "sigma", "metric")) %>%
    group_by(population, sigma, metric) %>%
    summarise(mean_oracle = mean(oracle), mean_random = mean(random),
              mean_diff = mean(oracle - random), se_diff = sd(oracle - random) / sqrt(n()),
              .groups = "drop") %>%
    mutate(no_dependence = abs(mean_diff) <= 0.01)
  saveRDS(list(reps = d_rand, comparison = cmp), f_starts)
  print(as.data.frame(cmp %>% mutate(across(where(is.numeric), ~ round(.x, 4)))), row.names = FALSE)
  invisible(cmp)
}

# ==== summary table and diagnostic figure ====
stage_figure <- function() {
  d <- readRDS(f_full)
  s <- summarise_reps(d) %>% filter(starts == "oracle")
  write_csv(s, file.path(res_dir, "noise_sensitivity_summary.csv"))
  labels <- c(model = "Model-based", slope = "Slope", first_to_last = "First-to-last change",
              final_cs_plus = "Final CS+ response", differential = "CS+ minus CS−",
              mean_response = "Mean response")
  cols <- c("Model-based" = "#1B7837", "Slope" = "#D62728", "First-to-last change" = "#E6550D",
            "Final CS+ response" = "#756BB1", "CS+ minus CS−" = "#2171B5",
            "Mean response" = "#525252")
  shown <- list(primary = c("model", "slope", "first_to_last", "final_cs_plus"),
                secondary = c("model", "slope", "first_to_last", "final_cs_plus", "differential",
                              "mean_response"))
  p_df <- s %>%
    filter(metric %in% c("icc", "r2"),
           (population == "primary" & measure %in% shown$primary) |
             (population == "secondary" & measure %in% shown$secondary)) %>%
    mutate(measure = factor(labels[measure], levels = labels),
           population = factor(population, levels = c("primary", "secondary"),
                                labels = c("Only learning rates differ",
                                           "Learning rates and response traits differ")),
           metric = factor(metric, levels = c("icc", "r2"),
                           labels = c("Test–retest reliability (ICC)",
                                      "Squared correlation with true learning rate (R²)")))
  fig <- ggplot(p_df, aes(sigma, mean, colour = measure, fill = measure)) +
    geom_vline(xintercept = 5, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.4) +
    facet_grid(population ~ metric) +
    scale_colour_manual(values = cols, name = NULL) +
    scale_fill_manual(values = cols, guide = "none") +
    # all six levels are plotted; labels only where they do not overlap
    scale_x_continuous(breaks = c(0, 5, 10, 20)) +
    coord_cartesian(ylim = c(min(0, min(p_df$lo)), 1)) +
    labs(x = "Observation noise (SD, points on the 0–100 response scale)", y = NULL) +
    theme_bw(base_size = 10) +
    theme(legend.position = "bottom", legend.key.width = unit(0.6, "cm"),
          legend.text = element_text(size = 8), panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "grey95"))
  ggsave(file.path(fig_dir, "si_noise_sensitivity.pdf"), fig, width = 7, height = 6.2, bg = "white",
         device = cairo_pdf, units = "in")
  ggsave(file.path(fig_dir, "si_noise_sensitivity.png"), fig, width = 7, height = 6.2, bg = "white",
         dpi = 300, units = "in")
  message("figure saved")
}

# ==== smoke test: one replication at sigma = 0 and 5, timed ====
stage_test <- function() {
  set.seed(SEED)
  tm <- system.time(d <- run_replication(1, c(0, 5)))
  message(sprintf("one replication, two sigma levels, two populations: %.0f s", tm[["elapsed"]]))
  print(as.data.frame(d %>% filter(metric %in% c("icc", "r2") | measure == "fit") %>%
    select(population, sigma, measure, metric, value) %>% mutate(value = round(value, 3))),
    row.names = FALSE)
}

# ==== main ====
args <- commandArgs(trailingOnly = TRUE)
stage <- if (length(args)) args[1] else "all"
if (stage == "test") stage_test()
if (stage == "testcheck") try(stage_repro(reps = 4, file = file.path(tempdir(), "repro_test.rds")))
cached <- function(f) stage == "all" && file.exists(f) && { message("cached, skipped: ", f); TRUE }
if (stage == "repro" || (stage == "all" && !cached(f_repro))) stage_repro()
if (stage == "full" || (stage == "all" && !cached(f_full))) stage_full()
if (stage == "starts" || (stage == "all" && !cached(f_starts))) stage_starts()
if (stage %in% c("figure", "all")) stage_figure()
