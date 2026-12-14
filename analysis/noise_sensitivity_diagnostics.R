# Diagnostics for the noise-sensitivity sweep (noise_sensitivity.R), reported in the SI:
#  (1) every sigma = 0 fit in all 200 replications: is a fit flagged "not converged" still accurate?
#  (2) sigma > 0, replications 1-20: does restarting a flagged fit from its end point move alpha?
#  (3) out-of-range responses at every sigma, by cue type and direction, all 200 replications.
# Reproduces the main run's draws (same seed, same draw order) and checks them against the stored
# shares. Run from inside analysis/ after noise_sensitivity.R full:
#   Rscript noise_sensitivity_diagnostics.R
# about 45 minutes on 9 cores; skipped when the cache exists.
suppressPackageStartupMessages({library(tidyverse); library(future.apply)})
ex <- parse("noise_sensitivity.R")
first <- vapply(ex, function(e) deparse(e)[1], "")
for (e in ex[!grepl("^(if \\(stage|args <-|stage <-)", first)]) eval(e, globalenv())
out_file <- file.path(res_dir, "noise_sensitivity_diagnostics.rds")

make_nll <- function(responses, design, sigma_fit) function(params) {
  alpha <- params[1]; w0 <- params[2]; w1 <- params[3]
  v_plus <- 0; v_minus <- 0; total_ll <- 0
  for (t in seq_len(nrow(design))) {
    g <- design$cs_plus[t] * v_plus + design$cs_minus[t] * v_minus
    theta <- A_PARAM + (K_PARAM - A_PARAM) / (1 + exp(-(w0 + w1 * g)))
    total_ll <- total_ll + dnorm(responses[t], theta, sigma_fit, log = TRUE)
    if (design$cs_plus[t] == 1) v_plus <- v_plus + alpha * (design$us_plus[t] - v_plus)
    if (design$cs_minus[t] == 1) v_minus <- v_minus + alpha * (-1 - v_minus)
  }
  -total_ll
}
# same as fit_free (tryCatch, Filter, best of three); a flagged fit is restarted once from its end
# point
fit_rec <- function(responses, design, sigma_fit, starts) {
  nll <- make_nll(responses, design, sigma_fit)
  sols <- lapply(starts, function(s) tryCatch(
    optim(s, nll, method = "L-BFGS-B", lower = LOWER, upper = UPPER), error = function(e) NULL))
  sols <- Filter(function(s) !is.null(s) && is.finite(s$value), sols)
  if (length(sols) == 0) return(c(alpha_hat = NA, code = -1, value = NA, alpha_re = NA,
                                  code_re = NA, value_re = NA))
  b <- sols[[which.min(vapply(sols, function(s) s$value, 0))]]
  re <- if (b$convergence != 0) optim(b$par, nll, method = "L-BFGS-B", lower = LOWER,
                                      upper = UPPER) else NULL
  c(alpha_hat = b$par[1], code = b$convergence, value = b$value,
    alpha_re = if (is.null(re)) NA else re$par[1],
    code_re = if (is.null(re)) NA else re$convergence,
    value_re = if (is.null(re)) NA else re$value)
}

diag_rep <- function(r) {
  alpha <- runif(N_PART, 0.05, 0.95)
  w0_sec <- pmin(pmax(rnorm(N_PART, -1, 1.5), -5), 4)
  w1_sec <- runif(N_PART, 2, 8)
  designs <- draw_designs(N_PART)
  z <- lapply(seq_len(N_PART), function(i) list(A = rnorm(N_TRIALS), B = rnorm(N_TRIALS)))
  pops <- list(primary = list(w0 = rep(-1, N_PART), w1 = rep(4, N_PART)),
               secondary = list(w0 = w0_sec, w1 = w1_sec))
  fit_sigmas <- if (r <= 20) SIGMAS else 0
  fits <- list(); oob <- list()
  for (pop in names(pops)) {
    w0 <- pops[[pop]]$w0; w1 <- pops[[pop]]$w1
    theta <- lapply(seq_len(N_PART), function(i) list(
      A = expected_responses(designs[[i]]$A, alpha[i], w0[i], w1[i]),
      B = expected_responses(designs[[i]]$B, alpha[i], w0[i], w1[i])))
    for (sigma in SIGMAS) {
      sf <- if (sigma > 0) sigma else 1
      cnt <- c(csp_below = 0, csp_above = 0, csm_below = 0, csm_above = 0)
      for (s in c("A", "B")) {
        resp <- lapply(seq_len(N_PART), function(i) theta[[i]][[s]] + sigma * z[[i]][[s]])
        for (i in seq_len(N_PART)) {
          y <- resp[[i]]; csp <- designs[[i]][[s]]$cs_plus == 1
          cnt <- cnt + c(sum(y[csp] < 0), sum(y[csp] > 100), sum(y[!csp] < 0), sum(y[!csp] > 100))
        }
        if (sigma %in% fit_sigmas) {
          f <- t(vapply(seq_len(N_PART), function(i) fit_rec(resp[[i]], designs[[i]][[s]], sf,
                 list(c(0.3, w0[i], w1[i]), c(0.5, 0, 5), c(0.7, -2, 3))), numeric(6)))
          fits[[length(fits) + 1]] <- as_tibble(f) %>%
            mutate(rep = r, pop = pop, sigma = sigma, session = s, i = seq_len(N_PART),
                   alpha = alpha, .before = 1)
        }
      }
      oob[[length(oob) + 1]] <- tibble(rep = r, pop = pop, sigma = sigma, !!!as.list(cnt),
                                       n = 2 * N_PART * N_TRIALS)
    }
  }
  list(fits = bind_rows(fits), oob = bind_rows(oob))
}

if (file.exists(out_file)) {
  message("cached: ", out_file)
  dg <- readRDS(out_file); fits <- dg$fits; oob <- dg$oob
} else {
  future::plan(future::multisession, workers = max(1, parallel::detectCores() - 1))
  set.seed(SEED)
  t0 <- Sys.time()
  res <- future_lapply(seq_len(N_REP), diag_rep, future.seed = TRUE,
                       future.packages = c("tibble", "dplyr"))
  fits <- bind_rows(lapply(res, `[[`, "fits")); oob <- bind_rows(lapply(res, `[[`, "oob"))
  saveRDS(list(fits = fits, oob = oob), out_file)
  message("elapsed: ", format(Sys.time() - t0))
}

stored <- readRDS(file.path(res_dir, "noise_sensitivity_results.rds")) %>% filter(measure == "fit")
nc <- fits %>% group_by(rep, pop, sigma) %>% summarise(nc = mean(code != 0), .groups = "drop") %>%
  inner_join(stored %>% filter(metric == "not_converged") %>%
               select(rep, pop = population, sigma, stored = value),
             by = c("rep", "pop", "sigma"))
ob <- oob %>% mutate(share = (csp_below + csp_above + csm_below + csm_above) / n) %>%
  inner_join(stored %>% filter(metric == "out_of_bounds") %>%
               select(rep, pop = population, sigma, stored = value),
             by = c("rep", "pop", "sigma"))
cat("identity with the main run: not-converged shares, cells", nrow(nc), "max diff",
    max(abs(nc$nc - nc$stored)),
    "| out-of-range shares, cells", nrow(ob), "max diff", max(abs(ob$share - ob$stored)), "\n")

cat("\n(1) sigma = 0, all replications: flagged vs unflagged fits\n")
print(as.data.frame(fits %>% filter(sigma == 0) %>% group_by(pop, flagged = code != 0) %>%
  summarise(n = n(), max_abs_err = max(abs(alpha_hat - alpha)),
            q99_abs_err = quantile(abs(alpha_hat - alpha), 0.99),
            .groups = "drop")), row.names = FALSE)
print(fits %>% filter(sigma == 0) %>% count(pop, code))

cat("\n(2) flagged fits, restart from the end point",
    "(sigma > 0: replications 1-20; sigma = 0: all)\n")
print(as.data.frame(fits %>% filter(code != 0) %>% group_by(pop, sigma) %>%
  summarise(n_flagged = n(), max_abs_dalpha = max(abs(alpha_re - alpha_hat)),
            share_dalpha_gt_0.01 = mean(abs(alpha_re - alpha_hat) > 0.01),
            max_drop_nll = max(value - value_re), still_flagged = mean(code_re != 0),
            .groups = "drop") %>%
  mutate(across(where(is.double), ~ signif(.x, 3)))), row.names = FALSE)

cat("\n(3) out-of-range responses, all replications: share of all responses, and composition\n")
print(as.data.frame(oob %>% group_by(pop, sigma) %>%
  summarise(across(c(csp_below, csp_above, csm_below, csm_above, n), sum), .groups = "drop") %>%
  mutate(total = (csp_below + csp_above + csm_below + csm_above) / n,
         cs_minus_below0 = csm_below / (n * total), cs_plus_below0 = csp_below / (n * total),
         above100 = (csp_above + csm_above) / (n * total)) %>%
  select(pop, sigma, total, cs_minus_below0, cs_plus_below0, above100) %>%
  mutate(across(where(is.double) & !sigma, ~ round(.x, 3)))), row.names = FALSE)
