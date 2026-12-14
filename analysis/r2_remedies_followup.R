# Further computations reported in the SI section on the response scale, volatility measures and
# shared sequences. They explain results of r2_remedies.R and add no new simulation conditions.
#
# Stages, each cached in results/:
#   histories  the 45 possible CS+ reinforcement histories of the 20-trial protocol (10 CS+ trials,
#              8 of them reinforced), without noise, in the learning rate-only population (w0 = -1,
#              w1 = 4), learning rate on a grid over [0.05, 0.95]: the sign of each measure's
#              correlation with the learning rate and whether the measure is monotone in it; and a
#              check, on the shared designs of r2_remedies.R, that the summaries depend on a design
#              only through its CS+ history
#   slope      the slope's correlation with the learning rate for several ranges of learning rates,
#              the mean slope as a function of the learning rate, on V and on theta (random
#              histories, no noise)
#   signed     signed correlations with the learning rate for every measure that needs no model fit,
#              in all conditions and replications of r2_remedies.R (same streams; |r| must equal its
#              abs_r)
#   censored   replications 1-20 of r2_remedies.R refitted with the likelihoods of R0 and R1,
#              keeping each fit's estimates, the parameters on a bound and the Hessian-based SE of
#              the learning rate (the stored ICC and R2 must be reproduced)
# Run from inside analysis/, after r2_remedies.R:
#   Rscript r2_remedies_followup.R [histories|slope|signed|censored|all]
# `all` skips stages whose cache exists. signed takes about a minute and censored about five on 9
# cores.

# settings and functions of r2_remedies.R (everything before its main block; nothing is run or
# written)
local({
  exprs <- parse("r2_remedies.R")
  stop_at <- which(vapply(exprs, function(e)
    grepl("^args <- commandArgs", paste(deparse(e), collapse = "")), logical(1)))[1]
  for (e in exprs[seq_len(stop_at - 1)]) eval(e, envir = globalenv())
})

f_histories <- file.path(res_dir, "r2_remedies_followup_histories.rds")
f_slope <- file.path(res_dir, "r2_remedies_followup_slope.rds")
f_signed <- file.path(res_dir, "r2_remedies_followup_signed.rds")
f_censored <- file.path(res_dir, "r2_remedies_followup_censored.rds")
ALPHA_GRID <- seq(0.05, 0.95, length.out = 901)

# the 45 histories: positions of the two non-reinforced trials among the 10 CS+ trials. The CS order
# is irrelevant in the core model (checked in stage_histories); CS+ and CS- alternate here.
cs_histories <- function() {
  pos <- combn(N_TRIALS / 2, N_TRIALS / 2 - N_SHOCKS)
  cs <- rep(c(1, 0), N_TRIALS / 2)
  lapply(seq_len(ncol(pos)), function(j) {
    u <- rep(1, N_TRIALS / 2); u[pos[, j]] <- 0
    us <- rep(0, N_TRIALS); us[cs == 1] <- u
    list(nonreinforced = pos[, j],
         design = data.frame(cs_plus = cs, cs_minus = 1 - cs, us_plus = us))
  })
}

parse_design <- function(s) {
  p <- strsplit(s, "/")[[1]]
  cs <- as.integer(strsplit(p[1], "")[[1]])
  u <- as.integer(strsplit(p[2], "")[[1]])
  us <- rep(0, length(cs)); us[which(cs == 1)] <- u
  data.frame(cs_plus = cs, cs_minus = 1 - cs, us_plus = us)
}

# ==== histories ====
stage_histories <- function() {
  H <- cs_histories()
  sv <- c("summaries", "volatility")
  res <- bind_rows(lapply(seq_along(H), function(j) {
    dz <- H[[j]]$design
    m <- t(vapply(ALPHA_GRID, function(a)
      session_measures(expected_responses(dz, a, -1, 4), dz, sv), numeric(8)))
    tibble(history = j, nonreinforced = paste(H[[j]]$nonreinforced, collapse = ","),
           before_final_nonreinforced = (N_TRIALS / 2 - 1) %in% H[[j]]$nonreinforced,
           measure = colnames(m), r = unname(apply(m, 2, function(v) cor(v, ALPHA_GRID))),
           monotone = unname(apply(m, 2, function(v) all(diff(v) > 0) || all(diff(v) < 0))))
  }))
  by_measure <- res %>% group_by(measure) %>%
    summarise(positive = sum(r > 0), negative = sum(r < 0), r_min = min(r), r_max = max(r),
              r2_min = min(r^2), r2_max = max(r^2),
              monotone_if_positive = sum(monotone & r > 0),
              monotone_if_negative = sum(monotone & r < 0),
              # the per-history flags must be read before monotone is summed
              monotone = sum(monotone), .groups = "drop")
  fin <- res %>% filter(measure == "final_cs_plus")
  sign_rule <- all((fin$r < 0) == fin$before_final_nonreinforced)
  # the shared designs of r2_remedies.R: the same CS+ history gives the same summaries
  common <- readRDS(f_full)$common
  d_all <- c(common$D1, common$D2)
  hist_of <- sub(".*/", "", d_all)
  groups <- split(d_all, hist_of)
  maxdiff <- 0
  for (g in groups[lengths(groups) > 1]) for (a in c(0.1, 0.4, 0.8)) {
    ref <- session_measures(expected_responses(parse_design(g[1]), a, -1, 4),
                            parse_design(g[1]), sv)
    for (s in g[-1]) {
      maxdiff <- max(maxdiff, abs(session_measures(expected_responses(parse_design(s), a, -1, 4),
                                                   parse_design(s), sv) - ref))
    }
  }
  out <- list(per_history = res, by_measure = by_measure, final_sign_rule = sign_rule,
              shared_designs = c(distinct_histories_D1 = length(unique(sub(".*/", "", common$D1))),
                                 distinct_histories_all = length(unique(hist_of)),
                                 largest_difference_same_history = maxdiff))
  saveRDS(out, f_histories)
  print(as.data.frame(by_measure %>% mutate(across(where(is.double), ~ round(.x, 3)))),
        row.names = FALSE)
  message("final CS+ response negative exactly when the CS+ trial before the final one ",
          "is not reinforced: ", sign_rule)
  print(out$shared_designs)
}

# ==== slope ====
stage_slope <- function() {
  H <- cs_histories()
  slopes <- function(alpha) {
    g <- expand.grid(a = alpha, h = seq_along(H))
    s <- t(mapply(function(a, h) {
      dz <- H[[h]]$design
      c(V = summaries(latent_values(dz, a), dz)[["slope"]],
        theta = summaries(expected_responses(dz, a, -1, 4), dz)[["slope"]])
    }, g$a, g$h))
    cbind(g, s)
  }
  g <- slopes(ALPHA_GRID)
  eta2 <- function(y, a) var(ave(y, a)) / var(y)
  overall <- tibble(scale = c("V", "theta"),
                    r = c(cor(g$V, g$a), cor(g$theta, g$a)),
                    eta2 = c(eta2(g$V, g$a), eta2(g$theta, g$a)))
  curve <- g %>% group_by(a) %>% summarise(V = mean(V), theta = mean(theta), .groups = "drop")
  peaks <- c(V = curve$a[which.max(curve$V)], theta = curve$a[which.max(curve$theta)])
  ranges <- list(c(0.05, 0.95), c(0.05, 0.5), c(0.05, 0.3), c(0.05, 0.2), c(0.2, 0.95))
  by_range <- bind_rows(lapply(ranges, function(rg) {
    x <- slopes(seq(rg[1], rg[2], length.out = 401))
    tibble(lower = rg[1], upper = rg[2], r_theta = cor(x$theta, x$a), r_V = cor(x$V, x$a))
  }))
  out <- list(overall = overall, curve = curve, peaks = peaks, by_range = by_range)
  saveRDS(out, f_slope)
  print(as.data.frame(overall %>% mutate(across(where(is.double), ~ round(.x, 3)))),
        row.names = FALSE)
  print(peaks)
  print(as.data.frame(by_range %>% mutate(across(where(is.double), ~ round(.x, 3)))),
        row.names = FALSE)
}

# ==== signed ====
signed_rows <- function(m, alpha) {
  bind_rows(lapply(colnames(m$A), function(k) {
    r_a <- suppressWarnings(cor(alpha, m$A[, k], use = "complete.obs"))
    r_b <- suppressWarnings(cor(alpha, m$B[, k], use = "complete.obs"))
    tibble(measure = k, r_signed = mean(c(r_a, r_b)), abs_r = mean(abs(c(r_a, r_b))),
           both_negative = as.numeric(r_a < 0 & r_b < 0))
  }))
}

# the draws and conditions of run_replication in r2_remedies.R, without the model fits
signed_replication <- function(r) {
  alpha <- runif(N_PART, 0.05, 0.95)
  w0_sec <- pmin(pmax(rnorm(N_PART, -1, 1.5), -5), 4)
  w1_sec <- runif(N_PART, 2, 8)
  designs <- draw_designs(N_PART)
  z <- lapply(seq_len(N_PART), function(i) list(A = rnorm(N_TRIALS), B = rnorm(N_TRIALS)))
  common <- list(D1 = make_random_session(), D2 = make_random_session())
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
  sv <- c("summaries", "volatility")
  for (pop in names(pops)) {
    w0 <- pops[[pop]]$w0
    w1 <- pops[[pop]]$w1
    responses_for <- function(dsg) lapply(seq_len(N_PART), function(i) {
      th <- list(A = expected_responses(dsg(i, "A"), alpha[i], w0[i], w1[i]),
                 B = expected_responses(dsg(i, "B"), alpha[i], w0[i], w1[i]))
      list(theta = th, y = list(A = th$A + SIGMA * z[[i]]$A, B = th$B + SIGMA * z[[i]]$B))
    })
    own_r <- responses_for(own)
    theta <- lapply(own_r, `[[`, "theta")
    resp <- lapply(own_r, `[[`, "y")
    clip <- lapply(resp, function(x) lapply(x, function(y) pmin(pmax(y, A_PARAM), K_PARAM)))
    keep(signed_rows(measure_matrix(resp, own, "summaries"), alpha), pop, "R0", "unbounded")
    keep(signed_rows(measure_matrix(clip, own, "summaries"), alpha), pop, "R1", "truncated")
    keep(signed_rows(measure_matrix(latent, own, sv), alpha), pop, "R2", "V")
    keep(signed_rows(measure_matrix(theta, own, sv), alpha), pop, "R2", "theta")
    for (cc in LOGIT_C) {
      lg <- lapply(clip, function(x) lapply(x, logit_response, c = cc))
      keep(signed_rows(measure_matrix(lg, own, c("summaries", "rmssd")), alpha),
           pop, "R3", paste0("c", cc))
    }
    lt <- lapply(theta, function(x)
      lapply(x, function(th) qlogis((th - A_PARAM) / (K_PARAM - A_PARAM))))
    keep(signed_rows(measure_matrix(lt, own, c("summaries", "rmssd")), alpha),
         pop, "R3", "theta_ref")
    keep(signed_rows(measure_matrix(resp, own, "volatility"), alpha), pop, "R4", "unbounded")
    keep(signed_rows(measure_matrix(clip, own, "volatility"), alpha), pop, "R4", "truncated")
    for (v in names(fixed)) {
      dsg <- function(i, s) fixed[[v]][[s]]
      y5 <- lapply(responses_for(dsg), `[[`, "y")
      keep(signed_rows(measure_matrix(y5, dsg, sv), alpha), pop, "R5", v)
    }
  }
  bind_rows(out)
}

stage_signed <- function() {
  old_plan <- future::plan(future::multisession, workers = max(1, parallel::detectCores() - 1))
  on.exit(future::plan(old_plan), add = TRUE)
  set.seed(SEED)
  res <- bind_rows(future_lapply(seq_len(N_REP), signed_replication, future.seed = TRUE,
                                 future.packages = c("tibble", "dplyr")))
  stored <- readRDS(f_full)$rows %>% filter(metric == "abs_r") %>%
    select(rep, population, condition, variant, measure, stored = value)
  cmp <- inner_join(res, stored, by = c("rep", "population", "condition", "variant", "measure"))
  check <- c(cells = nrow(res), matched = nrow(cmp),
             largest_difference = max(abs(cmp$abs_r - cmp$stored)))
  if (check[["matched"]] != nrow(res) || check[["largest_difference"]] > REPRO_TOL) {
    stop("the signed correlations do not reproduce the stored |r|")
  }
  summary <- res %>% group_by(population, condition, variant, measure) %>%
    summarise(mean_r = mean(r_signed), lo = quantile(r_signed, 0.025),
              hi = quantile(r_signed, 0.975),
              share_both_negative = mean(both_negative), .groups = "drop")
  saveRDS(list(reps = res, summary = summary, check = check), f_signed)
  print(check)
  print(as.data.frame(summary %>% filter(condition %in% c("R0", "R2", "R4")) %>%
    mutate(across(where(is.double), ~ round(.x, 3)))), row.names = FALSE)
}

# ==== censored ====
# fit_free of r2_remedies.R, also returning which parameters are on a bound and the Hessian-based SE
fit_with_se <- function(responses, design, sigma_fit, starts, censored = FALSE) {
  neg_log_lik <- function(params) {
    alpha <- params[1]; w0 <- params[2]; w1 <- params[3]
    v_plus <- 0; v_minus <- 0; total_ll <- 0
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
  best <- sols[[which.min(vapply(sols, function(s) s$value, numeric(1)))]]
  lo <- best$par - LOWER < 1e-6
  hi <- UPPER - best$par < 1e-6
  se <- NA_real_
  if (!any(lo | hi)) {
    H <- tryCatch(optimHess(best$par, neg_log_lik), error = function(e) NULL)
    V <- if (!is.null(H)) tryCatch(solve(H), error = function(e) NULL) else NULL
    if (!is.null(V) && is.finite(V[1, 1]) && V[1, 1] > 0) se <- sqrt(V[1, 1])
  }
  c(alpha = best$par[1], w0 = best$par[2], w1 = best$par[3], se = se,
    bound_alpha = as.numeric(lo[1] | hi[1]), bound_w0 = as.numeric(lo[2] | hi[2]),
    bound_w1 = as.numeric(lo[3] | hi[3]))
}

censored_replication <- function(r) {
  alpha <- runif(N_PART, 0.05, 0.95)                     # the draws of run_replication, same order
  w0_sec <- pmin(pmax(rnorm(N_PART, -1, 1.5), -5), 4)
  w1_sec <- runif(N_PART, 2, 8)
  designs <- draw_designs(N_PART)
  z <- lapply(seq_len(N_PART), function(i) list(A = rnorm(N_TRIALS), B = rnorm(N_TRIALS)))
  pops <- list(primary = list(w0 = rep(-1, N_PART), w1 = rep(4, N_PART)),
               secondary = list(w0 = w0_sec, w1 = w1_sec))
  rows <- list()
  for (pop in names(pops)) {
    w0 <- pops[[pop]]$w0
    w1 <- pops[[pop]]$w1
    for (s in c("A", "B")) for (i in seq_len(N_PART)) {
      dz <- designs[[i]][[s]]
      y <- expected_responses(dz, alpha[i], w0[i], w1[i]) + SIGMA * z[[i]][[s]]
      yc <- pmin(pmax(y, A_PARAM), K_PARAM)
      st <- list(c(0.3, w0[i], w1[i]), c(0.5, 0, 5), c(0.7, -2, 3))
      f <- rbind(R0_gaussian = fit_with_se(y, dz, SIGMA, st),
                 R1_gaussian = fit_with_se(yc, dz, SIGMA, st),
                 R1_censored = fit_with_se(yc, dz, SIGMA, st, censored = TRUE))
      rows[[length(rows) + 1]] <- data.frame(
        rep = r, population = pop, session = s, id = i, alpha_true = alpha[i], w0_true = w0[i],
        w1_true = w1[i], n_low = sum(y < A_PARAM), n_high = sum(y > K_PARAM),
        n_csp_high = sum(y > K_PARAM & dz$cs_plus == 1), fit = rownames(f), f, row.names = NULL)
    }
  }
  do.call(rbind, rows)
}

stage_censored <- function(reps = 20) {
  old_plan <- future::plan(future::multisession, workers = max(1, parallel::detectCores() - 1))
  on.exit(future::plan(old_plan), add = TRUE)
  set.seed(SEED)
  fits <- do.call(rbind, future_lapply(seq_len(reps), censored_replication, future.seed = TRUE,
                                       future.packages = c("tibble", "dplyr")))
  new <- fits %>% group_by(rep, population, fit) %>%
    summarise(icc = icc_2_1(alpha[session == "A"], alpha[session == "B"]),
              r2 = mean(c(cor(alpha_true[session == "A"], alpha[session == "A"])^2,
                          cor(alpha_true[session == "B"], alpha[session == "B"])^2)),
              .groups = "drop")
  stored <- readRDS(f_full)$rows %>%
    filter(rep <= reps, metric %in% c("icc", "r2"),
           (condition == "R0" & measure == "model") |
             (condition == "R1" & measure %in% c("model_gaussian", "model_censored"))) %>%
    mutate(fit = case_when(condition == "R0" ~ "R0_gaussian",
                           measure == "model_gaussian" ~ "R1_gaussian",
                           TRUE ~ "R1_censored")) %>%
    select(rep, population, fit, metric, value) %>%
    pivot_wider(names_from = metric, values_from = value)
  cmp <- inner_join(new, stored, by = c("rep", "population", "fit"), suffix = c("_new", "_stored"))
  check <- c(cells = nrow(cmp), largest_difference = max(abs(c(cmp$icc_new - cmp$icc_stored,
                                                                cmp$r2_new - cmp$r2_stored))))
  if (check[["cells"]] != 6 * reps || check[["largest_difference"]] > REPRO_TOL) {
    stop("the refits do not reproduce the stored ICC and R2")
  }
  summary <- fits %>%
    mutate(err = alpha - alpha_true, on_bound = pmax(bound_alpha, bound_w0, bound_w1)) %>%
    group_by(population, fit) %>%
    summarise(rmse = sqrt(mean(err^2)), bias = mean(err), on_bound = mean(on_bound),
              bound_alpha = mean(bound_alpha), bound_w0 = mean(bound_w0), bound_w1 = mean(bound_w1),
              median_se = median(se, na.rm = TRUE), .groups = "drop")
  by_csp_high <- fits %>% filter(population == "secondary") %>%
    mutate(csp_above_100 = n_csp_high > 0, err = alpha - alpha_true,
           on_bound = pmax(bound_alpha, bound_w0, bound_w1)) %>%
    group_by(csp_above_100, fit) %>%
    summarise(n = n(), rmse = sqrt(mean(err^2)), on_bound = mean(on_bound),
              bound_w1 = mean(bound_w1),
              .groups = "drop")
  saveRDS(list(fits = fits, summary = summary, by_csp_high = by_csp_high, check = check),
          f_censored)
  print(check)
  print(as.data.frame(summary %>% mutate(across(where(is.double), ~ round(.x, 4)))),
        row.names = FALSE)
  print(as.data.frame(by_csp_high %>% mutate(across(where(is.double), ~ round(.x, 4)))),
        row.names = FALSE)
}

# ==== main ====
args <- commandArgs(trailingOnly = TRUE)
stage <- if (length(args)) args[1] else "all"
cached <- function(f) stage == "all" && file.exists(f) && { message("cached, skipped: ", f); TRUE }
if (stage == "histories" || (stage == "all" && !cached(f_histories))) stage_histories()
if (stage == "slope" || (stage == "all" && !cached(f_slope))) stage_slope()
if (stage == "signed" || (stage == "all" && !cached(f_signed))) stage_signed()
if (stage == "censored" || (stage == "all" && !cached(f_censored))) stage_censored()
