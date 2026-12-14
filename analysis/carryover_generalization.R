# Fig 6: carry-over and generalization. Reliability gradient with gamma=0 and gamma=0.15, then the figure.

library(future.apply)

set.seed(42)

res_dir <- file.path(dirname(getwd()), "results")
fig_dir <- file.path(dirname(getwd()), "figures")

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

N_PARTICIPANTS <- 200
N_BOOTSTRAP    <- 200
N_TRIALS       <- 20
N_SHOCKS       <- 8
A <- 0; K <- 100; SIGMA_Y <- 5
DECAY_FACTORS  <- c(0, 0.2, 0.4, 0.6, 0.8, 1.0)

generate_parameters <- function(n) {
  # fixed w0/w1 to isolate carry-over and generalization on alpha
  data.frame(
    alpha = runif(n, 0.05, 0.95),
    w0    = rep(-1, n),
    w1    = rep(4, n)
  )
}

create_design <- function(n_trials, n_shocks) {
  cs_sequence <- sample(rep(c(1, 0), each = n_trials / 2))
  shock_positions <- sample(which(cs_sequence == 1), n_shocks)
  data.frame(
    cs_plus  = cs_sequence,
    cs_minus = 1 - cs_sequence,
    us_plus  = as.numeric(seq_len(n_trials) %in% shock_positions)
  )
}

simulate_session <- function(design, alpha, w0, w1, A, K, sigma_y,
                             v_plus_init = 0, v_minus_init = 0, gamma = 0) {
  n_trials <- nrow(design)
  v_plus <- v_plus_init; v_minus <- v_minus_init
  responses <- numeric(n_trials)
  for (t in seq_len(n_trials)) {
    g <- design$cs_plus[t] * v_plus + design$cs_minus[t] * v_minus
    theta <- A + (K - A) / (1 + exp(-(w0 + w1 * g)))
    responses[t] <- rnorm(1, theta, sigma_y)
    if (design$cs_plus[t] == 1)
      v_plus <- v_plus + alpha * (design$us_plus[t] - v_plus)
    if (design$cs_minus[t] == 1)
      v_minus <- v_minus + alpha * (-1 - v_minus)
    if (gamma > 0) {
      vp <- (1 - gamma) * v_plus  + gamma * v_minus
      vm <- (1 - gamma) * v_minus + gamma * v_plus
      v_plus <- vp; v_minus <- vm
    }
  }
  list(responses = responses, v_plus_final = v_plus, v_minus_final = v_minus)
}

compute_ll_std <- function(alpha, w0, w1, sigma, responses, design, A, K,
                           v_plus_init = 0, v_minus_init = 0) {
  if (sigma <= 0 || alpha <= 0 || alpha >= 1) return(-1e10)
  n_trials <- nrow(design)
  v_plus <- v_plus_init; v_minus <- v_minus_init; ll <- 0
  for (t in seq_len(n_trials)) {
    g <- design$cs_plus[t] * v_plus + design$cs_minus[t] * v_minus
    theta <- A + (K - A) / (1 + exp(-(w0 + w1 * g)))
    ll <- ll + dnorm(responses[t], theta, sigma, log = TRUE)
    if (design$cs_plus[t] == 1)
      v_plus <- v_plus + alpha * (design$us_plus[t] - v_plus)
    if (design$cs_minus[t] == 1)
      v_minus <- v_minus + alpha * (-1 - v_minus)
  }
  ll
}

compute_ll_gen <- function(alpha, gamma, w0, w1, sigma, responses, design, A, K,
                           v_plus_init = 0, v_minus_init = 0) {
  if (sigma <= 0 || alpha <= 0 || alpha >= 1 || gamma < 0 || gamma >= 0.5) return(-1e10)
  n_trials <- nrow(design)
  v_plus <- v_plus_init; v_minus <- v_minus_init; ll <- 0
  for (t in seq_len(n_trials)) {
    g <- design$cs_plus[t] * v_plus + design$cs_minus[t] * v_minus
    theta <- A + (K - A) / (1 + exp(-(w0 + w1 * g)))
    ll <- ll + dnorm(responses[t], theta, sigma, log = TRUE)
    if (design$cs_plus[t] == 1)
      v_plus <- v_plus + alpha * (design$us_plus[t] - v_plus)
    if (design$cs_minus[t] == 1)
      v_minus <- v_minus + alpha * (-1 - v_minus)
    vp <- (1 - gamma) * v_plus  + gamma * v_minus
    vm <- (1 - gamma) * v_minus + gamma * v_plus
    v_plus <- vp; v_minus <- vm
  }
  ll
}

recover_naive <- function(responses, design, A, K, w0, w1, sigma) {
  opt <- optimize(
    function(a) -compute_ll_std(a, w0, w1, sigma, responses, design, A, K, 0, 0),
    interval = c(1e-6, 0.999))
  opt$minimum
}

recover_correct_carryover <- function(responses, design, A, K, w0, w1, sigma) {
  neg_ll <- function(par) {
    -compute_ll_std(par[1], w0, w1, sigma, responses, design, A, K,
                    v_plus_init = par[2], v_minus_init = par[3])
  }
  starts <- list(c(0.3, 0.0, 0.0), c(0.5, 0.5, -0.8), c(0.7, 0.3, -0.5))
  lower <- c(0.001, -0.5, -1.5)
  upper <- c(0.999,  1.5,  0.5)
  best_val <- Inf; best_par <- starts[[1]]
  for (s in starts) {
    tryCatch({
      opt <- optim(s, neg_ll, method = "L-BFGS-B",
                   lower = lower, upper = upper,
                   control = list(maxit = 500))
      if (opt$value < best_val) { best_val <- opt$value; best_par <- opt$par }
    }, error = function(e) NULL)
  }
  best_par[1]
}

recover_gen_aware <- function(responses, design, A, K, w0, w1, sigma, estimate_vinit = FALSE) {
  if (estimate_vinit) {
    neg_ll <- function(par) -compute_ll_gen(par[1], par[2], w0, w1, sigma, responses, design, A, K, par[3], par[4])
    starts <- list(c(0.3, 0.10, 0.0, 0.0), c(0.5, 0.20, 0.5, -0.8), c(0.7, 0.05, 0.3, -0.5))
    lower <- c(0.001, 0.0, -0.5, -1.5); upper <- c(0.999, 0.49, 1.5, 0.5)
  } else {
    neg_ll <- function(par) -compute_ll_gen(par[1], par[2], w0, w1, sigma, responses, design, A, K, 0, 0)
    starts <- list(c(0.3, 0.10), c(0.5, 0.20), c(0.7, 0.05))
    lower <- c(0.001, 0.0); upper <- c(0.999, 0.49)
  }
  best_val <- Inf; best_par <- starts[[1]]
  for (s_ in starts) {
    tryCatch({
      opt <- optim(s_, neg_ll, method = "L-BFGS-B", lower = lower, upper = upper,
                   control = list(maxit = 500))
      if (opt$value < best_val) { best_val <- opt$value; best_par <- opt$par }
    }, error = function(e) NULL)
  }
  best_par[1]
}

compute_behavioral <- function(responses, design) {
  csp <- responses[design$cs_plus == 1]
  nc <- length(csp)
  list(
    slope = unname(coef(lm(csp ~ seq_len(nc)))[2]),
    delta_fl = csp[nc] - csp[1],
    last_trial = csp[nc]
  )
}

run_one <- function(iter, n_part, decay, gamma) {
  params <- generate_parameters(n_part)
  naive_A <- naive_B <- correct_B <- numeric(n_part)
  gen_aware_A <- gen_aware_B <- rep(NA_real_, n_part)
  slope_A <- slope_B <- fl_A <- fl_B <- last_A <- last_B <- numeric(n_part)

  for (i in seq_len(n_part)) {
    p <- params[i, ]
    des_A <- create_design(N_TRIALS, N_SHOCKS)
    des_B <- create_design(N_TRIALS, N_SHOCKS)

    sim_A <- simulate_session(des_A, p$alpha, p$w0, p$w1, A, K, SIGMA_Y,
                               gamma = gamma)
    sim_B <- simulate_session(des_B, p$alpha, p$w0, p$w1, A, K, SIGMA_Y,
                               v_plus_init = decay * sim_A$v_plus_final,
                               v_minus_init = decay * sim_A$v_minus_final,
                               gamma = gamma)

    naive_A[i] <- recover_naive(sim_A$responses, des_A, A, K, p$w0, p$w1, SIGMA_Y)
    naive_B[i] <- recover_naive(sim_B$responses, des_B, A, K, p$w0, p$w1, SIGMA_Y)
    correct_B[i] <- recover_correct_carryover(sim_B$responses, des_B, A, K,
                                               p$w0, p$w1, SIGMA_Y)
    if (gamma > 0) {
      gen_aware_A[i] <- recover_gen_aware(sim_A$responses, des_A, A, K, p$w0, p$w1, SIGMA_Y, estimate_vinit = FALSE)
      gen_aware_B[i] <- recover_gen_aware(sim_B$responses, des_B, A, K, p$w0, p$w1, SIGMA_Y, estimate_vinit = TRUE)
    }

    beh_A <- compute_behavioral(sim_A$responses, des_A)
    beh_B <- compute_behavioral(sim_B$responses, des_B)
    slope_A[i] <- beh_A$slope; slope_B[i] <- beh_B$slope
    fl_A[i] <- beh_A$delta_fl; fl_B[i] <- beh_B$delta_fl
    last_A[i] <- beh_A$last_trial; last_B[i] <- beh_B$last_trial
  }

  c(naive_trt = icc_2_1(naive_A, naive_B),
    correct_trt = icc_2_1(naive_A, correct_B),
    gen_aware_trt = icc_2_1(gen_aware_A, gen_aware_B),
    slope_trt = icc_2_1(slope_A, slope_B),
    fl_trt = icc_2_1(fl_A, fl_B),
    last_trt = icc_2_1(last_A, last_B))
}

cache_path <- file.path(res_dir, "carryover_results.rds")
if (!file.exists(cache_path)) {

# gamma = 0
cat("Phase 1: carry-over, no generalization\n")
plan(multisession, workers = max(1, parallel::detectCores() - 1))

all_results_pure <- list()
for (df in DECAY_FACTORS) {
  cat(sprintf("  decay = %.2f, gamma = 0 | %d iterations ... ", df, N_BOOTSTRAP))
  t0 <- Sys.time()
  results <- future_lapply(
    seq_len(N_BOOTSTRAP),
    function(i) run_one(i, N_PARTICIPANTS, df, gamma = 0),
    future.seed = TRUE
  )
  cat(sprintf("done in %.1f sec\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))

  mat <- do.call(rbind, results)
  beh_avg <- rowMeans(mat[, c("slope_trt", "fl_trt", "last_trt")], na.rm = TRUE)
  summary_df <- data.frame(
    decay_factor = df, gamma = 0,
    metric = c(colnames(mat), "behavioral_avg_trt"),
    mean_r = c(colMeans(mat, na.rm = TRUE), mean(beh_avg, na.rm = TRUE)),
    sd_r = c(apply(mat, 2, sd, na.rm = TRUE), sd(beh_avg, na.rm = TRUE)),
    ci_lower = c(apply(mat, 2, quantile, 0.025, na.rm = TRUE),
                  quantile(beh_avg, 0.025, na.rm = TRUE)),
    ci_upper = c(apply(mat, 2, quantile, 0.975, na.rm = TRUE),
                  quantile(beh_avg, 0.975, na.rm = TRUE)),
    row.names = NULL
  )
  all_results_pure <- c(all_results_pure, list(summary_df))
}
summary_pure <- do.call(rbind, all_results_pure)

# gamma = 0.15
cat("\nPhase 2: carry-over with generalization (gamma = 0.15)\n")

all_results_gen <- list()
for (df in DECAY_FACTORS) {
  cat(sprintf("  decay = %.2f, gamma = 0.15 | %d iterations ... ", df, N_BOOTSTRAP))
  t0 <- Sys.time()
  results <- future_lapply(
    seq_len(N_BOOTSTRAP),
    function(i) run_one(i, N_PARTICIPANTS, df, gamma = 0.15),
    future.seed = TRUE
  )
  cat(sprintf("done in %.1f sec\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))

  mat <- do.call(rbind, results)
  beh_avg <- rowMeans(mat[, c("slope_trt", "fl_trt", "last_trt")], na.rm = TRUE)
  summary_df <- data.frame(
    decay_factor = df, gamma = 0.15,
    metric = c(colnames(mat), "behavioral_avg_trt"),
    mean_r = c(colMeans(mat, na.rm = TRUE), mean(beh_avg, na.rm = TRUE)),
    sd_r = c(apply(mat, 2, sd, na.rm = TRUE), sd(beh_avg, na.rm = TRUE)),
    ci_lower = c(apply(mat, 2, quantile, 0.025, na.rm = TRUE),
                  quantile(beh_avg, 0.025, na.rm = TRUE)),
    ci_upper = c(apply(mat, 2, quantile, 0.975, na.rm = TRUE),
                  quantile(beh_avg, 0.975, na.rm = TRUE)),
    row.names = NULL
  )
  all_results_gen <- c(all_results_gen, list(summary_df))
}
summary_gen <- do.call(rbind, all_results_gen)

plan(sequential)

carryover_results <- list(
  pure = summary_pure,
  with_gen = summary_gen
)
saveRDS(carryover_results, file.path(res_dir, "carryover_results.rds"))
cat("\nResults saved to:", file.path(res_dir, "carryover_results.rds"), "\n")
cat("Done:", format(Sys.time()), "\n")
}


# panels a,b are noiseless model curves; panel c is the reliability gradient.
# The figure is drawn at its printed size (one column, 246 pt wide), so text sizes are in points.

suppressPackageStartupMessages({library(ggplot2); library(patchwork)})

# one colour code in all panels: blue = the model includes the process, red = it leaves the
# process out, grey = no model of the process (session 1, behavioral summaries)
blue <- "#0072B2"; red <- "#D55E00"; grey <- "grey40"
label_size <- 6 / .pt      # 6 pt (geom_text sizes are in mm)

panel_text <- function(x, y, label, colour, hjust = 0.5) {
  annotate("text", x = x, y = y, label = label, colour = colour, hjust = hjust, size = label_size)
}

theme_fig6 <- theme_bw(base_size = 7) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(linewidth = 0.2, colour = "grey92"),
    panel.border = element_rect(linewidth = 0.35, colour = "grey30", fill = NA),
    axis.ticks = element_line(linewidth = 0.25, colour = "grey30"),
    axis.ticks.length = unit(1.5, "pt"),
    axis.text = element_text(size = 6, colour = "grey15"),
    axis.title = element_text(size = 6.5),
    axis.title.x = element_text(margin = margin(t = 2)),
    axis.title.y = element_text(margin = margin(r = 2)),
    plot.title = element_text(size = 7, face = "bold", hjust = 0.5, margin = margin(b = 2.5)),
    plot.margin = margin(1, 3, 1, 1),
    legend.position = "none"
  )

# expected responses of one participant (learning rate 0.4) to a sequence of cues
# (1 = CS+, always reinforced; 0 = CS-): a session simulated without response noise
expected_session <- function(cs, ...) {
  design <- data.frame(cs_plus = cs, cs_minus = 1 - cs, us_plus = cs)
  simulate_session(design, alpha = 0.4, w0 = -1, w1 = 4, A = A, K = K, sigma_y = 0, ...)
}

# panel a: ten CS+ trials per session. With learning retained, session 2 starts from the final
# strength of session 1; a fresh start repeats session 1. Session 2 is plotted from x = 13,
# which leaves a gap between the sessions.
session_1 <- expected_session(rep(1, 10))
session_2 <- expected_session(rep(1, 10), v_plus_init = session_1$v_plus_final)
curves_a <- rbind(
  data.frame(x = 1:10,  resp = session_1$responses, grp = "session 1"),
  data.frame(x = 13:22, resp = session_2$responses, grp = "retained"),
  data.frame(x = 13:22, resp = session_1$responses, grp = "fresh start")
)
curves_a$grp <- factor(curves_a$grp, levels = c("session 1", "retained", "fresh start"))

p_a <- ggplot(curves_a, aes(x, resp, colour = grp)) +
  annotate("segment", x = 11.5, xend = 11.5, y = 15, yend = 100,
           linetype = "dashed", colour = "grey65", linewidth = 0.25) +
  geom_line(linewidth = 0.5) +
  geom_point(size = 0.8) +
  panel_text(11.5, 6, "same learning rate", "grey30") +
  panel_text(22.4, 107, "learning retained", blue, hjust = 1) +
  panel_text(15, 50, "fresh start", red, hjust = 0) +
  scale_colour_manual(values = c("session 1" = grey, "retained" = blue, "fresh start" = red)) +
  scale_x_continuous(breaks = c(1, 5, 10, 13, 17, 22), labels = c(1, 5, 10, 1, 5, 10)) +
  scale_y_continuous(limits = c(0, 115), breaks = seq(0, 100, 25),
                     expand = expansion(mult = c(0.03, 0))) +
  labs(x = "CS+ trial (session 1 | session 2)", y = "Expected response",
       title = "Memory carry-over") +
  theme_fig6

# panel b: alternating CS+ and CS- trials, without and with generalization between the cues
cs <- rep(c(1, 0), length.out = 16)
cue <- ifelse(cs == 1, "CS+", "CS−")
curves_b <- rbind(
  data.frame(x = 1:16, resp = expected_session(cs)$responses,
             cue = cue, cond = "No generalization"),
  data.frame(x = 1:16, resp = expected_session(cs, gamma = 0.15)$responses,
             cue = cue, cond = "With generalization")
)

# the two models are labelled at their CS+ lines; the key for the cues sits above the panel
p_b <- ggplot(curves_b, aes(x, resp, colour = cond, linetype = cue)) +
  geom_line(linewidth = 0.5) +
  panel_text(16, 107, "No generalization", red, hjust = 1) +
  panel_text(16, 64.5, "With generalization", blue, hjust = 1) +
  scale_colour_manual(values = c("No generalization" = red, "With generalization" = blue),
                      guide = "none") +
  scale_linetype_manual(values = c("CS+" = "solid", "CS−" = "22"), breaks = c("CS+", "CS−"),
                        guide = guide_legend(override.aes = list(colour = "grey30"))) +
  scale_x_continuous(breaks = c(1, 4, 8, 12, 16)) +
  scale_y_continuous(limits = c(0, 115), breaks = seq(0, 100, 25),
                     expand = expansion(mult = c(0.03, 0))) +
  labs(x = "Trial", y = "Expected response", title = "Generalization between cues",
       linetype = NULL) +
  theme_fig6 +
  theme(legend.position = "top", legend.text = element_text(size = 6, colour = "grey15"),
        legend.key.width = unit(12, "pt"), legend.key.height = unit(6, "pt"),
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(t = -2, b = -5))

# panel c: reliability as between-session retention increases.
# One series per line: the simulation it comes from, its metric and its label.
co <- readRDS(file.path(res_dir, "carryover_results.rds"))
series_rows <- function(results, metric_name, label) {
  transform(results[results$metric == metric_name, ], series = label)
}
gradient <- rbind(
  series_rows(co$pure,     "correct_trt",        "Carry-over-aware"),
  series_rows(co$with_gen, "gen_aware_trt",      "Generalization-aware"),
  series_rows(co$pure,     "naive_trt",          "Naive model (fresh start)"),
  series_rows(co$with_gen, "naive_trt",          "Generalization omitted"),
  series_rows(co$pure,     "behavioral_avg_trt", "Behavioral summaries")
)
series_names <- unique(gradient$series)
gradient$series <- factor(gradient$series, levels = series_names)

series_colours <- setNames(c(blue, blue, red, red, grey), series_names)
# each label sits at the right end of its line; the two top lines coincide,
# so their labels are set just above and just below them
series_labels <- data.frame(
  series = factor(series_names, levels = series_names),
  y = c(0.885, 0.985, 0.711, 0.378, 0.03)
)
grid_end <- 1.045   # the horizontal grid lines stop here, before the labels

p_c <- ggplot(gradient, aes(decay_factor, mean_r, colour = series, fill = series)) +
  annotate("segment", x = -Inf, xend = grid_end, y = seq(0, 1, 0.25), yend = seq(0, 1, 0.25),
           colour = "grey92", linewidth = 0.2) +
  annotate("segment", x = -Inf, xend = grid_end, y = 0, yend = 0,
           linetype = "dotted", colour = "grey60", linewidth = 0.25) +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.5) +
  geom_point(size = 0.8) +
  geom_text(data = series_labels, aes(x = 1.065, y = y, label = series, colour = series),
            inherit.aes = FALSE, hjust = 0, size = label_size) +
  scale_colour_manual(values = series_colours) +
  scale_fill_manual(values = series_colours) +
  scale_x_continuous(breaks = seq(0, 1, 0.2), expand = expansion(add = c(0.045, 0.01))) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) +
  coord_cartesian(xlim = c(0, 1.6), ylim = c(-0.05, 1)) +   # room for the labels on the right
  labs(x = "Between-session memory retention", y = "Test-retest reliability (ICC)",
       title = "Accounting for omitted processes restores reliability") +
  theme_fig6 +
  # the x-axis title is centred under the data, not under the labels
  theme(panel.grid.major.y = element_blank(),
        axis.title.x = element_text(hjust = 0.33, margin = margin(t = 2)))

# the key above panel b takes height from the top row, so panel c gets a larger share
fig6 <- (p_a | p_b) / p_c +
  plot_layout(heights = c(1, 1.48)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 9, hjust = 0, vjust = 1),
        plot.tag.location = "plot", plot.tag.position = c(0, 1))
ggsave(file.path(fig_dir, "fig6_carryover_gradient.pdf"), fig6,
       width = 246 / 72, height = 210 / 72, device = cairo_pdf)
cat("Saved fig6_carryover_gradient.pdf\n")
