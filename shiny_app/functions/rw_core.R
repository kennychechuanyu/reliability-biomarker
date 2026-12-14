# Simulation and fitting functions for the app: Rescorla-Wagner and Pearce-Hall learning with a
# sigmoid response function.

# One session under the Rescorla-Wagner rule. The response on each trial is a sigmoid function of
# the associative strength plus Gaussian noise, clipped to [A, K]; shock_trials are the reinforced
# trials.
simulate_rw_session <- function(alpha,
                                n_trials = 30,
                                shock_trials,
                                w0 = -1,
                                w1 = 4,
                                A = 0,
                                K = 100,
                                sigma = 5) {

  v <- 0

  responses <- numeric(n_trials)
  values <- numeric(n_trials)

  for (t in 1:n_trials) {
    theta <- A + (K - A) / (1 + exp(-(w0 + w1 * v)))

    responses[t] <- rnorm(1, theta, sigma)

    values[t] <- v

    # the strength moves toward 1 after a shock and toward 0 otherwise
    if (t %in% shock_trials) {
      v <- v + alpha * (1 - v)
    } else {
      v <- v + alpha * (0 - v)
    }
  }

  data.frame(
    trial = 1:n_trials,
    response = pmax(A, pmin(K, responses)),
    value = values,
    shock = 1:n_trials %in% shock_trials
  )
}


# Mean, linear slope, first-to-last change and final response of one session (NA when fewer than
# three responses are available).
calculate_behavioral_indices <- function(responses) {

  valid_responses <- responses[!is.na(responses)]

  if (length(valid_responses) < 3) {
    return(list(
      mean = NA_real_,
      slope = NA_real_,
      first_last_diff = NA_real_,
      final_trial = NA_real_
    ))
  }

  mean_resp <- mean(valid_responses, na.rm = TRUE)

  trial_seq <- seq_along(valid_responses)
  slope_model <- lm(valid_responses ~ trial_seq)
  slope <- coef(slope_model)[2]

  first_last_diff <- valid_responses[length(valid_responses)] - valid_responses[1]

  final_trial <- valid_responses[length(valid_responses)]

  list(
    mean = mean_resp,
    slope = slope,
    first_last_diff = first_last_diff,
    final_trial = final_trial
  )
}


# Maximum-likelihood estimate of the learning rate from one session, with the response function
# and the noise SD fixed at the given values.
recover_alpha_mle <- function(responses,
                              shock_trials,
                              n_trials,
                              w0 = -1,
                              w1 = 4,
                              A = 0,
                              K = 100,
                              sigma = 5) {

  if (any(is.na(responses))) {
    return(NA_real_)
  }

  log_likelihood <- function(alpha) {
    if (alpha <= 0 || alpha >= 1) return(-Inf)

    v <- 0
    ll <- 0

    for (t in 1:n_trials) {
      theta <- A + (K - A) / (1 + exp(-(w0 + w1 * v)))

      ll <- ll + dnorm(responses[t], mean = theta, sd = sigma, log = TRUE)

      if (t %in% shock_trials) {
        v <- v + alpha * (1 - v)
      } else {
        v <- v + alpha * (0 - v)
      }
    }

    ll
  }

  result <- tryCatch({
    opt <- optimize(
      f = function(a) -log_likelihood(a),
      interval = c(0.01, 0.99),
      maximum = FALSE
    )
    opt$minimum
  }, error = function(e) {
    NA_real_
  })

  result
}


# Two sessions without observation noise. Session 2 starts from the associative strength on the
# last trial of session 1 multiplied by memory_retention (0 = fresh start, 1 = full carry-over).
simulate_two_sessions_carryover <- function(alpha,
                                            memory_retention = 0.8,
                                            n_trials_s1 = 15,
                                            n_trials_s2 = 15,
                                            shock_rate = 0.7,
                                            w0 = -1,
                                            w1 = 4,
                                            A = 0,
                                            K = 100) {

  response_fn <- function(v) {
    A + (K - A) / (1 + exp(-(w0 + w1 * v)))
  }

  # session 1 starts from zero
  v_s1 <- 0
  session1_data <- data.frame(
    session = integer(),
    trial = integer(),
    response = numeric(),
    value = numeric(),
    shock = logical()
  )

  shock_trials_s1 <- sort(sample(1:n_trials_s1, round(n_trials_s1 * shock_rate)))

  for (t in 1:n_trials_s1) {
    response_t <- response_fn(v_s1)

    session1_data <- rbind(session1_data, data.frame(
      session = 1,
      trial = t,
      response = response_t,
      value = v_s1,
      shock = t %in% shock_trials_s1
    ))

    if (t %in% shock_trials_s1) {
      v_s1 <- v_s1 + alpha * (1 - v_s1)
    } else {
      v_s1 <- v_s1 + alpha * (0 - v_s1)
    }
  }

  # session 2 starts from the retained part of the strength on session 1's last trial
  v_s1_final <- session1_data$value[nrow(session1_data)]
  v_s2 <- v_s1_final * memory_retention

  session2_data <- data.frame(
    session = integer(),
    trial = integer(),
    response = numeric(),
    value = numeric(),
    shock = logical()
  )

  shock_trials_s2 <- sort(sample(1:n_trials_s2, round(n_trials_s2 * shock_rate)))

  for (t in 1:n_trials_s2) {
    response_t <- response_fn(v_s2)

    session2_data <- rbind(session2_data, data.frame(
      session = 2,
      trial = t,
      response = response_t,
      value = v_s2,
      shock = t %in% shock_trials_s2
    ))

    if (t %in% shock_trials_s2) {
      v_s2 <- v_s2 + alpha * (1 - v_s2)
    } else {
      v_s2 <- v_s2 + alpha * (0 - v_s2)
    }
  }

  bind_rows(session1_data, session2_data)
}


# One session under the Pearce-Hall rule. The learning rate (attention) follows the absolute
# prediction error at the rate kappa, so it stays high while outcomes are surprising and decays
# once they are predictable.
simulate_ph_session <- function(alpha_initial,
                                kappa = 0.5,
                                n_trials = 30,
                                shock_trials,
                                w0 = -1,
                                w1 = 4,
                                A = 0,
                                K = 100,
                                sigma = 3) {

  v <- 0
  attention <- alpha_initial

  responses <- numeric(n_trials)
  values <- numeric(n_trials)
  attentions <- numeric(n_trials)

  for (t in 1:n_trials) {
    theta <- A + (K - A) / (1 + exp(-(w0 + w1 * v)))

    responses[t] <- rnorm(1, theta, sigma)

    values[t] <- v
    attentions[t] <- attention

    outcome <- if (t %in% shock_trials) 1 else 0

    pe <- outcome - v

    # the value is updated with the current attention, then attention is updated
    v <- v + attention * pe

    attention <- kappa * abs(pe) + (1 - kappa) * attention
  }

  data.frame(
    trial = 1:n_trials,
    response = pmax(A, pmin(K, responses)),
    value = values,
    attention = attentions,
    shock = 1:n_trials %in% shock_trials
  )
}
