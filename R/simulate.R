#' Run a scenario simulation
#' @param n Number of replicates
#' @param initial_cases Number of index cases
#' @param offspring Offspring options from [offspring_opts()]
#' @param delays Delay options from [delay_opts()]
#' @param event_probs Event probability options from [event_prob_opts()]
#' @param interventions Intervention options from [intervention_opts()]
#' @param sim Simulation options from [sim_opts()]
#' @param seed Random seed
#' @return A `data.table` with columns: `sim`, `week`, `weekly_cases`,
#'   `cumulative`, `effective_r0`, `cases_per_gen`. Attributes: `extinct`,
#'   `cap_cases`.
#' @export
scenario_sim <- function(
    n = 100, initial_cases = 5,
    offspring = offspring_opts(), delays = delay_opts(),
    event_probs = event_prob_opts(), interventions = intervention_opts(),
    sim = sim_opts(), seed = sample.int(.Machine$integer.max, 1)
) {
  .ensure_julia()

  # Validate distribution specs
  .validate_dist(delays$incubation_period)
  .validate_dist(delays$onset_to_isolation)

  comm_mu <- offspring$community$mu
  iso_mu <- .dist_mean(offspring$isolated)

  # Strip 'dist' key to get just the numeric parameters
  inc_params <- delays$incubation_period[names(delays$incubation_period) != "dist"]
  iso_params <- delays$onset_to_isolation[names(delays$onset_to_isolation) != "dist"]

  JuliaCall::julia_call("_ringbp_sim",
    as.integer(n),
    as.integer(initial_cases),
    as.double(comm_mu),
    as.double(offspring$community$size),
    as.double(.dist_mean(offspring$asymptomatic)),
    as.double(if (comm_mu > 0) iso_mu / comm_mu else 0.0),
    delays$incubation_period$dist, inc_params,
    delays$onset_to_isolation$dist, iso_params,
    as.double(event_probs$alpha),
    as.double(event_probs$asymptomatic),
    as.double(event_probs$symptomatic_traced),
    as.logical(interventions$quarantine),
    as.double(interventions$test_sensitivity),
    as.integer(sim$cap_cases),
    as.double(sim$cap_max_days),
    as.double(delays$latent_period),
    as.integer(seed),
    need_return = "Julia"
  )

  # Pull results from the Julia-side 'ans' variable
  extinct <- as.logical(JuliaCall::julia_eval("ans.extinct"))
  n_weeks <- as.integer(ceiling(sim$cap_max_days / 7))

  rows <- lapply(seq_len(n), function(i) {
    times <- as.double(
      JuliaCall::julia_eval(sprintf("ans.infection_times[%d]", i))
    )
    gens <- as.integer(
      JuliaCall::julia_eval(sprintf("ans.generations[%d]", i))
    )

    # Weekly cases
    wc <- tabulate(floor(times / 7) + 1, nbins = n_weeks + 1)

    # Per-generation case counts
    if (length(gens) > 0) {
      gen_tab <- tabulate(gens + 1, nbins = max(gens) + 1)
    } else {
      gen_tab <- integer(0)
    }

    # Effective R: ratio of total offspring to total parents across all
    # generations in this simulation (a single summary value, not time-varying)
    if (length(gen_tab) > 1) {
      parents <- gen_tab[-length(gen_tab)]
      children <- gen_tab[-1]
      r_eff <- sum(children) / sum(parents[parents > 0])
    } else {
      r_eff <- 0
    }

    data.table::data.table(
      sim = rep(as.integer(i), n_weeks + 1),
      week = 0:n_weeks,
      weekly_cases = as.integer(wc),
      cumulative = as.integer(cumsum(wc)),
      effective_r0 = r_eff,
      cases_per_gen = rep(list(as.integer(gen_tab)), n_weeks + 1)
    )
  })
  dt <- data.table::rbindlist(rows)
  attr(dt, "cap_cases") <- sim$cap_cases
  attr(dt, "extinct") <- extinct

  JuliaCall::julia_command("ans = nothing")
  dt
}

#' @rdname scenario_sim
#' @export
outbreak_model <- function(
    initial_cases = 5, offspring = offspring_opts(), delays = delay_opts(),
    event_probs = event_prob_opts(), interventions = intervention_opts(),
    sim = sim_opts(), seed = sample.int(.Machine$integer.max, 1)
) {
  ss <- scenario_sim(n = 1, initial_cases = initial_cases, offspring = offspring,
    delays = delays, event_probs = event_probs, interventions = interventions,
    sim = sim, seed = seed)
  dt <- ss[ss$sim == 1, -"sim"]
  attr(dt, "extinct") <- attr(ss, "extinct")[1]
  dt
}

#' @export
extinct_prob <- function(scenario, extinction_week = NULL) {
  mean(detect_extinct(scenario, extinction_week)$extinct)
}

#' @export
detect_extinct <- function(scenario, extinction_week = NULL) {
  cap <- attr(scenario, "cap_cases")
  sims <- sort(unique(scenario$sim))
  extinct <- logical(length(sims))
  for (i in seq_along(sims)) {
    sd <- scenario[scenario$sim == sims[i], ]
    total <- max(sd$cumulative)
    if (!is.null(cap) && total >= cap) {
      extinct[i] <- FALSE
    } else if (is.null(extinction_week)) {
      ae <- attr(scenario, "extinct")
      if (!is.null(ae)) {
        extinct[i] <- ae[i]
      } else {
        # Fallback: extinct if no cases in any week after the first
        extinct[i] <- nrow(sd) <= 1 || all(sd$weekly_cases[-1] == 0)
      }
    } else {
      wks <- seq(min(extinction_week), max(extinction_week))
      rel <- sd[sd$week %in% wks, ]
      extinct[i] <- (nrow(rel) == 0 || all(rel$weekly_cases == 0)) &&
        (is.null(cap) || total < cap)
    }
  }
  data.table::data.table(sim = sims, extinct = extinct)
}

#' @param seed Random seed for reproducibility (default: random)
#' @export
incubation_to_generation_time <- function(
    symptom_onset_time, exposure_time = rep(0, length(symptom_onset_time)),
    alpha, latent_period = 0, seed = NULL
) {
  .ensure_julia()
  rng_seed <- if (!is.null(seed)) {
    as.integer(seed)
  } else {
    as.integer(sample.int(.Machine$integer.max, 1))
  }
  JuliaCall::julia_call("_incub_to_gt",
    as.double(symptom_onset_time),
    as.double(exposure_time),
    as.double(alpha),
    as.double(latent_period),
    rng_seed
  )
}

# ── Internal ─────────────────────────────────────────────────────────

.dist_mean <- function(spec) {
  switch(spec$dist,
    nbinom = spec$mu,
    pois = spec$lambda,
    gamma = spec$shape * spec$scale,
    lnorm = exp(spec$meanlog + spec$sdlog^2 / 2),
    weibull = spec$scale * gamma(1 + 1 / spec$shape),
    exp = 1 / spec$rate,
    stop("Unknown distribution: ", spec$dist)
  )
}

# Required parameter names per distribution type
.DIST_PARAMS <- list(
  nbinom = c("mu", "size"),
  pois = "lambda",
  lnorm = c("meanlog", "sdlog"),
  weibull = c("shape", "scale"),
  gamma = c("shape", "scale"),
  exp = "rate"
)

.validate_dist <- function(spec) {
  if (is.null(spec$dist)) stop("Distribution spec must have a 'dist' field")
  required <- .DIST_PARAMS[[spec$dist]]
  if (is.null(required)) stop("Unknown distribution type: ", spec$dist)
  missing <- setdiff(required, names(spec))
  if (length(missing) > 0) {
    stop("Distribution '", spec$dist, "' requires: ",
         paste(missing, collapse = ", "))
  }
}
