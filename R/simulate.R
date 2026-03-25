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
  dp <- function(spec, nm) {
    v <- spec[[nm]]; if (is.null(v)) 0.0 else as.double(v)
  }

  # Validate distribution specs
  .validate_dist(delays$incubation_period)
  .validate_dist(delays$onset_to_isolation)

  # Offspring parameters
  JuliaCall::julia_assign("_n", as.integer(n))
  JuliaCall::julia_assign("_ic", as.integer(initial_cases))
  JuliaCall::julia_assign("_mu", offspring$community$mu)
  JuliaCall::julia_assign("_k", offspring$community$size)
  JuliaCall::julia_assign("_amu", .dist_mean(offspring$asymptomatic))
  iso_mu <- .dist_mean(offspring$isolated)
  comm_mu <- offspring$community$mu
  JuliaCall::julia_assign("_rt", if (comm_mu > 0) iso_mu / comm_mu else 0.0)

  # Incubation period distribution
  JuliaCall::julia_assign("_inc_t", delays$incubation_period$dist)
  JuliaCall::julia_assign("_inc_ml", dp(delays$incubation_period, "meanlog"))
  JuliaCall::julia_assign("_inc_sl", dp(delays$incubation_period, "sdlog"))
  JuliaCall::julia_assign("_inc_sh", dp(delays$incubation_period, "shape"))
  JuliaCall::julia_assign("_inc_sc", dp(delays$incubation_period, "scale"))

  # Onset-to-isolation delay distribution
  JuliaCall::julia_assign("_iso_t", delays$onset_to_isolation$dist)
  JuliaCall::julia_assign("_iso_ml", dp(delays$onset_to_isolation, "meanlog"))
  JuliaCall::julia_assign("_iso_sl", dp(delays$onset_to_isolation, "sdlog"))
  JuliaCall::julia_assign("_iso_sh", dp(delays$onset_to_isolation, "shape"))
  JuliaCall::julia_assign("_iso_sc", dp(delays$onset_to_isolation, "scale"))

  # Event probabilities and interventions
  JuliaCall::julia_assign("_alpha", event_probs$alpha)
  JuliaCall::julia_assign("_pa", event_probs$asymptomatic)
  JuliaCall::julia_assign("_tr", event_probs$symptomatic_traced)
  JuliaCall::julia_assign("_qu", interventions$quarantine)
  JuliaCall::julia_assign("_ts", interventions$test_sensitivity)

  # Simulation control
  JuliaCall::julia_assign("_cc", as.integer(sim$cap_cases))
  JuliaCall::julia_assign("_cd", as.double(sim$cap_max_days))
  JuliaCall::julia_assign("_lp", as.double(delays$latent_period))
  JuliaCall::julia_assign("_sd", as.integer(seed))

  # Run simulation in Julia
  JuliaCall::julia_command(paste0(
    "_r = _ringbp_sim(",
    "_n,_ic,_mu,_k,_amu,_rt,",
    "_inc_t,_inc_ml,_inc_sl,_inc_sh,_inc_sc,",
    "_iso_t,_iso_ml,_iso_sl,_iso_sh,_iso_sc,",
    "_alpha,_pa,_tr,_qu,_ts,_cc,_cd,_lp,_sd)"
  ))

  # Pull results
  extinct <- as.logical(JuliaCall::julia_eval("_r.extinct"))
  total_cases <- as.integer(JuliaCall::julia_eval("_r.total_cases"))
  n_weeks <- as.integer(ceiling(sim$cap_max_days / 7))

  rows <- lapply(seq_len(n), function(i) {
    times <- as.double(JuliaCall::julia_eval(sprintf("_r.infection_times[%d]", i)))
    gens <- as.integer(JuliaCall::julia_eval(sprintf("_r.generations[%d]", i)))

    # Weekly cases
    wc <- tabulate(floor(times / 7) + 1, nbins = n_weeks + 1)

    # Per-generation case counts
    if (length(gens) > 0) {
      gen_tab <- tabulate(gens + 1, nbins = max(gens) + 1)
    } else {
      gen_tab <- integer(0)
    }

    # Effective R0: mean cases per parent across generations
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

  JuliaCall::julia_command("_r = nothing")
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
      extinct[i] <- if (!is.null(ae)) ae[i] else sd$weekly_cases[nrow(sd)] == 0
    } else {
      wks <- seq(min(extinction_week), max(extinction_week))
      rel <- sd[sd$week %in% wks, ]
      extinct[i] <- (nrow(rel) == 0 || all(rel$weekly_cases == 0)) &&
        (is.null(cap) || total < cap)
    }
  }
  data.table::data.table(sim = sims, extinct = extinct)
}

#' @export
incubation_to_generation_time <- function(
    symptom_onset_time, exposure_time, alpha, latent_period = 0
) {
  .ensure_julia()
  JuliaCall::julia_assign("_sot", as.double(symptom_onset_time))
  JuliaCall::julia_assign("_et", as.double(exposure_time))
  JuliaCall::julia_assign("_a", as.double(alpha))
  JuliaCall::julia_assign("_lp2", as.double(latent_period))
  as.double(JuliaCall::julia_eval("_incub_to_gt(_sot, _et, _a, _lp2)"))
}

# ── Internal ─────────────────────────────────────────────────────────

.dist_mean <- function(spec) {
  switch(spec$dist,
    nbinom = spec$mu,
    pois = spec$lambda,
    gamma = spec$shape * spec$scale,
    lnorm = exp(spec$meanlog + spec$sdlog^2 / 2),
    weibull = spec$scale * gamma(1 + 1 / spec$shape),
    exp = 1 / spec$shape,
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
