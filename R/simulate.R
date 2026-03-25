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
#'   `cumulative`, `effective_r0`. Attributes: `extinct`, `cap_cases`.
#' @export
scenario_sim <- function(
    n = 100, initial_cases = 5,
    offspring = offspring_opts(), delays = delay_opts(),
    event_probs = event_prob_opts(), interventions = intervention_opts(),
    sim = sim_opts(), seed = sample.int(.Machine$integer.max, 1)
) {
  .ensure_julia()

  dp <- function(spec, name) {
    v <- spec[[name]]; if (is.null(v)) 0.0 else as.double(v)
  }

  # Assign scalar parameters to Julia
  JuliaCall::julia_assign("_n", as.integer(n))
  JuliaCall::julia_assign("_ic", as.integer(initial_cases))
  JuliaCall::julia_assign("_mu", offspring$community$mu)
  JuliaCall::julia_assign("_k", offspring$community$size)
  JuliaCall::julia_assign("_asymp_mu", offspring$asymptomatic$mu)
  JuliaCall::julia_assign("_asymp_k", offspring$asymptomatic$size)
  JuliaCall::julia_assign("_alpha", event_probs$alpha)
  JuliaCall::julia_assign("_asymp", event_probs$asymptomatic)
  JuliaCall::julia_assign("_traced", event_probs$symptomatic_traced)
  JuliaCall::julia_assign("_quarantine", interventions$quarantine)
  JuliaCall::julia_assign("_test_sens", interventions$test_sensitivity)
  JuliaCall::julia_assign("_cap_cases", as.integer(sim$cap_cases))
  JuliaCall::julia_assign("_cap_days", as.double(sim$cap_max_days))
  JuliaCall::julia_assign("_latent", as.double(delays$latent_period))
  JuliaCall::julia_assign("_seed", as.integer(seed))

  # Build Dict and run in Julia
  JuliaCall::julia_command(sprintf('
    _result = run_scenarios(Dict{String,Any}(
      "n"=>_n, "initial_cases"=>_ic,
      "offspring_mu"=>_mu, "offspring_k"=>_k,
      "asymptomatic_mu"=>_asymp_mu, "asymptomatic_k"=>_asymp_k,
      "inc_type"=>"%s",
      "inc_params"=>Dict("meanlog"=>%.6f,"sdlog"=>%.6f,"shape"=>%.6f,"scale"=>%.6f),
      "iso_type"=>"%s",
      "iso_params"=>Dict("meanlog"=>%.6f,"sdlog"=>%.6f,"shape"=>%.6f,"scale"=>%.6f),
      "alpha"=>_alpha, "prob_asymptomatic"=>_asymp,
      "symptomatic_traced"=>_traced, "quarantine"=>_quarantine,
      "test_sensitivity"=>_test_sens, "cap_cases"=>_cap_cases,
      "cap_max_days"=>_cap_days, "latent_period"=>_latent, "seed"=>_seed))',
    delays$incubation_period$dist,
    dp(delays$incubation_period,"meanlog"), dp(delays$incubation_period,"sdlog"),
    dp(delays$incubation_period,"shape"), dp(delays$incubation_period,"scale"),
    delays$onset_to_isolation$dist,
    dp(delays$onset_to_isolation,"meanlog"), dp(delays$onset_to_isolation,"sdlog"),
    dp(delays$onset_to_isolation,"shape"), dp(delays$onset_to_isolation,"scale")
  ))

  # Pull flat arrays back to R
  n_sims <- as.integer(n)
  dt <- data.table::data.table(
    sim = as.integer(JuliaCall::julia_eval('_result["sim"]')),
    week = as.integer(JuliaCall::julia_eval('_result["week"]')),
    weekly_cases = as.integer(JuliaCall::julia_eval('_result["weekly_cases"]')),
    cumulative = as.integer(JuliaCall::julia_eval('_result["cumulative"]')),
    effective_r0 = as.double(JuliaCall::julia_eval('_result["effective_r0"]'))
  )

  # Add cases_per_gen as a list column (one vector per sim, repeated per week)
  cpg_list <- lapply(seq_len(n_sims), function(i) {
    as.integer(JuliaCall::julia_eval(sprintf('_result["cases_per_gen"][%d]', i)))
  })
  dt[, cases_per_gen := cpg_list[sim]]

  attr(dt, "cap_cases") <- sim$cap_cases
  attr(dt, "extinct") <- as.logical(JuliaCall::julia_eval('_result["extinct"]'))

  JuliaCall::julia_command("_cfg = nothing; _result = nothing")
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
        total < cap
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
  JuliaCall::julia_assign("_alpha", as.double(alpha))
  JuliaCall::julia_assign("_lp", as.double(latent_period))
  as.double(JuliaCall::julia_eval("incub_to_gt(_sot, _et, _alpha, _lp)"))
}

# ── Internal ─────────────────────────────────────────────────────────

.build_config <- function(n, initial_cases, offspring, delays,
                           event_probs, interventions, sim, seed) {
  dp <- function(spec, name) {
    v <- spec[[name]]; if (is.null(v)) 0.0 else as.double(v)
  }
  list(
    n = as.integer(n), initial_cases = as.integer(initial_cases),
    offspring_mu = offspring$community$mu,
    offspring_k = offspring$community$size,
    inc_type = delays$incubation_period$dist,
    inc_params = list(
      meanlog = dp(delays$incubation_period, "meanlog"),
      sdlog = dp(delays$incubation_period, "sdlog"),
      shape = dp(delays$incubation_period, "shape"),
      scale = dp(delays$incubation_period, "scale")
    ),
    iso_type = delays$onset_to_isolation$dist,
    iso_params = list(
      meanlog = dp(delays$onset_to_isolation, "meanlog"),
      sdlog = dp(delays$onset_to_isolation, "sdlog"),
      shape = dp(delays$onset_to_isolation, "shape"),
      scale = dp(delays$onset_to_isolation, "scale")
    ),
    presymptomatic_fraction = event_probs$presymptomatic_transmission,
    prob_asymptomatic = event_probs$asymptomatic,
    symptomatic_traced = event_probs$symptomatic_traced,
    quarantine = interventions$quarantine,
    test_sensitivity = interventions$test_sensitivity,
    cap_cases = as.integer(sim$cap_cases),
    cap_max_days = as.double(sim$cap_max_days),
    latent_period = as.double(delays$latent_period),
    seed = as.integer(seed)
  )
}
