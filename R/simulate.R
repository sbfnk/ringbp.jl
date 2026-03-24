#' Run a scenario simulation
#'
#' @param n Number of simulation replicates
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
    n = 100,
    initial_cases = 5,
    offspring = offspring_opts(),
    delays = delay_opts(),
    event_probs = event_prob_opts(),
    interventions = intervention_opts(),
    sim = sim_opts(),
    seed = sample.int(.Machine$integer.max, 1)
) {
  .ensure_julia()

  result <- JuliaConnectoR::juliaLet('
    ringbp_batch_flat(n;
      initial_cases=initial_cases,
      offspring_mu=offspring_mu, offspring_k=offspring_k,
      incubation_dist_type=inc_type,
      incubation_params=Dict("meanlog"=>inc_ml, "sdlog"=>inc_sl,
                             "shape"=>inc_sh, "scale"=>inc_sc),
      isolation_dist_type=iso_type,
      isolation_params=Dict("meanlog"=>iso_ml, "sdlog"=>iso_sl,
                            "shape"=>iso_sh, "scale"=>iso_sc),
      presymptomatic_fraction=presymp, prob_asymptomatic=asymp,
      symptomatic_traced=traced, quarantine_on_trace=quarantine,
      test_sensitivity=test_sens, cap_cases=cap_cases,
      cap_max_days=cap_days, latent_period=latent, seed=seed)
  ',
    n = as.integer(n),
    initial_cases = as.integer(initial_cases),
    offspring_mu = offspring$community$mu,
    offspring_k = offspring$community$size,
    inc_type = .dist_type(delays$incubation_period),
    inc_ml = .dist_param(delays$incubation_period, "meanlog"),
    inc_sl = .dist_param(delays$incubation_period, "sdlog"),
    inc_sh = .dist_param(delays$incubation_period, "shape"),
    inc_sc = .dist_param(delays$incubation_period, "scale"),
    iso_type = .dist_type(delays$onset_to_isolation),
    iso_ml = .dist_param(delays$onset_to_isolation, "meanlog"),
    iso_sl = .dist_param(delays$onset_to_isolation, "sdlog"),
    iso_sh = .dist_param(delays$onset_to_isolation, "shape"),
    iso_sc = .dist_param(delays$onset_to_isolation, "scale"),
    presymp = event_probs$presymptomatic_transmission,
    asymp = event_probs$asymptomatic,
    traced = event_probs$symptomatic_traced,
    quarantine = interventions$quarantine,
    test_sens = interventions$test_sensitivity,
    cap_cases = as.integer(sim$cap_cases),
    cap_days = as.double(sim$cap_max_days),
    latent = as.double(delays$latent_period),
    seed = as.integer(seed)
  )

  # Build data.table from flat Julia arrays (single transfer)
  dt <- data.table::data.table(
    sim = as.integer(.jl_vec(result[["sim"]])),
    week = as.integer(.jl_vec(result[["week"]])),
    weekly_cases = as.integer(.jl_vec(result[["weekly_cases"]])),
    cumulative = as.integer(.jl_vec(result[["cumulative"]])),
    effective_r0 = as.double(.jl_vec(result[["effective_r0"]]))
  )

  extinct_vec <- as.logical(.jl_vec(result[["extinct"]]))
  attr(dt, "cap_cases") <- sim$cap_cases
  attr(dt, "extinct") <- extinct_vec
  dt
}

#' Run a single outbreak simulation
#'
#' @inheritParams scenario_sim
#' @return A `data.table` with columns: `week`, `weekly_cases`, `cumulative`,
#'   `effective_r0`. Attribute: `extinct`.
#' @export
outbreak_model <- function(
    initial_cases = 5,
    offspring = offspring_opts(),
    delays = delay_opts(),
    event_probs = event_prob_opts(),
    interventions = intervention_opts(),
    sim = sim_opts(),
    seed = sample.int(.Machine$integer.max, 1)
) {
  ss <- scenario_sim(
    n = 1, initial_cases = initial_cases,
    offspring = offspring, delays = delays,
    event_probs = event_probs, interventions = interventions,
    sim = sim, seed = seed
  )
  dt <- ss[ss$sim == 1, -"sim"]
  attr(dt, "extinct") <- attr(ss, "extinct")[1]
  dt
}

#' Compute extinction probability
#'
#' @param scenario Result from [scenario_sim()]
#' @param extinction_week Optional week or week range for extinction detection
#' @return Numeric containment probability
#' @export
extinct_prob <- function(scenario, extinction_week = NULL) {
  mean(detect_extinct(scenario, extinction_week)$extinct)
}

#' Detect extinction per simulation
#'
#' @param scenario Result from [scenario_sim()]
#' @param extinction_week Optional week or week range
#' @return A `data.table` with columns `sim` and `extinct`
#' @export
detect_extinct <- function(scenario, extinction_week = NULL) {
  cap <- attr(scenario, "cap_cases")
  sims <- sort(unique(scenario$sim))
  n <- length(sims)
  extinct <- logical(n)

  for (i in seq_along(sims)) {
    s <- sims[i]
    sim_data <- scenario[scenario$sim == s, ]
    total <- max(sim_data$cumulative)

    if (!is.null(cap) && total >= cap) {
      extinct[i] <- FALSE
    } else if (is.null(extinction_week)) {
      attr_ext <- attr(scenario, "extinct")
      extinct[i] <- if (!is.null(attr_ext)) attr_ext[i] else {
        sim_data$weekly_cases[nrow(sim_data)] == 0
      }
    } else {
      wks <- if (length(extinction_week) == 1) {
        extinction_week
      } else {
        seq(min(extinction_week), max(extinction_week))
      }
      relevant <- sim_data[sim_data$week %in% wks, ]
      extinct[i] <- nrow(relevant) == 0 || all(relevant$weekly_cases == 0)
    }
  }

  data.table::data.table(sim = sims, extinct = extinct)
}

#' Convert incubation period to generation time
#'
#' @param symptom_onset_time Numeric vector of symptom onset times
#' @param exposure_time Numeric vector of exposure times
#' @param alpha Skew-normal alpha parameter
#' @param latent_period Minimum generation time (default 0)
#' @return Numeric vector of generation times
#' @export
incubation_to_generation_time <- function(
    symptom_onset_time, exposure_time, alpha, latent_period = 0
) {
  .ensure_julia()
  as.double(JuliaConnectoR::juliaLet(
    "ringbp_incubation_to_gt(sot, et, alpha, lp)",
    sot = as.double(symptom_onset_time),
    et = as.double(exposure_time),
    alpha = as.double(alpha),
    lp = as.double(latent_period)
  ))
}

# ── Internal helpers ─────────────────────────────────────────────────

.dist_type <- function(spec) spec$dist

.dist_param <- function(spec, name) {
  val <- spec[[name]]
  if (is.null(val)) 0.0 else as.double(val)
}

# Safe Julia-to-R: handles both proxy objects and already-converted values
.jl_vec <- function(x) {
  if (inherits(x, "JuliaProxy")) {
    JuliaConnectoR::juliaGet(x)
  } else {
    x
  }
}
