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

  result <- juliaLet('
    Base.invokelatest() do
      run_scenarios(Dict{String,Any}(
        "n"=>n, "initial_cases"=>ic, "offspring_mu"=>mu, "offspring_k"=>k,
        "inc_type"=>inc_t,
        "inc_params"=>Dict("meanlog"=>inc_ml,"sdlog"=>inc_sl,"shape"=>inc_sh,"scale"=>inc_sc),
        "iso_type"=>iso_t,
        "iso_params"=>Dict("meanlog"=>iso_ml,"sdlog"=>iso_sl,"shape"=>iso_sh,"scale"=>iso_sc),
        "presymptomatic_fraction"=>presymp, "prob_asymptomatic"=>asymp,
        "symptomatic_traced"=>traced, "quarantine"=>quarantine,
        "test_sensitivity"=>test_sens, "cap_cases"=>cap_cases,
        "cap_max_days"=>cap_days, "latent_period"=>latent, "seed"=>seed))
    end',
    n=as.integer(n), ic=as.integer(initial_cases),
    mu=offspring$community$mu, k=offspring$community$size,
    inc_t=delays$incubation_period$dist,
    inc_ml=dp(delays$incubation_period,"meanlog"),
    inc_sl=dp(delays$incubation_period,"sdlog"),
    inc_sh=dp(delays$incubation_period,"shape"),
    inc_sc=dp(delays$incubation_period,"scale"),
    iso_t=delays$onset_to_isolation$dist,
    iso_ml=dp(delays$onset_to_isolation,"meanlog"),
    iso_sl=dp(delays$onset_to_isolation,"sdlog"),
    iso_sh=dp(delays$onset_to_isolation,"shape"),
    iso_sc=dp(delays$onset_to_isolation,"scale"),
    presymp=event_probs$presymptomatic_transmission,
    asymp=event_probs$asymptomatic, traced=event_probs$symptomatic_traced,
    quarantine=interventions$quarantine, test_sens=interventions$test_sensitivity,
    cap_cases=as.integer(sim$cap_cases), cap_days=as.double(sim$cap_max_days),
    latent=as.double(delays$latent_period), seed=as.integer(seed))

  jv <- function(x) if (inherits(x,"JuliaProxy")) juliaGet(x) else x

  dt <- data.table(
    sim = as.integer(jv(result[["sim"]])),
    week = as.integer(jv(result[["week"]])),
    weekly_cases = as.integer(jv(result[["weekly_cases"]])),
    cumulative = as.integer(jv(result[["cumulative"]])),
    effective_r0 = as.double(jv(result[["effective_r0"]])))
  attr(dt, "cap_cases") <- sim$cap_cases
  attr(dt, "extinct") <- as.logical(jv(result[["extinct"]]))
  dt
}

#' @rdname scenario_sim
#' @export
outbreak_model <- function(
    initial_cases = 5, offspring = offspring_opts(), delays = delay_opts(),
    event_probs = event_prob_opts(), interventions = intervention_opts(),
    sim = sim_opts(), seed = sample.int(.Machine$integer.max, 1)
) {
  ss <- scenario_sim(n=1, initial_cases=initial_cases, offspring=offspring,
    delays=delays, event_probs=event_probs, interventions=interventions,
    sim=sim, seed=seed)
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
      extinct[i] <- nrow(rel) == 0 || all(rel$weekly_cases == 0)
    }
  }
  data.table(sim = sims, extinct = extinct)
}

#' @export
incubation_to_generation_time <- function(
    symptom_onset_time, exposure_time, alpha, latent_period = 0
) {
  .ensure_julia()
  as.double(juliaLet(
    "Base.invokelatest(incub_to_gt, sot, et, a, lp)",
    sot=as.double(symptom_onset_time), et=as.double(exposure_time),
    a=as.double(alpha), lp=as.double(latent_period)))
}
