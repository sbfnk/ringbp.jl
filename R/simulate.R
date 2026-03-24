#' Run a scenario simulation
#'
#' Run `n` replicate outbreak simulations for a given parameter combination.
#'
#' @param n Number of simulation replicates
#' @param initial_cases Number of index cases
#' @param offspring Offspring distribution options from [offspring_opts()]
#' @param delays Delay distribution options from [delay_opts()]
#' @param event_probs Event probability options from [event_prob_opts()]
#' @param interventions Intervention options from [intervention_opts()]
#' @param sim Simulation control options from [sim_opts()]
#' @param seed Random seed for reproducibility
#' @return A `data.table` with columns: `sim`, `cumulative_cases`, `extinct`,
#'   and attribute `cap_cases`.
#' @export
#' @examples
#' \dontrun{
#' results <- scenario_sim(
#'   n = 100,
#'   initial_cases = 5,
#'   offspring = offspring_opts(
#'     community = list(dist = "nbinom", mu = 2.5, size = 0.16)
#'   ),
#'   event_probs = event_prob_opts(symptomatic_traced = 0.5)
#' )
#' extinct_prob(results)
#' }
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

  # Build Julia call via juliaLet with R values substituted
  result <- JuliaConnectoR::juliaLet('
    results = ringbp_scenario_sim(n;
      initial_cases=initial_cases,
      offspring_mu=offspring_mu,
      offspring_k=offspring_k,
      incubation_dist_type=inc_type,
      incubation_params=Dict("meanlog" => inc_meanlog, "sdlog" => inc_sdlog,
                             "shape" => inc_shape, "scale" => inc_scale),
      isolation_dist_type=iso_type,
      isolation_params=Dict("meanlog" => iso_meanlog, "sdlog" => iso_sdlog,
                            "shape" => iso_shape, "scale" => iso_scale),
      presymptomatic_fraction=presymp,
      prob_asymptomatic=asymp,
      symptomatic_traced=traced,
      quarantine_on_trace=quarantine,
      test_sensitivity=test_sens,
      cap_cases=cap_cases,
      cap_max_days=cap_days,
      latent_period=latent,
      seed=seed,
    )
    # Extract to simple arrays
    Dict(
      "extinct" => [r["extinct"] for r in results],
      "cumulative" => [r["cumulative_cases"] for r in results],
    )
  ',
    n = as.integer(n),
    initial_cases = as.integer(initial_cases),
    offspring_mu = offspring$community$mu,
    offspring_k = offspring$community$size,
    inc_type = .dist_type(delays$incubation_period),
    inc_meanlog = .dist_param(delays$incubation_period, "meanlog"),
    inc_sdlog = .dist_param(delays$incubation_period, "sdlog"),
    inc_shape = .dist_param(delays$incubation_period, "shape"),
    inc_scale = .dist_param(delays$incubation_period, "scale"),
    iso_type = .dist_type(delays$onset_to_isolation),
    iso_meanlog = .dist_param(delays$onset_to_isolation, "meanlog"),
    iso_sdlog = .dist_param(delays$onset_to_isolation, "sdlog"),
    iso_shape = .dist_param(delays$onset_to_isolation, "shape"),
    iso_scale = .dist_param(delays$onset_to_isolation, "scale"),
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

  dt <- data.table::data.table(
    sim = seq_len(n),
    cumulative_cases = as.integer(result[["cumulative"]]),
    extinct = as.logical(result[["extinct"]])
  )
  attr(dt, "cap_cases") <- sim$cap_cases
  class(dt) <- c("ringbp_scenario", class(dt))
  dt
}

#' Run a single outbreak simulation
#'
#' @inheritParams scenario_sim
#' @return A list with `cumulative_cases` and `extinct`.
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
  results <- scenario_sim(
    n = 1, initial_cases = initial_cases,
    offspring = offspring, delays = delays,
    event_probs = event_probs, interventions = interventions,
    sim = sim, seed = seed
  )
  list(
    cumulative_cases = results$cumulative_cases[1],
    extinct = results$extinct[1]
  )
}

#' Compute extinction/containment probability
#'
#' @param scenario Result from [scenario_sim()]
#' @return Numeric probability of containment
#' @export
extinct_prob <- function(scenario) {
  cap <- attr(scenario, "cap_cases")
  if (!is.null(cap)) {
    n_extinct <- sum(scenario$extinct & scenario$cumulative_cases < cap)
  } else {
    n_extinct <- sum(scenario$extinct)
  }
  n_extinct / nrow(scenario)
}

# ── Internal helpers ─────────────────────────────────────────────────

.dist_type <- function(spec) spec$dist

.dist_param <- function(spec, name) {
  val <- spec[[name]]
  if (is.null(val)) 0.0 else as.double(val)
}
