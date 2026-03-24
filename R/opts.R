#' Create offspring distribution options
#'
#' @param community Offspring distribution for non-isolated cases.
#'   A named list with `dist` (e.g. "nbinom") and params (e.g. `mu`, `size`).
#' @param isolated Offspring distribution for isolated cases (default: no
#'   transmission).
#' @param asymptomatic Offspring distribution for subclinical cases
#'   (default: same as community).
#' @return A list of class `ringbp_offspring_opts`
#' @export
#' @examples
#' offspring_opts(community = list(dist = "nbinom", mu = 2.5, size = 0.16))
offspring_opts <- function(
    community = list(dist = "nbinom", mu = 2.5, size = 0.16),
    isolated = list(dist = "nbinom", mu = 0, size = 1),
    asymptomatic = community
) {
  structure(
    list(community = community, isolated = isolated, asymptomatic = asymptomatic),
    class = "ringbp_offspring_opts"
  )
}

#' Create delay distribution options
#'
#' @param incubation_period Named list with `dist` and params
#'   (e.g. `list(dist = "weibull", shape = 2.32, scale = 6.49)`)
#' @param onset_to_isolation Named list with `dist` and params
#' @param latent_period Minimum generation time (scalar, default 0)
#' @return A list of class `ringbp_delay_opts`
#' @export
#' @examples
#' delay_opts(
#'   incubation_period = list(dist = "weibull", shape = 2.32, scale = 6.49),
#'   onset_to_isolation = list(dist = "weibull", shape = 1.65, scale = 4.29)
#' )
delay_opts <- function(
    incubation_period = list(dist = "lnorm", meanlog = 1.57, sdlog = 0.65),
    onset_to_isolation = list(dist = "weibull", shape = 1.65, scale = 4.29),
    latent_period = 0
) {
  structure(
    list(
      incubation_period = incubation_period,
      onset_to_isolation = onset_to_isolation,
      latent_period = latent_period
    ),
    class = "ringbp_delay_opts"
  )
}

#' Create event probability options
#'
#' @param asymptomatic Proportion of infections that are subclinical
#' @param presymptomatic_transmission Proportion of transmission before
#'   symptom onset
#' @param symptomatic_traced Proportion of contacts traced
#' @return A list of class `ringbp_event_prob_opts`
#' @export
event_prob_opts <- function(
    asymptomatic = 0,
    presymptomatic_transmission = 0.15,
    symptomatic_traced = 0
) {
  structure(
    list(
      asymptomatic = asymptomatic,
      presymptomatic_transmission = presymptomatic_transmission,
      symptomatic_traced = symptomatic_traced
    ),
    class = "ringbp_event_prob_opts"
  )
}

#' Create intervention options
#'
#' @param quarantine If TRUE, traced contacts can be isolated before
#'   symptom onset
#' @param test_sensitivity Probability a symptomatic individual tests
#'   positive
#' @return A list of class `ringbp_intervention_opts`
#' @export
intervention_opts <- function(quarantine = FALSE, test_sensitivity = 1) {
  structure(
    list(quarantine = quarantine, test_sensitivity = test_sensitivity),
    class = "ringbp_intervention_opts"
  )
}

#' Create simulation options
#'
#' @param cap_max_days Maximum simulation duration in days
#' @param cap_cases Maximum cumulative cases
#' @return A list of class `ringbp_sim_opts`
#' @export
sim_opts <- function(cap_max_days = 350, cap_cases = 5000) {
  structure(
    list(cap_max_days = cap_max_days, cap_cases = cap_cases),
    class = "ringbp_sim_opts"
  )
}
