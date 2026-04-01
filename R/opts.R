#' Create offspring distribution options
#'
#' @param community Named list with `dist` and params (e.g.
#'   `list(dist = "nbinom", mu = 2.5, size = 0.16)`), or a function `f(n)`
#'   which will be approximated as negative binomial via moment matching.
#' @param isolated Offspring for isolated cases (default: no transmission).
#'   Mapped to `residual_transmission` on the Isolation intervention as
#'   `isolated_mu / community_mu`.
#' @param asymptomatic Offspring for subclinical cases (default: same as
#'   community). Implemented via infectiousness scaling.
#' @return A list of class `ringbp_offspring_opts`
#' @export
offspring_opts <- function(
    community = list(dist = "nbinom", mu = 2.5, size = 0.16),
    isolated = list(dist = "nbinom", mu = 0, size = 1),
    asymptomatic = community
) {
  if (is.function(community)) {
    warning("Function-based offspring approximated as NegBin via moment matching")
    community <- .wrap_dist_func(community, "community")
  }
  if (is.function(isolated)) {
    warning("Function-based offspring approximated as NegBin via moment matching")
    isolated <- .wrap_dist_func(isolated, "isolated")
  }
  if (is.function(asymptomatic)) {
    warning("Function-based offspring approximated as NegBin via moment matching")
    asymptomatic <- .wrap_dist_func(asymptomatic, "asymptomatic")
  }
  # Offspring distributions must be discrete (produce integer counts)
  discrete_dists <- c("nbinom", "pois")
  for (nm in c("community", "isolated", "asymptomatic")) {
    spec <- get(nm)
    if (!is.null(spec$dist) && !(spec$dist %in% discrete_dists)) {
      stop("Offspring distribution '", nm, "' must be discrete (nbinom or pois), ",
           "got '", spec$dist, "'")
    }
  }
  structure(
    list(community = community, isolated = isolated, asymptomatic = asymptomatic),
    class = "ringbp_offspring_opts"
  )
}

#' Create delay distribution options
#'
#' @param incubation_period Named list with `dist` and params, or a function.
#' @param onset_to_isolation Named list with `dist` and params, or a function.
#' @param latent_period Minimum generation time (scalar, default 0).
#' @return A list of class `ringbp_delay_opts`
#' @export
delay_opts <- function(
    incubation_period = list(dist = "lnorm", meanlog = 1.57, sdlog = 0.65),
    onset_to_isolation = list(dist = "weibull", shape = 1.65, scale = 4.29),
    latent_period = 0
) {
  if (latent_period > 0) {
    warning("latent_period > 0: generation times will be rejection-sampled",
            " to be >= ", latent_period, call. = FALSE)
  }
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
#' @param asymptomatic Proportion subclinical (0-1)
#' @param presymptomatic_transmission Proportion of transmission before onset (0-1)
#' @param symptomatic_traced Proportion of contacts traced (0-1)
#' @return A list of class `ringbp_event_prob_opts` including computed `alpha`
#' @export
event_prob_opts <- function(
    asymptomatic = 0,
    presymptomatic_transmission = 0.15,
    symptomatic_traced = 0
) {
  stopifnot(
    asymptomatic >= 0, asymptomatic <= 1,
    presymptomatic_transmission >= 0, presymptomatic_transmission < 1,
    symptomatic_traced >= 0, symptomatic_traced <= 1
  )
  # Compute skew-normal alpha (matching ringbp's presymptomatic_transmission_to_alpha)
  alpha <- tan(pi * (0.5 - presymptomatic_transmission))

  structure(
    list(
      asymptomatic = asymptomatic,
      presymptomatic_transmission = presymptomatic_transmission,
      symptomatic_traced = symptomatic_traced,
      alpha = alpha
    ),
    class = "ringbp_event_prob_opts"
  )
}

#' Create intervention options
#'
#' @param quarantine If TRUE, traced contacts isolated before symptom onset
#' @param test_sensitivity Probability symptomatic individual tests positive
#' @return A list of class `ringbp_intervention_opts`
#' @export
intervention_opts <- function(quarantine = FALSE, test_sensitivity = 1) {
  stopifnot(is.logical(quarantine), test_sensitivity >= 0, test_sensitivity <= 1)
  structure(
    list(quarantine = quarantine, test_sensitivity = test_sensitivity),
    class = "ringbp_intervention_opts"
  )
}

#' Create simulation options
#'
#' @param cap_max_days Maximum simulation duration in days (default 350)
#' @param cap_cases Maximum cumulative cases (default 5000)
#' @return A list of class `ringbp_sim_opts`
#' @export
sim_opts <- function(cap_max_days = 350, cap_cases = 5000) {
  stopifnot(cap_max_days > 0, cap_cases > 0)
  structure(
    list(cap_max_days = cap_max_days, cap_cases = cap_cases),
    class = "ringbp_sim_opts"
  )
}

# ── Internal helpers ─────────────────────────────────────────────────

#' Wrap an R function-based distribution spec into our list format
#' (best-effort: samples to estimate mean, uses nbinom fallback)
#' @noRd
.wrap_dist_func <- function(f, name) {
  # We can't pass arbitrary R functions to Julia, so we estimate
  # the mean and dispersion from a large sample
  sample <- f(10000)
  m <- mean(sample)
  v <- var(sample)
  if (v <= m || m == 0) {
    list(dist = "nbinom", mu = m, size = 1e6)
  } else {
    k <- m^2 / (v - m)
    list(dist = "nbinom", mu = m, size = k)
  }
}
