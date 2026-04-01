#' Create offspring distribution options
#'
#' @param community Distribution spec: `list(dist = "NegBin", 2.5, 0.16)`.
#'   Uses Julia/Distributions.jl names and positional params. R-style aliases
#'   (nbinom, pois) are also accepted.
#' @param isolated Offspring for isolated cases (default: no transmission).
#'   Mapped to `post_isolation_transmission` on the Isolation intervention as
#'   `isolated_mean / community_mean`.
#' @param asymptomatic Offspring for subclinical cases (default: same as
#'   community). Uses a separate offspring distribution per individual.
#' @return A list of class `ringbp_offspring_opts`
#' @export
offspring_opts <- function(
    community = list(dist = "NegBin", 2.5, 0.16),
    isolated = list(dist = "Poisson", 0),
    asymptomatic = community
) {
  structure(
    list(community = community, isolated = isolated, asymptomatic = asymptomatic),
    class = "ringbp_offspring_opts"
  )
}

#' Create delay distribution options
#'
#' @param incubation_period Distribution spec (see [offspring_opts()] for
#'   format). Default: `LogNormal(1.57, 0.65)`.
#' @param onset_to_isolation Distribution spec. Default: `Weibull(1.65, 4.29)`.
#' @param latent_period Minimum generation time (scalar, default 0).
#' @return A list of class `ringbp_delay_opts`
#' @export
delay_opts <- function(
    incubation_period = list(dist = "LogNormal", 1.57, 0.65),
    onset_to_isolation = list(dist = "Weibull", 1.65, 4.29),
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

# R-style distribution name aliases → Julia/Distributions.jl names
.DIST_ALIASES <- c(
  nbinom = "NegBin", pois = "Poisson",
  lnorm = "LogNormal", weibull = "Weibull",
  gamma = "Gamma", exp = "Exponential"
)

#' Normalise a distribution spec: resolve aliases, extract type and args
#' @param spec A list with `dist` and positional or named params
#' @return List with `type` (Julia name) and `args` (numeric vector)
#' @noRd
.normalise_dist <- function(spec) {
  if (is.null(spec$dist)) stop("Distribution spec must have a 'dist' field")
  type <- spec$dist
  # Resolve R-style aliases
  if (type %in% names(.DIST_ALIASES)) type <- .DIST_ALIASES[[type]]
  # Extract positional params (everything except 'dist')
  args <- as.double(unlist(spec[names(spec) != "dist"]))
  list(type = type, args = args)
}

#' Compute the mean of a distribution spec via Julia
#' @noRd
.dist_mean <- function(spec) {
  d <- .normalise_dist(spec)
  JuliaCall::julia_call("_jl_dist_mean", d$type, d$args)
}

