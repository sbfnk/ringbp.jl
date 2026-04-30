.ringbpjl_env <- new.env(parent = emptyenv())

#' Set up Julia and load EpiBranch.jl
#'
#' Initialises Julia and loads the Julia-side bridge code. Idempotent:
#' subsequent calls are no-ops. Heavy lifting is delegated to
#' [juliaready::julia_ready()] and [juliaready::julia_load_bridge()].
#'
#' @param install If `TRUE`, install EpiBranch.jl if not found.
#' @export
setup_ringbpjl <- function(install = TRUE) {
  juliaready::julia_ready(
    packages  = c("EpiBranch", "Distributions", "Random"),
    github    = c(EpiBranch = "epiforecasts/EpiBranch.jl"),
    state_env = .ringbpjl_env,
    install   = install
  )
  juliaready::julia_load_bridge(
    package = "ringbpjl",
    files   = c("dist_lookup.jl", "simulate.jl", "generation_time.jl")
  )
  message("ringbpjl ready")
  invisible(NULL)
}

.ensure_julia <- function() {
  juliaready::ensure_julia(.ringbpjl_env, setup_ringbpjl)
}
