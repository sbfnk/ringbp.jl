.ringbpjl_env <- new.env(parent = emptyenv())

#' Set up Julia and load EpiBranch.jl
#'
#' Activates the bundled `inst/julia/` project (which pins EpiBranch.jl,
#' Distributions, and Random at the versions tested with this package),
#' starts the JuliaConnectoR server, and loads the bridge code.
#' Idempotent: subsequent calls are no-ops. Heavy lifting is delegated
#' to [juliaready::julia_ready()] and [juliaready::julia_load_bridge()].
#'
#' @param install Unused; kept for backward compatibility. The project
#'   manifest now controls what is installed.
#' @export
setup_ringbpjl <- function(install = TRUE) {
  juliaready::julia_ready(
    packages  = c("EpiBranch", "Distributions", "Random"),
    state_env = .ringbpjl_env,
    project   = system.file("julia", package = "ringbpjl"),
    install   = FALSE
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
