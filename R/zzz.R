.ringbp_env <- new.env(parent = emptyenv())
.ringbp_env$julia_initialised <- FALSE

#' Set up Julia and load EpiBranch.jl
#' @param epibranch_path Path to EpiBranch.jl project (NULL installs from GitHub)
#' @export
setup_ringbp <- function(epibranch_path = NULL) {
  if (.ringbp_env$julia_initialised) return(invisible(NULL))

  if (!is.null(epibranch_path)) {
    Sys.setenv(JULIA_PROJECT = epibranch_path)
  } else if (Sys.getenv("JULIA_PROJECT") == "") {
    JuliaConnectoR::juliaEval('
      import Pkg
      try using EpiBranch catch
        Pkg.add(url="https://github.com/epiforecasts/EpiBranch.jl")
      end')
  }

  JuliaConnectoR::juliaEval("using EpiBranch, Distributions, Random, DataFrames")

  bridge <- system.file("julia", "bridge.jl", package = "ringbp.jl")
  if (nchar(bridge) > 0) JuliaConnectoR::juliaEval(sprintf('include("%s")', bridge))

  .ringbp_env$julia_initialised <- TRUE
  message("ringbp.jl ready")
  invisible(NULL)
}

.ensure_julia <- function() {
  if (!.ringbp_env$julia_initialised) setup_ringbp()
}
