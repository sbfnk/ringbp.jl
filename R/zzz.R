# Julia bridge via JuliaConnectoR (TCP-based, avoids shared library conflicts)

.ringbp_env <- new.env(parent = emptyenv())
.ringbp_env$julia_initialised <- FALSE

#' Set up Julia and load EpiBranch.jl
#'
#' Call this once per R session before using simulation functions.
#' If not called explicitly, it will be called lazily on first use.
#'
#' @param epibranch_path Path to EpiBranch.jl project directory. If NULL,
#'   uses the JULIA_PROJECT environment variable or installs from GitHub.
#' @export
setup_ringbp <- function(epibranch_path = NULL) {
  if (.ringbp_env$julia_initialised) {
    message("Julia already initialised")
    return(invisible(NULL))
  }

  # Set JULIA_PROJECT so JuliaConnectoR's Julia process finds EpiBranch
  if (!is.null(epibranch_path)) {
    Sys.setenv(JULIA_PROJECT = epibranch_path)
  } else if (Sys.getenv("JULIA_PROJECT") == "") {
    # Try to install EpiBranch.jl in the default environment
    JuliaConnectoR::juliaEval('
      import Pkg
      try
        using EpiBranch
      catch
        Pkg.add(url="https://github.com/epiforecasts/EpiBranch.jl")
      end
    ')
  }

  JuliaConnectoR::juliaEval("using EpiBranch, Distributions, Random, DataFrames")

  # Load bridge functions with invokelatest to handle world age
  bridge_path <- system.file("julia", "bridge.jl", package = "ringbp.jl")
  if (nchar(bridge_path) > 0) {
    JuliaConnectoR::juliaEval(sprintf('Base.invokelatest(include, "%s")', bridge_path))
  }

  .ringbp_env$julia_initialised <- TRUE
  message("ringbp.jl ready (EpiBranch.jl loaded)")
  invisible(NULL)
}

.ensure_julia <- function() {
  if (!.ringbp_env$julia_initialised) {
    setup_ringbp()
  }
}
