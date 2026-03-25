.ringbp_env <- new.env(parent = emptyenv())
.ringbp_env$julia_initialised <- FALSE

#' Set up Julia and load EpiBranch.jl
#'
#' EpiBranch.jl must be installed in the default Julia environment
#' (not a project environment). Install it with:
#' `julia -e 'using Pkg; Pkg.add(url="https://github.com/epiforecasts/EpiBranch.jl")'`
#'
#' @param install If TRUE (default), install EpiBranch.jl if not found
#' @export
setup_ringbp <- function(install = TRUE) {
  if (.ringbp_env$julia_initialised) return(invisible(NULL))

  suppressWarnings(JuliaCall::julia_setup())

  if (install) {
    tryCatch(
      JuliaCall::julia_eval("using EpiBranch"),
      error = function(e) {
        message("Installing EpiBranch.jl...")
        JuliaCall::julia_eval(
          'import Pkg; Pkg.add(url="https://github.com/epiforecasts/EpiBranch.jl")'
        )
        JuliaCall::julia_eval("using EpiBranch")
      }
    )
  } else {
    JuliaCall::julia_eval("using EpiBranch")
  }
  JuliaCall::julia_eval("using Distributions, Random, DataFrames")

  bridge <- system.file("julia", "bridge.jl", package = "ringbp.jl")
  if (nchar(bridge) > 0) {
    JuliaCall::julia_command(sprintf('include("%s")', bridge))
  }

  .ringbp_env$julia_initialised <- TRUE
  message("ringbp.jl ready")
  invisible(NULL)
}

.ensure_julia <- function() {
  if (!.ringbp_env$julia_initialised) setup_ringbp()
}
