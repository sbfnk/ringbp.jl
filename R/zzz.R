.ringbp_env <- new.env(parent = emptyenv())
.ringbp_env$julia_initialised <- FALSE

#' Set up Julia and load EpiBranch.jl
#' @param install If TRUE, install EpiBranch.jl if not found
#' @export
setup_ringbp <- function(install = TRUE) {
  if (.ringbp_env$julia_initialised) return(invisible(NULL))
  suppressWarnings(JuliaCall::julia_setup())

  if (install) {
    tryCatch(JuliaCall::julia_eval("using EpiBranch"), error = function(e) {
      message("Installing EpiBranch.jl...")
      JuliaCall::julia_eval(
        'import Pkg; Pkg.add(url="https://github.com/epiforecasts/EpiBranch.jl")')
      JuliaCall::julia_eval("using EpiBranch")
    })
  } else {
    JuliaCall::julia_eval("using EpiBranch")
  }
  JuliaCall::julia_eval("using Distributions, Random, DataFrames")

  # Load Julia bridge files one at a time
  # (include() has world-age issues; large julia_eval() crashes;
  # loading each file separately works)
  julia_dir <- system.file("julia", package = "ringbp.jl")
  for (f in c("dist_lookup.jl", "simulate.jl", "generation_time.jl")) {
    path <- file.path(julia_dir, f)
    if (file.exists(path)) {
      code <- paste(readLines(path), collapse = "\n")
      JuliaCall::julia_eval(code)
    }
  }

  .ringbp_env$julia_initialised <- TRUE
  message("ringbp.jl ready")
  invisible(NULL)
}

.ensure_julia <- function() {
  if (!.ringbp_env$julia_initialised) setup_ringbp()
}
