.ringbpjl_env <- new.env(parent = emptyenv())
.ringbpjl_env$julia_initialised <- FALSE

#' Set up Julia and load EpiBranch.jl
#'
#' Pre-compiles EpiBranch.jl in a standalone Julia subprocess before loading
#' it via JuliaCall. This avoids a segfault that can occur when JuliaCall
#' tries to load a package whose precompile cache is missing or stale (a
#' known interaction between JuliaCall and recent Julia versions, including
#' 1.10+ on Linux). After the standalone precompile, the subsequent
#' `using EpiBranch` from JuliaCall just loads the cached image and is safe.
#'
#' @param install If TRUE, install EpiBranch.jl if not found.
#' @param julia_bin Path to the `julia` executable (default: search PATH).
#' @export
setup_ringbpjl <- function(install = TRUE, julia_bin = Sys.which("julia")) {
  if (.ringbpjl_env$julia_initialised) return(invisible(NULL))

  # Step 1: precompile EpiBranch.jl in a standalone Julia subprocess.
  # This avoids the JuliaCall + Julia precompile-cache segfault.
  if (nzchar(julia_bin) && file.exists(julia_bin)) {
    .precompile_epibranch(julia_bin, install = install)
  } else {
    warning("julia executable not found; skipping standalone precompile. ",
            "If setup_ringbpjl() crashes, run `julia -e 'using EpiBranch'` ",
            "manually first to populate the precompile cache.",
            call. = FALSE)
  }

  # Step 2: initialise JuliaCall and load packages from the warm cache.
  suppressWarnings(JuliaCall::julia_setup())
  JuliaCall::julia_eval("using EpiBranch")
  JuliaCall::julia_eval("using Distributions, Random")

  # Step 3: load Julia bridge files wrapped in begin...end blocks
  # (include() has world-age issues; bare multi-function eval crashes).
  julia_dir <- system.file("julia", package = "ringbpjl")
  for (f in c("dist_lookup.jl", "simulate.jl", "generation_time.jl")) {
    path <- file.path(julia_dir, f)
    if (file.exists(path)) {
      code <- paste(readLines(path), collapse = "\n")
      JuliaCall::julia_eval(paste0("begin\n", code, "\nend"))
    }
  }

  .ringbpjl_env$julia_initialised <- TRUE
  message("ringbpjl ready")
  invisible(NULL)
}

#' @noRd
.precompile_epibranch <- function(julia_bin, install) {
  # Try `using EpiBranch` directly; if that fails and install=TRUE, install it.
  res <- system2(julia_bin, args = c("--startup-file=no", "-e", shQuote("using EpiBranch")),
                 stdout = TRUE, stderr = TRUE)
  status <- attr(res, "status")
  if (!is.null(status) && status != 0) {
    if (install) {
      message("Installing EpiBranch.jl...")
      install_cmd <- 'import Pkg; Pkg.add(url="https://github.com/epiforecasts/EpiBranch.jl"); using EpiBranch'
      system2(julia_bin, args = c("--startup-file=no", "-e", shQuote(install_cmd)),
              stdout = "", stderr = "")
    } else {
      stop("EpiBranch.jl is not installed and install = FALSE")
    }
  }
  invisible(NULL)
}

.ensure_julia <- function() {
  if (!.ringbpjl_env$julia_initialised) setup_ringbpjl()
}
