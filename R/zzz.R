.ringbpjl_env <- new.env(parent = emptyenv())
.ringbpjl_env$julia_initialised <- FALSE

#' Set up Julia and load EpiBranch.jl
#'
#' Installs and precompiles EpiBranch.jl in a standalone Julia subprocess
#' before initialising JuliaCall. This avoids segfaults that can occur
#' when JuliaCall triggers Julia precompilation from inside its embedded
#' Julia process — a known issue, especially on Linux/macOS with Julia
#' 1.10+ when stale caches need rebuilding.
#'
#' Importantly, the subprocess uses the *same* Julia binary that JuliaCall
#' will use (resolved via `JuliaCall:::julia_locate()`), so they share a
#' depot and precompile cache. This matters on systems with multiple Julia
#' installations (e.g. homebrew + juliaup).
#'
#' @param install If TRUE, install EpiBranch.jl if not found.
#' @export
setup_ringbpjl <- function(install = TRUE) {
  if (.ringbpjl_env$julia_initialised) return(invisible(NULL))

  # Step 1: find the Julia binary JuliaCall would use, without
  # actually starting JuliaCall (which can segfault on stale caches).
  julia_bin <- .find_julia_bin()
  if (!nzchar(julia_bin) || !file.exists(julia_bin)) {
    stop("Could not find Julia. Install from https://julialang.org/ ",
         "(juliaup recommended) or set JULIA_HOME.", call. = FALSE)
  }

  # Step 2: ensure EpiBranch is installed and its precompile cache is fresh.
  # `using EpiBranch` in a subprocess triggers any needed precompilation
  # without crashing R.
  ok <- .julia_subprocess(julia_bin, "using EpiBranch", check = FALSE)
  if (!ok) {
    if (install) {
      message("Installing EpiBranch.jl...")
      .julia_subprocess(julia_bin, paste(
        'import Pkg;',
        'Pkg.add(url="https://github.com/epiforecasts/EpiBranch.jl");',
        'using EpiBranch'
      ))
    } else {
      stop("EpiBranch.jl is not installed and install = FALSE", call. = FALSE)
    }
  }

  # Step 3: initialise JuliaCall — EpiBranch's cache is now warm so
  # `using EpiBranch` from inside JuliaCall is safe.
  suppressWarnings(JuliaCall::julia_setup())
  JuliaCall::julia_eval("using EpiBranch")
  JuliaCall::julia_eval("using Distributions, Random")

  # Step 4: load Julia bridge files wrapped in begin...end blocks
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

#' Find the Julia binary that JuliaCall would use.
#' Prefers JuliaCall's own detection logic, falls back to PATH.
#' @noRd
.find_julia_bin <- function() {
  bindir <- tryCatch(JuliaCall:::julia_locate(), error = function(e) NULL)
  if (!is.null(bindir) && nzchar(bindir)) {
    exe <- if (.Platform$OS.type == "windows") "julia.exe" else "julia"
    bin <- file.path(bindir, exe)
    if (file.exists(bin)) return(bin)
  }
  Sys.which("julia")
}

#' Run a Julia command in a subprocess
#' @param check If TRUE, error on non-zero exit. Otherwise return TRUE/FALSE.
#' @noRd
.julia_subprocess <- function(julia_bin, code, check = TRUE) {
  res <- suppressWarnings(system2(
    julia_bin,
    args = c("--startup-file=no", "-e", shQuote(code)),
    stdout = if (check) "" else FALSE,
    stderr = if (check) "" else FALSE
  ))
  status <- if (is.numeric(res)) res else attr(res, "status")
  ok <- is.null(status) || status == 0
  if (check && !ok) {
    stop("Julia subprocess failed (exit ", status, "). Code:\n", code,
         call. = FALSE)
  }
  ok
}

.ensure_julia <- function() {
  if (!.ringbpjl_env$julia_initialised) setup_ringbpjl()
}
