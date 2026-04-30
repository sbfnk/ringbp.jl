# ringbpjl

R package providing the [ringbp](https://github.com/epiforecasts/ringbp) API for simulating branching process outbreaks with interventions, powered by the [EpiBranch.jl](https://epiforecasts.io/EpiBranch.jl/dev/) Julia simulation engine.

The package is named `ringbpjl` (not `ringbp`) so that installing it does not overwrite the original [ringbp](https://github.com/epiforecasts/ringbp) R package — you can have both installed side by side.

> ⚠️ **Experimental.** This package is a research prototype exploring Julia as a backend. For production use, please use the original [ringbp R package](https://github.com/epiforecasts/ringbp).

## Why?

This package explores using Julia as a simulation backend for the ringbp interface. Julia can offer significant performance advantages for computationally intensive simulations, which is particularly relevant for large parameter sweeps. The familiar ringbp API is preserved so that existing workflows carry over.

## Installation

You need Julia installed ([juliaup](https://github.com/JuliaLang/juliaup) recommended):

```bash
curl -fsSL https://install.julialang.org | sh
```

Then install the R package:

```r
# install.packages("remotes")
remotes::install_github("sbfnk/ringbp.jl")
```

The first call to `setup_ringbpjl()` will install EpiBranch.jl and pre-compile it. This takes ~1 minute the first time but is cached afterwards.

### Troubleshooting

If `setup_ringbpjl()` fails or R crashes during Julia setup, the most likely cause is a stale or missing Julia precompile cache for EpiBranch.jl interacting badly with JuliaCall. The package now precompiles EpiBranch in a standalone Julia subprocess to avoid this, but if you bypass that (e.g. `julia_bin = ""`), you can fix it manually by running once from a terminal:

```bash
julia -e 'using EpiBranch'
```

then retrying `setup_ringbpjl()`.

## Quick start

```r
library(ringbpjl)

# First call initialises Julia (takes ~30s, subsequent calls are fast)
results <- scenario_sim(
  n = 500,
  initial_cases = 5,
  offspring = offspring_opts(
    community = list(dist = "NegBin", 2.5, 0.16)
  ),
  delays = delay_opts(
    incubation_period = list(dist = "LogNormal", 1.57, 0.65),
    onset_to_isolation = list(dist = "Weibull", 1.65, 4.29)
  ),
  event_probs = event_prob_opts(
    symptomatic_traced = 0.5,
    presymptomatic_transmission = 0.15,
    asymptomatic = 0.1
  ),
  interventions = intervention_opts(quarantine = FALSE),
  sim = sim_opts(cap_cases = 5000, cap_max_days = 350)
)

extinct_prob(results)
```

## Distribution specs

Distributions are specified as `list(dist = "Name", param1, param2, ...)` using Julia/Distributions.jl constructor names and positional parameters. R-style aliases (`nbinom`, `pois`, `lnorm`, `weibull`, `gamma`, `exp`) are also accepted.

```r
# These are equivalent:
list(dist = "NegBin", 2.5, 0.16)
list(dist = "nbinom", 2.5, 0.16)

# Any Distributions.jl distribution works:
list(dist = "Poisson", 2.5)
list(dist = "Geometric", 0.3)
list(dist = "Binomial", 10, 0.5)
list(dist = "LogNormal", 1.57, 0.65)
list(dist = "Gamma", 2.0, 1.5)
```

## Parameter sweep

```r
library(data.table)

scenarios <- expand.grid(
  R0 = c(1.5, 2.5),
  tracing = c(0, 0.5, 1.0)
)

sweep_results <- lapply(seq_len(nrow(scenarios)), function(i) {
  res <- scenario_sim(
    n = 500,
    initial_cases = 5,
    offspring = offspring_opts(
      community = list(dist = "NegBin", scenarios$R0[i], 0.16)
    ),
    event_probs = event_prob_opts(symptomatic_traced = scenarios$tracing[i])
  )
  data.table(
    R0 = scenarios$R0[i],
    tracing = scenarios$tracing[i],
    containment = extinct_prob(res)
  )
})

rbindlist(sweep_results)
```

## Comparison with ringbp (R)

| Feature | ringbp (R) | ringbpjl |
|---------|------------|----------|
| Simulation speed | Baseline | Potentially faster (Julia JIT) |
| API | Native R | Same R API, Julia engine |
| Isolation | Yes | Yes |
| Contact tracing | Yes | Yes |
| Offspring distributions | Any R function | Any Distributions.jl distribution |
