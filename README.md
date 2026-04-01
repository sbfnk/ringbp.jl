# ringbp

R package providing the [ringbp](https://github.com/epiforecasts/ringbp) API for simulating branching process outbreaks with interventions, powered by the [EpiBranch.jl](https://github.com/epiforecasts/EpiBranch.jl) Julia simulation engine.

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
remotes::install_github("sbfnk/ringbp")
```

## Quick start

```r
library(ringbp)

# First call initialises Julia (takes ~30s, subsequent calls are fast)
results <- scenario_sim(
  n = 500,
  initial_cases = 5,
  offspring = offspring_opts(
    community = list(dist = "nbinom", mu = 2.5, size = 0.16)
  ),
  delays = delay_opts(
    incubation_period = list(dist = "lnorm", meanlog = 1.57, sdlog = 0.65),
    onset_to_isolation = list(dist = "weibull", shape = 1.65, scale = 4.29)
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
      community = list(dist = "nbinom", mu = scenarios$R0[i], size = 0.16)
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

| Feature | ringbp (R) | ringbp (Julia) |
|---------|------------|----------------|
| Simulation speed | Baseline | Potentially faster (Julia JIT) |
| API | Native R | Same R API, Julia engine |
| Isolation | Yes | Yes |
| Contact tracing | Yes | Yes |
| Asymptomatic R | Separate distribution | Infectiousness scaling |
| Offspring distributions | Any R function | NegBin, Poisson (list spec); R functions moment-matched |
