# Reproduce Hellewell et al. (2020) COVID-19 contact tracing analysis
# using the Julia-backed ringbp package.
# Based on https://github.com/joshwlambert/ringbpCOVID

library(data.table)

devtools::load_all(".")

# ── Scenario grid ──────────────────────────────────────────────────

scenarios <- CJ(
  delay = c("SARS", "Wuhan"),
  r0_community = c(1.5, 2.5, 3.5),
  prop_presymptomatic = c(0.0106064, 0.15083, 0.305603),
  prop_asymptomatic = c(0, 0.1),
  prop_ascertain = seq(0, 1, 0.2),
  initial_cases = c(5, 20, 40)
)
scenarios[, scenario := .I]

# Delay distributions (Weibull parameters)
delay_params <- list(
  SARS = list(dist = "Weibull", 1.651524, 4.287786),
  Wuhan = list(dist = "Weibull", 2.305172, 9.483875)
)

# ── Run simulations ───────────────────────────────────────────────

n_sim <- 1000

cat("Running", nrow(scenarios), "scenarios x", n_sim, "replicates\n")

results <- rbindlist(lapply(seq_len(nrow(scenarios)), function(i) {
  s <- scenarios[i]
  if (i %% 50 == 1) cat("Scenario", i, "/", nrow(scenarios), "\n")

  res <- scenario_sim(
    n = n_sim,
    initial_cases = s$initial_cases,
    offspring = offspring_opts(
      community = list(dist = "NegBin", s$r0_community, 0.16)
    ),
    delays = delay_opts(
      incubation_period = list(dist = "Weibull", 2.322737, 6.492272),
      onset_to_isolation = delay_params[[s$delay]],
      latent_period = 1
    ),
    event_probs = event_prob_opts(
      asymptomatic = s$prop_asymptomatic,
      presymptomatic_transmission = s$prop_presymptomatic,
      symptomatic_traced = s$prop_ascertain
    ),
    interventions = intervention_opts(quarantine = FALSE),
    sim = sim_opts(cap_max_days = 365, cap_cases = 5000)
  )

  pext <- extinct_prob(res, extinction_week = 12:16)

  data.table(
    scenario = s$scenario,
    delay = s$delay,
    r0_community = s$r0_community,
    prop_presymptomatic = s$prop_presymptomatic,
    prop_asymptomatic = s$prop_asymptomatic,
    prop_ascertain = s$prop_ascertain,
    initial_cases = s$initial_cases,
    pext = pext
  )
}))

cat("Done\n")

# ── Summary ───────────────────────────────────────────────────────

cat("\nExtinction probabilities by R0 and ascertainment:\n")
print(results[
  delay == "SARS" & prop_presymptomatic == 0.15083 &
    prop_asymptomatic == 0 & initial_cases == 5,
  .(pext = round(mean(pext), 3)),
  by = .(r0_community, prop_ascertain)
])

saveRDS(results, file.path("inst", "extdata", "covid_sim_results.rds"))
cat("Results saved to inst/extdata/covid_sim_results.rds\n")
