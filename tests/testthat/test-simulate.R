# Tests that require Julia — adapted from ringbp test-scenario_sim.R
# and test-outbreak_model.R

test_that("scenario_sim has correct output format", {

  res <- scenario_sim(
    n = 3, initial_cases = 5, seed = 42,
    offspring = offspring_opts(
      community = list(dist = "nbinom", mu = 2.5, size = 0.16)
    ),
    delays = delay_opts(),
    event_probs = event_prob_opts(
      asymptomatic = 0,
      presymptomatic_transmission = 0.3,
      symptomatic_traced = 0
    ),
    sim = sim_opts(cap_max_days = 100, cap_cases = 2000)
  )

  expect_s3_class(res, "data.table")
  expect_true(all(c("sim", "week", "weekly_cases", "cumulative", "effective_r0")
                  %in% names(res)))
  expect_type(res$sim, "integer")
  expect_type(res$week, "integer")
  expect_type(res$weekly_cases, "integer")
  expect_type(res$cumulative, "integer")
  expect_type(res$effective_r0, "double")
  expect_identical(sort(unique(res$sim)), 1:3)
})

test_that("scenario_sim extinct attribute is correct length", {

  res <- scenario_sim(
    n = 5, initial_cases = 5, seed = 42,
    offspring = offspring_opts(
      community = list(dist = "nbinom", mu = 2.5, size = 0.16)
    ),
    event_probs = event_prob_opts(symptomatic_traced = 0)
  )

  extinct_attr <- attr(res, "extinct")
  expect_length(extinct_attr, 5)
  expect_type(extinct_attr, "logical")
})

test_that("extinct_prob with R~0 gives 1", {

  res <- scenario_sim(
    n = 5, initial_cases = 5, seed = 42,
    offspring = offspring_opts(
      community = list(dist = "nbinom", mu = 0.001, size = 1)
    ),
    event_probs = event_prob_opts(symptomatic_traced = 0),
    sim = sim_opts(cap_max_days = 100, cap_cases = 100)
  )
  expect_equal(extinct_prob(res), 1)
})

test_that("extinct_prob with very high R gives 0", {

  res <- scenario_sim(
    n = 5, initial_cases = 5, seed = 42,
    offspring = offspring_opts(
      community = list(dist = "nbinom", mu = 100, size = 0.16)
    ),
    event_probs = event_prob_opts(symptomatic_traced = 0),
    sim = sim_opts(cap_max_days = 100, cap_cases = 100)
  )
  expect_equal(extinct_prob(res), 0)
})

test_that("outbreak_model has correct output format", {

  res <- outbreak_model(
    initial_cases = 5, seed = 42,
    offspring = offspring_opts(
      community = list(dist = "nbinom", mu = 2.5, size = 0.16)
    )
  )
  expect_s3_class(res, "data.table")
  expect_true(all(c("week", "weekly_cases", "cumulative", "effective_r0")
                  %in% names(res)))
  expect_true(!is.null(attr(res, "extinct")))
})

test_that("incubation_to_generation_time works", {

  gt <- incubation_to_generation_time(
    symptom_onset_time = 1:5,
    exposure_time = rep(0, 5),
    alpha = 2,
    seed = 42
  )
  expect_length(gt, 5)
  expect_type(gt, "double")
  expect_false(anyNA(gt))
  expect_true(all(gt >= 0))
})

test_that("incubation_to_generation_time respects latent_period", {

  lp <- 3
  gt <- incubation_to_generation_time(
    symptom_onset_time = 1:5,
    exposure_time = rep(0, 5),
    alpha = 2,
    latent_period = lp,
    seed = 42
  )
  expect_true(all(gt >= lp))
})

test_that("incubation_to_generation_time alpha skewness", {

  # Positive alpha = right skew (mean > median)
  gt_right <- incubation_to_generation_time(rep(100, 10000), rep(0, 10000),
    alpha = 10, seed = 1)
  expect_gt(mean(gt_right), median(gt_right))

  # Negative alpha = left skew (mean < median)
  gt_left <- incubation_to_generation_time(rep(100, 10000), rep(0, 10000),
    alpha = -10, seed = 2)
  expect_lt(mean(gt_left), median(gt_left))

  # Zero alpha = symmetric (mean ≈ median)
  gt_sym <- incubation_to_generation_time(rep(100, 10000), rep(0, 10000),
    alpha = 0, seed = 3)
  expect_equal(mean(gt_sym), median(gt_sym), tolerance = 0.1)
})

test_that("incubation_to_generation_time is reproducible with seed", {
  gt1 <- incubation_to_generation_time(1:5, rep(0, 5), alpha = 2, seed = 42)
  gt2 <- incubation_to_generation_time(1:5, rep(0, 5), alpha = 2, seed = 42)
  expect_identical(gt1, gt2)
})

test_that("scenario_sim with contact tracing runs", {
  res <- scenario_sim(
    n = 3, initial_cases = 5, seed = 42,
    offspring = offspring_opts(
      community = list(dist = "nbinom", mu = 2.5, size = 0.16)
    ),
    event_probs = event_prob_opts(symptomatic_traced = 0.5),
    sim = sim_opts(cap_max_days = 50, cap_cases = 500)
  )
  expect_s3_class(res, "data.table")
  expect_identical(sort(unique(res$sim)), 1:3)
})

test_that("scenario_sim with quarantine runs", {
  res <- scenario_sim(
    n = 3, initial_cases = 5, seed = 42,
    offspring = offspring_opts(
      community = list(dist = "nbinom", mu = 2.5, size = 0.16)
    ),
    event_probs = event_prob_opts(symptomatic_traced = 0.5),
    interventions = intervention_opts(quarantine = TRUE),
    sim = sim_opts(cap_max_days = 50, cap_cases = 500)
  )
  expect_s3_class(res, "data.table")
})

test_that("scenario_sim with reduced test sensitivity runs", {
  res <- scenario_sim(
    n = 3, initial_cases = 5, seed = 42,
    offspring = offspring_opts(
      community = list(dist = "nbinom", mu = 2.5, size = 0.16)
    ),
    interventions = intervention_opts(test_sensitivity = 0.7),
    sim = sim_opts(cap_max_days = 50, cap_cases = 500)
  )
  expect_s3_class(res, "data.table")
})

test_that("scenario_sim with asymptomatic scaling runs", {
  res <- scenario_sim(
    n = 3, initial_cases = 5, seed = 42,
    offspring = offspring_opts(
      community = list(dist = "nbinom", mu = 2.5, size = 0.16),
      asymptomatic = list(dist = "nbinom", mu = 1.0, size = 0.16)
    ),
    event_probs = event_prob_opts(asymptomatic = 0.3),
    sim = sim_opts(cap_max_days = 50, cap_cases = 500)
  )
  expect_s3_class(res, "data.table")
})

test_that("scenario_sim with all interventions combined", {
  res <- scenario_sim(
    n = 3, initial_cases = 5, seed = 42,
    offspring = offspring_opts(
      community = list(dist = "nbinom", mu = 2.5, size = 0.16),
      isolated = list(dist = "nbinom", mu = 0.5, size = 1),
      asymptomatic = list(dist = "nbinom", mu = 1.0, size = 0.16)
    ),
    event_probs = event_prob_opts(
      asymptomatic = 0.3,
      symptomatic_traced = 0.5,
      presymptomatic_transmission = 0.2
    ),
    interventions = intervention_opts(quarantine = TRUE, test_sensitivity = 0.8),
    sim = sim_opts(cap_max_days = 50, cap_cases = 500)
  )
  expect_s3_class(res, "data.table")
  expect_true(!is.null(attr(res, "extinct")))
})
