# Tests that don't require Julia (pure R)

test_that("offspring_opts works with list input", {
  oo <- offspring_opts(
    community = list(dist = "NegBin", 2.5, 0.16),
    asymptomatic = list(dist = "NegBin", 0.5, 0.16)
  )
  expect_s3_class(oo, "ringbp_offspring_opts")
  expect_true(is.list(oo$community))
  expect_true(is.list(oo$asymptomatic))
})

test_that("offspring_opts asymptomatic defaults to community", {
  oo <- offspring_opts(
    community = list(dist = "NegBin", 2.5, 0.16)
  )
  expect_identical(oo$community, oo$asymptomatic)
})

test_that("offspring_opts accepts R-style aliases", {
  oo <- offspring_opts(
    community = list(dist = "nbinom", 2.5, 0.16)
  )
  expect_s3_class(oo, "ringbp_offspring_opts")
})

test_that("delay_opts works as expected", {
  dd <- delay_opts(
    incubation_period = list(dist = "Weibull", 2.32, 6.49),
    onset_to_isolation = list(dist = "Weibull", 1.65, 4.29)
  )
  expect_s3_class(dd, "ringbp_delay_opts")
  expect_identical(dd$latent_period, 0)
})

test_that("delay_opts warns with latent_period > 0", {
  expect_warning(
    delay_opts(
      incubation_period = list(dist = "LogNormal", 1, 0.5),
      onset_to_isolation = list(dist = "Weibull", 2, 5),
      latent_period = 1
    ),
    regexp = "latent_period"
  )
})

test_that("event_prob_opts computes alpha", {
  ep <- event_prob_opts(
    asymptomatic = 0.5,
    presymptomatic_transmission = 0.5,
    symptomatic_traced = 0.5
  )
  expect_s3_class(ep, "ringbp_event_prob_opts")
  expect_true(!is.null(ep$alpha))
  expect_type(ep$alpha, "double")
  # alpha for 50% presymptomatic should be ~0
  expect_equal(ep$alpha, 0, tolerance = 0.01)
})

test_that("event_prob_opts alpha for 15% presymptomatic", {
  ep <- event_prob_opts(presymptomatic_transmission = 0.15)
  # tan(pi * (0.5 - 0.15)) = tan(pi * 0.35) ≈ 1.963
  expect_equal(ep$alpha, tan(pi * 0.35), tolerance = 0.001)
})

test_that("intervention_opts works as expected", {
  io <- intervention_opts(quarantine = FALSE)
  expect_s3_class(io, "ringbp_intervention_opts")
  expect_identical(
    vapply(io, class, FUN.VALUE = character(1)),
    c(quarantine = "logical", test_sensitivity = "numeric",
      post_isolation_transmission = "numeric")
  )
  expect_equal(io$post_isolation_transmission, 0)
})

test_that("sim_opts works as expected with defaults", {
  so <- sim_opts()
  expect_s3_class(so, "ringbp_sim_opts")
  expect_identical(
    vapply(so, class, FUN.VALUE = character(1)),
    c(cap_max_days = "numeric", cap_cases = "numeric")
  )
  expect_equal(so$cap_max_days, 350)
  expect_equal(so$cap_cases, 5000)
})

test_that("sim_opts works as expected with arguments", {
  so <- sim_opts(cap_max_days = 1000, cap_cases = 1000)
  expect_s3_class(so, "ringbp_sim_opts")
  expect_equal(so$cap_max_days, 1000)
  expect_equal(so$cap_cases, 1000)
})

test_that(".normalise_dist resolves aliases", {
  d <- ringbpjl:::.normalise_dist(list(dist = "nbinom", 2.5, 0.16))
  expect_equal(d$type, "NegBin")
  expect_equal(d$args, c(2.5, 0.16))
})

test_that(".normalise_dist passes Julia names through", {
  d <- ringbpjl:::.normalise_dist(list(dist = "Geometric", 0.3))
  expect_equal(d$type, "Geometric")
  expect_equal(d$args, 0.3)
})
