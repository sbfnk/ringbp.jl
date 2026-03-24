# Adapted from ringbp test-aux_functions.R
# Tests for extinct_prob and detect_extinct on manually constructed data

test_that("extinct_prob on manual data gives 0.5", {
  # Two sims, one extinct one not
  dt <- data.table::data.table(
    sim = c(1L, 1L, 2L, 2L),
    week = c(0L, 1L, 0L, 1L),
    weekly_cases = c(1L, 1L, 1L, 0L),
    cumulative = c(1L, 2L, 1L, 1L),
    effective_r0 = c(1, 1, 0, 0)
  )
  attr(dt, "cap_cases") <- 100
  attr(dt, "extinct") <- NULL  # force calculation from data

  r <- extinct_prob(dt, extinction_week = 1)
  expect_equal(r, 0.5)
})

test_that("extinct_prob extinction_week range 1:2 with cases in both", {
  dt <- data.table::data.table(
    sim = c(1L, 1L, 1L),
    week = c(0L, 1L, 2L),
    weekly_cases = c(1L, 1L, 1L),
    cumulative = c(1L, 2L, 3L),
    effective_r0 = c(1, 1, 1)
  )
  attr(dt, "cap_cases") <- 100
  attr(dt, "extinct") <- NULL

  r <- extinct_prob(dt, extinction_week = 1:2)
  expect_equal(r, 0)
})

test_that("extinct_prob extinction_week range 1:2 with no cases", {
  dt <- data.table::data.table(
    sim = c(1L, 1L, 1L),
    week = c(0L, 1L, 2L),
    weekly_cases = c(1L, 0L, 0L),
    cumulative = c(1L, 1L, 1L),
    effective_r0 = c(0, 0, 0)
  )
  attr(dt, "cap_cases") <- 100
  attr(dt, "extinct") <- NULL

  r <- extinct_prob(dt, extinction_week = 1:2)
  expect_equal(r, 1)
})

test_that("extinct_prob: cases in week 1 not week 2", {
  dt <- data.table::data.table(
    sim = c(1L, 1L, 1L),
    week = c(0L, 1L, 2L),
    weekly_cases = c(1L, 1L, 0L),
    cumulative = c(1L, 2L, 2L),
    effective_r0 = c(1, 1, 0)
  )
  attr(dt, "cap_cases") <- 100
  attr(dt, "extinct") <- NULL

  # extinction_week 1:2 — has cases in window
  expect_equal(extinct_prob(dt, extinction_week = 1:2), 0)
  # extinction_week 2 — no cases in week 2
  expect_equal(extinct_prob(dt, extinction_week = 2), 1)
})

test_that("extinct_prob: cases in week 2 not week 1", {
  dt <- data.table::data.table(
    sim = c(1L, 1L, 1L),
    week = c(0L, 1L, 2L),
    weekly_cases = c(1L, 0L, 1L),
    cumulative = c(1L, 1L, 2L),
    effective_r0 = c(0, 0, 1)
  )
  attr(dt, "cap_cases") <- 100
  attr(dt, "extinct") <- NULL

  expect_equal(extinct_prob(dt, extinction_week = 1:2), 0)
  expect_equal(extinct_prob(dt, extinction_week = 2), 0)
})

test_that("detect_extinct returns data.table with correct columns", {
  dt <- data.table::data.table(
    sim = c(1L, 1L, 2L, 2L),
    week = c(0L, 1L, 0L, 1L),
    weekly_cases = c(1L, 1L, 1L, 0L),
    cumulative = c(1L, 2L, 1L, 1L),
    effective_r0 = c(1, 1, 0, 0)
  )
  attr(dt, "cap_cases") <- 100
  attr(dt, "extinct") <- NULL

  de <- detect_extinct(dt, extinction_week = 1)
  expect_s3_class(de, "data.table")
  expect_true(all(c("sim", "extinct") %in% names(de)))
  expect_equal(nrow(de), 2)
  # Sim 1 has cases in week 1, sim 2 does not
  expect_equal(de$extinct, c(FALSE, TRUE))
})
