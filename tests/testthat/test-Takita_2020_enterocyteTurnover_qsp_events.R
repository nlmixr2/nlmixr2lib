test_that("event table has dose, reset and observation records", {
  ev <- Takita_2020_enterocyteTurnover_qsp_events(
    dose_time = c(0, 24),
    obs_time = c(0, 12, 48),
    lifespan = 1
  )
  expect_named(ev, c("id", "time", "amt", "evid", "cmt"))
  expect_false(is.unsorted(ev$time))

  doses <- ev[ev$evid == 1L, ]
  expect_equal(doses$time, c(0, 24))
  expect_equal(doses$amt, c(20, 20))
  expect_equal(doses$cmt, c("depot", "depot"))

  obs <- ev[ev$evid == 0L, ]
  expect_equal(obs$time, c(0, 12, 48))
  expect_equal(obs$cmt, rep("central", 3L))
  expect_true(all(is.na(obs$amt)))

  resets <- ev[ev$evid == 5L, ]
  expect_true(all(resets$amt == 0))
  # lifespan 24 h over 48 h: cell 1 (clock starts at 0) is replaced at 24 and
  # 48 h; every other cell i at (1 - (i - 1)/100) * 24 h and 24 h later, also
  # before 48 h. 2 replacements x 100 cells x 2 states.
  expect_equal(nrow(resets), 2L * 100L * 2L)
  expect_equal(
    resets$time[resets$cmt == "complex_cell1"],
    c(24, 48)
  )
  expect_equal(
    resets$time[resets$cmt == "enterocyte_cell100"],
    c(0.24, 24.24)
  )
  expect_equal(
    resets$time[resets$cmt == "enterocyte_cell51"],
    c(12, 36)
  )
  expect_setequal(
    unique(resets$cmt),
    c(paste0("enterocyte_cell", 1:100), paste0("complex_cell", 1:100))
  )
})

test_that("replacement times follow the staggered turnover clocks", {
  ev <- Takita_2020_enterocyteTurnover_qsp_events(
    dose_time = 0,
    obs_time = 3.48 * 24 * 3,
    lifespan = 3.48
  )
  resets <- ev[ev$evid == 5L & grepl("^enterocyte_cell", ev$cmt), ]
  lh <- 3.48 * 24
  # Within one lifespan after the first replacement every cell is replaced
  # exactly once, one cell every lifespan / 100.
  first <- as.vector(tapply(resets$time, resets$cmt, min))
  expect_equal(
    sort(first),
    (1 - (99:0) / 100) * lh
  )
  # Every cell is replaced at intervals of exactly one lifespan.
  gaps <- unlist(tapply(resets$time, resets$cmt, diff))
  expect_equal(unname(gaps), rep(lh, length(gaps)))
})

test_that("turnover = FALSE drops only the reset records", {
  args <- list(dose_time = 0, obs_time = c(0, 100))
  with_reset <- do.call(Takita_2020_enterocyteTurnover_qsp_events, args)
  without <- do.call(
    Takita_2020_enterocyteTurnover_qsp_events,
    c(args, list(turnover = FALSE))
  )
  expect_false(any(without$evid == 5L))
  expect_equal(nrow(without), 3L)
  expect_equal(
    without,
    with_reset[with_reset$evid != 5L, ],
    ignore_attr = TRUE
  )
})

test_that("an observation window shorter than the first replacement has no resets", {
  ev <- Takita_2020_enterocyteTurnover_qsp_events(
    dose_time = 0,
    obs_time = 0.1,
    lifespan = 3.48
  )
  expect_false(any(ev$evid == 5L))
  expect_equal(nrow(ev), 2L)
})

test_that("dose_umol is recycled and inputs are validated", {
  ev <- Takita_2020_enterocyteTurnover_qsp_events(
    dose_time = c(0, 24, 48),
    obs_time = 0,
    dose_umol = c(1, 2, 3),
    turnover = FALSE
  )
  expect_equal(ev$amt[ev$evid == 1L], c(1, 2, 3))
  expect_error(
    Takita_2020_enterocyteTurnover_qsp_events(
      dose_time = c(0, 24),
      obs_time = 0,
      dose_umol = c(1, 2, 3)
    ),
    "same length"
  )
  expect_error(
    Takita_2020_enterocyteTurnover_qsp_events(dose_time = c(24, 0), obs_time = 0),
    "strictly increasing"
  )
  expect_error(
    Takita_2020_enterocyteTurnover_qsp_events(dose_time = -1, obs_time = 0),
    "non-negative"
  )
  expect_error(
    Takita_2020_enterocyteTurnover_qsp_events(dose_time = 0, obs_time = 0, lifespan = 0)
  )
  expect_error(
    Takita_2020_enterocyteTurnover_qsp_events(dose_time = 0, obs_time = 0, lifespan = Inf)
  )
  expect_error(
    Takita_2020_enterocyteTurnover_qsp_events(dose_time = 0, obs_time = numeric())
  )
  expect_error(
    Takita_2020_enterocyteTurnover_qsp_events(dose_time = NA_real_, obs_time = 0)
  )
  expect_error(
    Takita_2020_enterocyteTurnover_qsp_events(dose_time = 0, obs_time = 0, turnover = NA)
  )
})

test_that("the reset records reinitialise the packaged model's enterocytes", {
  skip_on_cran()
  mod <- rxode2::rxode2(readModelDb("Takita_2020_enterocyteTurnover_qsp"))
  # cell 77's clock starts at 0.76, so it is first replaced at 0.24 lifespans;
  # same expression as the helper so the observation lands on the reset time
  t77 <- (1 - 76 / 100) * (3.48 * 24)
  ev <- Takita_2020_enterocyteTurnover_qsp_events(
    dose_time = 0,
    obs_time = c(t77 - 0.01, t77)
  )
  sim <- as.data.frame(rxode2::rxSolve(mod, ev, returnType = "data.frame"))
  expect_equal(nrow(sim), 2L)
  # near-saturated just before; a same-time replace record is applied before
  # the observation, so the complex reads zero at the reset time
  expect_gt(sim$complex_cell77[1], 0.9e-4)
  expect_equal(sim$complex_cell77[2], 0)
  expect_equal(sim$enterocyte_cell77[2], 0)
  # a cell not yet replaced keeps its complex
  expect_gt(sim$complex_cell1[2], 0.9e-4)
})
