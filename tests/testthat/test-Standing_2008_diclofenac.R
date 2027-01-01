# Standing_2008_diclofenac, late dose record.
#
# In CRAN rxode2 5.1.8 (and earlier builds), rxode2 cannot solve the two
# transit() inputs of this model when they are dosed at a late absolute time (a
# dose record from several hundred hours after time zero for the faster
# children; the same dose at time zero solves). Depending on the rxode2 build,
# the solve returns NaN with no message (CRAN 5.1.8, pre-PR #1542), or errors
# for one subject / warns and replaces values with NA for a population
# (development builds after PR #1542 and before PR #1974).
#
# Upstream rxode2 PR #1974 (merged 2026-12-03, commit 0a92616c1, addressing the
# subnormal-washout item of rxode2 issue #1681) fixed this on rxode2 main, but
# the fix is unreleased on CRAN (CRAN is still 5.1.8 as of 2026-12-25) and both
# pre- and post-fix development builds report version 5.1.8.9000. The model's
# "Simulation limit" note and the article's late-dose bullet and 100-h
# two-admission spacing therefore stay until a CRAN rxode2 release carries
# PR #1974; see design/deferred.yaml (standing-2008-late-dose-note).
#
# Once a CRAN rxode2 release carries PR #1974 and DESCRIPTION requires it,
# remove the "Simulation limit" sentence from the model's population notes, the
# late-dose bullet and the 100-h spacing comment in
# vignettes/articles/Standing_2008_diclofenac.Rmd, the design/deferred.yaml
# entry, and this file.
#
# The reproducer is one subject with every eta zeroed and ka2 doubled, which
# moves the rxode2 5.1.8 failure from about 1800 h to 1000 h; the model's own
# typical ka2 fails there from a dose time between 1000 h and 2000 h.

# The concentration 1 h after a dose into both depots at `dose_time`: NA_real_
# when the solve errors, plus whether it errored, the error message, and the
# warnings other than the model parse's.
.standingSolve <- function(dose_time, lka2_shift = log(2)) {
  covs <- list(WT = 70, CHILD = 0L, OCC = 1L)
  doses <- do.call(
    rbind,
    lapply(c("depot1", "depot2"), function(cm) {
      data.frame(id = 1L, time = dose_time, evid = 1L, amt = 1e6, cmt = cm, covs)
    })
  )
  obs <- data.frame(id = 1L, time = dose_time + 1, evid = 0L, amt = 0, cmt = "Cc", covs)
  events <- rbind(doses, obs)
  events <- events[order(events$time, -events$evid), ]
  lka_depot2 <- log(log(2) / 1.06) + lka2_shift
  seen <- new.env(parent = emptyenv())
  seen$warnings <- character()
  seen$error <- NULL
  sim <- withCallingHandlers(
    tryCatch(
      {
        mod <- rxode2::rxode2(readModelDb("Standing_2008_diclofenac"))
        rxode2::rxSolve(mod, events, omega = NA, params = c(lka_depot2 = lka_depot2))
      },
      error = function(e) {
        seen$error <- conditionMessage(e)
        NULL
      }
    ),
    warning = function(w) {
      seen$warnings <- c(seen$warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(
    cc = if (is.null(sim)) NA_real_ else as.data.frame(sim)$Cc,
    errored = !is.null(seen$error),
    error = seen$error,
    # Parsing the model warns about its occasion etas' mu-referencing; that is not a solve warning.
    warnings = seen$warnings[!grepl("non-mu referenced", seen$warnings, fixed = TRUE)]
  )
}

test_that("a Standing 2008 dose record at time zero or 500 h solves, identically", {
  skip_on_cran()
  at_0 <- .standingSolve(0)
  at_500 <- .standingSolve(500)
  expect_length(at_0$cc, 1L)
  expect_true(is.finite(at_0$cc))
  expect_equal(at_0$cc, 8894.934, tolerance = 1e-6)
  expect_equal(at_500$cc, at_0$cc, tolerance = 1e-8)
  expect_identical(at_0$warnings, character())
  expect_identical(at_500$warnings, character())
})

test_that("a Standing 2008 late dose pins the rxode2 limitation or its PR #1974 fix", {
  skip_on_cran()
  at_0 <- .standingSolve(0)
  late_1000 <- .standingSolve(1000)
  late_2000 <- .standingSolve(2000)
  expect_length(late_1000$cc, 1L)
  expect_length(late_2000$cc, 1L)

  # Branch on the 1000 h solve result, not on packageVersion("rxode2"): both
  # pre- and post-PR #1974 development builds report 5.1.8.9000.
  rx_ver <- as.character(utils::packageVersion("rxode2"))
  if (is.finite(late_1000$cc)) {
    message(sprintf(
      "Standing_2008_diclofenac late-dose gate: rxode2 %s includes PR #1974 fix (1000 h solves); pinning fix",
      rx_ver
    ))
    expect_false(late_1000$errored)
    expect_equal(late_1000$cc, at_0$cc, tolerance = 1e-8)
    expect_identical(late_1000$warnings, character())

    expect_false(late_2000$errored)
    expect_true(is.finite(late_2000$cc))
    expect_equal(late_2000$cc, at_0$cc, tolerance = 1e-8)
    expect_identical(late_2000$warnings, character())
  } else {
    failure_mode <- if (late_1000$errored) {
      sprintf("errors: %s", late_1000$error)
    } else if (is.nan(late_1000$cc)) {
      "silent NaN"
    } else {
      "non-finite NA"
    }
    message(sprintf(
      "Standing_2008_diclofenac late-dose gate: rxode2 %s lacks PR #1974 fix (1000 h -> %s); pinning limitation",
      rx_ver,
      failure_mode
    ))
    expect_true(is.na(late_1000$cc))
    expect_true(late_1000$errored || is.nan(late_1000$cc) || length(late_1000$warnings) > 0L)
    expect_false(is.finite(late_2000$cc))
    expect_true(is.na(late_2000$cc))
    expect_identical(late_2000$errored, late_1000$errored)
  }
})
