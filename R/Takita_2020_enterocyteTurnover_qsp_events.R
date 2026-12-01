#' Build an event table for the Takita 2020 NEWE-PD enterocyte-turnover model
#'
#' `Takita_2020_enterocyteTurnover_qsp` represents the gut wall as a population
#' of 100 enterocytes. Takita et al. (2020, Eq. 8) give each cell a turnover
#' clock \eqn{e_i} that rises at the reciprocal of the enterocyte lifespan,
#' \eqn{de_i/dt = k_{deg,ent}}, starting from values spread uniformly over
#' \eqn{[0, 1)}; when \eqn{e_i} reaches 1 the cell is replaced, so its drug
#' amount and drug-target complex return to zero and its free target returns
#' to baseline. That is a discrete state reset, which cannot be written inside
#' an rxode2 ODE. Because every clock rises at the same constant rate, the
#' reset times are known in advance: cell \eqn{i} starts at
#' \eqn{e_i(0) = (i - 1)/100} (as in the authors' `NEWE_run.m`) and is
#' replaced at \eqn{(1 - e_i(0)) L + kL}, \eqn{k = 0, 1, \ldots}, for a
#' lifespan \eqn{L}. This helper emits those replacements as `evid = 5`
#' (replace) records setting `enterocyte_cell<i>` and `complex_cell<i>` to
#' zero, alongside the oral dose records and the requested observation records.
#' The free target needs no record: the model carries it as the baseline
#' target minus the complex.
#'
#' @param dose_time Numeric vector of oral dose times, in hours.
#' @param dose_umol Numeric vector of oral doses, in umol. Either length 1
#'   (recycled) or the same length as `dose_time`. Defaults to 20 umol, the
#'   dose of the paper's simulations.
#' @param obs_time Numeric vector of observation times, in hours. Reset records
#'   are generated up to the latest dose or observation time.
#' @param lifespan Enterocyte lifespan in days. Defaults to 3.48 days, the
#'   geometric mean of the meta-analysis the paper uses; the paper also
#'   simulates 1.69 and 7.17 days (5th and 95th percentiles) and 0.25 days
#'   (untreated coeliac disease).
#' @param turnover Logical; when `TRUE` (the default) the reset records are
#'   included. Set to `FALSE` to simulate the model without enterocyte
#'   turnover, the paper's comparator.
#' @param id Subject identifier written to the `id` column.
#' @param obs_cmt Compartment used for observation records. Must be an ODE
#'   state of the model; the algebraic outputs (`occupancy`, `complex_total`,
#'   `Cc`, ...) are returned as columns at those rows whichever state is named.
#'
#' @return A `data.frame` with columns `id`, `time`, `amt`, `evid` and `cmt`,
#'   ordered by time, suitable for [rxode2::rxSolve()].
#'
#' @examples
#' # Figure 1 of Takita 2020: one 20 umol oral dose, 8 days, lifespan 3.48 days
#' ev <- Takita_2020_enterocyteTurnover_qsp_events(
#'   dose_time = 0,
#'   obs_time = seq(0, 192, by = 2)
#' )
#' table(ev$evid)
#'
#' @references
#' Takita H, Darwich AS, Ahmad A, Rostami-Hodjegan A. Application of the
#' Nested Enzyme-Within-Enterocyte (NEWE) Turnover Model for Predicting the
#' Time Course of Pharmacodynamic Effects. CPT Pharmacometrics Syst Pharmacol.
#' 2020;9(11):617-627. \doi{10.1002/psp4.12557}
#'
#' @export
Takita_2020_enterocyteTurnover_qsp_events <- function(
  dose_time,
  obs_time,
  dose_umol = 20,
  lifespan = 3.48,
  turnover = TRUE,
  id = 1L,
  obs_cmt = "central"
) {
  stopifnot(
    is.numeric(dose_time),
    length(dose_time) > 0L,
    all(is.finite(dose_time)),
    is.numeric(dose_umol),
    all(is.finite(dose_umol)),
    all(dose_umol > 0),
    is.numeric(obs_time),
    length(obs_time) > 0L,
    all(is.finite(obs_time)),
    is.numeric(lifespan),
    length(lifespan) == 1L,
    is.finite(lifespan),
    lifespan > 0,
    is.logical(turnover),
    length(turnover) == 1L,
    !is.na(turnover),
    length(id) == 1L,
    is.character(obs_cmt),
    length(obs_cmt) == 1L
  )
  if (length(dose_umol) == 1L) {
    dose_umol <- rep(dose_umol, length(dose_time))
  }
  if (length(dose_umol) != length(dose_time)) {
    stop(
      "`dose_umol` must be length 1 or the same length as `dose_time`.",
      call. = FALSE
    )
  }
  if (is.unsorted(dose_time, strictly = TRUE)) {
    stop("`dose_time` must be strictly increasing.", call. = FALSE)
  }
  if (any(dose_time < 0) || any(obs_time < 0)) {
    stop("`dose_time` and `obs_time` must be non-negative.", call. = FALSE)
  }

  doses <- data.frame(
    id = id,
    time = dose_time,
    amt = dose_umol,
    evid = 1L,
    cmt = "depot",
    .ord = 1L,
    stringsAsFactors = FALSE
  )
  obs <- data.frame(
    id = id,
    time = obs_time,
    amt = NA_real_,
    evid = 0L,
    cmt = obs_cmt,
    .ord = 3L,
    stringsAsFactors = FALSE
  )

  out <- if (turnover) {
    rbind(
      doses,
      .takitaResetRecords(lifespan, max(c(dose_time, obs_time)), id),
      obs
    )
  } else {
    rbind(doses, obs)
  }
  out <- out[order(out$time, out$.ord), , drop = FALSE]
  out$.ord <- NULL
  rownames(out) <- NULL
  out
}

# Enterocyte replacement records for the 100-cell population of
# Takita_2020_enterocyteTurnover_qsp. Cell i's turnover clock starts at
# (i - 1)/100 (NEWE_run.m `n_cellcycle = (0:0.01:0.99)'`) and reaches 1 every
# lifespan, so its replacement times are (1 - e0) * L + k * L, L in hours.
.takitaResetRecords <- function(lifespan, tend, id, n_cells = 100L) {
  lh <- lifespan * 24
  e0 <- (seq_len(n_cells) - 1L) / n_cells
  first <- (1 - e0) * lh
  per_cell <- lapply(seq_len(n_cells), function(i) {
    tt <- seq(first[i], by = lh, length.out = max(0, floor((tend - first[i]) / lh) + 1))
    if (length(tt) == 0L) {
      return(NULL)
    }
    data.frame(
      id = id,
      time = rep(tt, 2L),
      amt = 0,
      evid = 5L,
      cmt = rep(c(paste0("enterocyte_cell", i), paste0("complex_cell", i)), each = length(tt)),
      .ord = 2L,
      stringsAsFactors = FALSE
    )
  })
  per_cell <- per_cell[!vapply(per_cell, is.null, logical(1))]
  if (length(per_cell) == 0L) {
    return(NULL)
  }
  do.call(rbind, per_cell)
}
