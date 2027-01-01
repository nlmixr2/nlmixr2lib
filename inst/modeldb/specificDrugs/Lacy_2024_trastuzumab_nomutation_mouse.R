Lacy_2024_trastuzumab_nomutation_mouse <- function() {
  description <- paste(
    "Preclinical (mouse; KPL-4 HER2-positive human breast cancer xenograft).",
    "Deterministic mean-field (expected-value) form of the two-type",
    "(healthy + cancer) Moran birth-death model of tumour growth with the",
    "mutation probability set to zero, fitted to mean vehicle and trastuzumab",
    "(Herceptin) tumour-volume data (Lacy 2024, Table S2 'No mutation' column,",
    "Figure S7). A fixed population of N cells (1 cell taken as 1 mm^3) turns",
    "over once per 8-hour division time; cancer cells reproduce in proportion",
    "to their fitness relative to healthy cells. Trastuzumab reduces cancer-cell",
    "fitness by an efficacy that resets to its full value at every dose and",
    "wanes with the 5.8-day trastuzumab half-life. This file encodes the",
    "continuous-time limit of the recursive expected-value model (Equation 5)",
    "the authors fitted; the stochastic Moran simulations are not represented.",
    "No between-animal or residual variability was estimated. The companion",
    "model with a mutant clone is Lacy_2024_trastuzumab_mouse."
  )
  reference <- paste(
    "Lacy MS, Jenner AL. Impact of Resistance on Therapeutic Design: A Moran",
    "Model of Cancer Growth. Bull Math Biol. 2024;86(4):43.",
    "doi:10.1007/s11538-024-01272-6. Equations 1, 4 and 5; parameters from",
    "Supplementary Table S2 ('No mutation, rm = 0'); constants not printed in",
    "the paper (N = 5000, initial tumour volume, weekly efficacy reset) from",
    "the authors' MATLAB code",
    "(https://github.com/AdrianneJennerQUT/Impact-of-resistance-on-therapeutic-design).",
    "Data digitised by the authors from Lewis Phillips GD, et al. Cancer Res.",
    "2008;68(22):9280-9290. doi:10.1158/0008-5472.CAN-08-1776."
  )
  vignette <- "Lacy_2024_trastuzumab"
  units <- list(
    time = "day",
    dosing = "trastuzumab dose events into central (the amount does not enter the tumour model; each dose resets the efficacy clock)",
    concentration = "mm^3 (tumour volume; one modelled cell is taken as 1 mm^3)"
  )
  dosing <- "central"

  covariateData <- list(
    TUM_VOL = list(
      description = "Tumour volume at time zero, the initial number of cancer cells",
      units = "mm^3",
      type = "continuous",
      reference_category = NULL,
      notes = "The authors set the initial cancer-cell count to the first mean data point, 285 mm^3 (code: Ni_0 = y_growth(1), with 1 mm^3 taken as one cell). Must be below the fixed total population tsmax.",
      source_name = "Ni_0"
    )
  )

  # cancer_cells is the paper's type-c Moran population; healthy cells are
  # N - cancer_cells and need no state of their own.
  paper_specific_compartments <- "cancer_cells"
  paper_specific_parameters <- c("ltime_cell_division", "fitness_cancer")

  compartmentData <- list(
    central = list(
      analyte = "relative trastuzumab amount (dose-event carrier; amount is not used by the tumour model)",
      units = "dose units as supplied",
      specimen = "not applicable",
      verified = TRUE
    ),
    cancer_cells = list(
      analyte = "cancer cells, Moran type c",
      units = "mm^3 (1 cell = 1 mm^3)",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (SCID beige, KPL-4 human breast cancer xenograft)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "KPL-4 HER2-positive human breast tumour cells inoculated into the mammary fat pad (3 million cells per mouse)",
    dose_range = "Trastuzumab once weekly for four doses (days 0, 7, 14, 21); vehicle control arm",
    regions = "preclinical",
    notes = paste(
      "Section 2.5: tumour volume measured twice weekly by caliper in 6-10 mice",
      "per arm with and without trastuzumab (Lewis Phillips et al. 2008).",
      "Fitted by grid search minimising the RMSE of the recursive",
      "expected-value model (Equation 5) against the mean tumour-volume curves:",
      "fc/fh to the vehicle arm (step 0.001), then effc to the treated arm",
      "(step 0.001) with fc/fh fixed (Figure S7)."
    )
  )

  ini({
    # The Moran population size and the time per division are set, not fitted
    # (Section 2.5).
    ltsmax <- fixed(log(5000)); label("Total Moran cell population N, healthy + cancer (mm^3)") # authors' code: N = 5000 ('1mm^3 of cancer volume related to one cell, guessed based on max of data'); not printed in the paper
    ltime_cell_division <- fixed(log(8 / 24)); label("Mean time per cell division (day)") # Section 2.5: 'Ehrlich cells divide around every 8 h', time per simulated division 8/N h
    lthalf <- fixed(log(5.8)); label("Trastuzumab half-life driving the waning efficacy (day)") # Section 2.5: 'Herceptin ... average half-life of 5.8 days'
    fitness_cancer <- 1.035; label("Fitness of cancer cells relative to healthy cells fc/fh (unitless)") # Table S2, 'No mutation, rm = 0': fc/fh = 1.035
    efficacy_cancer <- 0.055; label("Trastuzumab efficacy against cancer cells effc at the time of a dose (fraction)") # Table S2, 'No mutation, rm = 0': effc = 0.055
  })
  model({
    tsmax <- exp(ltsmax)
    time_cell_division <- exp(ltime_cell_division)
    thalf <- exp(lthalf)
    kel <- log(2) / thalf

    # Equation 4 with the efficacy restarted at every dose, as in the authors'
    # code; zero before the first dose.
    drug_rel <- 0
    tad_central <- tad(central)
    if (!is.na(tad_central)) {
      if (tad_central >= 0) {
        drug_rel <- exp(-kel * tad_central)
      }
    }
    efc <- fitness_cancer * (1 - efficacy_cancer * drug_rel)

    # Equation 5, E[Nc_n] = Nc + Nc fc / (Nc (fc - fh) + N fh) - Nc / N with
    # fh = 1, has N steps per division time tdiv; its continuous-time limit is
    # below, exact to O(1/N) per division time.
    total_fitness <- tsmax - cancer_cells + cancer_cells * efc
    div_rate <- tsmax / time_cell_division

    d/dt(central) <- -kel * central
    cancer_cells(0) <- TUM_VOL
    d/dt(cancer_cells) <- div_rate * (cancer_cells * efc / total_fitness - cancer_cells / tsmax)

    # Tumour volume is the cancer population (1 cell = 1 mm^3); the fit
    # minimised an unweighted RMSE, so no residual-error model was estimated.
    tumor_vol <- cancer_cells
  })
}
