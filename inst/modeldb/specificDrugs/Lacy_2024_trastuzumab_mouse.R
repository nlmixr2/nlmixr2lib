Lacy_2024_trastuzumab_mouse <- function() {
  description <- paste(
    "Preclinical (mouse; KPL-4 HER2-positive human breast cancer xenograft).",
    "Deterministic mean-field (expected-value) form of a three-type Moran",
    "birth-death model of tumour growth with a mutant cancer clone, fitted to",
    "mean vehicle and trastuzumab (Herceptin) tumour-volume data (Lacy 2024,",
    "Table S2 'Mutation' column). A fixed population of N cells (healthy +",
    "cancer + mutant, 1 cell taken as 1 mm^3) turns over once per 8-hour",
    "division time; a cell reproduces in proportion to its fitness relative to",
    "healthy cells and the daughter replaces a randomly chosen cell. Cancer",
    "cells mutate to the mutant clone with a fixed probability per division.",
    "Trastuzumab reduces the fitness of each cancer clone by a clone-specific",
    "efficacy that resets to its full value at every dose and wanes with the",
    "5.8-day trastuzumab half-life. The stochastic Moran simulations of the",
    "paper (fixation, tunnelling) are not represented; this file encodes the",
    "continuous-time limit of the recursive expected-value model the authors",
    "fitted. No between-animal or residual variability was estimated."
  )
  reference <- paste(
    "Lacy MS, Jenner AL. Impact of Resistance on Therapeutic Design: A Moran",
    "Model of Cancer Growth. Bull Math Biol. 2024;86(4):43.",
    "doi:10.1007/s11538-024-01272-6. Equations 1-5 and Supplementary",
    "Equations 6-12; parameters from Supplementary Table S2; constants not",
    "printed in the paper (N = 5000, initial tumour volume, weekly efficacy",
    "reset) from the authors' MATLAB code",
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
      description = "Tumour volume at time zero, the initial number of (non-mutant) cancer cells",
      units = "mm^3",
      type = "continuous",
      reference_category = NULL,
      notes = "The authors set the initial cancer-cell count to the first mean data point, 285 mm^3 (code: Ni_0 = y_growth(1), with 1 mm^3 taken as one cell); no mutant cells are present at time zero. Must be below the fixed total population tsmax.",
      source_name = "Ni_0"
    )
  )

  # cancer_cells and mutant_cells are the paper's type-c and type-m Moran
  # populations. The registered sensitive_cells / resistant_cells pair is not
  # used because the fitted efficacy against the mutant clone (0.7085) is
  # higher than against the original clone (0.052): the mutant clone here is
  # the fitter clone, not a treatment-resistant one. Healthy cells are
  # N - cancer_cells - mutant_cells and need no state of their own.
  paper_specific_compartments <- c("cancer_cells", "mutant_cells")
  paper_specific_parameters <- c("ltime_cell_division", "fitness_cancer", "fitness_mutant")

  compartmentData <- list(
    central = list(
      analyte = "relative trastuzumab amount (dose-event carrier; amount is not used by the tumour model)",
      units = "dose units as supplied",
      specimen = "not applicable",
      verified = TRUE
    ),
    cancer_cells = list(
      analyte = "original (non-mutant) cancer cells, Moran type c",
      units = "mm^3 (1 cell = 1 mm^3)",
      specimen = "tumor",
      verified = TRUE
    ),
    mutant_cells = list(
      analyte = "mutant cancer clone, Moran type m",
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
      "The model was fitted by grid search minimising the RMSE of the",
      "recursive expected-value model (Equation 5 extended to three cell",
      "types) against the mean tumour-volume curves: first the fitness ratios",
      "and mutation probability to the vehicle arm, then the two efficacies to",
      "the treated arm with the vehicle parameters fixed. The authors note the",
      "mutation probability and mutant fitness are not practically",
      "identifiable from these data and that the efficacy against the mutant",
      "clone has no certainty."
    )
  )

  ini({
    # The Moran population size and the time per division are set, not fitted
    # (Section 2.5): N was 'estimated by visually extrapolating the total number
    # of cells' and the division time is 8 h for Ehrlich cells (Kroll 1987).
    ltsmax <- fixed(log(5000)); label("Total Moran cell population N, healthy + cancer + mutant (mm^3)") # authors' code: N = 5000 ('1mm^3 of cancer volume related to one cell, guessed based on max of data'); not printed in the paper
    ltime_cell_division <- fixed(log(8 / 24)); label("Mean time per cell division (day)") # Section 2.5: 'Ehrlich cells divide around every 8 h', time per simulated division 8/N h
    lthalf <- fixed(log(5.8)); label("Trastuzumab half-life driving the waning efficacy (day)") # Section 2.5: 'Herceptin ... average half-life of 5.8 days'
    # Healthy-cell fitness fh is the reference (fixed to 1); the fitted values
    # are the fitness ratios fc/fh and fm/fh.
    fitness_cancer <- 1.033; label("Fitness of the original cancer clone relative to healthy cells fc/fh (unitless)") # Table S2, 'Mutation, rm != 0': fc/fh = 1.033; Section 3.4 text fc = 1.033 fh
    fitness_mutant <- 1.289; label("Fitness of the mutant cancer clone relative to healthy cells fm/fh (unitless)") # Table S2, 'Mutation, rm != 0': fm/fh = 1.289; Section 3.4 text fm = 1.289 fh
    f_mutation <- 1.1e-6; label("Probability that a dividing cancer cell produces a mutant daughter rm (fraction)") # Table S2, 'Mutation, rm != 0': rm = 1.1e-6; Section 3.4 text
    efficacy_cancer <- 0.052; label("Trastuzumab efficacy against the original cancer clone effc at the time of a dose (fraction)") # Table S2, 'Mutation, rm != 0': effc = 0.052; Section 3.4 text effc = 0.052
    efficacy_mutant <- 0.7085; label("Trastuzumab efficacy against the mutant cancer clone effm at the time of a dose (fraction)") # Table S2, 'Mutation, rm != 0': effm = 0.7085
  })
  model({
    tsmax <- exp(ltsmax)
    time_cell_division <- exp(ltime_cell_division)
    thalf <- exp(lthalf)
    kel <- log(2) / thalf

    # Equation 4 with the efficacy restarted at every dose, as in the authors'
    # code (drug_conc(n, ts) with ts the time of the most recent weekly dose):
    # the efficacy does not accumulate across doses. Zero before the first dose.
    drug_rel <- 0
    tad_central <- tad(central)
    if (!is.na(tad_central)) {
      if (tad_central >= 0) {
        drug_rel <- exp(-kel * tad_central)
      }
    }
    efc <- fitness_cancer * (1 - efficacy_cancer * drug_rel)
    efm <- fitness_mutant * (1 - efficacy_mutant * drug_rel)

    # Supplementary Equations 6-12: per division, a cell of each type is chosen
    # to reproduce with probability proportional to N_type * fitness, the
    # daughter of a cancer cell is a mutant with probability rm, and a cell of
    # each type dies with probability N_type / N. N divisions take tdiv, so the
    # expected recursion (Equation 5 for three types) has the continuous-time
    # limit below, exact to O(1/N) per division time.
    healthy_cells <- tsmax - cancer_cells - mutant_cells
    total_fitness <- healthy_cells + cancer_cells * efc + mutant_cells * efm
    div_rate <- tsmax / time_cell_division

    d/dt(central) <- -kel * central
    cancer_cells(0) <- TUM_VOL
    d/dt(cancer_cells) <- div_rate * (cancer_cells * efc * (1 - f_mutation) / total_fitness - cancer_cells / tsmax)
    d/dt(mutant_cells) <- div_rate * ((cancer_cells * efc * f_mutation + mutant_cells * efm) / total_fitness - mutant_cells / tsmax)

    # Tumour volume is the cancer plus mutant population (1 cell = 1 mm^3);
    # the fit minimised an unweighted RMSE, so no residual-error model was
    # estimated.
    tumor_vol <- cancer_cells + mutant_cells
  })
}
