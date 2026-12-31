Zhou_2024_cetuximab_invitro <- function() {
  description <- paste(
    "In vitro (LIM1215 colorectal cancer cell line, cetuximab + NK-CD16 cells).",
    "Phenotypic-switching model of non-genetic resistance to cetuximab-induced",
    "antibody-dependent cellular cytotoxicity (ADCC; Zhou 2024). Two cell",
    "subpopulations, ADCC-sensitive and ADCC-resistant, grow at a shared",
    "first-order rate. While an ADCC challenge is on (TRT_PHASE = 1), sensitive",
    "cells switch to resistant at kmut and both are killed first-order with an",
    "effector efficacy that decays at kdecay from the start of each challenge;",
    "the resistant-cell kill rate also decays at res with the accumulated",
    "ADCC exposure time (resistance evolution). Off challenge, resistant cells",
    "revert to sensitive at krev. Clone-specific resistant-cell kill rates for",
    "the parental, R20 (20 challenge cycles) and W20 (R20 plus 20 washout",
    "generations) clones; the observation is percent ADCC viability relative",
    "to an untreated control.",
    sep = " "
  )
  reference <- paste(
    "Zhou J, Liu C, Tang Y, Li Z, Cao Y. Phenotypic switching as a non-genetic",
    "mechanism of resistance predicts antibody therapy regimens. iScience.",
    "2024;27(4):109450. doi:10.1016/j.isci.2024.109450",
    sep = " "
  )
  vignette <- "Zhou_2024_cetuximab"
  units <- list(
    time = "day",
    dosing = "n/a (no PK input; each 72-h ADCC challenge with 1 ug/mL cetuximab and NK-CD16 cells at E:T 1:1 enters through TRT_PHASE, T_ADCC_START and T_ADCC_PRIOR)",
    concentration = "cells per well (sensitive_cells, resistant_cells); viability in percent of untreated control"
  )

  covariateData <- list(
    TRT_PHASE = list(
      description = "ADCC-challenge indicator: 1 while a 72-h cetuximab + NK-CD16 challenge is on, 0 while it is off (recovery / washout in fresh medium).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no ADCC pressure)",
      source_name = "treatment on / off (Methods, Equations 3-6)",
      notes = paste(
        "Time-varying. Selects between the on-treatment Equations 3-4 and the off-treatment Equations 5-6.",
        "Every on/off switch must fall on an event-table record so the solver restarts at the discontinuity.",
        sep = " "
      )
    ),
    T_ADCC_START = list(
      description = "Time (days, relative to model time zero) at which the current or most recent ADCC challenge started.",
      units = "day",
      type = "continuous",
      reference_category = NULL,
      source_name = "t in exp(-k*t) (Equations 3-4; the deposited simulation code restarts t at 0 for every 3-day challenge)",
      notes = "Time-varying (constant within a challenge). The effector-efficacy decay exp(-kdecay * (t - T_ADCC_START)) restarts at each challenge."
    ),
    T_ADCC_PRIOR = list(
      description = "Accumulated ADCC exposure time (days) counted toward resistance evolution before the current challenge started.",
      units = "day",
      type = "continuous",
      reference_category = NULL,
      source_name = "n_time - t = (n - 1) * 3 in the deposited continuous-dosing code; 0 in the deposited on/off code",
      notes = paste(
        "Time-varying (constant within a challenge). The resistance-evolution clock is T_ADCC_PRIOR + (t - T_ADCC_START).",
        "The deposited continuous-dosing scripts (Figures 5C, 6) accumulate it over back-to-back challenges ((n - 1) * 3 days);",
        "the deposited on/off scripts (Figures 5D-F, 6) restart it at 0 for every challenge.",
        "Equation 7 derives w from 60 days of accumulated challenge time.",
        sep = " "
      )
    ),
    FRACTION_SENSITIVE_BASE = list(
      description = "Fraction of ADCC-sensitive cells at model time zero, measured by single-cell RNA sequencing.",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      source_name = "f (Equations 3-6); regressor F in the deposited Monolix model",
      notes = "Parental 0.239, R20 0.098, W20 0.169 (Results, Figure 4C; deposited data.csv). The regimen simulations of Figures 5-6 use the parental 0.239."
    ),
    CELLLINE_LIM1215R20 = list(
      description = "Cell-line indicator: 1 = LIM1215 R20 clone (after 20 cycles of ADCC challenge), 0 = another LIM1215 clone.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (parental LIM1215 when CELLLINE_LIM1215W20 is also 0)",
      source_name = "TYPE = 'R20' (Monolix categorical covariate in the deposited test1.mlxtran)",
      notes = "Mutually exclusive with CELLLINE_LIM1215W20; both 0 selects the parental LIM1215 clone. Time-fixed (per well)."
    ),
    CELLLINE_LIM1215W20 = list(
      description = "Cell-line indicator: 1 = LIM1215 W20 clone (R20 followed by 20 generations without ADCC), 0 = another LIM1215 clone.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (parental LIM1215 when CELLLINE_LIM1215R20 is also 0)",
      source_name = "TYPE = 'W20' (Monolix categorical covariate in the deposited test1.mlxtran)",
      notes = "Mutually exclusive with CELLLINE_LIM1215R20; both 0 selects the parental LIM1215 clone. Time-fixed (per well)."
    )
  )

  paper_specific_parameters <- c("lk_resistant_sensitive")

  compartmentData <- list(
    sensitive_cells = list(
      analyte = "ADCC-sensitive LIM1215 cells (scRNA clusters 2 and 4)",
      units = "cells per well",
      specimen = "not applicable",
      verified = TRUE
    ),
    resistant_cells = list(
      analyte = "ADCC-resistant LIM1215 cells (scRNA clusters 0, 1 and 3)",
      units = "cells per well",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (LIM1215 human colorectal cancer cell line, with NK-CD16 effector cells)",
    n_subjects = 3,
    n_studies = 1,
    disease_state = "KRAS wild-type colorectal cancer cell line with high EGFR expression",
    dose_range = "cetuximab 1 ug/mL with NK-CD16 cells at an effector-to-target ratio of 1:1, 72-h challenges",
    notes = paste(
      "Three single-cell-derived LIM1215 clones (parental, R20, W20), one ADCC viability profile each",
      "(0, 4, 24, 48 and 72 h; triplicate wells averaged), 5,000 tumour cells per well.",
      "The sensitive-cell fractions come from single-cell RNA sequencing of 3,560 LIM1215 cells.",
      "SW48 and Caco-2 cells were characterised experimentally but not modelled.",
      sep = " "
    )
  )

  ini({
    lkgrow <- fixed(log(0.4))
    label("Cell growth rate g, both subpopulations (1/day)") # Table 1 'g' = 0.4, 'Calculated from cell proliferation data'; fixed in the deposited Monolix model
    lkmut <- log(0.347)
    label("Sensitive-to-resistant switching rate mu_SR while ADCC is on (1/day)") # Table 1 'mu_SR' = 0.347 (RSE 944%)
    lk_resistant_sensitive <- fixed(log(0.0014))
    label("Resistant-to-sensitive switching rate mu_RS while ADCC is off (1/day)") # Table 1 'mu_RS' = 0.0014, 'Calculated from R20 and W20 R and S fraction' (separate fit)
    lkkill_sens <- fixed(log(5))
    label("Sensitive-cell death rate ds under ADCC (1/day)") # Table 1 'ds' = 5, 'Fixed per prior analysis'
    lkkill_resist <- log(4.26)
    label("Resistant-cell death rate dr under ADCC, parental clone (1/day)") # Table 1 'dr - Parental' = 4.26 (RSE 21.1%)
    cov_cellline_lim1215r20_kkill_resist <- log(0.78 / 4.26)
    label("Log ratio of the R20 to the parental resistant-cell death rate (unitless)") # Table 1 'dr - R20' = 0.78 (RSE 19.9%) over 'dr - Parental' = 4.26; deposited populationParameters.txt 'beta_dr_TYPE_R20' = -1.7036
    cov_cellline_lim1215w20_kkill_resist <- log(3.76 / 4.26)
    label("Log ratio of the W20 to the parental resistant-cell death rate (unitless)") # Table 1 'dr - W20' = 3.76 (RSE 75.7%) over 'dr - Parental' = 4.26; deposited populationParameters.txt 'beta_dr_TYPE_W20' = -0.1265
    lkdecay <- log(2.67)
    label("ADCC efficacy decay rate k within a challenge (1/day)") # Table 1 'k' = 2.67 (RSE 17.7%)
    lkdecay_resistant_kill_exposure <- fixed(log(0.028))
    label("Resistance evolution rate w (1/day)") # Table 1 'W' = 0.028, 'Calculated from dr-Parental and dr-R20' (Equation 7: log(4.26/0.78)/60 = 0.0283); not part of the 72-h Monolix fit
    lrbase <- fixed(log(5000))
    label("Initial total cell number per well N (cells)") # Methods 'ADCC assay': 5,000 cells/well; deposited SRcell 'N = 5000'
    propSd <- 0.152
    label("Proportional residual error on ADCC viability (fraction)") # deposited model_estimation/test1/populationParameters.txt 'b' = 0.1516 (not printed in the paper)
  })
  model({
    kgrow <- exp(lkgrow)
    kmut <- exp(lkmut)
    k_resistant_sensitive <- exp(lk_resistant_sensitive)
    kkill_sens <- exp(lkkill_sens)
    kkill_resist <- exp(lkkill_resist + cov_cellline_lim1215r20_kkill_resist * CELLLINE_LIM1215R20 + cov_cellline_lim1215w20_kkill_resist * CELLLINE_LIM1215W20)
    kdecay <- exp(lkdecay)
    kdecay_resistant_kill_exposure <- exp(lkdecay_resistant_kill_exposure)
    rbase <- exp(lrbase)

    # Time since the start of the current challenge (effector-efficacy clock)
    # and accumulated challenge time (resistance-evolution clock).
    tchal <- t - T_ADCC_START
    tres <- T_ADCC_PRIOR + tchal

    sensitive_cells(0) <- FRACTION_SENSITIVE_BASE * rbase
    resistant_cells(0) <- (1 - FRACTION_SENSITIVE_BASE) * rbase

    # Equations 3-4 while TRT_PHASE = 1, Equations 5-6 while TRT_PHASE = 0
    d/dt(sensitive_cells) <- kgrow * sensitive_cells -
      TRT_PHASE * (kmut + kkill_sens * exp(-kdecay * tchal)) * sensitive_cells +
      (1 - TRT_PHASE) * k_resistant_sensitive * resistant_cells
    d/dt(resistant_cells) <- kgrow * resistant_cells +
      TRT_PHASE * (kmut * sensitive_cells - kkill_resist * exp(-kdecay_resistant_kill_exposure * tres) * exp(-kdecay * tchal) * resistant_cells) -
      (1 - TRT_PHASE) * k_resistant_sensitive * resistant_cells

    cells_total <- sensitive_cells + resistant_cells
    # ADCC viability relative to an untreated control growing at p
    # (deposited SRcell: V = 100*(S+R)/(N*exp(g*t)))
    viability <- 100 * cells_total / (rbase * exp(kgrow * t))
    viability ~ prop(propSd)
  })
}
