Kristensen_2022_basalInsulin_linear_progression <- function() {
  description <- paste(
    "Methodology reference. Linear dose-response data-generating model",
    "with linear disease progression over time for basal insulin",
    "treat-to-target dose titration trials from Kristensen and Agerso 2022",
    "('Overcoming the titration paradox'). No patient data were fitted:",
    "this is one of four algebraic mixed-effects simulation models",
    "(linear vs. nonlinear, with vs. without linear disease progression)",
    "calibrated to match summary prebreakfast self-measured plasma glucose",
    "(SMPG) and median dose anchors from an insulin degludec clinical",
    "trial (NN1250-3579: mean SMPG 9.0 mmol/L at median dose 10 U in",
    "week 1, and 5.3 mmol/L at median dose 46 U in week 26, plus an",
    "upward disease-progression drift of 2 mmol/L over 26 weeks, i.e.",
    "0.0769 (mmol/L)/week). Prebreakfast SMPG follows SMPG = a - b * DOSE",
    "+ d * t (t in weeks), with correlated log-normal between-subject",
    "variability on baseline (20% CV) and slope (60% CV, correlation 0.5),",
    "no IIV on disease progression, and additive day-to-day error",
    "(variance 1 (mmol/L)^2). All parameter values are author-chosen",
    "simulation constants, wrapped in fixed(). Companion variants from",
    "the same paper: Kristensen_2022_basalInsulin_linear,",
    "Kristensen_2022_basalInsulin_nonlinear, and",
    "Kristensen_2022_basalInsulin_nonlinear_progression.",
    sep = " "
  )
  reference <- paste(
    "Kristensen NR, Agerso H. Dose/exposure-response modeling in dose",
    "titration trials: Overcoming the titration paradox.",
    "CPT Pharmacometrics Syst Pharmacol. 2022;11(12):1592-1603.",
    "doi:10.1002/psp4.12863. PMID 36125910. PMCID PMC9755917.",
    "Structural equation in Methods ('Simulation models', p. 1593);",
    "rounded values in Table 1 ('Linear model with disease progression'",
    "column, p. 1594); exact unrounded values and NONMEM control stream",
    "in Appendix S1 (SimulationDataGeneration.R and",
    "Nonmem/LinearTimeEffect.txt).",
    sep = " "
  )
  vignette <- "Kristensen_2022_titration_paradox"
  units <- list(time = "week", dosing = "U", concentration = "mmol/L")

  covariateData <- list(
    DOSE = list(
      description = "Current weekly daily basal insulin dose",
      units = "U",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TIME-VARYING within subject (daily insulin dose in units/day",
        "assigned for the given week). In the paper's treat-to-target",
        "titration algorithm, every subject starts at 10 U/day in week 1",
        "and adjusts weekly based on prebreakfast SMPG (+4 U for >7.0",
        "mmol/L, +2 U for >6.0 to 7.0 mmol/L, 0 U for 3.9 to 6.0 mmol/L,",
        "-2 U for <3.9 mmol/L, floored at 0 U). Enters directly as the",
        "driving dose of the algebraic dose-response model; time t is",
        "measured in weeks (matching WEEK = 1..26 in the source code).",
        "Put event columns (id, time, amt, evid) before DOSE in rxSolve()",
        "input tables so rxode2 treats DOSE as a covariate rather than an",
        "amt synonym.",
        sep = " "
      ),
      source_name = "DOSE"
    )
  )

  population <- list(
    species = "None (methodology paper; simulation-only basal insulin dose-response model calibrated to trial NN1250-3579 summary means, with no patient-level fit).",
    n_subjects = 100L,
    n_studies = 1L,
    disease_state = "Simulated exploratory basal insulin treat-to-target dose titration trial in diabetes with linear disease progression (+2 mmol/L over 26 weeks; calibrated to insulin degludec trial NN1250-3579).",
    dose_range = "Starting dose 10 U/day, titrated weekly by -2, 0, +2 or +4 U/day over 16 weeks (limited-data scenario, n = 50) or 26 weeks (rich-data scenario, n = 100) to prebreakfast SMPG target 3.9-6.0 mmol/L.",
    regions = "N/A",
    scope_note = paste(
      "Filed under inst/modeldb/pharmacodynamics/ rather than specificDrugs/",
      "because this is a simulation-only methodology paper with no patient",
      "data fitted, following the methodology-reference convention of",
      "Beal_2001_iv1cmt_bql, Wang_2019_oral1cmt_base, Kuan_2023_oral1cmt_permutation1,",
      "and Lin_2026_sc1cmt_coxTte. Parameter values use the exact unrounded",
      "expressions from the authors' SimulationDataGeneration.R rather than",
      "Table 1's 3-significant-digit rounded display (Table 1 footnote a);",
      "in Nonmem/LinearTimeEffect.txt the time slope is parameterised as",
      "PD * WEEK / 26 with PD = 2 mmol/L, identical to d = 2/26 = 0.07692308",
      "(mmol/L)/week multiplied by time t in weeks.",
      sep = " "
    ),
    notes = paste(
      "Kristensen and Agerso 2022 simulated 1000 replicates per scenario",
      "across 2 trial sizes (rich: 100 subjects x 26 weeks; limited: 50",
      "subjects x 16 weeks), 5 dropout patterns (0%, 15%/30% random,",
      "15%/30% nonrandom), and 4 structural variants (Linear, Nonlinear,",
      "Linear + disease progression, Nonlinear + disease progression).",
      "Between-subject variability is bivariate log-normal on baseline",
      "SMPG (a, 20% CV) and glucose-lowering slope (b, 60% CV) with",
      "correlation 0.5 on the log scale; disease progression d has no IIV.",
      sep = " "
    )
  )

  ini({
    # Exact unrounded values from Appendix S1 SimulationDataGeneration.R
    # (lines 31-32, 36): a = 9 + 3.7/36 * 10 = 10.027778 mmol/L (Table 1: 10.0),
    # b = 3.7/36 = 0.10277778 (mmol/L)/U (Table 1: 0.103),
    # d = 2/26 = 0.07692308 (mmol/L)/week (Table 1: 0.077).
    # Author-chosen simulation constants, hence wrapped in fixed().
    lrbase <- fixed(log(10.027778)); label("Baseline prebreakfast SMPG without insulin treatment, a (mmol/L)")  # Table 1 Linear + progression a = 10.0 mmol/L (rounded); SimulationDataGeneration.R a = 9 + 3.7/36*10
    lslope <- fixed(log(0.10277778)); label("Glucose-lowering effect per unit of basal insulin, b (mmol/L/U)")  # Table 1 Linear + progression b = 0.103 (mmol/L)/unit (rounded); SimulationDataGeneration.R b = 3.7/36
    slope_time <- fixed(0.07692308); label("Linear disease progression rate in prebreakfast SMPG over time, d (mmol/L/week)")  # Table 1 Linear + progression d = 0.077 (mmol/L)/week; SimulationDataGeneration.R d = 2/26 (2 mmol/L over 26 weeks)

    # Correlated bivariate log-normal IIV from Table 1 and
    # SimulationDataGeneration.R lines 39-44:
    #   sd.a = sqrt(log(0.20^2 + 1)) -> var_a = 0.03922071
    #   sd.b = sqrt(log(0.60^2 + 1)) -> var_b = 0.30748470
    #   cov_ab = 0.5 * sd.a * sd.b = 0.05490849
    etalrbase + etalslope ~ fixed(c(0.03922071, 0.05490849, 0.30748470))  # Table 1: BSV-a 20% CV, BSV-b 60% CV, corr 0.5; SimulationDataGeneration.R lines 39-44

    # Additive residual error: Table 1 Sigma = 1 (mmol/L)^2,
    # SimulationDataGeneration.R var.SMPG = 1.0 -> SD = 1 mmol/L.
    addSd <- fixed(1); label("Additive day-to-day residual error SD on SMPG (mmol/L)")  # Table 1 Sigma = 1 (mmol/L)^2; SimulationDataGeneration.R var.SMPG = 1.0
  })

  model({
    rbase <- exp(lrbase + etalrbase)
    slope <- exp(lslope + etalslope)

    # Methods ('Simulation models') and Nonmem/LinearTimeEffect.txt:
    # IPRE = PA - PB * DOSE + PD * WEEK/26 (with d = PD/26 and t in weeks)
    fpg <- rbase - slope * DOSE + slope_time * t
    fpg ~ add(addSd)
  })
}
