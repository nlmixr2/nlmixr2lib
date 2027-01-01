Kristensen_2022_basalInsulin_nonlinear <- function() {
  description <- paste(
    "Methodology reference. Nonlinear (hyperbolic Emax) dose-response",
    "data-generating model without disease progression for basal insulin",
    "treat-to-target dose titration trials from Kristensen and Agerso 2022",
    "('Overcoming the titration paradox'). No patient data were fitted:",
    "this is one of four algebraic mixed-effects simulation models",
    "(linear vs. nonlinear, with vs. without linear disease progression)",
    "calibrated to match summary prebreakfast self-measured plasma glucose",
    "(SMPG) and median dose anchors from an insulin degludec clinical",
    "trial (NN1250-3579: mean SMPG 9.0 mmol/L at median dose 10 U in",
    "week 1, and 5.3 mmol/L at median dose 46 U in week 26). Prebreakfast",
    "SMPG follows SMPG = a - b * DOSE / (1 + c * DOSE), encoded with",
    "canonical ed50 = 1 / c = 66.6667 U so that b = Emax / ED50 is the",
    "initial slope (0.1997 (mmol/L)/U) and Emax = b * ed50 = 13.3166",
    "mmol/L. Correlated log-normal between-subject variability acts on",
    "baseline (20% CV) and slope (60% CV, correlation 0.5) with no IIV on",
    "ed50 and additive day-to-day error (variance 1 (mmol/L)^2). All",
    "parameter values are author-chosen simulation constants, wrapped in",
    "fixed(). Companion variants from the same paper:",
    "Kristensen_2022_basalInsulin_linear,",
    "Kristensen_2022_basalInsulin_linear_progression, and",
    "Kristensen_2022_basalInsulin_nonlinear_progression.",
    sep = " "
  )
  reference <- paste(
    "Kristensen NR, Agerso H. Dose/exposure-response modeling in dose",
    "titration trials: Overcoming the titration paradox.",
    "CPT Pharmacometrics Syst Pharmacol. 2022;11(12):1592-1603.",
    "doi:10.1002/psp4.12863. PMID 36125910. PMCID PMC9755917.",
    "Structural equation in Methods ('Simulation models', p. 1593);",
    "rounded values in Table 1 ('Nonlinear model' column, p. 1594);",
    "exact unrounded values and NONMEM control stream in Appendix S1",
    "(SimulationDataGeneration.R and Nonmem/Nonlinear.txt).",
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
        "driving dose of the algebraic hyperbolic dose-response model;",
        "no PK compartment is used. Put event columns (id, time, amt,",
        "evid) before DOSE in rxSolve() input tables so rxode2 treats",
        "DOSE as a covariate rather than an amt synonym.",
        sep = " "
      ),
      source_name = "DOSE"
    )
  )

  population <- list(
    species = "None (methodology paper; simulation-only basal insulin dose-response model calibrated to trial NN1250-3579 summary means, with no patient-level fit).",
    n_subjects = 100L,
    n_studies = 1L,
    disease_state = "Simulated exploratory basal insulin treat-to-target dose titration trial in diabetes (calibrated to insulin degludec trial NN1250-3579: mean SMPG 9.0 mmol/L at 10 U in week 1 and 5.3 mmol/L at 46 U in week 26).",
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
      "the paper's nonlinearity parameter c = 0.015 1/unit is reparameterised",
      "equivalently as canonical ed50 = 1/c = 66.666667 U (Methods p. 1593:",
      "'equivalent to 1/ED50').",
      sep = " "
    ),
    notes = paste(
      "Kristensen and Agerso 2022 simulated 1000 replicates per scenario",
      "across 2 trial sizes (rich: 100 subjects x 26 weeks; limited: 50",
      "subjects x 16 weeks), 5 dropout patterns (0%, 15%/30% random,",
      "15%/30% nonrandom), and 4 structural variants (Linear, Nonlinear,",
      "Linear + disease progression, Nonlinear + disease progression).",
      "Methods p. 1593 explicitly notes that no IIV was placed on c (or",
      "equivalently ED50) for simplicity; BSV is bivariate log-normal on",
      "a (20% CV) and b (60% CV) with correlation 0.5.",
      sep = " "
    )
  )

  ini({
    # Exact unrounded values from Appendix S1 SimulationDataGeneration.R
    # (lines 33-35): c = 0.015 1/U -> ed50 = 1/c = 66.666667 U;
    # b.NL = 3.7 / (46/(1 + 0.015*46) - 10/(1 + 0.015*10)) = 0.19974861 (mmol/L)/U
    # (Table 1 prints 0.200); a.NL = 9 + b.NL * 10/(1 + 0.015*10) = 10.736944 mmol/L
    # (Table 1 prints 10.7). Author-chosen simulation constants, hence fixed().
    lrbase <- fixed(log(10.736944)); label("Baseline prebreakfast SMPG without insulin treatment, a (mmol/L)")  # Table 1 Nonlinear model a = 10.7 mmol/L (rounded); SimulationDataGeneration.R a.NL = 9 + b.NL*10/(1+c*10)
    lslope <- fixed(log(0.19974861)); label("Initial glucose-lowering slope per unit of basal insulin, b = Emax/ED50 (mmol/L/U)")  # Table 1 Nonlinear model b = 0.200 (mmol/L)/unit (rounded); SimulationDataGeneration.R b.NL
    led50 <- fixed(log(66.666667)); label("Dose producing half-maximal glucose lowering, ED50 = 1/c (U)")  # Table 1 Nonlinear model c = 0.015 1/unit (Methods: c = 1/ED50); SimulationDataGeneration.R c = 0.015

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
    ed50 <- exp(led50)

    # Methods ('Simulation models') and Nonmem/Nonlinear.txt:
    # IPRE = PA - PB * DOSE / (1 + PC * DOSE) with PC = 1/ed50; Y = IPRE + EPS(1)
    fpg <- rbase - slope * DOSE / (1 + DOSE / ed50)
    fpg ~ add(addSd)
  })
}
