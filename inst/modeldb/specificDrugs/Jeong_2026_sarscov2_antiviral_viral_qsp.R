Jeong_2026_sarscov2_antiviral_viral_qsp <- function() {
  description <- "In vitro (Calu-3 human lung epithelial cells). QSP. Mechanistic target cell-infected cell-virus (T-I-V) viral-dynamics model of combined antiviral drug action against live-virus SARS-CoV-2, reconstructed by Jeong & Byun (2026) from the Wagoner et al. (2022) in-vitro dose-response dataset. Three drugs act on biologically distinct processes: camostat (a TMPRSS2 inhibitor) lowers the infection rate beta, while brequinar (a DHODH inhibitor) and EIDD-1931 (the active nucleoside of molnupiravir) lower the viral-production rate p. Each drug's effect enters through its single-drug Hill unaffected fraction fu = 1 - D^n / (ic50^n + D^n) evaluated at the static applied well concentration (uM), and the fractions are raised to a fitted interaction exponent alpha_syn (alpha = 1 Bliss-independent, alpha > 1 synergistic): beta_eff = beta * fu_camostat^alpha_syn, p_eff = p * (fu_brequinar * fu_eidd1931)^alpha_syn. The three viral kinetic rates (beta, p, delta, c) are fixed from Wang et al. (2020). A drug that is absent takes concentration 0, so its fu equals 1 and it drops out. Model-predicted combination efficacy is the treated-versus-control viral-load AUC reduction, Eviral = Emax * (1 - AUCtreated / AUCctrl) with Emax = 110, computed in the vignette from a treated solve and a drug-free control solve; the state auc_virus accumulates the viral-load integral for that ratio. Deterministic typical-value model: no between-subject variability and no residual error. The companion Bliss pharmacodynamic benchmark is modellib('Jeong_2026_sarscov2_antiviral_bliss_pd')."
  reference <- paste(
    "Jeong Y, Byun JH. (2026). Model-informed prediction of antiviral drug",
    "combination synergy from sparse data using complementary mechanistic and",
    "pharmacodynamic approaches. Front Pharmacol 17:1834793.",
    "doi:10.3389/fphar.2026.1834793. Viral-dynamics equations and drug-effect",
    "parameterisation from Methods 'Viral dynamics model for predicting efficacy",
    "and quantifying synergy'; fixed kinetic rates and initial conditions from",
    "Table 1 and Wang et al. (2020); single-drug Hill parameters from Table 2;",
    "interaction exponents from Table 1 ('alpha (Viral model)' column)."
  )
  vignette <- "Jeong_2026_sarscov2_antiviral_combination_synergy"

  # `target`, `infected` and `virus` are canonical viral-dynamics states;
  # `auc_virus` is a viral-load AUC accumulator with no canonical analogue.
  paper_specific_compartments <- c("auc_virus")

  units <- list(
    time = "h",
    dosing = "umol",
    concentration = paste(
      "uM for the applied drug concentrations CONC_CAMOSTAT_UM,",
      "CONC_BREQUINAR_UM and CONC_EIDD1931_UM; the virus state and auc_virus",
      "are in the arbitrary viability-derived units of the Wagoner 2022 assay"
    )
  )

  # Static applied well concentrations (uM) of each drug; 0 when the drug is
  # absent from a combination. Jeong & Byun fit on the diagonal of the
  # Wagoner 2022 dose matrix, so these are exogenous experiment settings, not
  # states.
  covariateData <- list(
    CONC_CAMOSTAT_UM = list(
      description = "Applied well concentration of camostat (0 when absent)",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Diagonal single-drug range 0.2-2.0 uM (Wagoner 2022).",
      source_name = "C"
    ),
    CONC_BREQUINAR_UM = list(
      description = "Applied well concentration of brequinar (0 when absent)",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Diagonal single-drug range 5-50 uM (Wagoner 2022).",
      source_name = "B"
    ),
    CONC_EIDD1931_UM = list(
      description = "Applied well concentration of EIDD-1931 (0 when absent)",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Diagonal single-drug range 0.04-0.40 uM (Wagoner 2022).",
      source_name = "E"
    )
  )

  # verified = TRUE -- each state checked against the Methods T-I-V equations
  # and the Table 1 initial conditions (T0 = 50000, I0 = 0, V0 = 5000, MOI 0.1).
  compartmentData <- list(
    target = list(
      analyte = "uninfected (target) Calu-3 lung epithelial cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected = list(
      analyte = "SARS-CoV-2-infected Calu-3 lung epithelial cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(
      analyte = "free SARS-CoV-2 virus (viability-derived, arbitrary assay units)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    auc_virus = list(
      analyte = "time-integral of the free-virus load (viral-load AUC accumulator)",
      units = "h",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (Calu-3 human lung epithelial cell line)",
    n_subjects = "Not applicable; typical-value fit to pooled in-vitro dose-response measurements",
    disease_state = "Live-virus SARS-CoV-2 (wild-type WA1) infection of Calu-3 cells",
    dose_range = paste(
      "Diagonal single-drug ranges: camostat 0.2-2.0 uM, brequinar 5-50 uM,",
      "EIDD-1931 0.04-0.40 uM; combinations C+E, B+E, C+B and C+B+E"
    ),
    notes = paste(
      "Source dose-response data are from Wagoner et al. (2022), live-virus",
      "SARS-CoV-2 experiments primarily in Calu-3 cells with a CellTiter-Glo",
      "viability readout. Jeong & Byun (2026) refit the model on a sparse",
      "diagonal-only design (seven of ten diagonal points) and report the",
      "interaction exponent for each combination; the default alpha_syn here is",
      "the triple-combination (C+B+E) value, with the pairwise values in the",
      "ini() comment."
    )
  )

  paper_specific_parameters <- c("pow_interaction_bliss")

  ini({
    # ==================================================================
    # Viral kinetic rates -- fixed from Wang et al. (2020) via Jeong &
    # Byun (2026) Table 1. Native Wang rates are per day; the /24 converts
    # them to per hour (the model integrates over a 96-h window). beta is
    # the same fixed value in every Table 1 row.
    # ==================================================================
    lkinfect <- fixed(log(2e-7 / 24))
    label("Infection rate constant beta; viral load in arbitrary (unitless) assay units (1/h)") # Table 1: beta = 2e-7/24
    lprod_virus <- fixed(log(5e3 / 24))
    label("Viral production rate per infected cell, p; viral load in arbitrary (unitless) assay units (1/(cells*h))") # Table 1: p = 5e3/24 (fix)
    lkdeath_infected <- fixed(log(0.5 / 24))
    label("Infected-cell death rate constant delta (1/h)") # Table 1: delta = 0.5/24 (fix)
    lkel_virus <- fixed(log(5 / 24))
    label("Free-virus clearance rate constant c (1/h)") # Table 1: c = 5/24 (fix)

    # ==================================================================
    # Single-drug Hill (Emax/IC50) parameters -- Jeong & Byun (2026)
    # Table 2, estimated from the single-drug dose-response fits and kept
    # fixed when the combination interaction exponent is fitted. IC50 in
    # uM; n is the dimensionless Hill coefficient.
    # ==================================================================
    ic50_camostat <- fixed(2.7579)
    label("Camostat single-drug IC50 (uM)") # Table 2: Camostat IC50 = 2.7579
    hill_camostat <- fixed(2.4835)
    label("Camostat single-drug Hill coefficient (unitless)") # Table 2: Camostat n = 2.4835
    ic50_brequinar <- fixed(193.3473)
    label("Brequinar single-drug IC50 (uM)") # Table 2: Brequinar IC50 = 193.3473
    hill_brequinar <- fixed(0.9165)
    label("Brequinar single-drug Hill coefficient (unitless)") # Table 2: Brequinar n = 0.9165
    ic50_eidd1931 <- fixed(3.2756)
    label("EIDD-1931 single-drug IC50 (uM)") # Table 2: EIDD IC50 = 3.2756
    hill_eidd1931 <- fixed(1.2862)
    label("EIDD-1931 single-drug Hill coefficient (unitless)") # Table 2: EIDD n = 1.2862

    # ==================================================================
    # Interaction exponent -- Jeong & Byun (2026) Table 1, 'alpha (Viral
    # model)' column. The only parameter estimated from the combination
    # data; alpha = 1 is Bliss-independent, alpha > 1 synergistic. Default
    # is the triple C+B+E value; the pairwise values are C+E 2.43,
    # B+E 2.36, C+B 2.77. Set per combination in the vignette.
    # ==================================================================
    pow_interaction_bliss <- 4.37
    label("Combination interaction exponent (unitless)") # Table 1 (Viral): C+B+E = 4.37

    # ==================================================================
    # Initial conditions -- Jeong & Byun (2026) Table 1 / Methods (MOI 0.1).
    # ==================================================================
    target0 <- fixed(50000)
    label("Initial uninfected target cells T0 (cells)") # Methods: T0 = 50,000
    virus0 <- fixed(5000)
    label("Initial free virus V0 in arbitrary assay units (unitless)") # Methods: V0 = 5,000 (MOI = 0.1)
  })

  model({
    kinfect <- exp(lkinfect)
    prod_virus <- exp(lprod_virus)
    kdeath_infected <- exp(lkdeath_infected)
    kel_virus <- exp(lkel_virus)

    # Single-drug unaffected fractions at the static applied concentrations
    # (Methods: fu_D = 1 - D^n / (IC50_D^n + D^n)). An absent drug has
    # concentration 0, so its fu is 1 and it leaves beta_eff / p_eff
    # unchanged.
    f_unaffected_camostat <-
      1 - CONC_CAMOSTAT_UM^hill_camostat /
        (ic50_camostat^hill_camostat + CONC_CAMOSTAT_UM^hill_camostat)
    f_unaffected_brequinar <-
      1 - CONC_BREQUINAR_UM^hill_brequinar /
        (ic50_brequinar^hill_brequinar + CONC_BREQUINAR_UM^hill_brequinar)
    f_unaffected_eidd1931 <-
      1 - CONC_EIDD1931_UM^hill_eidd1931 /
        (ic50_eidd1931^hill_eidd1931 + CONC_EIDD1931_UM^hill_eidd1931)

    # Drug-modulated infection and production rates (Methods:
    # beta_eff = beta * fu_C^alpha, p_eff = p * (fu_B * fu_E)^alpha).
    # Camostat lowers infectivity; brequinar and EIDD-1931 lower
    # production.
    beta_eff <- kinfect * f_unaffected_camostat^pow_interaction_bliss
    p_eff <- prod_virus * (f_unaffected_brequinar * f_unaffected_eidd1931)^pow_interaction_bliss

    # Target cell-infected cell-virus system (Methods; Wang et al. 2020).
    d/dt(target) <- -beta_eff * target * virus
    d/dt(infected) <- beta_eff * target * virus - kdeath_infected * infected
    d/dt(virus) <- p_eff * infected - kel_virus * virus
    # Viral-load AUC accumulator for the treated-vs-control efficacy ratio.
    d/dt(auc_virus) <- virus

    target(0) <- target0
    virus(0) <- virus0

    log10_viral_load <- log10(virus + 1)
  })
}
