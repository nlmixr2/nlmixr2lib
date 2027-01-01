Jeong_2026_sarscov2_antiviral_bliss_pd <- function() {
  description <- "In vitro (Calu-3 human lung epithelial cells). QSP benchmark. Static Bliss pharmacodynamic (Bliss PD) combination-efficacy model of antiviral drug combinations against live-virus SARS-CoV-2, the empirical benchmark of Jeong & Byun (2026) against their mechanistic viral-dynamics model. Predicted combination efficacy is Ebliss = Emax * (1 - prod(fu_D)^alpha_syn), where fu_D = 1 - D^n / (ic50^n + D^n) is each drug's single-drug Hill unaffected fraction at its static applied well concentration (uM), the product runs over camostat, brequinar and EIDD-1931 (the active nucleoside of molnupiravir), Emax = 110, and alpha_syn is a fitted interaction exponent on that product that bends the response away from Bliss independence (alpha = 1 reproduces the Bliss-independent expectation, alpha > 1 synergistic, alpha < 1 antagonistic). A drug that is absent takes concentration 0, so its fu equals 1 and it drops out of the product. There are no ODE states, dosing events or time dimension: efficacy is an algebraic function of the three concentrations evaluated at each record. Single-drug Hill parameters are fixed from Table 2; the interaction exponent is from Table 1 ('alpha (Bliss PD)' column). Deterministic typical-value model: no between-subject variability and no residual error. The companion mechanistic model is modellib('Jeong_2026_sarscov2_antiviral_viral_qsp')."
  reference <- paste(
    "Jeong Y, Byun JH. (2026). Model-informed prediction of antiviral drug",
    "combination synergy from sparse data using complementary mechanistic and",
    "pharmacodynamic approaches. Front Pharmacol 17:1834793.",
    "doi:10.3389/fphar.2026.1834793. Bliss PD efficacy equation from Methods",
    "'Bliss PD model for efficacy prediction and synergy scoring (benchmark)';",
    "single-drug Hill parameters from Table 2; interaction exponents from",
    "Table 1 ('alpha (Bliss PD)' column)."
  )
  vignette <- "Jeong_2026_sarscov2_antiviral_combination_synergy"

  units <- list(
    time = "h",
    dosing = "umol",
    concentration = paste(
      "uM for the applied drug concentrations CONC_CAMOSTAT_UM,",
      "CONC_BREQUINAR_UM and CONC_EIDD1931_UM; efficacy is a percentage"
    )
  )

  # Static applied well concentrations (uM) of each drug; 0 when the drug is
  # absent from a combination.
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
      "viability readout. The default alpha_syn here is the triple-combination",
      "(C+B+E) value from Table 1; the pairwise values are in the ini() comment."
    )
  )

  paper_specific_parameters <- c("pow_interaction_bliss")

  ini({
    # ==================================================================
    # Maximal efficacy -- Jeong & Byun (2026) Methods: Emax was set to 110
    # (not 100) to accommodate observed efficacies slightly above 100%
    # without truncation. Fixed.
    # ==================================================================
    lemax <- fixed(log(110))
    label("Maximal combination efficacy Emax (%)") # Methods: Emax set to 110

    # ==================================================================
    # Single-drug Hill (Emax/IC50) parameters -- Jeong & Byun (2026)
    # Table 2, estimated from the single-drug fits and kept fixed when the
    # interaction exponent is fitted. IC50 in uM; n dimensionless.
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
    # Interaction exponent -- Jeong & Byun (2026) Table 1, 'alpha (Bliss
    # PD)' column. The only parameter estimated from the combination data.
    # Default is the triple C+B+E value; the pairwise values are C+E 4.36,
    # B+E 4.72, C+B 5.72. Set per combination in the vignette.
    # ==================================================================
    pow_interaction_bliss <- 8.31
    label("Combination interaction exponent (unitless)") # Table 1 (Bliss PD): C+B+E = 8.31
  })

  model({
    emax <- exp(lemax)

    # Single-drug unaffected fractions at the static applied concentrations
    # (Methods: fu_D = 1 - D^n / (IC50_D^n + D^n)). An absent drug has
    # concentration 0, so its fu is 1 and it leaves the product unchanged.
    f_unaffected_camostat <-
      1 - CONC_CAMOSTAT_UM^hill_camostat /
        (ic50_camostat^hill_camostat + CONC_CAMOSTAT_UM^hill_camostat)
    f_unaffected_brequinar <-
      1 - CONC_BREQUINAR_UM^hill_brequinar /
        (ic50_brequinar^hill_brequinar + CONC_BREQUINAR_UM^hill_brequinar)
    f_unaffected_eidd1931 <-
      1 - CONC_EIDD1931_UM^hill_eidd1931 /
        (ic50_eidd1931^hill_eidd1931 + CONC_EIDD1931_UM^hill_eidd1931)

    # Bliss PD combination efficacy (Methods:
    # Ebliss = Emax * (1 - prod(fu_D)^alpha)). The exponent is applied to
    # the product of unaffected fractions, so at alpha = 1 this collapses
    # to the Bliss-independent expectation Emax * (1 - prod(fu_D)); alpha > 1
    # bends the surface above Bliss independence (synergy).
    f_unaffected_product <- f_unaffected_camostat * f_unaffected_brequinar * f_unaffected_eidd1931
    efficacy <- emax * (1 - f_unaffected_product^pow_interaction_bliss)
  })
}
