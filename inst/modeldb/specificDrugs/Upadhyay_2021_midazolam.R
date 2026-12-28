Upadhyay_2021_midazolam <- function() {
  description <- paste(
    "Parametric time-to-event model for the time to undersedation",
    "(restart of unblinded midazolam) during a daily sedation-interruption",
    "phase in mechanically ventilated critically ill children given a",
    "blinded midazolam or blinded placebo infusion (Upadhyay 2021, DSI",
    "study primary-analysis cohort, n = 79, 138 events). Constant baseline",
    "hazard 0.0373 1/h, multiplied by (1 - 0.506 * ON_TREATMENT) for the",
    "blinded-midazolam arm and by exp(-0.0492 * (PRISM_II - 16)) for",
    "disease severity on admission. A simultaneously estimated constant",
    "dropout (extubation) hazard of 0.00237 1/h is carried as a separate",
    "cumulative hazard; it has no covariates and was judged non-informative.",
    "Time is hours since the start of the blinded infusion of one",
    "sedation-interruption occasion. Midazolam exposure (concentration or",
    "AUC) was tested and not retained, so there is no PK layer. No",
    "between-subject random effect and no residual error. Outputs `hazard`,",
    "`cumhaz`, `sur`, `hazard_drop`, `cumhaz_drop` and `sur_drop`."
  )
  reference <- paste(
    "Upadhyay PJ, Vet NJ, Goulooze SC, Krekels EHJ, de Wildt SN,",
    "Knibbe CAJ. Midazolam Infusion and Disease Severity Affect the Level",
    "of Sedation in Children: A Parametric Time-to-Event Analysis.",
    "Pharm Res. 2021;38(10):1711-1720.",
    "doi:10.1007/s11095-021-03113-w. PMID 34664207. Estimates from Table 2;",
    "hazard structure from Equations 1-3 and the final-model equation in",
    "the Results.",
    sep = " "
  )
  vignette <- "Upadhyay_2021_midazolam"
  units <- list(
    time = "h",
    dosing = "n/a (no dose events; the blinded arm enters as the ON_TREATMENT data column)",
    concentration = "probability (the outputs `sur` and `sur_drop` are survival probabilities, not drug concentrations)"
  )

  paper_specific_parameters <- c("lhaz_drop")

  compartmentData <- list(
    cumhaz = list(
      analyte = "cumulative hazard of undersedation requiring restart of unblinded midazolam",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    cumhaz_drop = list(
      analyte = "cumulative hazard of dropout by extubation during a sedation-interruption occasion",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    ON_TREATMENT = list(
      description = "Blinded study infusion during the sedation-interruption phase: 1 = blinded midazolam (the DSI study's control group), 0 = blinded placebo (the DSI study's intervention group)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Randomised arm, time-fixed per subject. Upadhyay 2021 Results:",
        "'Midazolam=1 for patients administered blinded midazolam and",
        "Midazolam=0 for patients administered blinded placebo'. Enters",
        "the hazard as the proportional difference of Equation 2,",
        "1 + COV * theta, with theta = -0.506, i.e. a 51% lower hazard on",
        "blinded midazolam. Placebo is the reference because it was the",
        "more frequent category (42 of 79 subjects; Equation 2 reference",
        "rule in the Methods)."
      ),
      source_name = "Midazolam"
    ),
    PRISM_II = list(
      description = "Paediatric Risk of Mortality II (PRISM II) score on admission to the paediatric intensive care unit",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed admission value. Enters the hazard exponentially,",
        "exp(theta * (PRISM II - 16)), centred at the cohort median 16",
        "(Equation 3; Table 1 total median 16, IQR 12-22; Results range",
        "0-44). theta = -0.0492 per point, so higher disease severity",
        "LOWERS the hazard of undersedation."
      ),
      source_name = "PRISMII"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened as an exponential covariate (Equation 3) and not retained (Upadhyay 2021 Results)."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened as an exponential covariate (Equation 3) and not retained (Upadhyay 2021 Results)."
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Screened as a proportional categorical covariate (Equation 2) and not retained (Upadhyay 2021 Results)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 79L,
    n_events = 138L,
    n_studies = 1L,
    age_range = "0 days to 18 years (Table 1: 16-17% 0-30 days, 57% 30 days-2 years, 26-27% 2-18 years)",
    weight_range = "median 4.60 kg (IQR 3.60-12.00) blinded midazolam, 5.69 kg (IQR 3.90-10.8) blinded placebo",
    sex_female_pct = 41.8,
    disease_state = "Mechanically ventilated critically ill children in the paediatric intensive care unit; leading admission diagnoses viral respiratory insufficiency and pneumonia (64% of all cases)",
    dose_range = "Midazolam continuous IV infusion before the first blinded infusion, median 150 ug/kg/h (IQR 100-224); blinded midazolam continued the prior rate, blinded placebo replaced it",
    regions = "Two of the three study centres of the Daily Sedation Interruption (DSI) trial (Netherlands Trial Register NL1913 / NTR2030)",
    disease_severity = "PRISM II median 16 (IQR 12-22, range 0-44); PIM 2 median 3.61% (IQR 1.62-7.80)",
    notes = paste(
      "Upadhyay 2021 Methods and Table 1: primary analysis cohort of 79",
      "patients (37 blinded midazolam, 42 blinded placebo) from two of",
      "the three DSI study centres, with up to three sedation-interruption",
      "occasions per patient (79 / 41 / 18 patients with a first / second",
      "/ third occasion) and 138 events. An external validation cohort",
      "of 42 patients (23 blinded midazolam, 19 blinded placebo) from the",
      "third centre was not used for estimation. Female 33 of 79 (Table 1:",
      "14 midazolam + 19 placebo). Fitted in NONMEM 7.4.3."
    )
  )

  ini({
    lhaz_base <- log(0.0373); label("Constant baseline hazard of undersedation on blinded placebo at PRISM II 16 (1/h)") # Table 2 'Baseline hazard (h-1)' = 0.0373 (RSE 17%)
    cov_on_treatment_haz <- -0.506; label("Proportional change in the hazard on blinded midazolam, hazard * (1 + theta) (unitless)") # Table 2 'Midazolam' = -0.506 (RSE 22.3%); Equation 2 form
    cov_prism_ii_haz <- -0.0492; label("Log-hazard slope per PRISM II point above 16 (unitless)") # Table 2 'PRISM II' = -0.0492 (RSE 31.9%); Equation 3 form, centred at the median 16
    lhaz_drop <- log(0.00237); label("Constant dropout (extubation) hazard (1/h)") # Table 2 'Dropout hazard (h-1)' = 0.00237 (RSE 16.9%)
  })
  model({
    # Upadhyay 2021 Equation 1: h(t) = h0(t) * lambda_Cat * lambda_Cont * Eff,
    # with a constant h0 (Results), lambda_Cat = 1 + COV * theta (Equation
    # 2) for the blinded-midazolam arm, lambda_Cont = exp(theta * (COV -
    # median)) (Equation 3) for PRISM II, and Eff = 1 because no midazolam
    # exposure metric was retained.
    hazard <- exp(lhaz_base) *
      (1 + cov_on_treatment_haz * ON_TREATMENT) *
      exp(cov_prism_ii_haz * (PRISM_II - 16))
    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0
    # Equation 5: probability of remaining adequately sedated.
    sur <- exp(-cumhaz)

    # Simultaneously estimated constant dropout hazard (extubation during
    # an occasion); no covariates were retained on it.
    hazard_drop <- exp(lhaz_drop)
    d/dt(cumhaz_drop) <- hazard_drop
    cumhaz_drop(0) <- 0
    sur_drop <- exp(-cumhaz_drop)
  })
}
