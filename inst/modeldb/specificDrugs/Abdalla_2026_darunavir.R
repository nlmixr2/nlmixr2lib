Abdalla_2026_darunavir <- function() {
  description <- paste(
    "Two-compartment population PK model for oral ritonavir-boosted",
    "darunavir in children with HIV aged 3-16 years and weighing 12-75 kg",
    "(pooled DELPHI, ARIEL and CHAPAS-4 trials; 162 children), used to",
    "support WHO weight-band dosing of a darunavir/ritonavir 120/20 mg",
    "fixed-dose combination tablet. First-order absorption with an",
    "absorption lag time for the tablet formulations only (none for the",
    "100 mg/mL oral suspension) and first-order elimination. Apparent",
    "intrinsic clearance is reduced by plasma alpha-1-acid glycoprotein",
    "(AAG) through the affinity form 1 / (1 + KAFF * AAG); clearance and",
    "central volume scale with body weight by estimated power exponents",
    "referenced to 70 kg. Between-subject variability on CL/F and Vc/F;",
    "proportional residual error. All clearances and volumes are apparent",
    "(/F)."
  )
  reference <- paste(
    "Abdalla S, Lallemant M, Compagnucci A, Nardone A, Giaquinto C, Gibb D,",
    "Chabala C, Burger D, Hirt D, Cressey TR. Pharmacokinetic Modeling to",
    "Support WHO Weight-Band Dosing of a New Pediatric Darunavir/Ritonavir",
    "(120/20 mg) Fixed-Dose Combination Tablet for Children aged at Least 3",
    "years and Weighing 10 to Less Than 35 kg. J Acquir Immune Defic Syndr.",
    "2026;101(12):1394-1401. doi:10.1097/QAI.0000000000003956.",
    "Parameter values from Table 3;",
    "covariate equations from Equations 1 and 2.",
    sep = " "
  )
  vignette <- "Abdalla_2026_darunavir"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect referenced to 70 kg on CL/F (Equation 1) and Vc/F",
        "(Equation 2), with the exponents estimated (Results: estimating",
        "them fitted better than fixing 0.75 and 1). Q/F and Vp/F are not",
        "weight-scaled: Equations 1-2 scale only CL/F and Vc/F, and Table 3",
        "gives Q/F in 'L/h' and Vp/F in 'L' against 'L/h/70 kg' and",
        "'L/70 kg' for CL/F and Vc/F. Range at first PK visit 12-75 kg",
        "(Table 2).",
        sep = " "
      ),
      source_name = "WT"
    ),
    AAG = list(
      description = "Plasma alpha-1-acid glycoprotein concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The paper reports AAG in mg/dL (Table 2: median 83, range 32-374",
        "mg/dL) and KAFF = 0.0254 dL/mg (Results text; Table 3 prints the",
        "unit as 'mg/dL', which is the AAG unit -- KAFF * AAG must be",
        "dimensionless). Converted to the canonical g/L: 1 g/L = 100 mg/dL,",
        "so cov_aag_cl = 0.0254 dL/mg * 100 = 2.54 L/g and CL/F is multiplied",
        "by 1 / (1 + cov_aag_cl * AAG). Treated as time-fixed.",
        sep = " "
      ),
      source_name = "AAG"
    ),
    FORM_TABLET = list(
      description = "Darunavir tablet formulation indicator (1 = tablet, 0 = 100 mg/mL oral suspension)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Reference (0) is the darunavir 100 mg/mL oral suspension used in",
        "ARIEL; tablets (75, 300, 600 or 800 mg; DELPHI and CHAPAS-4) are",
        "1. The absorption lag time applies to the tablet only (Results:",
        "'the addition of a lag time for the darunavir tablet formulation",
        "versus the oral suspension'; Table 3 'LAG time (hours) on DRV",
        "tablet'). The 120/20 mg fixed-dose combination tablet the paper",
        "simulates is FORM_TABLET = 1.",
        sep = " "
      ),
      source_name = "formulation"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "darunavir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "darunavir", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "darunavir", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 162,
    n_studies = 3,
    n_observations = 1521,
    age_range = "3-16 years",
    age_median = "11 years",
    weight_range = "12-75 kg",
    weight_median = "30 kg",
    sex_female_pct = 40.7,
    race_ethnicity = "not reported",
    disease_state = "HIV-1 infection; treatment-experienced children (DELPHI, ARIEL) and children failing first-line NNRTI-based ART switched to second-line darunavir/ritonavir (CHAPAS-4)",
    dose_range = paste(
      "darunavir/ritonavir as separate formulations: DELPHI median 450 mg",
      "(300-600) twice daily; ARIEL median 280 mg (220-280) twice daily,",
      "10 children switched to once daily; CHAPAS-4 median 600 mg (600-800)",
      "once daily; taken with food"
    ),
    regions = "not listed by country in this paper; CHAPAS-4 enrolled in Zambia, Uganda and Zimbabwe (Tsirizani 2024, Tsirizani_2024_darunavir.R)",
    aag_range = "32-374 mg/dL (median 83), i.e. 0.32-3.74 g/L",
    co_medication = "ritonavir boosting (oral solution 80 mg/mL, or 100 mg capsules or tablets); ritonavir concentration or exposure was not a significant covariate",
    notes = paste(
      "Table 2: DELPHI N = 79 (aged 6-16 y, 20-75 kg, 670 samples,",
      "intensive and sparse); ARIEL N = 26 (3-5 y, 12-19 kg, 371 samples,",
      "intensive and sparse, 100 mg/mL suspension); CHAPAS-4 N = 57",
      "(4-15 y, 15-47 kg, 480 samples, intensive). 96 male / 66 female.",
      "Steady-state sampling; 15 concentrations (<1%) below the LLOQ were",
      "imputed as LLOQ/2.",
      sep = " "
    )
  )

  ini({
    # Disposition (Table 3). The clearance estimate is the apparent INTRINSIC
    # clearance TVCLINT/F of Equation 1, before the AAG binding term.
    lcl <- log(35.2); label("Apparent intrinsic clearance CLint/F at 70 kg before the AAG term (L/h)") # Table 3 'CL/F (L/h/70 kg) 35.2'; Equation 1 'TVCLINT/F'
    lvc <- log(158); label("Apparent central volume Vc/F at 70 kg (L)") # Table 3 'Vc/F (L/70 kg) 158'
    lq <- log(3.83); label("Apparent intercompartmental clearance Q/F (L/h)") # Table 3 'Q/F (L/h) 3.83'
    lvp <- log(40); label("Apparent peripheral volume Vp/F (L)") # Table 3 'Vp/F (L) 40'
    lka <- log(0.787); label("First-order absorption rate constant ka (1/h)") # Table 3 'KA (hours-1) 0.787'
    ltlag <- log(0.528); label("Absorption lag time for the darunavir tablet (h)") # Table 3 'LAG time (hours) on DRV tablet 0.528'

    # Covariate effects (Table 3; Equations 1-2)
    cov_wt_cl <- 0.471; label("Power exponent of body weight on CL/F (unitless)") # Table 3 'theta for WT on clearance parameters 0.471'
    cov_wt_vc <- 0.588; label("Power exponent of body weight on Vc/F (unitless)") # Table 3 'theta for WT on volume parameters 0.588'
    cov_aag_cl <- 2.54; label("Affinity constant KAFF of the darunavir-AAG complex on CL/F (L/g)") # Table 3 'KAFF of AAG 0.0254'; Results '0.0254 dL/mg' -> x 100 = 2.54 L/g

    # IIV (Table 3 reports omega^2 directly)
    etalcl ~ 0.0634 # Table 3 'omega2 CL/F 0.0634'
    etalvc ~ 0.103 # Table 3 'omega2 Vc/F 0.103'

    # Residual error
    propSd <- 0.39; label("Proportional residual error (fraction)") # Table 3 'Proportional error (CV%) 39%'
  })

  model({
    # Equation 1: CL/F = TVCLINT/F * 1 / (1 + KAFF * AAG) * (WT / 70)^theta * exp(eta)
    # AAG enters in g/L, so cov_aag_cl carries KAFF converted to L/g.
    cl <- exp(lcl + etalcl) / (1 + cov_aag_cl * AAG) * (WT / 70)^cov_wt_cl
    # Equation 2: Vc/F = TVVc/F * (WT / 70)^theta * exp(eta)
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq)
    vp <- exp(lvp)
    ka <- exp(lka)
    # Lag time on the tablet formulation only; none for the oral suspension.
    tlag <- exp(ltlag) * FORM_TABLET

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag

    # Total plasma darunavir; dose mg / volume L = mg/L.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
