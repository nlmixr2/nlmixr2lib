Abe_2009_linezolid <- function() {
  description <- paste(
    "One-compartment population PK model for intravenous and oral linezolid",
    "in adult Japanese and non-Japanese patients with Gram-positive",
    "infections (Abe 2009), with first-order absorption (bioavailability",
    "fixed to 1) and linear elimination. Clearance is the sum of a",
    "body-weight power term (reference 69.5 kg) and an age term that is",
    "flat below a 58-year breakpoint and declines linearly with age above",
    "it; the volume scales with body weight by a power function.",
    "Exponential IIV on CL, V and Ka; proportional residual error.",
    sep = " "
  )
  reference <- paste(
    "Abe S, Chiba K, Cirincione B, Grasela TH, Ito K, Suwa T (2009).",
    "Population pharmacokinetic analysis of linezolid in patients with",
    "infectious disease: application to lower body weight and elderly",
    "patients. Journal of Clinical Pharmacology 49(9):1071-1078.",
    "doi:10.1177/0091270009337947.",
    "Final estimates are from Table III (theta, Ka and omega^2) with the",
    "covariate equations of Table II.",
    sep = " "
  )
  vignette <- "Abe_2009_linezolid"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L"
  )
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "linezolid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "linezolid", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power function on the weight-dependent component of CL (exponent",
        "1.91) and on V (exponent 0.903), both normalised to the median body",
        "weight of 69.5 kg (Abe 2009 Table II footnote). Observed range",
        "30-190.5 kg (Table I).",
        sep = " "
      ),
      source_name = "WTKG"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters CL as the additive term theta4 * (110 - max(AGE, 58)): constant",
        "(theta4 * 52) below the 58-year breakpoint and decreasing linearly",
        "above it (Abe 2009 Table II, equations 2-3 and Figure 2). The paper's",
        "age indicator AGEC is used here only through the max(); see the",
        "vignette Errata for why AGEC = 1 is read as age < 58 years. Observed",
        "range 18-98 years (Table I).",
        sep = " "
      ),
      source_name = "AGE"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = male",
      notes = paste(
        "Gender on CL was significant in forward selection but removed at",
        "backward elimination (Abe 2009 Results, Model Building); not in the",
        "final model.",
        sep = " "
      ),
      source_name = "gender"
    ),
    RACE_JAPANESE = list(
      description = "Japanese ethnicity indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = non-Japanese",
      notes = paste(
        "Ethnicity was tested on CL and V in forward selection and not",
        "retained (Abe 2009 Results, Model Building); the higher Japanese",
        "exposure is explained by body weight and age.",
        sep = " "
      ),
      source_name = "ethnicity"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 455,
    n_studies = 5,
    n_observations = 2539,
    age_range = "18-98 years (mean 58.6, SD 18.3)",
    weight_range = "30-190.5 kg (mean 73.1, SD 24.4; median 69.5)",
    sex_female_pct = 41.8,
    race_ethnicity = "20% Japanese (study 5), 80% non-Japanese (studies 1-4, US/EU)",
    disease_state = paste(
      "Gram-positive infections: community-acquired pneumonia, skin and soft",
      "tissue infection, bacteremia, urinary tract infection, peritonitis and",
      "sepsis, including VRE and MRSA",
      sep = " "
    ),
    dose_range = "Linezolid 600 or 625 mg twice daily, IV and/or oral (a few samples after 200-580 mg)",
    regions = "Japan; United States / European Union",
    notes = paste(
      "One Japanese phase III study (MRSA, 600 mg bid, n = 91) and four",
      "non-Japanese phase II/III studies (n = 55, 94, 155, 60). Treatment was",
      "IV only in 52.7%, IV + PO in 43.5% and PO only in 3.7% of patients",
      "(Abe 2009 Table I). Concentrations mostly at steady state; HPLC-UV",
      "assay, LLOQ 0.01 ug/mL. NONMEM V, ADVAN2 TRANS2, FOCE.",
      sep = " "
    )
  )

  ini({
    lka <- log(0.583)
    label("Absorption rate constant (1/h)") # Table III 'Ka, h-1' final estimate = 0.583 (bootstrap 95% CI 0.223-0.947)

    lcl <- log(1.28)
    label("Body-weight-dependent component of CL at 69.5 kg (L/h)") # Table III 'theta1, L/h' = 1.28 (95% CI 0.541-2.02)

    lvc <- log(47.0)
    label("Volume of distribution at 69.5 kg (L)") # Table III 'theta2, L' = 47.0 (95% CI 44.7-49.7)

    lfdepot <- fixed(log(1))
    label("Oral bioavailability (fraction)") # Results: 'Bioavailability was fixed at 1 in the structural model'

    cov_wt_cl <- 1.91
    label("Power exponent of body weight on the weight-dependent CL component (unitless)") # Table III 'theta3' = 1.91 (95% CI 1.302-2.849)

    cov_wt_vc <- 0.903
    label("Power exponent of body weight on V (unitless)") # Table III 'theta5' = 0.903 (95% CI 0.805-1.021)

    cov_age_cl <- 0.0788
    label("Slope of the additive age component of CL on (110 - age) (L/h/year)") # Table III 'theta4' = 0.0788 (95% CI 0.0621-0.0953)

    lage_hinge <- fixed(log(58))
    label("Age breakpoint below which CL does not depend on age (year)") # Methods eq 2-3 and Results: breakpoint P1 = 58 years, fixed in the final model (Table II AGEC)

    # IIV: Table III 'omega' rows are variances (omega^2); Table II prints
    # them as CV% 46.6% (CL) and 25.9% (V). Table II does not list Ka IIV.
    etalka ~ 3.27 # Table III 'omegaKa' = 3.27 (95% CI 1.28-5.12)
    etalcl ~ 0.211 # Table III 'omegaCL' = 0.211 (95% CI 0.169-0.253); Table II 46.6%
    etalvc ~ 0.0642 # Table III 'omegaV' = 0.0642 (95% CI 0.037-0.087); Table II 25.9%

    propSd <- 0.0814
    label("Proportional residual error (fraction)") # Table II 'Residual variability (CV%)', row 'sigma2' = 8.14%
  })

  model({
    # Table II: CL = theta1 * (WT/69.5)^theta3 + theta4 * (110 - AGE) for
    # AGE >= 58 and theta1 * (WT/69.5)^theta3 + theta4 * 52 for AGE < 58;
    # max(AGE, age_hinge) writes both arms at once (110 - 58 = 52).
    age_hinge <- exp(lage_hinge)
    cl <- (exp(lcl) * (WT / 69.5)^cov_wt_cl + cov_age_cl * (110 - max(AGE, age_hinge))) * exp(etalcl)
    vc <- exp(lvc + etalvc) * (WT / 69.5)^cov_wt_vc
    ka <- exp(lka + etalka)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    f(depot) <- exp(lfdepot)

    # Dose in mg and volume in L give mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
