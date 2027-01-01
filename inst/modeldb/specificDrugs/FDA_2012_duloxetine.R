FDA_2012_duloxetine <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption for oral",
    "duloxetine (Cymbalta) in children and adolescents (7-17 years) with major",
    "depressive disorder, fitted by the sponsor (Eli Lilly) to sparse data pooled",
    "from studies F1J-MC-HMFN, HMCK and HMCL and summarised in the FDA Pediatric",
    "Clinical Pharmacology Review of NDA 21-427 supplement S-041 (signed 2012).",
    "The absorption rate constant is fixed to the adult value (0.168 1/h).",
    "Body surface area (power, reference 1.55 m^2) and daily dose (power,",
    "reference 60 mg) act on CL/F; race acts on V/F, read as a 1.31-fold V/F in",
    "non-Caucasian patients (the printed equation is garbled; see the vignette).",
    "Interindividual variability is on CL/F and V/F (diagonal; the final-model",
    "covariance was not printed); residual error is proportional (57%).",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. Clinical Pharmacology Review",
    "(pediatric, Best Pharmaceuticals for Children Act) for Cymbalta",
    "(duloxetine hydrochloride) capsules, NDA 21-427 efficacy supplement S-041",
    "(major depressive disorder in pediatric patients), applicant Eli Lilly,",
    "submission date April 19, 2012, review signed electronically October 2,",
    "2012 (Islam R. Younis, Ph.D.; Hao Zhu, Ph.D.), Reference ID 3198338.",
    "Population Pharmacokinetic Report, pp. 7-9 (Table 2, final-model equations",
    "p. 8, Table 3). Original NDA 21-427 approval: August 3, 2004.",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/21427%20duloxetine%20clinpharm%20bpca.pdf .",
    sep = " "
  )
  vignette <- "FDA_2012_duloxetine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    BSA = list(
      description = "Body surface area.",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL/F, (BSA / 1.55)^0.786 (FDA review p. 8 final-model",
        "equation). The review does not name the BSA formula used by the sponsor."
      ),
      source_name = "BSA"
    ),
    DOSE = list(
      description = "Current once-daily duloxetine dose.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL/F, (Dose / 60)^-0.216 (FDA review p. 8 final-model",
        "equation): CL/F falls as the daily dose rises. Doses in the pooled",
        "studies ranged from 20 to 120 mg once daily and were titrated within",
        "patients, so DOSE is a per-record value equal to the dose in force."
      ),
      source_name = "Dose"
    ),
    RACE_WHITE = list(
      description = "1 = Caucasian (White), 0 = non-Caucasian.",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (Caucasian) is the typical-value reference",
      notes = paste(
        "The review prints 'V/F = 1200 * (RACE+1.31)' (p. 8) without defining",
        "RACE. Read as a 1.31-fold V/F in non-Caucasian patients relative to the",
        "Caucasian reference (1200 L), implemented on (1 - RACE_WHITE). Under this",
        "reading the cohort mean V/F (69% Caucasian, p. 8) is about 1315 L, close",
        "to the pediatric V/F of 1340 L in Table 3 (p. 9); see the vignette Errata."
      ),
      source_name = "RACE"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "duloxetine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "duloxetine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 428L,
    n_studies = 3L,
    n_observations = 1581L,
    age_range = "7-17 years",
    weight_range = "23.2-111.1 kg (study HMFN)",
    sex_female_pct = 48,
    race_ethnicity = "69% Caucasian",
    disease_state = "Major depressive disorder (children and adolescents)",
    dose_range = "20-120 mg once daily, oral capsules",
    regions = "Not stated in the review",
    fitted_by = "sponsor (Eli Lilly)",
    notes = paste(
      "Pooled sparse data from open-label study F1J-MC-HMFN (62 patients, 319",
      "samples) and double-blind studies F1J-MC-HMCK (152 patients, 532 samples;",
      "60-120 mg flexible) and F1J-MC-HMCL (214 patients, 730 samples; 30 and",
      "60 mg fixed) (review Table 1, p. 7). 34% children (7-11 years), 66%",
      "adolescents (12-17 years); 52% male; 91% nonsmokers; 88% CYP2D6",
      "extensive metabolizers; 67% of female patients post-menarche (p. 8)."
    )
  )

  ini({
    lka <- fixed(log(0.168))
    label("Absorption rate constant ka, adult value (1/h)") # FDA review p. 8: 'Ka was fixed to the adult value of 0.168 h-1'
    lcl <- log(79.7)
    label("Apparent clearance CL/F at BSA 1.55 m^2 and 60 mg (L/h)") # FDA review p. 8 final-model equation 'CL/F = 79.7*...'; p. 1 '79.7 L/h (%SE = 4%)'
    lvc <- log(1200)
    label("Apparent volume V/F, Caucasian reference (L)") # FDA review p. 8 final-model equation 'V/F = 1200 * ...'; p. 1 '1200 L (%SE= 9%)'

    cov_bsa_cl <- 0.786
    label("Exponent of BSA on CL/F, reference 1.55 m^2 (unitless)") # FDA review p. 8 final-model equation '(BSA/1.55)^0.786'
    cov_dose_cl <- -0.216
    label("Exponent of daily dose on CL/F, reference 60 mg (unitless)") # FDA review p. 8 final-model equation '(Dose/60)^-0.216'
    cov_race_white_vc <- 0.31
    label("Fractional increase in V/F for non-Caucasian vs Caucasian patients (unitless)") # FDA review p. 8 'V/F = 1200 * (RACE+1.31)', read as a 1.31-fold V/F when non-Caucasian (vignette Errata)

    etalcl ~ log(1 + 0.68^2) # FDA review Table 3 (p. 9) 'Interpatient variability on CL/F (%)' = 68 (CV, log-normal)
    etalvc ~ log(1 + 0.87^2) # FDA review Table 3 (p. 9) 'Interpatient variability on V/F (%)' = 87 (CV, log-normal)

    propSd <- 0.57
    label("Proportional residual error (fraction)") # FDA review Table 3 (p. 9) 'Residual Error (%)' = 57; p. 8 'Residual error remained constant at 57%'
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (BSA / 1.55)^cov_bsa_cl * (DOSE / 60)^cov_dose_cl
    vc <- exp(lvc + etalvc) * (1 + cov_race_white_vc * (1 - RACE_WHITE))

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg and volume in L give mg/L; x1000 for ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
