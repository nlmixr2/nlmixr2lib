FDA_2009_ziprasidone_pooled <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption (no",
    "lag time) and linear elimination for oral ziprasidone in children,",
    "adolescents and adults (7-82 years), fitted by the sponsor",
    "(Pfizer) in NONMEM (FOCE with interaction) to the retrospective pooled",
    "data of two pediatric Tourette's syndrome / tic-disorder studies",
    "(128-044, 128-122) and adult schizophrenia studies (128-109, 128-114,",
    "128-115, 128-303), and reviewed in the FDA Clinical Pharmacology review",
    "of the NDA 20-825 pediatric supplement (2009). CL/F is a power function",
    "of body weight (normalised to 70 kg, estimated exponent 0.46) and age",
    "(normalised to 50 years, exponent 0.0747); ka is a power function of",
    "age (exponent -0.253). Independent log-normal between-subject",
    "variability on CL/F, V/F and ka; residual error is an exponential",
    "(constant coefficient of variation) term plus an additive term, encoded",
    "as combined proportional plus additive error. Companion file",
    "FDA_2009_ziprasidone_pooled_susp.R carries the sponsor's extension of",
    "this model to the oral suspension; FDA_2009_ziprasidone_a1281132.R is",
    "the sponsor's pediatric bipolar model.",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. Clinical Pharmacology /",
    "Biopharmaceutics Review (with Pharmacometric review) of Geodon",
    "(ziprasidone) capsules, NDA 20-825 SE5-032 pediatric supplement (bipolar",
    "I disorder, children and adolescents 10-17 years), sponsor Pfizer,",
    "submitted October 21, 2008; reviewer Andre Jackson, pharmacometrics",
    "secondary reviewer Hao Zhu; signed April 6-8, 2009. Drugs@FDA",
    "application NDA020825 (original approval February 5, 2001). Section 3.3",
    "'Retrospective Pooled Population Pharmacokinetic Analysis of",
    "Ziprasidone', PDF pp. 58-60 (equations, PDF p. 59; Table 2 'Parameter",
    "Estimates and Associated Standard Errors for Final Pharmacokinetic",
    "Model' and Table 3 'Effect of Age and Weight on Apparent Clearance',",
    "PDF p. 60), repeated as Table 1 on PDF p. 62.",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/020825_Ziprasidone_Clinpharm_PREA.pdf",
    sep = " "
  )
  vignette <- "FDA_2009_ziprasidone"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot")

  compartmentData <- list(
    depot = list(
      analyte = "ziprasidone",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ziprasidone",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL/F, (WT/70)^0.460 (review PDF p. 59 equation;",
        "Table 2 theta4, PDF p. 60)."
      ),
      source_name = "WT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effects on CL/F, (AGE/50)^0.0747, and on ka,",
        "(AGE/50)^-0.253 (review PDF p. 59 equations; Table 2 theta5 and",
        "theta6, PDF p. 60). Pooled age range 7-82 years (PDF p. 63)."
      ),
      source_name = "AGE"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Assessed by the sponsor (review Table 1 'Covariates Assessed in",
        "Population Pharmacokinetic Analysis', PDF p. 58; source coding",
        "SEX 0 = female, 1 = male) and not retained."
      )
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Assessed by the sponsor (review Table 1, PDF p. 58) and not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 511L,
    n_studies = 6L,
    age_range = "7-82 years",
    disease_state = paste(
      "Children and adolescents with Tourette's syndrome or chronic tic",
      "disorder (128-044 single dose, 128-122 multiple dose) and adults with",
      "schizophrenia (Phase 2 128-109 and 128-303; Phase 3 128-114 and",
      "128-115)."
    ),
    dose_range = paste(
      "Pediatric single oral-suspension doses of 5, 10 or 20 mg by weight",
      "band with breakfast (128-044) and twice-daily dosing (128-122); adult",
      "schizophrenia capsule",
      "regimens including 20 and 40 mg BID (the doses simulated in the",
      "sponsor's predictive check)."
    ),
    regions = "Multinational (Pfizer studies)",
    notes = paste(
      "Review PDF pp. 58 and 65: the retrospective analysis held 511",
      "subjects in total; the database extended with the adult oral",
      "suspension study A1281037 held 496 subjects and 2199 concentrations.",
      "Demographic summaries for the pooled analysis are not printed in the",
      "review."
    )
  )

  ini({
    # Review Section 3.3, Table 2 'Parameter Estimates and Associated
    # Standard Errors for Final Pharmacokinetic Model', PDF p. 60.
    lcl <- log(49.3)
    label("Apparent clearance CL/F at 70 kg and 50 years (L/h)") # Table 2 theta1 'CL/F (L/h)' 49.3 (SE 2.70%)
    lvc <- log(68.1)
    label("Apparent volume of distribution V/F (L)") # Table 2 theta2 'V/F (L)' 68.1 (SE 12.6%)
    lka <- log(0.0638)
    label("First-order absorption rate constant at 50 years (1/h)") # Table 2 theta3 'KA (h-1)' 0.0638 (SE 11.4%)

    cov_wt_cl <- 0.460
    label("Power exponent of body weight on CL/F (unitless)") # Table 2 theta4 'Effect of WT' 0.460 (SE 21.0%)
    cov_age_cl <- 0.0747
    label("Power exponent of age on CL/F (unitless)") # Table 2 theta5 'Effect of AGE' 0.0747 (SE 72.7%)
    cov_age_ka <- -0.253
    label("Power exponent of age on ka (unitless)") # Table 2 theta6 'Effect of AGE' -0.253 (SE 87.4%)

    # IIV: Table 2 '%CV Inter-Individual Variance'; variance = (CV/100)^2
    # (the sponsor's omega-as-CV convention, review PDF p. 14). The review
    # states no OMEGA block was identified (PDF p. 62).
    etalcl ~ 0.337^2 # Table 2 CL/F 33.7 %CV (SE 13.4%)
    etalvc ~ 0.349^2 # Table 2 V/F 34.9 %CV (SE 165%)
    etalka ~ 0.526^2 # Table 2 KA 52.6 %CV (SE 19.2%)

    # Residual error: Cp = Cp_hat * exp(eps1) + eps2 (PDF p. 60 equation).
    propSd <- 0.495
    label("Proportional (CCV) residual error SD (fraction)") # Table 2 'CCV Residual Error (as %CV)' 49.5 (SE 10.3%)
    addSd <- 7.65
    label("Additive residual error SD (ng/mL)") # Table 2 'Additive Residual Error (ug/L)' 7.65 (SE 81.0%)
  })

  model({
    # Review PDF p. 59 equations:
    # CL/F = theta1*(WT/70)^theta4*(AGE/50)^theta5*exp(eta1)
    # V/F  = theta2*exp(eta2)
    # Ka   = theta3*(AGE/50)^theta6*exp(eta3)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (AGE / 50)^cov_age_cl
    vc <- exp(lvc + etalvc)
    ka <- exp(lka + etalka) * (AGE / 50)^cov_age_ka

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg, volume in L -> mg/L; x 1000 gives ng/mL (= ug/L).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd) + add(addSd) + combined2()
  })
}
