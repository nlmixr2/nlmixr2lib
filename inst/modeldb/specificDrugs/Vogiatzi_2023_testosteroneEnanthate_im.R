Vogiatzi_2023_testosteroneEnanthate_im <- function() {
  description <- "One-compartment population PK model for total serum testosterone after intramuscular testosterone enanthate in adult men with hypogonadism, with first-order absorption from the injection depot and linear apparent elimination. No covariates were retained in the adult fit; the paper scales CL/F and V/F to adolescents by body weight with fixed allometric exponents (0.75 and 1) referenced to the 90.35 kg mean adult weight of the intramuscular arm. Fitted separately from the subcutaneous model (Vogiatzi_2023_testosteroneEnanthate_sc)."
  reference <- paste(
    "Vogiatzi MG, Jaffe JS, Amy T, Rogol AD.",
    "Allometric Scaling of Testosterone Enanthate Pharmacokinetics to Adolescent Hypogonadal Males (IM and SC Administration).",
    "J Endocr Soc 2023;7(6):bvad059.",
    "doi:10.1210/jendso/bvad059.",
    "Supplement: Mendeley Data doi:10.17632/rzdmvymc8w.1.",
    sep = " "
  )
  vignette <- "Vogiatzi_2023_testosteroneEnanthate"
  units <- list(time = "h", dosing = "mg", concentration = "ng/dL")

  # Doses are mg of testosterone enanthate (the ester) and the volume is L, so
  # central / vc is mg/L of testosterone; 1 mg/L = 1e5 ng/dL. CL/F and V/F are
  # apparent values on the ester-dose scale: they absorb the bioavailability
  # and the testosterone mass fraction of the ester, neither of which the paper
  # separates.
  compartmentData <- list(
    depot = list(analyte = "testosterone enanthate", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "testosterone (total)", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Not a covariate of the adult fit (stepwise search, Results 'Pharmacokinetic Parameters'). Used only for the paper's allometric scaling to adolescents (Methods 'Pharmacokinetics Analysis'): CL/F x (WT / 90.35)^0.75 and V/F x (WT / 90.35), 90.35 kg being the mean adult body weight of the intramuscular arm. Set WT = 90.35 to reproduce the adult fit.",
      source_name = "body weight"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened by stepwise covariate modelling but not retained (Results 'Pharmacokinetic Parameters')."
    ),
    BMI = list(
      description = "Body mass index.",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened by stepwise covariate modelling but not retained."
    ),
    HR = list(
      description = "Heart rate.",
      units = "beats/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened by stepwise covariate modelling; not significant for the intramuscular model (it was significant only for the subcutaneous model and was excluded from both)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    n_observations = 123L,
    age_range = "18-75 years (eligibility)",
    weight_mean = "90.35 kg (intramuscular arm)",
    sex_female_pct = 0,
    disease_state = "adult men with physician-diagnosed hypogonadism of any etiology and serum testosterone < 300 ng/dL on 2 occasions; already on intramuscular testosterone enanthate replacement at steady state",
    dose_range = "testosterone enanthate 200 mg intramuscularly, single dose on day 1",
    regions = "United States",
    baseline_testosterone = "mean predose total testosterone 642.5 ng/dL (SD 271.80), residual from prior replacement",
    notes = "Phase 2, 3-arm, open-label, multidose, parallel-group study NCT01887418 (Kaminetsky 2015, Sex Med 3:269-279). PK profile collected through week 4; LC-MS/MS testosterone assay. Fitted in Phoenix NLME 8.1, separately from the subcutaneous arm."
  )

  ini({
    lka <- log(0.0831); label("First-order absorption rate constant from the intramuscular depot; Ka (1/h)") # Supplemental Table 3, final IM model, tvKa 0.0831 1/h (Table 1 rounds to 0.08)
    lcl <- log(50.569); label("Apparent clearance of testosterone at 90.35 kg; CL/F (L/h)") # Supplemental Table 3, final IM model, tvCL 50.569 L/h (Table 1: 50.6)
    lvc <- log(13755.8); label("Apparent volume of distribution at 90.35 kg; V/F (L)") # Supplemental Table 3, final IM model, tvV 13755.8 L (Table 1: 13 800)

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of (WT / 90.35 kg) on CL/F (unitless)") # Methods 'Pharmacokinetics Analysis', standard exponent 0.75 for clearance
    cov_wt_vc <- fixed(1); label("Allometric exponent of (WT / 90.35 kg) on V/F (unitless)") # Methods 'Pharmacokinetics Analysis', volume scaled linearly with weight

    etalka ~ 0.480 # Supplemental Table 3, final IM model, 'omega Ka' 0.480 (Phoenix omega = variance)
    etalvc ~ 0.621 # Supplemental Table 3, final IM model, 'omega V' 0.621 (Phoenix omega = variance)
    etalcl ~ 1.76 # Supplemental Table 3, final IM model, 'omega CL' 1.76 (Phoenix omega = variance)

    propSd <- 0.244; label("Proportional (multiplicative) residual error (fraction)") # Supplemental Table 3, final IM model, residual variability 0.244; Supplemental Table 2, multiplicative error model
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / 90.35)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 90.35)^cov_wt_vc
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg/L -> ng/dL
    Cc <- central / vc * 1e5
    Cc ~ prop(propSd)
  })
}
