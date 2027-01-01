Vogiatzi_2023_testosteroneEnanthate_sc <- function() {
  description <- "One-compartment population PK model for total serum testosterone after subcutaneous testosterone enanthate in adult men with hypogonadism, with first-order absorption from the injection depot and linear apparent elimination. No covariates were retained in the adult fit; the paper scales CL/F and V/F to adolescents by body weight with fixed allometric exponents (0.75 and 1) referenced to the 93.16 kg mean adult weight of the subcutaneous arm. Fitted separately from the intramuscular model (Vogiatzi_2023_testosteroneEnanthate_im)."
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
      notes = "Not a covariate of the adult fit (stepwise search, Results 'Pharmacokinetic Parameters'). Used only for the paper's allometric scaling to adolescents (Methods 'Pharmacokinetics Analysis'): CL/F x (WT / 93.16)^0.75 and V/F x (WT / 93.16), 93.16 kg being the mean adult body weight of the subcutaneous arm. Set WT = 93.16 to reproduce the adult fit.",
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
      notes = "Selected as significant for the subcutaneous model by stepwise covariate modelling, then deliberately excluded by the authors because it had no consistent influence across the SC and IM models and limited clinical applicability. No coefficient was reported."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_studies = 1L,
    n_observations = 714L,
    age_range = "18-75 years (eligibility)",
    weight_mean = "93.16 kg (subcutaneous arm)",
    sex_female_pct = 0,
    disease_state = "adult men with physician-diagnosed hypogonadism of any etiology and serum testosterone < 300 ng/dL on 2 occasions; untreated at entry",
    dose_range = "testosterone enanthate 100 mg subcutaneously once weekly for 6 weeks (the 50 mg weekly arm was excluded from the analysis for high variability)",
    regions = "United States",
    baseline_testosterone = "mean predose total testosterone 232.8 ng/dL (SD 75.61)",
    notes = "Phase 2, 3-arm, open-label, multidose, parallel-group study NCT01887418 (Kaminetsky 2015, Sex Med 3:269-279). 7-day PK profiles at weeks 1 and 5, a full profile after the sixth dose, weekly predose and 24 h postdose samples; LC-MS/MS testosterone assay. One 9 h postdose outlier removed. Fitted in Phoenix NLME 8.1."
  )

  ini({
    lka <- log(0.0904); label("First-order absorption rate constant from the subcutaneous depot; Ka (1/h)") # Supplemental Table 3, final SC model, tvKa 0.0904 1/h (Table 1 rounds to 0.09)
    lcl <- log(60.794); label("Apparent clearance of testosterone at 93.16 kg; CL/F (L/h)") # Supplemental Table 3, final SC model, tvCL 60.794 L/h (Table 1: 60.8)
    lvc <- log(23824.3); label("Apparent volume of distribution at 93.16 kg; V/F (L)") # Supplemental Table 3, final SC model, tvV 23824.3 L (Table 1: 23 800)

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of (WT / 93.16 kg) on CL/F (unitless)") # Methods 'Pharmacokinetics Analysis', standard exponent 0.75 for clearance
    cov_wt_vc <- fixed(1); label("Allometric exponent of (WT / 93.16 kg) on V/F (unitless)") # Methods 'Pharmacokinetics Analysis', volume scaled linearly with weight

    etalka ~ 0.692 # Supplemental Table 3, final SC model, 'omega Ka' 0.692 (Phoenix omega = variance)
    etalvc ~ 0.392 # Supplemental Table 3, final SC model, 'omega V' 0.392 (Phoenix omega = variance)
    etalcl ~ 1.077 # Supplemental Table 3, final SC model, 'omega CL' 1.077 (Phoenix omega = variance)

    propSd <- 0.227; label("Proportional (multiplicative) residual error (fraction)") # Supplemental Table 3, final SC model, residual variability 0.227; Supplemental Table 1, multiplicative error model
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / 93.16)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 93.16)^cov_wt_vc
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg/L -> ng/dL
    Cc <- central / vc * 1e5
    Cc ~ prop(propSd)
  })
}
