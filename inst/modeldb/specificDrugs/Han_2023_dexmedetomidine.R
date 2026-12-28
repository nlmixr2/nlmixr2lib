Han_2023_dexmedetomidine <- function() {
  description <- "Two-compartment IV population PK model (typical values only) for dexmedetomidine in adults sedated for drug-induced sleep endoscopy, with no covariates retained (Han 2023)"
  reference <- paste(
    "Han L, Drover DR, Chen MC, Saxena AR, Eagleman SL, Nekhendzy V,",
    "Pritchard A, Capasso R. EEG response of dexmedetomidine during drug",
    "induced sleep endoscopy. Front Neurosci. 2023;17:1144141.",
    "doi:10.3389/fnins.2023.1144141.",
    sep = " "
  )
  vignette <- "Han_2023_dexmedetomidine"
  units <- list(time = "h", dosing = "ug", concentration = "ug/L") # Section 3.2: volumes in L, clearances in L/h; Figure 5 doses in mcg/kg and concentrations in ng/mL (= ug/L)

  covariateData <- list()

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Section 2.3); lowered AIC but not statistically significant, so not retained (Section 3.2).",
      source_name = "age"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Section 2.3); not retained (Section 3.2). Weight still enters through the mcg/kg dosing used in the study.",
      source_name = "weight"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Section 2.3); not retained (Section 3.2).",
      source_name = "BMI"
    ),
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Section 2.3); not retained (Section 3.2). Derivation formula not stated.",
      source_name = "FFM"
    )
  )

  compartmentData <- list(
    central = list(analyte = "dexmedetomidine", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "dexmedetomidine", units = "ug", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 46L, # Table 1: 46 of 51 enrolled subjects completed the study
    n_studies = 1L, # Section 2.1: single prospective observational study (Stanford)
    age_range = "26-82 years", # Table 1
    age_median = "54.1 years (mean)", # Table 1 (SD 11.9)
    weight_range = "54.6-135 kg", # Table 1
    weight_median = "90.3 kg (mean)", # Table 1 (SD 17.3)
    sex_female_pct = NULL, # Section 3.1 reports 40 males without stating the denominator (51 enrolled or 46 completers)
    race_ethnicity = "Mostly Caucasian (Discussion); no breakdown reported",
    disease_state = "Adults (ASA physical status I-III) undergoing elective drug-induced sleep endoscopy for diagnosis of obstructive sleep apnea",
    dose_range = "IV loading infusion 1-1.5 mcg/kg over 10-15 min, then 1-1.5 mcg/kg/h maintenance until the end of endoscopy",
    regions = "USA (Stanford University)",
    notes = "Table 1 (46 completers): height 153.7-193 cm (mean 175.4), BMI 18.9-39.1 kg/m^2 (mean 29.3), FFM 47.1-86.2 kg (mean 64.4), ASA 1-3 (mean 2.1). Section 3.1: mostly male (N = 40). Venous samples every 15 min for up to 2 h; model fitted in Phoenix 8.3."
  )

  ini({
    # Structural PK parameters (Section 3.2; Phoenix V, V2, Cl, Cl2 parameterisation).
    # The paper reports point estimates only -- no standard errors, no
    # between-subject variability and no residual-error magnitude.
    lcl <- log(69.5); label("Clearance (L/h)") # Section 3.2 and Abstract: clearances 69.5 and 168.9 L/h 'respectively' -> CL = 69.5 L/h (Figure 5 steady states confirm)
    lvc <- log(51.8); label("Central volume of distribution (L)") # Section 3.2 and Abstract: compartment volumes 51.8 L and 106.2 L -> V1 = 51.8 L
    lq <- log(168.9); label("Intercompartmental clearance (L/h)") # Section 3.2 and Abstract: second clearance 168.9 L/h
    lvp <- log(106.2); label("Peripheral volume of distribution (L)") # Section 3.2 and Abstract: second volume 106.2 L

    # Residual error: Section 3.2 reports 'a two-compartment model with an
    # additive error' was best (AIC -425.1); the magnitude is not reported.
    addSd <- fixed(0); label("Additive residual SD; not reported (ug/L)") # Section 3.2: additive error selected, value not reported
  })
  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
