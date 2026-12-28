Chitnis_2016_metformin <- function() {
  description <- "Two-compartment population PK model for immediate-release oral metformin in healthy adults across bioequivalence studies (Chitnis 2016)"
  reference <- paste(
    "Chitnis SD, Han Y, Yamaguchi M, Mita S, Zhao R, Sunkara G, Kulmatycki K.",
    "Population Pharmacokinetic Modeling and Noncompartmental Analysis",
    "Demonstrated Bioequivalence Between Metformin Component of",
    "Metformin/Vildagliptin Fixed-Dose Combination Products and Metformin",
    "Immediate-Release Tablet Sourced From Various Countries.",
    "Clin Pharmacol Drug Dev. 2016;5(1):40-51. doi:10.1002/cpdd.191.",
    sep = " "
  )
  vignette <- "Chitnis_2016_metformin"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline body weight; power-scaled on CL/F and V2/F with 70 kg standard reference weight (reference value not stated in paper; Table 3 study median 64.7 kg, mean 66.3 kg).",
      source_name = "weight"
    ),
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline age; power-scaled on V2/F with 25-year reference matching Table 3 study median (reference value not stated in paper; study mean 28.4 years).",
      source_name = "age"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Male)",
      notes = "Screened on CL/F and V2/F (p. 45); statistically significant (dOFV > 3.84) but excluded because impact across the 90% covariate range was <15%.",
      source_name = "sex"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White)",
      notes = "Screened on CL/F relative to White (p. 45); statistically significant (dOFV = 35.2) but excluded as clinically negligible (2-3% change).",
      source_name = "race"
    ),
    RACE_BLACK = list(
      description = "Black / African American race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White)",
      notes = "Screened on CL/F relative to White (p. 45); statistically significant (dOFV = 35.2) but excluded as clinically negligible (2-3% change).",
      source_name = "race"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "metformin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "metformin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "metformin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 336L,
    n_studies = 8L,
    age_range = "18-50 years",
    age_median = "25.0 years",
    age_mean_sd = "28.4 +/- 8.4 years",
    weight_range = "45.0-111.1 kg",
    weight_median = "64.7 kg",
    weight_mean_sd = "66.3 +/- 10.5 kg",
    height_range = "148.0-192.0 cm",
    height_median = "169.0 cm",
    crcl_range = "61.8-151.6 mL/min",
    crcl_median = "103.4 mL/min",
    sex_female_pct = 52.7,
    race_ethnicity = c(White = 42.6, Asian = 51.2, Black = 5.65, Other = 0.595),
    disease_state = "Healthy adult volunteers",
    dose_range = "250-1000 mg single oral dose (250, 500, 850, or 1000 mg metformin IR as metformin/vildagliptin FDC or country-sourced metformin reference)",
    regions = "United States, Canada, China, Japan (UK-sourced reference used in US studies)",
    notes = "Pooled data from 8 open-label, randomized, single-dose, 2-way crossover bioequivalence studies in fasted healthy volunteers (Table 3 and Table 5). Country source of reference metformin (UK, Canada, China, Japan vs Novartis FDC; dOFV = 45.0, 1-3% effect on CL/F) and race (dOFV = 35.2, 2-3% effect on CL/F) were excluded as clinically negligible. LC-MS/MS assay LLOQ = 5 ng/mL (p. 42)."
  )

  ini({
    # Structural PK parameters (Table 4, p. 45)
    lcl <- log(59.5); label("Apparent oral clearance at 70 kg reference weight (L/h)") # Table 4, p. 45: CL/F = 59.5 L/h (RSE 1%)
    lvc <- log(211); label("Apparent central volume of distribution at 70 kg and 25 years (L)") # Table 4, p. 45: V2 = 211 L (RSE 2%)
    lka <- log(0.636); label("First-order oral absorption rate constant (1/h)") # Table 4, p. 45: Ka = 0.636 1/h (RSE 2%)
    lq <- log(6.2); label("Apparent intercompartmental clearance (L/h)") # Table 4, p. 45: Q = 6.2 L/h (RSE 3%)
    lvp <- log(106); label("Apparent peripheral volume of distribution (L)") # Table 4, p. 45: V3 = 106 L (RSE 5%)

    # Covariate effects (Table 4, p. 45)
    cov_wt_cl <- 0.51; label("Power exponent of body weight on apparent clearance (unitless)") # Table 4, p. 45: Effect of weight on CL = 0.51 (RSE 12%)
    cov_wt_vc <- 0.497; label("Power exponent of body weight on central volume (unitless)") # Table 4, p. 45: Effect of weight on V2 = 0.497 (RSE 19%)
    cov_age_vc <- -0.2; label("Power exponent of age on central volume (unitless)") # Table 4, p. 45: Effect of age on V2 = -0.2 (RSE 22%)

    # Inter-individual variability: Eq. 1 (p. 44) exponential random effects; omega^2 = log(CV^2 + 1)
    etalcl ~ 0.049385 # Table 4, p. 45: 'Intersubject variance for Cl' = 22.5% CV (RSE 3%); log(0.225^2 + 1)
    etalvc ~ 0.079152 # Table 4, p. 45: 'Intersubject variance for V2' = 28.7% CV (RSE 4%); log(0.287^2 + 1)
    etalka ~ 0.180674 # Table 4, p. 45: 'Intersubject variance for Ka' = 44.5% CV (RSE 4%); log(0.445^2 + 1)
    etalq ~ 0.207339 # Table 4, p. 45: 'Intersubject variance for Q' = 48% CV (RSE 4%); log(0.48^2 + 1)
    etalvp ~ 0.446287 # Table 4, p. 45: 'Intersubject variance for V3' = 75% CV (RSE 5%); log(0.75^2 + 1)

    # Combined residual error: Eq. 2 (p. 45) C_ij = C_pred,ij * (1 + eps_ij1) + eps_ij2
    # Table 4 prints ADD = 0.0359 (RSE 2%) and Prop = 3.59 (RSE 11%), transposing the two row
    # labels relative to Eq. 2 (eps1 = proportional, eps2 = additive) and Fig. 1b (~19% CV scatter).
    propSd <- 0.189473; label("Proportional residual error SD (fraction)") # Table 4 and Eq. 2, p. 45: sigma1^2 = 0.0359 (RSE 2%, printed under 'ADD'); sqrt(0.0359)
    addSd <- 1.894730; label("Additive residual error SD (ng/mL)") # Table 4 and Eq. 2, p. 45: sigma2^2 = 3.59 (ng/mL)^2 (RSE 11%, printed under 'Prop'); sqrt(3.59)
  })

  model({
    # 1. Individual PK parameters (Eq. 1, p. 44; Table 4, p. 45)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc * (AGE / 25)^cov_age_vc
    ka <- exp(lka + etalka)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    # 2. Micro-constants (1/h)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Two-compartment ODE system with first-order oral absorption (Results, p. 44)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 4. Plasma concentration (dose in mg, volume in L -> mg/L * 1000 = ng/mL) and residual error (Eq. 2, p. 45)
    Cc <- central / vc * 1000
    Cc ~ add(addSd) + prop(propSd)
  })
}
