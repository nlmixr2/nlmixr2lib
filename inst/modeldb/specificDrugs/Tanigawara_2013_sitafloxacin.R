Tanigawara_2013_sitafloxacin <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption for oral",
    "sitafloxacin in Japanese healthy, elderly and renally impaired subjects",
    "and patients with community-acquired respiratory tract infection",
    "(Tanigawara 2013 final model, NONMEM V FO). Apparent clearance is",
    "proportional to Cockcroft-Gault creatinine clearance and 1.27-fold higher",
    "in non-patient subjects; apparent volume is proportional to body weight",
    "and 1.28-fold higher at age 65 years or older; ka is 2.31-fold higher",
    "fasted than fed. Between-subject variability is proportional",
    "(P = theta x (1 + eta)) and the residual error is additive."
  )
  reference <- paste(
    "Tanigawara Y, Kaku M, Totsuka K, Tsuge H, Saito A. Population",
    "pharmacokinetics and pharmacodynamics of sitafloxacin in patients with",
    "community-acquired respiratory tract infections. J Infect Chemother.",
    "2013;19(5):858-866. doi:10.1007/s10156-013-0580-2"
  )
  vignette <- "Tanigawara_2013_sitafloxacin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "sitafloxacin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "sitafloxacin", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance by the Cockcroft-Gault equation, raw mL/min (NOT BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tanigawara 2013 Methods ('The creatinine clearance (CLcr) was",
        "calculated using the Cockcroft-Gault equation') and Table 2 footnote",
        "('CLcr creatinine clearance (Cockcroft-Gault; ml/min)'). CL/F is",
        "directly proportional to it with no intercept: CL/F (L/h) = 2.58 x",
        "CLcr x 60/1000. Observed range 16-178 mL/min."
      ),
      source_name = "CLcr"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "V/F is directly proportional to body weight with no intercept: V/F",
        "(L) = 1.72 x BW. Observed range 33.5-95.0 kg."
      ),
      source_name = "BW"
    ),
    AGE_GE65 = list(
      description = "Age 65 years or older indicator (1 = age >= 65 years, 0 = age < 65 years)",
      units = "(binary)",
      type = "binary",
      reference_category = "age < 65 years (AGE_GE65 = 0)",
      notes = paste(
        "Table 2 V/F equation: 1.72 x BW for 'age < 65' and 1.72 x BW x 1.28",
        "for 'age >= 65'. Derive as as.integer(AGE >= 65); observed age range",
        "20-91 years."
      ),
      source_name = "age (< 65 / >= 65)"
    ),
    FED = list(
      description = "Fed state at dosing (1 = fed, 0 = fasted)",
      units = "(binary)",
      type = "binary",
      reference_category = "fed (FED = 1) carries the typical ka of 1.67 1/h",
      notes = paste(
        "Table 2 ka equation: 1.67 1/h 'fed' and 1.67 x 2.31 1/h 'fasted'.",
        "The paper calls the covariate 'fasting status' (Methods) and 'FOOD'",
        "(Table 2 row theta FOOD on ka). Applied per dose record."
      ),
      source_name = "fasting status / FOOD"
    ),
    DIS_HEALTHY = list(
      description = "Non-patient subject indicator (1 = clinical-pharmacology subject, 0 = patient with respiratory tract infection)",
      units = "(binary)",
      type = "binary",
      reference_category = "patient with community-acquired respiratory tract infection (DIS_HEALTHY = 0)",
      notes = paste(
        "Table 2 CL/F equation: 2.58 x CLcr x 60/1000 for 'patient' and the",
        "same times 1.27 for 'healthy volunteer'; the Results say CL/F 'was",
        "1.27 times higher in healthy volunteers than patients with RTIs'.",
        "The covariate the paper tested is 'disease status', and the Methods",
        "describe the comparison group as the 75 'non-patients including",
        "healthy subjects, renal-impaired subjects, and elderly subjects' of",
        "the clinical pharmacology studies (Table 1), so DIS_HEALTHY = 1 is",
        "read as any subject of those studies and DIS_HEALTHY = 0 as the 137",
        "patients of the phase III PK-PD study DU6859a-44."
      ),
      source_name = "disease status (patient / healthy volunteer)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 212L,
    n_studies = 6L,
    n_observations = 1497L,
    age_range = "20-91 years",
    weight_range = "33.5-95.0 kg",
    race_ethnicity = c(Japanese = 100),
    disease_state = paste(
      "137 patients with mild to moderate community-acquired respiratory",
      "tract infection (pneumonia, acute exacerbation of chronic bronchitis or",
      "acute bronchitis) in a phase III PK-PD study, plus 75 non-patients from",
      "five clinical pharmacology studies: 53 healthy male subjects (phase I",
      "and a healthy elderly/non-elderly study), 10 elderly patients with",
      "chronic respiratory tract disease and 12 renally impaired subjects."
    ),
    dose_range = paste(
      "Clinical pharmacology studies: 25-200 mg single oral doses, or 50 or",
      "100 mg twice daily or 100 mg three times daily for 7 days. Patients:",
      "50 mg (n = 109) or 100 mg (n = 28) twice daily for 7 days."
    ),
    regions = "Japan",
    renal_function = "Cockcroft-Gault CLcr 16-178 mL/min",
    notes = paste(
      "Tanigawara 2013 Table 1 and Methods. Dense sampling (5-31 samples per",
      "subject) in the clinical pharmacology studies and 2-5 samples per",
      "patient (trough, 1-3 h and 4-8 h post dose) in the PK-PD study. Sex",
      "distribution and covariate summary statistics are not reported; the",
      "phase I subjects were all men. Serum assayed by HPLC (clinical",
      "pharmacology) or LC-MS/MS (PK-PD study), LLOQ 0.010 mg/L."
    )
  )

  ini({
    # Tanigawara 2013 Table 2 'Estimate (SE)' column (final model, NONMEM V
    # first-order method, ADVAN2 TRANS2). Typical values are those of a
    # patient (DIS_HEALTHY = 0), aged < 65 years and fed.
    lka <- log(1.67); label("First-order absorption rate constant, fed (1/h)") # Table 2: ka = 1.67 (SE 0.470) 1/h; ka equation '1.67 (fed)'
    lcl <- log(2.58); label("Ratio of CL/F to Cockcroft-Gault creatinine clearance, (CL/F)/CLcr (unitless)") # Table 2: (CLt/F)/CLcr = 2.58 (SE 0.0810)
    lvc <- log(1.72); label("Apparent volume of distribution per kg body weight, age < 65 years (L/kg)") # Table 2: Vd/F = 1.72 (SE 0.0513) L/kg

    cov_dis_healthy_cl <- 1.27; label("Multiplicative factor on CL/F for non-patient subjects (unitless)") # Table 2: theta status on CLt/F = 1.27 (SE 0.0881)
    cov_age_ge65_vc <- 1.28; label("Multiplicative factor on V/F for age >= 65 years (unitless)") # Table 2: theta Age on Vd/F = 1.28 (SE 0.103)
    cov_fasted_ka <- 2.31; label("Multiplicative factor on ka in the fasted state (unitless)") # Table 2: theta FOOD on ka = 2.31 (SE 0.410)

    # Methods: P_i = theta x (1 + eta_i), eta ~ N(0, omega^2), with a
    # covariance between CL/F and V/F. Table 2 variances: CL/F 0.0757, V/F
    # 0.087, covariance 0.0522 (correlation 0.643), ka 4.57.
    etalcl + etalvc ~ c(0.0757, 0.0522, 0.087) # Table 2: omega^2 CLt/F 0.0757 (SE 0.0108), omega CLt/F,Vd/F 0.0522 (SE 0.0122), omega^2 Vd/F 0.087 (SE 0.0236)
    etalka ~ 4.57 # Table 2: omega^2 ka 4.57 (SE 3.18)

    # Methods: C_ij = C*_ij + epsilon_ij, epsilon ~ N(0, sigma^2); Table 2
    # sigma^2 = 0.00923, so the additive SD is sqrt(0.00923) = 0.0961 mg/L.
    addSd <- 0.0961; label("Additive residual error; SD (mg/L)") # Table 2: sigma^2 = 0.00923 (SE 0.00125) (mg/L)^2
  })
  model({
    # Table 2 equations. CLcr in mL/min x 60/1000 gives L/h, so CL/F is in
    # L/h; V/F in L; ka in 1/h. The proportional IIV form theta x (1 + eta)
    # is the as-fitted NONMEM FO parameterisation.
    cl <- exp(lcl) * CRCL * 60 / 1000 * cov_dis_healthy_cl^DIS_HEALTHY * (1 + etalcl)
    vc <- exp(lvc) * WT * cov_age_ge65_vc^AGE_GE65 * (1 + etalvc)
    ka <- exp(lka) * cov_fasted_ka^(1 - FED) * (1 + etalka)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg and volume in L give mg/L.
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
