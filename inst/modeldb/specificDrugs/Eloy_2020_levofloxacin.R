Eloy_2020_levofloxacin <- function() {
  description <- paste(
    "One-compartment population pharmacokinetic model with first-order",
    "absorption and first-order elimination for oral levofloxacin in adults",
    "treated for bone and joint infections, from Eloy 2020. Apparent",
    "clearance is a power function of age (centred on 58 years) and of the",
    "MDRD-estimated glomerular filtration rate (centred on 105",
    "mL/min/1.73 m^2). Correlated log-normal between-subject variability on",
    "CL/F and V/F (the covariance fixed); no variability on ka; proportional",
    "residual error.",
    sep = " "
  )
  reference <- paste(
    "Eloy G, Lebeaux D, Launay M, Fernandez-Gerlinger MP, Billaud E,",
    "Douez E, Mainardi JL, Bouyer B, Jullien V.",
    "Influence of Renal Function and Age on the Pharmacokinetics of",
    "Levofloxacin in Patients with Bone and Joint Infections.",
    "Antibiotics (Basel). 2020;9(7):401. doi:10.3390/antibiotics9070401.",
    "PMC7399966. Final estimates are Table 2; the covariate equation is in",
    "Results section 2.2.",
    sep = " "
  )
  vignette <- "Eloy_2020_levofloxacin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "levofloxacin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "levofloxacin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    AGE = list(
      description = "Age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on CL/F (exponent -0.52) centred on 58 years, the",
        "cohort mean rounded (Table 1 mean 57.5 +/- 20.1 years; Methods",
        "4.3 'P = TV(P) x (COV/mean COV)^thetaCOV').",
        sep = " "
      ),
      source_name = "AGE"
    ),
    CRCL = list(
      description = paste(
        "Glomerular filtration rate estimated by the Modification of Diet in",
        "Renal Disease (MDRD) equation, in mL/min/1.73 m^2 (BSA-normalized).",
        sep = " "
      ),
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on CL/F (exponent 0.48) centred on 105",
        "mL/min/1.73 m^2, the cohort mean rounded (Table 1 GFR 104.8 +/- 46.4).",
        "The source calls this column GFR and computes it with the MDRD",
        "formula (Methods 4.1); Cockcroft-Gault creatinine clearance was",
        "tested as an alternative and not retained (Results 2.2).",
        sep = " "
      ),
      source_name = "GFR"
    )
  )

  # Covariates the source screened and did not retain in the final model.
  # Documentation only -- none is referenced in model().
  covariatesDataExcluded <- list(
    CRP = list(
      description = "C-reactive protein.",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Significant on CL/F in forward selection (explained 14% of the CL/F IIV) but removed in backward elimination (Results 2.2). No coefficient is reported."
    ),
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods 4.1, 4.3) and not retained. No coefficient is reported."
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male).",
      units = "(binary)",
      type = "binary",
      reference_category = "male",
      notes = "Screened as a categorical covariate (Methods 4.3, coded for male patients in the source) and not retained. No coefficient is reported."
    ),
    CONMED_RIFAMPICIN = list(
      description = "Concomitant rifampicin (rifampin), 1 = yes.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant rifampicin)",
      notes = "31 of 59 patients received rifampicin; no significant effect on CL/F (Results 2.1; Discussion). No coefficient is reported."
    ),
    TPRO = list(
      description = "Serum total protein.",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods 4.1, 4.3) and not retained. No coefficient is reported."
    ),
    TBILI = list(
      description = "Total bilirubin.",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods 4.1) and not retained. No coefficient is reported."
    ),
    ALT = list(
      description = "Alanine aminotransferase (SGPT).",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods 4.1) and not retained. No coefficient is reported."
    ),
    AST = list(
      description = "Aspartate aminotransferase (SGOT).",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods 4.1) and not retained. No coefficient is reported. Albumin was not investigated because it was missing for 51 of 59 patients (Results 2.1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 59,
    n_studies = 1,
    n_observations = 197,
    age_mean = "57.5 years (SD 20.1)",
    weight_mean = "72.1 kg (SD 15.9)",
    sex_female_pct = 52.5,
    disease_state = paste(
      "adults hospitalised for a bone and joint infection (57% spine",
      "surgical-site infection, 33% limb surgical-site infection, 9%",
      "osteoarthritis, 1% spondylodiscitis; 76% with surgical material);",
      "patients on renal replacement therapy were excluded"
    ),
    renal_function = "MDRD eGFR mean 104.8 mL/min/1.73 m^2 (SD 46.4); Cockcroft-Gault creatinine clearance mean 120.2 mL/min (SD 74.35)",
    dose_range = "oral levofloxacin 500 mg once daily (n = 5), 750 mg once daily (n = 45), 500 mg twice daily (n = 8) or 750 mg twice daily (n = 1)",
    co_medication = "concomitant rifampicin in 31 of 59 patients",
    regions = "France (Hopital Europeen Georges Pompidou, Paris; single centre)",
    notes = paste(
      "Prospective routine-care study, April 2016 - December 2017; 28 men,",
      "31 women (Results 2.1; Table 1). Sampling after at least 2-3 days of",
      "treatment: a trough, then 1 h and 3 h after the next intake and",
      "just before the following one. Total plasma levofloxacin by LC-MS/MS",
      "(calibration range 0.1-24 mg/L). Fitted in NONMEM 7.3 (FOCE-I)."
    )
  )

  ini({
    # Structural parameters. Table 2 'Original Dataset' column; apparent
    # parameters (oral data only).
    lka <- log(0.895); label("First-order absorption rate constant, ka (1/h)") # Table 2 Ka = 0.895 1/h (RSE 34%)
    lcl <- log(6.10); label("Apparent clearance at AGE 58 years and GFR 105 mL/min/1.73 m^2, CL/F (L/h)") # Table 2 CL/F = 6.10 L/h (RSE 6%)
    lvc <- log(90.6); label("Apparent volume of distribution, V/F (L)") # Table 2 V/F = 90.6 L (RSE 8%)

    # Covariate effects: power functions of the mean-normalised covariate
    # (Results 2.2 'CL/F (L/h) = 6.1 x (AGE/58)^-0.52 x (GFR/105)^0.48').
    cov_age_cl <- -0.52; label("Power exponent of AGE/58 on CL/F (unitless)") # Table 2 theta AGE,CL = -0.52 (RSE 28%)
    cov_crcl_cl <- 0.48; label("Power exponent of GFR/105 on CL/F (unitless)") # Table 2 theta GFR,CL = 0.48 (RSE 41%)

    # Between-subject variability. Table 2 prints the NONMEM OMEGA variances:
    # sqrt(0.157) = 0.396 and sqrt(0.061) = 0.247 reproduce the abstract's
    # 40% and 25% IIV. The covariance was fixed at its base-model estimate
    # (Results 2.2; RSE 'NE' in Table 2). No IIV on ka.
    etalcl + etalvc ~ c(0.157, fixed(0.043), 0.061) # Table 2 omega CL/F = 0.157, Cov CL,V = 0.043 (fixed), omega V/F = 0.061

    # Residual error. Table 2 sigma = 0.118 is the NONMEM SIGMA variance of the
    # proportional error (same scale as the omega rows; its 13% RSE from 197
    # observations matches a variance, not an SD), so propSd = sqrt(0.118).
    propSd <- 0.343511; label("Proportional residual SD (fraction)") # Table 2 sigma = 0.118 (RSE 13%) -> sqrt(0.118)
  })

  model({
    # 1. Individual parameters (Results 2.2 final model).
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (AGE / 58)^cov_age_cl * (CRCL / 105)^cov_crcl_cl
    vc <- exp(lvc + etalvc)

    # 2. Micro-constant.
    kel <- cl / vc

    # 3. One-compartment model with first-order absorption; oral doses go
    #    into depot.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 4. Observation: total plasma levofloxacin.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
