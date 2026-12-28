Kim_2014_fimasartan <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption for a",
    "single oral 120 mg dose of fimasartan (an angiotensin II receptor",
    "blocker) in Korean adults with severe renal impairment not yet on",
    "dialysis and matched healthy volunteers (Kim 2014). Renal function",
    "enters only through relative bioavailability: with F fixed to 1 in",
    "severe renal impairment, F in healthy volunteers is 0.566, so exposure",
    "is 77% higher in severe renal impairment at the same CL/F, Vc, Vp, Q",
    "and Ka."
  )
  reference <- paste(
    "Kim S, Lee J, Shin D, Lim KS, Kim YS, Jang IJ, Yu KS.",
    "Effect of renal function on the pharmacokinetics of fimasartan: a",
    "single-dose, open-label, Phase I study.",
    "Drug Des Devel Ther. 2014;8:1723-1731.",
    "doi:10.2147/DDDT.S68784.",
    sep = " "
  )
  vignette <- "Kim_2014_fimasartan"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    RENALIMP_SEV = list(
      description = "Severe renal impairment indicator (1 = eGFR < 30 mL/min/1.73 m^2, not yet on dialysis)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (healthy volunteer, eGFR > 90 mL/min/1.73 m^2)",
      notes = paste(
        "Kim 2014 study group GRP, coded 1 for healthy volunteers and 0 for",
        "renal-impairment patients (Methods 'Modelling and simulation',",
        "Eq. 2; Table 5 footnote), so RENALIMP_SEV = 1 - GRP. eGFR by the",
        "MDRD equation; severe renal impairment = eGFR < 30 and healthy =",
        "eGFR > 90 mL/min/1.73 m^2 (Methods 'Study design'). The study used",
        "the FDA reduced design, so no mild or moderate renal impairment was",
        "enrolled and the model does not describe intermediate renal",
        "function. The paper's reference group for F is the",
        "renal-impairment group (F fixed to 1); the healthy-volunteer",
        "multiplier 0.566 is kept as published and applied as",
        "cov_healthy_fdepot^(1 - RENALIMP_SEV)."
      ),
      source_name = "GRP"
    )
  )

  covariatesDataExcluded <- list(
    CRCL = list(
      description = "Estimated glomerular filtration rate by the MDRD equation (canonical CRCL, BSA-normalised)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = paste(
        "Tested as a continuous covariate on F1 (OFV drop 10.3 vs 11.1 for",
        "GRP) but not retained: the reduced design had no mild or moderate",
        "renal impairment and there was no eGFR-F1 relationship within",
        "either group (Kim 2014 Discussion). Age, height, weight, sex and",
        "laboratory values were also screened and not retained."
      )
    )
  )

  compartmentData <- list(
    depot = list(analyte = "fimasartan", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "fimasartan", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "fimasartan", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 16L,
    n_studies = 1L,
    age_range = "mean 42.8 (SD 8.2) years healthy; 46.5 (SD 9.4) years renal impairment",
    weight_range = "mean 58.6 (SD 3.1) kg healthy; 58.4 (SD 2.3) kg renal impairment",
    sex_female_pct = 75,
    race_ethnicity = c(Korean = 100),
    disease_state = paste(
      "8 patients with severe renal impairment (eGFR < 30 mL/min/1.73 m^2,",
      "not on dialysis; all hypertensive, 5 with IgA nephropathy) and 8",
      "age-, weight- and sex-matched healthy volunteers (eGFR > 90)."
    ),
    dose_range = "Single oral dose of fimasartan 120 mg (tablet).",
    regions = "South Korea (Seoul National University Hospital)",
    renal_function = "Mean eGFR (MDRD) 107.4 (SD 13.3) healthy; 22.8 (SD 8.7) mL/min/1.73 m^2 renal impairment",
    notes = paste(
      "Kim 2014 Tables 1-2. 2 men and 6 women per group; height 163.4 and",
      "160.5 cm, BMI 22.0 and 22.8 kg/m^2. Sampling predose to 48 h;",
      "LLOQ 0.5 ng/mL. NCT01148368."
    )
  )

  ini({
    lka <- log(3.8); label("Absorption rate constant (1/h)") # Table 5 Ka 3.8 h-1 (RSE 36.3%)
    lcl <- log(77); label("Apparent clearance CL/F in severe renal impairment, F = 1 (L/h)") # Table 5 CL 77 L/h (RSE 9.39%)
    lvc <- log(286); label("Apparent central volume Vc/F, F = 1 (L)") # Table 5 Vc 286 L (RSE 12.3%)
    lvp <- log(203); label("Apparent peripheral volume Vp/F, F = 1 (L)") # Table 5 Vp 203 L (RSE 13.8%)
    lq <- log(19.4); label("Apparent intercompartmental clearance Q/F, F = 1 (L/h)") # Table 5 Q 19.4 L/h (RSE 30.5%)
    lfdepot <- fixed(log(1)); label("Relative bioavailability in severe renal impairment, the reference group (fraction)") # Methods Eq. 2 and Table 5 footnote: F1 fixed to 1 for RI patients

    cov_healthy_fdepot <- 0.566; label("Relative bioavailability of healthy volunteers versus severe renal impairment, applied as cov_healthy_fdepot^(1 - RENALIMP_SEV) (fraction)") # Table 5 theta6 0.566 (RSE 15.3%); F1 = theta6^GRP

    etalcl ~ 0.022201 # Table 5 omega CL 14.9% (RSE 44.4%); omega read as SD, 0.149^2
    etalvc ~ 0.018496 # Table 5 omega Vc 13.6% (RSE 135.6%); omega read as SD, 0.136^2
    etalka ~ 2.4649 # Table 5 omega Ka 157% (RSE 21.8%); omega read as SD, 1.57^2
    etalfdepot ~ 0.058081 # Table 5 omega F1 24.1% (RSE 27.7%); omega read as SD, 0.241^2

    propSd <- 0.347; label("Proportional residual error (fraction)") # Table 5 sigma prop 34.7% (RSE 8.13%)
  })
  model({
    # Eq. 2: F1 = theta6^GRP, GRP = 1 healthy and 0 renal impairment
    fdepot <- exp(lfdepot + etalfdepot) * cov_healthy_fdepot^(1 - RENALIMP_SEV)

    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- fdepot

    # mg / L x 1000 = ug/L = ng/mL (the paper reports ug/L)
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
