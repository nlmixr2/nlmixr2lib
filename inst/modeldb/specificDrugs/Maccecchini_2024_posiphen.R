Maccecchini_2024_posiphen <- function() {
  description <- "Two-compartment population PK model for oral posiphen (buntanetap) in healthy volunteers and patients with early Alzheimer's or Parkinson's disease: first-order absorption after a lag, Michaelis-Menten elimination, dose-dependent ka, Km and relative bioavailability, BMI on V1/F, and sex and fasting effects on absorption"
  reference <- "Maccecchini ML, Mould DR. Comparative Analysis of Posiphen Pharmacokinetics across Different Species-Similar Absorption and Metabolism in Mouse, Rat, Dog and Human. Biomolecules. 2024;14(5):582. doi:10.3390/biom14050582"
  vignette <- "Maccecchini_2024_posiphen"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    DOSE_POSIPHEN_MGKG = list(
      description = "Posiphen dose administered on the current dose record, normalised to body weight",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Per-dose-record covariate. Enters ka, Km and relative bioavailability as power functions normalised to 0.54 mg/kg. The reference value is not printed in the paper; it was back-solved from Figure 5c, which is exactly a power function of dose with the printed exponent (fitted 0.311 vs printed 0.312) and crosses F = 1 at 0.54 mg/kg at every one of its 15 digitised points (range 0.530-0.543).",
      source_name = "Dose / Dose Level (mg/kg)"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on V1/F normalised to 25.7 kg/m^2. The reference value is not printed; it was back-solved from Figure 5b, which is a power function of BMI with the printed exponent (fitted -1.5125 vs printed -1.51) and passes through V1 = 536 L at BMI 25.7 at every one of its 27 digitised points (range 25.64-25.77).",
      source_name = "Body Mass Index"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Multiplicative effects on ka (1.4) and Km (1.33) for females, per the Figure S1a rows 'Effect of Female Sex on Ka' and 'Effect of Female Sex on Km'.",
      source_name = "Sex"
    ),
    FED = list(
      description = "Prandial state at dosing, 1 = fed, 0 = fasted",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (fed)",
      notes = "The Figure S1a row 'FASTKA' = -0.675 is a fasting effect on ka; it enters as ka * (1 + FASTKA * (1 - FED)), so a fasted dose has 32.5% of the fed ka. Table S1 lists 'Fed State' among the covariates screened on ka.",
      source_name = "Fed State"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "posiphen", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "posiphen", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "posiphen", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 188L,
    n_studies = 3L,
    disease_state = "Healthy volunteers and patients with early Alzheimer's disease or early Parkinson's disease",
    dose_range = "Oral immediate-release capsules, approximately 0.04-2.4 mg/kg (single and multiple ascending doses)",
    notes = "Study 101 (single ascending dose, 72 healthy volunteers), Study 102 (multiple dose, 48 healthy volunteers) and a multiple-dose study in 68 patients with early Alzheimer's or Parkinson's disease (Maccecchini 2024 Section 2.8). Age, weight and sex distributions are not reported."
  )

  ini({
    lka <- log(7.36); label("Absorption rate constant at the reference dose, male, fed (1/h)") # Figure S1a 'KA (1/hr)' = 7.36 (SE 29.8%)
    ltlag <- log(0.486); label("Absorption lag time (h)") # Figure S1a 'ALAG1 (hr)' = 0.486 (SE 0.1%)
    lvmax <- log(11600); label("Maximum elimination rate (ug/h)") # Figure S1a 'VMAX (ng/hr)' = 11600 (SE 4.7%); printed unit ng/hr, see vignette for the ug/h reading
    lkm <- log(13.3); label("Michaelis constant at the reference dose, male (ng/mL)") # Figure S1a 'KM (ng/mL)' = 13.3 (SE 11.6%)
    lvc <- log(536); label("Apparent central volume V1/F at BMI 25.7 kg/m^2 (L)") # Figure S1a 'V1 (L)' = 536 (SE 9.8%)
    lq <- log(57.1); label("Apparent intercompartmental clearance Q/F (L/h)") # Figure S1a 'Q (L.hr)' = 57.1 (SE 6%)
    lvp <- log(401); label("Apparent peripheral volume V2/F (L)") # Figure S1a 'V2 (L)' = 401 (SE 5.7%)
    lfdepot <- fixed(log(1)); label("Relative bioavailability at the reference dose (fraction)") # relative F anchored at 1 at the reference dose (Figure 5c)

    cov_dose_ka <- 0.472; label("Power exponent of dose (mg/kg) on ka (unitless)") # Figure S1a 'Effect of Dose on Ka' = 0.472 (SE 29.7%)
    cov_dose_fdepot <- 0.312; label("Power exponent of dose (mg/kg) on relative bioavailability (unitless)") # Figure S1a 'Effect of Dose on Relative Bio' = 0.312 (SE 8.3%)
    cov_dose_km <- 0.0967; label("Power exponent of dose (mg/kg) on Km (unitless)") # Figure S1a 'Effect of Dose on Km' = 0.0967 (SE 55.5%)
    cov_sexf_ka <- 1.4; label("Multiplicative effect of female sex on ka (unitless)") # Figure S1a 'Effect of Female Sex on Ka' = 1.4 (SE 24%)
    cov_sexf_km <- 1.33; label("Multiplicative effect of female sex on Km (unitless)") # Figure S1a 'Effect of Female Sex on Km' = 1.33 (SE 7.4%)
    cov_bmi_vc <- -1.51; label("Power exponent of BMI on V1/F (unitless)") # Figure S1a 'Effect of BMI on V1' = -1.51 (SE 26.2%)
    cov_fasted_ka <- -0.675; label("Fractional change in ka for a fasted dose (unitless)") # Figure S1a 'FASTKA' = -0.675 (SE 12.8%)

    etalka ~ 1.340964 # Figure S1b 'BSVKA' ETASD 115.8% = sqrt(omega^2); omega^2 = 1.158^2
    etalkm ~ 0.066564 # Figure S1b 'BSVKM' ETASD 25.8%; omega^2 = 0.258^2
    etalvc ~ 0.3025 # Figure S1b 'BSVV1' ETASD 55%; omega^2 = 0.55^2
    etalvp ~ 0.0729 # Figure S1b 'BSVV2' ETASD 27%; omega^2 = 0.27^2

    expSd <- 0.438; label("Residual error on the log scale; SD (unitless)") # Figure S1a 'Residual Error' = 43.8% (SE 1%), log-transform-both-sides
  })

  model({
    dose_ref <- DOSE_POSIPHEN_MGKG / 0.54

    ka <- exp(lka + etalka) * dose_ref^cov_dose_ka * cov_sexf_ka^SEXF * (1 + cov_fasted_ka * (1 - FED))
    tlag <- exp(ltlag)
    vmax <- exp(lvmax)
    km <- exp(lkm + etalkm) * dose_ref^cov_dose_km * cov_sexf_km^SEXF
    vc <- exp(lvc + etalvc) * (BMI / 25.7)^cov_bmi_vc
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    fdepot <- exp(lfdepot) * dose_ref^cov_dose_fdepot

    k12 <- q / vc
    k21 <- q / vp

    # Concentration in ng/mL from an amount in mg and a volume in L
    Cc <- 1000 * central / vc

    d/dt(depot) <- -ka * depot
    # vmax is in ug/h; divide by 1000 for the mg amount scale of the states
    d/dt(central) <- ka * depot - (vmax / 1000) * Cc / (km + Cc) - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    alag(depot) <- tlag
    f(depot) <- fdepot

    Cc ~ lnorm(expSd)
  })
}
