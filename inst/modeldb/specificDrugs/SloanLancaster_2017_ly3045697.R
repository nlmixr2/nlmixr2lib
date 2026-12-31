SloanLancaster_2017_ly3045697 <- function() {
  description <- paste0(
    "Two-compartment population PK model with first-order absorption for oral ",
    "LY3045697 (a selective aldosterone synthase / CYP11B2 inhibitor), fitted ",
    "to the ASEB multiple-ascending-dose study in healthy volunteers and ",
    "parameterised on the macro (bi-exponential) scale: absorption rate Ka, the ",
    "distribution- and terminal-phase hybrid rate constants alpha and beta, the ",
    "peripheral-to-central rate constant K21, and the apparent central volume ",
    "V/F. The micro-constants are derived inside model() from the canonical ",
    "two-compartment identities (kel = alpha*beta/k21, k12 = alpha+beta-k21-kel). ",
    "Between-subject variability is on Ka, alpha and V/F (none on beta or K21, ",
    "to avoid over-parameterisation). The residual error is a power model, ",
    "SD = Cpred^delta * sigma with delta = 0.82 and sigma = 0.28 on the ng/mL ",
    "scale. The model was used mainly to impute LY3045697 concentrations at ",
    "pharmacodynamic sampling times for the companion concentration-response ",
    "models (SloanLancaster_2017_ly3045697_basal_single, _basal_multiple and ",
    "_stimulated)."
  )
  reference <- paste(
    "Sloan-Lancaster J, Raddad E, Deeg MA, Eli C, Flynt A, Tang WHW, Lan K,",
    "Wiese H, Miller JW, Mather O, Ruotolo G, Mitchell M, Rehmel J, Krishnan V,",
    "Rodriguez A, Konrad RJ.",
    "LY3045697: Results from two randomized clinical trials of a novel inhibitor",
    "of aldosterone synthase.",
    "J Renin Angiotensin Aldosterone Syst. 2017;18(3):1470320317717883.",
    "doi:10.1177/1470320317717883. PMCID: PMC5843917.",
    "Model equations and estimates: Supplementary Material, 'Population PK",
    "Modeling Results' and Table S3.",
    sep = " "
  )
  vignette <- "SloanLancaster_2017_ly3045697"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "LY3045697", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "LY3045697", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "LY3045697", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = "18-65 years (pooled across both studies)",
    sex_female_pct = 25,
    disease_state = "healthy volunteers",
    dose_range = "0.1-100 mg once daily for 8 days (fed state), study ASEB",
    regions = "conducted by PRA Health Sciences",
    notes = paste(
      "The two-compartment population PK model (Supplementary Material, Table S3)",
      "was fitted to study ASEB (multiple ascending dose, once daily x 8 days)",
      "using 528 observations from 24 subjects (18 men, 6 women of non-child-",
      "bearing potential) by maximum-likelihood nonlinear mixed-effects",
      "regression in S-PLUS 6.2 (nlme). LY3045697 showed linear, dose-",
      "proportional pharmacokinetics with a terminal half-life of about 10 h and",
      "minimal accumulation. Dosing was in the fed state after a standardised",
      "breakfast. Model log-likelihood -508.43."
    )
  )

  ini({
    # =================================================================
    # Sloan-Lancaster 2017 Supplementary Material, Table S3 (two-
    # compartment population PK model, macro-constant parameterisation).
    # The disposition is written with alpha, beta and k21; the micro-
    # constants kel and k12 are derived inside model() via
    #   alpha * beta = kel * k21,  alpha + beta = kel + k12 + k21.
    # With the Table S3 values this gives kel = 0.3133/h, k12 = 0.1267/h,
    # and the clinical equivalents cl = kel*vc = 56.7 L/h,
    # q = k12*vc = 22.9 L/h, vp = q/k21 = 254.8 L.
    # =================================================================
    lka <- log(1.82)
    label("First-order absorption rate constant Ka (1/h)") # Table S3 Ka = 1.82 1/h (%CV 14.1)

    lalpha <- log(0.47)
    label("Distribution-phase hybrid disposition rate constant alpha (1/h)") # Table S3 Alpha = 0.47 1/h (%CV 5.9)

    lbeta <- log(0.06)
    label("Terminal-phase hybrid disposition rate constant beta (1/h)") # Table S3 Beta = 0.06 1/h (%CV 3.1)

    lk21 <- log(0.09)
    label("Peripheral-to-central rate constant K21 (1/h)") # Table S3 K21 = 0.09 1/h (%CV 4.9)

    lvc <- log(181)
    label("Apparent central volume of distribution V/F (L)") # Table S3 V/F = 181 L (%CV 5.5)

    # -----------------------------------------------------------------
    # Between-subject variability. Table S3 reports the random-effect
    # standard deviations (SD eta), which the paper states are
    # approximately equal to the CV; the internal variance is the
    # square of each SD. IIV is on Ka, alpha and V/F only (none on beta
    # or K21, to avoid over-parameterisation).
    # -----------------------------------------------------------------
    etalka ~ 0.3364 # Table S3 'IIV Ka' = 0.58 (SD eta); variance = 0.58^2
    etalalpha ~ 0.0289 # Table S3 'IIV alpha' = 0.17 (SD eta); variance = 0.17^2
    etalvc ~ 0.04 # Table S3 'IIV V/F' = 0.2 (SD eta); variance = 0.2^2

    # -----------------------------------------------------------------
    # Power (heteroscedastic) residual error: SD = Cpred^delta * sigma,
    # encoded as Cc ~ pow(propSd, powExp) where SD = propSd * Cpred^powExp.
    # -----------------------------------------------------------------
    propSd <- 0.28
    label("Residual error magnitude sigma in SD = Cpred^delta * sigma (ng/mL)") # Table S3 Error = 0.28 (worked example in Supplement uses sigma = 0.285)

    powExp <- 0.82
    label("Residual error power exponent delta on predicted concentration (unitless)") # Table S3 Delta = 0.82 (worked example in Supplement uses delta = 0.824)
  })

  model({
    # Individual parameters
    ka <- exp(lka + etalka)
    alpha <- exp(lalpha + etalalpha)
    beta <- exp(lbeta)
    k21 <- exp(lk21)
    vc <- exp(lvc + etalvc)

    # Micro-constants from the two-compartment hybrid identities
    kel <- alpha * beta / k21
    k12 <- alpha + beta - k21 - kel

    # Clearance-parameterisation equivalents (derived outputs)
    cl <- kel * vc
    q <- k12 * vc
    vp <- q / k21

    # Oral dose into depot; first-order absorption to central
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # central in mg, vc in L -> mg/L; x 1000 -> ng/mL (the scale the
    # power residual-error model was fitted on)
    Cc <- 1000 * central / vc
    Cc ~ pow(propSd, powExp)
  })
}
