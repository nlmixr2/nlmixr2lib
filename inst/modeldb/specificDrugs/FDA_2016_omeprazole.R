FDA_2016_omeprazole <- function() {
  description <- paste(
    "One-compartment population PK model for oral omeprazole at steady state",
    "(once-daily repeated dosing) in 64 children aged 0.5 months to 16 years,",
    "fitted in NONMEM by the sponsor (AstraZeneca) to pooled data from studies",
    "245, 250 and I-678 and reviewed by the FDA in the pediatric clinical",
    "pharmacology review of NDA 22056 Supplement 18 (Prilosec). Absorption is",
    "first order from a depot fed by a Savic transit chain (N = 6 transit",
    "compartments fixed, mean transit time MTT). CL/F and V/F are scaled",
    "allometrically to 70 kg (exponents fixed at 0.75 and 1), and CL/F",
    "carries an exponential maturation with age, CL factor = 1 - 0.683 *",
    "exp(-4.95 * AGE), both age parameters fixed from a separate fit to",
    "pediatric intravenous data. Log-normal IIV on CL/F, V/F and ka; combined",
    "proportional and additive residual error on log-transformed data."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER). NDA 22056 Supplement 018 (Prilosec, omeprazole magnesium",
    "delayed-release oral suspension; AstraZeneca), Pediatric Clinical",
    "Pharmacology Review (PREA; clinical pharmacology reviewer Dilara Jappar,",
    "pharmacometrics reviewer Justin Earp; team leaders Sue Chih Lee and Nitin",
    "Mehrotra; signed 2016-01-08), action date 2016-02-03. Part II",
    "Pharmacometrics Review, section 3.2 'Pediatric Omeprazole Population PK",
    "Model', Table 1 (p. 17) and Table 2 (p. 18). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/22056%20omeprazole%20clinpharm%20prea.pdf"
  )
  vignette <- "FDA_2016_omeprazole"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  dosing <- "transit1"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric power scaling centred on 70 kg: CL/F * (WT/70)^0.75 and",
        "V/F * (WT/70)^1, both exponents fixed (FDA review Table 2, p. 18,",
        "rows 'Weight CL/F (TV*(WT/70)^theta)' and 'Weight V/F').",
        "The simulation dataset of the review spans 3.0-99 kg (Table 3, p. 20)."
      ),
      source_name = "WT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Postnatal age in years. Drives the exponential maturation of CL/F,",
        "factor = 1 - CLAGE * exp(-KCLAGE * AGE) (FDA review Table 2 footnote",
        "b, p. 18), with CLAGE = 0.683 and KCLAGE = 4.95 1/year fixed. The",
        "factor is 0.317 at birth, about 0.55 at 1 month and 0.995 at 1 year.",
        "Fitted range: 0.5 months to 16 years (Table 1, p. 17)."
      ),
      source_name = "AGE"
    )
  )

  compartmentData <- list(
    transit1 = list(analyte = "omeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "omeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "omeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "omeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit5 = list(analyte = "omeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit6 = list(analyte = "omeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit7 = list(analyte = "omeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    depot = list(analyte = "omeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "omeprazole", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 64L,
    n_studies = 3L,
    n_observations = 387L,
    studies = paste(
      "Study 245: 36 healthy children aged 2-16 years, 10 mg (< 20 kg) or",
      "20 mg (> 20 kg) once daily, 225 concentrations. Study 250: 4 infants",
      "aged 0.5-4.2 months with repeated-dose data, 0.5-1.5 mg/kg (2.4-10.5",
      "mg), 23 concentrations. Study I-678: 24 children aged 1.6-12.8 years",
      "with reflux esophagitis, 0.7 mg/kg titrated in 0.7 mg/kg steps",
      "(7.5-80 mg), 139 concentrations. Sampling 0, 0.5, 1, 1.5, 2, 3, 4 and",
      "6 h after a repeated daily dose (FDA review Table 1, p. 17)."
    ),
    age_range = "0.5 months - 16 years",
    weight_range = "not reported for the estimation dataset",
    disease_state = paste(
      "Healthy children (study 245), children with reflux esophagitis",
      "(study I-678) and infants under treatment (study 250)."
    ),
    dose_range = "2.4-80 mg oral omeprazole once daily (steady state)",
    formulation = paste(
      "Capsule contents suspended in an aqueous 8.4% sodium bicarbonate",
      "solution (FDA review section 2.1.1)."
    ),
    regions = "Not stated (AstraZeneca in-house studies)",
    notes = paste(
      "Only repeated-dose data were used because of the time-dependent PK of",
      "omeprazole. One I-678 subject on phenobarbital was excluded. The age",
      "maturation parameters were estimated separately from intravenous data",
      "in 30 children aged 8 days to 27 months (21 from Ostra Hospital,",
      "Goteborg, and 9 from Faure 2001) and fixed in this model. Limit of",
      "quantitation 5 ng/mL (8.6 ng/mL in I-678). Eta shrinkage 6.09% (CL/F),",
      "6.45% (V/F) and 22.4% (ka)."
    )
  )

  ini({
    lka <- log(2.43); label("First-order absorption rate constant ka from depot to central (1/h)") # FDA review Table 2 (p. 18), 'Ka (h-1)' Model 3 = 2.43 (RSE 13.4%)
    lcl <- log(37.1); label("Apparent clearance CL/F for a 70 kg subject with mature clearance (L/h)") # FDA review Table 2 (p. 18), 'CL/F (L/hr)' Model 3 = 37.1 (RSE 11.2%)
    lvc <- log(64.4); label("Apparent volume of distribution V/F for a 70 kg subject (L)") # FDA review Table 2 (p. 18), 'V/F (L)' Model 3 = 64.4 (RSE 11.7%)
    lmtt <- log(0.782); label("Mean transit time of the absorption transit chain (h)") # FDA review Table 2 (p. 18), 'MTT (hr)' Model 3 = 0.782 (RSE 8.64%)
    lntr <- fixed(log(6)); label("Number of transit compartments in the absorption chain (unitless)") # FDA review Table 2 (p. 18), 'N' = 6 (fixed)
    lfdepot <- fixed(log(1)); label("Relative bioavailability Frel (unitless)") # FDA review Table 2 (p. 18), 'Frel' = 1 (fixed)

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)") # FDA review Table 2 (p. 18), 'Weight CL/F (TV*(WT/70)^theta)' = 0.75 (fixed)
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on V/F (unitless)") # FDA review Table 2 (p. 18), 'Weight V/F (TV*(WT/70)^theta)' = 1 (fixed)

    cov_age_cl <- fixed(0.683); label("Fractional reduction of CL/F at birth, CLAGE (unitless)") # FDA review Table 2 (p. 18), 'AGE CL/F' first value = 0.683 (fixed); footnote b 'CL = (1 - CLAGE x e^(-KCLAGE x AGE))'
    thalf_age_cl <- fixed(log(2) / 4.95); label("Half-life of CL/F maturation with age, log(2)/KCLAGE (year)") # FDA review Table 2 (p. 18), 'AGE CL/F' second value KCLAGE = 4.95 1/year (fixed); text p. 18 'KCLAGE at 4.95 year-1'; half-life = log(2)/4.95 = 0.140 year

    # IIV printed as %, 'estimated on a variance scale' (Table 2 footnote e);
    # read as 100 * sqrt(omega^2) (see vignette), so omega^2 = (CV/100)^2.
    etalcl ~ 0.9409 # FDA review Table 2 (p. 18), 'IIV (%) CL/F' = 97.0; omega^2 = 0.970^2
    etalvc ~ 0.600625 # FDA review Table 2 (p. 18), 'IIV (%) V/F' = 77.5; omega^2 = 0.775^2
    etalka ~ 3.7636 # FDA review Table 2 (p. 18), 'IIV (%) ka' = 194; omega^2 = 1.94^2

    propSd <- 0.716; label("Proportional residual error (fraction)") # FDA review Table 2 (p. 18), 'Residual error pro' = 0.716 (RSE 7.87%), footnote d 'Presented as parameter estimates'
    addSd <- 3.87; label("Additive residual error (ng/mL)") # FDA review Table 2 (p. 18), 'Residual error add' = 3.87 (RSE 26.5%); concentration unit not printed, read as ng/mL (see vignette)
  })
  model({
    # Individual parameters; allometric scaling to 70 kg and exponential age
    # maturation of CL/F (FDA review Table 2 and footnote b, p. 18).
    ka <- exp(lka + etalka)
    fage_cl <- 1 - cov_age_cl * exp(-log(2) / thalf_age_cl * AGE)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * fage_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    kel <- cl / vc

    # Savic transit chain: the dose enters transit1 and passes through the
    # ntr = 6 transit compartments transit2..transit7 into the absorption
    # depot, every transfer at ktr = (ntr + 1) / MTT, so MTT is the mean time
    # from dosing to arrival in depot. The chain below is written for ntr = 6.
    ntr <- exp(lntr)
    mtt <- exp(lmtt)
    ktr <- (ntr + 1) / mtt

    d/dt(transit1) <- -ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(transit4) <- ktr * transit3 - ktr * transit4
    d/dt(transit5) <- ktr * transit4 - ktr * transit5
    d/dt(transit6) <- ktr * transit5 - ktr * transit6
    d/dt(transit7) <- ktr * transit6 - ktr * transit7
    d/dt(depot) <- ktr * transit7 - ka * depot
    d/dt(central) <- ka * depot - kel * central

    f(transit1) <- exp(lfdepot)

    # mg / L -> ng/mL
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
