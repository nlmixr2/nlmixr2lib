Jacobs_2026_metformin_horse <- function() {
  description <- paste(
    "Veterinary (Thoroughbred horse). Three-compartment population PK model for",
    "metformin in exercised Thoroughbred horses, fitted by nonlinear mixed-effects",
    "modelling in Phoenix to serum data from 12 horses given a single 5 mg/kg IV",
    "dose and a single 15 g oral dose (crushed tablets in water) in a randomized",
    "two-way crossover. Oral absorption is first order (Ka) with bioavailability",
    "Fbio; disposition is a central compartment (V) with plasma clearance (Cl) and",
    "two peripheral compartments (V2 via Cl2, V3 via Cl3). Every volume and",
    "clearance is reported per kilogram of body weight, so each scales linearly with",
    "WT (exponent 1). Exponential between-subject variability on all eight",
    "parameters (diagonal OMEGA) and a multiplicative (proportional) residual error.",
    "The paper used the model for Monte Carlo detection-time simulations against the",
    "HISA minimum reporting level of 0.5 ng/mL."
  )
  reference <- paste(
    "Jacobs ME, Blea J, Hardy M, McKemie DS, Traynham M, Knych HK. (2026).",
    "Metformin in the Horse: Pharmacokinetics and Detection Times Using Monte Carlo",
    "Simulations. Drug Testing and Analysis 18(1):139-148.",
    "doi:10.1002/dta.70000.",
    sep = " "
  )
  vignette <- "Jacobs_2026_metformin_horse"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "metformin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "metformin", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "metformin", units = "mg", specimen = "serum", verified = TRUE),
    peripheral2 = list(analyte = "metformin", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed adult-horse body weight. Jacobs 2026 Table 3 reports every volume (L/kg) and",
        "clearance (mL/min/kg) per kilogram, so WT enters as a linear multiplier (exponent 1) on",
        "vc, vp, vp2, cl, q and q2. This per-kilogram normalization is the base model, not an",
        "estimated covariate effect; the paper reports no covariate search. Ka (1/h) and Fbio are",
        "not weight-normalized. Study horses weighed 471-660 kg.",
        sep = " "
      ),
      source_name = "body weight (Jacobs 2026 Methods, Animals; per-kg units in Table 3)"
    )
  )

  population <- list(
    species = "horse (Thoroughbred)",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "2-7 years",
    weight_range = "471-660 kg",
    sex_female_pct = 41.7,
    disease_state = "healthy, university-owned, exercised Thoroughbred horses (5 mares, 7 geldings)",
    dose_range = paste(
      "Single 5 mg/kg IV dose (metformin powder suspended in 0.9% NaCl, filter sterilized, given via",
      "a jugular catheter) and single 15 g oral dose (22.7-31.8 mg/kg; crushed tablets suspended in",
      "water, by dosing syringe into the oral cavity; fasted 12 h before and 2 h after) in a",
      "balanced randomized two-way crossover; Phase II began once metformin was no longer detected.",
      sep = " "
    ),
    sampling = paste(
      "Serum at 0, 5, 10, 15, 30, 45 min and 1, 1.5, 2, 3, 4, 5, 6, 8, 12, 18, 24, 30, 36, 48, 72,",
      "96, 120, 144, 168 h, then every 24 h to day 14 and three times per week to day 28. LC-MS/MS,",
      "LOQ 0.25 ng/mL (serum). Urine was also collected but not modelled.",
      sep = " "
    ),
    regions = "United States (University of California, Davis)",
    notes = paste(
      "Phoenix NLME population model fitted to the serum data of both routes simultaneously; a",
      "three-compartment model with multiplicative residual error, parameterized in clearances, was",
      "selected by goodness-of-fit plots, AIC and parameter precision. Five horses showed mild,",
      "self-resolving abdominal discomfort about 4 h after the oral dose.",
      sep = " "
    )
  )

  ini({
    # Structural parameters -- Jacobs 2026 Table 3 ('Model typical values').
    # Volumes are reported in L/kg and clearances in mL/min/kg; the clearances
    # are converted to L/h/kg here (x 60 min/h / 1000 mL/L) and every volume and
    # clearance is multiplied by WT in model(). The derived K10 HL (0.393 h)
    # and Vdss (7.00 L/kg) in Table 3 confirm the units:
    # log(2) * 0.313 / (9.22 * 0.06) = 0.392 h; 0.313 + 5.11 + 1.57 = 6.99 L/kg.
    #
    # Naming map (Table 3 -> canonical): tvKa -> ka, tvV -> vc, tvV2 -> vp,
    # tvV3 -> vp2, tvCl -> cl, tvCl2 -> q (central <-> V2), tvCl3 -> q2
    # (central <-> V3), tvFbio -> fdepot. The Table 3 footnote calls V2 'the
    # peripheral compartment' and V3 'the deep peripheral compartment'; the
    # canonical names follow the Cl2/Cl3 pairing, not those labels.
    lka <- log(0.362); label("First-order oral absorption rate constant Ka (1/h)")                       # Table 3: tvKa = 0.362 1/h (CV 25.8%); Results text also 0.362
    lvc <- log(0.313); label("Weight-normalized central volume V (L/kg)")                                # Table 3: tvV = 0.313 L/kg (CV 5.99%)
    lvp <- log(5.11); label("Weight-normalized peripheral volume V2 (L/kg)")                             # Table 3: tvV2 = 5.11 L/kg (CV 17.2%)
    lvp2 <- log(1.57); label("Weight-normalized peripheral volume V3 (L/kg)")                            # Table 3: tvV3 = 1.57 L/kg (CV 11.6%)
    lcl <- log(9.22 * 60 / 1000); label("Weight-normalized plasma clearance Cl (L/h/kg)")                # Table 3: tvCl = 9.22 mL/min/kg (CV 5.11%) = 0.5532 L/h/kg
    lq <- log(0.537 * 60 / 1000); label("Weight-normalized distribution clearance to V2, Cl2 (L/h/kg)")  # Table 3: tvCl2 = 0.537 mL/min/kg (CV 8.24%) = 0.03222 L/h/kg
    lq2 <- log(3.16 * 60 / 1000); label("Weight-normalized distribution clearance to V3, Cl3 (L/h/kg)")  # Table 3: tvCl3 = 3.16 mL/min/kg (CV 7.52%) = 0.1896 L/h/kg
    lfdepot <- log(0.116); label("Oral bioavailability Fbio (fraction)")                                 # Table 3: tvFbio = 11.6% (CV 5.47%)

    # Between-subject variability -- Table 3, 'Random effects: between subject
    # variability' Estimate column. These are Phoenix OMEGA diagonal variances
    # of exponential random effects: the paired CV(%) column equals
    # 100 * sqrt(exp(omega^2) - 1) (e.g. 0.799 -> 110.6%, 0.249 -> 53.2%). The
    # printed variances are used as-is; see the vignette for the one row (V)
    # whose CV does not round-trip. No covariances are reported.
    etalka ~ 0.799    # Table 3 Ka BSV estimate 0.799 (CV 110.6%)
    etalvc ~ 0.013    # Table 3 V BSV estimate 0.013 (CV 11.1%)
    etalvp ~ 0.249    # Table 3 V2 BSV estimate 0.249 (CV 53.2%)
    etalvp2 ~ 0.088   # Table 3 V3 BSV estimate 0.088 (CV 30.3%)
    etalcl ~ 0.023    # Table 3 Cl BSV estimate 0.023 (CV 15.3%)
    etalq ~ 0.048     # Table 3 Cl2 BSV estimate 0.048 (CV 22.1%)
    etalq2 ~ 0.001    # Table 3 Cl3 BSV estimate 0.001 (CV 3.05%)
    etalfdepot ~ 0.023 # Table 3 Fbio BSV estimate 0.023 (CV 15.1%)

    # Residual error -- Table 3 derived row stdev0 = 0.410 ('the estimated
    # residual standard deviation for plasma data'); the Results select a
    # 'multiplicative error model', Phoenix C * (1 + eps), i.e. proportional.
    propSd <- 0.410; label("Proportional residual error (fraction)")                                     # Table 3: stdev0 = 0.410 (CV 3.37%)
  })

  model({
    # Individual parameters; volumes and clearances are per kilogram in Table 3
    # and scale linearly with WT.
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc) * WT
    vp <- exp(lvp + etalvp) * WT
    vp2 <- exp(lvp2 + etalvp2) * WT
    cl <- exp(lcl + etalcl) * WT
    q <- exp(lq + etalq) * WT
    q2 <- exp(lq2 + etalq2) * WT
    fdepot <- exp(lfdepot + etalfdepot)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # Oral doses enter `depot`; the IV dose is a bolus into `central`.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central -
      k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    f(depot) <- fdepot

    # Serum metformin: mg / L x 1000 = ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
