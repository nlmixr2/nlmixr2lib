Morales_2026_vonoprazan_horse <- function() {
  description <- paste(
    "Veterinary (Thoroughbred horse). Two-compartment population PK model with",
    "first-order oral absorption for the potassium-competitive acid blocker",
    "vonoprazan in healthy fed adult horses, fitted in Phoenix NLME 8.3 to plasma",
    "concentrations from six horses that each received a single oral dose of",
    "0.5 and 1 mg/kg (vonoprazan powder suspended in water, given by dosing",
    "syringe) in a four-way crossover. The model is parameterized in apparent",
    "clearances and volumes (CL/F, CL2/F, V/F, V2/F) reported per kilogram of",
    "body weight, so every volume and clearance scales linearly with WT",
    "(exponent 1) and doses are given in mg. Between-subject variability is",
    "exponential on all five structural parameters (diagonal only) and the",
    "residual error is multiplicative (proportional). No covariates were",
    "tested; the paper's pharmacodynamic endpoint (percentage of time",
    "intragastric pH > 4) was analysed statistically, not modelled."
  )
  reference <- paste(
    "Morales CJ, Sykes BW, McKemie DS, Kass PH, Knych HK. (2026).",
    "Vonoprazan pharmacokinetics and effects on gastric pH following",
    "administration to fed and fasted horses.",
    "Equine Veterinary Journal 58(5):1363-1371.",
    "doi:10.1111/evj.70128.",
    sep = " "
  )
  vignette <- "Morales_2026_vonoprazan_horse"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )
  dosing <- "depot"

  compartmentData <- list(
    depot = list(analyte = "vonoprazan", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "vonoprazan", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "vonoprazan", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed adult-horse body weight. Morales 2026 Table 3 reports every volume per kilogram",
        "(L/kg) and every clearance per kilogram (mL/min/kg), so WT enters as a linear multiplier",
        "(exponent 1) on cl, vc, q and vp. This per-kilogram normalization is the paper's base",
        "parameterization, not an estimated covariate effect: the Discussion states that the small",
        "sample size precluded any covariate assessment. ka (1/h) is not weight-normalized. Study",
        "horses weighed 449-660 kg (pilot plus principal study; Animals section).",
        sep = " "
      ),
      source_name = "body weight (per-kilogram normalization of Table 3 parameters)"
    )
  )

  population <- list(
    species = "horse (Thoroughbred)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "7-10 years (all ten horses of the pilot and principal studies)",
    weight_range = "449-660 kg (all ten horses of the pilot and principal studies)",
    sex_female_pct = 33.3,
    disease_state = "healthy university-owned Thoroughbred horses (normal complete blood count, biochemistry and physical examination); gastroscopy not performed",
    dose_range = paste(
      "Single oral 0.5 mg/kg and 1 mg/kg vonoprazan (powder suspended in 50-60 mL water, given",
      "into the oral cavity by dosing syringe) to fed horses, in a balanced randomized four-way",
      "crossover with oral omeprazole 4 mg/kg and a water placebo, washout at least 2 weeks.",
      sep = " "
    ),
    sampling = paste(
      "Plasma at 0, 5, 10, 15, 30, 45 min and 1, 2, 3, 4, 5, 6, 8, 12, 18, 24, 30, 36, 48 and",
      "72 h after each vonoprazan dose. LC-MS/MS assay with a limit of quantitation of",
      "0.1 ng/mL.",
      sep = " "
    ),
    regions = "United States (University of California, Davis)",
    notes = paste(
      "The population model was fitted to the principal study only: six horses (2 mares,",
      "4 geldings) each contributing a 0.5 and a 1 mg/kg profile, both doses modelled",
      "simultaneously. A separate pilot study (4 horses, 1 mg/kg fed vs fasted crossover) was",
      "analysed by NCA only and showed comparable exposure fed and fasted (Table 1). Age and",
      "weight ranges are reported only for all ten horses together. Horses were fed grass and",
      "alfalfa hay and a ration balancer; in the principal study they were not fasted.",
      sep = " "
    )
  )

  ini({
    # Structural parameters -- Morales 2026 Table 3 'Fitted model parameters'.
    # The 'CV (%)' column next to each typical value is its estimation
    # precision, not between-subject variability. Volumes are in L/kg and
    # carried as reported; clearances are reported in mL/min/kg and converted
    # here to L/h/kg (x 60 min/h / 1000 mL/L) so that every rate shares the
    # hour time unit of ka. All are apparent (divided by the unknown oral
    # bioavailability F). The converted values reproduce the derived half-lives
    # of Table 3: K10 HL 0.165 h, alpha HL 0.132 h, beta HL 8.86 h (printed
    # 8.84 h).
    lka <- log(0.335); label("First-order oral absorption rate constant (1/h)") # Table 3: tvKa = 0.335 1/h (CV 10.0%); the Discussion quotes 0.355, see vignette Errata
    lcl <- log(111.3 * 60 / 1000); label("Weight-normalized apparent clearance CL/F (L/h/kg)") # Table 3: tvCl/F = 111.3 mL/min/kg (CV 10.6%) = 6.678 L/h/kg
    lvc <- log(1.59); label("Weight-normalized apparent central volume V/F (L/kg)") # Table 3: tvV/F = 1.59 L/kg (CV 35.5%)
    lq <- log(27.8 * 60 / 1000); label("Weight-normalized apparent intercompartmental clearance CL2/F (L/h/kg)") # Table 3: tvCl2/F = 27.8 mL/min/kg (CV 20.2%) = 1.668 L/h/kg
    lvp <- log(17.0); label("Weight-normalized apparent peripheral volume V2/F (L/kg)") # Table 3: tvV2/F = 17.0 L/kg (CV 10.6%)

    # Between-subject variability -- Morales 2026 Table 3 'Between subject
    # variability (%CV)'. The 'Estimate' column is the exponential-model
    # variance omega^2 and the 'CV (%)' column the matching
    # 100 * sqrt(exp(omega^2) - 1): 0.019 -> 13.9%, 1.11 -> 142.6%,
    # 0.014 -> 11.9%, 0.063 -> 25.5%, all within the rounding of the printed
    # variances. The printed Cl2 pair disagrees: omega^2 = 0.00006 gives
    # 0.8%, while 2.36% corresponds to omega^2 = 0.00056. The printed
    # variance estimate is used; either value is negligible. Only the
    # diagonal is reported.
    etalka ~ 0.019 # Table 3 BSV Ka: estimate 0.019, CV 14.0%
    etalvc ~ 1.11 # Table 3 BSV V: estimate 1.11, CV 142.4%
    etalvp ~ 0.014 # Table 3 BSV V2: estimate 0.014, CV 11.7%
    etalcl ~ 0.063 # Table 3 BSV Cl: estimate 0.063, CV 25.5%
    etalq ~ 0.00006 # Table 3 BSV Cl2: estimate 0.00006, CV printed 2.36% (inconsistent; see vignette Errata)

    # Residual error -- Results: 'A multiplicative error model was used';
    # Phoenix NLME multiplicative form C_obs = C * (1 + eps), eps ~ N(0, stdev0^2).
    propSd <- 0.453; label("Proportional residual error (fraction)") # Table 3: stdev0 = 0.453 (CV 6.19%)
  })

  model({
    # Individual parameters: per-kilogram typical values scaled linearly by
    # body weight (exponent 1), exponential BSV.
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * WT
    vc <- exp(lvc + etalvc) * WT
    q <- exp(lq + etalq) * WT
    vp <- exp(lvp + etalvp) * WT

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L: central / vc is mg/L; x 1000 gives ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
