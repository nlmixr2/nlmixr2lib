Solms_2020_damoctocog_rurioctocog <- function() {
  description <- paste(
    "Integrated population PK model comparing two extended half-life",
    "PEGylated recombinant factor VIII products, damoctocog alfa pegol (Jivi,",
    "reference) and rurioctocog alfa pegol (Adynovi/Adynovate), in 18 adult",
    "male patients with severe hemophilia A from a randomized single-dose",
    "head-to-head crossover study (Solms 2020, NCT04015492). Both products",
    "share central volume (V1 = 39.4 dL) and baseline clearance",
    "(CL = 1.63 dL/h for damoctocog alfa pegol); rurioctocog alfa pegol has a",
    "1.21-fold higher clearance (with 11.5% CV interindividual variability on",
    "the relative CL ratio) and a second peripheral compartment (Q = 3.00 dL/h,",
    "V2 = 5.32 dL), whereas damoctocog alfa pegol reduces to a one-compartment",
    "model via Q fixed to 0.001 dL/h. FVIII activity was measured by one-stage",
    "clotting assay with combined additive plus proportional residual error",
    "and NONMEM M3 handling of BLQ samples (< 1.00 IU/dL).",
    sep = " "
  )
  reference <- paste(
    "Solms A, Shah A, Berntorp E, Tiede A, Iorio A, Linardi C, Ahsman M,",
    "Mancuso ME, Zhivkov T, Lissitchkov T. Direct comparison of two extended",
    "half-life PEGylated recombinant FVIII products: a randomized, crossover",
    "pharmacokinetic study in patients with severe hemophilia A.",
    "Ann Hematol. 2020;99(11):2689-2698. doi:10.1007/s00277-020-04280-3.",
    "PMID:32974838. PMCID:PMC7536163.",
    sep = " "
  )
  vignette <- "Solms_2020_damoctocog_rurioctocog"
  units <- list(time = "h", dosing = "IU", concentration = "IU/dL")

  compartmentData <- list(
    central = list(
      analyte = "damoctocog alfa pegol / rurioctocog alfa pegol (FVIII activity)",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "damoctocog alfa pegol / rurioctocog alfa pegol (FVIII activity)",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    FORM_FVIII_RURIOCTOCOG = list(
      description = "Extended half-life PEGylated FVIII product indicator: 1 = rurioctocog alfa pegol (Adynovi/Adynovate), 0 = damoctocog alfa pegol (Jivi, reference)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (damoctocog alfa pegol)",
      notes = paste(
        "Selects both the 1.21-fold relative increase in CL (with 11.5% CV IIV)",
        "and the active peripheral distribution compartment (Q = 3.00 dL/h,",
        "V2 = 5.32 dL) for rurioctocog alfa pegol. When 0 (damoctocog alfa",
        "pegol), Q is set to 0.001 dL/h as in the authors' NONMEM",
        "implementation, reducing disposition to an effective one-compartment",
        "model. Hold constant across all records of a dosing period",
        "(covsInterpolation = 'locf'). No demographic covariate search was",
        "performed in Solms 2020 because of the small study size (N = 18).",
        sep = " "
      ),
      source_name = "rurioctocog alfa pegol"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 18L,
    n_studies = 1L,
    age_range = "23-56 years (eligibility 18-65 years; Table 1)",
    age_median = "33.3 years (Table 1; mean 34.2, SD 9.5; prose states 33.5 years)",
    bmi_range = "18.1-29.8 kg/m^2 (eligibility 18-29.9 kg/m^2; Table 1)",
    bmi_median = "24.45 kg/m^2 (mean 23.76, SD 4.25; Table 1)",
    sex_female_pct = 0,
    race_ethnicity = c(White = 100),
    disease_state = paste(
      "Severe hemophilia A (FVIII activity < 1 IU/dL) in previously treated",
      "male adults (>= 150 FVIII exposure days) without FVIII inhibitors;",
      "10/18 (55.6%) hemophilic arthropathy, 13/18 (72.2%) chronic hepatitis C,",
      "16/18 (88.9%) prior FVIII replacement therapy (8 on demand, 8 prophylaxis).",
      sep = " "
    ),
    dose_range = paste(
      "Nominal 50 IU/kg single IV infusion (<= 10 min) of each product in a",
      "1:1 randomized 2-period crossover with 7-28 day washout. Actual",
      "potency-adjusted median (range) doses were 54.3 (51.5-56.5) IU/kg for",
      "damoctocog alfa pegol (vial potency 1030 IU vs 1000 IU label) and",
      "61.4 (57.1-65.3) IU/kg for rurioctocog alfa pegol (1141 IU vs 1000 IU).",
      sep = " "
    ),
    regions = "Bulgaria (single center: National Specialised Hospital for Active Treatment of Haematologic Diseases, Sofia)",
    notes = paste(
      "Baseline demographics from Solms 2020 Table 1 (NCT04015492, EudraCT",
      "2018-000507-16; Aug 2019 - Jan 2020). All 18 randomized male patients",
      "completed both crossover periods. Body weight is not tabulated in Table 1;",
      "Table 2 CL x AUCnorm implies a cohort geometric mean body weight of",
      "~72.3 kg. Plasma samples were collected pre-dose and at 0.25, 0.5, 1, 3,",
      "6, 8, 24, 48, 72, 96, and 120 h post-infusion and assayed by one-stage",
      "clotting assay (SynthASil reagent, ACL Advance System; LLOQ 1.00 IU/dL,",
      "ULOQ 80.0 IU/dL; Online resource 2). BLQ samples were handled via the",
      "NONMEM M3 method. No additional covariate search was conducted due to",
      "the small sample size (N = 18).",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters (Solms 2020 Table 3).
    # CL and V1 are shared across the crossover; CL is the damoctocog alfa pegol
    # reference value, and Q and V2 apply to rurioctocog alfa pegol.
    lcl <- log(1.63); label("Clearance CL for damoctocog alfa pegol (dL/h)") # Solms 2020 Table 3: CL = 1.63 dL/h (SE 0.159, CV/RSE 9.75%, 95% CI 1.32-1.95)
    lvc <- log(39.4); label("Central volume of distribution V1 (dL)") # Solms 2020 Table 3: V1 = 39.4 dL (SE 1.26, CV/RSE 3.20%, 95% CI 36.9-41.9)
    lq  <- log(3.00); label("Intercompartmental clearance Q for rurioctocog alfa pegol (dL/h)") # Solms 2020 Table 3: Q rurioctocog alfa pegol = 3.00 dL/h (SE 0.726, CV/RSE 24.2%, 95% CI 1.58-4.43)
    lvp <- log(5.32); label("Peripheral volume of distribution V2 for rurioctocog alfa pegol (dL)") # Solms 2020 Table 3: V2 rurioctocog alfa pegol = 5.32 dL (SE 0.817, CV/RSE 15.4%, 95% CI 3.72-6.92)

    # Product effect on CL for rurioctocog alfa pegol vs damoctocog alfa pegol
    # (Solms 2020 Table 3).
    cov_form_fviii_rurioctocog_cl <- 1.21; label("Multiplicative factor on CL for rurioctocog alfa pegol vs damoctocog alfa pegol (unitless)") # Solms 2020 Table 3: Relative increase in CL for rurioctocog alfa pegol = 1.21 (SE 0.0396, CV/RSE 3.27%, 95% CI 1.13-1.29)

    # Interindividual variability (Solms 2020 Table 3, diagonal OMEGA).
    # Table 3 reports %CV alongside the NONMEM variance-scale SE, %RSE, and
    # 95% CI; the variance-scale CI midpoints (0.16955, 0.01684, 0.01327) and
    # SE/RSE ratios (0.16942, 0.01683, 0.01324) satisfy %CV = 100 * sqrt(omega^2)
    # exactly (sqrt(0.16955) = 41.2%, sqrt(0.01684) = 13.0%, sqrt(0.01327) = 11.5%),
    # so omega^2 = (CV%/100)^2 reproduces the exact NONMEM OMEGA variances.
    etalcl ~ 0.412^2                         # Solms 2020 Table 3: 'Interindividual variability in CL, %CV' = 41.2 (variance SE 0.0615, RSE 36.3%, 95% CI 0.0491-0.290; omega^2 = 0.412^2 = 0.1697)
    etalvc ~ 0.130^2                         # Solms 2020 Table 3: 'Interindividual variability in V1, %CV' = 13.0 (variance SE 0.00574, RSE 34.1%, 95% CI 0.00558-0.0281; omega^2 = 0.130^2 = 0.0169)
    etacov_form_fviii_rurioctocog_cl ~ 0.115^2 # Solms 2020 Table 3: 'Interindividual variability in relative increase in CL for rurioctocog alfa pegol versus damoctocog alfa pegol, %CV' = 11.5 (variance SE 0.00429, RSE 32.4%, 95% CI 0.00484-0.0217; omega^2 = 0.115^2 = 0.0132)
    etalq  ~ fixed(0.150^2)                  # Solms 2020 Table 3: 'Interindividual variability for Q rurioctocog alfa pegol, %CV' = 15.0 (fix); omega^2 = 0.150^2 = 0.0225
    etalvp ~ fixed(0.150^2)                  # Solms 2020 Table 3: 'Interindividual variability for V2 rurioctocog alfa pegol, %CV' = 15.0 (fix); omega^2 = 0.150^2 = 0.0225

    # Combined additive + proportional residual error on the SD scale (Solms
    # 2020 Methods and Table 3; NONMEM M3 parameterization with SD-scale
    # THETAs). Proportional SD = 0.117 (11.7%, RSE 4.26%, 95% CI 0.107-0.127),
    # consistent with one-stage assay QC precision (5-10%, Online resource 2);
    # additive SD fixed to 0.25 IU/dL (one-quarter of the 1.00 IU/dL LLOQ).
    addSd  <- fixed(0.25); label("Additive residual error SD (IU/dL)")         # Solms 2020 Table 3: 'Residual error (additive)' = 0.25 (fix)
    propSd <- 0.117;       label("Proportional residual error SD (fraction)")  # Solms 2020 Table 3: 'Residual error (proportional)' = 0.117 (SE 0.00499, CV/RSE 4.26%, 95% CI 0.107-0.127)
  })

  model({
    # Individual PK parameters (Solms 2020 Results and Table 3).
    # For damoctocog alfa pegol (FORM_FVIII_RURIOCTOCOG = 0), Q is fixed to
    # 0.001 dL/h (Results: 'technically, the PK of damoctocog alfa pegol was
    # described by a two-compartment model fixing Q to a very small value
    # [0.001]'), reducing disposition to an effective one-compartment model.
    # For rurioctocog alfa pegol (FORM_FVIII_RURIOCTOCOG = 1), CL is multiplied
    # by 1.21 * exp(etacov_form_fviii_rurioctocog_cl) and peripheral exchange
    # uses Q = exp(lq + etalq) and V2 = exp(lvp + etalvp).
    rel_cl_ruri <- cov_form_fviii_rurioctocog_cl * exp(etacov_form_fviii_rurioctocog_cl)
    cl <- exp(lcl + etalcl) * rel_cl_ruri^FORM_FVIII_RURIOCTOCOG
    vc <- exp(lvc + etalvc)
    q  <- exp(lq + etalq) * FORM_FVIII_RURIOCTOCOG + 0.001 * (1 - FORM_FVIII_RURIOCTOCOG)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Intravenous infusion doses enter central directly; infusion duration
    # (up to 10 min in Solms 2020) is supplied through the event table.
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # Plasma FVIII activity (IU/dL = IU / dL).
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
