Romanski_2024_ritlecitinib <- function() {
  description <- "Two-compartment population PK model for oral ritlecitinib with first-order absorption, a lag time, and formulation-specific absorption parameters for an immediate-release tablet and capsule in healthy adult volunteers (Romanski 2024)"
  reference <- "Romanski M, Staniszewska M, Dobosz J, Myslitska D, Paszkowska J, Kolodziej B, Romanova S, Banach G, Garbacz G, Sarcevica I, Huh Y, Purohit V, McAllister M, Wong SM, Danielak D. More Than a Gut Feeling-A Combination of Physiologically Driven Dissolution and Pharmacokinetic Modeling as a Tool for Understanding Human Gastric Motility. Mol Pharm. 2024;21(8):3824-3837. doi:10.1021/acs.molpharmaceut.4c00117"
  vignette <- "Romanski_2024_ritlecitinib"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  compartmentData <- list(
    depot = list(analyte = "ritlecitinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ritlecitinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ritlecitinib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power model centred at 70 kg on CL/F and V1/F only (Romanski 2024 Methods 'Population Pharmacokinetic Modeling' and Equation 1). Q/F and V2/F carry no weight effect; their '/70 kg' unit labels in Table 1 only state the reference weight of the typical values.",
      source_name = "body weight"
    ),
    FORM_CAPSULE = list(
      description = "Capsule formulation indicator (vs immediate-release tablet)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (immediate-release tablet, 2 x 50 mg)",
      notes = "Selects the formulation-specific absorption lag time and absorption rate constant and their IIV block. 1 = one 100 mg hydroxypropyl methylcellulose capsule; 0 = two 50 mg immediate-release tablets. The disposition parameters and their weight effects are shared by both formulations; the capsule absorption parameters were estimated with the tablet disposition model held fixed (Romanski 2024 Methods). All parameters are apparent (/F), so no relative bioavailability is estimated.",
      source_name = "formulation"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 123,
    n_studies = 1,
    age_mean_sd = "33.1 +/- 9.5 years",
    height_mean_sd = "173.7 +/- 9.2 cm",
    weight_mean_sd = "76.1 +/- 12.3 kg",
    disease_state = "healthy volunteers",
    dose_range = "single oral dose of 100 mg ritlecitinib (as tosylate) under fasted conditions, as 2 x 50 mg immediate-release tablets or 1 x 100 mg capsule (crossover)",
    regions = "United States (Advarra IEC approval)",
    notes = "Crossover study in 123 healthy volunteers (Romanski 2024 Table S1). PK profiles were available for 122 subjects after the tablet and 120 after the capsule; 118 had complete profiles for both. Sampling at 0.5, 1, 1.5, 2, 3, 4, 6, 12, 16 and 24 h post-dose. Sex and race distributions are not reported. Model fitted in nlmixr 2.0.6 (R)."
  )

  ini({
    # Formulation-specific absorption (Romanski 2024 Table 1). The tablet
    # values were estimated with the disposition model; the capsule values were
    # estimated afterwards with the disposition parameters held at the tablet
    # estimates.
    ltlag_tablet <- log(0.157); label("Absorption lag time, tablet (h)") # Table 1 'tablet tlag [h]' = 0.157 (RSE 6.00%)
    lka_tablet <- log(5.08); label("First-order absorption rate constant, tablet (1/h)") # Table 1 'tablet ka [1/h]' = 5.08 (RSE 6.96%)
    ltlag_capsule <- log(0.36); label("Absorption lag time, capsule (h)") # Table 1 'capsule tlag [h]' = 0.36 (RSE 3.60%)
    lka_capsule <- log(4.88); label("First-order absorption rate constant, capsule (1/h)") # Table 1 'capsule ka [1/h]' = 4.88 (RSE 6.58%)

    # Disposition, typical values for a 70 kg subject (Romanski 2024 Table 1)
    lcl <- log(75.23); label("Apparent clearance CL/F (L/h)") # Table 1 'CL/F [L/h/70 kg]' = 75.23 (RSE 0.85%)
    lvc <- log(86.69); label("Apparent central volume V1/F (L)") # Table 1 'V1/F [L/70 kg]' = 86.69 (RSE 1.13%)
    lq <- log(41.43); label("Apparent intercompartmental clearance Q/F (L/h)") # Table 1 'Q/F [L/h/70 kg]' = 41.43 (RSE 2.61%)
    lvp <- log(31.38); label("Apparent peripheral volume V2/F (L)") # Table 1 'V2/F [L/70 kg]' = 31.38 (RSE 1.91%)

    # Body-weight power exponents, (WT/70)^beta (Romanski 2024 Equation 1)
    cov_wt_cl <- 1.21; label("Body-weight power exponent on CL/F (unitless)") # Table 1 'beta CL/F, weight' = 1.21 (RSE 18.8%)
    cov_wt_vc <- 0.73; label("Body-weight power exponent on V1/F (unitless)") # Table 1 'beta V1/F, weight' = 0.73 (RSE 28.2%)

    # IIV: log-normal; Table S3 prints the eta SDs on its diagonal and the
    # correlations off the diagonal. Variances = SD^2, covariances =
    # r * SD_i * SD_j. Table 1 BSV% = 100 * sqrt(exp(SD^2) - 1) reproduces
    # every diagonal except tablet ka (see the next comment).
    #
    # Tablet absorption block. Table S3 prints 0.688 for the tablet ka SD, the
    # same number as the adjacent tablet tlag SD, and 0.688 would give a BSV of
    # 77.9% rather than the 107.0% printed in Table 1. The ka SD is therefore
    # taken from Table 1: sqrt(log(1 + 1.070^2)) = 0.87355, variance 0.76309.
    # Covariance = -0.589 * 0.688 * 0.87355 = -0.35399.
    etaltlag_tablet + etalka_tablet ~ c(0.473344, -0.35399, 0.76309) # Table S3 SD 0.688 (Table 1 BSV 77.86%), r -0.589; ka from Table 1 BSV 107.0%

    # Capsule absorption block: SDs 0.283 (BSV 28.88%) and 0.931 (BSV 117.34%),
    # r = -0.289; covariance = -0.289 * 0.283 * 0.931 = -0.076145.
    etaltlag_capsule + etalka_capsule ~ c(0.080089, -0.076145, 0.866761) # Table S3 capsule SDs 0.283 and 0.931, r -0.289

    # Disposition block, shared by both formulations: SDs 0.364 (CL/F, BSV
    # 37.61%), 0.391 (V1/F, BSV 40.69%) and 0.253 (V2/F, BSV 25.75%);
    # r(CL,V1) = 0.797, r(CL,V2) = 0.021, r(V1,V2) = -0.348 (row V1/F; the
    # transposed cell prints -0.347). Covariances: 0.797*0.364*0.391 = 0.113434,
    # 0.021*0.364*0.253 = 0.001934, -0.348*0.391*0.253 = -0.034425.
    etalcl + etalvc + etalvp ~ c(
      0.132496,
      0.113434, 0.152881,
      0.001934, -0.034425, 0.064009
    ) # Table S3 SDs 0.364, 0.391, 0.253 and correlations 0.797, 0.021, -0.348

    # Residual error: combined additive + proportional (Romanski 2024 Table 1).
    # The additive SD is in ug/L, the unit of the clinical concentrations
    # (Table S2); 0.70 mg/L would exceed the mean Cmax of about 0.66 mg/L.
    addSd <- 0.70; label("Additive residual error SD (ug/L)") # Table 1 'additive error' = 0.70
    propSd <- 0.12; label("Proportional residual error SD (fraction)") # Table 1 'proportional error' = 0.12
  })
  model({
    # Formulation-specific absorption: FORM_CAPSULE = 1 capsule, 0 tablet
    tlag_tablet <- exp(ltlag_tablet + etaltlag_tablet)
    ka_tablet <- exp(lka_tablet + etalka_tablet)
    tlag_capsule <- exp(ltlag_capsule + etaltlag_capsule)
    ka_capsule <- exp(lka_capsule + etalka_capsule)
    tlag <- tlag_tablet * (1 - FORM_CAPSULE) + tlag_capsule * FORM_CAPSULE
    ka <- ka_tablet * (1 - FORM_CAPSULE) + ka_capsule * FORM_CAPSULE

    # Disposition with body weight centred at 70 kg (Equation 1)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    alag(depot) <- tlag

    # Dose in mg and volume in L give mg/L; x 1000 gives ug/L (= ng/mL)
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
