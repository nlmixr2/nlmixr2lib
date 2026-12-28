ElTahtawy_2008_ivermectin <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption for",
    "single-dose oral ivermectin (200 ug/kg, with albendazole 400 mg) in 18",
    "healthy adults, with and without co-administered azithromycin 500 mg",
    "(El-Tahtawy 2008 final NON-MIXTURE model, Table 1). Allometric weight",
    "scaling with fixed exponents (0.75 on CL/F and Q/F, 1 on Vc/F and Vp/F,",
    "reference 70 kg). Azithromycin co-administration multiplies ka by 1.42",
    "and relative bioavailability by 1.14; IIV on CL/F and Vc/F (correlated)",
    "and on F; proportional residual error estimated separately for each",
    "treatment arm. The companion mixture model is",
    "ElTahtawy_2008_ivermectin_mixture."
  )
  reference <- paste(
    "El-Tahtawy A, Glue P, Andrews EN, Mardekian J, Amsden GW, Knirsch CA.",
    "The effect of azithromycin on ivermectin pharmacokinetics--a population",
    "pharmacokinetic model analysis. PLoS Negl Trop Dis. 2008;2(5):e236.",
    "doi:10.1371/journal.pntd.0000236"
  )
  vignette <- "ElTahtawy_2008_ivermectin"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric size model (Eq. 3) on CL/F, Q/F, Vc/F and Vp/F with",
        "fixed exponents (0.75 on clearances, 1 on volumes) and reference",
        "weight 70 kg. Cohort mean (SD) 78.2 (12.4) kg."
      ),
      source_name = "WT"
    ),
    CONMED_AZITHROMYCIN = list(
      description = paste(
        "1 = ivermectin dose given together with azithromycin 500 mg",
        "(Interaction Phase); 0 = ivermectin + albendazole without",
        "azithromycin (Baseline Phase)."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Baseline Phase, ivermectin + albendazole)",
      notes = paste(
        "Treatment-arm indicator of the three-arm crossover (3-week",
        "washouts). Changes within subject between periods, so it must be",
        "set on the dose record of each period: it multiplies ka and F of",
        "that dose and selects the arm-specific proportional residual SD.",
        "Albendazole 400 mg was co-administered in both arms and is not a",
        "covariate."
      ),
      source_name = "treatment arm (Baseline / Interaction Phase)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Explored as a covariate and not retained (Results, 'Model')."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Gender explored as a covariate and not retained (Results, 'Model')."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "ivermectin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ivermectin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ivermectin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 18,
    n_studies = 1,
    age_range = "mean (SD) 39.4 (10.5) years",
    weight_range = "mean (SD) 78.2 (12.4) kg",
    sex_female_pct = 50,
    race_ethnicity = c(Caucasian = 100),
    disease_state = "healthy volunteers",
    dose_range = paste(
      "single oral ivermectin 200 ug/kg rounded to the nearest 3 mg (mean",
      "(SD) 15.5 (2.6) mg) with albendazole 400 mg, alone or with",
      "azithromycin 500 mg, after a standardized breakfast"
    ),
    regions = "not reported (phase 1 drug-interaction study of Amsden 2007, the paper's ref 5)",
    notes = paste(
      "Three-arm randomized crossover; the modelled arms are ivermectin +",
      "albendazole (Baseline Phase) and ivermectin + albendazole +",
      "azithromycin (Interaction Phase). Intensive sampling predose to 168 h",
      "(19 samples per period)."
    )
  )

  ini({
    lcl <- log(11.8)
    label("Apparent clearance CL/F at 70 kg (L/h)") # Table 1 'thetaCL (L/h)' = 11.8 (RSE 32.79%)
    lvc <- log(195)
    label("Apparent central volume Vc/F at 70 kg (L)") # Table 1 'thetaVc (L)' = 195 (RSE 63.07%)
    lka <- log(0.24)
    label("First-order absorption rate constant, Baseline Phase (1/h)") # Table 1 'thetaKa (1/h)' = 0.24 (RSE 45.83%)
    lq <- log(18.9)
    label("Apparent intercompartmental clearance Q/F at 70 kg (L/h)") # Table 1 'thetaQ (L/h)' = 18.9 (RSE 47.56%)
    lvp <- log(882)
    label("Apparent peripheral volume Vp/F at 70 kg (L)") # Table 1 'thetaVp (L)' = 882 (RSE 47.05%)
    lfdepot <- fixed(log(1))
    label("Relative bioavailability in the Baseline Phase, the reference (unitless)") # Methods/Figure 3: F is relative to the Baseline Phase; no theta for baseline F among the 7 fixed effects

    cov_conmed_azithromycin_ka <- 1.42
    label("Multiplicative factor on ka with azithromycin (unitless)") # Table 1 'theta trt effect on Ka' = 1.42 (RSE 20.77%)
    cov_conmed_azithromycin_fdepot <- 1.14
    label("Multiplicative factor on relative F with azithromycin (unitless)") # Table 1 'theta trt effect on F' = 1.14 (RSE 2.98%)

    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent on CL/F (unitless)") # Methods Eq. 3: fixed allometry, 0.75 for clearances
    cov_wt_q <- fixed(0.75)
    label("Allometric exponent on Q/F (unitless)") # Methods Eq. 3: fixed allometry, 0.75 for clearances
    cov_wt_vc <- fixed(1)
    label("Allometric exponent on Vc/F (unitless)") # Methods Eq. 3: fixed allometry, 1 for volumes
    cov_wt_vp <- fixed(1)
    label("Allometric exponent on Vp/F (unitless)") # Methods Eq. 3: fixed allometry, 1 for volumes

    # Table 1 reports variances (%IIV = 100*sqrt(omega^2): 15.165, 10.488, 25.099)
    etalcl + etalvc ~ c(
      0.023,
      -0.011, 0.063
    ) # Table 1 'omegaCL' = 0.023, 'Cov CL, Vc' = -0.011, 'omegaVc' = 0.063
    etalfdepot ~ 0.061 # Table 1 'omegaF1' = 0.061 (%IIV 24.698)

    # Table 1 reports residual variances; the additive variances are 0.00 in
    # both arms, so the additive term is omitted.
    propSd <- sqrt(0.099)
    label("Proportional residual SD, Baseline Phase (fraction)") # Table 1 'sigma2 Baseline prop' = 0.099 (RSE 25.25%)
    propSd_Cc_azithromycin <- sqrt(0.081)
    label("Proportional residual SD, Interaction Phase with azithromycin (fraction)") # Table 1 'sigma2 co-admin prop' = 0.081 (RSE 40.74%)
  })

  model({
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq) * (WT / 70)^cov_wt_q
    vp <- exp(lvp) * (WT / 70)^cov_wt_vp
    ka <- exp(lka) * cov_conmed_azithromycin_ka^CONMED_AZITHROMYCIN

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot + etalfdepot) * cov_conmed_azithromycin_fdepot^CONMED_AZITHROMYCIN

    # Dose in mg and volume in L give mg/L; x 1000 gives ng/mL.
    Cc <- 1000 * central / vc
    propSd_i <- propSd * (1 - CONMED_AZITHROMYCIN) + propSd_Cc_azithromycin * CONMED_AZITHROMYCIN
    Cc ~ prop(propSd_i)
  })
}
