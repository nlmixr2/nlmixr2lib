ElTahtawy_2008_ivermectin_mixture <- function() {
  description <- paste(
    "Two-compartment population PK MIXTURE model with first-order absorption",
    "for single-dose oral ivermectin (200 ug/kg, with albendazole 400 mg) in",
    "18 healthy adults, with and without co-administered azithromycin 500 mg",
    "(El-Tahtawy 2008 final mixture model, Table 2). Two latent",
    "subpopulations differ only in the azithromycin effect on relative",
    "bioavailability: subpopulation A (55%) 0.99 (no change), subpopulation",
    "B (45%) 1.37. Azithromycin also multiplies ka by 1.38. Allometric",
    "weight scaling with fixed exponents (0.75 on CL/F and Q/F, 1 on Vc/F",
    "and Vp/F, reference 70 kg); IIV on CL/F and Vc/F (correlated) and on F;",
    "proportional residual error estimated separately for each treatment",
    "arm. The subpopulation is drawn per subject by rxode2 mix(); a mixest",
    "data column (1 = A, 2 = B) pins it. The companion non-mixture model is",
    "ElTahtawy_2008_ivermectin."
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
        "set on the dose record of each period: it multiplies ka, applies",
        "the subpopulation-specific F factor to that dose, and selects the",
        "arm-specific proportional residual SD. Albendazole 400 mg was",
        "co-administered in both arms and is not a covariate."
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
      notes = paste(
        "Gender explored as a covariate and not retained (Results, 'Model');",
        "no clinical covariate characterised either mixture subpopulation",
        "(Discussion)."
      )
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
      "(19 samples per period). The mixture assigned 55% of subjects to",
      "subpopulation A and 45% to subpopulation B."
    )
  )

  ini({
    lcl <- log(12.30)
    label("Apparent clearance CL/F at 70 kg (L/h)") # Table 2 'thetaCL (L/h)' = 12.30 (RSE 42.60%)
    lvc <- log(190)
    label("Apparent central volume Vc/F at 70 kg (L)") # Table 2 'thetaVc (L)' = 190 (RSE 86.32%)
    lka <- log(0.24)
    label("First-order absorption rate constant, Baseline Phase (1/h)") # Table 2 'thetaKa (1/h)' = 0.24 (RSE 44.54%)
    lq <- log(19.0)
    label("Apparent intercompartmental clearance Q/F at 70 kg (L/h)") # Table 2 'thetaQ (L/h)' = 19.0 (RSE 45.32%)
    lvp <- log(841)
    label("Apparent peripheral volume Vp/F at 70 kg (L)") # Table 2 'thetaVp (L)' = 841 (RSE 48.99%)
    lfdepot <- fixed(log(1))
    label("Relative bioavailability in the Baseline Phase, the reference (unitless)") # Figure 3 and Discussion: F of each subpopulation is relative to the Baseline Phase

    cov_conmed_azithromycin_ka <- 1.38
    label("Multiplicative factor on ka with azithromycin (unitless)") # Table 2 'theta trt effect on Ka' = 1.38 (RSE 11.67%)
    cov_conmed_azithromycin_fdepot_mix1 <- 0.99
    label("Multiplicative factor on relative F with azithromycin, subpopulation A (unitless)") # Table 2 'theta F1 Subpop A' = 0.99 (RSE 23.84%)
    cov_conmed_azithromycin_fdepot_mix2 <- 1.37
    label("Multiplicative factor on relative F with azithromycin, subpopulation B (unitless)") # Table 2 'theta F1 Subpop B' = 1.37 (RSE 11.90%)
    p_cohort1 <- 0.55
    label("Probability of subpopulation A (fraction)") # Table 2 'theta mix proportions' = 0.55 (RSE 86.47%); subpopulation B takes the remainder 0.45

    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent on CL/F (unitless)") # Methods Eq. 3: fixed allometry, 0.75 for clearances
    cov_wt_q <- fixed(0.75)
    label("Allometric exponent on Q/F (unitless)") # Methods Eq. 3: fixed allometry, 0.75 for clearances
    cov_wt_vc <- fixed(1)
    label("Allometric exponent on Vc/F (unitless)") # Methods Eq. 3: fixed allometry, 1 for volumes
    cov_wt_vp <- fixed(1)
    label("Allometric exponent on Vp/F (unitless)") # Methods Eq. 3: fixed allometry, 1 for volumes

    # Table 2 prints the variances to two decimals only (0.04, 0.01, 0.08,
    # 0.07). The unrounded values are recovered from its %IIV column
    # (100*sqrt(|omega^2|)), whose 'Cov CL, Vc' and 'omegaVc' entries are
    # transposed: 7.13 belongs to the covariance and 27.80 to omegaVc, as
    # the %RSE column confirms (SEE 0.08 / 1605.11% = 0.0050; 0.12 /
    # 158.91% = 0.076). Each recovered value rounds to the printed one.
    etalcl + etalvc ~ c(
      0.037210,
      0.005084, 0.077284
    ) # Table 2 %IIV: omegaCL 19.29 -> 0.1929^2; Cov 7.13 -> 0.0713^2 (sign from printed +0.01); omegaVc 27.80 -> 0.2780^2
    etalfdepot ~ 0.070596 # Table 2 'omegaF1' = 0.07, %IIV 26.57 -> 0.2657^2

    # Table 2 reports residual variances; the additive variances are 0.00 in
    # both arms, so the additive term is omitted.
    propSd <- sqrt(0.09)
    label("Proportional residual SD, Baseline Phase (fraction)") # Table 2 'sigma2 Baseline prop' = 0.09 (RSE 25.28%)
    propSd_Cc_azithromycin <- sqrt(0.08)
    label("Proportional residual SD, Interaction Phase with azithromycin (fraction)") # Table 2 'sigma2 co-admin prop' = 0.08 (RSE 29.40%)
  })

  model({
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq) * (WT / 70)^cov_wt_q
    vp <- exp(lvp) * (WT / 70)^cov_wt_vp
    ka <- exp(lka) * cov_conmed_azithromycin_ka^CONMED_AZITHROMYCIN

    # Subpopulation A (mixest = 1, probability p_cohort1) or B (mixest = 2).
    fdepot_azithromycin <- mix(
      cov_conmed_azithromycin_fdepot_mix1, p_cohort1,
      cov_conmed_azithromycin_fdepot_mix2
    )

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot + etalfdepot) * fdepot_azithromycin^CONMED_AZITHROMYCIN

    # Dose in mg and volume in L give mg/L; x 1000 gives ng/mL.
    Cc <- 1000 * central / vc
    propSd_i <- propSd * (1 - CONMED_AZITHROMYCIN) + propSd_Cc_azithromycin * CONMED_AZITHROMYCIN
    Cc ~ prop(propSd_i)
  })
}
