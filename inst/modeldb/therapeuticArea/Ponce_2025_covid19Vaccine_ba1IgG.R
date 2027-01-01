Ponce_2025_covid19Vaccine_ba1IgG <- function() {
  description <- paste(
    "Piecewise exponential growth-and-decay nonlinear mixed-effects model of",
    "binding IgG against the Omicron BA.1 SARS-CoV-2 spike protein (% of",
    "spike-expressing cells bound, S protein flow-based assay) after a",
    "third-dose mRNA booster (BNT162b2 or mRNA-1273) in adults in Singapore,",
    "with a second boost-and-wane phase after a breakthrough infection. One",
    "state (antibody, starting at A0 on the booster day) grows at k1 for 21",
    "days, decays at k2 until infection, grows at k3 for 21 days after",
    "infection and then decays at k4; uninfected subjects stay in the k2",
    "phase. Log-normal IIV on all five parameters with correlated A0 and k1;",
    "infection timing (late vs early; uninfected vs early) shifts k1, booster",
    "product (BNT162b2 vs mRNA-1273) shifts k2 and k3, and late infection,",
    "age >= 60 years and male sex shift k3. Combined additive and",
    "proportional (Monolix combined1) residual error.",
    sep = " "
  )
  reference <- paste(
    "Ponce LJ, Wang Y, Singh A, Chua HK, Chen M, Hor PX, Loh CY, Poh XY,",
    "Rao S, Chia PY, Ong SWX, Lee TH, Lin RJH, Lim C, Teo J, NCID Study Group,",
    "COVID-19 Cohort Study Group, Lye DC, Young BE, Fong SW, Ng LFP, Renia L,",
    "Goh YS, Ejima K. (2025). Modeling Antibody Kinetics Post-mRNA Booster",
    "Vaccination and Protection Durations Against SARS-CoV-2 Infection.",
    "J Med Virol 97(8):e70521. doi:10.1002/jmv.70521.",
    "Author list as corrected in J Med Virol 97(9):e70590",
    "(doi:10.1002/jmv.70590; author list and affiliations only, no change to",
    "the model or its estimates).",
    "Final Monolix 2023R1 project r11_ba1_igg_14 deposited at",
    "https://github.com/SherryYuqianWang/Antibody.",
    sep = " "
  )
  vignette <- "Ponce_2025_covid19Vaccine"
  paper_specific_parameters <- c("lkwane_inf", "lkwane_vacc", "tpeak")
  units <- list(
    time = "day",
    dosing = "none (the booster dose at time 0 is implicit; the antibody state starts at A0)",
    concentration = "% binding"
  )

  paper_specific_compartments <- c("antibody", "ab_binding")

  compartmentData <- list(
    antibody = list(
      analyte = "anti-SARS-CoV-2 Omicron BA.1 spike binding IgG",
      units = "% binding",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    TRT_TOZINAMERAN = list(
      description = "Booster (third-dose) vaccine product: 1 = BNT162b2 (tozinameran, Pfizer-BioNTech), 0 = mRNA-1273 (elasomeran, Moderna)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Monolix categorical covariate _1st_Booster_vaccine_type with categories Moderna (reference) and Pfizer. Every subject's primary series was BNT162b2, so the indicator distinguishes the booster product only.",
      source_name = "_1st_Booster_vaccine_type (Table S3 'Booster type')"
    ),
    SARS_INFECTION_LATE = list(
      description = "1 = breakthrough SARS-CoV-2 infection between day 180 and day 360 after the booster (late infection), 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Level 'Late' of the Monolix categorical covariate Infection (levels Early = reference, Late, Uninfected). Early infection (day 28 to day 180) is SARS_INFECTION_LATE = 0 and SARS_UNINFECTED = 0.",
      source_name = "Infection = 'Late' (Table S3 'Timing of infection')"
    ),
    SARS_UNINFECTED = list(
      description = "1 = no SARS-CoV-2 infection during the 360-day follow-up (Eq. 2 applies), 0 = breakthrough infection at T_INFECTION (Eq. 1 applies)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Level 'Uninfected' of the Monolix categorical covariate Infection. It also switches the ODE: an uninfected subject never enters the post-infection k3 / k4 phases, and T_INFECTION is then ignored.",
      source_name = "Infection = 'Uninfected' (Table S3 'Timing of infection')"
    ),
    AGE_GE60 = list(
      description = "1 = aged 60 years or older, 0 = younger than 60 years",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Monolix categorical covariate age_cat with categories '<60' (reference) and '>=60'; 39 of 86 subjects (45.3%) were aged >= 60 years (Table 1).",
      source_name = "age_cat (Table S3 'Age group')"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Monolix categorical covariate Gender with categories Female (REFERENCE) and Male; the source estimates a Male shift. To keep the published typical value (female reference) and the published Male coefficient unchanged, the effect is applied as cov_sexf_kgrow_inf * (1 - SEXF): the coefficient is the male-versus-female log shift, and a female subject (SEXF = 1) has the typical k3. Sign and reference are therefore inverted relative to a SEXF-reference reading.",
      source_name = "Gender (Table S3 'Sex')"
    ),
    T_INFECTION = list(
      description = "Time from the booster dose to the breakthrough SARS-CoV-2 infection (tau_i of Eq. 1)",
      units = "day",
      type = "continuous",
      reference_category = NULL,
      notes = "Monolix regressor DoI. Required only when SARS_UNINFECTED = 0; supply any finite value (for example 0) for an uninfected subject, where it is ignored. Observed range in the cohort is after day 28 (no infection before D28); median 181 days (IQR 120-251), Table 1.",
      source_name = "DoI (tau_i in Eq. 1)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 86L,
    n_studies = 1L,
    age_range = "21-84 years (median 54.5, IQR 31.5-65.0); 45.3% aged >= 60 years",
    weight_range = NA_character_,
    sex_female_pct = 55.8,
    race_ethnicity = "Chinese 89.5%, Indian 4.65%, Malay 2.33%, other 3.49%",
    disease_state = "Infection-naive adults who completed a two-dose BNT162b2 primary series and received a third-dose mRNA booster 6-12 months later; 59 (68.6%) had a breakthrough SARS-CoV-2 infection during the 360-day follow-up (29 early, D28-D180; 30 late, D180-D360) and 27 remained uninfected",
    dose_range = "Single booster dose: BNT162b2 30 ug (n = 43) or mRNA-1273 50 ug (n = 43)",
    regions = "Singapore",
    notes = paste(
      "PRIBIVAC randomized subject-blinded heterologous-booster trial;",
      "boosters given 18 October to 10 December 2021. Plasma samples on the",
      "booster day (D0) and 28, 180 and 360 days later; infections confirmed",
      "by anti-nucleocapsid serology. 93 recruited, 86 analysed. Ponce 2025",
      "Methods and Table 1."
    )
  )

  ini({
    # Typical values for the reference subject (mRNA-1273 booster, early
    # infection, age < 60 years, female). Unrounded final estimates from the
    # deposited Monolix populationParameters.txt of r11_ba1_igg_14; Table S3
    # prints the rounded values.
    lrbase <- log(3.37567439162504)
    label("Binding antibody level on the booster day, paper A0 (%)") # Table S3 A0 = 3.38 (SE 0.30); deposit A0_pop
    lkgrow_vacc <- log(0.112602413308933)
    label("Antibody growth rate after booster vaccination, paper k1 (1/day)") # Table S3 k1 = 0.11 (SE 4.69e-3); deposit k1_pop
    lkwane_vacc <- log(0.00157928825982)
    label("Antibody decay rate after booster vaccination, paper k2 (1/day)") # Table S3 k2 = 1.58e-3 (SE 2.95e-4); deposit k2_pop
    lkgrow_inf <- log(0.0147382464107379)
    label("Antibody growth rate after breakthrough infection, paper k3 (1/day)") # Table S3 k3 = 0.01 (SE 1.88e-5); deposit k3_pop
    lkwane_inf <- log(1.53706541593372e-05)
    label("Antibody decay rate after breakthrough infection, paper k4 (1/day)") # Table S3 k4 = 1.54e-5 (SE 1.66e-5); deposit k4_pop
    tpeak_rise <- fixed(21)
    label("Time from booster or infection to peak antibody response, paper phi (day)") # Methods 'phi, was fixed at 21 days'

    # Covariate effects: additive on the log scale (Table S3 footnote c).
    cov_sars_infection_late_kgrow_vacc <- -0.0432112852179451
    label("Late-infection effect on log k1 (unitless)") # Table S3 'Late infection' k1 = -0.04 (SE 0.03); deposit beta_k1_Infection_Late
    cov_sars_uninfected_kgrow_vacc <- 0.0319013757277101
    label("Uninfected effect on log k1 (unitless)") # Table S3 'Uninfected' k1 = 0.03 (SE 0.03); deposit beta_k1_Infection_Uninfected
    cov_trt_tozinameran_kwane_vacc <- 0.691532582412211
    label("BNT162b2 booster effect on log k2 (unitless)") # Table S3 'Pfizer' k2 = 0.69 (SE 0.22); deposit beta_k2__1st_Booster_vaccine_type_Pfizer
    cov_sars_infection_late_kgrow_inf <- 0.697736609278155
    label("Late-infection effect on log k3 (unitless)") # Table S3 'Late infection' k3 = 0.70 (SE 1.22e-3); deposit beta_k3_Infection_Late
    cov_trt_tozinameran_kgrow_inf <- 0.47960688484812
    label("BNT162b2 booster effect on log k3 (unitless)") # Table S3 'Pfizer' k3 = 0.48 (SE 1.25e-3); deposit beta_k3__1st_Booster_vaccine_type_Pfizer
    cov_age_ge60_kgrow_inf <- 0.29651070290723
    label("Age >= 60 years effect on log k3 (unitless)") # Table S3 '>= 60 years old' k3 = 0.30 (SE 1.21e-3); deposit beta_k3_age_cat___60
    cov_sexf_kgrow_inf <- -0.0219302489841909
    label("Male (SEXF = 0) versus female effect on log k3, applied as (1 - SEXF) (unitless)") # Table S3 'Male' k3 = -0.02 (SE 1.27e-3); deposit beta_k3_Gender_Male

    # IIV: Table S3 gives the SDs of the log-normal random effects; the
    # deposit adds the A0-k1 correlation corr_k1_A0 = -0.95831, which the
    # table omits. Covariance = rho * omega_A0 * omega_k1.
    etalrbase + etalkgrow_vacc ~ c(
      0.651794232663448^2,
      -0.958313814521177 * 0.651794232663448 * 0.257173034756539,
      0.257173034756539^2
    ) # Table S3 SD A0 = 0.65, k1 = 0.26; deposit omega_A0, omega_k1, corr_k1_A0
    etalkwane_vacc ~ 0.691111845923466^2 # Table S3 SD k2 = 0.69; deposit omega_k2
    etalkgrow_inf ~ 0.00132119430519258^2 # Table S3 SD k3 = 1.32e-3; deposit omega_k3
    etalkwane_inf ~ 1.48856183061935^2 # Table S3 SD k4 = 1.49; deposit omega_k4

    # Monolix combined1: SD = a + b * f (Table S3 footnote e)
    addSd <- 0.290818490148617
    label("Additive component of the combined1 residual error, Monolix a (%)") # Table S3 'a: 0.29'; deposit a
    propSd <- 0.313960047404663
    label("Proportional component of the combined1 residual error, Monolix b (fraction)") # Table S3 'b: 0.31'; deposit b
  })

  model({
    rbase <- exp(lrbase + etalrbase)
    kgrow_vacc <- exp(
      lkgrow_vacc +
        cov_sars_infection_late_kgrow_vacc * SARS_INFECTION_LATE +
        cov_sars_uninfected_kgrow_vacc * SARS_UNINFECTED +
        etalkgrow_vacc
    )
    kwane_vacc <- exp(lkwane_vacc + cov_trt_tozinameran_kwane_vacc * TRT_TOZINAMERAN + etalkwane_vacc)
    kgrow_inf <- exp(
      lkgrow_inf +
        cov_sars_infection_late_kgrow_inf * SARS_INFECTION_LATE +
        cov_trt_tozinameran_kgrow_inf * TRT_TOZINAMERAN +
        cov_age_ge60_kgrow_inf * AGE_GE60 +
        cov_sexf_kgrow_inf * (1 - SEXF) +
        etalkgrow_inf
    )
    kwane_inf <- exp(lkwane_inf + etalkwane_inf)

    # Eq. 1 (breakthrough infection at T_INFECTION) and Eq. 2 (uninfected):
    # growth for tpeak days after the booster, decay until infection, growth
    # for tpeak days after infection, then decay.
    if (SARS_UNINFECTED == 1 || t <= T_INFECTION) {
      if (t <= tpeak_rise) {
        krate <- kgrow_vacc
      } else {
        krate <- -kwane_vacc
      }
    } else {
      if (t <= T_INFECTION + tpeak_rise) {
        krate <- kgrow_inf
      } else {
        krate <- -kwane_inf
      }
    }
    d/dt(antibody) <- krate * antibody
    antibody(0) <- rbase

    ab_binding <- antibody
    ab_binding ~ add(addSd) + prop(propSd) + combined1()
  })
}
