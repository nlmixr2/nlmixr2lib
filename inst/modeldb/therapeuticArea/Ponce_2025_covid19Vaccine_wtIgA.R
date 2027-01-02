Ponce_2025_covid19Vaccine_wtIgA <- function() {
  description <- paste(
    "Piecewise exponential growth-and-decay nonlinear mixed-effects model of",
    "binding IgA against the wild-type (WT, ancestral Wuhan) SARS-CoV-2 spike",
    "protein (% of spike-expressing cells bound, S protein flow-based assay)",
    "after a third-dose mRNA booster (BNT162b2 or mRNA-1273) in adults in",
    "Singapore, with a second boost-and-wane phase after a breakthrough",
    "infection. One state (antibody, starting at A0 on the booster day) grows",
    "at k1 for 21 days, decays at k2 until infection, grows at k3 for 21 days",
    "after infection and then decays at k4; uninfected subjects stay in the",
    "k2 phase. Log-normal IIV on all five parameters with correlated A0 and",
    "k1; booster product (BNT162b2 vs mRNA-1273) shifts A0, k1, k2, k3 and k4",
    "and late (vs early) infection shifts k3. Proportional residual error.",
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
    "Final Monolix 2023R1 project r11_wt_iga_07 deposited at",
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
      analyte = "anti-SARS-CoV-2 wild-type spike binding IgA",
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
      source_name = "_1st_Booster_vaccine_type (Table S2 'Booster type')"
    ),
    SARS_INFECTION_LATE = list(
      description = "1 = breakthrough SARS-CoV-2 infection between day 180 and day 360 after the booster (late infection), 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Level 'Late' of the Monolix categorical covariate Infection (levels Early = reference, Late, Uninfected). Early infection (day 28 to day 180) is SARS_INFECTION_LATE = 0 and SARS_UNINFECTED = 0.",
      source_name = "Infection = 'Late' (Table S2 'Timing of infection')"
    ),
    SARS_UNINFECTED = list(
      description = "1 = no SARS-CoV-2 infection during the 360-day follow-up (Eq. 2 applies), 0 = breakthrough infection at T_INFECTION (Eq. 1 applies)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Level 'Uninfected' of the Monolix categorical covariate Infection. In this model it only switches the ODE (no parameter shift was retained for it): an uninfected subject never enters the post-infection k3 / k4 phases, and T_INFECTION is then ignored.",
      source_name = "Infection = 'Uninfected' (Table S2 'Timing of infection')"
    ),
    T_INFECTION = list(
      description = "Time from the booster dose to the breakthrough SARS-CoV-2 infection (tau_i of Eq. 1)",
      units = "day",
      type = "continuous",
      reference_category = NULL,
      notes = "Monolix regressor DoI. Required only when SARS_UNINFECTED = 0; supply any finite value (for example 0) for an uninfected subject, where it is ignored. No infection occurred before D28; median 181 days (IQR 120-251), Table 1.",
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
    # infection). Unrounded final estimates from the deposited Monolix
    # populationParameters.txt of r11_wt_iga_07; Table S2 prints the rounded
    # values.
    lrbase <- log(1.83211862220326)
    label("Binding antibody level on the booster day, paper A0 (%)") # Table S2 A0 = 1.83 (SE 0.33); deposit A0_pop
    lkgrow_vacc <- log(0.130066357569574)
    label("Antibody growth rate after booster vaccination, paper k1 (1/day)") # Table S2 k1 = 0.13 (SE 8.45e-3); deposit k1_pop
    lkwane_vacc <- log(0.00137294039426741)
    label("Antibody decay rate after booster vaccination, paper k2 (1/day)") # Table S2 k2 = 1.37e-3 (SE 3.34e-4); deposit k2_pop
    lkgrow_inf <- log(0.0226942589834054)
    label("Antibody growth rate after breakthrough infection, paper k3 (1/day)") # Table S2 k3 = 0.02 (SE 9.36e-6); deposit k3_pop
    lkwane_inf <- log(0.000662715979573538)
    label("Antibody decay rate after breakthrough infection, paper k4 (1/day)") # Table S2 k4 = 6.63e-4 (SE 1.37e-4); deposit k4_pop
    tpeak_rise <- fixed(21)
    label("Time from booster or infection to peak antibody response, paper phi (day)") # Methods 'phi, was fixed at 21 days'

    # Covariate effects: additive on the log scale (Table S2 footnote c).
    cov_trt_tozinameran_rbase <- -0.84239019998364
    label("BNT162b2 booster effect on log A0 (unitless)") # Table S2 'Pfizer' A0 = -0.84 (SE 0.26); deposit beta_A0__1st_Booster_vaccine_type_Pfizer
    cov_trt_tozinameran_kgrow_vacc <- 0.258721513239792
    label("BNT162b2 booster effect on log k1 (unitless)") # Table S2 'Pfizer' k1 = 0.26 (SE 0.09); deposit beta_k1__1st_Booster_vaccine_type_Pfizer
    cov_trt_tozinameran_kwane_vacc <- 0.689420024224667
    label("BNT162b2 booster effect on log k2 (unitless)") # Table S2 'Pfizer' k2 = 0.69 (SE 0.27); deposit beta_k2__1st_Booster_vaccine_type_Pfizer
    cov_sars_infection_late_kgrow_inf <- 0.490094567361937
    label("Late-infection effect on log k3 (unitless)") # Table S2 'Late infection' k3 = 0.49 (SE 1.41e-3); deposit beta_k3_Infection_Late
    cov_trt_tozinameran_kgrow_inf <- 0.269142904005977
    label("BNT162b2 booster effect on log k3 (unitless)") # Table S2 'Pfizer' k3 = 0.27 (SE 5.38e-4); deposit beta_k3__1st_Booster_vaccine_type_Pfizer
    cov_trt_tozinameran_kwane_inf <- 0.208498048686945
    label("BNT162b2 booster effect on log k4 (unitless)") # Table S2 'Pfizer' k4 = 0.21 (SE 0.50); deposit beta_k4__1st_Booster_vaccine_type_Pfizer

    # IIV: Table S2 gives the SDs of the log-normal random effects; the
    # deposit adds the A0-k1 correlation corr_k1_A0 = -0.96439, which the
    # table omits. Covariance = rho * omega_A0 * omega_k1.
    etalrbase + etalkgrow_vacc ~ c(
      1.14360446566907^2,
      -0.964387584623451 * 1.14360446566907 * 0.391966726995321,
      0.391966726995321^2
    ) # Table S2 SD A0 = 1.14, k1 = 0.39; deposit omega_A0, omega_k1, corr_k1_A0
    etalkwane_vacc ~ 0.653268372557047^2 # Table S2 SD k2 = 0.65; deposit omega_k2
    etalkgrow_inf ~ 0.000353160670010766^2 # Table S2 SD k3 = 3.53e-4; deposit omega_k3
    etalkwane_inf ~ 0.206817413955505^2 # Table S2 SD k4 = 0.21; deposit omega_k4

    propSd <- 0.271900579899347
    label("Proportional residual error, Monolix b (fraction)") # Table S2 'b: 0.27'; deposit b
  })

  model({
    rbase <- exp(lrbase + cov_trt_tozinameran_rbase * TRT_TOZINAMERAN + etalrbase)
    kgrow_vacc <- exp(lkgrow_vacc + cov_trt_tozinameran_kgrow_vacc * TRT_TOZINAMERAN + etalkgrow_vacc)
    kwane_vacc <- exp(lkwane_vacc + cov_trt_tozinameran_kwane_vacc * TRT_TOZINAMERAN + etalkwane_vacc)
    kgrow_inf <- exp(
      lkgrow_inf +
        cov_sars_infection_late_kgrow_inf * SARS_INFECTION_LATE +
        cov_trt_tozinameran_kgrow_inf * TRT_TOZINAMERAN +
        etalkgrow_inf
    )
    kwane_inf <- exp(lkwane_inf + cov_trt_tozinameran_kwane_inf * TRT_TOZINAMERAN + etalkwane_inf)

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
    ab_binding ~ prop(propSd)
  })
}
