Yin_2025_soticlestat_ddQTcF_M1 <- function() {
  description <- paste(
    "Concentration-DeltaDeltaQTcF linear mixed-effects PD model for the",
    "cholesterol 24-hydroxylase inhibitor soticlestat (TAK-935), N-oxide",
    "metabolite (M-I) model, in 33 healthy Japanese adult men from the phase 1 single- and",
    "multiple-ascending-dose study NCT04461483 (200, 600 or 1200 mg single",
    "oral dose, or 100-300 mg twice daily up-titrated over 21 days, or",
    "placebo). The endpoint is the placebo-corrected change from time-matched",
    "baseline in the Fridericia-corrected QT interval (DeltaDeltaQTcF, ms).",
    "Typical-value structure: DeltaDeltaQTcF = 0.64 * ON_TREATMENT - 0.0000306",
    "* CP_SOTICLESTAT_M1_NGML, the active-minus-placebo difference of the",
    "Garnett-type model, in which the categorical nominal-time effects",
    "cancel. Neither the slope (p = 0.99) nor the intercept (t = 0.43) is",
    "statistically significant. Random effects and residual error are not",
    "reported, so the model is typical-value only. PD-only model: the M-I",
    "plasma concentration is supplied as a time-varying covariate. This",
    "M-I model had the lowest AIC of the candidate models (3210.1). Sibling",
    "file Yin_2025_soticlestat_ddQTcF_parent (parent-drug model).",
    sep = " "
  )

  reference <- paste(
    "Yin W, Dote N, Fukase H, Imazaki M, Shimizu K, Takeda S, Darpo B,",
    "Xue H, Asgharnejad M. (2025). Concentration-QTc analysis of",
    "soticlestat in healthy adults: An alternative to a thorough QT study.",
    "Br J Clin Pharmacol 91(2):338-352. doi:10.1111/bcp.16255.",
    sep = " "
  )

  vignette <- "Yin_2025_soticlestat"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external soticlestat N-oxide metabolite (M-I) plasma-concentration covariate)",
    concentration = "(observation QTcF is DeltaDeltaQTcF, the placebo-corrected change from baseline in the Fridericia-corrected QT interval, ms; driving covariate CP_SOTICLESTAT_M1_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_SOTICLESTAT_M1_NGML = list(
      description = "Instantaneous plasma concentration of the soticlestat N-oxide metabolite M-I at the time of each ECG, supplied as a time-varying covariate from observed plasma samples or an external PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives DeltaDeltaQTcF = cov_on_treatment_e0 * ON_TREATMENT + slope *",
        "CP_SOTICLESTAT_M1_NGML. Yin 2025 regressed on the M-I plasma",
        "concentration paired with each Holter-extracted ECG (CONC2 in the",
        "SAS code of Supporting Information File S2), set to 0 for placebo.",
        "Reference exposure: geometric-mean Cmax 361.7 ng/mL at the maximum",
        "therapeutic dosage of soticlestat 300 mg twice daily (Table 2)."
      ),
      source_name = "CONC2 (plasma concentration of M-I)"
    ),
    ON_TREATMENT = list(
      description = "Treatment indicator: 1 = soticlestat arm, 0 = placebo arm (randomised, double-blind, placebo-controlled parallel cohorts).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (placebo)",
      notes = paste(
        "Source paper: 'study treatment (active = 1 or placebo = 0)' as a",
        "fixed effect (Methods 'Endpoint definitions and statistical",
        "analyses'; TRT in the SAS code of File S2); its coefficient alpha",
        "is the 'treatment effect-specific intercept' of 0.64 ms (Table S4).",
        "The placebo-corrected effect is alpha * 1 + slope * C minus",
        "alpha * 0 at C = 0, i.e. DeltaDeltaQTcF = alpha + slope * C for the",
        "active arm and 0 for placebo."
      ),
      source_name = "TRT (study treatment)"
    )
  )

  covariatesDataExcluded <- list(
    TIME_NOMINAL_CLASS = list(
      description = "Nominal post-dose ECG time point, entered as a categorical (CLASS) fixed effect.",
      units = "(categorical)",
      type = "categorical",
      reference_category = NULL,
      notes = "Fixed effect beta_k * t_k in the fitted model on DeltaQTcF (Methods equation; TIME in the CLASS statement of File S2, fitted with NOINT so the time effects carry the placebo response). The beta_k estimates are not printed. They are common to the active and placebo arms at a given time point, so they cancel from the placebo-corrected contrast reported in Table 2 and are not needed for DeltaDeltaQTcF.",
      source_name = "TIME (nominal post-dose time point)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 33L,
    n_studies = 1L,
    age_range = "20-55 years (eligibility); mean 38.0 years (Part 1) and 34.9 years (Part 2)",
    weight_range = "group means 59-66 kg (Table S1); body mass index 18.5-25.0 kg/m^2 (eligibility)",
    sex_female_pct = 0,
    race_ethnicity = "Japanese (100%)",
    disease_state = "Healthy adults.",
    dose_range = "Part 1: single oral soticlestat 200, 600 or 1200 mg fasted (6 per dose) or placebo (6). Part 2: soticlestat 100 mg b.i.d. days 1-7, 200 mg b.i.d. days 8-14, 300 mg b.i.d. days 15-21 (6) or placebo (3).",
    regions = "Japan",
    studies = "NCT04461483 (randomised, double-blind, placebo-controlled phase 1 SAD/MD study, Clinical Research Hospital Tokyo, August-November 2020).",
    notes = "Yin 2025 Methods 'Study design' and 'Safety, PK and ECG data collection'; Results 'Baseline and demographic characteristics'; Supporting Information Table S1. ECGs extracted from continuous 12-lead Holter recordings (up to 10 replicates per window) time-matched to PK samples; time-matched baseline from day -1."
  )

  ini({
    # Yin 2025 Supporting Information Table S4, row 'Individual Analyte,
    # M-I only': treatment effect-specific intercept 0.64 ms (t-value 0.43),
    # slope -0.0000306 ms/(ng/mL) (p = 0.9947). The slope is also quoted in
    # the Discussion ('-0.0000306 [P value 0.9947]').
    cov_on_treatment_e0 <- 0.64
    label("Treatment effect-specific intercept on DeltaDeltaQTcF (ms)") # Table S4: 0.64 ms (t-value 0.43)
    slope <- -0.0000306
    label("Linear M-I concentration-DeltaDeltaQTcF slope (ms/(ng/mL))") # Table S4: -0.0000306 ms/(ng/mL) (p = 0.9947)

    # The random intercept and slope per subject (unstructured covariance;
    # Table 2 footnote names a random intercept only) and the residual
    # variance sigma^2 are not reported, so no etas are declared and the
    # residual SD is fixed(0). The random effects also cancel from the
    # population placebo-corrected contrast.
    addSd <- fixed(0)
    label("Additive residual error SD on DeltaDeltaQTcF; not reported in source (ms)") # not reported
  })

  model({
    # Yin 2025 Methods equation: DeltaQTc_ijk = alpha * TRT_j + beta_k * t_k
    # + eta_mu,i + (theta2 + eta_c2,i) * CONC2_ijk + eps_ijk (the M-I-only
    # model drops the CONC1 term). The time-matched active-minus-placebo
    # difference leaves alpha * TRT + theta2 * CONC2 (placebo CONC2 = 0).
    QTcF <- cov_on_treatment_e0 * ON_TREATMENT + slope * CP_SOTICLESTAT_M1_NGML
    QTcF ~ add(addSd)
  })
}
