Yin_2025_soticlestat_ddQTcF_parent <- function() {
  description <- paste(
    "Concentration-DeltaDeltaQTcF linear mixed-effects PD model for the",
    "cholesterol 24-hydroxylase inhibitor soticlestat (TAK-935), parent-drug",
    "model, in 33 healthy Japanese adult men from the phase 1 single- and",
    "multiple-ascending-dose study NCT04461483 (200, 600 or 1200 mg single",
    "oral dose, or 100-300 mg twice daily up-titrated over 21 days, or",
    "placebo). The endpoint is the placebo-corrected change from time-matched",
    "baseline in the Fridericia-corrected QT interval (DeltaDeltaQTcF, ms).",
    "Typical-value structure: DeltaDeltaQTcF = 0.69 * ON_TREATMENT + 0.00013",
    "* CP_SOTICLESTAT_NGML, the active-minus-placebo difference of the",
    "Garnett-type model, in which the categorical nominal-time effects",
    "cancel. Neither the slope (p = 0.83) nor the intercept (t = 0.45) is",
    "statistically significant. Random effects and residual error are not",
    "reported, so the model is typical-value only. PD-only model: the",
    "soticlestat plasma concentration is supplied as a time-varying",
    "covariate, which Yin_2024_soticlestat (Cc in ng/mL) can generate.",
    "Sibling file Yin_2025_soticlestat_ddQTcF_M1 (N-oxide",
    "metabolite model).",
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
    dosing = "(none; PD-only model fed by an external soticlestat plasma-concentration covariate)",
    concentration = "(observation QTcF is DeltaDeltaQTcF, the placebo-corrected change from baseline in the Fridericia-corrected QT interval, ms; driving covariate CP_SOTICLESTAT_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_SOTICLESTAT_NGML = list(
      description = "Instantaneous soticlestat (parent) plasma concentration at the time of each ECG, supplied as a time-varying covariate from observed plasma samples or an external PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives DeltaDeltaQTcF = cov_on_treatment_e0 * ON_TREATMENT + slope *",
        "CP_SOTICLESTAT_NGML. Yin 2025 regressed on the soticlestat plasma",
        "concentration paired with each Holter-extracted ECG (CONC1 in the",
        "SAS code of Supporting Information File S2), set to 0 for placebo.",
        "Reference exposure: geometric-mean Cmax 1945.2 ng/mL at the maximum",
        "therapeutic dosage of 300 mg twice daily (Table 2)."
      ),
      source_name = "CONC1 (plasma concentration of TAK-935)"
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
        "is the 'treatment effect-specific intercept' of 0.69 ms (Table S4).",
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
    # Soticlestat only': treatment effect-specific intercept 0.69 ms
    # (t-value 0.45), slope 0.00013 ms/(ng/mL) (p = 0.8287). The slope is
    # also quoted in the Discussion ('0.00013 [P value 0.8287]').
    cov_on_treatment_e0 <- 0.69
    label("Treatment effect-specific intercept on DeltaDeltaQTcF (ms)") # Table S4: 0.69 ms (t-value 0.45)
    slope <- 0.00013
    label("Linear soticlestat concentration-DeltaDeltaQTcF slope (ms/(ng/mL))") # Table S4: 0.00013 ms/(ng/mL) (p = 0.8287)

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
    # + eta_mu,i + (theta1 + eta_c1,i) * CONC1_ijk + eps_ijk (the parent-only
    # model drops the CONC2 term). The time-matched active-minus-placebo difference leaves
    # alpha * TRT + theta1 * CONC1 (placebo CONC1 = 0).
    QTcF <- cov_on_treatment_e0 * ON_TREATMENT + slope * CP_SOTICLESTAT_NGML
    QTcF ~ add(addSd)
  })
}
