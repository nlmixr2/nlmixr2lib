Cerou_2026_tusamitamab_dmae <- function() {
  description <- "Exposure-safety model for dose-modifying adverse events (DMAE) of tusamitamab ravtansine (SAR408701, anti-CEACAM5 antibody-drug conjugate) in adults with advanced solid tumours (Cerou 2026, Phase I, N = 254). Corneal and non-corneal DMAEs each follow an exponential repeated-time-to-event hazard; the corneal hazard rises with the current-cycle ADC Cmax and falls with age, the non-corneal hazard rises with normalized AST and BMI. Each event's grade (<= 2 vs 3) follows a constant logistic model and its duration until resolution a log-normal model."
  reference <- paste(
    "Cerou M, Veyrat-Follet C, Fliscounakis-Huynh S, Pouzin C, Fagniez N,",
    "Mihaljevic F, Chadjaa M, Comets E, Thai HT. Novel Drug-Disease Modeling",
    "Framework for Oncology Benefit-Risk Evaluation: Application to",
    "Tusamitamab Ravtansine. CPT Pharmacometrics Syst Pharmacol.",
    "2026;15(2):e70190. doi:10.1002/psp4.70190.",
    sep = " "
  )
  vignette <- "Cerou_2026_tusamitamab"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events; exposure enters through the CMAX covariate)",
    concentration = "CMAX in uM; hazards in 1/day; durations in day"
  )

  # Two RTTE hazard accumulators; each integrates its instantaneous hazard so
  # that the increment over an interval is the expected number of events.
  paper_specific_compartments <- c("cumhaz_corneal", "cumhaz_noncorneal")
  paper_specific_parameters <- c(
    "ldur_corneal",
    "ldur_noncorneal",
    "lhaz_corneal",
    "lhaz_noncorneal",
    "logitprob_corneal_grade_le2",
    "logitprob_noncorneal_grade_le2"
  )

  compartmentData <- list(
    cumhaz_corneal = list(
      analyte = "Cumulative hazard (expected number) of corneal dose-modifying adverse events",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    cumhaz_noncorneal = list(
      analyte = "Cumulative hazard (expected number) of non-corneal dose-modifying adverse events",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CMAX = list(
      description = "Model-predicted maximum conjugated-ADC plasma concentration of tusamitamab ravtansine over the CURRENT dosing interval (from the current to the next administration), as a time-varying step function updated at each dose. Drives the corneal DMAE hazard.",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "TOTAL conjugated ADC (DAR >= 1). Individual empirical-Bayes predictions from the Pouzin 2022 semi-mechanistic population PK model (modellib('Pouzin_2022_tusamitamab')), updated at each administration and held constant until the next (Cerou 2026 Results 'Pop-PK' and Appendix S1 'PK exposure parameter computation'). The concentration unit is not printed; uM (umol/L, MW 150,000 g/mol) is the unit of the ADC exposure the authors' joint-model code computes ('CM_ADC = C_ADC/MW_ADC*1000') and the only unit that gives a plausible hazard with the 7.6 coefficient. Set to 0 before the first dose.",
      source_name = "Cmax_ADC"
    ),
    AGE = list(
      description = "Age at baseline. Covariate on the corneal DMAE hazard, log-transformed and centred on 62 years.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Cerou 2026 Table 3 'beta logtAGE = -2.27'; Table 3 footnote median AGE 62; Data S2 'logtAGE = log(AGE/62)'.",
      source_name = "AGE"
    ),
    ASTR = list(
      description = "Baseline serum aspartate aminotransferase divided by the laboratory upper limit of normal. Covariate on the non-corneal DMAE hazard, log-transformed and centred on 0.64.",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = "Cerou 2026 Table 3 'beta logtASTN = 0.88'; Table 3 footnote median ASTN 0.64; Data S2 'logtASTN = log(ASTN/0.64)'.",
      source_name = "ASTN"
    ),
    BMI = list(
      description = "Baseline body mass index. Covariate on the non-corneal DMAE hazard, log-transformed and centred on 24.102 kg/m^2.",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Cerou 2026 Table 3 'beta logtBMI = 2.61' (non-corneal); Table 3 footnote median BMI 24.102; Data S2 'logtBMI = log(BMI/24.102)'.",
      source_name = "BMI"
    )
  )

  population <- list(
    n_subjects = 254,
    n_studies = 1,
    age_range = "31-91 years (median 62)",
    weight_range = "not reported; body mass index 14.6-40.8 kg/m^2 (median 24.1)",
    sex_female_pct = 38.6,
    race_ethnicity = "82.3% Caucasian, 17.7% Asian",
    disease_state = "Advanced solid tumours expressing CEACAM5: non-squamous NSCLC (high or moderate CEACAM5), colorectal, gastric and small-cell lung cancer, plus a mixed-tumour dose-escalation phase.",
    dose_range = "5-190 mg/m^2 IV: 5-150 mg/m^2 Q2W, 120-190 mg/m^2 Q3W, a 120-170 mg/m^2 loading dose then 100 mg/m^2 Q2W, and 100 mg/m^2 Q2W in the expansion cohorts.",
    regions = "Multinational (TED13751 / NCT02187848).",
    notes = "Cerou 2026 Tables 1-2 and Table S1. Corneal DMAEs (mostly keratopathy) occurred in 21.7% and non-corneal DMAEs (asthenia, nausea, appetite loss) in 20.9% of patients; 7.4% of cycles had a dose modification."
  )

  ini({
    lhaz_corneal <- log(0.00006); label("Baseline corneal DMAE hazard at zero exposure (1/day)") # Cerou 2026 Table 3 safety model: corneal Rate = 0.00006 day-1 (RSE 37.43%)
    cov_cmax_haz_corneal <- 7.6; label("Log-hazard increase per uM of current-cycle ADC Cmax, corneal DMAE (1/uM)") # Cerou 2026 Table 3: corneal beta link_AE:Cmax = 7.6 (RSE 8.41%)
    cov_age_haz_corneal <- -2.27; label("Power exponent of age on the corneal DMAE hazard (unitless)") # Cerou 2026 Table 3: corneal beta logtAGE = -2.27 (RSE 33.01%)
    logitprob_corneal_grade_le2 <- 2.23; label("Logit of the probability that a corneal DMAE is grade 2 or lower (unitless)") # Cerou 2026 Table 3: corneal Logit(p <= 2) = 2.23 (RSE 23.53%)
    ldur_corneal <- log(15.29); label("Typical corneal DMAE duration until resolution (day)") # Cerou 2026 Table 3: corneal Duration = 15.29 day (RSE 5.43%)

    lhaz_noncorneal <- log(0.0017); label("Baseline non-corneal DMAE hazard (1/day)") # Cerou 2026 Table 3 safety model: non-corneal Rate = 0.0017 day-1 (RSE 18.23%)
    cov_astr_haz_noncorneal <- 0.88; label("Power exponent of normalized AST on the non-corneal DMAE hazard (unitless)") # Cerou 2026 Table 3: non-corneal beta logtASTN = 0.88 (RSE 28.18%)
    cov_bmi_haz_noncorneal <- 2.61; label("Power exponent of BMI on the non-corneal DMAE hazard (unitless)") # Cerou 2026 Table 3: non-corneal beta logtBMI = 2.61 (RSE 27.42%)
    logitprob_noncorneal_grade_le2 <- 1.74; label("Logit of the probability that a non-corneal DMAE is grade 2 or lower (unitless)") # Cerou 2026 Table 3: non-corneal Logit(p <= 2) = 1.74 (RSE 18.05%)
    ldur_noncorneal <- log(13.31); label("Typical non-corneal DMAE duration until resolution (day)") # Cerou 2026 Table 3: non-corneal Duration = 13.31 day (RSE 6.84%)

    # Random-effect SDs from Table 3, entered as variances (SD^2). The logit
    # random effect is additive on the logit scale (Data S2 'distribution=normal').
    etalhaz_corneal ~ 0.7396 # Cerou 2026 Table 3: corneal omega h = 0.86 (RSE 22.36%)
    etalogitprob_corneal_grade_le2 ~ 6.0025 # Cerou 2026 Table 3: corneal omega Logit(p <= 2) = 2.45 (RSE 21.92%)
    etaldur_corneal ~ 0.0729 # Cerou 2026 Table 3: corneal omega duration = 0.27 (RSE 35.9%)
    etalhaz_noncorneal ~ 0.4225 # Cerou 2026 Table 3: non-corneal omega h = 0.65 (RSE 23.87%)

    # Durations are log-normally distributed with a constant error on the log
    # scale (Data S2 'distribution=logNormal ... errorModel=constant').
    expSd_dur_corneal <- 0.39; label("Residual SD of log corneal DMAE duration (unitless)") # Cerou 2026 Table 3: corneal Additive = 0.39 (RSE 11.62%)
    expSd_dur_noncorneal <- 0.62; label("Residual SD of log non-corneal DMAE duration (unitless)") # Cerou 2026 Table 3: non-corneal Additive = 0.62 (RSE 7.86%)
  })

  model({
    # Exponential (Weibull shape fixed to 1) hazards; Table 3 'h (-) 1 (fixed)'
    # is the typical value of the individual hazard multiplier h_iiv.
    haz_corneal <- exp(lhaz_corneal + etalhaz_corneal +
      cov_age_haz_corneal * log(AGE / 62) +
      cov_cmax_haz_corneal * CMAX)
    haz_noncorneal <- exp(lhaz_noncorneal + etalhaz_noncorneal +
      cov_astr_haz_noncorneal * log(ASTR / 0.64) +
      cov_bmi_haz_noncorneal * log(BMI / 24.102))

    # Expected cumulative number of events since the first dose (t = 0).
    d/dt(cumhaz_corneal) <- haz_corneal
    d/dt(cumhaz_noncorneal) <- haz_noncorneal
    cumhaz_corneal(0) <- 0
    cumhaz_noncorneal(0) <- 0

    # Grade model: categories {<= 2, 3}; logit(P(grade <= 2)) is constant.
    prob_corneal_grade_le2 <- expit(logitprob_corneal_grade_le2 + etalogitprob_corneal_grade_le2)
    prob_noncorneal_grade_le2 <- expit(logitprob_noncorneal_grade_le2)

    # Duration until resolution of each event.
    dur_corneal <- exp(ldur_corneal + etaldur_corneal)
    dur_noncorneal <- exp(ldur_noncorneal)

    dur_corneal ~ lnorm(expSd_dur_corneal)
    dur_noncorneal ~ lnorm(expSd_dur_noncorneal)
  })
}
