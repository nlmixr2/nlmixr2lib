Briggs_2021_ozanimod_QTcP_CC1084037 <- function() {
  description <- paste(
    "Concentration-QTc (C-QTc) Emax model relating the absolute",
    "population-corrected QT interval (QTcP, ms) to the plasma",
    "concentration of CC1084037, a major active metabolite of ozanimod,",
    "in healthy adults on a 30-day ozanimod titration (0.23 to 1.84 mg",
    "once daily) or placebo. This single-analyte model had the lowest AIC",
    "of the three the paper fitted and is one of the two (with the",
    "CC112273 model) the authors used for their DeltaDeltaQTcP",
    "predictions. QTcP = rbase * exp(etalrbase) + cov_sexf_rbase * SEXF +",
    "(emax + etaemax) * C / (ec50 + C), with additive IIV on Emax and",
    "combined additive + proportional residual error. PD-only model: the",
    "CC1084037 plasma concentration (pmol/L) is supplied as a",
    "time-varying covariate; placebo records carry 0. Companion files:",
    "Briggs_2021_ozanimod_QTcP_CC112273.R and",
    "Briggs_2021_ozanimod_QTcP_parent.R.",
    sep = " "
  )

  reference <- paste(
    "Briggs E, Chapel S, Zhang P, Palmisano M, Tran JQ.",
    "Concentration-QTc Modeling of Ozanimod's Major Active Metabolites in",
    "Adult Healthy Subjects. CPT Pharmacometrics Syst Pharmacol.",
    "2021;10(2):119-126. doi:10.1002/psp4.12580.",
    "Parameter values from Table 1 (CC1084037 column).",
    sep = " "
  )

  vignette <- "Briggs_2021_ozanimod"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external CC1084037 plasma-concentration covariate)",
    concentration = "(observation QTcP is the ABSOLUTE population-corrected QT interval in ms; the driving covariate CP_OZANIMOD_CC1084037_PM is in pmol/L)"
  )

  covariateData <- list(
    SEXF = list(
      description = "Biological sex indicator: 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Briggs 2021 Methods 'C-QTc model development' define theta_S as",
        "'the mean QTc difference for women (sex = 1) relative to men",
        "(sex = 0)', so the source coding equals SEXF and the coefficient",
        "carries over with its printed sign."
      ),
      source_name = "Sex"
    ),
    CP_OZANIMOD_CC1084037_PM = list(
      description = "Instantaneous total plasma concentration of the ozanimod active metabolite CC1084037 at the time of each ECG, supplied as a time-varying covariate.",
      units = "pmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The ECGs were extracted from Holter recordings just before each",
        "PK sample (Briggs 2021 Methods 'Electrocardiogram and",
        "pharmacokinetic collections'), so each QTcP is paired with a",
        "measured concentration. Placebo records carry 0. EC50 is reported",
        "in pmol/L (Table 1), so no in-model unit conversion is applied.",
        "Anticipated mean Cmax,ss after ozanimod 0.92 mg once daily in",
        "patients with MS: 3747 pmol/L (Briggs 2021 Results)."
      ),
      source_name = "CC1084037 concentration (paper notation C_ij)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 54L,
    n_studies = 1L,
    n_observations = 2881L,
    age_range = NA_character_,
    weight_range = NA_character_,
    sex_female_pct = 42.6,
    race_ethnicity = "White 50%, Black 40.7%, Asian 1.9%, other 7.4%",
    disease_state = "Healthy adult volunteers",
    dose_range = paste(
      "Ozanimod 0.23 mg once daily on days 1-4, 0.46 mg on days 5-7,",
      "0.92 mg on days 8-10 and 1.84 mg on days 11-30 (n = 28), or placebo",
      "for 30 days (n = 26). Holter ECGs at 0, 1, 2, 4, 6, 8, 10, 12, 14, 16",
      "and 24 h after dosing on days -1, 1, 5, 8 and 28."
    ),
    regions = NA_character_,
    notes = paste(
      "Randomized, double-blind, placebo-controlled multiple-dose phase I",
      "study; 54 subjects (31 men, 23 women) with 2881 ECG measurements",
      "(Briggs 2021 Results). QTcP = QT / (RR / 1000)^gamma with gamma",
      "estimated from drug-free ECGs (placebo and day -1). Fitted with",
      "NONMEM 7.3 FOCE-I."
    )
  )

  ini({
    lrbase <- log(394)
    label("Typical baseline QTcP for a man (ms)") # Table 1 CC1084037 'Baseline, msec' = 394 (SE 2.38)
    cov_sexf_rbase <- 22.4
    label("Additive effect of female sex on the baseline QTcP (ms)") # Table 1 CC1084037 'Sex, msec' = 22.4 (SE 3.40)
    emax <- 1.39
    label("Maximum CC1084037-related increase in QTcP (ms)") # Table 1 CC1084037 'Emax, msec' = 1.39 (SE 1.28)
    lec50 <- log(57.4)
    label("CC1084037 concentration giving half the maximum QTcP increase (pmol/L)") # Table 1 CC1084037 'EC50, pmol/L' = 57.4 (SE 40.6)

    etalrbase ~ 0.001 # Table 1 CC1084037 'IIV on baseline, omega2' = 0.001 (SE 0.000161); exponential
    etaemax ~ 36.1 # Table 1 CC1084037 'IIV on Emax, omega2' = 36.1 (SE 13.1); additive, ms^2

    propSd <- 0.0182
    label("Proportional residual error SD (fraction)") # Table 1 CC1084037 'RV-proportional, unitless' = -0.0182 (SE 0.0051); printed sign dropped because the theta enters squared
    addSd <- 1.63
    label("Additive residual error SD (ms)") # Table 1 CC1084037 'RV-additive, msec' = 1.63 (SE 9.44)
  })

  model({
    ec50 <- exp(lec50)
    rbase <- exp(lrbase + etalrbase) + cov_sexf_rbase * SEXF
    emax_i <- emax + etaemax
    QTcP <- rbase + emax_i * CP_OZANIMOD_CC1084037_PM / (ec50 + CP_OZANIMOD_CC1084037_PM)
    QTcP ~ add(addSd) + prop(propSd) + combined2()
  })
}
