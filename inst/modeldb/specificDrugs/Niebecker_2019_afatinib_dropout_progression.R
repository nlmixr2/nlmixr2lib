Niebecker_2019_afatinib_dropout_progression <- function() {
  description <- paste(
    "Study-stratified step-hazard time-to-event trial execution model for",
    "treatment discontinuation (dropout) due to disease progression in",
    "patients with solid tumors receiving oral afatinib monotherapy across",
    "six phase II/III clinical studies (Studies A-F, n = 769; Niebecker 2019,",
    "Table S2 and Figure S1A). Each study has its own constant hazard rate",
    "(0.00167 to 0.0154 1/day after day 28), reduced by 76.4% during the",
    "initial 28 days of treatment. No random effects and no drug-exposure",
    "covariate. Sister model files from the same paper:",
    "modellib('Niebecker_2019_afatinib'),",
    "modellib('Niebecker_2019_afatinib_dropout_other'),",
    "modellib('Niebecker_2019_afatinib_dose_reduction_other')."
  )
  reference <- paste(
    "Niebecker R, Maas H, Staab A, Freiwald M, Karlsson MO.",
    "Modeling Exposure-Driven Adverse Event Time Courses in Oncology",
    "Exemplified by Afatinib.",
    "CPT Pharmacometrics Syst Pharmacol. 2019;8(4):230-239.",
    "doi:10.1002/psp4.12384. PMCID: PMC6482278.",
    "Final parameter estimates from Table S2 (Supplement 6) and evaluation",
    "in Figure S1A (Supplement 1)."
  )
  vignette <- "Niebecker_2019_afatinib"
  paper_specific_parameters <- c(
    "lhaz_study_a",
    "lhaz_study_b",
    "lhaz_study_c",
    "lhaz_study_d",
    "lhaz_study_e",
    "lhaz_study_f",
    "f_early_progression"
  )
  units <- list(
    time = "day",
    dosing = "n/a (no dose events)",
    concentration = "n/a (the output sur is the probability of not having dropped out due to progression)"
  )

  compartmentData <- list(
    cumhaz = list(
      analyte = "cumulative hazard of dropout due to disease progression",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    STUDY_AFATINIB_A = list(
      description = "Indicator for Study A (Schuler 2012, HER2-negative metastatic breast cancer, n = 50)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Study D / LUX-Lung 1 when all five study indicators A, B, C, E, F are 0)",
      notes = "Selects the Study A progression-dropout hazard (0.0154 1/day after day 28; Table S2).",
      source_name = "Study A"
    ),
    STUDY_AFATINIB_B = list(
      description = "Indicator for Study B (Lin 2012, HER2-positive metastatic breast cancer, n = 41)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Study D / LUX-Lung 1 when all five study indicators A, B, C, E, F are 0)",
      notes = "Selects the Study B progression-dropout hazard (0.00945 1/day after day 28; Table S2).",
      source_name = "Study B"
    ),
    STUDY_AFATINIB_C = list(
      description = "Indicator for Study C (Yang 2012, LUX-Lung 2, EGFR-mutation-positive NSCLC, n = 129)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Study D / LUX-Lung 1 when all five study indicators A, B, C, E, F are 0)",
      notes = "Selects the Study C progression-dropout hazard (0.00167 1/day after day 28; Table S2). Also used by Niebecker 2019 as the proxy for external evaluation Study G (LUX-Lung 3).",
      source_name = "Study C"
    ),
    STUDY_AFATINIB_E = list(
      description = "Indicator for Study E (Seiwert 2014, recurrent/metastatic SCCHN, n = 97)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Study D / LUX-Lung 1 when all five study indicators A, B, C, E, F are 0)",
      notes = "Selects the Study E progression-dropout hazard (0.00695 1/day after day 28; Table S2).",
      source_name = "Study E"
    ),
    STUDY_AFATINIB_F = list(
      description = "Indicator for Study F (Katakami 2013, LUX-Lung 4, Japanese NSCLC, n = 62)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Study D / LUX-Lung 1 when all five study indicators A, B, C, E, F are 0)",
      notes = "Selects the Study F progression-dropout hazard (0.00518 1/day after day 28; Table S2).",
      source_name = "Study F"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 769L,
    n_studies = 6L,
    disease_state = "Advanced/metastatic solid tumors across Studies A-F (583 discontinuations due to disease progression, 76%; Table 1).",
    dose_range = "Afatinib monotherapy starting at 50 mg (or 40 mg in amended Study C) oral once daily.",
    notes = "Exact-likelihood time-to-event model fitted in NONMEM 7.2/7.3 on Studies A-F (Methods and Results 'Trial execution models'; Table S2)."
  )

  ini({
    lhaz_study_a <- log(0.0154);  label("Progression dropout hazard rate after day 28 in Study A (1/day)") # Table S2 Drop-out due to progression Study A = 0.0154 d^-1 (RSE 18.1%)
    lhaz_study_b <- log(0.00945); label("Progression dropout hazard rate after day 28 in Study B (1/day)") # Table S2 Drop-out due to progression Study B = 0.00945 d^-1 (RSE 18.3%)
    lhaz_study_c <- log(0.00167); label("Progression dropout hazard rate after day 28 in Study C (1/day)") # Table S2 Drop-out due to progression Study C = 0.00167 d^-1 (RSE 9.95%)
    lhaz_study_d <- log(0.00751); label("Progression dropout hazard rate after day 28 in Study D (1/day)") # Table S2 Drop-out due to progression Study D = 0.00751 d^-1 (RSE 5.67%)
    lhaz_study_e <- log(0.00695); label("Progression dropout hazard rate after day 28 in Study E (1/day)") # Table S2 Drop-out due to progression Study E = 0.00695 d^-1 (RSE 13.6%)
    lhaz_study_f <- log(0.00518); label("Progression dropout hazard rate after day 28 in Study F (1/day)") # Table S2 Drop-out due to progression Study F = 0.00518 d^-1 (RSE 15.1%)
    f_early_progression <- -0.764; label("Fractional change in progression dropout hazard during initial 28 days of treatment (fraction)") # Table S2 Other covariates = -76.4% (RSE 5.56%)
  })

  model({
    study_d <- 1 - STUDY_AFATINIB_A - STUDY_AFATINIB_B - STUDY_AFATINIB_C -
      STUDY_AFATINIB_E - STUDY_AFATINIB_F
    haz_base <- STUDY_AFATINIB_A * exp(lhaz_study_a) +
      STUDY_AFATINIB_B * exp(lhaz_study_b) +
      STUDY_AFATINIB_C * exp(lhaz_study_c) +
      study_d * exp(lhaz_study_d) +
      STUDY_AFATINIB_E * exp(lhaz_study_e) +
      STUDY_AFATINIB_F * exp(lhaz_study_f)

    early_scale <- 1
    if (time <= 28) {
      early_scale <- 1 + f_early_progression
    }
    hazard_progression <- haz_base * early_scale

    cumhaz(0) <- 0
    d/dt(cumhaz) <- hazard_progression
    sur <- exp(-cumhaz)
  })
}
