Niebecker_2019_afatinib_dropout_other <- function() {
  description <- paste(
    "Study-stratified constant-hazard time-to-event trial execution model for",
    "treatment discontinuation (dropout) due to reasons other than disease",
    "progression or diarrhea/rash AEs (protocol noncompliance, loss to",
    "follow-up, other AEs, or withdrawal of consent) in patients with solid",
    "tumors receiving oral afatinib monotherapy across six phase II/III",
    "studies (Studies A-F, n = 769; Niebecker 2019, Table S2 and Figure S1B).",
    "Studies A and B share a joint hazard rate because event counts in those",
    "two studies were low (1 and 5 events, respectively). No random effects.",
    "Sister model files from the same paper:",
    "modellib('Niebecker_2019_afatinib'),",
    "modellib('Niebecker_2019_afatinib_dropout_progression'),",
    "modellib('Niebecker_2019_afatinib_dose_reduction_other')."
  )
  reference <- paste(
    "Niebecker R, Maas H, Staab A, Freiwald M, Karlsson MO.",
    "Modeling Exposure-Driven Adverse Event Time Courses in Oncology",
    "Exemplified by Afatinib.",
    "CPT Pharmacometrics Syst Pharmacol. 2019;8(4):230-239.",
    "doi:10.1002/psp4.12384. PMCID: PMC6482278.",
    "Final parameter estimates from Table S2 (Supplement 6) and evaluation",
    "in Figure S1B (Supplement 1)."
  )
  vignette <- "Niebecker_2019_afatinib"
  paper_specific_parameters <- c(
    "lhaz_study_ab",
    "lhaz_study_c",
    "lhaz_study_d",
    "lhaz_study_e",
    "lhaz_study_f"
  )
  units <- list(
    time = "day",
    dosing = "n/a (no dose events)",
    concentration = "n/a (the output sur is the probability of not having dropped out for other reasons)"
  )

  compartmentData <- list(
    cumhaz = list(
      analyte = "cumulative hazard of dropout due to other reasons",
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
      notes = "Shares the joint Study A/B constant hazard rate (0.000868 1/day; Table S2).",
      source_name = "Study A"
    ),
    STUDY_AFATINIB_B = list(
      description = "Indicator for Study B (Lin 2012, HER2-positive metastatic breast cancer, n = 41)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Study D / LUX-Lung 1 when all five study indicators A, B, C, E, F are 0)",
      notes = "Shares the joint Study A/B constant hazard rate (0.000868 1/day; Table S2).",
      source_name = "Study B"
    ),
    STUDY_AFATINIB_C = list(
      description = "Indicator for Study C (Yang 2012, LUX-Lung 2, EGFR-mutation-positive NSCLC, n = 129)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Study D / LUX-Lung 1 when all five study indicators A, B, C, E, F are 0)",
      notes = "Selects the Study C constant hazard rate (0.000333 1/day; Table S2). Also used by Niebecker 2019 for external evaluation Study G (LUX-Lung 3).",
      source_name = "Study C"
    ),
    STUDY_AFATINIB_E = list(
      description = "Indicator for Study E (Seiwert 2014, recurrent/metastatic SCCHN, n = 97)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Study D / LUX-Lung 1 when all five study indicators A, B, C, E, F are 0)",
      notes = "Selects the Study E constant hazard rate (0.00367 1/day; Table S2).",
      source_name = "Study E"
    ),
    STUDY_AFATINIB_F = list(
      description = "Indicator for Study F (Katakami 2013, LUX-Lung 4, Japanese NSCLC, n = 62)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Study D / LUX-Lung 1 when all five study indicators A, B, C, E, F are 0)",
      notes = "Selects the Study F constant hazard rate (0.00102 1/day; Table S2).",
      source_name = "Study F"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 769L,
    n_studies = 6L,
    disease_state = "Advanced/metastatic solid tumors across Studies A-F (115 discontinuations for other reasons, 15%; Table 1).",
    dose_range = "Afatinib monotherapy starting at 50 mg (or 40 mg in amended Study C) oral once daily.",
    notes = "Exact-likelihood constant-hazard time-to-event model fitted in NONMEM 7.2/7.3 on Studies A-F (Results 'Trial execution models'; Table S2)."
  )

  ini({
    lhaz_study_ab <- log(0.000868); label("Joint constant hazard rate for dropout due to other reasons in Studies A and B (1/day)") # Table S2 Drop-out due to other reasons Study A/B = 0.000868 d^-1 (RSE 40.8%)
    lhaz_study_c  <- log(0.000333); label("Constant hazard rate for dropout due to other reasons in Study C (1/day)") # Table S2 Drop-out due to other reasons Study C = 0.000333 d^-1 (RSE 21.8%)
    lhaz_study_d  <- log(0.000824); label("Constant hazard rate for dropout due to other reasons in Study D (1/day)") # Table S2 Drop-out due to other reasons Study D = 0.000824 d^-1 (RSE 15.4%)
    lhaz_study_e  <- log(0.00367);  label("Constant hazard rate for dropout due to other reasons in Study E (1/day)") # Table S2 Drop-out due to other reasons Study E = 0.00367 d^-1 (RSE 16.7%)
    lhaz_study_f  <- log(0.00102);  label("Constant hazard rate for dropout due to other reasons in Study F (1/day)") # Table S2 Drop-out due to other reasons Study F = 0.00102 d^-1 (RSE 31.6%)
  })

  model({
    study_ab <- STUDY_AFATINIB_A + STUDY_AFATINIB_B
    study_d <- 1 - STUDY_AFATINIB_A - STUDY_AFATINIB_B - STUDY_AFATINIB_C -
      STUDY_AFATINIB_E - STUDY_AFATINIB_F
    hazard_other_dropout <- study_ab * exp(lhaz_study_ab) +
      STUDY_AFATINIB_C * exp(lhaz_study_c) +
      study_d * exp(lhaz_study_d) +
      STUDY_AFATINIB_E * exp(lhaz_study_e) +
      STUDY_AFATINIB_F * exp(lhaz_study_f)

    cumhaz(0) <- 0
    d/dt(cumhaz) <- hazard_other_dropout
    sur <- exp(-cumhaz)
  })
}
