Niebecker_2019_afatinib_dose_reduction_other <- function() {
  description <- paste(
    "Study-stratified constant-hazard repeated time-to-event (RTTE) trial",
    "execution model for afatinib dose reductions due to adverse events other",
    "than diarrhea or rash/acne across six phase II/III studies (Studies A-F,",
    "n = 769; Niebecker 2019, Table S2 and Figure S1C). In clinical trial",
    "simulations, patients are at risk only while on active treatment, with",
    "fewer than two prior dose reductions and at least 7 days since any",
    "previous dose reduction; each reduction triggers a fixed 7-day",
    "off-treatment period. No random effects. Sister model files from the",
    "same paper: modellib('Niebecker_2019_afatinib'),",
    "modellib('Niebecker_2019_afatinib_dropout_progression'),",
    "modellib('Niebecker_2019_afatinib_dropout_other')."
  )
  reference <- paste(
    "Niebecker R, Maas H, Staab A, Freiwald M, Karlsson MO.",
    "Modeling Exposure-Driven Adverse Event Time Courses in Oncology",
    "Exemplified by Afatinib.",
    "CPT Pharmacometrics Syst Pharmacol. 2019;8(4):230-239.",
    "doi:10.1002/psp4.12384. PMCID: PMC6482278.",
    "Final parameter estimates from Table S2 (Supplement 6) and evaluation",
    "in Figure S1C (Supplement 1)."
  )
  vignette <- "Niebecker_2019_afatinib"
  paper_specific_parameters <- c(
    "lhaz_study_a",
    "lhaz_study_b",
    "lhaz_study_c",
    "lhaz_study_d",
    "lhaz_study_e",
    "lhaz_study_f"
  )
  units <- list(
    time = "day",
    dosing = "n/a (no dose events)",
    concentration = "n/a (the output sur is the survival probability against a dose reduction due to other AEs)"
  )

  compartmentData <- list(
    cumhaz = list(
      analyte = "cumulative hazard of dose reduction due to other AEs",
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
      notes = "Selects the Study A constant RTTE hazard rate (0.00254 1/day; Table S2).",
      source_name = "Study A"
    ),
    STUDY_AFATINIB_B = list(
      description = "Indicator for Study B (Lin 2012, HER2-positive metastatic breast cancer, n = 41)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Study D / LUX-Lung 1 when all five study indicators A, B, C, E, F are 0)",
      notes = "Selects the Study B constant RTTE hazard rate (0.00350 1/day; Table S2).",
      source_name = "Study B"
    ),
    STUDY_AFATINIB_C = list(
      description = "Indicator for Study C (Yang 2012, LUX-Lung 2, EGFR-mutation-positive NSCLC, n = 129)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Study D / LUX-Lung 1 when all five study indicators A, B, C, E, F are 0)",
      notes = "Selects the Study C constant RTTE hazard rate (0.000831 1/day; Table S2). Also used by Niebecker 2019 for external evaluation Study G (LUX-Lung 3).",
      source_name = "Study C"
    ),
    STUDY_AFATINIB_E = list(
      description = "Indicator for Study E (Seiwert 2014, recurrent/metastatic SCCHN, n = 97)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Study D / LUX-Lung 1 when all five study indicators A, B, C, E, F are 0)",
      notes = "Selects the Study E constant RTTE hazard rate (0.00194 1/day; Table S2).",
      source_name = "Study E"
    ),
    STUDY_AFATINIB_F = list(
      description = "Indicator for Study F (Katakami 2013, LUX-Lung 4, Japanese NSCLC, n = 62)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Study D / LUX-Lung 1 when all five study indicators A, B, C, E, F are 0)",
      notes = "Selects the Study F constant RTTE hazard rate (0.00219 1/day; Table S2).",
      source_name = "Study F"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 769L,
    n_studies = 6L,
    disease_state = "Advanced/metastatic solid tumors across Studies A-F (140 dose reductions due to other AEs, 30% of all dose reductions; Table 1).",
    dose_range = "Afatinib monotherapy starting at 50 mg (or 40 mg in amended Study C) oral once daily.",
    notes = paste(
      "Exact-likelihood repeated time-to-event model fitted in NONMEM 7.2/7.3",
      "on Studies A-F (Results 'Trial execution models'; Table S2). Off-treatment",
      "period after a dose reduction due to other AEs is fixed at 7 days."
    )
  )

  ini({
    lhaz_study_a <- log(0.00254);  label("Constant RTTE hazard rate for dose reductions due to other AEs in Study A (1/day)") # Table S2 Dose reductions due to other AE Study A = 0.00254 d^-1 (RSE 37.8%)
    lhaz_study_b <- log(0.00350);  label("Constant RTTE hazard rate for dose reductions due to other AEs in Study B (1/day)") # Table S2 Dose reductions due to other AE Study B = 0.00350 d^-1 (RSE 30.2%)
    lhaz_study_c <- log(0.000831); label("Constant RTTE hazard rate for dose reductions due to other AEs in Study C (1/day)") # Table S2 Dose reductions due to other AE Study C = 0.000831 d^-1 (RSE 16.4%)
    lhaz_study_d <- log(0.00122);  label("Constant RTTE hazard rate for dose reductions due to other AEs in Study D (1/day)") # Table S2 Dose reductions due to other AE Study D = 0.00122 d^-1 (RSE 13.5%)
    lhaz_study_e <- log(0.00194);  label("Constant RTTE hazard rate for dose reductions due to other AEs in Study E (1/day)") # Table S2 Dose reductions due to other AE Study E = 0.00194 d^-1 (RSE 24.3%)
    lhaz_study_f <- log(0.00219);  label("Constant RTTE hazard rate for dose reductions due to other AEs in Study F (1/day)") # Table S2 Dose reductions due to other AE Study F = 0.00219 d^-1 (RSE 26.7%)
  })

  model({
    study_d <- 1 - STUDY_AFATINIB_A - STUDY_AFATINIB_B - STUDY_AFATINIB_C -
      STUDY_AFATINIB_E - STUDY_AFATINIB_F
    hazard_other_reduction <- STUDY_AFATINIB_A * exp(lhaz_study_a) +
      STUDY_AFATINIB_B * exp(lhaz_study_b) +
      STUDY_AFATINIB_C * exp(lhaz_study_c) +
      study_d * exp(lhaz_study_d) +
      STUDY_AFATINIB_E * exp(lhaz_study_e) +
      STUDY_AFATINIB_F * exp(lhaz_study_f)

    cumhaz(0) <- 0
    d/dt(cumhaz) <- hazard_other_reduction
    sur <- exp(-cumhaz)
  })
}
