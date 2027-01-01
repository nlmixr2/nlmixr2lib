Dvorak_2025_melphalan_agvhd_grade2to4 <- function() {
  description <- paste(
    "Relative-hazard exposure-response model for GRADE II-IV ACUTE GVHD by day 100 after",
    "alpha-beta T-cell depleted haploidentical hematopoietic cell transplant",
    "with melphalan-based conditioning in 85 children and young adults",
    "(Dvorak 2025). Univariate model: a model-predicted cumulative melphalan",
    "AUC (AUC_MELPHALAN_COURSE) above 6.8 mg*h/L carries a hazard ratio of",
    "4.76 against 6.8 mg*h/L or less. Fine-Gray competing-risk regression with relapse and death as competing events (Methods, Statistical Analysis), so the ratio is a subdistribution hazard ratio.",
    "The baseline hazard is not reported, so the model returns the RELATIVE",
    "hazard hr (and lhr = log(hr)) against a low-exposure patient.",
    "Algebraic and deterministic (no ODE state, no drug input, no IIV, no",
    "residual error). AUC_MELPHALAN_COURSE is the population-predicted",
    "cumulative AUC of the companion model modellib('Dvorak_2025_melphalan')."
  )
  reference <- paste(
    "Dvorak CC, Cho S, Cisneros GS, Higham CS, Chu J, Winestone LE,",
    "Temple WC, Kharbanda S, Shimano KA, Avagyan S, Pauerstein PT, Huang JN,",
    "Cheng G, Lalefar N, Aguayo-Hiraldo P, Keizer RJ, Pulsipher MA,",
    "Long-Boyle JR. High Melphalan Exposure Increases the Risk of",
    "Graft-Versus-Host Disease in Pediatric Patients Undergoing Alpha-Beta",
    "T-Cell Depleted Haploidentical Transplantation. Transplant Cell Ther.",
    "2025;31(6):384.e1-384.e15. doi:10.1016/j.jtct.2025.03.020.",
    "Hazard ratio from Supplementary Table 3a row 'Melphalan Predicted Exposure'; also Results, 'Acute Graft-Versus-Host Disease'.",
    sep = " "
  )
  vignette <- "Dvorak_2025_melphalan"
  units <- list(
    time = "n/a (semiparametric regression; the baseline hazard and hence the time scale are not reported; follow-up was measured from transplantation)",
    dosing = "n/a (exposure-response model; melphalan exposure enters as the AUC_MELPHALAN_COURSE covariate, not as a dose record)",
    concentration = "hr (hazard of grade II-IV acute GVHD relative to a patient with AUC_MELPHALAN_COURSE <= 6.8 mg*h/L, unitless); not a drug concentration"
  )

  covariateData <- list(
    AUC_MELPHALAN_COURSE = list(
      description = "Cumulative melphalan plasma AUC over the whole conditioning course (both daily doses), predicted from patient characteristics by the population PK model",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = "The paper's cAUC: a POPULATION prediction (no concentrations were measured in this cohort; Methods, 'Area-Under-the-Curve (AUC) Estimation') from modellib('Dvorak_2025_melphalan'), i.e. total course dose divided by the typical-value CL. Median 6.81 mg*h/L, range 4.4-8.88 (Supplementary Table 1). Enters only through the indicator AUC_MELPHALAN_COURSE > cauc_cut; 42 patients had 6.8 or less and 43 more than 6.8 (Table 1).",
      source_name = "cAUC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 85L,
    n_studies = 2L,
    n_events = 20L,
    age_range = "0.4-26.5 years (median 10.2)",
    sex_female_pct = 40,
    race_ethnicity = c(White_nonHispanic = 21.2, White_Hispanic = 48.2, Black = 9.4, Asian = 21.2),
    disease_state = "Hematologic malignancy (ALL 56.5%, AML/MDS 28.2%, other 15.3%) treated with alpha-beta T-cell depleted haploidentical HCT on trials ONC1401 (NCT02646839) and PBMT1902 (NCT04337515), December 2015 to June 2024",
    dose_range = "Melphalan 140 mg/m^2 total over 2 days on actual body weight (61.2%), on adjusted ideal body weight above 120% of ideal body weight (22.3%), or 2.33 mg/kg per dose under 2 years of age or 10 kg (16.5%); with fludarabine +/- clofarabine, thiotepa and rATG",
    regions = "United States (3 centres)",
    notes = "Acute GVHD of maximal grade II-IV by day 100, graded by standard criteria (Methods, Outcomes). Events 4/42 at 6.8 mg*h/L or less and 16/43 above. Cumulative incidence: overall 24.8% (15.4-34.2%); low exposure 10.1% (0.7-19.5%); high exposure 39.3% (24.2-54.4%) (Table 2). Patients with graft rejection were censored at rejection. Bivariate fits adding one other factor (Supplementary Tables 2b-5b, 9b) are robustness checks of this effect and are not encoded."
  )

  ini({
    # Dichotomy at the cohort median (6.81 mg*h/L; Results), stated as
    # <= 6.8 vs > 6.8 mg*h/L throughout the paper; chosen, not estimated.
    cauc_cut <- fixed(6.8); label("Cumulative melphalan AUC cut point above which exposure is high (mg*h/L)") # Table 1 and Table 2 column headers
    cov_auc_melphalan_course_high_haz <- log(4.76); label("Log hazard ratio for grade II-IV acute GVHD, cAUC > 6.8 vs <= 6.8 mg*h/L (unitless)") # Supplementary Table 3a row 'Melphalan Predicted Exposure'; also Results, 'Acute Graft-Versus-Host Disease': HR 4.76 (95% CI 1.59-14.25), P = 0.005
  })

  model({
    caucHigh <- (AUC_MELPHALAN_COURSE > cauc_cut)
    lhr <- cov_auc_melphalan_course_high_haz * caucHigh
    hr <- exp(lhr)
  })
}
