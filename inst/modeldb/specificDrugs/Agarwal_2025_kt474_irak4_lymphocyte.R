Agarwal_2025_kt474_irak4_lymphocyte <- function() {
  description <- paste(
    "Direct inhibitory Emax concentration-effect model relating the",
    "time-matched plasma concentration of KT-474 (an oral heterobifunctional",
    "IRAK4 degrader) to the percent change from baseline in IRAK4 protein in",
    "lymphocytes (flow cytometry) in healthy",
    "adults after single (25-1600 mg) and multiple (25-200 mg QD, 200 mg BIW)",
    "oral doses (Agarwal 2025). Naive-pooled Phoenix WinNonlin fit of",
    "E = E0 * (1 - C / (C + IC50)) on the percent-of-baseline IRAK4 scale",
    "(full inhibition, no Hill coefficient); IC50 = 1.41 ng/mL as printed, E0",
    "back-calculated from the printed IC50 and IC80 (4.6 ng/mL). No PK layer",
    "and no ODE: the plasma concentration is supplied as the CP_KT474_NGML",
    "data column. No IIV or residual error was reported. PBMC and monocyte fits: Agarwal_2025_kt474_irak4_pbmc and",
    "Agarwal_2025_kt474_irak4_monocyte."
  )
  reference <- "Agarwal S, McDonald AA, Campbell V, Chen D, Davis J, Rong H, Mishkin A, Slavin A, Gollerkeri A, Gollob JA. Pharmacokinetics and Pharmacodynamics of KT-474, a Novel Selective Interleukin-1 Receptor-Associated Kinase 4 (IRAK4) Degrader, in Healthy Adults. Clin Transl Sci. 2025;18(3):e70181. doi:10.1111/cts.70181"
  vignette <- "Agarwal_2025_kt474"
  units <- list(
    time = "h (no time dependence; the effect is direct)",
    dosing = "n/a (no dose events; exposure enters as the CP_KT474_NGML covariate column)",
    concentration = "irak4_lymphocytecfb (percent change from baseline in lymphocyte IRAK4, %)"
  )

  covariateData <- list(
    CP_KT474_NGML = list(
      description = "Plasma KT-474 concentration time-matched to the IRAK4 sample. Supplied as data: this model has no PK layer.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Observed plasma KT-474 (LC-MS/MS, LLOQ 0.150 ng/mL) in the source fit (Agarwal 2025 Methods 'Plasma and Urine PK' and 'Statistical and PK-PD Analysis'). Set to 0 for placebo and pre-dose records. Agarwal 2025 publishes non-compartmental PK only, so the user supplies observed or externally predicted concentrations.",
      source_name = "Plasma Concentration"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 132L,
    n_studies = 1L,
    age_range = "adults (median 38.5 years in Part A, 38.0 years in Part B)",
    bmi_range = "median 26.1 kg/m^2 (Part A), 26.7 kg/m^2 (Part B)",
    sex_female_pct = 40.9,
    race_ethnicity = "75% Hispanic/Latino in both parts",
    disease_state = "healthy adults",
    dose_range = "Part A: single oral 25, 75, 150, 300, 600, 1000 or 1600 mg fasted, 600 mg after a high-fat meal, 50 mg after a moderate-fat meal; Part B: 25, 50, 100 or 200 mg once daily for 14 days, or 200 mg twice weekly (days 1, 4, 8, 11, 15), fasted",
    regions = "not stated (single phase 1 unit, NCT04772885; US sponsor and US central laboratory)",
    notes = "Agarwal 2025 Results 'Subject Characteristics': 132 subjects dosed (72 in Part A, 40 female; 60 in Part B, 14 female), 101 received KT-474 and 31 placebo. The PD population was all treated subjects (N = 132). The PK-PD analysis set (paired concentration and IRAK4 records) is not tabulated; Figure 6 shows several hundred pooled points. Sex percentage is pooled over both parts (54 of 132)."
  )

  paper_specific_compartments <- c("irak4_lymphocytecfb")

  ini({
    # IC50 is printed (Results 'PK-PD Relationship for IRAK4 Degradation in
    # Blood'); E0 is not. Under the printed equation the concentration that
    # leaves 20% of baseline IRAK4 (an 80% reduction from baseline) is
    # IC80 = IC50 * (E0 / 20 - 1), so E0 = 20 * (IC80 / IC50 + 1).
    lic50 <- log(1.41)
    label("Plasma KT-474 concentration producing half of the maximal IRAK4 reduction in lymphocytes, IC50 (ng/mL)") # Results 'PK-PD Relationship': IC50 = 1.41 ng/mL in lymphocytes
    e0 <- 85.24823
    label("Model-predicted lymphocyte IRAK4 at zero KT-474 concentration as a percent of baseline, E0 (%)") # back-calculated: 20 * (4.6 / 1.41 + 1) = 85.24823 from the printed IC80 = 4.6 ng/mL (Results; Figure 6) and IC50 = 1.41 ng/mL

    # Residual variability is not reported (naive-pooled WinNonlin fit);
    # encoded as zero so the model returns the typical-value curve.
    addSd <- fixed(0)
    label("Additive residual SD on the lymphocyte IRAK4 percent change from baseline; not reported in the source (%)") # not reported in Agarwal 2025
  })

  model({
    ic50 <- exp(lic50)
    # Agarwal 2025 Methods equation: E = E0 * (1 - C / (C + IC50)), with E the
    # IRAK4 level as percent of baseline; Figure 6 plots E - 100.
    irak4_lymphocyte_pct <- e0 * (1 - CP_KT474_NGML / (CP_KT474_NGML + ic50))
    irak4_lymphocytecfb <- irak4_lymphocyte_pct - 100

    irak4_lymphocytecfb ~ add(addSd)
  })
}
