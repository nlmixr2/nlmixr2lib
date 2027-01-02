Nassar_2023_paclitaxel_os <- function() {
  description <- paste(
    "Landmark Weibull time-to-event model of overall survival (OS) in",
    "paclitaxel/platinum-treated advanced non-small-cell lung cancer",
    "(CEPAC-TDM biomarker substudy, 235 patients alive at the start of",
    "cycle 3, day 42). Hazard h(t) = lambda * alpha * (lambda * t)^(alpha -",
    "1) * CRPc3^E1 * |CRPc3 - CRPc2|^E2 * BLTS^E3 * (1 + E4 * liver",
    "lesions), uncentered power effects with BLTS in cm, where CRPc3 and",
    "CRPc2 are the CRP concentrations at day 1 of cycles 3 and 2 predicted",
    "by the coupled tumor dynamics-CRP model (Nassar_2023_paclitaxel_crp).",
    "Time is since the first paclitaxel dose; the hazard is zero before the",
    "day-42 landmark, so the survival output is conditional on being alive",
    "at day 42. Closed-form survival; no interindividual variability."
  )
  reference <- paste(
    "Nassar YM, Ojara FW, Perez-Pitarch A, Geiger K, Huisinga W, Hartung N,",
    "Michelet R, Holdenrieder S, Joerger M, Kloft C. C-Reactive Protein as an",
    "Early Predictor of Efficacy in Advanced Non-Small-Cell Lung Cancer",
    "Patients: A Tumor Dynamics-Biomarker Modeling Framework. Cancers (Basel).",
    "2023;15(22):5429. doi:10.3390/cancers15225429"
  )
  vignette <- "Nassar_2023_paclitaxel_crp_nsclc"
  units <- list(
    time = "h",
    dosing = "none (prognostic survival model; no drug input)",
    concentration = "mg/L (CRP covariates)"
  )

  covariateData <- list(
    CRP_DAY42 = list(
      description = "Model-predicted serum C-reactive protein concentration on day 42 after the first dose (day 1 of treatment cycle 3, the landmark time).",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Per-subject, time-fixed. The paper's CRPcycle3 (Table 1), the individual prediction of the coupled tumor dynamics-CRP model (Nassar_2023_paclitaxel_crp) at day 42. Power effect on the hazard, CRP_DAY42^0.781, uncentered. 5th / 95th percentiles 1.40 / 80.7 mg/L in the OS cohort (Figure 5c). Must be positive.",
      source_name = "CRPcycle3"
    ),
    CRP_CHANGE_DAY21_DAY42 = list(
      description = "Change in model-predicted serum C-reactive protein from day 21 to day 42 after the first dose: CRP(day 42) - CRP(day 21). Negative values are a fall in CRP.",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Per-subject, time-fixed. The paper's CRPcycle3-2 (Table 1). Power effect on the hazard, |CRP_CHANGE_DAY21_DAY42|^-0.392, uncentered; every reported percentile is negative (5th / 95th: -7.56 / -0.114 mg/L, Figure 5c), so the magnitude of the change is used. Must be nonzero.",
      source_name = "CRPcycle3-2"
    ),
    TUMSZ = list(
      description = "Observed baseline tumor size: sum of the longest diameters of up to five RECIST 1.1 target lesions.",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = "Per-subject, time-fixed. The paper's BLTS, in cm; the model divides TUMSZ by 10 so the uncentered power effect (BLTS in cm)^0.491 applies unchanged (the cm reading reproduces the paper's Figure 5c medians). 5th / 95th percentiles 2.34 / 16.9 cm (Figure 5c).",
      source_name = "BLTS"
    ),
    LMET = list(
      description = "Liver lesions at baseline: 1 = present, 0 = absent.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no liver lesions)",
      notes = "Per-subject, baseline. Fractional-change effect on the hazard, (1 + 1.02 * LMET). 51 of 258 patients (19.8%) had liver lesions (Table S2).",
      source_name = "liver lesions"
    )
  )

  covariatesDataExcluded <- list(
    CRP = list(
      description = "Observed baseline CRP (BLCRP) and the other CRP-derived metrics of Table 1.",
      units = "mg/L",
      type = "continuous",
      notes = "Tested in the stepwise search; not retained."
    ),
    NLR = list(
      description = "Neutrophil-to-lymphocyte ratio metrics at cycles 1 and 2 (Table 1).",
      units = "(ratio)",
      type = "continuous",
      notes = "Tested; not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 235L,
    n_studies = 1L,
    age_range = "41-78 years (median 64.0) (Table S2, 258-patient CRP substudy)",
    weight_range = "42.0-135 kg (median 74.0) (Table S2)",
    sex_female_pct = 35.3,
    race_ethnicity = "Not reported.",
    disease_state = "Newly diagnosed advanced (stage IIIB/IV) non-small-cell lung cancer, first-line paclitaxel plus carboplatin or cisplatin every 3 weeks for up to six cycles; alive at the start of cycle 3.",
    dose_range = "Paclitaxel 3-h IV infusion q3w, 200 mg/m^2 (BSA-guided arm) or PK- and neutropenia-guided doses (PK-guided arm).",
    regions = "Switzerland and Germany (CEPAC-TDM).",
    notes = "235 of the 257 patients with CRP data were alive at day 42 (landmark); observed median OS 11.1 months. Demographics (Table S2) are for the full 258-patient substudy. Both arms pooled."
  )

  ini({
    lhaz_rate <- log(1.6e-5); label("Weibull hazard scale lambda (1/h)") # Table 4: lambda = 1.6e-5 1/h (RSE 25.7%)
    lhaz_shape <- log(1.68); label("Weibull hazard shape alpha (unitless)") # Table 4: alpha = 1.68 (RSE 5.30%)
    cov_crpday42_haz <- 0.781; label("Power exponent of CRP at day 42 on the hazard (unitless)") # Table 4: CRPcycle3 = 0.781 (RSE 12.8%), power
    cov_crpchange_haz <- -0.392; label("Power exponent of the CRP change from day 21 to day 42 on the hazard (unitless)") # Table 4: CRPcycle3-2 = -0.392 (RSE 24.9%), power
    cov_tumsz_haz <- 0.491; label("Power exponent of baseline tumor size (cm) on the hazard (unitless)") # Table 4: Baseline tumor size = 0.491 (RSE 33.2%), power
    cov_lmet_haz <- 1.02; label("Fractional change in the hazard with liver lesions (unitless)") # Table 4: Liver lesions = 1.02 (RSE 36.3%), fractional change
  })

  model({
    haz_rate <- exp(lhaz_rate)
    haz_shape <- exp(lhaz_shape)

    # Landmark at day 1 of cycle 3 (day 42 = 1008 h after the first dose).
    tland <- 1008

    # Equation 4 covariate multiplier; tumor size enters in cm.
    haz_mult <- CRP_DAY42^cov_crpday42_haz *
      abs(CRP_CHANGE_DAY21_DAY42)^cov_crpchange_haz *
      (TUMSZ / 10)^cov_tumsz_haz *
      (1 + cov_lmet_haz * LMET)

    # Equation 3 Weibull hazard; the cumulative hazard is integrated from the
    # landmark, giving survival conditional on being alive at day 42.
    teff <- max(t, tland)
    hazard <- haz_mult * haz_rate * haz_shape * (haz_rate * teff)^(haz_shape - 1) * (t >= tland)
    cumhaz <- haz_mult * ((haz_rate * teff)^haz_shape - (haz_rate * tland)^haz_shape)
    sur <- exp(-cumhaz)
  })
}
