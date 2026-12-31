Nassar_2023_paclitaxel_pfs <- function() {
  description <- paste(
    "Landmark parametric time-to-event model of progression-free survival",
    "(PFS) in paclitaxel/platinum-treated advanced non-small-cell lung",
    "cancer (CEPAC-TDM biomarker substudy, 203 patients progression-free at",
    "the start of cycle 3, day 42). Log-normal baseline hazard with",
    "mean mu and SD sigma of log time (h), multiplied by (1 + E1 * CRPc3) *",
    "|CRPc3 - CRPc2|^E2, where CRPc3 and CRPc2 are the CRP concentrations at",
    "day 1 of cycles 3 and 2 predicted by the coupled tumor dynamics-CRP",
    "model (Nassar_2023_paclitaxel_crp). Time is since the first paclitaxel",
    "dose; the hazard is zero before the day-42 landmark, so the survival",
    "output is conditional on being progression-free at day 42. Closed-form",
    "survival; no interindividual variability."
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
      notes = "Per-subject, time-fixed. The paper's CRPcycle3 (Table 1): the individual prediction of the coupled tumor dynamics-CRP model (Nassar_2023_paclitaxel_crp) at day 42. Linear effect on the hazard, (1 + 0.109 * CRP_DAY42), uncentered. 5th / 95th percentiles 1.34 / 65.7 mg/L in the PFS cohort (Figure 4c).",
      source_name = "CRPcycle3"
    ),
    CRP_CHANGE_DAY21_DAY42 = list(
      description = "Change in model-predicted serum C-reactive protein from day 21 to day 42 after the first dose: CRP(day 42) - CRP(day 21), i.e. day 1 of cycle 3 minus day 1 of cycle 2. Negative values are a fall in CRP.",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Per-subject, time-fixed. The paper's CRPcycle3-2 (Table 1), from the coupled tumor dynamics-CRP model (Nassar_2023_paclitaxel_crp). Enters the hazard as a power function, |CRP_CHANGE_DAY21_DAY42|^-0.26, uncentered; the paper prints CRPcycle3-2^E and every reported percentile is negative (5th / 95th: -6.30 / -0.121 mg/L, Figure 4c), so the magnitude of the change is used. A larger fall lowers the hazard. Must be nonzero.",
      source_name = "CRPcycle3-2"
    )
  )

  covariatesDataExcluded <- list(
    CRP = list(
      description = "Observed baseline CRP (BLCRP) and the other CRP-derived metrics of Table 1 (cycle 1 and 2 values, differences, relative and fold changes).",
      units = "mg/L",
      type = "continuous",
      notes = "Tested in the stepwise search; not retained."
    ),
    TUMSZ = list(
      description = "Observed baseline tumor size (BLTS).",
      units = "mm",
      type = "continuous",
      notes = "Tested for PFS; not retained (retained for OS)."
    ),
    LMET = list(
      description = "Liver lesions at baseline.",
      units = "(binary)",
      type = "binary",
      notes = "Tested for PFS; not retained (retained for OS)."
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
    n_subjects = 203L,
    n_studies = 1L,
    age_range = "41-78 years (median 64.0) (Table S2, 258-patient CRP substudy)",
    weight_range = "42.0-135 kg (median 74.0) (Table S2)",
    sex_female_pct = 35.3,
    race_ethnicity = "Not reported.",
    disease_state = "Newly diagnosed advanced (stage IIIB/IV) non-small-cell lung cancer, first-line paclitaxel plus carboplatin or cisplatin every 3 weeks for up to six cycles; progression-free and alive at the start of cycle 3.",
    dose_range = "Paclitaxel 3-h IV infusion q3w, 200 mg/m^2 (BSA-guided arm) or PK- and neutropenia-guided doses (PK-guided arm).",
    regions = "Switzerland and Germany (CEPAC-TDM).",
    notes = "203 of the 257 patients with CRP data were progression-free at day 42 (landmark); observed median PFS 7.07 months. Demographics (Table S2) are for the full 258-patient substudy. Both arms pooled."
  )

  ini({
    lt_median <- 9.11; label("Mean mu of the log of PFS time; the log of the baseline median PFS, time in hours (h)") # Table 3: mu = 9.11 (RSE 2.50%); footnote a: time unit hour
    sd_log_time <- 0.906; label("SD sigma of the log-normal PFS time distribution (unitless)") # Table 3: sigma = 0.906 (RSE 8.80%)
    cov_crpday42_haz <- 0.109; label("Linear effect of CRP at day 42 on the hazard (1/(mg/L))") # Table 3: CRPcycle3 = 0.109 (RSE 55.4%), footnote c linear
    cov_crpchange_haz <- -0.26; label("Power exponent of the CRP change from day 21 to day 42 on the hazard (unitless)") # Table 3: CRPcycle3-2 = -0.26 (RSE 37.2%), footnote d power
  })

  model({
    # Landmark at day 1 of cycle 3 (day 42 = 1008 h after the first dose).
    tland <- 1008

    # Equation 2 covariate multiplier.
    haz_mult <- (1 + cov_crpday42_haz * CRP_DAY42) *
      abs(CRP_CHANGE_DAY21_DAY42)^cov_crpchange_haz

    # Equation 1: log-normal hazard h0 = f(t) / S0(t). The baseline cumulative
    # hazard is H0(t) = -log(1 - pnorm(z)); integrating from the landmark gives
    # the survival conditional on being progression-free at day 42.
    teff <- max(t, tland)
    z <- (log(teff) - lt_median) / sd_log_time
    zland <- (log(tland) - lt_median) / sd_log_time
    h0 <- exp(-0.5 * z^2) / (sqrt(2 * pi) * sd_log_time * teff * (1 - pnorm(z)))
    hazard <- haz_mult * h0 * (t >= tland)
    cumhaz <- haz_mult * (log(1 - pnorm(zland)) - log(1 - pnorm(z)))
    sur <- exp(-cumhaz)
  })
}
