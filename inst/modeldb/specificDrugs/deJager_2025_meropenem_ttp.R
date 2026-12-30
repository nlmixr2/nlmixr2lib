deJager_2025_meropenem_ttp <- function() {
  description <- "Mono-exponential time-to-positivity (TTP) early-bactericidal-activity model for the first 14 days of treatment in adults with rifampicin-resistant pulmonary tuberculosis in the COMRADE trial (meropenem 2 g IV every 8 h plus amoxicillin/clavulanate 500/125 mg orally every 8 h, with or without rifampicin 20 mg/kg once daily). MGIT liquid-culture TTP (h) rises exponentially in time, i.e. ln TTP rises linearly from an individual intercept. Cavitary disease on chest X-ray enters the intercept: no cavity or an aggregate cavity diameter < 4 cm raises baseline TTP by 52% relative to cavities >= 4 cm. Exponential IIV on the (log-scale) intercept and on the rate; proportional residual error. The two arms share one slope (no treatment or exposure term was retained). A $PRED regression on time with no differential equations and no dosing events."
  reference <- paste(
    "de Jager V, Mockeliunas L, You H, Simonsson USH, Collings T, Upton CM,",
    "Bezuidenhout JA, Gupte N, Dorman S, Nuermberger E, Lamichhane G,",
    "Diacon AH, Dooley KE; COMRADE Study Team. A Phase 2a Study of the Early",
    "Bactericidal Activity of Rifampicin in Combination With Meropenem Plus",
    "Amoxicillin/Clavulanate Among Adults With Rifampicin-Resistant Pulmonary",
    "Tuberculosis. Clin Infect Dis. 2025. doi:10.1093/cid/ciaf276.",
    "Final estimates from Supplementary Table S2; structure from the NONMEM",
    "code in Supplementary Text S2.",
    sep = " "
  )
  vignette <- "deJager_2025_meropenem_rrtb_eba"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "h (ttp, MGIT time to positivity); no drug concentration"
  )

  # No d/dt() states: ttp is the algebraic prediction (canonical output in
  # inst/references/compartment-names.md).

  covariateData <- list(
    LUNG_CAVITY_GE4CM = list(
      description = "Large cavitation on the baseline chest X-ray: 1 = single or multiple cavities with an aggregate diameter >= 4 cm, 0 = no cavity or an aggregate diameter < 4 cm",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (aggregate cavity diameter >= 4 cm, the most common level; 'CAVMOD = 2 ; Most common' in Text S2)",
      notes = "Table S2 reports the effect of the LESS common level (no cavity or < 4 cm), so it enters as (1 + e * (1 - LUNG_CAVITY_GE4CM)) with the printed positive sign. Source column CAVMOD: 2 -> 1, 1 -> 0.",
      source_name = "CAVMOD"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 50L,
    n_studies = 1L,
    age_range = "18-65 years (eligibility); median 37 (IQR 28-46) years in the 52 enrolled participants (Table 1)",
    weight_range = "Not reported; BMI median 18.1 (IQR 17.1-20.0) kg/m^2 (Table 1)",
    sex_female_pct = 33,
    race_ethnicity = c(`Black South African` = 42, `Coloured South African` = 58),
    disease_state = "Newly diagnosed, untreated rifampicin-resistant pulmonary tuberculosis (Xpert MTB/RIF), sputum smear >= 1+ or Xpert semiquantitative medium/high; 27% HIV-positive with CD4 > 100 cells/mm^3.",
    dose_range = "Meropenem 2 g IV infusion (about 30 min) every 8 h plus amoxicillin/clavulanate 500/125 mg orally every 8 h for 14 days, with (M-AC-R, n = 31 in the TTP analysis) or without (M-AC, n = 19) rifampicin 20 mg/kg orally once daily. No exposure term in the model.",
    regions = "South Africa (single site, TASK, Cape Town)",
    sampling = "16-hour overnight sputum collections on 2 days before treatment and on days 1-4, 6, 8, 10, 12 and 14, each cultured in the BACTEC MGIT 960 system for TTP (replicate cultures, hence the replicate residual error).",
    notes = "de Jager 2025 Results: all 50 treated participants contributed to the TTP model. Baseline TTP median 120 (IQR 95.5-157.5) h (Table 1). The proportion of participants with large (>= 4 cm aggregate) cavitation is not reported beyond its being the most common level. Rifampicin-resistant cohort of COMRADE (NCT03174184); the rifampicin-susceptible cohort was reported separately."
  )

  ini({
    # Supplementary Table S2. Time in days. The intercept is ln(TTP in h);
    # footnote a: exp(4.78) = 119.1 h.
    lrbase_ttp <- log(4.78); label("Baseline TTP, natural-log scale, aggregate cavity diameter >= 4 cm (ln h)") # Table S2 'Baseline TTP 4.78 (RSE 1%)'
    lslope_ttp <- log(0.0351); label("Rate of rise of ln TTP (1/day)") # Table S2 'Slope 0.0351 (RSE 12%)'
    cov_nolargecavity_lrbase_ttp <- 0.0873; label("No cavity or aggregate cavity diameter < 4 cm on the log-scale baseline TTP (unitless)") # Table S2 'Absence of cavities or presence of single or multiple cavities, diameter < 4cm in aggregate on baseline TTP 0.0873 (RSE 35%)'; footnote b: 51.85% higher baseline TTP

    # IIV: Table S2 prints omega2 '(%CV)'; read as 100 * SD, variance = (v/100)^2.
    etalrbase_ttp ~ 0.005929 # Table S2 'omega2 baseline (%CV) 7.7 (RSE 14%, shrinkage 2%)': 0.077^2
    etalslope_ttp ~ 0.345744 # Table S2 'omega2 slope (%CV) 58.8 (RSE 26%, shrinkage 22%)': 0.588^2

    # Residual error: Text S2 fixes the additive sigmas at 0, leaving a
    # proportional common error and a proportional replicate-specific error;
    # for one observation per time they combine as sqrt(0.186^2 + 0.043^2).
    propSd <- 0.1909; label("Proportional residual error, common + replicate combined (fraction)") # Table S2 'sigma2 common (%CV) 18.6' and 'sigma2 replicate (%CV) 4.3', each 100 * SD
  })

  model({
    # Text S2: INTERCEPT1 = THETA(1) * INTERCEPT1CAVMOD * EXP(ETA(1)), with
    # INTERCEPT1CAVMOD = 1 for CAVMOD = 2 and 1 + THETA(3) for CAVMOD = 1;
    # SLOPE1 = THETA(2) * EXP(ETA(2)).
    rbase_ttp <- exp(lrbase_ttp + etalrbase_ttp) *
      (1 + cov_nolargecavity_lrbase_ttp * (1 - LUNG_CAVITY_GE4CM))
    slope_ttp <- exp(lslope_ttp + etalslope_ttp)

    # IPRED = EXP(INTERCEPT1) * EXP(SLOPE1 * TIME); time is days since the
    # start of treatment, TTP in hours.
    ttp <- exp(rbase_ttp) * exp(slope_ttp * time)

    ttp ~ prop(propSd)
  })
}
