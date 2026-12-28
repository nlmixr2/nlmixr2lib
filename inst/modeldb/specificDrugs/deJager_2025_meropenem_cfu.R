deJager_2025_meropenem_cfu <- function() {
  description <- "Mono-exponential sputum colony-forming-unit (CFU) early-bactericidal-activity model for the first 14 days of treatment in adults with rifampicin-resistant pulmonary tuberculosis in the COMRADE trial (meropenem 2 g IV every 8 h plus amoxicillin/clavulanate 500/125 mg orally every 8 h, with or without rifampicin 20 mg/kg once daily). The natural-log CFU count falls linearly in time from an individual intercept at a first-order rate; the rate rises linearly with the observed baseline log10 CFU. Exponential IIV on the intercept and on the rate; additive residual error on the log10 scale. The two arms share one slope (no treatment or exposure term was retained). A $PRED regression on time with no differential equations and no dosing events."
  reference <- paste(
    "de Jager V, Mockeliunas L, You H, Simonsson USH, Collings T, Upton CM,",
    "Bezuidenhout JA, Gupte N, Dorman S, Nuermberger E, Lamichhane G,",
    "Diacon AH, Dooley KE; COMRADE Study Team. A Phase 2a Study of the Early",
    "Bactericidal Activity of Rifampicin in Combination With Meropenem Plus",
    "Amoxicillin/Clavulanate Among Adults With Rifampicin-Resistant Pulmonary",
    "Tuberculosis. Clin Infect Dis. 2025. doi:10.1093/cid/ciaf276.",
    "Final estimates from Supplementary Table S1; structure from the NONMEM",
    "code in Supplementary Text S1.",
    sep = " "
  )
  vignette <- "deJager_2025_meropenem_rrtb_eba"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "log10 CFU/mL sputum (log_cfu); no drug concentration"
  )

  # No d/dt() states: log_cfu is the algebraic prediction (canonical output in
  # inst/references/compartment-names.md).

  covariateData <- list(
    SPUTUM_BL_LOG10CFU = list(
      description = "Observed pre-treatment sputum bacterial load",
      units = "log10 CFU/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the slope as (1 + theta * (SPUTUM_BL_LOG10CFU - 5.9)); 5.9 is the centre hard-coded in Supplementary Text S1. A subject with a missing value (BBLCFU = -99 in the analysis dataset) takes the factor 1, i.e. set SPUTUM_BL_LOG10CFU = 5.9. Independent of the model's own estimated intercept, which carries its own IIV.",
      source_name = "BBLCFU"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 47L,
    n_studies = 1L,
    age_range = "18-65 years (eligibility); median 37 (IQR 28-46) years in the 52 enrolled participants (Table 1)",
    weight_range = "Not reported; BMI median 18.1 (IQR 17.1-20.0) kg/m^2 (Table 1)",
    sex_female_pct = 33,
    race_ethnicity = c(`Black South African` = 42, `Coloured South African` = 58),
    disease_state = "Newly diagnosed, untreated rifampicin-resistant pulmonary tuberculosis (Xpert MTB/RIF), sputum smear >= 1+ or Xpert semiquantitative medium/high; 27% HIV-positive with CD4 > 100 cells/mm^3.",
    dose_range = "Meropenem 2 g IV infusion (about 30 min) every 8 h plus amoxicillin/clavulanate 500/125 mg orally every 8 h for 14 days, with (M-AC-R, n = 29 in the CFU analysis) or without (M-AC, n = 18) rifampicin 20 mg/kg orally once daily. No exposure term in the model.",
    regions = "South Africa (single site, TASK, Cape Town)",
    sampling = "16-hour overnight sputum collections on 2 days before treatment and on days 1-4, 6, 8, 10, 12 and 14, each cultured on 7H11S agar for CFU (duplicate plates, hence the replicate residual error).",
    notes = "de Jager 2025 Results: 47 of the 50 treated participants contributed to the CFU model; 3 had no positive on-treatment CFU result. Baseline CFU median 6.20 (IQR 5.05-6.80) log10 CFU/mL in 50 participants (Table 1). Rifampicin-resistant cohort of COMRADE (NCT03174184); the rifampicin-susceptible cohort was reported separately."
  )

  ini({
    # Supplementary Table S1. Time in days. The intercept and slope are on
    # the natural-log CFU scale (Table S1 footnotes divide each by ln(10)).
    lrbase_cfu <- log(13.3); label("Baseline sputum bacterial load, natural-log scale (ln CFU/mL)") # Table S1 'Baseline CFU 13.3 (RSE 3%)'; footnote a: 13.3/ln(10) = 5.78 log10 CFU/mL
    lslope_cfu <- log(0.2); label("Rate of decline of ln CFU (1/day)") # Table S1 'Slope 0.2 (RSE 15%)'; footnote b: 0.2/ln(10) = 0.087 log10 CFU/mL/day
    cov_blcfu_lslope_cfu <- 0.411; label("Baseline log10 CFU on the slope; fractional change per log10 unit from 5.9 log10 CFU/mL (unitless)") # Table S1 'Baseline CFU on slope 0.411 (RSE 39%)'

    # IIV: Table S1 prints omega2 '(%CV)'; read as 100 * SD, variance = (v/100)^2.
    etalrbase_cfu ~ 0.043264 # Table S1 'omega2 baseline (%CV) 20.8 (RSE 13%, shrinkage 3%)': 0.208^2
    etalslope_cfu ~ 0.237169 # Table S1 'omega2 slope (%CV) 48.7 (RSE 22%, shrinkage 40%)': 0.487^2

    # Residual error: Text S1 fixes the proportional sigmas at 0, leaving an
    # additive common error and an additive replicate-specific error on the
    # log10 scale; for one observation per time they combine as
    # sqrt(0.626^2 + 0.283^2).
    addSd <- 0.687; label("Additive residual error, common + replicate combined (log10 CFU/mL)") # Table S1 'sigma2 common (%CV) 62.6' and 'sigma2 replicate (%CV) 28.3', each 100 * SD
  })

  model({
    # Text S1: INTERCEPT1 = THETA(1) * EXP(ETA(1)),
    # SLOPE1 = THETA(2) * (1 + THETA(3) * (BBLCFU - 5.9)) * EXP(ETA(2)).
    rbase_cfu <- exp(lrbase_cfu + etalrbase_cfu)
    slope_cfu <- exp(lslope_cfu + etalslope_cfu) *
      (1 + cov_blcfu_lslope_cfu * (SPUTUM_BL_LOG10CFU - 5.9))

    # IPRED = LOG10(EXP(INTERCEPT1) * EXP(-SLOPE1 * TIME)); time is days
    # since the start of treatment.
    log_cfu <- (rbase_cfu - slope_cfu * time) / log(10)

    log_cfu ~ add(addSd)
  })
}
