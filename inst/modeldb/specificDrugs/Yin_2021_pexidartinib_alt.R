Yin_2021_pexidartinib_alt <- function() {
  description <- paste(
    "Bayesian piecewise-exponential exposure-safety model for the time to",
    "the first serum ALT elevation above 3 x the upper limit of normal in",
    "adults with tenosynovial giant cell tumor (TGCT) or other advanced",
    "solid tumors given pexidartinib in PLX108-01 and ENLIVEN (Yin 2021, n =",
    "240). The log hazard (1/week) has a constant baseline over each of",
    "0-4, 4-8, 8-12 and 12-80 weeks, a slope of 0.344 on log(CAV + 0.01)",
    "where CAV is the average pexidartinib plasma concentration (ng/mL) in",
    "the current averaging interval (0-2, 2-4, 4-8, 8-12, 12-80 weeks), and",
    "linear covariate effects of age, body weight and baseline ALT/ULN",
    "(centred at 44 years, 80 kg and 0.48) and of male sex, White race,",
    "non-TGCT tumor type and placebo crossover. The baseline log hazards",
    "apply to a 44-year-old, 80 kg non-White female TGCT patient with",
    "baseline ALT/ULN 0.48 who did not cross over from placebo (the paper's",
    "Figure 4 reference individual is the same patient but White). Posterior medians of",
    "Supplementary Table S5. The cumulative hazard is integrated as a state,",
    "so sur = exp(-cumhaz) is the probability of no event by time t. There",
    "is no PK layer: exposure is supplied as data and was derived in the",
    "source from the companion population PK model packaged as",
    "Yin_2020_pexidartinib. Companion of Yin_2021_pexidartinib and",
    "Yin_2021_pexidartinib_orr."
  )
  reference <- paste(
    "Yin O, Zahir H, French J, Polhamus D, Wang X, van de Sande M, Tap WD,",
    "Gelderblom H, Wagner AJ, Healey JH, Greenberg J, Shuster D, Stacchiotti",
    "S. Exposure-response analysis of efficacy and safety for pexidartinib",
    "in patients with tenosynovial giant cell tumor. CPT Pharmacometrics",
    "Syst Pharmacol. 2021;10(11):1422-1432. doi:10.1002/psp4.12712.",
    "Final model from Supplementary Table S5.",
    sep = " "
  )
  vignette <- "Yin_2021_pexidartinib"
  units <- list(
    time = "week",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "sur (probability of no ALT > 3 x ULN event by time t, 0-1); cumhaz is the cumulative hazard (unitless)"
  )

  covariateData <- list(
    CAV = list(
      description = "Average pexidartinib plasma concentration over the current exposure-averaging interval",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying: one value per interval I1 = [0,2), I2 = [2,4), I3 =",
        "[4,8), I4 = [8,12) and I5 = [12,80) weeks, carried forward from the",
        "interval start (locf). Yin 2021 Methods: averaging continues to the",
        "time of the event or of censoring, so the interval holding the event",
        "is averaged only up to it. In ng/mL, not the mg/L that",
        "Yin_2021_pexidartinib uses under the same column name: the +0.01",
        "offset inside log(CAV + 0.01) is on the ng/mL scale. 0 for placebo.",
        "Results: 5th and 95th percentiles 2000 and 8000 ng/mL. Derived in the",
        "source from the population PK model packaged as Yin_2020_pexidartinib."
      ),
      source_name = "Cavg_ik"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters linearly on the log hazard centred at 44 years (Figure 4 reference individual); Figure 4b 25th and 75th percentiles 34 and 54 years.",
      source_name = "Age (y)"
    ),
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters linearly on the log hazard centred at 80 kg (Figure 4 reference individual); Figure 4b 25th and 75th percentiles 68 and 95 kg.",
      source_name = "Weight (kg)"
    ),
    ALTR = list(
      description = "Baseline serum ALT divided by the laboratory upper limit of normal",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters linearly on the log hazard centred at 0.48 (Figure 4 reference individual); Figure 4b 25th and 75th percentiles 0.34 and 0.68. Patients already above 3 x ULN at baseline were excluded from the analysis.",
      source_name = "Baseline ALT/ULN"
    ),
    SEXF = list(
      description = "Sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female; the Figure 4 reference individual)",
      notes = "Table S5 prints the effect for male versus female, so it enters as cov_sexm_haz * (1 - SEXF).",
      source_name = "Gender (male vs female)"
    ),
    RACE_WHITE = list(
      description = "Race, 1 = White, 0 = non-White",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-White) for the baseline log hazards; the Figure 4 reference individual is White",
      notes = "Table S5 prints the effect for White versus non-White (-0.305); Figure 4b shows the hazard ratio of non-White relative to the White reference individual, exp(0.305).",
      source_name = "Race (white vs non-white)"
    ),
    TUMTP_NONTGCT = list(
      description = "Tumor type, 1 = solid tumor other than TGCT, 0 = TGCT",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (TGCT)",
      notes = "Non-TGCT patients were all from PLX108-01 (89 of 128; Table S4).",
      source_name = "Tumor type (non-TGCT vs TGCT)"
    ),
    PLACEBO_CROSSOVER = list(
      description = "Placebo-crossover patient indicator, 1 = crossed over from placebo to pexidartinib in ENLIVEN, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not a crossover patient)",
      notes = "30 ENLIVEN placebo patients crossed over and started pexidartinib at 800 mg/day without the 1000 mg/day lead-in (Table S4; Results). The paper does not state the time origin for these patients; the start of pexidartinib is the natural one, since the hazard is driven by pexidartinib exposure.",
      source_name = "Placebo crossover (yes vs no)"
    )
  )

  compartmentData <- list(
    cumhaz = list(
      analyte = "Cumulative hazard of a first serum ALT elevation above 3 x ULN",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 240L,
    n_studies = 2L,
    age_range = "adults; mean 53.7 (SD 15.7) years in PLX108-01 and 40.8-47.7 years across the ENLIVEN arms (Table S4)",
    weight_range = "mean 77.5-86.3 kg across studies and arms (Table S4)",
    sex_female_pct = round(100 * (65 + 20 + 16 + 31) / 241, 1),
    race_ethnicity = c(
      White = round(100 * (117 + 24 + 30 + 46) / 241, 1),
      `non-White` = round(100 * (11 + 5 + 0 + 8) / 241, 1)
    ),
    disease_state = "Tenosynovial giant cell tumor (PLX108-01 TGCT extension and ENLIVEN) or other advanced solid tumors (PLX108-01 dose escalation).",
    dose_range = "Pexidartinib 200-1200 mg/day in PLX108-01; in ENLIVEN 1000 mg/day for 2 weeks then 800 mg/day (randomized), 800 mg/day (placebo crossover), or placebo.",
    regions = "International (PLX108-01 and ENLIVEN).",
    notes = "AE analysis set of 241 patients (PLX108-01 n = 128; ENLIVEN placebo n = 29, placebo crossover n = 30, pexidartinib n = 54; Table S4), after excluding 7 patients without PK modelling and 4 without postbaseline laboratory values; 1 patient already above 3 x ULN at baseline was excluded from this endpoint. Time at risk up to 80 weeks; patients without an event were censored, at 2 weeks after the last recorded dose when censoring was not observed."
  )

  ini({
    # Yin 2021 Supplementary Table S5 (posterior medians). Methods: log h(t)
    # = alpha_k + slope * log(Cavg_ik + 0.01) + covariates, with the hazard
    # constant over 0-4, 4-8, 8-12 and 12-80 weeks; the 0-2 and 2-4 week
    # averaging intervals share one intercept. Hazards are per week (Table 2
    # 16-week incidences are reproduced only on that scale).
    lhaz_base_p1 <- -6.128; label("Baseline log hazard of ALT > 3 x ULN, 0-4 weeks, at the reference covariates, natural-log scale (1/week)") # Table S5 alpha 1 = -6.128 (90% CrI -8.953, -4.176)
    lhaz_base_p2 <- -6.401; label("Baseline log hazard of ALT > 3 x ULN, 4-8 weeks, at the reference covariates, natural-log scale (1/week)") # Table S5 alpha 2 = -6.401 (90% CrI -9.208, -4.382)
    lhaz_base_p3 <- -7.770; label("Baseline log hazard of ALT > 3 x ULN, 8-12 weeks, at the reference covariates, natural-log scale (1/week)") # Table S5 alpha 3 = -7.770 (90% CrI -10.736, -5.496)
    lhaz_base_p4 <- -9.016; label("Baseline log hazard of ALT > 3 x ULN, 12-80 weeks, at the reference covariates, natural-log scale (1/week)") # Table S5 alpha 4 = -9.016 (90% CrI -11.901, -6.951)
    cov_cav_haz <- 0.344; label("Slope of the log hazard on log(CAV + 0.01), CAV in ng/mL (unitless)") # Table S5 'Log Cavg' = 0.344 (90% CrI 0.137, 0.67)
    cov_age_haz <- 0.036; label("Change in the log hazard per year of age above 44 years (1/year)") # Table S5 'Age (y)' = 0.036 (90% CrI 0.013, 0.058)
    cov_wt_haz <- -0.002; label("Change in the log hazard per kg of body weight above 80 kg (1/kg)") # Table S5 'Weight (kg)' = -0.002 (90% CrI -0.018, 0.014)
    cov_altr_haz <- 0.936; label("Change in the log hazard per unit of baseline ALT/ULN above 0.48 (unitless)") # Table S5 'Baseline ALT/ULN' = 0.936 (90% CrI 0.348, 1.512)
    cov_sexm_haz <- -0.736; label("Log hazard ratio for male versus female patients (unitless)") # Table S5 'Gender (male vs female)' = -0.736 (90% CrI -1.447, -0.034)
    cov_race_white_haz <- -0.305; label("Log hazard ratio for White versus non-White patients (unitless)") # Table S5 'Race (white vs non-white)' = -0.305 (90% CrI -1.109, 0.661)
    cov_tumtp_nontgct_haz <- -1.595; label("Log hazard ratio for non-TGCT versus TGCT tumor type (unitless)") # Table S5 'Tumor type (non-TGCT vs TGCT)' = -1.595 (90% CrI -2.577, -0.763)
    cov_placebo_crossover_haz <- -0.911; label("Log hazard ratio for placebo-crossover versus other patients (unitless)") # Table S5 'Placebo crossover (yes vs no)' = -0.911 (90% CrI -1.991, -0.028)
  })

  model({
    lhaz_base <- lhaz_base_p4
    if (t < 4) {
      lhaz_base <- lhaz_base_p1
    } else if (t < 8) {
      lhaz_base <- lhaz_base_p2
    } else if (t < 12) {
      lhaz_base <- lhaz_base_p3
    }

    # Continuous covariates centred at the Figure 4 reference individual.
    lhaz_cov <- cov_age_haz * (AGE - 44) +
      cov_wt_haz * (WT - 80) +
      cov_altr_haz * (ALTR - 0.48) +
      cov_sexm_haz * (1 - SEXF) +
      cov_race_white_haz * RACE_WHITE +
      cov_tumtp_nontgct_haz * TUMTP_NONTGCT +
      cov_placebo_crossover_haz * PLACEBO_CROSSOVER

    hazard <- exp(lhaz_base + cov_cav_haz * log(CAV + 0.01) + lhaz_cov)

    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)
  })
}
