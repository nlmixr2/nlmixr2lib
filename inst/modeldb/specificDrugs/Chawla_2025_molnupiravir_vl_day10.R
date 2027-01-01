Chawla_2025_molnupiravir_vl_day10 <- function() {
  description <- paste(
    "Landmark linear exposure-response model for the Day 10 change from",
    "baseline in nasopharyngeal SARS-CoV-2 RNA viral load (log10 copies/mL)",
    "with molnupiravir in nonhospitalised adults with COVID-19 treated within",
    "5 days of symptom onset, pooled from MOVe-OUT (phase 2 and 3) and P006",
    "(Chawla 2025). Change = Intercept + bVL * SARS_VLOAD + bMild *",
    "DIS_COVID19_MILD + bModerate * DIS_COVID19_MOD + slope * AUC, with",
    "Intercept = 2.57, bVL = -0.77, bMild = -0.54, bModerate = -0.32 and",
    "slope = -1.73e-06 per nM*h (Table S10, run D102 of Table S9). AUC is",
    "the individual steady-state plasma beta-D-N4-hydroxycytidine (NHC)",
    "AUC0-12 supplied in the AUC_NHC covariate column (post hoc from",
    "modellib('Bihorel_2023_molnupiravir')). The linear form was preferred",
    "to an Emax form on BIC. The reference baseline-severity category, which",
    "the paper does not name, is the one with both severity indicators 0.",
    "No PK layer and no ODE; the residual SD was not reported and a",
    "placeholder is carried."
  )
  reference <- paste(
    "Chawla A, Birger R, Maas BM, Cao Y, Wan H, Strizki J, Fridman A,",
    "Paschke A, De Anda C, Gao W, Rizk ML, Painter W, Holman W, Sardella S,",
    "Kondragunta S, Painter G, Stone JA. Comparison of Molnupiravir",
    "Exposure-Response Relationships for Virology Response and Mechanism of",
    "Action Biomarkers With Clinical Outcomes in Treatment of COVID-19.",
    "Clin Transl Sci. 2025;18(4):e70184. doi:10.1111/cts.70184.",
    "Individual NHC exposures derive from the population PK model of",
    "Bihorel et al. (2023); see modellib('Bihorel_2023_molnupiravir')."
  )
  vignette <- "Chawla_2025_molnupiravir"
  units <- list(
    time = "n/a (static landmark exposure-response model for the Day 10 assessment; no time dimension)",
    dosing = "n/a (no dose events; NHC exposure enters through the AUC_NHC covariate)",
    concentration = "d_viral_load (change from baseline in nasopharyngeal SARS-CoV-2 RNA, log10 copies/mL; negative = a decline); AUC_NHC in nmol*h/L"
  )

  covariateData <- list(
    AUC_NHC = list(
      description = "Individual steady-state plasma beta-D-N4-hydroxycytidine (NHC) AUC over the 12 h dosing interval (AUC0-12)",
      units = "nmol*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Post hoc estimate from simulated Day 5 concentration profiles of the population PK model (Chawla 2025 Methods 'NHC PK Data'; modellib('Bihorel_2023_molnupiravir')). Placebo participants carry AUC_NHC = 0. Enters linearly and uncentred. AUC gave a better fit than Ctrough (Table S9 runs D102 and D103).",
      source_name = "NHC AUC"
    ),
    SARS_VLOAD = list(
      description = "Baseline SARS-CoV-2 RNA viral load in nasopharyngeal swabs",
      units = "log10 copies/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Additive linear effect on the intercept, uncentred (Table S10 'bVL' = -0.77). Unit stated in Methods ('baseline viral load (log10 copies/mL)').",
      source_name = "bVL"
    ),
    DIS_COVID19_MILD = list(
      description = "Baseline COVID-19 severity recorded as mild",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (baseline severity not mild and not moderate)",
      notes = "Mutually exclusive with DIS_COVID19_MOD. Table S10 estimates shifts for both bDS = 'mild' and bDS = 'moderate', so the reference is a third, unnamed baseline-severity level; the printed intercept and shifts are kept as published. Severity grades are the trials' own outpatient grades, not the WHO ordinal scale.",
      source_name = "bDS = 'mild'"
    ),
    DIS_COVID19_MOD = list(
      description = "Baseline COVID-19 severity recorded as moderate",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (baseline severity not mild and not moderate)",
      notes = "Mutually exclusive with DIS_COVID19_MILD; same unnamed reference level. An outpatient severity grade, not a hospitalised WHO 4-5 state.",
      source_name = "bDS = 'moderate'"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1553L,
    n_studies = 2L,
    disease_state = "Nonhospitalised adults with laboratory-confirmed COVID-19, treatment started within 5 days of symptom onset (the phase 3 and label population)",
    dose_range = "Placebo (756) or molnupiravir 200, 400 or 800 mg orally every 12 hours for 5 days (797)",
    regions = "Multinational",
    notes = paste(
      "Virology exposure-response dataset of Table S6 (MOVe-OUT phase 2/3,",
      "NCT04575597, and P006, NCT04405570). The number with a Day 10 record",
      "is not reported. The exposure slope is not statistically significant",
      "on its own (p = 0.140, Table S10), but the drug-effect model was",
      "retained on AIC/BIC (Table S9)."
    )
  )

  ini({
    # Chawla 2025 Table S10, 'Final model parameter estimates for the E-R
    # model of viral load change from baseline on day 10' (run D102 of
    # Table S9). Supplementary Methods linear form: y = e0 + b0 + b1 * EXP.
    e0 <- 2.57; label("Intercept of the Day 10 viral-load change at zero NHC exposure, zero log10 baseline viral load and the reference severity (log10 copies/mL)") # Chawla 2025 Table S10, '(Intercept)' = 2.57 (SE 0.156)
    cov_sars_vload_e0 <- -0.77; label("Additive effect of baseline viral load on the intercept per 1 log10 copies/mL of baseline viral load (unitless)") # Chawla 2025 Table S10, bVL = -0.77 (SE 0.013)
    cov_dis_covid19_mild_e0 <- -0.54; label("Additive shift on the intercept for mild baseline severity (log10 copies/mL)") # Chawla 2025 Table S10, bDS = 'mild' = -0.54 (SE 0.134)
    cov_dis_covid19_mod_e0 <- -0.32; label("Additive shift on the intercept for moderate baseline severity (log10 copies/mL)") # Chawla 2025 Table S10, bDS = 'moderate' = -0.32 (SE 0.136)
    cov_auc_d_viral_load <- -1.73e-06; label("Linear slope of the Day 10 viral-load change on NHC AUC0-12 per 1 nmol*h/L (log10 copies/mL*L/(nmol*h))") # Chawla 2025 Table S10, 'NHC AUC slope' = -1.73e-06 (SE 1.17e-06, p = 0.140)
    addSd_d_viral_load <- fixed(0.001); label("Placeholder additive residual SD on the typical-value prediction; the source residual is not reported (log10 copies/mL)") # not from source; see vignette Assumptions and deviations
  })

  model({
    d_viral_load <- e0 + cov_sars_vload_e0 * SARS_VLOAD +
      cov_dis_covid19_mild_e0 * DIS_COVID19_MILD + cov_dis_covid19_mod_e0 * DIS_COVID19_MOD +
      cov_auc_d_viral_load * AUC_NHC

    d_viral_load ~ add(addSd_d_viral_load)
  })
}
