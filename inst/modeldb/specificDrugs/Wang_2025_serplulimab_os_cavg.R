Wang_2025_serplulimab_os_cavg <- function() {
  description <- paste0(
    "Cox proportional-hazards exposure-efficacy model for OVERALL ",
    "SURVIVAL versus first-dose average serum concentration (Cavg1, ",
    "CAV, ug/mL), baseline lactate dehydrogenase (LDH, U/L) and ",
    "baseline tumour burden (TUMSZ, mm) in adults with previously ",
    "untreated extensive-stage small cell lung cancer receiving ",
    "serplulimab 4.5 mg/kg IV every 3 weeks plus carboplatin-etoposide ",
    "in the phase III ASTRUM-005 trial (Wang 2025, n = 389; Supporting ",
    "Information Table S4 Run17). All three predictors enter on the ",
    "natural-log scale, centred here at the Figure S7 reference patient ",
    "(CAV = 36.6 ug/mL, LDH = 248.4 U/L, TUMSZ = 117.7 mm): ",
    "lhr = -0.5117 * log(CAV / 36.6) + 1.0772 * log(LDH / 248.4) + ",
    "0.4632 * log(TUMSZ / 117.7). THE EXPOSURE TERM IS NOT ",
    "STATISTICALLY SIGNIFICANT (beta = -0.5117, 95% CI -1.3681 to ",
    "0.3448, Wald p = 0.2416); baseline LDH (p < 0.0010) and tumour ",
    "burden (p = 0.0135) drive the survival differences, confirming a ",
    "flat exposure-response at 4.5 mg/kg Q3W. Outputs lhr and hr. NO ",
    "BASELINE HAZARD IS ENCODED: the semiparametric Cox fit leaves ",
    "h0(t) unspecified and the paper prints none, so only ratios of hr ",
    "between covariate settings are meaningful. Algebraic and ",
    "deterministic: no PK layer, no ODE, no between-subject random ",
    "effect and no residual error. CAV derives from the companion ",
    "population PK model Wang_2025_serplulimab. Sister Cox model using ",
    "first-dose trough concentration: Wang_2025_serplulimab_os_ctrough."
  )
  reference <- paste(
    "Wang K, Shen Y, Hu C, Xu F, Wang Q, Gao Y, Zhou L.",
    "Population Pharmacokinetics and Exposure-Response Analysis of",
    "Serplulimab in Small Cell Lung Cancer Patients.",
    "Clin Transl Sci. 2025;18(9):e70322. doi:10.1111/cts.70322.",
    "Coefficients from Supporting Information (Data S1) Table S4",
    "(Run17, log(Cavg1) + log(LDH) + log(TUMBUR)); reference patient",
    "from Figure S7; model equation in Section 3.4 (note that Section",
    "3.4 swaps the Model 17 and Model 19 labels relative to Tables S3",
    "and S4). First-dose Cavg1 derives from the companion population PK",
    "model packaged as modellib('Wang_2025_serplulimab').",
    sep = " "
  )
  vignette <- "Wang_2025_serplulimab"
  units <- list(
    time = "n/a (semiparametric Cox relative hazard; the baseline hazard and therefore the time scale are unspecified by the fit)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "hr (relative hazard of death against the Figure S7 reference patient, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    CAV = list(
      description = "Model-predicted first-dose average serum serplulimab concentration over the first 21-day dosing interval (Cavg1 = AUC0-21d / 21 d). Supplied as data: this model has no PK layer.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Derived for each patient from the individual empirical-Bayes",
        "predictions of the companion population PK model",
        "(modellib('Wang_2025_serplulimab')) after the first 4.5 mg/kg",
        "1-h IV infusion (Wang 2025 Section 2.4). First-dose rather than",
        "steady-state exposure was used to avoid confounding by",
        "response-dependent time-varying clearance. Enters on the",
        "NATURAL-LOG scale, centred here at the Figure S7 reference of",
        "36.6 ug/mL (which equals the Table S5 Q2/Q3 boundary / median;",
        "Figure S7 P05-P95 27.3-52.9 ug/mL; Table S5 overall range",
        "19.8-70.1 ug/mL). Must be strictly positive. UNITS ERRATUM:",
        "Figure S7 labels the Cavg1 row '(ug*day/mL)', whereas the",
        "values (36.6, 27.3-52.9) and Table S5 are concentrations in",
        "ug/mL. Centring changes only what hr = 1 refers to, not any",
        "coefficient or hazard ratio between two patients."
      ),
      source_name = "Cavg1"
    ),
    LDH = list(
      description = "Baseline serum lactate dehydrogenase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters on the NATURAL-LOG scale, centred here at the Figure S7",
        "reference of 248.4 U/L (Figure S7 P05-P95 158.3-695.6 U/L;",
        "Table 1 ES-SCLC ER efficacy dataset median 248 U/L, range",
        "116-2239 U/L). Must be strictly positive. UNITS ERRATUM: Table",
        "S5 tags LDH as 'umol kat/L' (ukat/L) while printing U/L values",
        "(quartile means 286-377); Table 1, Figure 4 and Figure S7 all",
        "confirm the unit is U/L. Strongest prognostic predictor of OS",
        "(beta = 1.0772, HR 2.9365 per e-fold increase, Wald p < 0.0010)."
      ),
      source_name = "LDH"
    ),
    TUMSZ = list(
      description = "Baseline tumour burden (target-lesion diameter sum)",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters on the NATURAL-LOG scale, centred here at the Figure S7",
        "reference of 117.7 mm (Figure S7 P05-P95 40.8-212.2 mm; Table 1",
        "ES-SCLC ER efficacy dataset median 117 mm, range 13.8-323 mm).",
        "Must be strictly positive. Source column TUMBUR ('Baseline",
        "tumor burden (TUMBUR, mm)' in Table 1); mapped to the pooled",
        "baseline tumour-size canonical TUMSZ because the paper does not",
        "state RECIST 1.1 SLD explicitly. Significant OS predictor",
        "(beta = 0.4632, HR 1.5892 per e-fold increase, Wald p = 0.0135)."
      ),
      source_name = "TUMBUR"
    )
  )

  # Covariates screened for OS in Wang 2025 Supporting Information Table S2
  # (univariate Cox) and Table S3 (multivariate forward-backward selection)
  # that were NOT retained in the final Run17 model. Documented here for
  # provenance without triggering unused-covariate convention warnings.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Baseline age",
      units = "years",
      type = "continuous",
      notes = "Screened in univariate Cox analysis for OS (Table S2 run2, p = 0.5403); not carried to multivariate selection."
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened in univariate Cox analysis for OS (Table S2 run3, p = 0.4975); not carried to multivariate selection."
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Significant in univariate Cox analysis (Table S2 run4, p = 0.0265) and tested on top of log(Cavg1) in multivariate selection (Table S3 run6, p = 0.1158); not retained."
    ),
    ALT = list(
      description = "Baseline alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened in univariate Cox analysis for OS (Table S2 run5, p = 0.0514); not carried to multivariate selection."
    ),
    AST = list(
      description = "Baseline aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Significant univariately (Table S2 run6, p < 0.0001) and on top of log(Cavg1) alone (Table S3 run7, p = 0.0001), but not retained after adding log(LDH) (Table S3 run16, p = 0.1346)."
    ),
    TBILI = list(
      description = "Baseline total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Significant in univariate Cox analysis (Table S2 run7, p = 0.0308) and tested on top of log(Cavg1) (Table S3 run8, p = 0.0550); not retained. Source column BILI."
    ),
    CREAT = list(
      description = "Baseline serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Screened in univariate Cox analysis for OS (Table S2 run8, p = 0.8135); not carried to multivariate selection."
    ),
    CRCL = list(
      description = "Baseline creatinine clearance",
      units = "mL/min",
      type = "continuous",
      notes = "Screened in univariate Cox analysis for OS (Table S2 run9, p = 0.8089); not carried to multivariate selection."
    ),
    BSA = list(
      description = "Baseline body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Screened in univariate Cox analysis for OS (Table S2 run11, p = 0.5657); not carried to multivariate selection."
    ),
    BMI = list(
      description = "Baseline body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened in univariate Cox analysis for OS (Table S2 run12, p = 0.8018); not carried to multivariate selection."
    ),
    ADA_POS = list(
      description = "Anti-drug-antibody positivity status",
      units = "(binary)",
      type = "binary",
      notes = "Screened in univariate Cox analysis for OS (Table S2 run14, p = 0.8307); not carried to multivariate selection."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in univariate Cox analysis for OS (Table S2 run15, p = 0.1831); not carried to multivariate selection. Source column SEX."
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status >= 1 indicator (all ES-SCLC patients had ECOG 0 or 1)",
      units = "(binary)",
      type = "binary",
      notes = "Screened in univariate Cox analysis for OS (Table S2 run16, p = 0.1075); not carried to multivariate selection. Source column ECOG."
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in univariate Cox analysis for OS (Table S2 run17, p = 0.1464); not carried to multivariate selection. Source column RACE."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 389L,
    n_studies = 1L,
    n_observations = "389 right-censored overall-survival times (one per patient)",
    age_range = "28.0-76.0 years (median 63.0)",
    weight_range = "33.0-120 kg (median 67.0)",
    sex_female_pct = 18.51,
    race_ethnicity = c(Asian = 67.35, `Non-Asian` = 32.65),
    disease_state = "Previously untreated extensive-stage small cell lung cancer (ES-SCLC) in the phase III ASTRUM-005 trial (HLX10-005-SCLC301 / NCT04063163); 100% lung cancer, 100% concomitant carboplatin-etoposide chemotherapy",
    dose_range = "Serplulimab 4.5 mg/kg IV every 3 weeks (1-h infusion) combined with carboplatin-etoposide",
    regions = "Multinational (67.35% Asian, 32.65% non-Asian)",
    ecog_status = "ECOG 0 in 71 (18.25%), ECOG 1 in 318 (81.75%), ECOG 2 in 0",
    ldh = "248 U/L median (116-2239 U/L range, Table 1); Figure S7 reference 248.4 U/L (P05-P95 158.3-695.6 U/L)",
    tumour_burden = "117 mm median (13.8-323 mm range, Table 1); Figure S7 reference 117.7 mm (P05-P95 40.8-212.2 mm)",
    notes = "Baseline demographics per Wang 2025 Table 1 (ER efficacy dataset column, n = 389). ADA-negative 376 (96.66%), ADA-positive 5 (1.29%), missing 8 (2.06%). Baseline albumin median 41.1 g/L (23.9-67.9 g/L). First-dose Cavg1 quartile medians (Table S5): Q1 30.3 (19.8-33.0), Q2 34.7 (33.1-36.6), Q3 38.8 (36.6-41.8), Q4 46.7 (41.9-70.1) ug/mL. Cox models were built in R v4.3.1 using log-likelihood forward-backward selection at alpha = 0.05 with exposure forced into the model (Supporting Information Section 2)."
  )

  ini({
    # ==================================================================
    # Wang 2025 Supporting Information (Data S1) Table S4, Run17
    # ('Cox proportional hazards analysis of serplulimab exposure and
    # overall survival in patients with SCLS [sic: SCLC]').
    #
    # Model equation (Section 3.4):
    #   h_i(t) = h_0(t) * exp(beta_1 * log(Cavg1) + beta_2 * log(LDH) +
    #                         beta_3 * log(TUMBUR))
    # All logarithms are natural logarithms (verified against Table S4
    # exp(beta) and Figure S7). Estimates are on the log-hazard scale.
    #
    # NO BASELINE HAZARD IS ENCODED: a semiparametric Cox regression
    # leaves h_0(t) unspecified and Wang 2025 does not print one. No
    # between-subject random effect and no residual error are estimated.
    # ==================================================================
    cov_cav_haz <- -0.5117; label("Log hazard ratio for death per natural-log unit of first-dose Cavg1; HR 0.5995, not significant (unitless)") # Table S4 Run17 'log(Cavg1)': beta -0.5117 (95% CI -1.3681 to 0.3448), exp(beta) 0.5995, Wald p = 0.2416
    cov_ldh_haz <- 1.0772; label("Log hazard ratio for death per natural-log unit of baseline LDH; HR 2.9365 (unitless)") # Table S4 Run17 'log(LDH)': beta 1.0772 (95% CI 0.7503 to 1.4041), exp(beta) 2.9365, Wald p < 0.0010
    cov_tumsz_haz <- 0.4632; label("Log hazard ratio for death per natural-log unit of baseline tumour burden; HR 1.5892 (unitless)") # Table S4 Run17 'log(TUMBUR)': beta 0.4632 (95% CI 0.0959 to 0.8306), exp(beta) 1.5892, Wald p = 0.0135
  })

  model({
    # Linear predictor centred at the Wang 2025 Figure S7 reference
    # patient: Cavg1 = 36.6 ug/mL, LDH = 248.4 U/L, TUMBUR = 117.7 mm.
    # Under proportional hazards hr is constant in time: h(t) = h0(t) * hr
    # for the unspecified baseline hazard h0(t) of the reference patient.
    lhr <- cov_cav_haz * log(CAV / 36.6) +
      cov_ldh_haz * log(LDH / 248.4) +
      cov_tumsz_haz * log(TUMSZ / 117.7)
    hr <- exp(lhr)
  })
}
