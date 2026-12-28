Ji_2026_ribociclib_QTcF <- function() {
  description <- paste(
    "Linear mixed-effects concentration-QTcF exposure-response model for oral",
    "ribociclib pooled across eight clinical studies (N = 1372 patients:",
    "NATALEE in early breast cancer [EBC]; AMALEE, MONALEESA-2, MONALEESA-3,",
    "MONALEESA-7 [excluding tamoxifen arm], X2107 in advanced breast cancer",
    "[ABC]; X1101 and X2101 in advanced solid tumors/lymphomas; Ji 2026).",
    "The endpoint is change from baseline in Fridericia-corrected QT interval",
    "(DeltaQTcF, ms), modeled as a linear function of log(CP_RIB_NGML /",
    "median_conc + 1), centered baseline QTcF (QTC_BL - 413 ms), combination",
    "partner (NSAI reference vs fulvestrant vs monotherapy), patient",
    "population (EBC reference vs non-EBC ABC/AC, +5.37 ms shift), and",
    "combination-by-log-concentration interaction. Typical-value model only:",
    "patient random-effect variance and residual SD are not reported in Ji",
    "2026 Table 2, so addSd is set to 0. The pooled median concentration",
    "(737.6 ng/mL) is not printed in the text and is algebraically back-solved",
    "from the eight EBC predictions in Table 3 (verified against AMALEE in",
    "Table 5 and Figure 2). PD-only model: ribociclib plasma concentration is",
    "supplied as covariate CP_RIB_NGML (ng/mL). Companion popPK model:",
    "Ji_2026_ribociclib.",
    sep = " "
  )
  reference <- paste(
    "Ji Y, Wang C, Combes FP, Ho YY, Fasching PA, Untch M, Zarate JP,",
    "Crown J. Quantitative Pharmacology Justifying Ribociclib Dose in Early",
    "Breast Cancer. Clin Pharmacokinet. 2026;65(8):1217-1228.",
    "doi:10.1007/s40262-026-01643-3.",
    "Updates the prior ABC/AC PK-QTcF analysis of Ji Y, Darstein C, Yang S,",
    "Quinlan M, Chakravartty A, Zarate JP, et al. J Clin Pharmacol.",
    "2023;63(12):1359-1370. doi:10.1002/jcph.2310.",
    sep = " "
  )
  vignette <- "Ji_2026_ribociclib"
  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external ribociclib plasma-concentration covariate)",
    concentration = "(observation QTcF is the change from baseline in the Fridericia-corrected QT interval, DeltaQTcF, in ms; driving covariate CP_RIB_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_RIB_NGML = list(
      description = "Instantaneous total ribociclib plasma concentration at the time of each ECG observation, supplied as a time-varying covariate from observed plasma samples or an external PK model such as Ji_2026_ribociclib.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the log-transformed exposure predictor",
        "log(CP_RIB_NGML / 737.6 + 1) (Ji 2026 Table 2 and Figure 2).",
        "The pooled dataset median concentration (737.6 ng/mL) is not printed",
        "in the article or supplement and was algebraically back-solved from",
        "all eight rows of Table 3 (individual row solutions 734.95-739.39,",
        "mean 737.60, SD 1.30 ng/mL), independently matching AMALEE in Table 5",
        "(20.7 ms) and both curves in Figure 2 across 0-3500 ng/mL.",
        "Set to 0 at pre-dose / zero concentration.",
        sep = " "
      ),
      source_name = "concentration"
    ),
    QTC_BL = list(
      description = "Patient baseline Fridericia-corrected QT interval (QTcF), centered on the pooled 8-study median of 413.00 ms (Ji 2026 Table S4).",
      units = "ms",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per patient. Enters additively as cov_qtc_bl_e0 * (QTC_BL - 413.00)",
        "(Table 2 footnote: 'Baseline QTcF was adjusted as baseline QTcF - median",
        "baseline QTcF'). Table S4 reports pooled N = 1372 median = 413.00 ms",
        "(mean 413.38, SD 17.600, range 354.3-463.5 ms) and NATALEE median =",
        "419.00 ms (used in Table 3 footnote b).",
        sep = " "
      ),
      source_name = "baseline QTcF"
    ),
    CONMED_FULVESTRANT = list(
      description = "Binary indicator for concomitant fulvestrant combination therapy (1 = ribociclib + fulvestrant, 0 = otherwise; reference is NSAI [letrozole or anastrozole] when both CONMED_FULVESTRANT and CONMED_ANTINEO_NONE are 0).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (NSAI combination when CONMED_ANTINEO_NONE = 0)",
      notes = paste(
        "Mutually exclusive with CONMED_ANTINEO_NONE. Modifies both the",
        "DeltaQTcF intercept (-0.60 ms) and the log-concentration slope",
        "(+2.87 ms) relative to ribociclib + NSAI (Ji 2026 Table 2).",
        sep = " "
      ),
      source_name = "Combination = Fulvestrant"
    ),
    CONMED_ANTINEO_NONE = list(
      description = "Binary indicator for ribociclib monotherapy with no concomitant endocrine/antineoplastic combination partner (1 = no combination, 0 = combination with NSAI or fulvestrant).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (NSAI combination when CONMED_FULVESTRANT = 0)",
      notes = paste(
        "Mutually exclusive with CONMED_FULVESTRANT. Modifies both the",
        "DeltaQTcF intercept (-7.84 ms) and the log-concentration slope",
        "(+4.94 ms) relative to ribociclib + NSAI (Ji 2026 Table 2).",
        sep = " "
      ),
      source_name = "Combination = No combination"
    ),
    TUMTP_NON_EBC = list(
      description = "Binary indicator for patient disease population: 1 = non-early breast cancer (advanced breast cancer or advanced solid tumors/lymphomas), 0 = early breast cancer (EBC, NATALEE).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Early breast cancer)",
      notes = paste(
        "Time-fixed per patient. Adds +5.37 ms (90% CI 3.26-7.49, p < 0.001)",
        "to the DeltaQTcF intercept in non-EBC patients relative to EBC",
        "patients at the same ribociclib plasma concentration (Ji 2026 Table 2).",
        sep = " "
      ),
      source_name = "Population = Non-early breast cancer"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age (screened as <40, 40 to <65, and >=65 years)",
      units = "years",
      type = "continuous",
      notes = "Evaluated during stepwise covariate selection (p > 0.01 threshold) and removed; no coefficient reported (Ji 2026 Results 'Exposure-Response Analysis for QTcF Prolongation'). Pooled Table S3 mean 57.4 (SD 12.3), median 58.0, range 22-96 years."
    ),
    SEXF = list(
      description = "Biological sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened (male vs female) and removed (p > 0.01); no coefficient reported (Ji 2026 Results). Pooled Table S3: 1297 female (94.5%), 75 male (5.5%)."
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator (1 = Asian, 0 = non-Asian)",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Asian vs non-Asian) and removed (p > 0.01); no coefficient reported (Ji 2026 Results). Pooled Table S3: 178 Asian (13.0%), 1194 non-Asian (87.0%)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1372L,
    n_studies = 8L,
    age_range = "22-96 years (mean 57.4, SD 12.3; median 58.0; <40: 8.2%, 40-<65: 60.0%, >=65: 31.8%; Table S3)",
    weight_range = "34.2-158.8 kg (mean 70.9, SD 15.9; median 69.0; n = 1367; Table S3)",
    sex_female_pct = 94.5,
    race_ethnicity = c(Non_Asian = 87.0, Asian = 13.0),
    disease_state = "HR+/HER2- early breast cancer (NATALEE, n = 117), HR+/HER2- advanced breast cancer (AMALEE n = 336, MONALEESA-2 n = 75, MONALEESA-3 n = 425, MONALEESA-7 n = 203, X2107 n = 47), and advanced solid tumors or lymphomas (X1101 n = 17, X2101 n = 152)",
    dose_range = "Ribociclib 50-1200 mg orally once daily (3 weeks on / 1 week off; continuous dosing also included from X1101 and X2101; tamoxifen arm of MONALEESA-7 excluded)",
    regions = "Multinational (pooled phase I-III Novartis ribociclib studies)",
    notes = paste(
      "Pooled PK-electrocardiogram set of 1372 patients across 8 studies",
      "(Tables S1, S3, S4). Baseline QTcF overall mean (SD) 413.38 (17.600) ms,",
      "median 413.00 ms (Q1-Q3 401.67-426.33, range 354.3-463.5 ms; Table S4).",
      "ECOG PS 0: 856 (62.4%), PS 1: 514 (37.5%), missing: 2 (0.1%) (Table S3).",
      "Matched ribociclib concentrations and DeltaQTcF analyzed by linear",
      "mixed-effects modeling with patient as a random effect; model selected",
      "by lowest AIC with p <= 0.01 retention threshold (Methods).",
      sep = " "
    )
  )

  ini({
    # Fixed-effect coefficients from Ji 2026 Table 2 ('Coefficient estimates of
    # covariates in the ribociclib pharmacokinetic-QTcF model'). All parameters
    # are on the linear DeltaQTcF (ms) scale.
    e0 <- 1.76
    label("Intercept on DeltaQTcF for EBC + NSAI at median baseline QTcF and C = 0 (ms)")
    # Table 2 'Intercept' = 1.76 (90% CI -0.30 to 3.82, SE 1.25, p = 0.160)

    cov_qtc_bl_e0 <- -0.23
    label("Effect of centered baseline QTcF on DeltaQTcF intercept (ms/ms)")
    # Table 2 'Baseline QTcF' = -0.23 (90% CI -0.26 to -0.20, SE 0.02, p < 0.001)

    cov_conmed_fulvestrant_e0 <- -0.60
    label("Intercept shift on DeltaQTcF for fulvestrant vs NSAI combination (ms)")
    # Table 2 'Combination: Fulvestrant' = -0.60 (90% CI -2.49 to 1.30, SE 1.15, p = 0.603)

    cov_conmed_antineo_none_e0 <- -7.84
    label("Intercept shift on DeltaQTcF for monotherapy vs NSAI combination (ms)")
    # Table 2 'Combination: No combination' = -7.84 (90% CI -9.87 to -5.81, SE 1.23, p < 0.001)

    cov_tumtp_non_ebc_e0 <- 5.37
    label("Intercept shift on DeltaQTcF for non-EBC vs EBC population (ms)")
    # Table 2 'Population: Non-early breast cancer' = 5.37 (90% CI 3.26-7.49, SE 1.29, p < 0.001)

    slope <- 11.09
    label("Slope of DeltaQTcF on log(C / median_C + 1) for NSAI reference (ms)")
    # Table 2 'Slope - Log(concentration)' = 11.09 (90% CI 9.76-12.41, SE 0.80, p < 0.001)

    cov_conmed_fulvestrant_slope <- 2.87
    label("Log-concentration slope interaction for fulvestrant vs NSAI (ms)")
    # Table 2 'Log(concentration) *fulvestrant' = 2.87 (90% CI 0.98-4.75, SE 1.15, p = 0.012)

    cov_conmed_antineo_none_slope <- 4.94
    label("Log-concentration slope interaction for monotherapy vs NSAI (ms)")
    # Table 2 'Log(concentration) *no combination' = 4.94 (90% CI 3.37-6.50, SE 0.95, p < 0.001)

    # Patient random-effect variance and residual error SD are not reported in
    # Ji 2026 Table 2 or the supplement; encoded as typical-value model only.
    addSd <- fixed(0)
    label("Additive residual error SD on DeltaQTcF; not published in source (ms)")
    # Residual error SD and patient random intercept SD not published in Ji 2026
  })

  model({
    # Reference constants for covariate centering / scaling:
    # - Pooled 8-study median baseline QTcF = 413.00 ms (Ji 2026 Table S4).
    # - Pooled median ribociclib concentration = 737.6 ng/mL (not printed;
    #   back-solved from the 8 Table 3 EBC predictions, range 735.0-739.4 ng/mL).
    qtc_bl_ref   <- 413.00
    conc_med_ref <- 737.6

    log_conc <- log(CP_RIB_NGML / conc_med_ref + 1)

    e0_i <- e0 +
      cov_qtc_bl_e0 * (QTC_BL - qtc_bl_ref) +
      cov_conmed_fulvestrant_e0 * CONMED_FULVESTRANT +
      cov_conmed_antineo_none_e0 * CONMED_ANTINEO_NONE +
      cov_tumtp_non_ebc_e0 * TUMTP_NON_EBC

    slope_i <- slope +
      cov_conmed_fulvestrant_slope * CONMED_FULVESTRANT +
      cov_conmed_antineo_none_slope * CONMED_ANTINEO_NONE

    # Predicted change from baseline in QTcF (DeltaQTcF, ms)
    QTcF <- e0_i + slope_i * log_conc
    QTcF ~ add(addSd)
  })
}
