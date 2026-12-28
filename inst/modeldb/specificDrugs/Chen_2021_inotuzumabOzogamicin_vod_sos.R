Chen_2021_inotuzumabOzogamicin_vod_sos <- function() {
  description <- paste0(
    "Static landmark binomial logistic exposure-safety model for Hepatic Event ",
    "Adjudication Board (HEAB)-assessed veno-occlusive disease / sinusoidal ",
    "obstruction syndrome (VOD/SOS, any severity) in adults with relapsed or ",
    "refractory CD22-positive B-cell acute lymphoblastic leukemia (ALL) ",
    "treated with inotuzumab ozogamicin (InO) (Chen 2021, n = 234 pooled from ",
    "phase I/II Study 1010 and phase III INO-VATE). The probability of ",
    "HEAB-assessed VOD/SOS is expit(logit_ref + cov_alt_logit * ALT + ",
    "cov_tbili_logit * (TBILI / 17.1) + cov_hct_post_logit * HCT_POST + ",
    "cov_auc_inotuzumab_ozogamicin_logit * log(AUC_INOTUZUMAB_OZOGAMICIN)), ",
    "where AUC_INOTUZUMAB_OZOGAMICIN is the individual cycle-1 cumulative ",
    "plasma AUC of InO (cAUCP1, in ug*h/mL = 10^3 ng*h/mL) derived from the ",
    "upstream Garrett 2019 population PK model ",
    "(modellib('Garrett_2019_inotuzumab')), ALT (U/L) and TBILI (umol/L, ",
    "converted inline to mg/dL via TBILI / 17.1 to match the paper's units) ",
    "are base-model hepatic laboratory covariates retained regardless of ",
    "statistical significance, and HCT_POST indicates post-therapy HSCT. ",
    "HEAB-assessed VOD/SOS was the only safety endpoint showing a ",
    "statistically significant positive exposure-response relationship with ",
    "InO (alpha = 0.05). Fitted with R glm(family = 'binomial') (version ",
    "3.0.2). No PK layer, no ODE, no between-subject random effects, and no ",
    "residual error (Bernoulli likelihood; a fixed placeholder additive SD is ",
    "included for rxode2 compatibility). Sibling models from the same paper: ",
    "Chen_2021_inotuzumabOzogamicin_crcri_er, ",
    "Chen_2021_inotuzumabOzogamicin_mrd_er, ",
    "Chen_2021_inotuzumabOzogamicin_crcri_trt, and ",
    "Chen_2021_inotuzumabOzogamicin_mrd_trt."
  )
  reference <- paste(
    "Chen J, Haughey M, Vandendries E, DeAngelo DJ, Kantarjian HM, Ruiz-Garcia A.",
    "Characterization of the Relationship of Inotuzumab Ozogamicin Exposure With",
    "Efficacy and Safety End Points in Adults With Relapsed or Refractory Acute",
    "Lymphoblastic Leukemia. Clin Transl Sci. 2021;14(1):184-193.",
    "doi:10.1111/cts.12841.",
    "Individual InO exposure metrics derive from the upstream population PK",
    "model: Garrett M, Ruiz-Garcia A, Parivar K, Hee B, Boni J.",
    "J Pharmacokinet Pharmacodyn. 2019;46(3):211-222.",
    "doi:10.1007/s10928-018-9614-9; see modellib('Garrett_2019_inotuzumab').",
    sep = " "
  )
  vignette <- "Chen_2021_inotuzumabOzogamicin"

  units <- list(
    time = "n/a (static landmark exposure-safety model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_INOTUZUMAB_OZOGAMICIN covariate column)",
    concentration = "prob_vod_sos (probability of HEAB-assessed VOD/SOS, 0-1; AUC_INOTUZUMAB_OZOGAMICIN in ug*h/mL)"
  )

  covariateData <- list(
    AUC_INOTUZUMAB_OZOGAMICIN = list(
      description = "Individual model-predicted cumulative plasma AUC of inotuzumab ozogamicin over the first cycle of treatment (cAUCP1). Supplied as data from the upstream Garrett 2019 population PK model.",
      units = "ug*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Chen 2021 Methods, Table 3, and Figure 1c. Enters on the natural-log ",
        "scale and uncentred: log(AUC_INOTUZUMAB_OZOGAMICIN) with input in ",
        "ug*h/mL (= 10^3 ng*h/mL; must be strictly positive). Figure 1c's x-axis ",
        "spans 0 to 60 in 10^3 ng*h/mL (axis label prints '10^3 ng/mL', ",
        "omitting '*h'), consistent with Garrett 2019's typical cycle-1 cumulative ",
        "AUC (~16.9 ug*h/mL at 1.8 mg/m^2/cycle). Do NOT supply ng*h/mL, which would ",
        "shift log(AUC) by +6.91."
      ),
      source_name = "cAUCP1"
    ),
    ALT = list(
      description = "Baseline serum alanine aminotransferase concentration.",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Included in the base safety model and retained regardless of ",
        "statistical significance (Chen 2021 Methods p. 185; Table 3 P = 0.8132). ",
        "Enters linearly and uncentred in U/L. Table 1 InO cohorts: Study 1010 ",
        "median 36.0 (range 5.0-161.0) U/L, INO-VATE InO median 31.0 (range ",
        "5.0-138.0) U/L."
      ),
      source_name = "BALT"
    ),
    TBILI = list(
      description = "Baseline serum total bilirubin concentration.",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Canonical TBILI is in SI umol/L; Chen 2021 reports total bilirubin in ",
        "mg/dL (Table 1 InO cohorts: median 0.5, range 0.1-2.2 mg/dL) and ",
        "fitted the coefficient 0.086 per mg/dL (Table 3, OR = 1.090, ",
        "P = 0.9099; base-model safety covariate retained regardless of ",
        "significance). model() converts inline via tbili_mgdL <- TBILI / 17.1 ",
        "(1 mg/dL = 17.1 umol/L) so the published coefficient is preserved ",
        "verbatim."
      ),
      source_name = "BBIL"
    ),
    HCT_POST = list(
      description = "Post-therapy hematopoietic stem cell transplantation indicator: 1 = received HSCT after inotuzumab ozogamicin therapy, 0 = did not.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (did not receive post-therapy HSCT)",
      notes = paste0(
        "Chen 2021 Table 3 and Figure 1c: statistically significant predictor ",
        "of HEAB-assessed VOD/SOS (OR = 7.197, 95% CI 2.2600-32.1036, ",
        "P = 0.0026). In Table 1, 24/72 (33%) of Study 1010 patients and ",
        "77/162 (48%) of INO-VATE InO patients (101/234 = 43.2% pooled) ",
        "proceeded to post-therapy HSCT."
      ),
      source_name = "Post-therapy HSCT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Baseline age",
      units = "years",
      type = "continuous",
      notes = "Screened in the full safety covariate model (Chen 2021 Methods) and eliminated during backward selection at alpha = 0.01; not retained."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in the full safety covariate model (Chen 2021 Methods) and eliminated during backward selection at alpha = 0.01; not retained."
    ),
    BSA_BASE = list(
      description = "Baseline body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Screened in the full safety covariate model (Chen 2021 Methods) and eliminated during backward selection at alpha = 0.01; not retained."
    ),
    AST = list(
      description = "Baseline serum aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened in the full safety covariate model (Chen 2021 Methods) and eliminated during backward selection at alpha = 0.01; not retained."
    ),
    ALP = list(
      description = "Baseline alkaline phosphatase",
      units = "U/L",
      type = "continuous",
      notes = "Screened in the full safety covariate model (Chen 2021 Methods) and eliminated during backward selection at alpha = 0.01; not retained."
    ),
    HCT_PRIOR = list(
      description = "Prior study hematopoietic stem cell transplant indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in the full safety covariate model (Chen 2021 Methods) and eliminated during backward selection at alpha = 0.01; not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 234L,
    n_studies = 2L,
    n_observations = "234 binary HEAB-assessed VOD/SOS records (one per patient; landmark analysis, no repeated measures)",
    age_range = "20-79 years (Study 1010 median 45.0, range 20-79; INO-VATE InO median 46.5, range 20-78; Chen 2021 Table 1)",
    weight_range = "30.9-153.5 kg (Chen 2021 Table 1 InO cohorts)",
    bsa_range = "1.3-2.8 m^2 (Chen 2021 Table 1 InO cohorts)",
    sex_female_pct = 39.7,
    race_ethnicity = c(White = 70.5, Black = 2.6, Asian = 15.8, Other = 11.1),
    disease_state = "Adults with relapsed or refractory CD22-positive B-cell ALL. Endpoint is any-severity veno-occlusive disease / sinusoidal obstruction syndrome adjudicated by the Hepatic Event Adjudication Board (HEAB) (Supplementary Text S1).",
    dose_range = "Study 1010 (n = 72): 1.2-1.8 mg/m^2/cycle or 0.8 + 0.5 + 0.5 mg/m^2 on days 1, 8, 15 of 28-day cycles. INO-VATE InO (n = 162): 0.8 + 0.5 + 0.5 mg/m^2 on days 1, 8, 15 of 21-28-day cycles (Supplementary Text S1).",
    regions = "Multi-regional (global Study 1010 NCT01363297 and phase III INO-VATE NCT01564784)",
    notes = paste0(
      "Demographics pooled from Chen 2021 Table 1 (n = 234 InO-treated). ",
      "Post-therapy HSCT occurred in 101/234 (43.2%) patients; among patients ",
      "proceeding to HSCT in INO-VATE, 23% treated with InO developed VOD/SOS ",
      "vs 9% in control (Discussion p. 191). Final model goodness of fit ",
      "(Table 3): delta D = 21.706, Hosmer-Lemeshow P = 0.469. Note that the ",
      "prose equation on p. 188 misprints the BALT coefficient as 0.02; ",
      "Table 3 (Estimate 0.002, OR 1.002, 95% CI -0.0171 to 0.0190) and ",
      "Figure 1c confirm 0.002 is the fitted value."
    )
  )

  ini({
    # ==================================================================
    # Chen 2021 Table 3 ('Exposure-response analysis with HEAB-assessed
    # VOD/SOS as safety endpoint and cAUCP1 as exposure metric'):
    #   Logit(P) = -6.310 + 0.002 * BALT + 0.086 * BBIL
    #              + 1.974 * Post-therapy HSCT + 1.008 * log(cAUCP1)
    #
    # Note: the displayed equation on p. 188 prints '0.02 * BALT', which
    # is a typesetter typo; Table 3 prints Estimate = 0.002, OR = 1.002
    # (exp(0.002) = 1.0020 vs exp(0.02) = 1.0202), and Figure 1c matches
    # 0.002 (at cAUCP1 = 60 ug*h/mL, median BALT = 32 U/L, BBIL = 0.5
    # mg/dL, HSCT = 1: P = 0.475 with 0.002 vs 0.616 with 0.02; Figure 1c
    # shows ~0.48). All five coefficients were estimated by R glm().
    # ==================================================================
    logit_ref                         <- -6.310 ; label("Logit of HEAB-assessed VOD/SOS at cAUCP1 = 1 ug*h/mL, ALT = 0, TBILI = 0, no post-therapy HSCT (unitless)") # Chen 2021 Table 3, VOD/SOS ER model, Intercept = -6.310 (P = 0.0002)
    cov_alt_logit                       <-  0.002 ; label("Log-odds of HEAB-assessed VOD/SOS per 1 U/L increase in baseline ALT (unitless)")                          # Chen 2021 Table 3, VOD/SOS ER model, 'Baseline ALT' = 0.002 (OR 1.002, P = 0.8132; p. 188 text misprints 0.02)
    cov_tbili_logit                     <-  0.086 ; label("Log-odds of HEAB-assessed VOD/SOS per 1 mg/dL increase in baseline total bilirubin (unitless)")              # Chen 2021 Table 3, VOD/SOS ER model, 'Baseline bilirubin' = 0.086 (OR 1.090, P = 0.9099)
    cov_hct_post_logit                  <-  1.974 ; label("Log-odds shift of HEAB-assessed VOD/SOS for post-therapy HSCT vs no post-therapy HSCT (unitless)")           # Chen 2021 Table 3, VOD/SOS ER model, 'Post-therapy HSCT' = 1.974 (OR 7.197, P = 0.0026)
    cov_auc_inotuzumab_ozogamicin_logit <-  1.008 ; label("Log-odds of HEAB-assessed VOD/SOS per unit increase in natural-log cycle-1 InO AUC (unitless)")              # Chen 2021 Table 3, VOD/SOS ER model, 'Log(cAUCP1)' = 1.008 (OR 2.741, P = 0.0424)

    # ==================================================================
    # Source likelihood is Bernoulli (no residual variance estimated).
    # Placeholder fixed additive residual SD for rxode2 compatibility.
    # ==================================================================
    addSd_prob_vod_sos <- fixed(0.001) ; label("Placeholder additive residual SD on typical-value VOD/SOS probability; source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Convert canonical SI TBILI (umol/L) to US-convention mg/dL to match
    # Chen 2021 Table 1 and Table 3's slope per mg/dL (1 mg/dL = 17.1 umol/L).
    tbili_mgdL <- TBILI / 17.1

    # Linear predictor (Chen 2021 Table 3).
    # AUC_INOTUZUMAB_OZOGAMICIN is in ug*h/mL (= 10^3 ng*h/mL), natural log.
    logit_vod_sos <- logit_ref +
      cov_alt_logit * ALT +
      cov_tbili_logit * tbili_mgdL +
      cov_hct_post_logit * HCT_POST +
      cov_auc_inotuzumab_ozogamicin_logit * log(AUC_INOTUZUMAB_OZOGAMICIN)

    prob_vod_sos <- expit(logit_vod_sos)

    # Deterministic probability of HEAB-assessed VOD/SOS. Downstream callers
    # can sample binary outcomes with rbinom(n, 1, prob_vod_sos).
    prob_vod_sos ~ add(addSd_prob_vod_sos)
  })
}
