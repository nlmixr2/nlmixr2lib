Kassir_2022_etrolizumab_hickory_maintenance_clinrem <- function() {
  description <- paste0(
    "Landmark binomial logistic exposure-response model for CLINICAL ",
    "REMISSION at the END OF MAINTENANCE (week 66) in TNF-experienced ",
    "adults with moderately-to-severely active ulcerative colitis who ",
    "achieved clinical response to induction etrolizumab (Kassir 2022, ",
    "n = 226, cohorts 1 and 2 of the phase 3 HICKORY study, NCT02100696, ",
    "re-randomized 1:1 to etrolizumab 105 mg SC Q4W or placebo for 52 ",
    "weeks). Clinical remission is a total Mayo Clinic Score (MCS) <= 2 ",
    "with all individual subscores <= 1 and a rectal bleeding subscore of ",
    "0. The etrolizumab exposure slope is statistically significant ",
    "(0.149 log-odds per ug/mL, RSE 45%, P = 0.028); none of the five ",
    "prespecified baseline covariates (fecal calprotectin, MCS, CRP, ",
    "albumin, smoking status) reached significance, and all five are ",
    "retained in the full covariate model. There is no PK layer and no ",
    "ODE -- the exposure metric enters as the CTROUGH data column, the ",
    "individual predicted week-4 trough of INDUCTION from the companion ",
    "population PK model modellib('Moein_2022_etrolizumab'). One of eight ",
    "landmark models in the Kassir_2022_etrolizumab_* family."
  )
  reference <- paste(
    "Kassir N, Zhu R, Moein A, Langenhorst J, Ribbing J, Zhang R, Tang MT,",
    "Oh YS, Zhang W.",
    "Exposure-response relationships of etrolizumab in patients with",
    "moderately-to-severely active ulcerative colitis.",
    "CPT Pharmacometrics Syst Pharmacol. 2022;11(9):1234-1243.",
    "doi:10.1002/psp4.12840.",
    "Coefficients from Supplementary Table S7 ('Remission /",
    "Covariate-adjusted model' column); exposure slope also printed",
    "(truncated to two decimals, 0.14) in main-text Table 1.",
    "Study-cohort baseline medians from Supplementary Tables S3 and S4.",
    "Exposure metric supplied by the companion population PK model",
    "Moein et al. (2022) CPT Pharmacometrics Syst Pharmacol",
    "11(9):1244-1255, doi:10.1002/psp4.12846; see",
    "modellib('Moein_2022_etrolizumab').",
    sep = " "
  )
  vignette <- "Kassir_2022_etrolizumab"
  units <- list(
    time = "n/a (static landmark logistic regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH covariate column)",
    concentration = "prob_clinrem (probability of clinical remission at end of maintenance, 0-1)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Individual predicted etrolizumab serum trough concentration at week 4 of INDUCTION (Ctrough,wk4)",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "TOTAL etrolizumab serum concentration at week 4 (day 28) of ",
        "INDUCTION, entering the logit LINEARLY and UNCENTERED so that ",
        "logite0 is the logit at zero exposure (patients re-randomized to ",
        "placebo for maintenance take CTROUGH = 0). Kassir 2022 retained ",
        "Ctrough,wk4 of induction for maintenance analyses because it was ",
        "highly correlated with maintenance week-4 trough (r^2 > 0.93) and ",
        "steady-state trough/average concentration (r^2 > 0.94), while ",
        "avoiding confounding from time-decreasing clearance. Obtain by ",
        "solving a single 105 mg SC dose to day 28 with ",
        "modellib('Moein_2022_etrolizumab')."
      ),
      source_name = "Ctrough,wk4"
    ),
    SCORE_CALPRO = list(
      description = "Baseline fecal calprotectin concentration",
      units = "ug/g",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Prespecified potentially confounding baseline covariate in ug/g ",
        "stool (= mg/kg stool). Coefficient (+0.00335) acts per 1000 ug/g ",
        "(= 1 mg/g), so model() applies (SCORE_CALPRO - 1490) / 1000, ",
        "centered at the HICKORY maintenance median of 1490 ug/g ",
        "(Table S3; N = 201, mean 2940, SD 4320, range 49.0-28800 ug/g)."
      ),
      source_name = "FeCal"
    ),
    SCORE_MAYO = list(
      description = "Baseline total (full) Mayo Clinic Score (MCS)",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Prespecified prognostic baseline covariate (total MCS, range ",
        "0-12). Centered at the HICKORY maintenance median of 9.00 ",
        "(Table S3; N = 226, mean 8.82, SD 1.62, range 4.00-12.0): ",
        "cov_mcs_clinrem * (SCORE_MAYO - 9.00). Not statistically ",
        "significant in maintenance (RSE 110%), retained per the full ",
        "covariate model."
      ),
      source_name = "MCS"
    ),
    CRP = list(
      description = "Baseline serum C-reactive protein (standard assay)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Prespecified potentially confounding baseline covariate (standard ",
        "CRP assay). Centered at the HICKORY maintenance median of ",
        "4.13 mg/L (Table S3; N = 221, mean 8.61, SD 13.6, range ",
        "0.200-143 mg/L): cov_crp_clinrem * (CRP - 4.13). Not statistically ",
        "significant (RSE 140%), retained per the full covariate model."
      ),
      source_name = "CRP"
    ),
    ALB = list(
      description = "Baseline serum albumin concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Prespecified potentially confounding baseline covariate. Centered ",
        "at the HICKORY maintenance median of 41.0 g/L (Table S3; N = 226, ",
        "mean 40.4, SD 3.57, range 27.0-50.0 g/L): ",
        "cov_alb_clinrem * (ALB - 41.0). Not statistically significant ",
        "(RSE 85%), retained per the full covariate model."
      ),
      source_name = "Albumin"
    ),
    SMOKE_NEVER = list(
      description = "Never-smoker indicator at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (never smoker) -- the paper's mode reference category, which is the implicit complement of former + current in the canonical pair",
      notes = paste0(
        "Paired with SMOKE_CURRENT; Kassir 2022 uses never smoked as ",
        "reference (Table S4: 151/226 = 66.8% never, 64 = 28.3% previous, ",
        "11 = 4.87% current). The former-smoker indicator is derived ",
        "inside model() as (1 - SMOKE_NEVER - SMOKE_CURRENT) so published ",
        "coefficients and intercept remain unchanged."
      ),
      source_name = "Smoking status"
    ),
    SMOKE_CURRENT = list(
      description = "Current-smoker indicator at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not a current smoker); effect is stated versus never smoker, so SMOKE_NEVER must be supplied alongside it",
      notes = paste0(
        "Log-odds shift for current smoker versus never smoker (+0.509, ",
        "RSE 140%; not statistically significant). Paired with SMOKE_NEVER."
      ),
      source_name = "Smoking status"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 226L,
    n_studies = 1L,
    n_observations = "226 binary outcome records, one per patient (landmark analysis at week 66 end of maintenance)",
    age_range = "18.0-75.0 years",
    age_median = "39.0 years",
    weight_range = "42.0-141 kg",
    weight_median = "74.1 kg",
    sex_female_pct = 56.2,
    disease_state = "Moderately-to-severely active ulcerative colitis, TNF inhibitor experienced, with clinical response at week 14 of induction (responder-enriched); baseline MCS median 9.00 (range 4.00-12.0)",
    dose_range = "Placebo or etrolizumab 105 mg SC Q4W (re-randomized 1:1) over a 52-week maintenance phase after 14-week induction on etrolizumab 105 mg SC Q4W",
    regions = "Multinational (HICKORY, NCT02100696)",
    notes = paste0(
      "Responder-enriched maintenance set from HICKORY cohorts 1 and 2 ",
      "(Tables S3 and S4, N = 226; weight N = 225, CRP N = 221, FeCal ",
      "N = 201). Placebo-induction responders continuing blinded placebo ",
      "were not re-randomized and are excluded. Disease extension: 52.2% ",
      "left-sided colitis (118), 47.3% extensive/pancolitis (107), ",
      "0.442% missing (1). Smoking status: 66.8% never (151), 28.3% ",
      "previous (64), 4.87% current (11). 100% TNF-experienced."
    )
  )

  ini({
    # ==================================================================
    # Kassir 2022 Supplementary Table S7, 'Remission / Covariate-adjusted
    # model' column (HICKORY maintenance, TNF-experienced, N = 226).
    # Intercept is on the probability scale (0.157) and logit-transformed
    # here; all other coefficients are on the log-odds scale.
    # ==================================================================
    logite0 <- logit(0.157); label("Logit of the probability of clinical remission at end of maintenance for the reference placebo patient (unitless)")  # Table S7: Intercept = 0.157 (RSE 19%, P < 0.01), probability scale

    # ----- Exposure slope (log-odds per ug/mL) -----
    cov_ctrough_clinrem <- 0.149; label("Log-odds of clinical remission at end of maintenance per ug/mL of induction week-4 trough (unitless)")  # Table S7 'ER effect' = 0.149 (RSE 45%, P < 0.05); Table 1 prints truncated 0.14 (RSE 45.3%, P = 0.028)

    # ----- Full covariate model effects on the logit -----
    cov_fecal_clinrem        <-  0.00335; label("Log-odds shift per 1000 ug/g (1 mg/g) of baseline fecal calprotectin above 1490 ug/g (unitless)")  # Table S7 'FeCal effect' = 0.00335 (RSE 1300%)
    cov_mcs_clinrem          <- -0.0976;  label("Log-odds shift per baseline Mayo Clinic Score point above 9.00 (unitless)")                        # Table S7 'MCS effect' = -0.0976 (RSE 110%)
    cov_crp_clinrem          <- -0.0173;  label("Log-odds shift per mg/L of baseline CRP above 4.13 mg/L (unitless)")                               # Table S7 'CRP effect' = -0.0173 (RSE 140%)
    cov_alb_clinrem          <- -0.0685;  label("Log-odds shift per g/L of baseline albumin above 41.0 g/L (unitless)")                             # Table S7 'Albumin effect' = -0.0685 (RSE 85%)
    cov_smokeformer_clinrem  <-  0.149;   label("Log-odds shift for former vs never smokers (unitless)")                                            # Table S7 'Previous smoker' = 0.149 (RSE 250%)
    cov_smokecurrent_clinrem <-  0.509;   label("Log-odds shift for current vs never smokers (unitless)")                                           # Table S7 'Current smoker' = 0.509 (RSE 140%)

    # ----- No between-subject variability, no residual error -----
    addSd_prob_clinrem <- fixed(0.001); label("Placeholder additive residual SD on event probability; Bernoulli source likelihood; not published (fraction)")  # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_clinrem <-
      logite0 +
      cov_ctrough_clinrem * CTROUGH +
      cov_fecal_clinrem * (SCORE_CALPRO - 1490) / 1000 +
      cov_mcs_clinrem * (SCORE_MAYO - 9.00) +
      cov_crp_clinrem * (CRP - 4.13) +
      cov_alb_clinrem * (ALB - 41.0) +
      cov_smokeformer_clinrem * (1 - SMOKE_NEVER - SMOKE_CURRENT) +
      cov_smokecurrent_clinrem * SMOKE_CURRENT

    prob_clinrem <- expit(logit_clinrem)

    prob_clinrem ~ add(addSd_prob_clinrem)
  })
}
