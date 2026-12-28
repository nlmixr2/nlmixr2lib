Kassir_2022_etrolizumab_laurel_maintenance_clinrem <- function() {
  description <- paste0(
    "Landmark binomial logistic exposure-response model for CLINICAL ",
    "REMISSION at the END OF MAINTENANCE (week 62) in TNF-naive adults ",
    "with moderately-to-severely active ulcerative colitis who achieved ",
    "clinical response to open-label induction etrolizumab (Kassir 2022, ",
    "n = 210, phase 3 LAUREL study, NCT02165215, re-randomized 1:1 to ",
    "etrolizumab 105 mg SC Q4W or placebo for 52 weeks). Clinical ",
    "remission is a total Mayo Clinic Score (MCS) <= 2 with all ",
    "individual subscores <= 1 and a rectal bleeding subscore of 0. This ",
    "is the ONLY analysis of the eight in Kassir 2022 where the ",
    "etrolizumab exposure slope did NOT reach statistical significance ",
    "(0.112 log-odds per ug/mL, RSE 55%, P = 0.069); none of the five ",
    "prespecified baseline covariates reached significance either, and ",
    "all five are retained in the full covariate model. There is no PK ",
    "layer and no ODE -- the exposure metric enters as the CTROUGH data ",
    "column, the individual predicted week-4 trough of INDUCTION from ",
    "the companion population PK model modellib('Moein_2022_etrolizumab'). ",
    "One of eight landmark models in the Kassir_2022_etrolizumab_* family."
  )
  reference <- paste(
    "Kassir N, Zhu R, Moein A, Langenhorst J, Ribbing J, Zhang R, Tang MT,",
    "Oh YS, Zhang W.",
    "Exposure-response relationships of etrolizumab in patients with",
    "moderately-to-severely active ulcerative colitis.",
    "CPT Pharmacometrics Syst Pharmacol. 2022;11(9):1234-1243.",
    "doi:10.1002/psp4.12840.",
    "Coefficients from Supplementary Table S8 ('Remission /",
    "Covariate-adjusted model' column); exposure slope also printed",
    "(truncated to two decimals, 0.11) in main-text Table 1.",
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
        "logite0 is the logit at zero exposure (placebo maintenance arm ",
        "takes CTROUGH = 0). Obtain by solving a single 105 mg SC dose to ",
        "day 28 with modellib('Moein_2022_etrolizumab')."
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
        "stool (= mg/kg stool). Coefficient (-0.364) acts per 1000 ug/g ",
        "(= 1 mg/g), so model() applies (SCORE_CALPRO - 990) / 1000, ",
        "centered at the LAUREL maintenance median of 990 ug/g (Table S3; ",
        "N = 194, mean 2350, SD 3950, range 30.0-28800 ug/g; Figure 4 ",
        "caption gives 50th percentile 990.5 ug/g)."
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
        "0-12). Centered at the LAUREL maintenance median of 8.00 ",
        "(Table S3; N = 210, mean 8.52, SD 1.39, range 5.00-12.0): ",
        "cov_mcs_clinrem * (SCORE_MAYO - 8.00). Not statistically ",
        "significant (RSE 110%), retained per the full covariate model."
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
        "CRP assay). Centered at the LAUREL maintenance median of ",
        "2.99 mg/L (Table S3; N = 206, mean 7.38, SD 11.5, range ",
        "0.200-75.6 mg/L): cov_crp_clinrem * (CRP - 2.99). Not statistically ",
        "significant (RSE 280%), retained per the full covariate model."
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
        "at the LAUREL maintenance median of 41.0 g/L (Table S3; N = 210, ",
        "mean 41.0, SD 3.77, range 32.0-50.0 g/L): ",
        "cov_alb_clinrem * (ALB - 41.0). Not statistically significant ",
        "(RSE 220%), retained per the full covariate model."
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
        "reference (Table S4: 159/210 = 75.7% never, 40 = 19.0% previous, ",
        "11 = 5.24% current). The former-smoker indicator is derived ",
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
        "Log-odds shift for current smoker versus never smoker (-0.426, ",
        "RSE 210%; not statistically significant). Paired with SMOKE_NEVER."
      ),
      source_name = "Smoking status"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 210L,
    n_studies = 1L,
    n_observations = "210 binary outcome records, one per patient (landmark analysis at week 62 end of maintenance)",
    age_range = "18.0-77.0 years",
    age_median = "36.0 years",
    weight_range = "38.0-123 kg",
    weight_median = "69.5 kg",
    sex_female_pct = 52.4,
    disease_state = "Moderately-to-severely active ulcerative colitis, TNF inhibitor naive, with clinical response at week 10 of open-label induction (responder-enriched); baseline MCS median 8.00 (range 5.00-12.0)",
    dose_range = "Placebo or etrolizumab 105 mg SC Q4W (re-randomized 1:1 by week 12) over a 52-week maintenance phase after 10-week open-label induction on etrolizumab 105 mg SC Q4W",
    regions = "Multinational (LAUREL, NCT02165215)",
    notes = paste0(
      "Responder-enriched maintenance set from LAUREL (Tables S3 and S4, ",
      "N = 210; CRP N = 206, FeCal N = 194). Disease extension: 59.0% ",
      "left-sided colitis (124), 41.0% extensive/pancolitis (86). Smoking ",
      "status: 75.7% never (159), 19.0% previous (40), 5.24% current ",
      "(11). 100% TNF-naive. Baseline medians: albumin 41.0 g/L, CRP ",
      "2.99 mg/L, fecal calprotectin 990 ug/g, MCS 8.00."
    )
  )

  ini({
    # ==================================================================
    # Kassir 2022 Supplementary Table S8, 'Remission / Covariate-adjusted
    # model' column (LAUREL maintenance, TNF-naive, N = 210).
    # Intercept is on the probability scale (0.214) and logit-transformed
    # here; all other coefficients are on the log-odds scale.
    # ==================================================================
    logite0 <- logit(0.214); label("Logit of the probability of clinical remission at end of maintenance for the reference placebo patient (unitless)")  # Table S8: Intercept = 0.214 (RSE 22%, P < 0.01), probability scale

    # ----- Exposure slope (log-odds per ug/mL) -----
    # Not statistically significant (P = 0.069); retained as the structural
    # exposure term of the final covariate-adjusted model.
    cov_ctrough_clinrem <- 0.112; label("Log-odds of clinical remission at end of maintenance per ug/mL of induction week-4 trough (unitless)")  # Table S8 'ER effect' = 0.112 (RSE 55%); Table 1 prints truncated 0.11 (RSE 54.6%, P = 0.069)

    # ----- Full covariate model effects on the logit -----
    cov_fecal_clinrem        <- -0.364;   label("Log-odds shift per 1000 ug/g (1 mg/g) of baseline fecal calprotectin above 990 ug/g (unitless)")  # Table S8 'FeCal effect' = -0.364 (RSE 53%)
    cov_mcs_clinrem          <-  0.116;   label("Log-odds shift per baseline Mayo Clinic Score point above 8.00 (unitless)")                       # Table S8 'MCS effect' = 0.116 (RSE 110%)
    cov_crp_clinrem          <-  0.00529; label("Log-odds shift per mg/L of baseline CRP above 2.99 mg/L (unitless)")                              # Table S8 'CRP effect' = 0.00529 (RSE 280%)
    cov_alb_clinrem          <-  0.0209;  label("Log-odds shift per g/L of baseline albumin above 41.0 g/L (unitless)")                            # Table S8 'Albumin effect' = 0.0209 (RSE 220%)
    cov_smokeformer_clinrem  <-  0.277;   label("Log-odds shift for former vs never smokers (unitless)")                                           # Table S8 'Previous smoker' = 0.277 (RSE 150%)
    cov_smokecurrent_clinrem <- -0.426;   label("Log-odds shift for current vs never smokers (unitless)")                                          # Table S8 'Current smoker' = -0.426 (RSE 210%)

    # ----- No between-subject variability, no residual error -----
    addSd_prob_clinrem <- fixed(0.001); label("Placeholder additive residual SD on event probability; Bernoulli source likelihood; not published (fraction)")  # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_clinrem <-
      logite0 +
      cov_ctrough_clinrem * CTROUGH +
      cov_fecal_clinrem * (SCORE_CALPRO - 990) / 1000 +
      cov_mcs_clinrem * (SCORE_MAYO - 8.00) +
      cov_crp_clinrem * (CRP - 2.99) +
      cov_alb_clinrem * (ALB - 41.0) +
      cov_smokeformer_clinrem * (1 - SMOKE_NEVER - SMOKE_CURRENT) +
      cov_smokecurrent_clinrem * SMOKE_CURRENT

    prob_clinrem <- expit(logit_clinrem)

    prob_clinrem ~ add(addSd_prob_clinrem)
  })
}
