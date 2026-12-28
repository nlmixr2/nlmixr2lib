Kassir_2022_etrolizumab_hibiscus_induction_clinrem <- function() {
  description <- paste0(
    "Landmark binomial logistic exposure-response model for CLINICAL ",
    "REMISSION at the END OF INDUCTION (week 10) in TNF-naive adults with ",
    "moderately-to-severely active ulcerative colitis treated with ",
    "etrolizumab (Kassir 2022, n = 429, pooled phase 3 HIBISCUS I/II ",
    "studies, NCT02163759 / NCT02171429, placebo or etrolizumab 105 mg SC ",
    "Q4W). Clinical remission is a total Mayo Clinic Score (MCS) <= 2 with ",
    "all individual subscores <= 1 and a rectal bleeding subscore of 0. ",
    "The etrolizumab exposure slope is statistically significant ",
    "(0.322 log-odds per ug/mL, RSE 19%, P = 1.16e-07), and baseline MCS ",
    "is the only significant covariate (-0.486 log-odds per point, RSE 23%, ",
    "P < 0.01); all five prespecified covariates (fecal calprotectin, MCS, ",
    "CRP, albumin, smoking status) are retained in the full covariate model. ",
    "There is no PK layer and no ODE -- the exposure metric enters as the ",
    "CTROUGH data column, the individual predicted week-4 trough of ",
    "induction from the companion population PK model ",
    "modellib('Moein_2022_etrolizumab'). One of eight landmark models in ",
    "the Kassir_2022_etrolizumab_* family (four study-phase cohorts x two ",
    "clinical endpoints)."
  )
  reference <- paste(
    "Kassir N, Zhu R, Moein A, Langenhorst J, Ribbing J, Zhang R, Tang MT,",
    "Oh YS, Zhang W.",
    "Exposure-response relationships of etrolizumab in patients with",
    "moderately-to-severely active ulcerative colitis.",
    "CPT Pharmacometrics Syst Pharmacol. 2022;11(9):1234-1243.",
    "doi:10.1002/psp4.12840.",
    "Coefficients from Supplementary Table S5 ('Remission /",
    "Covariate-adjusted model' column); exposure slope also printed",
    "(truncated to two decimals, 0.32) in main-text Table 1.",
    "Study-cohort baseline medians from Supplementary Tables S1 and S2.",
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
    concentration = "prob_clinrem (probability of clinical remission at end of induction, 0-1)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Individual predicted etrolizumab serum trough concentration at week 4 of induction (Ctrough,wk4)",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "TOTAL etrolizumab serum concentration at week 4 (day 28) of ",
        "induction, entering the logit LINEARLY and UNCENTERED so that ",
        "logite0 is the logit at zero exposure (the placebo arm). Kassir ",
        "2022 found that linear models with a single intercept for placebo ",
        "and active treatments adequately described the data across all ",
        "eight analyses. Week-4 trough after the first 105 mg SC dose was ",
        "selected because etrolizumab clearance decreases over time after ",
        "a 4-week lag in a manner correlated with disease improvement; ",
        "prior to week 4 the time-dependent clearance reduction has not ",
        "yet started. Obtain it by solving a single 105 mg SC dose to day ",
        "28 with modellib('Moein_2022_etrolizumab'). Placebo subjects take ",
        "CTROUGH = 0. Across all active induction arms, exposure tertiles ",
        "were 0.550-<3.00, 3.00-<4.56, and 4.56-<14.0 ug/mL (low/high ",
        "tertile medians 2.18 and 5.54 ug/mL; pooled induction median ",
        "3.65 ug/mL in Figure S2)."
      ),
      source_name = "Ctrough,wk4"
    ),
    SCORE_CALPRO = list(
      description = "Baseline fecal calprotectin concentration",
      units = "ug/g",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Prespecified potentially confounding baseline covariate. Assays ",
        "report fecal calprotectin in ug/g stool (= mg/kg stool, canonical ",
        "SCORE_CALPRO unit); the published regression coefficient ",
        "(-0.0254) acts per 1000 ug/g (= 1 mg/g), so model() applies ",
        "(SCORE_CALPRO - 1450) / 1000, centered at the HIBISCUS I/II ",
        "induction median of 1450 ug/g (Table S1; N = 397, mean 2830, ",
        "SD 4320, range 30.0-28800 ug/g). The 1/1000 scaling is confirmed ",
        "quantitatively by Figure S2 and Figure 4."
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
        "0-12; entry criteria 6-12, observed 5.00-12.0). Enters the logit ",
        "linearly and centered at the HIBISCUS I/II induction median of ",
        "9.00 (Table S1; N = 429, mean 8.82, SD 1.43): ",
        "cov_mcs_clinrem * (SCORE_MAYO - 9.00). Statistically significant ",
        "(-0.486 log-odds per point, RSE 23%, P < 0.01); higher baseline ",
        "disease severity reduces the probability of remission (Figure 3)."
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
        "CRP assay). Enters the logit linearly and centered at the ",
        "HIBISCUS I/II induction median of 3.20 mg/L (Table S1; N = 420, ",
        "mean 8.46, SD 16.2, range 0.200-193 mg/L): ",
        "cov_crp_clinrem * (CRP - 3.20). Not statistically significant in ",
        "this cohort (RSE 360%), retained per the full covariate model."
      ),
      source_name = "CRP"
    ),
    ALB = list(
      description = "Baseline serum albumin concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Prespecified potentially confounding baseline covariate. Enters ",
        "the logit linearly and centered at the HIBISCUS I/II induction ",
        "median of 42.0 g/L (Table S1; N = 429, mean 41.2, SD 4.35, ",
        "range 23.0-56.0 g/L): cov_alb_clinrem * (ALB - 42.0). Not ",
        "statistically significant in this cohort (RSE 100%), retained ",
        "per the full covariate model."
      ),
      source_name = "Albumin"
    ),
    SMOKE_NEVER = list(
      description = "Never-smoker indicator at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (never smoker) -- the paper's mode reference category, which is the implicit complement of former + current in the canonical pair",
      notes = paste0(
        "Paired with SMOKE_CURRENT to encode the three-level baseline ",
        "smoking-status categorical. Kassir 2022 uses NEVER smoked as ",
        "the reference category (Table S2 mode: 308/429 = 71.8% never ",
        "smoked; Figure S2 typical subject: never smoked) and estimates ",
        "log-odds shifts for previously smoked (0.496) and current smoker ",
        "(-0.103). Following the register's SMOKE_NEVER idiom (same as ",
        "Moein_2025_etrolizumab_maintenance_endoimp), the former-smoker ",
        "indicator is formed inside model() as ",
        "(1 - SMOKE_NEVER - SMOKE_CURRENT) so the published coefficients ",
        "and intercept are carried unchanged. Analysis set (Table S2): ",
        "308 never (71.8%), 104 previously smoked (24.2%), 17 current ",
        "(3.96%)."
      ),
      source_name = "Smoking status"
    ),
    SMOKE_CURRENT = list(
      description = "Current-smoker indicator at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not a current smoker); effect is stated versus never smoker, so SMOKE_NEVER must be supplied alongside it",
      notes = paste0(
        "Log-odds shift for current smoker versus never smoker (-0.103, ",
        "RSE 600%; not statistically significant). Paired with ",
        "SMOKE_NEVER; mutually exclusive with never-smoker and ",
        "former-smoker states."
      ),
      source_name = "Smoking status"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 429L,
    n_studies = 2L,
    n_observations = "429 binary outcome records, one per patient (landmark analysis at week 10 end of induction)",
    age_range = "18.0-79.0 years",
    age_median = "38.0 years",
    weight_range = "42.0-142 kg",
    weight_median = "70.0 kg",
    sex_female_pct = 54.3,
    disease_state = "Moderately-to-severely active ulcerative colitis, TNF inhibitor naive; baseline MCS median 9.00 (range 5.00-12.0)",
    dose_range = "Placebo or etrolizumab 105 mg SC Q4W during a 10-week induction phase (adalimumab active-comparator arm excluded from ER modeling)",
    regions = "Multinational (HIBISCUS I NCT02163759 and HIBISCUS II NCT02171429)",
    notes = paste0(
      "Baseline demographics from Kassir 2022 Supplementary Tables S1 and ",
      "S2 (HIBISCUS I/II column, N = 429; weight N = 429, CRP N = 420, ",
      "FeCal N = 397). Disease extension: 62.0% left-sided colitis (266), ",
      "38.0% extensive/pancolitis (163). Smoking status: 71.8% never ",
      "smoked (308), 24.2% previously smoked (104), 3.96% current smoker ",
      "(17). 100% TNF-naive. Baseline medians: albumin 42.0 g/L, CRP ",
      "3.20 mg/L, fecal calprotectin 1450 ug/g, MCS 9.00."
    )
  )

  ini({
    # ==================================================================
    # Kassir 2022 Supplementary Table S5, 'Remission / Covariate-adjusted
    # model' column (HIBISCUS I/II induction, TNF-naive, N = 429).
    #
    # Intercept is printed on the PROBABILITY scale (0.0409, i.e., 4.09%
    # placebo remission rate at reference covariates), matching Figures 2,
    # 3, and S2, and the sister Moein 2025 etrolizumab ER tables; it is
    # logit-transformed here. All slopes and categorical shifts are on the
    # log-odds scale.
    # ==================================================================
    logite0 <- logit(0.0409); label("Logit of the probability of clinical remission at end of induction for the reference placebo patient (unitless)")  # Table S5: Intercept = 0.0409 (RSE 12%, P < 0.01), probability scale

    # ----- Exposure slope (log-odds per ug/mL) -----
    cov_ctrough_clinrem <- 0.322; label("Log-odds of clinical remission at end of induction per ug/mL of induction week-4 trough (unitless)")  # Table S5 'ER effect' = 0.322 (RSE 19%, P < 0.01); Table 1 prints truncated 0.32 (RSE 18.5%, P = 1.16e-07)

    # ----- Full covariate model effects on the logit -----
    cov_fecal_clinrem        <- -0.0254; label("Log-odds shift per 1000 ug/g (1 mg/g) of baseline fecal calprotectin above 1450 ug/g (unitless)")  # Table S5 'FeCal effect' = -0.0254 (RSE 160%)
    cov_mcs_clinrem          <- -0.486;  label("Log-odds shift per baseline Mayo Clinic Score point above 9.00 (unitless)")                       # Table S5 'MCS effect' = -0.486 (RSE 23%, P < 0.01)
    cov_crp_clinrem          <-  0.00403; label("Log-odds shift per mg/L of baseline CRP above 3.20 mg/L (unitless)")                             # Table S5 'CRP effect' = 0.00403 (RSE 360%)
    cov_alb_clinrem          <-  0.0389; label("Log-odds shift per g/L of baseline albumin above 42.0 g/L (unitless)")                            # Table S5 'Albumin effect' = 0.0389 (RSE 100%)
    cov_smokeformer_clinrem  <-  0.496;  label("Log-odds shift for former vs never smokers (unitless)")                                           # Table S5 'Previous smoker' = 0.496 (RSE 60%)
    cov_smokecurrent_clinrem <- -0.103;  label("Log-odds shift for current vs never smokers (unitless)")                                          # Table S5 'Current smoker' = -0.103 (RSE 600%)

    # ----- No between-subject variability, no residual error -----
    # Source likelihood is Bernoulli; placeholder additive SD satisfies
    # rxode2's observation declaration and is not from the source paper.
    addSd_prob_clinrem <- fixed(0.001); label("Placeholder additive residual SD on event probability; Bernoulli source likelihood; not published (fraction)")  # not from source; see vignette Assumptions and deviations
  })

  model({
    # Linear predictor on the log-odds scale (Equation 1, Kassir 2022).
    # CTROUGH is uncentered (0 = placebo); continuous covariates are
    # centered at HIBISCUS I/II induction medians (Table S1); smoking
    # shifts are relative to never smoker (Table S2 mode).
    logit_clinrem <-
      logite0 +
      cov_ctrough_clinrem * CTROUGH +
      cov_fecal_clinrem * (SCORE_CALPRO - 1450) / 1000 +
      cov_mcs_clinrem * (SCORE_MAYO - 9.00) +
      cov_crp_clinrem * (CRP - 3.20) +
      cov_alb_clinrem * (ALB - 42.0) +
      cov_smokeformer_clinrem * (1 - SMOKE_NEVER - SMOKE_CURRENT) +
      cov_smokecurrent_clinrem * SMOKE_CURRENT

    prob_clinrem <- expit(logit_clinrem)

    prob_clinrem ~ add(addSd_prob_clinrem)
  })
}
