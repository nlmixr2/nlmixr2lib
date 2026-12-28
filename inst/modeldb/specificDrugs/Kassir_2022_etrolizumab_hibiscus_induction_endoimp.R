Kassir_2022_etrolizumab_hibiscus_induction_endoimp <- function() {
  description <- paste0(
    "Landmark binomial logistic exposure-response model for ENDOSCOPIC ",
    "IMPROVEMENT at the END OF INDUCTION (week 10) in TNF-naive adults ",
    "with moderately-to-severely active ulcerative colitis treated with ",
    "etrolizumab (Kassir 2022, n = 429, pooled phase 3 HIBISCUS I/II ",
    "studies, NCT02163759 / NCT02171429, placebo or etrolizumab 105 mg SC ",
    "Q4W). Endoscopic improvement is defined as a Mayo endoscopic subscore ",
    "<= 1. The etrolizumab exposure slope is statistically significant ",
    "(0.199 log-odds per ug/mL, RSE 23%, P = 1.69e-05), and baseline MCS ",
    "is the only significant covariate (-0.206 log-odds per point, RSE 40%, ",
    "P < 0.05); all five prespecified covariates (fecal calprotectin, MCS, ",
    "CRP, albumin, smoking status) are retained in the full covariate model. ",
    "There is no PK layer and no ODE -- the exposure metric enters as the ",
    "CTROUGH data column, the individual predicted week-4 trough of ",
    "induction from the companion population PK model ",
    "modellib('Moein_2022_etrolizumab'). One of eight landmark models in ",
    "the Kassir_2022_etrolizumab_* family."
  )
  reference <- paste(
    "Kassir N, Zhu R, Moein A, Langenhorst J, Ribbing J, Zhang R, Tang MT,",
    "Oh YS, Zhang W.",
    "Exposure-response relationships of etrolizumab in patients with",
    "moderately-to-severely active ulcerative colitis.",
    "CPT Pharmacometrics Syst Pharmacol. 2022;11(9):1234-1243.",
    "doi:10.1002/psp4.12840.",
    "Coefficients from Supplementary Table S5 ('Endoscopic improvement /",
    "Covariate-adjusted model' column); exposure slope also printed",
    "(truncated to two decimals, 0.19) in main-text Table 1.",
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
    concentration = "prob_endoimp (probability of endoscopic improvement at end of induction, 0-1)"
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
        "logite0 is the logit at zero exposure (the placebo arm). Obtain ",
        "by solving a single 105 mg SC dose to day 28 with ",
        "modellib('Moein_2022_etrolizumab'). Placebo subjects take ",
        "CTROUGH = 0."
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
        "stool (= mg/kg stool). Coefficient (-0.00124) acts per 1000 ug/g ",
        "(= 1 mg/g), so model() applies (SCORE_CALPRO - 1450) / 1000, ",
        "centered at the HIBISCUS I/II induction median of 1450 ug/g ",
        "(Table S1; N = 397, range 30.0-28800 ug/g)."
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
        "0-12). Centered at the HIBISCUS I/II induction median of 9.00 ",
        "(Table S1; N = 429, range 5.00-12.0): ",
        "cov_mcs_endoimp * (SCORE_MAYO - 9.00). Statistically significant ",
        "(-0.206 log-odds per point, RSE 40%, P < 0.05; Figure 3)."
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
        "CRP assay). Centered at the HIBISCUS I/II induction median of ",
        "3.20 mg/L (Table S1; N = 420, range 0.200-193 mg/L): ",
        "cov_crp_endoimp * (CRP - 3.20). Not statistically significant ",
        "(RSE 62%), retained per the full covariate model."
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
        "at the HIBISCUS I/II induction median of 42.0 g/L (Table S1; ",
        "N = 429, range 23.0-56.0 g/L): cov_alb_endoimp * (ALB - 42.0). Not ",
        "statistically significant (RSE 130%), retained per the full ",
        "covariate model."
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
        "reference (Table S2: 71.8% never, 24.2% previous, 3.96% current). ",
        "The former-smoker indicator is derived inside model() as ",
        "(1 - SMOKE_NEVER - SMOKE_CURRENT) so published coefficients and ",
        "intercept remain unchanged."
      ),
      source_name = "Smoking status"
    ),
    SMOKE_CURRENT = list(
      description = "Current-smoker indicator at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not a current smoker); effect is stated versus never smoker, so SMOKE_NEVER must be supplied alongside it",
      notes = paste0(
        "Log-odds shift for current smoker versus never smoker (-0.642, ",
        "RSE 100%; not statistically significant). Paired with SMOKE_NEVER."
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
      "Same HIBISCUS I/II induction analysis set as ",
      "Kassir_2022_etrolizumab_hibiscus_induction_clinrem (Tables S1 and ",
      "S2, N = 429). Disease extension: 62.0% left-sided colitis, 38.0% ",
      "extensive/pancolitis. 100% TNF-naive. Baseline medians: albumin ",
      "42.0 g/L, CRP 3.20 mg/L, fecal calprotectin 1450 ug/g, MCS 9.00."
    )
  )

  ini({
    # ==================================================================
    # Kassir 2022 Supplementary Table S5, 'Endoscopic improvement /
    # Covariate-adjusted model' column (HIBISCUS I/II induction, N = 429).
    # Intercept is on the probability scale (0.243) and logit-transformed
    # here; all other coefficients are on the log-odds scale.
    # ==================================================================
    logite0 <- logit(0.243); label("Logit of the probability of endoscopic improvement at end of induction for the reference placebo patient (unitless)")  # Table S5: Intercept = 0.243 (RSE 18%, P < 0.01), probability scale

    # ----- Exposure slope (log-odds per ug/mL) -----
    cov_ctrough_endoimp <- 0.199; label("Log-odds of endoscopic improvement at end of induction per ug/mL of induction week-4 trough (unitless)")  # Table S5 'ER effect' = 0.199 (RSE 23%, P < 0.01); Table 1 prints truncated 0.19 (RSE 23.0%, P = 1.69e-05)

    # ----- Full covariate model effects on the logit -----
    cov_fecal_endoimp        <- -0.00124; label("Log-odds shift per 1000 ug/g (1 mg/g) of baseline fecal calprotectin above 1450 ug/g (unitless)")  # Table S5 'FeCal effect' = -0.00124 (RSE 2000%)
    cov_mcs_endoimp          <- -0.206;   label("Log-odds shift per baseline Mayo Clinic Score point above 9.00 (unitless)")                       # Table S5 'MCS effect' = -0.206 (RSE 40%, P < 0.05)
    cov_crp_endoimp          <- -0.0257;  label("Log-odds shift per mg/L of baseline CRP above 3.20 mg/L (unitless)")                              # Table S5 'CRP effect' = -0.0257 (RSE 62%)
    cov_alb_endoimp          <-  0.025;   label("Log-odds shift per g/L of baseline albumin above 42.0 g/L (unitless)")                            # Table S5 'Albumin effect' = 0.025 (RSE 130%)
    cov_smokeformer_endoimp  <-  0.213;   label("Log-odds shift for former vs never smokers (unitless)")                                           # Table S5 'Previous smoker' = 0.213 (RSE 110%)
    cov_smokecurrent_endoimp <- -0.642;   label("Log-odds shift for current vs never smokers (unitless)")                                          # Table S5 'Current smoker' = -0.642 (RSE 100%)

    # ----- No between-subject variability, no residual error -----
    addSd_prob_endoimp <- fixed(0.001); label("Placeholder additive residual SD on event probability; Bernoulli source likelihood; not published (fraction)")  # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_endoimp <-
      logite0 +
      cov_ctrough_endoimp * CTROUGH +
      cov_fecal_endoimp * (SCORE_CALPRO - 1450) / 1000 +
      cov_mcs_endoimp * (SCORE_MAYO - 9.00) +
      cov_crp_endoimp * (CRP - 3.20) +
      cov_alb_endoimp * (ALB - 42.0) +
      cov_smokeformer_endoimp * (1 - SMOKE_NEVER - SMOKE_CURRENT) +
      cov_smokecurrent_endoimp * SMOKE_CURRENT

    prob_endoimp <- expit(logit_endoimp)

    prob_endoimp ~ add(addSd_prob_endoimp)
  })
}
