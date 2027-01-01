Kassir_2022_etrolizumab_laurel_maintenance_endoimp <- function() {
  description <- paste0(
    "Landmark binomial logistic exposure-response model for ENDOSCOPIC ",
    "IMPROVEMENT at the END OF MAINTENANCE (week 62) in TNF-naive adults ",
    "with moderately-to-severely active ulcerative colitis who achieved ",
    "clinical response to open-label induction etrolizumab (Kassir 2022, ",
    "n = 210, phase 3 LAUREL study, NCT02165215, re-randomized 1:1 to ",
    "etrolizumab 105 mg SC Q4W or placebo for 52 weeks). Endoscopic ",
    "improvement is defined as a Mayo endoscopic subscore <= 1. The ",
    "etrolizumab exposure slope is statistically significant (0.196 ",
    "log-odds per ug/mL, RSE 32%, P = 0.0019), and baseline fecal ",
    "calprotectin is the only statistically significant covariate across ",
    "all four maintenance analyses (-0.39 log-odds per 1000 ug/g, RSE ",
    "48%, P < 0.05; Figure 4); all five prespecified covariates are ",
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
    "Coefficients from Supplementary Table S8 ('Endoscopic improvement /",
    "Covariate-adjusted model' column); exposure slope also printed",
    "(truncated to two decimals, 0.19) in main-text Table 1.",
    "Study-cohort baseline medians from Supplementary Tables S3 and S4;",
    "graphical verification against Figure 4.",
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
    concentration = "prob_endoimp (probability of endoscopic improvement at end of maintenance, 0-1)"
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
        "stool (= mg/kg stool). Coefficient (-0.39, RSE 48%, P < 0.05) ",
        "acts per 1000 ug/g (= 1 mg/g), so model() applies ",
        "(SCORE_CALPRO - 990) / 1000, centered at the LAUREL maintenance ",
        "median of 990 ug/g (Table S3; N = 194, range 30.0-28800 ug/g; ",
        "Figure 4 caption gives 5th/50th/95th percentiles 110.9, 990.5, ",
        "and 8096.8 ug/g). Higher baseline fecal calprotectin predicts ",
        "substantially lower endoscopic improvement probability (Figure 4)."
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
        "(Table S3; N = 210, range 5.00-12.0): ",
        "cov_mcs_endoimp * (SCORE_MAYO - 8.00). Not statistically ",
        "significant (RSE 490%), retained per the full covariate model."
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
        "2.99 mg/L (Table S3; N = 206, range 0.200-75.6 mg/L): ",
        "cov_crp_endoimp * (CRP - 2.99). Not statistically significant ",
        "(RSE 300%), retained per the full covariate model."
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
        "range 32.0-50.0 g/L): cov_alb_endoimp * (ALB - 41.0). Not ",
        "statistically significant (RSE 120%), retained per the full ",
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
        "reference (Table S4: 75.7% never, 19.0% previous, 5.24% current). ",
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
        "Log-odds shift for current smoker versus never smoker (+0.0468, ",
        "RSE 1600%; not statistically significant). Paired with ",
        "SMOKE_NEVER."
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
      "Same LAUREL maintenance responder-enriched set as ",
      "Kassir_2022_etrolizumab_laurel_maintenance_clinrem (Tables S3 and ",
      "S4, N = 210). 100% TNF-naive. Baseline medians: albumin 41.0 g/L, ",
      "CRP 2.99 mg/L, fecal calprotectin 990 ug/g, MCS 8.00."
    )
  )

  ini({
    # ==================================================================
    # Kassir 2022 Supplementary Table S8, 'Endoscopic improvement /
    # Covariate-adjusted model' column (LAUREL maintenance, N = 210).
    # Intercept is on the probability scale (0.233) and logit-transformed
    # here; all other coefficients are on the log-odds scale.
    # Confirmed quantitatively against all three curves of Figure 4
    # (5th/50th/95th FeCal percentiles 110.9, 990.5, 8096.8 ug/g).
    # ==================================================================
    logite0 <- logit(0.233); label("Logit of the probability of endoscopic improvement at end of maintenance for the reference placebo patient (unitless)")  # Table S8: Intercept = 0.233 (RSE 23%, P < 0.01), probability scale

    # ----- Exposure slope (log-odds per ug/mL) -----
    cov_ctrough_endoimp <- 0.196; label("Log-odds of endoscopic improvement at end of maintenance per ug/mL of induction week-4 trough (unitless)")  # Table S8 'ER effect' = 0.196 (RSE 32%, P < 0.01); Table 1 prints truncated 0.19 (RSE 31.8%, P = 0.0019)

    # ----- Full covariate model effects on the logit -----
    cov_fecal_endoimp        <- -0.39;   label("Log-odds shift per 1000 ug/g (1 mg/g) of baseline fecal calprotectin above 990 ug/g (unitless)")  # Table S8 'FeCal effect' = -0.39 (RSE 48%, P < 0.05); Figure 4
    cov_mcs_endoimp          <-  0.0249; label("Log-odds shift per baseline Mayo Clinic Score point above 8.00 (unitless)")                       # Table S8 'MCS effect' = 0.0249 (RSE 490%)
    cov_crp_endoimp          <- -0.0053; label("Log-odds shift per mg/L of baseline CRP above 2.99 mg/L (unitless)")                              # Table S8 'CRP effect' = -0.0053 (RSE 300%)
    cov_alb_endoimp          <- -0.0386; label("Log-odds shift per g/L of baseline albumin above 41.0 g/L (unitless)")                            # Table S8 'Albumin effect' = -0.0386 (RSE 120%)
    cov_smokeformer_endoimp  <-  0.314;  label("Log-odds shift for former vs never smokers (unitless)")                                           # Table S8 'Previous smoker' = 0.314 (RSE 130%)
    cov_smokecurrent_endoimp <-  0.0468; label("Log-odds shift for current vs never smokers (unitless)")                                          # Table S8 'Current smoker' = 0.0468 (RSE 1600%)

    # ----- No between-subject variability, no residual error -----
    addSd_prob_endoimp <- fixed(0.001); label("Placeholder additive residual SD on event probability; Bernoulli source likelihood; not published (fraction)")  # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_endoimp <-
      logite0 +
      cov_ctrough_endoimp * CTROUGH +
      cov_fecal_endoimp * (SCORE_CALPRO - 990) / 1000 +
      cov_mcs_endoimp * (SCORE_MAYO - 8.00) +
      cov_crp_endoimp * (CRP - 2.99) +
      cov_alb_endoimp * (ALB - 41.0) +
      cov_smokeformer_endoimp * (1 - SMOKE_NEVER - SMOKE_CURRENT) +
      cov_smokecurrent_endoimp * SMOKE_CURRENT

    prob_endoimp <- expit(logit_endoimp)

    prob_endoimp ~ add(addSd_prob_endoimp)
  })
}
