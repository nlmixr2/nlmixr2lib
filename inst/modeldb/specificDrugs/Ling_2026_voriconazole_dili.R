Ling_2026_voriconazole_dili <- function() {
  description <- paste0(
    "Landmark multivariable logistic-regression risk model for ",
    "voriconazole-induced drug-induced liver injury (DILI) in Chinese adult ",
    "inpatients receiving voriconazole for treatment or prophylaxis of fungal ",
    "infection (Ling 2026; n = 250, 47 with DILI). The probability of DILI is ",
    "expit(-0.928 + 0.290 * CTROUGH + 0.155 * MR - 0.102 * ALB + 0.004 * CREAT), ",
    "where CTROUGH is the measured steady-state voriconazole trough (ug/mL), ",
    "MR is the metabolic ratio CTROUGH / CP_VORICONAZOLE_NOXIDE (voriconazole ",
    "over voriconazole N-oxide trough concentration, both ug/mL, same sample), ",
    "ALB is baseline serum albumin (g/L) and CREAT is baseline serum ",
    "creatinine (umol/L). Predictors were screened by univariate analysis, ",
    "selected by LASSO (lambda.min) and retained by stepwise multivariable ",
    "logistic regression (Ling 2026 Table 2). DILI is alanine ",
    "aminotransferase >= 3 x ULN or alkaline phosphatase >= 2 x ULN during ",
    "voriconazole therapy with a RUCAM causality score >= 3. There is no PK ",
    "layer and no ODE: exposure enters as measured per-subject data columns. ",
    "No between-subject random effect and no residual error are estimated ",
    "(Bernoulli likelihood)."
  )
  reference <- paste(
    "Ling J, Fu X, Yang X, Dong L, Jiang Y, Hu N. Incorporating the metabolic ratio (C-VRC/C-VNO) into a",
    "LASSO-logistic model for predicting voriconazole-induced DILI:",
    "development and web-based implementation.",
    "Front Pharmacol. 2026;17:1857552. doi:10.3389/fphar.2026.1857552.",
    sep = " "
  )
  vignette <- "Ling_2026_voriconazole_dili"
  units <- list(
    time = "n/a (static landmark risk model evaluated once per patient over the voriconazole course; no time dimension)",
    dosing = "n/a (no dose events; exposure enters through the CTROUGH and CP_VORICONAZOLE_NOXIDE data columns)",
    concentration = "prob_dili (probability of voriconazole-induced DILI during therapy, 0-1; also logit_dili)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Measured steady-state voriconazole trough plasma concentration (total drug), sampled within 30 min before the next dose.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Total (bound + unbound) voriconazole by LC-MS/MS, LLOQ 0.1 ug/mL",
        "(Ling 2026 Methods, 'C-VRC and C-VNO Determination'). Landmark:",
        "steady state, taken after a loading dose plus 3 days of maintenance",
        "or after 5 days without a loading dose. Measured by therapeutic",
        "drug monitoring, not predicted from a population PK model. Enters",
        "the logit LINEARLY and UNCENTRED. Median (IQR) 3.79 (2.61, 5.31)",
        "ug/mL without and 7.04 (4.53, 8.49) ug/mL with DILI (Table 1). The",
        "same value is the numerator of the metabolic ratio. ug/mL is",
        "numerically equal to mg/L, the unit the authors' web calculator",
        "displays (Figure 7)."
      ),
      source_name = "C-VRC"
    ),
    CP_VORICONAZOLE_NOXIDE = list(
      description = "Measured voriconazole N-oxide plasma concentration in the same steady-state trough sample as CTROUGH.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "LC-MS/MS, LLOQ 0.05 ug/mL (Ling 2026 Methods). Used only as the",
        "denominator of the metabolic ratio MR = CTROUGH /",
        "CP_VORICONAZOLE_NOXIDE (Ling 2026 Table 1 footnote, 'MR =",
        "C-VRC/C-VNO'), computed inside model(); the N-oxide concentration",
        "has no separate term in the final model. Must be strictly positive.",
        "A user who holds only the ratio can supply CP_VORICONAZOLE_NOXIDE =",
        "CTROUGH / MR. Median (IQR) 1.90 (1.47, 2.43) ug/mL without and",
        "2.09 (1.05, 2.57) ug/mL with DILI (Table 1). Not the in-vitro",
        "incubation concentration CP_VORICONAZOLE_NOXIDE_UM."
      ),
      source_name = "C-VNO"
    ),
    ALB = list(
      description = "Baseline serum albumin, collected within 48 h before the first voriconazole dose.",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the logit linearly and uncentred. Median (IQR) 31.70 (28.35, 35.45) g/L without and 28.20 (25.95, 31.45) g/L with DILI (Ling 2026 Table 1).",
      source_name = "ALB"
    ),
    CREAT = list(
      description = "Baseline serum creatinine, collected within 48 h before the first voriconazole dose.",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the logit linearly and uncentred. Median (IQR) 64.00 (52.00, 82.00) umol/L without and 85.00 (57.00, 124.00) umol/L with DILI (Ling 2026 Table 1). Patients on renal replacement therapy were included (31 of 250).",
      source_name = "Scr"
    )
  )

  covariatesDataExcluded <- list(
    RRT = list(
      description = "Renal replacement therapy indicator; 1 = on renal replacement therapy during voriconazole treatment.",
      units = "(binary)",
      type = "binary",
      notes = "Significant in the univariate screen (9.9% vs 23.4%, P = 0.011; Ling 2026 Table 1) but removed by the LASSO step; not in the final model."
    ),
    INFECTION_BACTERIAL = list(
      description = "Concomitant bacterial infection indicator; 1 = present.",
      units = "(binary)",
      type = "binary",
      notes = "Significant in the univariate screen (47.3% vs 68.1%, P = 0.010) and retained by LASSO, but not significant in the stepwise multivariable logistic regression; no coefficient printed (Ling 2026 Results and Table 2)."
    ),
    CYP2C19_IM = list(
      description = "CYP2C19 intermediate-metaboliser indicator (one *2 or *3 loss-of-function allele); reference extensive metaboliser (*1/*1).",
      units = "(binary)",
      type = "binary",
      notes = "Genotyped in all patients; the three-level phenotype (EM / IM / PM) was not significant in the univariate screen (P = 0.246; Ling 2026 Table 1) and is not in the final model."
    ),
    CYP2C19_PM = list(
      description = "CYP2C19 poor-metaboliser indicator (two *2 / *3 loss-of-function alleles); reference extensive metaboliser (*1/*1).",
      units = "(binary)",
      type = "binary",
      notes = "See CYP2C19_IM: not significant in the univariate screen (Ling 2026 Table 1); not in the final model."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 250L,
    n_studies = 1L,
    n_observations = "250 binary records, one per patient; 47 (18.8 percent) developed voriconazole-related DILI (Ling 2026 Results and Table 1).",
    age_range = "Adults 18 years and older; median 72.00 (IQR 66.00-78.00) years without and 75.00 (67.00-78.00) years with DILI (Table 1).",
    weight_range = "Median 65.00 (IQR 56.25-70.00) kg without and 60.00 (50.00-70.00) kg with DILI (Table 1).",
    sex_female_pct = 27.2,
    race_ethnicity = "Chinese (single centre, First People's Hospital of Changzhou, China).",
    disease_state = paste(
      "Adult inpatients receiving voriconazole for more than 5 days for",
      "treatment (Aspergillus 56.0 percent, Candida 13.2 percent, both 4.0",
      "percent) or empirical use (26.8 percent) against fungal infection,",
      "with normal baseline liver function; 51.2 percent had a concomitant",
      "bacterial infection and 20.0 percent a haematological malignancy.",
      "Patients with viral, alcoholic or autoimmune hepatitis, cholangitis,",
      "abnormal baseline liver tests or non-steady-state troughs were",
      "excluded."
    ),
    dose_range = paste(
      "Oral (46.8 percent) or intravenous (53.2 percent) voriconazole,",
      "maintenance dose median 6.15 (IQR 5.71-6.90) mg/kg without and 6.67",
      "(5.64-8.00) mg/kg with DILI; 24.0 percent received a loading dose",
      "(Table 1)."
    ),
    regions = "China",
    genotype = "CYP2C19 extensive 40.0 percent, intermediate 47.2 percent, poor 12.8 percent metabolisers (Table 1).",
    notes = paste(
      "Single-centre retrospective cohort, March 2022 to June 2025. DILI per",
      "the 2023 Chinese DILI guideline (ALT >= 3 x ULN or ALP >= 2 x ULN)",
      "with RUCAM causality score >= 3. Analysed in SPSS 27.0, R 4.4.2 and",
      "Python 3.9.1; internal validation by 1,000 bootstrap resamples (AUC",
      "0.818, 95% CI 0.748-0.888)."
    )
  )

  paper_specific_compartments <- c("prob_dili")

  ini({
    # ==================================================================
    # Ling 2026 Table 2, 'Logistic regression of VRC-induced DILI':
    #   logit P(DILI) = Constant + b_CVRC * C-VRC + b_MR * MR
    #                   + b_ALB * ALB + b_Scr * Scr
    # All predictors enter linearly and uncentred, in the Table 1 units
    # (ug/mL, unitless ratio, g/L, umol/L). The same coefficients are
    # displayed in the authors' web calculator (Figure 7, 'Variable
    # Impact Plot'). Coefficients are printed to three decimals; the
    # Scr coefficient 0.004 therefore carries a relative rounding error
    # of up to 12.5 percent. The vignette checks the printed values
    # against the Figure 7 calculator output (11.1 percent at C-VRC 4.7,
    # MR 2.2, ALB 31, Scr 66) and the Figure 3 nomogram example.
    # ==================================================================
    logit_ref <- -0.928; label("Logit of the DILI probability with every predictor at zero (unitless)") # Ling 2026 Table 2, row 'Constant': beta -0.928 (SE 1.378), OR 0.396
    cov_ctrough_logit <- 0.290; label("Log-odds of DILI per ug/mL of steady-state voriconazole trough (unitless)") # Ling 2026 Table 2, row 'C-VRC': beta 0.290 (SE 0.081), OR 1.336 (1.139-1.567)
    cov_metabolic_ratio_logit <- 0.155; label("Log-odds of DILI per unit of the voriconazole to voriconazole N-oxide trough metabolic ratio (unitless)") # Ling 2026 Table 2, row 'MR': beta 0.155 (SE 0.063), OR 1.167 (1.032-1.321)
    cov_alb_logit <- -0.102; label("Log-odds of DILI per g/L of baseline serum albumin (unitless)") # Ling 2026 Table 2, row 'ALB': beta -0.102 (SE 0.041), OR 0.903 (0.834-0.979)
    cov_creat_logit <- 0.004; label("Log-odds of DILI per umol/L of baseline serum creatinine (unitless)") # Ling 2026 Table 2, row 'Scr': beta 0.004 (SE 0.002), OR 1.004 (1.001-1.008)

    # No between-subject variability and no residual error: the source is a
    # logistic regression with a Bernoulli likelihood. The fixed additive
    # residual below exists only so that rxode2 has an error model to
    # attach to the probability; it is not a published quantity.
    addSd_prob_dili <- fixed(0.001); label("Placeholder additive residual SD on the DILI probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Metabolic ratio MR = C-VRC / C-VNO (Ling 2026 Table 1 footnote)
    metabolic_ratio <- CTROUGH / CP_VORICONAZOLE_NOXIDE

    logit_dili <- logit_ref +
      cov_ctrough_logit * CTROUGH +
      cov_metabolic_ratio_logit * metabolic_ratio +
      cov_alb_logit * ALB +
      cov_creat_logit * CREAT

    prob_dili <- expit(logit_dili)

    prob_dili ~ add(addSd_prob_dili)
  })
}
