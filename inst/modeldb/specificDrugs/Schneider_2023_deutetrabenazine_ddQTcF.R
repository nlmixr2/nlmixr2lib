Schneider_2023_deutetrabenazine_ddQTcF <- function() {
  description <- paste(
    "Concentration-DeltaDeltaQTcF linear mixed-effects PD model for",
    "deutetrabenazine, driven by its two deuterated active metabolites",
    "alpha-dihydrotetrabenazine (alpha-HTBZ) and beta-dihydrotetrabenazine",
    "(beta-HTBZ), in 36 healthy adults (12 CYP2D6 extensive/intermediate",
    "and 24 poor metabolizers, pooled) given single oral doses of 24, 48",
    "and 72 mg or placebo in a randomized, double-blind, placebo-controlled",
    "single-ascending-dose study. The endpoint is the placebo-corrected",
    "change from baseline in the Fridericia-corrected QT interval",
    "(DeltaDeltaQTcF, ms). Typical-value structure: DeltaDeltaQTcF = 0.51 *",
    "ON_TREATMENT + 0.00066 * CP_DEUT_ALPHA_HTBZ_NGML + 0.04 *",
    "CP_DEUT_BETA_HTBZ_NGML (treatment-specific intercept plus one linear",
    "slope per metabolite), the active-minus-placebo difference of the",
    "Garnett 2018 model, in which the overall intercept, the",
    "centred-baseline-QTcF effect and the categorical time effects cancel.",
    "Neither slope nor the intercept is statistically significant. PD-only",
    "model: both metabolite plasma concentrations are supplied as",
    "time-varying covariates.",
    sep = " "
  )

  reference <- paste(
    "Schneider F, Darpo B, Loupe PS, Xue H, Knebel H, Gutierrez M,",
    "Gordon MF, Rabinovich-Guilatt L. (2023). Evaluation of",
    "Deutetrabenazine's Potential to Delay Cardiac Repolarization Using",
    "Concentration-QTc Analysis. Clin Pharmacol Drug Dev 12(1):94-106.",
    "doi:10.1002/cpdd.1161.",
    sep = " "
  )

  vignette <- "Schneider_2023_deutetrabenazine"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by external deuterated alpha- and beta-HTBZ plasma-concentration covariates)",
    concentration = "(observation QTcF is DeltaDeltaQTcF, the placebo-corrected change from baseline in the Fridericia-corrected QT interval, ms; driving covariates CP_DEUT_ALPHA_HTBZ_NGML and CP_DEUT_BETA_HTBZ_NGML are in ng/mL)"
  )

  covariateData <- list(
    CP_DEUT_ALPHA_HTBZ_NGML = list(
      description = "Instantaneous plasma concentration of deuterated alpha-dihydrotetrabenazine (alpha-HTBZ), the active metabolite of deutetrabenazine, at the time of each ECG; supplied as a time-varying covariate from observed plasma samples or an external PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the term slope_deut_alpha_htbz * CP_DEUT_ALPHA_HTBZ_NGML.",
        "Schneider 2023 regressed on time-matched measured concentrations",
        "(LLOQ 252.1 pg/mL), below-LLOQ post-dose values set to LLOQ/2 and",
        "placebo set to 0 (Methods 'Cardiodynamic Evaluation and C-QTc",
        "Modeling'). The paper's Figure 5 caption writes the slope per",
        "pg/mL (6.6E-7 ms per pg/mL); this column is in ng/mL, so the",
        "packaged slope is 0.00066 ms per ng/mL. Reference exposure:",
        "geometric-mean Cmax 90.6 ng/mL (EM) and 108.9 ng/mL (PM) after a",
        "single 72 mg dose (Table 1). Deuterated (d6) metabolite of",
        "deutetrabenazine, a distinct analyte from the non-deuterated",
        "alpha-HTBZ formed from tetrabenazine."
      ),
      source_name = "deuterated alpha-HTBZ plasma concentration"
    ),
    CP_DEUT_BETA_HTBZ_NGML = list(
      description = "Instantaneous plasma concentration of deuterated beta-dihydrotetrabenazine (beta-HTBZ), the active metabolite of deutetrabenazine, at the time of each ECG; supplied as a time-varying covariate from observed plasma samples or an external PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the term slope_deut_beta_htbz * CP_DEUT_BETA_HTBZ_NGML.",
        "Measured as for alpha-HTBZ (LLOQ 251.7 pg/mL; placebo = 0). The",
        "Figure 5 caption slope is 0.00004 ms per pg/mL, i.e. 0.04 ms per",
        "ng/mL as stated in the Results. Reference exposure: geometric-mean",
        "Cmax 62.8 ng/mL (EM) and 144.8 ng/mL (PM) after a single 72 mg",
        "dose (Table 1). Exposure to beta-HTBZ rises far more than to",
        "alpha-HTBZ in CYP2D6 poor metabolizers, so beta-HTBZ carries",
        "almost all of the predicted effect in that population."
      ),
      source_name = "deuterated beta-HTBZ plasma concentration"
    ),
    ON_TREATMENT = list(
      description = "Treatment indicator: 1 = deutetrabenazine period, 0 = placebo period.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (placebo)",
      notes = paste(
        "Source paper: 'treatment (deutetrabenazine = 1 and placebo = 0)'",
        "as a categorical fixed effect (Methods 'Cardiodynamic Evaluation",
        "and C-QTc Modeling'); its coefficient is the 'treatment",
        "effect-specific intercept' of 0.5 ms (Results), printed as 0.51 in",
        "the Figure 5 caption. Time-varying in this design: each subject",
        "received deutetrabenazine or placebo in each of three periods",
        "(crossover-like ascending sequences), so the indicator is set per",
        "period. DeltaDeltaQTcF is theta_trt + sum(slope * C) on",
        "deutetrabenazine and 0 on placebo."
      ),
      source_name = "treatment (deutetrabenazine = 1, placebo = 0)"
    )
  )

  covariatesDataExcluded <- list(
    CP_DEUTETRABENAZINE_NGML = list(
      description = "Plasma concentration of the parent drug deutetrabenazine (ng/mL).",
      units = "ng/mL",
      type = "continuous",
      notes = "One of the three analytes in the 7-model selection procedure (Methods). Models containing the parent were not selected: the parent-only model had a significant treatment-specific intercept, and the selected primary model contains only alpha- and beta-HTBZ (Results). No parent slope is reported."
    ),
    QTC_BL = list(
      description = "Baseline QTcF for the individual subject (ms).",
      units = "ms",
      type = "continuous",
      notes = "Entered the model centred on the mean baseline QTcF of the subject's own CYP2D6 population (EM or PM) (Methods). Neither the coefficient nor the two centring means are reported, and the term cancels in the placebo-corrected DeltaDeltaQTcF this file encodes."
    ),
    NTIME = list(
      description = "Nominal post-dose ECG time point (0.33-24 h), categorical.",
      units = "h",
      type = "categorical",
      notes = "Categorical time fixed effect in the C-QTc model (Methods). Coefficients not reported; the term cancels in DeltaDeltaQTcF."
    ),
    CYP2D6_PM = list(
      description = "CYP2D6 poor-metabolizer phenotype (1 = PM, 0 = extensive/intermediate metabolizer).",
      units = "(binary)",
      type = "binary",
      notes = "Defined the two cohorts. The C-QTc model was fitted to the pooled EM and PM data after residual plots showed no clear difference between the populations, so no phenotype term is in the model (Results). Phenotype acts only through the metabolite concentrations."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 36L,
    n_studies = 1L,
    age_range = "23-55 years (mean 42.3 years EM, 39.8 years PM)",
    weight_range = "not reported (BMI 20-30 kg/m^2 by inclusion)",
    sex_female_pct = 69.4,
    race_ethnicity = c(White = 94.4, Other = 5.6),
    disease_state = "Healthy nonsmoking volunteers, CYP2D6 extensive/intermediate (n = 12) or poor (n = 24) metabolizers; ultra-rapid metabolizers excluded.",
    dose_range = paste(
      "Single oral doses of deutetrabenazine 24, 48 and 72 mg or placebo",
      "after a standardized breakfast, in three ascending periods at",
      "least 7 days apart (9 active : 3 placebo per period and cohort)."
    ),
    regions = "single centre (location not reported)",
    notes = paste(
      "Randomized, double-blind, placebo-controlled single-ascending-dose",
      "study. 12-lead ECGs extracted from Holter recordings in up to 10",
      "replicates at -1, -0.75 and -0.5 h and at 0.33-24 h post-dose, time",
      "matched with PK samples. Female percentage and White percentage are",
      "pooled from the cohort figures (EM 67% female, 83% White; PM 71%",
      "female, 100% White). All 36 subjects were in the C-QTc analysis set.",
      "Fitted in SAS."
    )
  )

  ini({
    # Results: 'a very small, not statistically significant treatment
    # effect-specific intercept of 0.5 milliseconds'; Figure 5 caption
    # equation: 'deltaQTcF = 0.51 + ...'.
    cov_on_treatment_e0 <- 0.51
    label("Treatment-specific intercept on DeltaDeltaQTcF (ms)")

    # Figure 5 caption: 'concentrations of alpha-HTBZ x 6.6E-7' with
    # concentrations in pg/mL, i.e. 0.00066 ms per ng/mL. Results print
    # it rounded as '0.0007 ms/ng/mL [90%CI: -0.06943 - 0.07075]', whose
    # midpoint is 0.00066.
    slope_deut_alpha_htbz <- 0.00066
    label("Linear deuterated alpha-HTBZ concentration-DeltaDeltaQTcF slope (ms/(ng/mL))")

    # Results: '0.04 ms/ng/mL [90%CI: -0.018 - 0.098]'; Figure 5 caption:
    # 'Concentrations of beta-HTBZ x 0.00004' per pg/mL.
    slope_deut_beta_htbz <- 0.04
    label("Linear deuterated beta-HTBZ concentration-DeltaDeltaQTcF slope (ms/(ng/mL))")

    # The model has a random intercept and random slopes per subject
    # (Methods), but none of their variances nor the residual variance is
    # reported, so no eta is declared (typical-value model).
    addSd <- fixed(0)
    label("Additive residual error SD on DeltaDeltaQTcF; not reported in source (ms)")
  })

  model({
    # Methods 'Cardiodynamic Evaluation and C-QTc Modeling' (Garnett 2018):
    # DeltaQTcF = intercept + theta_trt * TRT + slope_a * C_alpha +
    # slope_b * C_beta + theta_bl * (QTcF_bl - population mean) + time_k +
    # random effects. The time-matched active-minus-placebo difference
    # leaves theta_trt * TRT + slope_a * C_alpha + slope_b * C_beta, the
    # quantity the paper predicts in Tables 2 and 3 ('the sum of slope x
    # concentration for all included analytes + treatment effect-specific
    # intercept'). Placebo concentrations are 0.
    QTcF <- cov_on_treatment_e0 * ON_TREATMENT +
      slope_deut_alpha_htbz * CP_DEUT_ALPHA_HTBZ_NGML +
      slope_deut_beta_htbz * CP_DEUT_BETA_HTBZ_NGML
    QTcF ~ add(addSd)
  })
}
