PonceBobadilla_2023_upadacitinib_induction_endoimp <- function() {
  description <- paste0(
    "Landmark logistic exposure-response model for the probability of ",
    "endoscopic improvement at the end of 8-week induction in adults with ",
    "moderately to severely active ulcerative colitis (1,234 patients ",
    "from phase 2b Study 1 and phase 3 Studies 2 and 4; placebo or ",
    "upadacitinib 7.5-45 mg once daily). Endoscopic improvement is Mayo ",
    "endoscopic subscore <= 1 (OSM Table 2). Drug effect is logarithmic ",
    "in exposure, beta * log(1 + CAV), with CAV the steady-state average ",
    "plasma concentration (ng/mL) from ",
    "modellib('PonceBobadilla_2023_upadacitinib') and 0 for placebo. ",
    "Pre-specified stratification covariates on the logit: Bio-IR status, ",
    "baseline corticosteroid use, baseline Adapted Mayo score > 7, and ",
    "study (Study 2 and Study 4 versus Study 1). No between-subject ",
    "variability and no residual error in the source (Bernoulli ",
    "likelihood). Model-predicted response by arm in Figure 5 of the ",
    "paper: 7, 20, 26, 34 and 39% for placebo, 7.5, 15, 30 and 45 mg. One ",
    "of nine exposure-response models in the ",
    "PonceBobadilla_2023_upadacitinib_* family."
  )
  reference <- paste(
    "Ponce-Bobadilla AV, Stodtmann S, Eckert D, Zhou W, Liu W, Mohamed M-EF.",
    "Upadacitinib population pharmacokinetics and exposure-response",
    "relationships in ulcerative colitis patients. Clin Pharmacokinet.",
    "2023;62(1):101-112. doi:10.1007/s40262-022-01191-6.",
    "Coefficients from Supplementary Table 7 of the Online Supplementary",
    "Material (OSM), block 'Endoscopic Improvement [NRI]'; model form from the OSM Methods",
    "'Exposure-response analysis'. The exposure metric is the steady-state",
    "average concentration from modellib('PonceBobadilla_2023_upadacitinib').",
    sep = " "
  )
  vignette <- "PonceBobadilla_2023_upadacitinib"
  units <- list(
    time = "n/a (static landmark logistic regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_endoimp (probability of endoscopic improvement at Week 8, 0-1; not a drug concentration)"
  )

  covariateData <- list(
    CAV = list(
      description = "Model-estimated steady-state average upadacitinib plasma concentration over the once-daily dosing interval.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Enters the logit as log(1 + CAV), natural log, uncentered, so the ",
        "intercept is the logit at zero exposure (the placebo arm). The OSM ",
        "Methods compute it per subject as Dose x F_ER / (CL/F x 24 h) from ",
        "the post hoc estimates of ",
        "modellib('PonceBobadilla_2023_upadacitinib'), and set it to 0 for ",
        "every placebo patient. The +1 inside the logarithm makes the ",
        "exposure term vanish at zero, so the unit matters: CAV must be ",
        "supplied in ng/mL. Model-estimated steady-state medians in ",
        "ulcerative colitis (OSM Table 5): 6.69, 14.3, 27.2 and 41.4 ng/mL at ",
        "7.5, 15, 30 and 45 mg once daily."
      ),
      source_name = "CAVG"
    ),
    BIOLOGIC_IR = list(
      description = "Biologic therapy-intolerant or inadequate responder (Bio-IR) indicator (1 = Bio-IR, 0 = not).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Bio-IR, the paper's 'no' category).",
      notes = paste0(
        "Pre-specified stratification variable (OSM Methods). Log-odds shift ",
        "-0.922 for Bio-IR versus non-Bio-IR (OSM Table 7). Non-Bio-IR ",
        "includes biologic-naive patients and patients exposed to a biologic ",
        "without intolerance or inadequate response. OSM Table 7 prints this ",
        "coefficient as +0.922 but its 95% CI as (-1.2, -0.64); the sign is a ",
        "misprint and -0.922 is encoded. See the vignette Errata."
      ),
      source_name = "Bio-IR"
    ),
    CONMED_STEROID = list(
      description = "Systemic corticosteroid use at induction baseline (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no corticosteroid use).",
      notes = paste0(
        "Time-fixed pre-specified stratification variable. Log-odds shift ",
        "0.201 (OSM Table 7, row 'Baseline Corticosteroid Use (yes versus ",
        "no)')."
      ),
      source_name = "Baseline Corticosteroid Use"
    ),
    SCORE_AMAYO = list(
      description = "Baseline Adapted Mayo score for ulcerative colitis (stool-frequency + rectal-bleeding + endoscopic subscores, 0-9).",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Enters only through the stratification indicator (SCORE_AMAYO > 7), ",
        "computed in model(); reference category is a score <= 7. Log-odds ",
        "shift -0.241 for a baseline score > 7 (OSM Table 7, row 'Baseline ",
        "Adapted Mayo Score (>7 versus <=7)').",
        " Units: 0-9."
      ),
      source_name = "Baseline Adapted Mayo Score"
    ),
    STUDY_UPA_UC_S2 = list(
      description = "Ulcerative colitis induction Study 2 indicator (1 = Study 2, the phase 3 induction substudy of NCT02819635; 0 = other).",
      units = "(binary)",
      type = "binary",
      reference_category = "0. Study 1 (the phase 2b dose-ranging induction study) is the reference for both study indicators.",
      notes = "Log-odds shift -0.188 (OSM Table 7, row 'Study 2'). Set to 0 to predict a Study 1 patient.",
      source_name = "Study 2"
    ),
    STUDY_UPA_UC_S4 = list(
      description = "Ulcerative colitis induction Study 4 indicator (1 = Study 4, the replicate phase 3 induction study NCT03653026; 0 = other).",
      units = "(binary)",
      type = "binary",
      reference_category = "0. Study 1 (the phase 2b dose-ranging induction study) is the reference for both study indicators.",
      notes = "Log-odds shift 0.152 (OSM Table 7, row 'Study 4'). Set to 0 to predict a Study 1 patient.",
      source_name = "Study 4"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1234L,
    n_studies = 3L,
    age_median = "41 years (OSM Table 8 scaling median)",
    weight_median = "70.35 kg (OSM Table 8 scaling median)",
    sex_female_pct = 38,
    disease_state = "Moderately to severely active ulcerative colitis; 58% biologic-intolerant or inadequate responders in the PK subset (OSM Table 3).",
    dose_range = "Placebo or upadacitinib 7.5, 15, 30 or 45 mg once daily (extended-release tablet) for 8 weeks; 7.5-30 mg only in Study 1.",
    regions = "Multinational; Study 1 (phase 2b, 248 main-group patients), Study 2 (phase 3, 472) and Study 4 (phase 3, 514).",
    notes = paste0(
      "Week-8 landmark logistic regression, one record per patient with ",
      "non-responder imputation, fitted with glm in R 4.0.2. The ",
      "sex percentage is from the ulcerative colitis PK subset (OSM Table 3); ",
      "the exposure-response set is not tabulated separately. Other medians ",
      "(OSM Table 8): CRP 4.78 mg/L, fecal calprotectin 1737 mg/kg, albumin ",
      "4.3 g/dL, disease duration 5.85 years."
    )
  )

  ini({
    # OSM Table 7, block 'Endoscopic Improvement [NRI]' under 'Induction Endpoints'. Every
    # coefficient is on the log-odds scale and was estimated; the 95% CIs and
    # p-values are as printed.
    logite0 <- -2.17
    label("Logit of the probability of endoscopic improvement at Week 8 for a reference placebo patient (unitless)") # OSM Table 7 Intercept = -2.17 (95% CI -2.67, -1.67)
    cov_cav_endoimp <- 0.593
    label("Log-odds shift per unit of log(1 + CAV), CAV in ng/mL (unitless)") # OSM Table 7 log(1+CAVG) = 0.593 (95% CI 0.483, 0.704), p < 0.05
    cov_biologic_ir_endoimp <- -0.922
    label("Log-odds shift for biologic-intolerant or inadequate responders (unitless)") # OSM Table 7 Bio-IR (yes versus no) = printed +0.922 with 95% CI -1.2, -0.64; the CI and the OSM Table 9 refit (-0.962) fix the sign as negative, p < 0.05
    cov_conmed_steroid_endoimp <- 0.201
    label("Log-odds shift for baseline corticosteroid use (unitless)") # OSM Table 7 corticosteroid use (yes versus no) = 0.201 (95% CI -0.0829, 0.484), p not significant
    cov_score_amayo_endoimp <- -0.241
    label("Log-odds shift for a baseline Adapted Mayo score above 7 (unitless)") # OSM Table 7 Baseline Adapted Mayo Score (>7 versus <=7) = -0.241 (95% CI -0.522, 0.04), p not significant
    cov_study_upa_uc_s2_endoimp <- -0.188
    label("Log-odds shift for Study 2 versus Study 1 (unitless)") # OSM Table 7 Study 2 = -0.188 (95% CI -0.58, 0.204), p not significant
    cov_study_upa_uc_s4_endoimp <- 0.152
    label("Log-odds shift for Study 4 versus Study 1 (unitless)") # OSM Table 7 Study 4 = 0.152 (95% CI -0.229, 0.533), p not significant

    # The source maximises a Bernoulli likelihood on a 0/1 outcome; this
    # placeholder residual only lets nlmixr2 accept the model for simulation.
    addSd_prob_endoimp <- fixed(0.001)
    label("Placeholder additive residual SD on prob_endoimp; not from the source (unitless)")
  })

  model({
    # OSM Methods: logit P = alpha + f(Cavg) + sum(beta_j * x_j).
    amayo_gt7 <- 0
    if (SCORE_AMAYO > 7) amayo_gt7 <- 1
    logit_endoimp <- logite0 +
      cov_cav_endoimp * log(1 + CAV) +
      cov_biologic_ir_endoimp * BIOLOGIC_IR +
      cov_conmed_steroid_endoimp * CONMED_STEROID +
      cov_score_amayo_endoimp * amayo_gt7 +
      cov_study_upa_uc_s2_endoimp * STUDY_UPA_UC_S2 +
      cov_study_upa_uc_s4_endoimp * STUDY_UPA_UC_S4
    prob_endoimp <- expit(logit_endoimp)
    prob_endoimp ~ add(addSd_prob_endoimp)
  })
}
