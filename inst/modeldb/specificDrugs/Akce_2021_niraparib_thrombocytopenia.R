Akce_2021_niraparib_thrombocytopenia <- function() {
  description <- paste(
    "Binomial logistic-regression exposure-safety model for grade >= 3",
    "thrombocytopenia in women with newly diagnosed advanced ovarian cancer",
    "receiving niraparib 200 or 300 mg once daily as first-line maintenance",
    "in the PRIMA trial (Akce 2021, n = 480, 186 events). The probability",
    "of the event is expit(-1.110 + 0.164 * AUC_NIRAPARIB_SS - 0.0196 * WT",
    "- 0.00314 * PLT), with the steady-state AUC based on the starting dose",
    "in ug*h/mL, baseline body weight in kg and baseline platelet count in",
    "10^9/L, all uncentred (Akce 2021 Supplementary Table S2). There is no",
    "PK layer and no ODE: the exposure is supplied as a data column, derived",
    "in the source from a niraparib population PK model. No between-subject",
    "random effect and no residual error are estimated (Bernoulli",
    "likelihood).",
    sep = " "
  )
  reference <- paste(
    "Akce M, El-Khoueiry A, Piha-Paul SA, Bacque E, Pan P, Zhang ZY,",
    "Ewesuedo R, Gupta D, Tang Y, Milton A, Zajic S, Judson PL, O'Bryant CL.",
    "Pharmacokinetics and safety of niraparib in patients with moderate",
    "hepatic impairment. Cancer Chemother Pharmacol. 2021;88(5):825-836.",
    "doi:10.1007/s00280-021-04329-8.",
    "Logistic-regression coefficients from Supplementary Table S2.",
    sep = " "
  )
  vignette <- "Akce_2021_niraparib"
  units <- list(
    time = "n/a (static landmark exposure-safety regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_NIRAPARIB_SS covariate column)",
    concentration = "prob_thrombocytopenia_grade3 (probability of grade >= 3 thrombocytopenia, 0-1; also logit_thrombocytopenia_grade3)"
  )

  covariateData <- list(
    AUC_NIRAPARIB_SS = list(
      description = "Individual niraparib steady-state AUC over the 24 h once-daily dosing interval at the starting dose (the paper's AUCss 'based on starting dose'), from a niraparib population PK model.",
      units = "ug*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Supplied as data: this model has no PK layer. Akce 2021 derived it",
        "from the population PK model developed on NCT00749502, NOVA, QUADRA",
        "and PRIMA ('manuscript in preparation' at publication); the",
        "published successor is packaged as Gaffney_2026_niraparib, where",
        "AUCss = dose * F / (CL/F). A starting-dose (nominal) metric: it",
        "does not reflect dose interruptions or reductions. Enters the logit",
        "uncentred, per 1 ug*h/mL. PRIMA exposure-response dataset range",
        "6.58-59 ug*h/mL, quartile bounds 13.2, 16.2 and 19.2 (Supplementary",
        "Figure S1a).",
        sep = " "
      ),
      source_name = "AUCss"
    ),
    WT = list(
      description = "Baseline body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the logit uncentred, per kg (Supplementary Table S2 row",
        "'Baseline body weight, kg'). PRIMA exposure-response dataset range",
        "38-116 kg, quartile bounds 58.1, 66 and 76.4 kg (Supplementary",
        "Figure S1c).",
        sep = " "
      ),
      source_name = "weight (Baseline body weight, kg)"
    ),
    PLT = list(
      description = "Baseline platelet count.",
      units = "10^9 cells/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed baseline value. Enters the logit uncentred, per",
        "10^9/L (Supplementary Table S2 row 'Baseline platelet count,",
        "(x10^9/L)'). PRIMA exposure-response dataset range 100-662 x 10^9/L,",
        "quartile bounds 189, 234 and 283 (Supplementary Figure S1b, axis in",
        "x10^3/uL, the same numeric scale).",
        sep = " "
      ),
      source_name = "platelets (Baseline platelet count)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at baseline.",
      units = "years",
      type = "continuous",
      notes = "Included in the full model as a continuous variable and removed by backward deletion (stepAIC, then P >= 0.05); Akce 2021 Results 'Exposure-response modeling'. The univariate plot (Supplementary Figure S1d) showed the probability rising with age."
    ),
    HEPIMP = list(
      description = "NCI-ODWG hepatic impairment category.",
      units = "(categorical)",
      type = "categorical",
      notes = "Included in the full model as a categorical variable and removed by backward deletion; the category levels are not reported. The moderate-impairment scenario of Akce 2021 Figure 2a instead scales AUCss by 1.56 (the AUCinf ratio of the hepatic impairment study) and keeps this model's coefficients."
    ),
    ECOG_GE1 = list(
      description = "ECOG performance status.",
      units = "(categorical)",
      type = "categorical",
      notes = "Included in the full model as a categorical variable and removed by backward deletion; the coding of the categories is not reported, so the indicator name is a placeholder for the screened ECOG status."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 480L,
    n_studies = 1L,
    n_observations = "480 binary grade >= 3 thrombocytopenia records, one per patient, 186 events (Supplementary Figure S1 bin counts 26 + 37 + 51 + 72)",
    age_range = "not reported for the exposure-response dataset",
    weight_range = "38-116 kg, median 66 kg (Supplementary Figure S1c quartile bounds)",
    sex_female_pct = 100,
    race_ethnicity = "predominantly White; race not included in the model 'due to a limited number of non-white patients' (percentages not reported)",
    disease_state = "newly diagnosed advanced ovarian cancer, first-line maintenance after response to platinum-based chemotherapy (PRIMA trial, Gonzalez-Martin 2019)",
    dose_range = "niraparib 200 or 300 mg orally once daily (starting dose)",
    regions = "PRIMA multinational phase 3 trial; regional breakdown not reported in Akce 2021",
    baseline_platelets = "100-662 x 10^9/L, median 234 (Supplementary Figure S1b quartile bounds)",
    exposure = "AUCss 6.58-59 ug*h/mL, median 16.2 (Supplementary Figure S1a quartile bounds)",
    notes = paste(
      "The model was fitted to PRIMA data only. The hepatic impairment",
      "study itself (NCT03359850; 9 patients with normal hepatic function",
      "and 8 with moderate impairment, single 300 mg dose) contributed only",
      "the 1.56-fold AUC ratio used in the paper's dose-scenario",
      "simulations, and was analysed by non-compartmental analysis.",
      sep = " "
    )
  )

  ini({
    # Akce 2021 Supplementary Table S2 'Grade >=3 thrombocytopenia model
    # parameter estimates' and the printed final equation beneath it:
    # log(p/(1-p)) = -1.110 + 0.164 x AUCss - 0.0196 x weight - 0.00314 x platelets
    # Covariates are NOT centred, so the intercept is the logit at zero
    # exposure, weight and platelets, not a reference-patient value.
    logit_ref <- -1.110; label("Logit of the grade >= 3 thrombocytopenia probability at AUCss = 0, WT = 0 kg and PLT = 0 (unitless logit)") # Supplementary Table S2 Intercept -1.110 (RSE 59.1%, P = 0.0903)

    e_auc_logit <- 0.164; label("Log-odds of grade >= 3 thrombocytopenia per 1 ug*h/mL increase in AUCss (unitless logit)") # Supplementary Table S2 AUCss 0.164 (RSE 14.6%, P < 0.0001); odds ratio 1.18 (1.13-1.24) = exp(0.164)
    e_wt_logit <- -0.0196; label("Log-odds of grade >= 3 thrombocytopenia per 1 kg increase in baseline body weight (unitless logit)") # Supplementary Table S2 Baseline body weight -0.0196 (RSE 36.9%, P = 0.0068); odds ratio 0.981 (0.967-0.994) = exp(-0.0196)
    e_plt_logit <- -0.00314; label("Log-odds of grade >= 3 thrombocytopenia per 1 x 10^9/L increase in baseline platelet count (unitless logit)") # Supplementary Table S2 Baseline platelet count -0.00314 (RSE 43.1%, P = 0.0204); odds ratio 0.997 (0.994-0.999) = exp(-0.00314)

    # The source is a binary logistic regression (R glm); a Bernoulli
    # likelihood has no residual error and no random effects were
    # estimated. This tiny fixed additive residual only gives rxode2 an
    # error model to attach to the probability.
    addSd_prob_thrombocytopenia_grade3 <- fixed(0.001); label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli (no source residual)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_thrombocytopenia_grade3 <- logit_ref +
      e_auc_logit * AUC_NIRAPARIB_SS +
      e_wt_logit * WT +
      e_plt_logit * PLT

    prob_thrombocytopenia_grade3 <- expit(logit_thrombocytopenia_grade3)

    prob_thrombocytopenia_grade3 ~ add(addSd_prob_thrombocytopenia_grade3)
  })
}
