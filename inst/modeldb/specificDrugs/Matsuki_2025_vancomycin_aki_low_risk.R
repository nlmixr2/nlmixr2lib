Matsuki_2025_vancomycin_aki_low_risk <- function() {
  description <- paste0(
    "Landmark univariate logistic-regression exposure-safety model for ",
    "vancomycin-associated nephrotoxicity (AKIN serum-creatinine criteria) ",
    "in the LOW-RISK group of Japanese adult inpatients (Matsuki 2025; ",
    "n = 108 patients with none of concomitant tazobactam/piperacillin, ",
    "concomitant diuretics or chronic hepatic disease, 14 with ",
    "nephrotoxicity). The probability of nephrotoxicity is ",
    "1 / (1 + exp(-(-7.11 + 0.008 * AUC_VANCOMYCIN_SS))), where ",
    "AUC_VANCOMYCIN_SS is the individual steady-state daily vancomycin AUC ",
    "in mg*h/L (daily dose / Bayesian individual clearance). There is no PK ",
    "layer and no ODE: exposure enters as a per-subject data column. No ",
    "between-subject random effect and no residual error are estimated ",
    "(Bernoulli likelihood). The companion models are ",
    "Matsuki_2025_vancomycin_aki_high_risk (at least one risk factor), ",
    "Matsuki_2025_vancomycin_aki_all (both groups pooled) and the ",
    "Bayesian-prior PK model Matsuki_2025_vancomycin."
  )
  reference <- paste(
    "Matsuki Y, Kozima Y, Yanagi M, Sako K, Watanabe T, Yasuno N,",
    "Watanabe S. Vancomycin dosing design method considering risk factors for",
    "nephrotoxicity. J Pharm Health Care Sci. 2025;11:14.",
    "doi:10.1186/s40780-025-00416-7.",
    sep = " "
  )
  vignette <- "Matsuki_2025_vancomycin"
  units <- list(
    time = "n/a (static landmark exposure-response regression evaluated once per subject over the vancomycin course; no time dimension)",
    dosing = "n/a (no dose events; the dose enters only through the AUC_VANCOMYCIN_SS exposure column)",
    concentration = "prob_aki (probability of AKIN-defined nephrotoxicity during vancomycin therapy, 0-1; also logit_aki)"
  )

  covariateData <- list(
    AUC_VANCOMYCIN_SS = list(
      description = "Individual steady-state daily vancomycin AUC: the vancomycin dose given over a day divided by the individual clearance estimated by Bayesian forecasting from measured steady-state peak and trough serum concentrations.",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the logit LINEARLY and UNCENTRED (Matsuki 2025 Results,",
        "'Results of the logistic regression analysis'), so the intercept is",
        "an extrapolated anchor at zero exposure. The Bayesian prior is",
        "Matsuki_2025_vancomycin (Table 1: Yasuhara 1998 Japanese adult",
        "model with the creatinine-clearance limit raised from 85 to 120",
        "mL/min). Low-risk group median [range] 572 [306-1217] mg*h/L",
        "(Table 4)."
      ),
      source_name = "AUCss"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 108L,
    n_studies = 1L,
    n_observations = "108 binary records, one per patient; 14 (13.0 percent) developed nephrotoxicity (Matsuki 2025 Results; Table 4 prints 13.5 percent for 14 of 108).",
    age_range = "Adults 18 years and older; median [range] 76 [33-95] years (Table 4).",
    weight_range = "Median [range] 51.7 [29.2-124.6] kg (Table 4).",
    sex_female_pct = 50.0,
    race_ethnicity = "Japanese (single centre, Kashiwa Kosei General Hospital, Japan).",
    disease_state = paste(
      "Adult inpatients treated with intravenous vancomycin for infection",
      "who had none of the independent nephrotoxicity risk factors of the",
      "multivariable screen other than exposure: no concomitant",
      "tazobactam/piperacillin, no concomitant diuretics and no chronic",
      "hepatic disease (Table 3). Patients on haemodialysis or continuous renal",
      "replacement therapy, treated for 2 days or less, or with only one",
      "peak or trough concentration were excluded."
    ),
    dose_range = paste(
      "Intravenous vancomycin adjusted by therapeutic drug monitoring to an",
      "AUC of 400-600 mg*h/L; initial dose median 24.9 [9.0-46.7] mg/kg,",
      "maintenance dose 28.8 [7.4-63.9] mg/kg/day (Table 4)."
    ),
    regions = "Japan",
    renal_function = "Cockcroft-Gault creatinine clearance median [range] 55.3 [14.0-120] mL/min; serum creatinine 0.72 [0.26-6.7] mg/dL (Table 4).",
    notes = paste(
      "Single-centre retrospective cohort, April 2021 to November 2022.",
      "Nephrotoxicity follows the Acute Kidney Injury Network",
      "classification: serum creatinine rise >= 0.3 mg/dL or >= 50 percent",
      "from the pre-treatment level in at least two consecutive",
      "measurements, comparing the highest value up to 3 days before the",
      "start of vancomycin with the highest value up to 7 days after its",
      "end. Analysed in R 3.5.0 and JMP 9.03. CART and ROC analyses put",
      "the AUC threshold for this group at 638.7 mg*h/L (ROC AUC 0.83)."
    )
  )

  ini({
    # ==================================================================
    # Matsuki 2025 Methods (equation image Equ1):
    #   P = 1 / (1 + exp(-(beta0 + beta1 * x1 + ...)))
    # with the single regressor AUCss. Results, 'Results of the logistic
    # regression analysis': Low-risk group intercept -7.11 (SE 1.587),
    # partial regression coefficient 0.008 (SE 0.002), both p < 0.001.
    # The slope is printed to one significant figure. Table 5 and the
    # Figure 3 annotation (13.5 percent at 638.7 mg*h/L) were computed
    # from the unrounded slope: with the intercept as printed they match
    # a slope of about 0.00822, inside the printed rounding interval
    # [0.0075, 0.0085]. The printed value is kept; the vignette shows both.
    # ==================================================================
    logit_ref <- -7.11; label("Logit of the nephrotoxicity probability at zero vancomycin AUCss, low-risk group (unitless)") # Matsuki 2025 Results: Low-risk intercept -7.11 (SE 1.587)
    cov_auc_logit <- 0.008; label("Log-odds of nephrotoxicity per mg*h/L of steady-state vancomycin AUC, low-risk group (unitless)") # Matsuki 2025 Results: Low-risk partial regression coefficient 0.008 (SE 0.002); Table 5 implies about 0.00822 unrounded

    # No between-subject variability and no residual error: the source is a
    # logistic regression with a Bernoulli likelihood. The fixed additive
    # residual below exists only so that rxode2 has an error model to
    # attach to the probability; it is not a published quantity.
    addSd_prob_aki <- fixed(0.001); label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_aki <- logit_ref + cov_auc_logit * AUC_VANCOMYCIN_SS

    prob_aki <- expit(logit_aki)

    prob_aki ~ add(addSd_prob_aki)
  })
}
