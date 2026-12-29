Matsuki_2025_vancomycin_aki_all <- function() {
  description <- paste0(
    "Landmark univariate logistic-regression exposure-safety model for ",
    "vancomycin-associated nephrotoxicity (AKIN serum-creatinine criteria) ",
    "in ALL Japanese adult inpatients of the cohort, high- and low-risk ",
    "groups pooled (Matsuki 2025; n = 212, 47 with nephrotoxicity). The ",
    "probability of nephrotoxicity is ",
    "1 / (1 + exp(-(-4.60 + 0.005 * AUC_VANCOMYCIN_SS))), where ",
    "AUC_VANCOMYCIN_SS is the individual steady-state daily vancomycin AUC ",
    "in mg*h/L (daily dose / Bayesian individual clearance). There is no PK ",
    "layer and no ODE: exposure enters as a per-subject data column. No ",
    "between-subject random effect and no residual error are estimated ",
    "(Bernoulli likelihood). The companion models are ",
    "Matsuki_2025_vancomycin_aki_high_risk (at least one risk factor), ",
    "Matsuki_2025_vancomycin_aki_low_risk (no risk factor) and the ",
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
        "mL/min). Median [range] 551 [230-1036] mg*h/L in patients without",
        "and 656 [287-1984] mg*h/L in patients with nephrotoxicity (Table 2).",
        "Table 3 univariate odds ratio 1.005 (95% CI 1.003-1.008) per mg*h/L,",
        "the exponential of this slope."
      ),
      source_name = "AUCss"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 212L,
    n_studies = 1L,
    n_observations = "212 binary records, one per patient; 47 (22.2 percent) developed nephrotoxicity (Matsuki 2025 Results and Table 2).",
    age_range = "Adults 18 years and older; median 79 years in both outcome groups, range 19-98 years (Table 2).",
    weight_range = "Median 51.3 kg without and 49.1 kg with nephrotoxicity, range 27.0-135.7 kg (Table 2).",
    sex_female_pct = 44.8,
    race_ethnicity = "Japanese (single centre, Kashiwa Kosei General Hospital, Japan).",
    disease_state = paste(
      "Adult inpatients treated with intravenous vancomycin for infection",
      "regardless of the nephrotoxicity risk factors of the multivariable",
      "screen (104 high-risk patients with concomitant",
      "tazobactam/piperacillin, concomitant diuretics or chronic hepatic",
      "disease, and 108 low-risk patients without; Tables 3-4). Patients on haemodialysis or continuous renal",
      "replacement therapy, treated for 2 days or less, or with only one",
      "peak or trough concentration were excluded."
    ),
    dose_range = paste(
      "Intravenous vancomycin adjusted by therapeutic drug monitoring to an",
      "AUC of 400-600 mg*h/L; maintenance dose median 25.7 [3.5-63.9]",
      "mg/kg/day without and 28.3 [5.4-62.3] mg/kg/day with nephrotoxicity",
      "(Table 2)."
    ),
    regions = "Japan",
    renal_function = "Cockcroft-Gault creatinine clearance median 49.6 mL/min without and 54.4 mL/min with nephrotoxicity, range 4.9-120 mL/min (Table 2).",
    notes = paste(
      "Single-centre retrospective cohort, April 2021 to November 2022.",
      "Nephrotoxicity follows the Acute Kidney Injury Network",
      "classification: serum creatinine rise >= 0.3 mg/dL or >= 50 percent",
      "from the pre-treatment level in at least two consecutive",
      "measurements, comparing the highest value up to 3 days before the",
      "start of vancomycin with the highest value up to 7 days after its",
      "end. Analysed in R 3.5.0 and JMP 9.03."
    )
  )

  ini({
    # ==================================================================
    # Matsuki 2025 Methods (equation image Equ1):
    #   P = 1 / (1 + exp(-(beta0 + beta1 * x1 + ...)))
    # with the single regressor AUCss. Results, 'Results of the logistic
    # regression analysis': all cases intercept -4.60 (SE 0.834), partial
    # regression coefficient 0.005 (SE 0.001), both p < 0.001. The slope
    # is printed to one significant figure. Table 5 was computed from the
    # unrounded slope: with the intercept as printed it matches a slope of
    # about 0.00547, inside the printed rounding interval
    # [0.0045, 0.0055] and consistent with the Table 3 univariate odds
    # ratio 1.005. The printed value is kept; the vignette shows both.
    # ==================================================================
    logit_ref <- -4.60; label("Logit of the nephrotoxicity probability at zero vancomycin AUCss, all patients (unitless)") # Matsuki 2025 Results: all-cases intercept -4.60 (SE 0.834)
    cov_auc_logit <- 0.005; label("Log-odds of nephrotoxicity per mg*h/L of steady-state vancomycin AUC, all patients (unitless)") # Matsuki 2025 Results: all-cases partial regression coefficient 0.005 (SE 0.001); Table 3 univariate OR 1.005; Table 5 implies about 0.00547 unrounded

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
