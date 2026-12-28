Song_2014_edoxaban_bleeding <- function() {
  description <- paste(
    "Univariate binomial logistic-regression exposure-safety model for the",
    "probability of any bleeding event over 3 months of oral edoxaban",
    "treatment in adults with nonvalvular atrial fibrillation (Song 2014,",
    "phase 2 study PRT018, N = 585). Among 12 univariate PK exposure and",
    "intrinsic FXa (iFXa) predictors tested in R (Table 3), the duration",
    "during the 24-hour steady-state dosing interval for which model-predicted",
    "iFXa remained at or below 15% of normal human plasma (T_IFXA_LE15,",
    "p = 0.000126) best predicted observed bleeding incidence across 30 mg QD",
    "(5.5%), 60 mg QD (7.3%), 30 mg BID (12.7%), and 60 mg BID (18.3%).",
    "Static landmark model with no ODE state; T_IFXA_LE15 is supplied as a",
    "subject-level covariate derived from the companion PK/PD model",
    "Song_2014_edoxaban. Source likelihood is Bernoulli (no IIV and no",
    "estimated residual error).",
    sep = " "
  )
  reference <- paste(
    "Song S, Kang D, Halim AB, Miller R.",
    "Population pharmacokinetic-pharmacodynamic modeling analysis of",
    "intrinsic FXa and bleeding from edoxaban treatment.",
    "J Clin Pharmacol. 2014;54(8):910-916.",
    "doi:10.1002/jcph.306.",
    sep = " "
  )
  vignette <- "Song_2014_edoxaban"
  units <- list(
    time = "n/a (static landmark exposure-safety regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the T_IFXA_LE15 covariate column)",
    concentration = "prob_bleeding (probability of any bleeding event over 3 months, 0-1; also logit_bleeding)"
  )

  covariateData <- list(
    T_IFXA_LE15 = list(
      description = "Hours per 24-hour steady-state dosing interval with intrinsic FXa activity at or below 15% of normal human plasma",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Derived per subject from steady-state individual iFXa trajectories",
        "of the companion PK/PD model modellib('Song_2014_edoxaban'). Bounded",
        "in [0, 24] h. Reported regimen means in PRT018 (Song 2014 p. 915):",
        "9.2 h (30 mg QD), 13.7 h (60 mg QD), 18.8 h (30 mg BID), and 21.6 h",
        "(60 mg BID). Specific to the 2-stage chromogenic Russell's viper",
        "venom intrinsic FXa assay used in PRT018.",
        sep = " "
      ),
      source_name = "T(iFXa <= 15%)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 585L,
    n_studies = 1L,
    n_observations = "585 binary all-bleeding event records over 3 months of edoxaban therapy in PRT018 (94 total patients with bleeding: 13 in 30 mg QD, 17 in 60 mg QD, 31 in 30 mg BID, 33 in 60 mg BID; Table 4)",
    age_range = "41-85 years (mean 65.2, SD 8.5; Table 1)",
    weight_range = "42.0-165.3 kg (mean 88.3, SD 18.2; printed as [420, 1653] in Table 1)",
    sex_female_pct = 36.9,
    race_ethnicity = c(White = 97.6, Black = 0.2, Other = 2.2),
    disease_state = "Nonvalvular atrial fibrillation (NVAF) patients randomized to edoxaban in phase 2 study PRT018 (Weitz et al. 2010)",
    dose_range = "30 mg QD, 60 mg QD, 30 mg BID, and 60 mg BID orally for 3 months (60 mg BID arm terminated early due to unacceptable bleeding risk)",
    notes = "Demographics from Song 2014 Table 1 PD dataset (p. 913; footnote states patients in the logistic regression dataset are the same as the PK/PD dataset). CLcr mean 88.4 +/- 29.9 mL/min (range 32.1-246.8 mL/min, printed [321, 2468]), BMI mean 30.3 +/- 5.4 kg/m^2, height mean 170.6 +/- 9.6 cm."
  )

  ini({
    # Univariate logistic regression for all bleeding events on T(iFXa <= 15%)
    # (Song 2014 Methods p. 912 and Table 3 p. 914):
    #   logit(p) = Intercept + Slope * T(iFXa <= 15%)
    logit_ref           <- -3.24;  label("Logit of 3-month bleeding probability at T_IFXA_LE15 = 0 h (unitless)")       # Table 3 row 'T(iFXa <= 15%)': Intercept = -3.24 (SE 0.37)
    cov_t_ifxa_le15_logit <- 0.0674; label("Log-odds of 3-month bleeding per hour with iFXa <= 15% over 24 h (1/h)")      # Table 3 row 'T(iFXa <= 15%)': Slope = 0.0674 (SE 0.0188, p = 0.000126)

    # Bernoulli likelihood in the source; fixed placeholder additive SD so rxode2 has an error model.
    addSd_prob_bleeding <- fixed(0.001); label("Placeholder additive residual SD on the typical-value bleeding probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_bleeding <- logit_ref + cov_t_ifxa_le15_logit * T_IFXA_LE15
    prob_bleeding  <- expit(logit_bleeding)

    prob_bleeding ~ add(addSd_prob_bleeding)
  })
}
