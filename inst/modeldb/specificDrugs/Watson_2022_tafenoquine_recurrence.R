Watson_2022_tafenoquine_recurrence <- function() {
  description <- "Logistic dose-response model for the probability of any Plasmodium vivax recurrence within 4 months of chloroquine-based treatment of acute vivax malaria with single-dose tafenoquine, 14-day low-dose primaquine or no radical cure (Watson 2022 individual patient data meta-analysis, efficacy population n = 1073). Linear on the logit scale in the tafenoquine mg/kg dose, the total primaquine mg/kg dose and log10 baseline parasitaemia; the study-site random intercept is set to zero (typical site). Algebraic and deterministic: no ODE state, no dose record, no IIV. Companion PK model from the same paper: modellib('Watson_2022_tafenoquine')."
  reference <- paste(
    "Watson JA, Commons RJ, Tarning J, Simpson JA, Llanos Cuentas A, Lacerda MVG,",
    "Green JA, Koh GCKW, Chu CS, Nosten FH, Price RN, Day NPJ, White NJ (2022).",
    "The clinical pharmacology of tafenoquine in the radical cure of Plasmodium",
    "vivax malaria: An individual patient data meta-analysis.",
    "eLife 11:e83433. doi:10.7554/eLife.83433.",
    "Coefficients: the fixed effects of the mixed-effects logistic regression",
    "drawn as the 'Logistic' curve of Appendix 1 - figure 6, printed in the authors'",
    "deposited analysis (github.com/jwatowatson/Tafenoquine-efficacy, TQ_efficacy.md,",
    "section 'compare logistic and EMAX'; Software Heritage",
    "swh:1:rev:76f61918f2beaaaab0de4f5ccb3cf6cfc6503698, cited in the paper's",
    "Data availability statement).",
    sep = " "
  )
  vignette <- "Watson_2022_tafenoquine"
  units <- list(
    time = "n/a (landmark probability over a fixed 4-month window)",
    dosing = "n/a (exposure-response model; doses enter as the DOSE_TAFENOQUINE_MGKG and DOSE_PRIMAQUINE_CUM_MGKG covariates, not as dose records)",
    concentration = "probability (unitless, 0-1)"
  )

  covariateData <- list(
    DOSE_TAFENOQUINE_MGKG = list(
      description = "Single tafenoquine dose in mg base per kg of body weight; 0 for patients who did not receive tafenoquine",
      units = "mg/kg",
      type = "continuous",
      notes = "Recorded dose divided by recorded weight (Materials and methods, 'Efficacy models'). Observed range 0.5-14.3 mg/kg among the 634 tafenoquine recipients; the recommended 300 mg adult dose is 5 mg/kg at 60 kg. Enters linearly and uncentred on the logit.",
      source_name = "tqmgkgtot"
    ),
    DOSE_PRIMAQUINE_CUM_MGKG = list(
      description = "Total primaquine course dose in mg base per kg of body weight; 0 for patients who did not receive primaquine",
      units = "mg/kg",
      type = "continuous",
      notes = "15 mg base daily for 14 days divided by body weight; 3.5 mg/kg is the target total dose (Results, 'Weight-adjusted radical cure efficacy of single-dose tafenoquine'). The paper describes it as an indicator for the primaquine arm multiplied by the primaquine mg/kg dose, which is the same column because it is zero off the primaquine arm.",
      source_name = "pqmgkgtot"
    ),
    PARA = list(
      description = "Baseline (day 0) asexual P. vivax parasite density",
      units = "parasites/uL",
      type = "continuous",
      notes = "Time-fixed admission value. Enters as log10(PARA), uncentred, so the intercept is the logit at 1 parasite/uL. Table 1 group medians 4174-6143 /uL; the authors' prediction curves use log10(PARA) = 3.5 (3162 /uL).",
      source_name = "logpara0 (log10 parasitaemia)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1073L,
    n_studies = 3L,
    age_range = "adults; arm means 33-37 years (SD 13-17)",
    weight_range = "arm means 51-72 kg",
    sex_female_pct = 27.8,
    disease_state = "Uncomplicated Plasmodium vivax malaria treated with chloroquine (1500 mg base over 3 days), randomised to single-dose tafenoquine (50-600 mg; n = 634), primaquine 15 mg daily for 14 days (n = 257) or no 8-aminoquinoline (n = 182). G6PD activity > 70% of the population median.",
    dose_range = "Tafenoquine 0.5-14.3 mg/kg single dose; primaquine about 3.5 mg/kg total",
    regions = "Brazil, Cambodia, Colombia, Ethiopia, India, Peru, Philippines, Thailand, Vietnam",
    notes = "Efficacy population of DETECTIVE part 1 (phase 2b), DETECTIVE part 2 (phase 3) and GATHER (phase 3), Table 1. Endpoint: any P. vivax recurrence within 4 months; 12 patients with incomplete follow-up coded as no recurrence; 27 patients with last visit before day 31 excluded. 298 of 1073 had a 4-month recurrence (Table 1, Recurrence at 4 months row)."
  )

  ini({
    # Fixed effects printed by fixef() of the lme4::glmer fit
    # outcome_primary ~ pqmgkgtot + tqmgkgtot + logpara0 + (1 | studysite),
    # binomial, n = 1073 (TQ_efficacy.md, 'compare logistic and EMAX'). These
    # reproduce the paper's odds ratios: exp(-0.3510) = 0.70 per mg/kg
    # tafenoquine and exp(0.7 x -0.4665) = 0.72 per 0.7 mg/kg primaquine
    # (Results; paper reports 0.70 and 0.72 from the Bayesian refit of the
    # same formula).
    logit_ref <- -1.3718004; label("Logit of 4-month recurrence at zero 8-aminoquinoline dose and log10 parasitaemia 0 (unitless)") # TQ_efficacy.md fixef '(Intercept)' = -1.3718004
    cov_dose_tafenoquine_logit <- -0.3510041; label("Change in logit of 4-month recurrence per mg/kg tafenoquine (kg/mg)") # TQ_efficacy.md fixef 'tqmgkgtot' = -0.3510041; Results OR 0.70 (0.65-0.76)
    cov_dose_primaquine_logit <- -0.4664881; label("Change in logit of 4-month recurrence per mg/kg total primaquine (kg/mg)") # TQ_efficacy.md fixef 'pqmgkgtot' = -0.4664881; Results OR 0.72 (0.66-0.78) per 0.7 mg/kg
    cov_para_logit <- 0.3632042; label("Change in logit of 4-month recurrence per log10 parasites/uL at baseline (unitless)") # TQ_efficacy.md fixef 'logpara0' = 0.3632042

    # The source likelihood is Bernoulli and the study-site random-intercept
    # variance is not printed. This tiny additive residual exists only so
    # rxode2 has an error model to attach to the typical-value probability.
    addSd_prob_recurrence <- fixed(0.001); label("Placeholder additive residual SD on the typical-value recurrence probability; not a source quantity (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_recurrence <- logit_ref +
      cov_dose_tafenoquine_logit * DOSE_TAFENOQUINE_MGKG +
      cov_dose_primaquine_logit * DOSE_PRIMAQUINE_CUM_MGKG +
      cov_para_logit * log10(PARA)

    prob_recurrence <- expit(logit_recurrence)

    prob_recurrence ~ add(addSd_prob_recurrence)
  })
}
