Lin_2026_ciprofol <- function() {
  description <- paste(
    "Probit concentration-response model for the probability that the",
    "cardiovascular response to tracheal intubation is absent, as a function",
    "of the pump-predicted ciprofol effect-site target concentration",
    "(CEFFECT, ug/mL), during fixed sufentanil 0.3 ug/kg plus esketamine",
    "0.3 mg/kg induction in adults aged 45-79 years having elective surgery",
    "(Lin 2026, Dixon up-and-down study, n = 53). Two age cohorts were fitted",
    "separately: P = pnorm(-7.3461 + 7.4108 * CEFFECT) for ages 45-64 and",
    "P = pnorm(-32.4576 + 29.1811 * CEFFECT) for ages 65-79 (Ce50 0.991 and",
    "1.112 ug/mL). The file encodes both fits as one model with the",
    "middle-aged fit as reference and AGE_GE65 shifts on the intercept and",
    "slope, which is the authors' combined cohort-by-concentration probit",
    "model. CEFFECT is the effect-site concentration displayed by the",
    "proprietary ciprofol model of the CONCERT-III TCI pump; the pump's PK",
    "and ke0 are not published, and plasma concentrations were not measured.",
    "No PK layer, no between-subject variability and no residual error",
    "(Bernoulli likelihood); the additive error on the probability is a",
    "fixed placeholder."
  )
  reference <- paste(
    "Lin X, Wan Q, Huang R, Li R, Hu M. (2026).",
    "Pump-Predicted Ciprofol Ce50 for Suppressing the Cardiovascular Response",
    "to Tracheal Intubation During Fixed Sufentanil-Esketamine Induction: An",
    "Age-Stratified Dixon Up-and-Down Study.",
    "Drug Des Devel Ther 20:945. doi:10.2147/DDDT.S658705.",
    "Coefficients from the Figure 3 legend and Supplementary Table S6A",
    "(models 1 and 7); combined model in Supplementary Table S2B."
  )
  vignette <- "Lin_2026_ciprofol"
  units <- list(
    time = "n/a (static concentration-response regression; no time dimension)",
    dosing = "n/a (no dose events; the effect-site target concentration enters as the CEFFECT covariate column)",
    concentration = "ug/mL (CEFFECT); output prob_no_cvresp_intubation is a probability (0-1)"
  )

  covariateData <- list(
    CEFFECT = list(
      description = "Ciprofol effect-site target concentration predicted and displayed by the CONCERT-III TCI pump at tracheal intubation",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "One value per subject: the effect-site target set on the pump and",
        "reached before laryngoscopy (Lin 2026 Methods). The pump's built-in",
        "ciprofol PK model and ke0 are proprietary and undisclosed, so the",
        "concentration is specific to that device; it cannot be recomputed",
        "from a registered ciprofol PK model. Enters linearly and uncentred.",
        "Studied targets were 0.85-1.15 ug/mL (ages 45-64) and 1.05-1.20",
        "ug/mL (ages 65-79), in 0.05 ug/mL steps (Supplementary Table S3)."
      ),
      source_name = "Ce (target Ce)"
    ),
    AGE_GE65 = list(
      description = "Older-cohort indicator: 1 = aged 65-79 years, 0 = aged 45-64 years",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ages 45-64, the middle-aged cohort)",
      notes = paste(
        "Derived from age as as.integer(AGE >= 65). The cohorts were",
        "prespecified age bands with independent up-and-down sequences, not",
        "randomised groups (Lin 2026 Methods). Coded 'cohort (middle-aged = 0;",
        "older = 1)' in the paper's combined probit model."
      ),
      source_name = "cohort"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 53L,
    n_studies = 1L,
    n_observations = "53 binary intubation-response records, one per participant (32 ages 45-64; 21 ages 65-79)",
    age_range = "45-79 years; 53.2 +/- 5.8 (45-64 cohort) and 69.3 +/- 3.1 (65-79 cohort) (Lin 2026 Table 1)",
    bmi_range = "18.5-30 kg/m^2 by eligibility; 23.7 +/- 2.3 and 23.4 +/- 2.2 kg/m^2 (Table 1)",
    sex_female_pct = 100 * 23 / 53,
    race_ethnicity = "Chinese (single centre in Guiyang, China); not tabulated",
    disease_state = paste(
      "ASA II-III adults (II 47/53, III 6/53) having elective surgery under",
      "general anaesthesia with single-lumen tracheal intubation (breast,",
      "laparoscopic cholecystectomy, gynaecologic and urologic, transurethral",
      "urologic). Hypertension 10/32 and 12/21; diabetes 5/32 and 6/21;",
      "baseline MAP 93.2 +/- 11.5 and 99.1 +/- 7.8 mmHg (Table 1)."
    ),
    dose_range = paste(
      "Sufentanil 0.3 ug/kg IV, esketamine 0.3 mg/kg IV, then ciprofol",
      "effect-site TCI (CONCERT-III pump) at targets of 0.85-1.20 ug/mL;",
      "rocuronium 0.6 mg/kg after loss of consciousness; video-laryngoscopic",
      "intubation once the target was reached. Norepinephrine 5 ug boluses",
      "for hypotension before laryngoscopy (30/53 participants)."
    ),
    regions = "China (Affiliated Cancer Hospital of Guizhou Medical University)",
    notes = paste(
      "Dixon up-and-down allocation starting at 1.10 ug/mL with 0.05 ug/mL",
      "steps, stopped one participant after the seventh no-response-to-",
      "response reversal in each cohort (ChiCTR2600121464). Response = MAP or",
      "HR increase >= 20 percent from baseline within 3 min of tube",
      "placement, HR > 120 beats/min at tube placement, SBP > 180 mmHg, or a",
      "protocol-defined target failure (inadequate hypnotic depth at the",
      "target). Observed no-response counts are in Supplementary Table S3;",
      "27/53 participants had no response."
    )
  )

  ini({
    # Lin 2026 Figure 3 legend: 'middle-aged cohort, Phi(-7.3461 + 7.4108 x
    # Ce); older cohort, Phi(-32.4576 + 29.1811 x Ce)', with Ce in ug/mL and
    # absence of the cardiovascular response coded 1. Supplementary Table S6A
    # prints the same fits (models 1 and 7; the middle-aged slope there is
    # 7.4107, the fourth-decimal rounding of the same estimate).
    #
    # The middle-aged fit is the reference. The older-cohort shifts are the
    # differences between the two printed fits, so the model reproduces each
    # printed curve exactly. They are the raw-Ce form of the combined probit
    # model in Supplementary Table S2B (Ce scaled as (Ce - 1.10)/0.05): at
    # Ce = 1.10 the intercept shift is -25.1115 + 21.7703 * 1.10 = -1.164
    # (S2B 'Older vs middle-aged at Ce=1.10': -1.164) and the slope shift per
    # 0.05 ug/mL is 21.7703 * 0.05 = 1.089 (S2B 'Age cohort x Ce': 1.089).
    probite0 <- -7.3461; label("Probit of the probability of no cardiovascular response to intubation at CEFFECT = 0, ages 45-64 (unitless)") # Figure 3 legend, middle-aged cohort intercept -7.3461; Table S6A model 1 alpha = -7.3461
    cov_ceffect_probit <- 7.4108; label("Probit slope per 1 ug/mL of pump-predicted ciprofol effect-site target concentration, ages 45-64 (mL/ug)") # Figure 3 legend, middle-aged cohort slope 7.4108; Table S6A model 1 beta = 7.4107
    cov_age_ge65_probite0 <- -25.1115; label("Shift in the probit intercept for ages 65-79 versus 45-64 (unitless)") # Figure 3 legend: -32.4576 - (-7.3461); Table S6A model 7 alpha = -32.4576
    cov_age_ge65_ceffect_probit <- 21.7703; label("Shift in the probit slope for ages 65-79 versus 45-64 (mL/ug)") # Figure 3 legend: 29.1811 - 7.4108; Table S6A model 7 beta = 29.1811

    # The source fitted a Bernoulli likelihood with no random effects. This
    # additive SD only gives rxode2 an error model to attach to the
    # typical-value probability; it is not a published quantity.
    addSd_prob_no_cvresp_intubation <- fixed(0.001); label("Placeholder additive residual SD on the probability of no cardiovascular response; not from source (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Probit linear predictor on the uncentred pump-predicted effect-site
    # target (ug/mL), with the older-cohort intercept and slope shifts.
    probit_no_cvresp_intubation <- probite0 + cov_age_ge65_probite0 * AGE_GE65 +
      (cov_ceffect_probit + cov_age_ge65_ceffect_probit * AGE_GE65) * CEFFECT

    # Phi(x): the standard normal cumulative distribution function.
    prob_no_cvresp_intubation <- pnorm(probit_no_cvresp_intubation)

    prob_no_cvresp_intubation ~ add(addSd_prob_no_cvresp_intubation)
  })
}
