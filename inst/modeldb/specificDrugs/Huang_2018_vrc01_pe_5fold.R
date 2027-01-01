Huang_2018_vrc01_pe_5fold <- function() {
  description <- paste(
    "Logistic per-exposure prevention-efficacy model for the anti-HIV-1 broadly",
    "neutralizing antibody VRC01 in humans (the '5-fold model'), projected from",
    "the nonhuman-primate SHIV challenge fit (modellib('Huang_2018_vrc01_pe_nhp'))",
    "by assuming that a 5-fold greater VRC01 serum concentration is needed for the",
    "same per-exposure protection: the slope on log concentration is fixed at 0.6",
    "times the NHP slope (odds ratio 0.31 instead of 0.14 per log-e increase),",
    "with the NHP intercept and IC80 effect unchanged. Huang 2018 integrates it",
    "over the distributions of VRC01 concentration at exposure and exposing-virus",
    "IC80 to predict overall prevention efficacy in the AMP trials (VRC01 10 or",
    "30 mg/kg IV every 8 weeks). Static model with no ODE: both drivers are",
    "supplied as data columns. The intercept is not printed and was digitised by",
    "the maintainers from the fitted curves of Supplementary Figures S3 and S4",
    "(Huang 2018)."
  )
  reference <- paste(
    "Huang Y, Karuna S, Carpp LN, Reeves D, Pegu A, Seaton K, Mayer K,",
    "Schiffer J, Mascola J, Gilbert PB.",
    "Modeling cumulative overall prevention efficacy for the VRC01 phase 2b",
    "efficacy trials. Hum Vaccin Immunother. 2018;14(9):2116-2127.",
    "doi:10.1080/21645515.2018.1462640."
  )
  vignette <- "Huang_2018_vrc01_pe"
  units <- list(
    time = "n/a (static per-exposure model; no time dimension)",
    dosing = "n/a (no dose events; the VRC01 concentration at exposure enters as a data column)",
    concentration = "prob_protection (per-exposure prevention efficacy, probability 0-1)"
  )

  covariateData <- list(
    CONC_VRC01_UGML = list(
      description = "VRC01 serum (plasma) concentration at the time of the HIV-1 (SHIV) exposure",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Natural-log transformed in the logit (Methods, 'Specifying the input PEpe(s,v)').",
        "In the source fit, the VRC01 plasma level measured on the day of challenge,",
        "two days after the VRC01 infusion. For the human prediction, the concentration",
        "at a uniformly distributed exposure time over 80 weeks of ten 8-weekly",
        "infusions, simulated from the Huang 2017 population PK model",
        "(modellib('Huang_2017_vrc01')). Must be > 0."
      ),
      source_name = "S (s)"
    ),
    IC80_HIV_ENVELOPE = list(
      description = "VRC01 IC80 against the challenge (exposing) virus, TZM-bl neutralization assay",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Natural-log transformed in the logit. The fit had two challenge viruses,",
        "SHIV-SF162P3 (IC80 4.37 ug/mL, 8 animals) and SHIV BaLP4 (IC80 0.07 ug/mL,",
        "32 animals) (Methods). For the human prediction the IC80 of the exposing",
        "virus is drawn from the 177 HIV-1 Env pseudoviruses of Supplementary Table S1",
        "(median 1.30 ug/mL, range 0.04-50 ug/mL; 50 ug/mL is the assay ceiling).",
        "Must be > 0."
      ),
      source_name = "V (v)"
    )
  )

  population <- list(
    species = "human (projected from a nonhuman-primate SHIV challenge fit)",
    n_subjects = 40L,
    n_studies = 2L,
    sex_female_pct = NA_real_,
    disease_state = "Projection to adults at risk of HIV-1 acquisition in the AMP trials; the underlying data are 40 healthy macaques challenged intrarectally with a single 100% infectious SHIV inoculation two days after an IV VRC01 infusion",
    dose_range = "AMP regimens VRC01 10 or 30 mg/kg IV every 8 weeks for ten infusions (prediction); the NHP fit used various VRC01 dose levels",
    regions = "AMP trials: sub-Saharan Africa (HVTN 703/HPTN 081); Americas and Switzerland (HVTN 704/HPTN 085)",
    notes = paste(
      "Huang 2018 Methods, 'Specifying the input PEpe(s,v)'. No new data were fitted: the",
      "5-fold model re-uses the NHP intercept and IC80 effect and replaces the NHP slope on",
      "log concentration by 0.6 times its value, the paper's simplification of 'a 5-fold",
      "greater VRC01 serum level would be needed to provide the same level of PE'. n_subjects",
      "and n_studies describe the NHP challenge data the inherited values come from."
    )
  )

  ini({
    # Methods eq. PE_5-fold^pe(s,v) = PE_NHP^pe(s/5, v) = 1 / (1 + exp(beta0 + beta1* log(s) + beta2 log(v)))
    # with beta1* = beta1 log(10) / log(50) = 0.6 * beta1. No parameter is
    # re-estimated, so every value is fixed.
    # beta0 is not printed. Digitised by the maintainers from the fitted curves of
    # Supplementary Figure S4 (5-fold model, five IC80 values) with beta1* and beta2
    # held at their printed values: per-curve estimates 4.09-4.12, pooled median 4.115;
    # Supplementary Figure S3 (NHP model, same intercept) gives 4.116. A free fit to the
    # S4 pixels returns beta1* = -1.18 and beta2 = 1.23 (printed 0.6 * -1.98 = -1.188 and 1.23).
    logit_ref <- fixed(4.115); label("Log odds of per-exposure infection at VRC01 1 ug/mL and exposing-virus IC80 1 ug/mL (unitless)") # Supplementary Figures S3 and S4 fitted curves, digitised; beta0 not printed; inherited from the NHP model
    cov_conc_logit <- fixed(-1.188); label("Change in log odds of per-exposure infection per unit log(VRC01 concentration in ug/mL) (unitless)") # Methods 'beta1* = beta1 log(10)/log(50) = 0.6*beta1' with beta1-hat = -1.98; odds ratio 0.31 per log-e increase of s (Results)
    cov_ic80_logit <- fixed(1.23); label("Change in log odds of per-exposure infection per unit log(exposing-virus IC80 in ug/mL) (unitless)") # Methods 'beta2-hat = 1.23'; Results 'the effect of V remains the same as the NHP model'

    # Binary infection outcome in the source; the fixed additive residual is a
    # placeholder so rxode2 has an error model, not a published quantity.
    addSd_prob_protection <- fixed(0.001); label("Placeholder additive residual SD on the per-exposure prevention efficacy; the source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Logit of the per-exposure infection probability under VRC01 relative to placebo
    logit_infection <- logit_ref + cov_conc_logit * log(CONC_VRC01_UGML) + cov_ic80_logit * log(IC80_HIV_ENVELOPE)
    # Per-exposure prevention efficacy, 1 - P(infection | VRC01) / P(infection | placebo);
    # the NHP-model form with the shallower concentration slope
    prob_protection <- expit(-logit_infection)

    prob_protection ~ add(addSd_prob_protection)
  })
}
