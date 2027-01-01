Huang_2018_vrc01_pe_nhp <- function() {
  description <- paste(
    "Preclinical (nonhuman primate). Logistic per-exposure prevention-efficacy",
    "model for the anti-HIV-1 broadly neutralizing antibody VRC01 (the 'NHP",
    "model'): the probability that a single high-dose intrarectal SHIV challenge",
    "is prevented, as a function of the VRC01 concentration at challenge and the",
    "VRC01 IC80 of the challenge virus, fitted to 40 VRC01-infused macaques with",
    "control-animal infection probability 1. Huang 2018 applies it unchanged to",
    "humans and integrates it over the distributions of VRC01 concentration at",
    "exposure and exposing-virus IC80 to predict overall prevention efficacy in",
    "the AMP trials (VRC01 10 or 30 mg/kg IV every 8 weeks). Static model with",
    "no ODE: both drivers are supplied as data columns. The slopes are printed;",
    "the intercept is not printed and was digitised by the maintainers from the",
    "fitted curves of Supplementary Figures S3 and S4 (Huang 2018)."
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
    species = "nonhuman primate (macaque); applied to humans for the AMP-trial prediction",
    n_subjects = 40L,
    n_studies = 2L,
    sex_female_pct = NA_real_,
    disease_state = "Healthy macaques challenged intrarectally with a single 100% infectious SHIV inoculation two days after an IV VRC01 infusion at various dose levels",
    dose_range = "VRC01 IV at various dose levels (not tabulated in Huang 2018); challenge two days post-infusion",
    challenge_viruses = "SHIV-SF162P3 (8 animals, VRC01 IC80 4.37 ug/mL) and SHIV BaLP4 (32 animals, VRC01 IC80 0.07 ug/mL)",
    notes = paste(
      "Huang 2018 Methods, 'Specifying the input PEpe(s,v)': 40 healthy male and female",
      "animals from the NHP challenge studies of references 11 and 30. Control animals are",
      "assumed infected with probability 1 once exposed. The model is applied to the AMP",
      "trials (HVTN 704/HPTN 085 and HVTN 703/HPTN 081; adults at risk of HIV-1, VRC01",
      "10 or 30 mg/kg IV every 8 weeks for ten infusions, 80-week follow-up)."
    )
  )

  ini({
    # Methods eq. for PE_NHP^pe(s,v) = 1 / (1 + exp(beta0 + beta1*log(s) + beta2*log(v))).
    # beta0 is not printed. Digitised by the maintainers from the fitted curves of
    # Supplementary Figure S3 (NHP model, five IC80 values) with beta1 and beta2
    # held at their printed values: per-curve estimates 4.09-4.15, pooled median 4.116;
    # Supplementary Figure S4 (5-fold model, same intercept) gives 4.115. A free fit to
    # the S3 pixels returns beta1 = -1.95 and beta2 = 1.21 (printed -1.98 and 1.23).
    logit_ref <- 4.115; label("Log odds of per-challenge infection at VRC01 1 ug/mL and challenge-virus IC80 1 ug/mL (unitless)") # Supplementary Figures S3 and S4 fitted curves, digitised; beta0 not printed
    cov_conc_logit <- -1.98; label("Change in log odds of per-challenge infection per unit log(VRC01 concentration in ug/mL) (unitless)") # Methods 'beta1-hat = -1.98'; odds ratio 0.14 (95% CI 0.02, 0.81) per log-e increase of s (Results)
    cov_ic80_logit <- 1.23; label("Change in log odds of per-challenge infection per unit log(challenge-virus IC80 in ug/mL) (unitless)") # Methods 'beta2-hat = 1.23'; odds ratio 3.42 (95% CI 0.92, 12.73) per log-e increase of v (Results)

    # Binary infection outcome in the source; the fixed additive residual is a
    # placeholder so rxode2 has an error model, not a published quantity.
    addSd_prob_protection <- fixed(0.001); label("Placeholder additive residual SD on the per-exposure prevention efficacy; the source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Logit of the probability of infection given one challenge under VRC01
    logit_infection <- logit_ref + cov_conc_logit * log(CONC_VRC01_UGML) + cov_ic80_logit * log(IC80_HIV_ENVELOPE)
    # Per-exposure prevention efficacy: 1 - P(infection | VRC01) / P(infection | control),
    # with P(infection | control) = 1 in the NHP model
    prob_protection <- expit(-logit_infection)

    prob_protection ~ add(addSd_prob_protection)
  })
}
