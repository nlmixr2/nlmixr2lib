Lon_2025_elranatamab_orr <- function() {
  description <- paste0(
    "Binomial logistic-regression exposure-efficacy model for objective ",
    "response (stringent complete, complete, very good partial or partial ",
    "response by investigator per IMWG criteria) to the BCMA x CD3 ",
    "bispecific antibody elranatamab in adults with relapsed or refractory ",
    "multiple myeloma, pooled from MagnetisMM-1, -2, -3 and -9 (Lon 2025, ",
    "Table 1, N = 299 response-evaluable patients, 158 responders). The ",
    "probability of objective response is expit(-17.5 + 5.28 * ",
    "log10(CAV) - 1.05 * PRIOR_BCMA_DIRECTED), where CAV is the individual ",
    "average FREE elranatamab concentration from the first dose to Day 28 ",
    "(Cave,day28) in ng/mL. The log is base 10: with it the paper's printed ",
    "probabilities (85 and 45 percent for BCMA-naive patients, 65 and 22 ",
    "percent after prior BCMA-directed therapy, at the median exposures of ",
    "76 mg and 44 mg) and the Figure 2 median-exposure lines at about 1900 ",
    "and 4300 ng/mL agree, while a natural log would place the 50-percent ",
    "response exposure near 38 ng/mL, below almost every patient. There is ",
    "no PK layer and no ODE: CAV is a data column derived from the ",
    "population PK model of the same drug (see Hibma_2026_elranatamab). ",
    "Companion models: Lon_2025_elranatamab_crr, ",
    "Lon_2025_elranatamab_orr_event, Lon_2025_elranatamab_crr_event, ",
    "Lon_2025_elranatamab_pfs and Lon_2025_elranatamab_dor."
  )
  reference <- paste(
    "Lon H-K, Hibma J, Jiang S, Sullivan S, Vandendries E, Skoura A,",
    "Wang D, Elmeliegy M. Population Exposure-Response Efficacy Analysis",
    "of Elranatamab (PF-06863135) in Patients with Multiple Myeloma.",
    "Target Oncol. 2025;20(5):803-819. doi:10.1007/s11523-025-01168-y.",
    "Exposures derive from the population PK model of elranatamab (Hibma",
    "et al.); see modellib('Hibma_2026_elranatamab').",
    sep = " "
  )
  vignette <- "Lon_2025_elranatamab"
  units <- list(
    time = "n/a (static landmark exposure-efficacy regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_orr_investigator (probability of objective response, 0-1; also logit_orr)"
  )

  covariateData <- list(
    CAV = list(
      description = "Individual average FREE (unbound) elranatamab serum concentration from the first dose to Day 28 (Cave,day28 = AUC(0-28 days) / 28 days).",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Landmark exposure: average over the first 28 days of treatment,",
        "whatever the regimen (step-up priming doses included), derived",
        "from individual post-hoc parameters of the population PK model",
        "(Lon 2025 reference 26, the PAGE 2023 abstract of Hibma et al.;",
        "the full publication is packaged as Hibma_2026_elranatamab, whose",
        "free elranatamab output Cc is in ng/mL). Enters as log10(CAV)",
        "with CAV in ng/mL, so the unit is load-bearing: supplying ug/mL",
        "would shift the logit by 5.28 * 3 = 15.8. Geometric mean 2730",
        "ng/mL (geometric CV 154 percent), median 2576 (range 0-20924)",
        "ng/mL in the analysis population. CAV = 0 gives log10(0) = -Inf",
        "and a probability of exactly 0, which is the fitted model's limit."
      ),
      source_name = "Cave,day28 ('Log free (Cave,day28) (ng/mL)', Table 1)"
    ),
    PRIOR_BCMA_DIRECTED = list(
      description = "Prior BCMA-directed therapy indicator: 1 = received a BCMA-directed antibody-drug conjugate or BCMA-directed CAR T-cell therapy (approved or investigational) before elranatamab, 0 = BCMA-therapy-naive.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "31 percent of the analysis population (96 of 312; Supplementary Table 2). MagnetisMM-3 cohort B by design; allowed in MagnetisMM-1, -2 and -9. Definition from Supplementary Table 1 footnote.",
      source_name = "PBCMAF ('With prior BCMA therapy', Table 1)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 299L,
    n_studies = 4L,
    n_observations = "One best-overall-response outcome per patient (158 responders, 52.8 percent)",
    age_range = "36-89 years (median 66; Supplementary Table 2, all 312 patients)",
    weight_range = "36.5-159.6 kg (median 71.4)",
    sex_female_pct = 48.7,
    race_ethnicity = c(White = 60, Black = 9, Asian = 15, `Missing or unknown` = 16),
    disease_state = paste(
      "Relapsed or refractory multiple myeloma; MagnetisMM-3 patients were",
      "triple-class refractory. Extramedullary disease at baseline 35",
      "percent, high-risk cytogenetics 26 percent, five or more prior lines",
      "51 percent, prior BCMA-directed therapy 31 percent; median baseline",
      "free sBCMA 44.4 ng/mL (range 0.08-606)."
    ),
    dose_range = paste(
      "MagnetisMM-1: IV 0.1-50 ug/kg QW; SC 80-1000 ug/kg QW; SC 600 ug/kg",
      "priming then 1000 ug/kg QW or Q2W; SC 44 mg priming then 76 mg QW.",
      "MagnetisMM-2: SC 600 ug/kg priming then 1000 ug/kg QW.",
      "MagnetisMM-3: SC step-up 12 mg (Day 1) and 32 mg (Day 4), then 76 mg",
      "QW, switching responders to Q2W from Cycle 7 and to Q4W after at",
      "least 24 weeks of Q2W. MagnetisMM-9: SC step-up 4 mg and 20 mg, then",
      "76 mg QW."
    ),
    regions = "Multinational (MagnetisMM-1, -3, -9); Japan (MagnetisMM-2).",
    notes = paste(
      "312 response-evaluable patients (MagnetisMM-1 n = 88, -2 n = 4,",
      "-3 n = 187, -9 n = 33; Supplementary Table 2), of whom 299 were",
      "assessment-evaluable for ORR and CRR. Demographics are for all 312."
    )
  )

  ini({
    # Lon 2025 Table 1 ('Model for ORR versus elranatamab exposure metric
    # Cave,day28'), N = 299, fitted with R glm(family = binomial).
    # Covariates are neither centred nor scaled, so the intercept is the
    # logit at Cave,day28 = 1 ng/mL in a BCMA-therapy-naive patient. Each
    # printed odds ratio is exp() of its estimate: exp(5.28) = 196.4
    # (printed 195.9, i.e. an unrounded slope of 5.2776); exp(-1.05) = 0.350
    # (printed 0.351).
    logit_ref <- -17.5; label("Logit of objective response at Cave,day28 = 1 ng/mL in a BCMA-therapy-naive patient (unitless)") # Table 1 Intercept -17.5 (95% CI -22 to -13.6), p < 0.001
    e_cav_logit <- 5.28; label("Log-odds of objective response per unit of log10(Cave,day28 in ng/mL) (unitless)") # Table 1 'Log free (Cave,day28) (ng/mL)' 5.28 (4.14-6.59), OR 195.9 (62.7-728.3)
    e_prior_bcma_directed_logit <- -1.05; label("Log-odds of objective response after prior BCMA-directed therapy versus none (unitless)") # Table 1 'With prior BCMA therapy' -1.05 (-1.79 to -0.333), OR 0.351, p = 0.0047

    # No between-subject variability and no residual error: Bernoulli
    # likelihood. The tiny fixed additive residual exists only so rxode2 has
    # an error model to attach to the probability; it is not a published
    # quantity (see vignette Assumptions and deviations).
    addSd_prob_orr_investigator <- fixed(0.001); label("Placeholder additive residual SD on the response probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Linear predictor (Table 1). The log is base 10; see the description
    # and the vignette's log-base check.
    logit_orr <- logit_ref +
      e_cav_logit * log10(CAV) +
      e_prior_bcma_directed_logit * PRIOR_BCMA_DIRECTED

    prob_orr_investigator <- expit(logit_orr)

    prob_orr_investigator ~ add(addSd_prob_orr_investigator)
  })
}
