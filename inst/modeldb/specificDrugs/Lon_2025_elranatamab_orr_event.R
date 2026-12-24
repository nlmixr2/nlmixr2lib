Lon_2025_elranatamab_orr_event <- function() {
  description <- paste0(
    "Binomial logistic-regression exposure-efficacy model for objective ",
    "response (investigator, IMWG) to elranatamab in relapsed or ",
    "refractory multiple myeloma using the event-driven exposure metric ",
    "Cave,event, the average FREE elranatamab concentration from the first ",
    "dose to the first response, or to progression or end of treatment in ",
    "non-responders (Lon 2025, Supplementary Table 3, N = 299). The ",
    "probability of objective response is expit(-13.5 + 4.09 * log10(CAV) ",
    "- 1.18 * DIS_EMD - 1.01 * PRIOR_BCMA_DIRECTED), CAV in ng/mL. ",
    "Sensitivity analysis to the Day 28 landmark model ",
    "Lon_2025_elranatamab_orr: with the event-driven exposure, baseline ",
    "extramedullary disease is retained as well. The exposure window ends ",
    "at the outcome, so this model describes association rather than a ",
    "prospective dose-response. No PK layer and no ODE."
  )
  reference <- paste(
    "Lon H-K, Hibma J, Jiang S, Sullivan S, Vandendries E, Skoura A,",
    "Wang D, Elmeliegy M. Population Exposure-Response Efficacy Analysis",
    "of Elranatamab (PF-06863135) in Patients with Multiple Myeloma.",
    "Target Oncol. 2025;20(5):803-819. doi:10.1007/s11523-025-01168-y.",
    "Supplementary Table 3.",
    sep = " "
  )
  vignette <- "Lon_2025_elranatamab"
  units <- list(
    time = "n/a (static exposure-efficacy regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_orr_investigator (probability of objective response, 0-1; also logit_orr)"
  )

  covariateData <- list(
    CAV = list(
      description = "Individual average FREE (unbound) elranatamab serum concentration from the first dose to the first documented response, or to progression or end of treatment in non-responders (Cave,event).",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Event-driven exposure window, so it differs per patient in length;",
        "derived from individual post-hoc parameters of the population PK",
        "model and the actual dosing history. Enters as log10(CAV) with CAV",
        "in ng/mL (base 10 as in the Day 28 models: with a natural log the",
        "50-percent response exposure for a reference patient would be",
        "exp(13.5 / 4.09) = 27 ng/mL, against a population geometric mean",
        "of about 2730 ng/mL and 47 percent non-responders)."
      ),
      source_name = "Cave,event ('Log free (Cave, Event) (ng/mL)', Supplementary Table 3)"
    ),
    DIS_EMD = list(
      description = "Extramedullary disease at baseline: 1 = present, 0 = absent.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Investigator-assessed; 35 percent of the analysis population.",
      source_name = "EMD ('With EMD at Baseline', Supplementary Table 3)"
    ),
    PRIOR_BCMA_DIRECTED = list(
      description = "Prior BCMA-directed therapy indicator: 1 = received a BCMA-directed antibody-drug conjugate or BCMA-directed CAR T-cell therapy before elranatamab, 0 = BCMA-therapy-naive.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "31 percent of the analysis population.",
      source_name = "PBCMAF ('With Prior BCMA Therapy', Supplementary Table 3)"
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
    disease_state = "Relapsed or refractory multiple myeloma; see Lon_2025_elranatamab_orr for the full baseline description.",
    dose_range = "IV 0.1-50 ug/kg QW and SC 80-1000 ug/kg QW (MagnetisMM-1 escalation); SC fixed 76 mg QW after 44 mg or 12/32 mg or 4/20 mg priming (MagnetisMM-1, -3, -9), with Q2W and Q4W switches in MagnetisMM-3 responders.",
    regions = "Multinational (MagnetisMM-1, -3, -9); Japan (MagnetisMM-2).",
    notes = "Same 299 assessment-evaluable patients as the Day 28 ORR model."
  )

  ini({
    # Lon 2025 Supplementary Table 3 ('Model for ORR vs Elranatamab Exposure
    # Metric Cave, Event'), N = 299; uncentred. exp(4.09) = 59.7 (printed
    # 59.54); exp(-1.18) = 0.307 (printed 0.3066); exp(-1.01) = 0.364
    # (printed 0.3628).
    logit_ref <- -13.5; label("Logit of objective response at Cave,event = 1 ng/mL without extramedullary disease and without prior BCMA-directed therapy (unitless)") # Supplementary Table 3 Intercept -13.5 (95% CI -17.5 to -10.1), p < 0.001
    e_cav_logit <- 4.09; label("Log-odds of objective response per unit of log10(Cave,event in ng/mL) (unitless)") # Supplementary Table 3 'Log free (Cave, Event) (ng/mL)' 4.09 (3.12-5.21), OR 59.54
    e_dis_emd_logit <- -1.18; label("Log-odds of objective response with versus without extramedullary disease at baseline (unitless)") # Supplementary Table 3 'With EMD at Baseline' -1.18 (-1.92 to -0.471), OR 0.3066, p = 0.0013
    e_prior_bcma_directed_logit <- -1.01; label("Log-odds of objective response after prior BCMA-directed therapy versus none (unitless)") # Supplementary Table 3 'With Prior BCMA Therapy' -1.01 (-1.79 to -0.267), OR 0.3628, p = 0.0086

    addSd_prob_orr_investigator <- fixed(0.001); label("Placeholder additive residual SD on the response probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_orr <- logit_ref +
      e_cav_logit * log10(CAV) +
      e_dis_emd_logit * DIS_EMD +
      e_prior_bcma_directed_logit * PRIOR_BCMA_DIRECTED

    prob_orr_investigator <- expit(logit_orr)

    prob_orr_investigator ~ add(addSd_prob_orr_investigator)
  })
}
