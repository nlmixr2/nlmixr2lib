Lon_2025_elranatamab_crr_event <- function() {
  description <- paste0(
    "Binomial logistic-regression exposure-efficacy model for complete ",
    "response or better (investigator, IMWG) to elranatamab in relapsed or ",
    "refractory multiple myeloma using the event-driven exposure metric ",
    "Cave,event, the average FREE elranatamab concentration from the first ",
    "dose to the first response, or to progression or end of treatment in ",
    "non-responders (Lon 2025, Supplementary Table 4, N = 299). The ",
    "probability of complete response is expit(-11 + 2.86 * log10(CAV) - ",
    "1.61 * DIS_EMD + 1.2 * MM_LIGHT_CHAIN_ONLY), CAV in ng/mL. ",
    "Sensitivity analysis to the Day 28 landmark model ",
    "Lon_2025_elranatamab_crr: with the event-driven exposure, light-chain-",
    "only myeloma (more likely to reach complete response) is retained as ",
    "well. The exposure window ends at the outcome, so this model describes ",
    "association rather than a prospective dose-response. No PK layer and ",
    "no ODE."
  )
  reference <- paste(
    "Lon H-K, Hibma J, Jiang S, Sullivan S, Vandendries E, Skoura A,",
    "Wang D, Elmeliegy M. Population Exposure-Response Efficacy Analysis",
    "of Elranatamab (PF-06863135) in Patients with Multiple Myeloma.",
    "Target Oncol. 2025;20(5):803-819. doi:10.1007/s11523-025-01168-y.",
    "Supplementary Table 4.",
    sep = " "
  )
  vignette <- "Lon_2025_elranatamab"
  units <- list(
    time = "n/a (static exposure-efficacy regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_cr_investigator (probability of complete response or better, 0-1; also logit_crr)"
  )

  covariateData <- list(
    CAV = list(
      description = "Individual average FREE (unbound) elranatamab serum concentration from the first dose to the first documented response, or to progression or end of treatment in non-responders (Cave,event).",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Event-driven exposure window; derived from individual post-hoc",
        "parameters of the population PK model and the actual dosing",
        "history. Enters as log10(CAV) with CAV in ng/mL (base 10 as in the",
        "Day 28 models; a natural log would put the 50-percent",
        "complete-response exposure at exp(11 / 2.86) = 47 ng/mL)."
      ),
      source_name = "Cave,event ('Log free (Cave, Event) (ng/mL)', Supplementary Table 4)"
    ),
    DIS_EMD = list(
      description = "Extramedullary disease at baseline: 1 = present, 0 = absent.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Investigator-assessed; 35 percent of the analysis population.",
      source_name = "EMD ('With EMD at Baseline', Supplementary Table 4)"
    ),
    MM_LIGHT_CHAIN_ONLY = list(
      description = "Light-chain-only multiple myeloma: 1 = light-chain-only (Bence Jones) myeloma, 0 = myeloma secreting an intact immunoglobulin (IgG or non-IgG heavy-chain types).",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Supplementary Table 1 lists the screened covariate as 'Type of",
        "myeloma (IgG, or non-IgG/Light chain only)' and Supplementary",
        "Table 4 prints a single coefficient, for '\"Light chain only\" as",
        "Type of Myeloma'. A single row is what a two-level factor gives,",
        "so the reference level is taken as every intact-immunoglobulin",
        "type; the paper does not print the reference level or the",
        "prevalence."
      ),
      source_name = "Type of myeloma ('\"Light chain only\" as Type of Myeloma', Supplementary Table 4)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 299L,
    n_studies = 4L,
    n_observations = "One best-overall-response outcome per patient (96 complete responders, 32.1 percent)",
    age_range = "36-89 years (median 66; Supplementary Table 2, all 312 patients)",
    weight_range = "36.5-159.6 kg (median 71.4)",
    sex_female_pct = 48.7,
    race_ethnicity = c(White = 60, Black = 9, Asian = 15, `Missing or unknown` = 16),
    disease_state = "Relapsed or refractory multiple myeloma; see Lon_2025_elranatamab_orr for the full baseline description.",
    dose_range = "IV 0.1-50 ug/kg QW and SC 80-1000 ug/kg QW (MagnetisMM-1 escalation); SC fixed 76 mg QW after 44 mg or 12/32 mg or 4/20 mg priming (MagnetisMM-1, -3, -9), with Q2W and Q4W switches in MagnetisMM-3 responders.",
    regions = "Multinational (MagnetisMM-1, -3, -9); Japan (MagnetisMM-2).",
    notes = "Same 299 assessment-evaluable patients as the Day 28 CRR model."
  )

  ini({
    # Lon 2025 Supplementary Table 4 ('Model for CRR vs Elranatamab Exposure
    # Metric Cave, Event'), N = 299; uncentred. exp(2.86) = 17.5 (printed
    # 17.5); exp(-1.61) = 0.200 (printed 0.1994); exp(1.2) = 3.32 (printed
    # 3.329).
    logit_ref <- -11; label("Logit of complete response at Cave,event = 1 ng/mL without extramedullary disease in intact-immunoglobulin myeloma (unitless)") # Supplementary Table 4 Intercept -11 (95% CI -14.7 to -7.73), p < 0.001
    e_cav_logit <- 2.86; label("Log-odds of complete response per unit of log10(Cave,event in ng/mL) (unitless)") # Supplementary Table 4 'Log free (Cave, Event) (ng/mL)' 2.86 (2.01-3.85), OR 17.5
    e_dis_emd_logit <- -1.61; label("Log-odds of complete response with versus without extramedullary disease at baseline (unitless)") # Supplementary Table 4 'With EMD at Baseline' -1.61 (-2.38 to -0.902), OR 0.1994, p < 0.001
    e_mm_light_chain_only_logit <- 1.2; label("Log-odds of complete response in light-chain-only versus intact-immunoglobulin myeloma (unitless)") # Supplementary Table 4 'Light chain only as Type of Myeloma' 1.2 (0.445-2), OR 3.329, p = 0.0023

    addSd_prob_cr_investigator <- fixed(0.001); label("Placeholder additive residual SD on the response probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_crr <- logit_ref +
      e_cav_logit * log10(CAV) +
      e_dis_emd_logit * DIS_EMD +
      e_mm_light_chain_only_logit * MM_LIGHT_CHAIN_ONLY

    prob_cr_investigator <- expit(logit_crr)

    prob_cr_investigator ~ add(addSd_prob_cr_investigator)
  })
}
