Lon_2025_elranatamab_crr <- function() {
  description <- paste0(
    "Binomial logistic-regression exposure-efficacy model for complete ",
    "response or better (stringent complete or complete response by ",
    "investigator per IMWG criteria) to the BCMA x CD3 bispecific antibody ",
    "elranatamab in adults with relapsed or refractory multiple myeloma, ",
    "pooled from MagnetisMM-1, -2, -3 and -9 (Lon 2025, Table 2, N = 299, ",
    "96 complete responders). The probability of complete response is ",
    "expit(-13.2 + 3.62 * log10(CAV) - 0.882 * DIS_EMD), where CAV is the ",
    "individual average FREE elranatamab concentration from the first dose ",
    "to Day 28 (Cave,day28) in ng/mL and DIS_EMD flags extramedullary ",
    "disease at baseline. The log is base 10 (the paper's printed 49 / 20 ",
    "percent without and 29 / 10 percent with extramedullary disease at ",
    "the median 76 mg / 44 mg exposures, and the Figure 3 median-exposure ",
    "lines, agree only with base 10). No PK layer and no ODE: CAV is a ",
    "data column derived from the population PK model of the same drug ",
    "(see Hibma_2026_elranatamab). Companion of Lon_2025_elranatamab_orr."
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
    concentration = "prob_cr_investigator (probability of complete response or better, 0-1; also logit_crr)"
  )

  covariateData <- list(
    CAV = list(
      description = "Individual average FREE (unbound) elranatamab serum concentration from the first dose to Day 28 (Cave,day28 = AUC(0-28 days) / 28 days).",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Same landmark exposure as Lon_2025_elranatamab_orr: derived from",
        "individual post-hoc parameters of the population PK model. Enters",
        "as log10(CAV) with CAV in ng/mL; supplying ug/mL would shift the",
        "logit by 3.62 * 3 = 10.9. CAV = 0 gives a probability of 0."
      ),
      source_name = "Cave,day28 ('Log free (Cave,day28) (ng/mL)', Table 2)"
    ),
    DIS_EMD = list(
      description = "Extramedullary disease at baseline: 1 = present, 0 = absent.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Investigator-assessed; 35 percent of the 312-patient analysis population (12 percent missing, almost all from MagnetisMM-1; Supplementary Table 2).",
      source_name = "EMD ('With EMD at baseline', Table 2)"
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
    notes = "Same 299 assessment-evaluable patients as the ORR model."
  )

  ini({
    # Lon 2025 Table 2 ('Model for CRR versus elranatamab exposure metric
    # Cave,day28'), N = 299, R glm(family = binomial); uncentred, so the
    # intercept is the logit at Cave,day28 = 1 ng/mL without extramedullary
    # disease. exp(3.62) = 37.3 (printed 37.5); exp(-0.882) = 0.414
    # (printed 0.4138).
    logit_ref <- -13.2; label("Logit of complete response at Cave,day28 = 1 ng/mL without extramedullary disease (unitless)") # Table 2 Intercept -13.2 (95% CI -17.3 to -9.62), p < 0.001
    cov_cav_logit <- 3.62; label("Log-odds of complete response per unit of log10(Cave,day28 in ng/mL) (unitless)") # Table 2 'Log free (Cave,day28) (ng/mL)' 3.62 (2.64-4.73), OR 37.5 (13.96-113.4)
    cov_dis_emd_logit <- -0.882; label("Log-odds of complete response with versus without extramedullary disease at baseline (unitless)") # Table 2 'With EMD at baseline' -0.882 (-1.57 to -0.224), OR 0.4138, p = 0.0096

    addSd_prob_cr_investigator <- fixed(0.001); label("Placeholder additive residual SD on the response probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_crr <- logit_ref +
      cov_cav_logit * log10(CAV) +
      cov_dis_emd_logit * DIS_EMD

    prob_cr_investigator <- expit(logit_crr)

    prob_cr_investigator ~ add(addSd_prob_cr_investigator)
  })
}
