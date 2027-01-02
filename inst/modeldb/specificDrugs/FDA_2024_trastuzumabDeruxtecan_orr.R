FDA_2024_trastuzumabDeruxtecan_orr <- function() {
  description <- paste(
    "Logistic-regression model for confirmed objective response rate (ORR,",
    "RECIST v1.1) in adults with HER2-positive (IHC 3+) advanced or",
    "metastatic solid tumours given trastuzumab deruxtecan (T-DXd) 5.4 or",
    "6.4 mg/kg IV every 3 weeks in DESTINY-PanTumor02, DESTINY-CRC02 and",
    "DESTINY-Lung01 (N = 236), fitted by the sponsor and reviewed in the FDA",
    "multi-disciplinary review of BLA 761139 SUPPL-28. logit(P) = -2.221 +",
    "0.06879 * baseline albumin (g/L). This is the final exposure-efficacy",
    "model (Applicant Table 40, model 5): once baseline covariates entered,",
    "no T-DXd or DXd exposure metric remained significant, so the final",
    "model carries no exposure term and no PK layer."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. NDA/BLA Multi-disciplinary Review and Evaluation, BLA 761139",
    "SUPPL-28, Enhertu (fam-trastuzumab deruxtecan-nxki), HER2-positive",
    "(IHC 3+) unresectable or metastatic solid tumours; approved April 5, 2024",
    "(Reference ID 5360015; Section 19.4.2.2 ER (efficacy) Assessment Summary",
    "and Applicant Table 40, review pp. 209-214).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/nda/2025/761139Orig1s028.pdf"
  )
  vignette <- "FDA_2024_trastuzumabDeruxtecan"
  paper_specific_parameters <- c("logit_intercept_orr")
  units <- list(
    time = "n/a (static landmark model; no time dimension)",
    dosing = "n/a (no dose events)",
    concentration = "prob_orr (probability of confirmed objective response, 0-1)"
  )

  covariateData <- list(
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the logit linearly and uncentred (Table 40 model 5 'BALB' 0.06879, p = 0.02326). Exposure-response population: median 39.0 g/L, range 26.7-49.0 (Applicant Table 38).",
      source_name = "BALB"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 236L,
    n_studies = 3L,
    age_range = "23-85 years (median 62.0)",
    weight_range = "37.0-124 kg (median 68.0)",
    sex_female_pct = 52.1,
    disease_state = "HER2-positive (IHC 3+) advanced or metastatic solid tumours: colorectal 41.5%, lung 11.4%, bladder 11.4%, biliary tract 9.3%, endometrial 6.8%, rare tumours 6.8%, ovarian 6.4%, cervical 4.2%, pancreatic 2.1% (Applicant Table 39).",
    dose_range = "T-DXd 5.4 or 6.4 mg/kg IV every 3 weeks",
    regions = "Global",
    notes = "Studies DP-02 (n = 111), U204 / DESTINY-Lung01 (n = 27) and U207 / DESTINY-CRC02 (n = 98). ECOG 0 in 49.6%."
  )

  ini({
    logit_intercept_orr <- -2.221; label("Logit of objective response at zero baseline albumin (unitless)") # Table 40 model 5 '(Intercept)' -2.221
    cov_alb_logit <- 0.06879; label("Change in the response logit per g/L of baseline albumin (unitless)") # Table 40 model 5 'BALB' 0.06879; review 'logit(Prob ORR) = -2.221 + (0.06879 * BALB)'

    # Bernoulli likelihood in the source; placeholder residual only so the
    # nlmixr2 observation machinery accepts the model.
    addSd_prob_orr <- fixed(0.001); label("Placeholder additive residual SD on the response probability (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_orr <- logit_intercept_orr + cov_alb_logit * ALB
    prob_orr <- expit(logit_orr)
    prob_orr ~ add(addSd_prob_orr)
  })
}
