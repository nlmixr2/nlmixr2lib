FDA_2024_trastuzumabDeruxtecan_ild <- function() {
  description <- paste(
    "Logistic exposure-safety model for interstitial lung disease (ILD,",
    "including pneumonitis) of any grade in adults with HER2-positive (IHC",
    "3+) advanced or metastatic solid tumours given trastuzumab deruxtecan",
    "(T-DXd) 5.4 or 6.4 mg/kg IV every 3 weeks in DESTINY-PanTumor02,",
    "DESTINY-CRC02 and DESTINY-Lung01 (N = 236, 35 ILD events), fitted by",
    "the sponsor and reviewed in the FDA multi-disciplinary review of BLA",
    "761139 SUPPL-28. logit(P) = -1.3 - 1.7 * AGE / 62 - 0.2 * Europe + 0.2",
    "* Japan + 0.1 * USA - 1.5 * other region + 1.3 * AUCss / 16798965 ng*h/mL,",
    "with Asia outside Japan as the reference region and AUCss the",
    "steady-state AUC of intact T-DXd (here supplied in ug*day/mL and",
    "divided by the equivalent 699.957). This is the sponsor's stated final",
    "equation; the FDA reviewer noted that it differs from the best model of",
    "the selection table in the transformation of AUCss and age, that its",
    "coefficients could not be fully verified, and treated it as a",
    "sensitivity analysis. There is no PK layer: AUCss is a data column."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. NDA/BLA Multi-disciplinary Review and Evaluation, BLA 761139",
    "SUPPL-28, Enhertu (fam-trastuzumab deruxtecan-nxki), HER2-positive",
    "(IHC 3+) unresectable or metastatic solid tumours; approved April 5, 2024",
    "(Reference ID 5360015; Section 19.4.2.4 ER (safety) Assessment Summary",
    "'Model Structure' row and Applicant Table 41, review pp. 216-224).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/nda/2025/761139Orig1s028.pdf"
  )
  vignette <- "FDA_2024_trastuzumabDeruxtecan"
  paper_specific_parameters <- c("logit_intercept_ild")
  units <- list(
    time = "n/a (static landmark model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_TRASTUZUMAB_DERUXTECAN_SS covariate column)",
    concentration = "prob_ild (probability of any-grade ILD during treatment, 0-1)"
  )

  covariateData <- list(
    AUC_TRASTUZUMAB_DERUXTECAN_SS = list(
      description = "Individual steady-state AUC of intact T-DXd over the 21-day dosing interval",
      units = "ug*day/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Model-predicted from the sponsor's population PK model ('AUCSS_TOTAL'). The source divides it by 16798965 with the unit printed as '(ng/mL)'; as an AUC that is 16798965 ng*h/mL = 699.957 ug*day/mL, the size of the median exposure at 5.4 mg/kg Q3W (the label reports a geometric-mean AUC of 772 ug*day/mL at that dose). The model therefore divides this column by 699.957.",
      source_name = "AUCSS_TOTAL"
    ),
    AGE = list(
      description = "Baseline age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as -1.7 * AGE / 62; 62 years is the exposure-response population median (Applicant Table 38).",
      source_name = "AGE"
    ),
    REGION_EUROPE = list(
      description = "Region of enrolment: Europe",
      units = "(binary)",
      type = "binary",
      reference_category = "0; all region indicators 0 = Asia outside Japan, the source's reference region",
      notes = "Logit shift -0.2 ('+- 0.2 REGIONEUROPE' as printed, read as + (-0.2)). Mutually exclusive with REGION_JAPAN, REGION_USA and REGION_ROW.",
      source_name = "REGIONEUROPE"
    ),
    REGION_JAPAN = list(
      description = "Region of enrolment: Japan",
      units = "(binary)",
      type = "binary",
      reference_category = "0; all region indicators 0 = Asia outside Japan",
      notes = "Logit shift +0.2.",
      source_name = "REGIONJAPAN"
    ),
    REGION_USA = list(
      description = "Region of enrolment: United States",
      units = "(binary)",
      type = "binary",
      reference_category = "0; all region indicators 0 = Asia outside Japan",
      notes = "Logit shift +0.1.",
      source_name = "REGIONUSA"
    ),
    REGION_ROW = list(
      description = "Region of enrolment: any region other than Asia, Japan, Europe and the United States",
      units = "(binary)",
      type = "binary",
      reference_category = "0; all region indicators 0 = Asia outside Japan",
      notes = "The source's 'Other' region level; logit shift -1.5. Here rest of world excludes Asia as well as the United States, Japan and Europe.",
      source_name = "REGIONOTHER"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 236L,
    n_studies = 3L,
    age_range = "23-85 years (median 62.0)",
    weight_range = "37.0-124 kg (median 68.0)",
    sex_female_pct = 52.1,
    disease_state = "HER2-positive (IHC 3+) advanced or metastatic solid tumours (colorectal 41.5%, lung 11.4%, bladder 11.4%, biliary tract 9.3%, other 26.3%; Applicant Table 39).",
    dose_range = "T-DXd 5.4 or 6.4 mg/kg IV every 3 weeks",
    regions = "Asia, Japan, Europe, USA and other regions (proportions not printed).",
    notes = "Any-grade ILD in 35 of 236 patients (14.8%); only 5 grade >= 3 events, so no grade >= 3 model was fitted (review Section 6.3.1 and 19.4.2.4)."
  )

  ini({
    logit_intercept_ild <- -1.3; label("Logit of any-grade ILD at zero age and exposure, Asia outside Japan (unitless)") # review p. 217 'logit(Prob any Grade ILD) = -1.3 ...'
    cov_age_logit <- -1.7; label("Change in the ILD logit per unit of age / 62 years (unitless)") # review p. 217 '-1.7*AGE/62'
    cov_europe_logit <- -0.2; label("Shift in the ILD logit for Europe vs Asia outside Japan (unitless)") # review p. 217 '+- 0.2 REGIONEUROPE'
    cov_japan_logit <- 0.2; label("Shift in the ILD logit for Japan vs Asia outside Japan (unitless)") # review p. 217 '+ 0.2 REGIONJAPAN'
    cov_usa_logit <- 0.1; label("Shift in the ILD logit for USA vs Asia outside Japan (unitless)") # review p. 217 '+0.1 REGIONUSA'
    cov_row_logit <- -1.5; label("Shift in the ILD logit for other regions vs Asia outside Japan (unitless)") # review p. 217 '- 1.5 REGIONOTHER'
    cov_auc_logit <- 1.3; label("Change in the ILD logit per unit of AUCss / median AUCss (unitless)") # review p. 217 '+ 1.3 x AUCSS_TOTAL /16798965 (ng/mL)'

    # Bernoulli likelihood in the source; placeholder residual only so the
    # nlmixr2 observation machinery accepts the model.
    addSd_prob_ild <- fixed(0.001); label("Placeholder additive residual SD on the ILD probability (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # 16798965 ng*h/mL / 1000 / 24 = 699.957 ug*day/mL
    logit_ild <- logit_intercept_ild +
      cov_age_logit * AGE / 62 +
      cov_europe_logit * REGION_EUROPE +
      cov_japan_logit * REGION_JAPAN +
      cov_usa_logit * REGION_USA +
      cov_row_logit * REGION_ROW +
      cov_auc_logit * AUC_TRASTUZUMAB_DERUXTECAN_SS / 699.957
    prob_ild <- expit(logit_ild)
    prob_ild ~ add(addSd_prob_ild)
  })
}
