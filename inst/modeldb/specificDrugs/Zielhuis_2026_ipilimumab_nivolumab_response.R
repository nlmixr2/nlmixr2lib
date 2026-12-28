Zielhuis_2026_ipilimumab_nivolumab_response <- function() {
  description <- "Logistic regression of pathological response at resection (ypT0/Tis/Ta/T1N0) on pre-operative ipilimumab exposure and nivolumab baseline clearance in adults with locoregionally advanced urothelial cancer in the NABUCCO trial (Zielhuis 2026): logit = -2.84 + 1.44 * (AUC_IPILIMUMAB_PREOPERATIVE / median + median / CLI), where the total ipilimumab AUC from the first dose to surgery and the nivolumab baseline clearance are empirical-Bayes values from Zielhuis_2026_ipilimumab_nivolumab, each scaled by its NABUCCO population median. No ODE, random effect or residual error"
  reference <- paste(
    "Zielhuis SWJ, de Jong KAM, Huisman-Siebinga H, van der Heijden LT,",
    "Jacobs BAW, Beijnen JH, Rosing H, Stockem CF, van Dorp J,",
    "van der Heijden MS, Huitema ADR. The Relationship Between Pre-Operative",
    "Ipilimumab and Nivolumab Pharmacokinetics and Treatment Outcome in",
    "Locoregionally Advanced Urothelial Cancer. Clin Transl Sci.",
    "2026;19(11):e70777. doi:10.1111/cts.70777. PMCID PMC13768919.",
    "Coefficients from Table 3 and the logistic regression control stream",
    "in Supplementary File 3; the two population medians were digitised by",
    "the maintainers from Figures 2 and 3C.",
    sep = " "
  )
  vignette <- "Zielhuis_2026_ipilimumab_nivolumab"
  units <- list(
    time = "n/a (static landmark model evaluated at surgery; no time dimension)",
    dosing = "n/a (no dose events; exposures enter as the AUC_IPILIMUMAB_PREOPERATIVE and CLI columns)",
    concentration = "prob_pathologic_response (probability of pathological response at resection, 0-1)"
  )

  covariateData <- list(
    AUC_IPILIMUMAB_PREOPERATIVE = list(
      description = "Total ipilimumab serum AUC from the first pre-operative dose to surgery",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Empirical-Bayes cumulative AUC over the whole pre-operative treatment period (first administration until surgery), so it depends on the number of cycles received and on the time from the last cycle to surgery (2-4 weeks in NABUCCO). Read it as auc_central_ipilimumab at the surgery time from modellib('Zielhuis_2026_ipilimumab_nivolumab'). Divided by the NABUCCO population median, 33500 mg*h/L (digitised, see the vignette).",
      source_name = "IPI_AUC"
    ),
    CLI = list(
      description = "Individual nivolumab baseline clearance (CL0)",
      units = "L/h",
      type = "continuous",
      reference_category = NULL,
      notes = "Empirical-Bayes nivolumab clearance at the first dose, before the time-varying decrease, from modellib('Zielhuis_2026_ipilimumab_nivolumab') (cl0_nivolumab). Enters inverted, as the NABUCCO population median, 0.0140 L/h (digitised, see the vignette), divided by CLI, so a lower clearance raises the probability of response.",
      source_name = "NIVO_CL0"
    )
  )

  covariatesDataExcluded <- list(
    CLI_IPILIMUMAB = list(
      description = "Individual ipilimumab baseline clearance",
      units = "L/h",
      type = "continuous",
      notes = "Tested in the combined variable (relative inverse ipilimumab CL0) but not in the final model, which combines the relative ipilimumab AUC with the relative inverse nivolumab CL0 (Zielhuis 2026 Results). The relative nivolumab AUC was likewise tested and not retained. No estimates are reported for the alternatives."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 51L,
    n_studies = 1L,
    age_range = "median 66-70 years by cohort (Table 1)",
    weight_range = "52-118 kg (Table 1)",
    sex_female_pct = 24,
    disease_state = "Stage III locoregionally advanced resectable urothelial cancer treated with three pre-operative cycles of ipilimumab and nivolumab (NABUCCO trial, NCT03387761)",
    dose_range = "Cohort 1: ipilimumab 3 mg/kg; ipilimumab 3 mg/kg + nivolumab 1 mg/kg; nivolumab 3 mg/kg. Cohort 2A: ipilimumab 3 mg/kg + nivolumab 1 mg/kg twice; nivolumab 3 mg/kg. Cohort 2B: ipilimumab 1 mg/kg + nivolumab 3 mg/kg twice; nivolumab 3 mg/kg. Cycles 3 weeks apart, resection at weeks 9-11.",
    regions = "Netherlands",
    notes = "25 responders and 26 non-responders (Table S1); the one non-evaluable patient (no resection) was excluded. Observed response rates 58%, 57% and 29% in cohorts 1, 2A and 2B."
  )

  ini({
    logite0 <- -2.84; label("Log-odds of pathological response at a combined variable of zero (unitless)") # Table 3: intercept B0 -2.84 (RSE 37.6%)
    cov_combvar_pathologic_response <- 1.44; label("Change in log-odds of pathological response per unit of the combined variable (unitless)") # Table 3: slope B1 1.44 (RSE 37.7%)

    addSd_prob_pathologic_response <- fixed(0.001); label("Placeholder additive residual SD on the response probability; the source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })
  model({
    # Equation 1 with the scaling factor SF fixed to 1 (SF was not retained in
    # the final model; Supplementary File 3 THETA(3) 1 FIX). The two medians
    # are NABUCCO population medians of the empirical-Bayes estimates,
    # digitised from Figure 3C (ipilimumab total AUC) and Figure 2
    # (nivolumab CL0).
    combvar <- AUC_IPILIMUMAB_PREOPERATIVE / 33500 + 0.0140 / CLI
    # Equations 2 and 3.
    prob_pathologic_response <- expit(logite0 + cov_combvar_pathologic_response * combvar)
    prob_pathologic_response ~ add(addSd_prob_pathologic_response)
  })
}
