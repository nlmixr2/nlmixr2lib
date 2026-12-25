Xin_2021_teprotumumab_proptosis <- function() {
  description <- paste(
    "Exposure-efficacy logistic regression for week-24 proptosis response",
    "(reduction of at least 2 mm in the study eye) to teprotumumab in adults",
    "with active thyroid eye disease (Xin 2021, Figure 2): the probability of",
    "response is expit(intercept + slope * log(CTROUGH)), with CTROUGH the",
    "individual steady-state teprotumumab trough concentration (Cmin,ss)",
    "supplied as data. The coefficients are digitised from the plotted curve",
    "because the paper prints none. No PK layer, no ODE and no observation",
    "endpoint; prob_proptosis is an algebraic output."
  )
  reference <- paste(
    "Xin Y, Xu F, Gao Y, Bhatt N, Chamberlain J, Sile S, Hammel S, Holt RJ,",
    "Ramanathan S. Pharmacokinetics and Exposure-Response Relationship of",
    "Teprotumumab, an Insulin-Like Growth Factor-1 Receptor-Blocking",
    "Antibody, in Thyroid Eye Disease. Clin Pharmacokinet.",
    "2021;60(8):1029-1040. doi:10.1007/s40262-021-01003-3",
    sep = " "
  )
  vignette <- "Xin_2021_teprotumumab"
  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH covariate column)",
    concentration = "prob_proptosis (probability of a week-24 proptosis response, 0-1)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Individual steady-state teprotumumab trough serum concentration (Cmin,ss), supplied as data (this model has no PK layer).",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "TOTAL serum teprotumumab, STEADY STATE under 10 mg/kg then 20 mg/kg every 3 weeks, computed in the source from the Bayesian post-hoc parameters of the final population PK model (modellib('Xin_2021_teprotumumab')). For this IV infusion the steady-state minimum is the end-of-interval pre-dose value, so Cmin,ss and the trough coincide. Enters the logit on the natural-log scale, uncentred: values must be > 0. Figure 2 places the first quartile, median and third quartile of the approved-regimen Cmin,ss at about 121, 152 and 194 ug/mL; the Results give a mean of 157 (SD 50.6) ug/mL.",
      source_name = "Cmin,ss"
    )
  )

  paper_specific_parameters <- c("logit_ref_proptosis")

  population <- list(
    species = "human",
    n_subjects = 83L,
    n_studies = 2L,
    n_responders = 65L,
    disease_state = "Active moderate-to-severe thyroid eye disease (phase II NCT01868997 and phase III NCT03461211, teprotumumab arms)",
    dose_range = "Teprotumumab 10 mg/kg IV then 20 mg/kg IV every 3 weeks for 7 further infusions (8 infusions in total)",
    regions = "Not reported",
    notes = "Table 3 of Xin 2021, Cmin,ss quartiles: 14/21, 16/20, 17/21 and 18/21 proptosis responders (66.7%, 80%, 81.0%, 85.7%); placebo response 14.9%. The slope was statistically significant (p = 0.037). The AUCss and Cmax,ss regressions for proptosis, and every regression for clinical activity score response, diplopia response, hyperglycemia, muscle spasms and hearing impairment, were not significant and their coefficients are not reported ('data not shown'), so they are not packaged."
  )

  ini({
    logit_ref_proptosis <- -8.015
    label("Logit of the week-24 proptosis-response probability at Cmin,ss = 1 ug/mL, logit scale (unitless)") # Digitised by the maintainers from the Figure 2 curve (logistic in log Cmin,ss; RMS about 0.002 on the probability scale)
    e_logctrough_proptosis <- 1.880
    label("Change in the proptosis-response logit per unit natural log of Cmin,ss in ug/mL, logit scale (unitless)") # Digitised by the maintainers from the Figure 2 curve; slope p = 0.037 (Results)
  })

  model({
    prob_proptosis <- expit(logit_ref_proptosis + e_logctrough_proptosis * log(CTROUGH))
  })
}
