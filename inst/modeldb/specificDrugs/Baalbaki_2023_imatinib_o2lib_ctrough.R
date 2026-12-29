Baalbaki_2023_imatinib_o2lib_ctrough <- function() {
  description <- paste0(
    "Crude (unadjusted) Cox proportional-hazards exposure-response model for ",
    "liberation from oxygen supplementation (O2lib: alive and free of oxygen ",
    "supplementation and ventilation for more than 48 h, followed to day 90) ",
    "in adults hospitalised with COVID-19 and treated with oral imatinib in ",
    "CounterCOVID (Baalbaki 2023, N = 168, 142 events). The single predictor ",
    "is the individual post hoc total imatinib trough concentration on day 3 ",
    "(CTROUGH, mg/L): log relative hazard = log(0.73) * CTROUGH. Outputs lhr ",
    "and hr. NO BASELINE HAZARD IS ENCODED: the Cox fit leaves it ",
    "nonparametric and the paper does not print it. There is no PK layer; ",
    "CTROUGH derives from the companion model Baalbaki_2023_imatinib. Sister ",
    "model: Baalbaki_2023_imatinib_o2lib_auc."
  )
  reference <- paste(
    "Baalbaki N, Duijvelaar E, Said MM, Schippers J, Bet PM, Twisk J, Mathot RAA,",
    "Aman J, Bogaard HJ, Bartelink IH. Pharmacokinetics and pharmacodynamics of",
    "imatinib for optimal drug repurposing from cancer to COVID-19. Eur J Pharm Sci.",
    "2023;184:106418. doi:10.1016/j.ejps.2023.106418. Coefficient from Table 3A",
    "(O2lib, total treatment group, crude HR).",
    sep = " "
  )
  vignette <- "Baalbaki_2023_imatinib"
  units <- list(
    time = "n/a (semiparametric Cox relative hazard; the baseline hazard and therefore the time scale are unspecified by the fit)",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH covariate column)",
    concentration = "hr (relative hazard of O2lib, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Individual post hoc total (bound + unbound) imatinib trough concentration on day 3 of treatment. Supplied as data: this model has no PK layer.",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Derived from the individual post hoc parameters of the population PK model",
        "(modellib('Baalbaki_2023_imatinib')) under the CounterCOVID regimen (800 mg on day 0,",
        "400 mg once daily on days 1-9; Baalbaki 2023 Methods). Enters LINEARLY and UNCENTRED, so",
        "hr is relative to a hypothetical patient with CTROUGH = 0. Paper median 1.37 mg/L",
        "(IQR printed as 0.035-2.71; Results, PK-parameters). Called Cttrough in the paper.",
        sep = " "
      ),
      source_name = "Cttrough"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 168L,
    n_studies = 1L,
    n_observations = "168 O2lib times with 142 events over 90 days of follow-up (Baalbaki 2023 Results, O2lib)",
    age_range = "median 65 years (IQR 57-73)",
    weight_range = "median 84.0 kg (IQR 75.0-95.3)",
    sex_female_pct = 23.2,
    disease_state = "Adults hospitalised with COVID-19 and SpO2 < 94% or PaO2 < 9 kPa, imatinib arm of the CounterCOVID trial",
    dose_range = "800 mg oral imatinib on day 0, then 400 mg once daily on days 1-9",
    regions = "Netherlands",
    notes = "Baseline characteristics in Baalbaki 2023 Table 1. The adjusted model (HR 0.78, adjusted for sex, age, AAG, baseline P/F and WHO score, neutrophil-lymphocyte ratio, number of doses and dexamethasone) is not encoded because the confounder coefficients are not printed."
  )

  ini({
    cov_ctrough_haz <- log(0.73); label("Log hazard ratio for O2lib per 1 mg/L of day-3 total imatinib trough concentration (L/mg)") # Baalbaki 2023 Table 3A 'Cttrough (mg/L)' crude HR 0.73 (95% CI 0.60-0.88), p = 0.0014
  })

  model({
    # Linear predictor of the crude Cox model. Under proportional hazards hr is
    # constant in time: h(t) = h0(t) * hr for the unreported baseline h0(t).
    lhr <- cov_ctrough_haz * CTROUGH
    hr <- exp(lhr)
  })
}
