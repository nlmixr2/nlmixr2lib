Baalbaki_2023_imatinib_o2lib_auc <- function() {
  description <- paste0(
    "Crude (unadjusted) Cox proportional-hazards exposure-response model for ",
    "liberation from oxygen supplementation (O2lib: alive and free of oxygen ",
    "supplementation and ventilation for more than 48 h, followed to day 90) ",
    "in adults hospitalised with COVID-19 and treated with oral imatinib in ",
    "CounterCOVID (Baalbaki 2023, N = 168, 142 events). The single predictor ",
    "is the individual post hoc total imatinib average daily AUC over the ",
    "treatment period (AUC_IMATINIB_AVE, mg*h/L as printed): log relative ",
    "hazard = log(0.93) * AUC_IMATINIB_AVE. Outputs lhr and hr. NO BASELINE ",
    "HAZARD IS ENCODED: the Cox fit leaves it nonparametric and the paper does ",
    "not print it. There is no PK layer; the exposure derives from the ",
    "companion model Baalbaki_2023_imatinib. Sister model: ",
    "Baalbaki_2023_imatinib_o2lib_ctrough."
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
    dosing = "n/a (no dose events; exposure enters as the AUC_IMATINIB_AVE covariate column)",
    concentration = "hr (relative hazard of O2lib, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    AUC_IMATINIB_AVE = list(
      description = "Individual post hoc total (bound + unbound) imatinib exposure averaged per day over the imatinib treatment period (AUCtave). Supplied as data: this model has no PK layer.",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Derived from the individual post hoc parameters of the population PK model",
        "(modellib('Baalbaki_2023_imatinib')) over each patient's observed treatment period",
        "(Baalbaki 2023 Methods: 'average area under the concentration-time curve per day during",
        "imatinib treatment'). Enters LINEARLY and UNCENTRED. Paper median 3.12 mg*h/L (IQR",
        "0.48-5.75; Results, PK-parameters). That median is about one tenth of a 24-h AUC of total",
        "imatinib under 400 mg once daily (a day-3 trough of 1.37 mg/L alone implies more than",
        "30 mg*h/L per day), so the paper's exact normalisation of this metric is uncertain; the",
        "hazard ratio applies to the metric as the paper computed it. Called AUCtave in the paper.",
        sep = " "
      ),
      source_name = "AUCtave"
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
    notes = "Baseline characteristics in Baalbaki 2023 Table 1. The adjusted model (HR 0.93) is not encoded because the confounder coefficients are not printed."
  )

  ini({
    cov_auc_imatinib_ave_haz <- log(0.93); label("Log hazard ratio for O2lib per 1 mg*h/L of average daily total imatinib AUC (L/(mg*h))") # Baalbaki 2023 Table 3A 'AUCtave(mg*h/L)' crude HR 0.93 (95% CI 0.86-1.01), p = 0.087
  })

  model({
    # Linear predictor of the crude Cox model. Under proportional hazards hr is
    # constant in time: h(t) = h0(t) * hr for the unreported baseline h0(t).
    lhr <- cov_auc_imatinib_ave_haz * AUC_IMATINIB_AVE
    hr <- exp(lhr)
  })
}
