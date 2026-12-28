Panetta_2021_sorafenib_hfsr <- function() {
  description <- paste(
    "Cox proportional-hazards exposure-toxicity model for grade >= 2 hand-foot",
    "skin reaction (HFSR) in children and young adults receiving oral",
    "sorafenib, originally developed in Inaba et al. (2019) (N = 45, 10",
    "patients [22.2%] with grade 2/3 HFSR) and applied in Panetta et al.",
    "(2021) to simulate HFSR incidence under fixed versus pharmacokinetically",
    "guided dosing. The log relative hazard is log(1.45) * (CTROUGH / 1000),",
    "corresponding to a 1.45-fold increase (95% CI 1.18-1.78, p = 0.0004) in",
    "the HFSR rate per 1000 ng/mL increase in steady-state sorafenib trough",
    "concentration (CTROUGH, ng/mL). Outputs lhr and hr. NO BASELINE HAZARD IS",
    "ENCODED: although Supporting Information Figure S2 prints",
    "h(t) = h0 * exp(b * (CSSTrough / 1000)) with h0 = 0.766, no time unit or",
    "follow-up horizon is reported and treating 0.766 as a cumulative baseline",
    "hazard contradicts the paper's 20.8%-22.1% simulated HFSR rate; this",
    "omission is documented in the companion vignette. There is no PK layer",
    "and no ODE; CTROUGH derives from the companion population PK model",
    "Panetta_2021_sorafenib."
  )
  reference <- paste(
    "Panetta JC, Campagne O, Gartrell J, Furman W, Stewart CF.",
    "Pharmacokinetically guided dosing of oral sorafenib in pediatric",
    "hepatocellular carcinoma: A simulation study. Clin Transl Sci.",
    "2021;14(6):2152-2160. doi:10.1111/cts.13069.",
    "Exposure-toxicity model from Methods ('Exposure versus toxicity",
    "simulations', p. 2154) and Supporting Information Figure S2,",
    "reproducing the Cox proportional-hazards model originally reported in",
    "Inaba H, Panetta JC, Pounds SB, et al. Clin Cancer Res.",
    "2019;25(24):7320-7330. doi:10.1158/1078-0432.CCR-19-0470.",
    "Companion population PK model: modellib('Panetta_2021_sorafenib').",
    sep = " "
  )
  vignette <- "Panetta_2021_sorafenib"
  units <- list(
    time = "n/a (semiparametric Cox relative hazard; baseline hazard time unit and horizon are unspecified in Supporting Information Figure S2)",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH data column)",
    concentration = "hr (relative hazard of grade >= 2 HFSR, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Sorafenib steady-state plasma trough concentration (CSSTrough). Supplied as data: this model has no PK layer.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL sorafenib plasma concentration at the steady-state trough landmark",
        "(day 7 / steady-state 12-h trough on twice-daily dosing), derived from",
        "individual empirical-Bayes / conditional-distribution PK parameters of",
        "the companion population PK model modellib('Panetta_2021_sorafenib')",
        "(originally fitted in Inaba et al. 2019). Enters linearly and is scaled",
        "by 1000 (not centred), matching Panetta 2021 Methods p. 2154 ('each",
        "1000 ng/ml increase in sorafenib steady-state trough concentration was",
        "associated with a 1.45-fold increase in the HFSR rate') and Supporting",
        "Information Figure S2 ('CSSTrough = Sorafenib Steady-State trough",
        "concentration (ng/mL)', b = log(1.45))."
      ),
      source_name = "CSSTrough"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 45L,
    n_studies = 1L,
    disease_state = "Pediatric and adolescent refractory/relapsed leukemia or solid-tumor malignancies (Inaba et al. 2019 HFSR cohort applied to pediatric hepatocellular carcinoma simulations in Panetta et al. 2021)",
    dose_range = "Oral sorafenib twice daily (evaluated at 90 mg/m^2/dose fixed or PK-guided dosing in Panetta 2021 simulations)",
    regions = "United States (St. Jude Children's Research Hospital, Memphis, TN)",
    notes = paste(
      "Cox proportional-hazards model originally developed on N = 45 pediatric",
      "and adolescent patients (10 of 45 [22.2%] with grade 2/3 HFSR toxicity)",
      "in Inaba et al. (2019) Clin Cancer Res 25(24):7320-7330 and reproduced",
      "in Panetta et al. (2021) Methods p. 2154 and Supporting Information",
      "Figure S2 to simulate grade >= 2 HFSR probability across the N = 35",
      "ANGIO1 pediatric simulation population."
    )
  )

  ini({
    # Panetta 2021 Methods p. 2154 and Supporting Information Figure S2
    # (carried from Inaba et al. 2019 without re-estimation). Log-hazard scale,
    # per 1000 ng/mL increase in steady-state sorafenib trough concentration.
    # No baseline hazard h0 is encoded: Figure S2 prints h0 = 0.766 with no
    # time unit or follow-up horizon, and as a cumulative baseline hazard it
    # contradicts the paper's 20.8%-22.1% simulated HFSR rate (see vignette).
    cov_ctrough_haz <- fixed(log(1.45))
    label("Log hazard ratio for grade >= 2 HFSR per 1000 ng/mL increase in steady-state sorafenib trough concentration (1/(1000 ng/mL))")  # Panetta 2021 Methods p. 2154 (HR = 1.45, 95% CI 1.18-1.78, p = 0.0004) and Supporting Information Figure S2 (b = log(1.45))
  })

  model({
    # Linear predictor and relative hazard of grade >= 2 HFSR. Under
    # proportional hazards hr is constant in time: h(t) = h0(t) * hr for any
    # baseline hazard h0(t). Only ratios of hr between two CTROUGH values are
    # meaningful because no baseline hazard is encoded.
    lhr <- cov_ctrough_haz * (CTROUGH / 1000)
    hr <- exp(lhr)
  })
}
