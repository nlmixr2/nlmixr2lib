Gupta_2020_brigatinib_HR <- function() {
  description <- paste0(
    "Linear concentration-heart-rate model for brigatinib: the change from ",
    "baseline in heart rate as a linear function ",
    "of the time-matched brigatinib plasma concentration, in adults with ",
    "advanced malignancies (mostly ALK-positive non-small cell lung ",
    "cancer) in the phase I/II brigatinib trial (NCT01449461, 30-300 ",
    "mg/day) with time-matched triplicate ECGs (Gupta 2020). Typical-value ",
    "form of the source linear mixed-effects model, delta HR = e0 + slope ",
    "* CP_BRIGATINIB_NGML / 10000: intercept -1.79 beats/min and slope ",
    "-14.2 beats/min per 10000 ng/mL, so the predicted decrease is 3.86 ",
    "beats/min at the 180 mg steady-state Cmax of 1452 ng/mL. The paper ",
    "prints only that prediction; the slope was digitised from the fitted ",
    "line of Figure 4e and the intercept back-solved from the printed ",
    "prediction. The variances of the uncorrelated random intercept and ",
    "slope and of the additive residual are not reported, so the model is ",
    "typical-value only with the residual fixed to 0. There is no PK layer: ",
    "the concentration is supplied as a data column (observed in the ",
    "source; Gupta_2021_brigatinib can predict it)."
  )
  reference <- paste(
    "Gupta N, Wang X, Offman E, Rich B, Kerstein D, Hanley M,",
    "Diderichsen PM, Zhang P, Venkatakrishnan K. (2020).",
    "Brigatinib Dose Rationale in Anaplastic Lymphoma Kinase-Positive",
    "Non-Small Cell Lung Cancer: Exposure-Response Analyses of Pivotal ALTA",
    "Study. CPT Pharmacometrics Syst Pharmacol 9:718-730.",
    "doi:10.1002/psp4.12569."
  )
  vignette <- "Gupta_2020_brigatinib_exposure_response"
  units <- list(
    time = "n/a (direct-effect concentration-response; no time dimension)",
    dosing = "n/a (no dose events; concentration enters as the CP_BRIGATINIB_NGML covariate column)",
    concentration = "hrcfb (change from baseline in heart rate, beats/min)"
  )

  covariateData <- list(
    CP_BRIGATINIB_NGML = list(
      description = "Instantaneous brigatinib plasma concentration at the time of each ECG, supplied as a time-varying covariate from observed plasma samples or an upstream PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "In Gupta 2020 this was the observed concentration time-matched to",
        "the triplicate ECG (phase I/II study). The source normalised it as",
        "CONCNORM = CONC / 10000 'to help with model stability'; that",
        "rescaling lives inside model(). Figure 4c-e plots observed values",
        "up to about 4800 ng/mL. Reference values: 1452 ng/mL, the",
        "geometric-mean steady-state Cmax at 180 mg once daily, and 2904",
        "ng/mL, twice that (Cimp)."
      ),
      source_name = "CONC"
    )
  )

  population <- list(
    species = "human",
    n_studies = 1L,
    n_observations = "PK time-matched triplicate ECGs from the phase I/II study; the number of patients and records is not reported",
    age_range = "18-83 years (median 55; Gupta 2020 Table 1, safety population, which includes the 136 phase I/II patients)",
    weight_range = "not reported",
    disease_state = "Advanced malignancies, including ALK-rearranged non-small cell lung cancer, in the single-arm phase I/II brigatinib trial.",
    dose_range = "Brigatinib 30-300 mg once daily or 60, 90 or 120 mg twice daily (phase I), and 90, 180 and 180 mg with a 7-day 90 mg lead-in (phase II).",
    regions = "Not reported.",
    notes = "Concentration-ECG analysis in the phase I/II study only (Gupta 2020 Methods, Concentration-QTcF interval, -PR interval and -heart rate models); its patient count is not reported. 136 phase I/II patients are in the safety exposure-response population."
  )

  ini({
    # Gupta 2020 Results, Concentration-QTc: 'the HR model predicted a
    # decrease in HR of 3.86 beats per minute (95% CI, 1.48-6.27) at the
    # steady-state brigatinib Cmax (1452 ng/mL)'. (The Discussion says 4.86;
    # the fitted line of Figure 4e gives 3.93, so the Results value is
    # used.) Neither coefficient is printed. The slope is the least-squares
    # line through the fitted line of Figure 4e, traced by the maintainers
    # column by column (145 columns, the two error-bar columns excluded); it
    # gives an intercept of -1.86. The intercept below is back-solved from
    # the printed -3.86: -3.86 + 0.1452 * 14.23 = -1.79.
    e0 <- -1.79; label("Typical change from baseline in heart rate at zero concentration (beats/min)") # back-solved: Results -3.86 beats/min at 1452 ng/mL minus slope * 0.1452
    slope <- -14.23; label("Change in heart rate per 10000 ng/mL brigatinib (beats/min)") # figure-derived: Figure 4e fitted line, digitised slope

    # Source: linear mixed-effects model with uncorrelated random intercept
    # and slope and an additive residual (Methods, equation 3); none of the
    # three variances is reported.
    addSd <- fixed(0); label("Additive residual SD on the change from baseline in heart rate (beats/min); not reported, set to 0") # not reported in Gupta 2020; see vignette Assumptions and deviations
  })

  model({
    # CONCNORM = CONC / 10000 (Methods, equation 3).
    hrcfb <- e0 + slope * CP_BRIGATINIB_NGML / 10000

    hrcfb ~ add(addSd)
  })
}
