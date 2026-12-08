Gupta_2020_brigatinib_QTcF <- function() {
  description <- paste0(
    "Linear concentration-QTcF model for brigatinib: the change from ",
    "baseline in the Fridericia-corrected QT interval as a linear function ",
    "of the time-matched brigatinib plasma concentration, in adults with ",
    "advanced malignancies (mostly ALK-positive non-small cell lung ",
    "cancer) in the phase I/II brigatinib trial (NCT01449461, 30-300 ",
    "mg/day) with time-matched triplicate ECGs (Gupta 2020). Typical-value ",
    "form of the source linear mixed-effects model, delta QTcF = e0 + slope ",
    "* CP_BRIGATINIB_NGML / 10000: intercept 4.90 ms and slope -32.8 ms per ",
    "10000 ng/mL, so the predicted change is +0.134 ms at the 180 mg ",
    "steady-state Cmax of 1452 ng/mL (not clinically relevant). The paper ",
    "prints only that prediction; the slope was digitised from the fitted ",
    "line of Figure 4c and the intercept back-solved from the printed ",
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
    concentration = "QTcF (change from baseline in the Fridericia-corrected QT interval, ms)"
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
    # Gupta 2020 Results, Concentration-QTc: 'The QTcF interval model
    # predicted an increase of the QTcF interval of 0.134 milliseconds (95%
    # CI, -1.94 to 2.19) at a brigatinib plasma concentration of 1452 ng/mL'.
    # Neither coefficient is printed. The slope is the least-squares line
    # through the fitted line of Figure 4c, traced by the maintainers column
    # by column (137 columns, 0-4500 ng/mL, the two error-bar columns
    # excluded); it gives an intercept of 4.88 ms and 0.11 ms at 1452 ng/mL.
    # The intercept below is back-solved from the printed 0.134 ms:
    # 0.134 + 0.1452 * 32.84 = 4.90.
    e0 <- 4.90; label("Typical change from baseline in QTcF at zero concentration (ms)") # back-solved: Results 0.134 ms at 1452 ng/mL minus slope * 0.1452
    slope <- -32.84; label("Change in QTcF per 10000 ng/mL brigatinib (ms)") # figure-derived: Figure 4c fitted line, digitised slope

    # Source: linear mixed-effects model with uncorrelated random intercept
    # and slope and an additive residual (Methods, equation 3); none of the
    # three variances is reported.
    addSd <- fixed(0); label("Additive residual SD on the change from baseline in QTcF; not reported, set to 0 (ms)") # not reported in Gupta 2020; see vignette Assumptions and deviations
  })

  model({
    # CONCNORM = CONC / 10000 (Methods, equation 3).
    QTcF <- e0 + slope * CP_BRIGATINIB_NGML / 10000

    QTcF ~ add(addSd)
  })
}
