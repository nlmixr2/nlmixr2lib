Lagishetty_2020_temsavir <- function() {
  description <- paste(
    "Linear direct-effect concentration-QTc model for temsavir (TMR,",
    "BMS-626529), the active moiety of the HIV-1 attachment-inhibitor",
    "prodrug fostemsavir, fitted in NONMEM 7.3 to the thorough-QT study",
    "in healthy adults (part 2: 4 x 4 Williams crossover of fostemsavir",
    "1200 mg once daily, fostemsavir 2400 mg twice daily, moxifloxacin",
    "400 mg and placebo, 7-day periods). The endpoint is ddQTcF, the",
    "placebo-corrected change from period baseline in the",
    "Fridericia-corrected QT interval (ms):",
    "ddQTcF = theta1 + eta1 + DOSE1200 * eta2 + DOSE2400 * eta3 + theta2 * Cp + eps,",
    "with intercept theta1 = -0.783 ms, slope theta2 = 0.00126 ms per",
    "ng/mL, additive inter-individual variability on the intercept",
    "(SD 6.05 ms), additive inter-occasion variability on the intercept",
    "for each of the two fostemsavir periods (one shared SD, 6.92 ms) and",
    "additive residual error (SD 6.74 ms). No hysteresis was seen, so the",
    "effect is direct. PD-only model: the temsavir plasma concentration is",
    "supplied as the time-varying covariate CP_TEMSAVIR_NGML (ng/mL), and",
    "the dosing period selects the inter-occasion eta through OCC",
    "(1 = 1200 mg once-daily period, 2 = 2400 mg twice-daily period).",
    "Parasrampuria_2025_temsavir is a temsavir population PK model that can",
    "supply the concentration trajectory.",
    sep = " "
  )

  reference <- paste(
    "Lagishetty C, Moore K, Ackerman P, Llamoso C, Magee M. Effects of",
    "Temsavir, Active Moiety of Antiretroviral Agent Fostemsavir, on QT",
    "Interval: Results From a Phase I Study and an Exposure-Response",
    "Analysis. Clin Transl Sci. 2020;13(4):769.",
    "doi:10.1111/cts.12763.",
    sep = " "
  )

  vignette <- "Lagishetty_2020_temsavir"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external temsavir plasma-concentration covariate)",
    concentration = "(observation QTcF is ddQTcF, the placebo-corrected change from period baseline in the Fridericia-corrected QT interval, in ms; driving covariate CP_TEMSAVIR_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_TEMSAVIR_NGML = list(
      description = "Instantaneous temsavir (active moiety of fostemsavir) plasma concentration at the time of each ECG observation, supplied as a time-varying covariate from observed plasma samples or an upstream PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying per event row. Enters the linear term slope * CP_TEMSAVIR_NGML; the slope is reported directly in ms per ng/mL (Lagishetty 2020 Table 2), so no in-model unit rescaling is required.",
        "In Lagishetty 2020 this is the observed plasma temsavir concentration (LC-MS/MS, LLOQ 5 ng/mL) in a sample drawn 10 minutes after each scheduled ECG on day 7 of each fostemsavir period (Methods).",
        "Observed range 6.22 to 17,900 ng/mL; geometric-mean Cmax 3584 ng/mL (1200 mg once daily) and 8900 ng/mL (2400 mg twice daily) (Results and Figure S1).",
        "Placebo periods carry no observation: the endpoint is already placebo-corrected."
      ),
      source_name = "Cp (plasma TMR concentration)"
    ),
    OCC = list(
      description = "Fostemsavir dosing period of the crossover, selecting the inter-occasion eta on the intercept: 1 = fostemsavir 1200 mg once-daily period, 2 = fostemsavir 2400 mg twice-daily period. Any other value (for example 0) drops the inter-occasion term.",
      units = "(count)",
      type = "categorical",
      reference_category = "n/a -- decomposed in model() into oc1 = (OCC == 1) and oc2 = (OCC == 2)",
      notes = paste(
        "Lagishetty 2020 writes the two periods as the indicators DOSE1200 and DOSE2400 ('1 for a subject receiving fostemsavir 1,200 mg q.d. or 2,400 mg b.i.d., otherwise 0'), multiplying eta2 and eta3 respectively; DOSE1200 = (OCC == 1) and DOSE2400 = (OCC == 2).",
        "Because the indicators only select which of two equal-variance period etas applies, a simulation of a single new treatment period at any dose should use OCC = 1 so that one inter-occasion draw is included; OCC = 0 would understate the variability of an individual observation.",
        "ddQTcF observations exist only in the two fostemsavir periods; moxifloxacin and placebo periods were not part of the exposure-response analysis."
      ),
      source_name = "DOSE1200 / DOSE2400"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age in years.",
      units = "years",
      type = "continuous",
      notes = "Explored graphically; 'Age, sex, and race showed no observable relationship as covariates with IIV' (Results). Not retained."
    ),
    SEXF = list(
      description = "Biological sex, 1 = female.",
      units = "(binary)",
      type = "binary",
      notes = "Explored graphically and not retained; the paper notes that baseline correction already removes the sex effect on QTcF (Results)."
    ),
    RACE_WHITE = list(
      description = "Race indicator, 1 = White.",
      units = "(binary)",
      type = "binary",
      notes = "Explored graphically and not retained; only three subjects in part 2 were non-White (Results)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 60L,
    n_studies = 1L,
    age_range = "18-49 years (mean 34)",
    weight_range = "not reported (BMI 18-32 kg/m^2 by inclusion; mean 26)",
    sex_female_pct = 37,
    race_ethnicity = c(White = 95, Other = 5),
    disease_state = "Healthy adult volunteers.",
    dose_range = paste(
      "Fostemsavir 1200 mg once daily and 2400 mg twice daily for 7 days",
      "each (extended-release tablets, fed), with placebo twice daily and",
      "single-dose moxifloxacin 400 mg as controls, in a 4 x 4 Williams",
      "crossover with 10-day washouts."
    ),
    regions = "United States (single clinical site)",
    notes = paste(
      "Thorough-QT study part 2: 60 randomized (15 per sequence), 52",
      "completed all four periods; 92% Hispanic/Latino, 63% male (Results).",
      "Triplicate ECGs from 24-h Holter recordings at 0.5, 1, 2, 3, 4, 5, 6,",
      "8, 10, 11.5, 14, 15, 16 and 22.25 h after the day-7 morning dose, with",
      "time-matched temsavir samples drawn 10 minutes after each ECG",
      "(Methods). Part 1 was an 8-subject sentinel safety cohort not used",
      "in the exposure-response model. Concentration threshold for an",
      "upper 90% CI of ddQTcF reaching 10 ms: about 7500 ng/mL (Results,",
      "Figure 4)."
    )
  )

  ini({
    # Lagishetty 2020 final linear model (Results):
    #   ddQTcF = theta1 + eta1 + DOSE1200 * eta2 + DOSE2400 * eta3
    #            + theta2 * Cp + eps
    # Values are the 'Population mean estimate' column of Table 2. Table S1
    # (supplement 4, model 5 in bold) gives the same fit on the variance scale.

    e0 <- -0.783
    label("Intercept theta1 of ddQTcF (ms)")
    # Table 2 'theta1 Intercept (msec)' = -0.783 (139 %RSE); Table S1 model 5 -0.783

    slope <- 0.00126
    label("Linear temsavir concentration-ddQTcF slope theta2 (ms per ng/mL)")
    # Table 2 'theta2 Slope (msec per ng/mL TMR)' = 0.00126 (7.9 %RSE)

    # Random effects are additive (ms scale). Table 2 reports SDs; the
    # variances below are their squares, which agree with the Table S1
    # model 5 variances to the printed precision.
    etae0 ~ 36.6025 # Table 2 'eta1 Additive IIV_intercept (msec)' SD 6.05 squared; Table S1 omega2 intercept 36.6

    # One inter-occasion variance shared by the two fostemsavir periods
    # (Table 2 row 'eta2, eta3' and the single 'Occ' column of Table S1),
    # i.e. NONMEM BLOCK(1) SAME: the second period's eta takes the first's
    # variance and is not separately estimated.
    etaiov_e0_1 ~ 47.8864 # Table 2 'eta2, eta3 IOV on intercept' SD 6.92 squared; Table S1 Occ 47.9
    etaiov_e0_2 ~ fixed(47.8864) # same variance as etaiov_e0_1 (Table 2 'eta2, eta3' single row)

    addSd <- 6.74
    label("Additive residual error SD on ddQTcF (ms)")
    # Table 2 'epsilon Additive residual variability (msec)' = 6.74 (6.3 %RSE), an SD
  })

  model({
    # Period indicators: DOSE1200 = (OCC == 1), DOSE2400 = (OCC == 2)
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_e0 <- oc1 * etaiov_e0_1 + oc2 * etaiov_e0_2

    e0_i <- e0 + etae0 + iov_e0

    # Placebo-corrected change from baseline in QTcF (ddQTcF, ms)
    QTcF <- e0_i + slope * CP_TEMSAVIR_NGML
    QTcF ~ add(addSd)
  })
}
