VeyratFollet_2000_docetaxel_dropout <- function() {
  description <- paste(
    "Weibull time-to-drop-out hazard model for docetaxel in non-small-cell",
    "lung cancer (Veyrat-Follet 2000, 151 patients from six phase II",
    "studies). The log hazard is theta1 + theta2 * log(t) with no covariates;",
    "deaths and patients alive at the cut-off date were censored. Drop-out is",
    "the competing risk that censors progression and death in the paper's",
    "clinical trial simulation. Time is in months (unprinted in the source;",
    "see the vignette). The output sur is the probability of not having",
    "dropped out. Sister models: VeyratFollet_2000_docetaxel_ttp",
    "(progression) and VeyratFollet_2000_docetaxel_os (death).",
    sep = " "
  )
  reference <- paste(
    "Veyrat-Follet C, Bruno R, Olivares R, Rhodes GR, Chaikin P. Clinical",
    "trial simulation of docetaxel in patients with cancer as a tool for",
    "dosage optimization. Clin Pharmacol Ther. 2000;68(6):677-687.",
    "doi:10.1067/mcp.2000.111948",
    sep = " "
  )
  vignette <- "VeyratFollet_2000_docetaxel"

  units <- list(
    time = "month",
    dosing = "n/a (no dose events and no covariates)",
    concentration = "probability (sur is the probability of not having dropped out, 0-1)"
  )

  paper_specific_parameters <- c("pow_haz")

  compartmentData <- list(
    cumhaz = list(
      analyte = "cumulative hazard of drop-out",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 151L,
    n_studies = 6L,
    age_range = "38-79 years",
    age_mean = "58.5 years (SD 9.1)",
    weight_range = "not reported (body surface area 1.37-2.37 m^2, mean 1.84)",
    sex_female_pct = 37.1,
    race_ethnicity = "not reported",
    disease_state = "Non-small-cell lung cancer, first- or second-line docetaxel (six open, nonrandomized, multicentre phase II trials)",
    dose_range = "Docetaxel 75 or 100 mg/m^2 as a 1-hour IV infusion every 3 weeks (144 of 151 patients, 95.4%, at 100 mg/m^2)",
    regions = "Europe and the United States",
    notes = paste(
      "Table I (baseline characteristics) and Methods, Docetaxel data.",
      "21% of the patients dropped out before the cut-off date of the analysis (Methods, Parametric regression models).",
      sep = " "
    )
  )

  ini({
    # Table II, 'Time to drop-out' column (no covariates retained or tested:
    # covariates were included only in the models for death and progression).
    # Log hazard: log(lambda(t)) = theta1 + theta2*log(t). The time unit is not
    # printed; with months, 1 - S(12) = 22%, matching the 21% of patients who
    # dropped out (see the vignette).
    lhaz_rate <- -5.76
    label("Intercept theta1 of the log hazard of drop-out; natural log of the hazard scale exp(theta1), whose unit is 1/month^(1 + theta2) (ln 1/month^2.05)") # Table II time to drop-out: theta1 = -5.76 (95% CI -7.07; -4.45)
    pow_haz <- 1.05
    label("Coefficient theta2 of log(time) in the log hazard of drop-out; Weibull shape minus 1 (unitless)") # Table II time to drop-out: theta2 = 1.05 (95% CI 0.47; 1.63)
  })

  model({
    # Weibull hazard; t^pow_haz is finite (zero) at t = 0 because pow_haz > 0.
    hazard <- exp(lhaz_rate) * t^pow_haz

    cumhaz(0) <- 0
    d/dt(cumhaz) <- hazard
    sur <- exp(-cumhaz)
  })
}
