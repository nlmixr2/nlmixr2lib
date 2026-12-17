Hofmann_2024_gadoquatrane_QTcF <- function() {
  description <- paste(
    "Typical-value linear concentration-QTc model for the tetrameric",
    "gadolinium-based MRI contrast agent gadoquatrane in 49 healthy adults",
    "of the first-in-human single-ascending-dose study (36 on gadoquatrane",
    "0.025-0.2 mmol Gd/kg IV, 13 on placebo; Hofmann 2024). The endpoint is",
    "ddQTcF, the placebo-corrected change from baseline in the",
    "Fridericia-corrected QT interval (ms), analysed with the prespecified",
    "Garnett 2018 linear mixed-effects model on observed gadolinium",
    "plasma concentrations. The paper prints no parameter values; the",
    "intercept (-0.25 ms) and slope (0.00134 ms per umol Gd/L) were",
    "digitised by the maintainers from the typical model-predicted line",
    "of Figure 4. PD-only model: the gadolinium plasma concentration is",
    "supplied as the time-varying covariate CP_GADOQUATRANE_UM, which can",
    "be taken from the Cc output of the companion population PK model",
    "Hofmann_2024_gadoquatrane.R.",
    sep = " "
  )
  reference <- paste(
    "Hofmann BM, Riecke K, Klein S, Berse M, Rottmann A, Sutter G,",
    "Ebert W.",
    "Pharmacokinetics, Safety, and Tolerability of the Novel Tetrameric,",
    "High-Relaxivity, Macrocyclic Gadolinium-Based Contrast Agent",
    "Gadoquatrane in Healthy Adults.",
    "Invest Radiol. 2024;59(2):140-149. doi:10.1097/RLI.0000000000001043.",
    sep = " "
  )
  vignette <- "Hofmann_2024_gadoquatrane"
  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external gadolinium plasma-concentration covariate)",
    concentration = "(observation QTcF is ddQTcF, the placebo-corrected change from baseline in the Fridericia-corrected QT interval, ms; driving covariate CP_GADOQUATRANE_UM is in umol Gd/L)"
  )

  covariateData <- list(
    CP_GADOQUATRANE_UM = list(
      description = "Instantaneous gadoquatrane plasma concentration expressed as gadolinium at the time of each ECG, supplied as a time-varying covariate.",
      units = "umol Gd/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives ddQTcF = e0 + slope * CP_GADOQUATRANE_UM. Hofmann 2024",
        "regressed on the observed ICP-MS total gadolinium concentration",
        "sampled immediately after each triplicate ECG (Supplement",
        "Chapter 6); 415 paired observations, range 0.577-2782 umol Gd/L.",
        "Gadolinium-equivalent: 4 umol Gd/L per umol gadoquatrane/L. Set",
        "to 0 for placebo and pre-dose records."
      ),
      source_name = "Gd concentration"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 49L,
    n_studies = 1L,
    n_observations = 415L,
    age_range = "22-45 years; mean 35 (SD 6.3)",
    weight_range = "inclusion 45-90 kg; mean 70 (SD 10.4) kg",
    sex_female_pct = round(100 * 24 / 49, 1),
    race_ethnicity = c(White = 94, Black = 4, Asian = 2),
    disease_state = "Healthy volunteers",
    dose_range = "Single IV gadoquatrane 0.025, 0.05 or 0.1 mmol Gd/kg by 5-minute infusion, or 0.03, 0.1 or 0.2 mmol Gd/kg by bolus injection (2 mL/s); placebo (saline) in 13 participants",
    regions = "Germany (CRS Clinical Research Services Berlin)",
    notes = "First-in-human study (EudraCT 2017-004756-32), Hofmann 2024 Table 1 and Supplement Chapter 6. Holter ECGs from pre-dose to 8 h; triplicate 10-second tracings per time point, 7-9 paired concentration-QTcF observations per participant."
  )

  ini({
    # Hofmann 2024 prints no C-QTc parameter estimates (main text, Figure 4
    # caption and Supplement Chapter 6 give only the model class and the
    # 90% CI upper bound of 8.54 ms at 2782 umol Gd/L). Both values are the
    # maintainers' pixel fit to the 'typical linear model predicted C-QTcF
    # effect' line of Figure 4 (axis calibration: the +/-10 ms reference
    # lines and the 500-3000 umol/L grid lines; residual SD of the fit
    # 0.26 px, about 0.04 ms).
    e0 <- -0.25
    label("Intercept of ddQTcF at zero gadolinium concentration (ms)") # Digitised from Hofmann 2024 Figure 4 typical line at 0 umol/L
    slope <- 0.00134
    label("Linear concentration-ddQTcF slope per umol Gd/L (ms/(umol/L))") # Digitised from Hofmann 2024 Figure 4 typical line (3.47 ms at 2782 umol/L)

    # Random effects and residual error of the Garnett model are not reported.
    addSd <- fixed(0)
    label("Additive residual error SD on ddQTcF; not reported in source (ms)")
  })

  model({
    # Garnett 2018 prespecified linear model, typical-value form:
    # placebo-corrected effect = treatment intercept + slope * concentration.
    QTcF <- e0 + slope * CP_GADOQUATRANE_UM
    QTcF ~ add(addSd)
  })
}
