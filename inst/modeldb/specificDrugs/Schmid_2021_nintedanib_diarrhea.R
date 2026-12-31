Schmid_2021_nintedanib_diarrhea <- function() {
  description <- paste(
    "Dose-group time-to-first-event model for diarrhea of any grade within 52",
    "weeks under nintedanib in adults with idiopathic pulmonary fibrosis",
    "(Schmid 2021; TOMORROW, INPULSIS-1 and INPULSIS-2 trials). Weibull hazard",
    "h(t) = lambda * gamma * t^(gamma - 1) with one scale factor lambda per",
    "randomised (intention-to-treat) treatment group -- placebo, 50, 100 or",
    "150 mg BID, selected by DOSE_NINTEDANIB_MG -- and a shared shape gamma.",
    "The authors found dose, not plasma exposure, to predict the diarrhea",
    "risk. Parameters are the printed pre-covariate estimates; the retained",
    "Asian-subpopulation effect on lambda was not published. No",
    "inter-individual variability; the output is the diarrhea-free survival",
    "probability. Sister model for liver enzyme elevations from the same",
    "paper: modellib('Schmid_2021_nintedanib_liver_enzyme')."
  )
  reference <- paste(
    "Schmid U, Weber B, Sarr C, Freiwald M.",
    "Exposure-safety analyses of nintedanib in patients with chronic",
    "fibrosing interstitial lung disease.",
    "BMC Pulm Med. 2021;21:244.",
    "doi:10.1186/s12890-021-01598-0. PMCID PMC8293560.",
    "Parameter values are the treatment-group (ITT) model estimates in",
    "Additional file 1 Table S7.",
    sep = " "
  )
  vignette <- "Schmid_2021_nintedanib_exposure_safety"

  paper_specific_parameters <- c(
    "lgam_haz"
  )

  units <- list(
    time = "day",
    dosing = "(no dose events; the randomised nintedanib dose enters through the DOSE_NINTEDANIB_MG covariate column)",
    concentration = "probability (the model output `sur` is the probability of remaining free of diarrhea, not a drug concentration)"
  )

  compartmentData <- list(
    cumhaz = list(
      analyte = "diarrhea hazard",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    DOSE_NINTEDANIB_MG = list(
      description = "Randomised (intention-to-treat) nintedanib dose per administration of the treatment group, given twice daily; 0 for placebo.",
      units = "mg",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Selects the Weibull scale factor of the treatment group: 0 = placebo,",
        "50, 100 or 150 mg BID (Schmid 2021 Additional file 1 Table S7, model",
        "based on treatment group (ITT)). Time-fixed per subject. Any other",
        "value leaves the hazard at zero, so only these four levels are valid.",
        "The parallel 'actual dose group' fit of Table S7 used the dose actually",
        "taken; its scale factors are listed in the vignette."
      ),
      source_name = "treatment group (ITT)"
    )
  )

  covariatesDataExcluded <- list(
    RACE_ASIAN = list(
      description = "Asian subpopulation (Chinese, Taiwanese, Indian, Japanese, Korean, other Asian vs White)",
      units = "(categorical)",
      type = "categorical",
      notes = "Retained on lambda in the dose-group model after backward elimination (dOFV 25.6; Schmid 2021 Additional file 1 Table S8) but the covariate-model estimates were not published, so this file carries the pre-covariate estimates of Table S7."
    ),
    SMOKE = list(
      description = "Smoking status (never vs ex vs current)",
      units = "(categorical)",
      type = "categorical",
      notes = "Tested; not retained in the dose-group models (Schmid 2021 Additional file 1 Table S8)."
    ),
    SEXF = list(
      description = "Sex",
      units = "(binary)",
      type = "binary",
      notes = "Tested; not retained (Schmid 2021 Additional file 1 Table S8)."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested; not retained (Schmid 2021 Additional file 1 Table S8)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Tested; not retained (Schmid 2021 Additional file 1 Table S8)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1283L,
    n_studies = 3L,
    age_range = "study means 65-67 years (SD 7.8-8.4)",
    weight_range = "study means 77-82 kg (SD 14.7-16.6)",
    sex_female_pct = NA_real_,
    race_ethnicity = c(White = 63, Asian = 28, Other_or_missing = 9),
    disease_state = "Idiopathic pulmonary fibrosis (TOMORROW phase II, INPULSIS-1 and INPULSIS-2 phase III).",
    dose_range = "Placebo or nintedanib 50, 100 or 150 mg BID orally (TOMORROW); placebo or 150 mg BID (INPULSIS-1/2).",
    regions = "Multinational (Europe, Asia, North America, rest of the world).",
    notes = paste(
      "The ITT treatment-group model was fitted to the 1283 IPF subjects of",
      "the observed-Cpre,ss population (Additional file 1 Table S7). Diarrhea",
      "of any grade within 52 weeks occurred in 18% of placebo, 20% of 50 mg,",
      "37% of 100 mg and 62% of 150 mg BID IPF subjects (Schmid 2021 Table 3).",
      "Baseline demographics per trial in Schmid 2021 Table 2; the overall",
      "female percentage is not reported. Race percentages are approximate",
      "pooled values for the three IPF trials."
    )
  )

  ini({
    # Additional file 1 Table S7, model based on treatment group (ITT);
    # NONMEM $ESTIMATION METHOD = 0 LIKE. Different lambda per treatment group,
    # shared gamma.
    llam_haz_placebo <- log(0.0125)
    label("Weibull scale factor lambda, placebo; cumulative hazard is lambda * t^gamma with t in days (1/day)") # Table S7 ITT: Placebo lambda = 0.0125 1/day (RSE 15.2%)
    llam_haz_dose50 <- log(0.0136)
    label("Weibull scale factor lambda, nintedanib 50 mg BID (1/day)") # Table S7 ITT: 50 mg BID lambda = 0.0136 1/day (RSE 27.3%)
    llam_haz_dose100 <- log(0.0288)
    label("Weibull scale factor lambda, nintedanib 100 mg BID (1/day)") # Table S7 ITT: 100 mg BID lambda = 0.0288 1/day (RSE 21.1%)
    llam_haz_dose150 <- log(0.0609)
    label("Weibull scale factor lambda, nintedanib 150 mg BID (1/day)") # Table S7 ITT: 150 mg BID lambda = 0.0609 1/day (RSE 11.3%)
    lgam_haz <- log(0.478)
    label("Weibull shape factor gamma, shared by all treatment groups (unitless)") # Table S7 ITT: Shape factor gamma = 0.478 (RSE 3.99%)

    # The source likelihood is the time-to-event density; this placeholder
    # residual only lets nlmixr2 accept the survival output for simulation.
    addSd <- fixed(0.001)
    label("Placeholder additive residual SD on the survival probability; not from the source (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # DOSE_NINTEDANIB_MG selects the treatment group's scale factor.
    d0 <- 0
    d50 <- 0
    d100 <- 0
    d150 <- 0
    if (DOSE_NINTEDANIB_MG == 0) d0 <- 1
    if (DOSE_NINTEDANIB_MG == 50) d50 <- 1
    if (DOSE_NINTEDANIB_MG == 100) d100 <- 1
    if (DOSE_NINTEDANIB_MG == 150) d150 <- 1
    lam_haz <- exp(llam_haz_placebo) * d0 + exp(llam_haz_dose50) * d50 +
      exp(llam_haz_dose100) * d100 + exp(llam_haz_dose150) * d150
    gam_haz <- exp(lgam_haz)

    # Table S7 equation h(t) = lambda * gamma * t^(gamma - 1). The offset keeps
    # t^(gamma - 1) finite at t = 0 (gamma < 1). It removes lambda * del^gamma
    # from the cumulative hazard, which is why it is this small: with
    # gamma = 0.478 that is about 2e-6 of the day-1 value.
    del <- 1e-12
    hazard <- lam_haz * gam_haz * (t + del)^(gam_haz - 1)

    cumhaz(0) <- 0
    d/dt(cumhaz) <- hazard

    # Probability of no diarrhea episode (any grade) by t.
    sur <- exp(-cumhaz)

    sur ~ add(addSd)
  })
}
