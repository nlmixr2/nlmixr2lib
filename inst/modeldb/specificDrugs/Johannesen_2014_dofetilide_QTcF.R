# PD-only linear concentration-effect model of the placebo-corrected change
# from baseline (DeltaDelta) in the Fridericia-corrected QT interval
# (QTcF = QT / RR^(1/3), RR in s; ms) for dofetilide, a pure hERG potassium
# channel blocker, in a randomized five-way single-dose crossover thorough-QT
# study (Johannesen 2014, Clin Pharmacol Ther 96(5):549; doi:10.1038/clpt.2014.155).
# Slope: Discussion p. 555 ('29 ms per ng/ml in our study').

Johannesen_2014_dofetilide_QTcF <- function() {
  description <- paste(
    "PD-only linear concentration-effect model of the placebo-corrected change",
    "from baseline (DeltaDelta) in the heart-rate-corrected QT interval",
    "(Fridericia correction QTcF = QT / RR^(1/3), RR in s; ms) for dofetilide",
    "(a pure hERG potassium channel blocker) in 22 healthy adults in a",
    "randomized five-way single-dose crossover thorough-QT study",
    "(Johannesen 2014). Structural model QTcF = e0 + slope * CP_DOFETILIDE_NGML,",
    "slope 29 ms per ng/mL (Discussion p. 555, versus 31 reported by Coz et al.).",
    "There is no PK layer: dofetilide plasma concentration is supplied as the",
    "time-varying covariate CP_DOFETILIDE_NGML (ng/mL); the study characterised",
    "PK by NCA only (mean Cmax 2.7 ng/mL at Tmax 2.5 h) and fit no population PK",
    "model, so a downstream user must supply the concentration trajectory. The",
    "source prints no intercept and no random-effect or residual variances, so",
    "e0 is held at 0 (the output is then the DeltaDelta relative to the",
    "unreported reference level) and the additive residual is fixed to 0; the",
    "model is typical-value only. Companion model files cover the other",
    "drug-endpoint pairs of the paper (shared vignette",
    "Johannesen_2014_multichannel_block).",
    sep = " "
  )
  reference <- paste(
    "Johannesen L, Vicente J, Mason JW, Sanabria C, Waite-Labott K, Hong M,",
    "Guo P, Lin J, Sorensen JS, Galeotti L, Florian J, Ugander M, Stockbridge N,",
    "Strauss DG (2014). Differentiating Drug-Induced Multichannel Block on the",
    "Electrocardiogram: Randomized Study of Dofetilide, Quinidine, Ranolazine,",
    "and Verapamil. Clinical Pharmacology and Therapeutics 96(5):549-558.",
    "doi:10.1038/clpt.2014.155.",
    sep = " "
  )
  vignette <- "Johannesen_2014_multichannel_block"
  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external dofetilide plasma-concentration covariate)",
    concentration = "(observation QTcF is the placebo-corrected change from baseline (ddQTcF) in the Fridericia-corrected QT interval QTcF = QT / RR^(1/3), RR in s (ms); driving covariate CP_DOFETILIDE_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_DOFETILIDE_NGML = list(
      description = "Instantaneous dofetilide plasma concentration at the time of each ECG, supplied as a time-varying covariate from observed plasma samples or an upstream PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying per event row. Drives the linear concentration-ddQTcF",
        "expression QTcF = e0 + slope * CP_DOFETILIDE_NGML. In Johannesen 2014",
        "this was the observed dofetilide plasma concentration (validated",
        "LC-MS/MS, Frontage Laboratories) sampled after each of 16 post-dose ECG",
        "time points; observed mean Cmax 2.7 ng/mL (SD 0.3) at Tmax 2.5 h",
        "(Results, 'Pharmacokinetic analysis'; Figure 2a). The slope is reported",
        "in ms per ng/mL, so the covariate is supplied directly in ng/mL with no",
        "in-model unit rescaling. Set to 0 outside the drug-exposure window (the",
        "concentration-slope term then collapses to 0)."
      ),
      source_name = "dofetilide plasma concentration"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 22L,
    n_studies = 1L,
    age_range = "18-35 years (inclusion); mean 26.9 (SD 5.5) years (Table 1)",
    weight_range = "body mass index 18-27 kg/m^2 (inclusion); mean 23.1 (SD 2.6) kg/m^2 (Table 1)",
    sex_female_pct = 50,
    race_ethnicity = NA_character_,
    disease_state = paste(
      "Healthy adult volunteers without a history of heart disease, unexplained",
      "syncope or a family history of long QT syndrome (Methods, 'Clinical",
      "study design')."
    ),
    dose_range = "Single 500 ug oral dose of dofetilide (Tikosyn) under fasting conditions (Methods).",
    regions = "United States (Spaulding Clinical Research, West Bend, Wisconsin).",
    notes = paste(
      "Randomized controlled five-way single-dose crossover (dofetilide 500 ug,",
      "quinidine sulfate 400 mg, ranolazine 1500 mg, verapamil HCl 120 mg,",
      "placebo) in 22 healthy subjects (11 female), 7-day washout between the",
      "five 24-h treatment periods. Continuous 12-lead ECGs (Mason-Likar);",
      "triplicate 10-s ECGs at 16 predefined time points (predose and 0.5, 1,",
      "1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 7, 8, 12, 14, 24 h). Placebo-corrected",
      "change from baseline computed with PROC MIXED; exposure-response fitted",
      "with a linear mixed-effects model (Garnett 2008) relating plasma",
      "concentration to the placebo-corrected change from baseline. One subject",
      "withdrew before the last treatment period."
    )
  )

  ini({
    # ==================================================================
    # Linear concentration-ddQTcF model (Johannesen 2014). The DeltaDelta
    # intercept is ~0 by construction (placebo-corrected change from
    # baseline), is not printed, and is held at 0 so the output is the
    # DeltaDelta relative to the unreported reference level. The random-
    # effect and residual variances of the linear mixed-effects model are
    # not printed anywhere in the source, so the additive residual is
    # fixed to 0 and the model is typical-value only. See vignette
    # Assumptions and deviations.
    # ==================================================================
    e0 <- fixed(0)
    label("Intercept: placebo-corrected change from baseline at zero concentration, held at 0 (ms)") # DeltaDelta intercept ~0 by construction; not reported

    slope <- 29
    label("Effect of dofetilide concentration on ddQTcF (ms/(ng/mL))") # Discussion p. 555: '29 ms per ng/ml in our study' (Coz et al. reported 31)

    addSd <- fixed(0)
    label("Additive residual SD on ddQTcF; not reported in the source, set to 0 (ms)") # linear mixed-effects variances not printed; see vignette Assumptions and deviations
  })

  model({
    QTcF <- e0 + slope * CP_DOFETILIDE_NGML
    QTcF ~ add(addSd)
  })
}
