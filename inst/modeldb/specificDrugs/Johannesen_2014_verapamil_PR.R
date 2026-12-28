# PD-only linear concentration-effect model of the placebo-corrected change
# from baseline (DeltaDelta) in the electrocardiographic PR interval (ms) for
# verapamil, a strong calcium channel blocker, in a randomized five-way
# single-dose crossover thorough-QT study (Johannesen 2014, Clin Pharmacol
# Ther 96(5):549; doi:10.1038/clpt.2014.155). Slope: Results p. 553.

Johannesen_2014_verapamil_PR <- function() {
  description <- paste(
    "PD-only linear concentration-effect model of the placebo-corrected change",
    "from baseline (DeltaDelta) in the electrocardiographic PR interval (ms)",
    "for verapamil (a strong calcium channel blocker) in 22 healthy adults in a",
    "randomized five-way single-dose crossover thorough-QT study (Johannesen",
    "2014). Structural model prcfb = e0 + slope * CP_VERAPAMIL_NGML, slope 0.2",
    "ms per ng/mL (95% CI 0.2-0.3; Results p. 553): calcium channel block slows",
    "atrioventricular conduction. There is no PK layer: verapamil plasma",
    "concentration is supplied as the time-varying covariate CP_VERAPAMIL_NGML",
    "(ng/mL); the study characterised PK by NCA only (mean Cmax 130.3 ng/mL at",
    "Tmax 1.0 h) and fit no population PK model, so a downstream user must",
    "supply the concentration trajectory. The source prints no intercept and no",
    "random-effect or residual variances, so e0 is held at 0 (the output is",
    "then the DeltaDelta relative to the unreported reference level) and the",
    "additive residual is fixed to 0; the model is typical-value only. Companion",
    "model files cover the other drug-endpoint pairs of the paper (shared",
    "vignette Johannesen_2014_multichannel_block).",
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
    dosing = "(none; PD-only model fed by an external verapamil plasma-concentration covariate)",
    concentration = "(observation prcfb is the placebo-corrected change from baseline in the electrocardiographic PR interval (ms); driving covariate CP_VERAPAMIL_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_VERAPAMIL_NGML = list(
      description = "Instantaneous verapamil plasma concentration at the time of each ECG, supplied as a time-varying covariate from observed plasma samples or an upstream PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying per event row. Drives the linear concentration-DeltaPR",
        "expression prcfb = e0 + slope * CP_VERAPAMIL_NGML. In Johannesen 2014",
        "this was the observed verapamil plasma concentration (validated",
        "LC-MS/MS, Frontage Laboratories) sampled after each of 16 post-dose ECG",
        "time points; observed mean Cmax 130.3 ng/mL (SD 75.8) at Tmax 1.0 h",
        "(Results, 'Pharmacokinetic analysis'; Figure 2d). The slope is reported",
        "in ms per ng/mL, so the covariate is supplied directly in ng/mL with no",
        "in-model unit rescaling. Set to 0 outside the drug-exposure window (the",
        "concentration-slope term then collapses to 0)."
      ),
      source_name = "verapamil plasma concentration"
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
    dose_range = "Single 120 mg oral dose of verapamil hydrochloride (Heritage Pharmaceuticals) under fasting conditions (Methods).",
    regions = "United States (Spaulding Clinical Research, West Bend, Wisconsin).",
    notes = paste(
      "Randomized controlled five-way single-dose crossover (dofetilide 500 ug,",
      "quinidine sulfate 400 mg, ranolazine 1500 mg, verapamil HCl 120 mg,",
      "placebo) in 22 healthy subjects (11 female), 7-day washout between the",
      "five 24-h treatment periods. Verapamil prolonged PR by 32.1 ms",
      "(by-timepoint peak). Placebo-corrected change from baseline computed with",
      "PROC MIXED; exposure-response fitted with a linear mixed-effects model",
      "(Garnett 2008) relating plasma concentration to the placebo-corrected",
      "change from baseline."
    )
  )

  ini({
    # ==================================================================
    # Linear concentration-DeltaPR model (Johannesen 2014, Results p. 553).
    # The DeltaDelta intercept is ~0 by construction, is not printed, and is
    # held at 0. The random-effect and residual variances are not printed
    # anywhere in the source, so the additive residual is fixed to 0 and the
    # model is typical-value only. See vignette Assumptions and deviations.
    # ==================================================================
    e0 <- fixed(0)
    label("Intercept: placebo-corrected change from baseline at zero concentration, held at 0 (ms)") # DeltaDelta intercept ~0 by construction; not reported

    slope <- 0.2
    label("Effect of verapamil concentration on the PR interval (ms/(ng/mL))") # Results p. 553: '0.2 (0.2-0.3) ms per ng/ml, P < 0.001'

    addSd <- fixed(0)
    label("Additive residual SD on the PR interval; not reported in the source, set to 0 (ms)") # linear mixed-effects variances not printed; see vignette Assumptions and deviations
  })

  model({
    prcfb <- e0 + slope * CP_VERAPAMIL_NGML
    prcfb ~ add(addSd)
  })
}
