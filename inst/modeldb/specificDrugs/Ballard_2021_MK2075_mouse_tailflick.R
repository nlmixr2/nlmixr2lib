Ballard_2021_MK2075_mouse_tailflick <- function() {
  description <- paste(
    "Preclinical (mouse). Direct-effect sigmoidal Emax pharmacodynamic model",
    "relating terminal total plasma concentration of the selective NaV1.7",
    "inhibitor MK-2075 to thermal tail-flick latency (s) in male BALB/c mice",
    "following subcutaneous administration (Ballard 2021, Eq. 3, Results,",
    "Figure 3). Maximum achievable increment Emax is constrained to the",
    "difference between the 15 s thermal-injury cutoff and baseline latency E0",
    "(E = E0 + (15 - E0) * C^h / (EC50^h + C^h)), with E0 = 4.39 s,",
    "EC50 = 217 uM, and Hill coefficient h = 0.94. PD-only static model with",
    "no PK layer: terminal plasma concentration is supplied as the covariate",
    "CONC_MK2075_UM (uM). Fitted in Phoenix 64 without reported IIV or",
    "residual error."
  )
  reference <- paste(
    "Ballard JE, Pall PS, Vardigan J, Zhao F, Holahan MA, Zhou X,",
    "Jochnowitz N, Kraus RL, Klein RM, Henze DA, Houghton AK, Burgey CS,",
    "Gibson C, Struyk A. Translational Pharmacokinetic-Pharmacodynamic",
    "Modeling of NaV1.7 Inhibitor MK-2075 to Inform Human Efficacious Dose.",
    "Front Pharmacol. 2021;12:786078. doi:10.3389/fphar.2021.786078.",
    "PMID: 35002718. PMCID: PMC8740778."
  )
  vignette <- "Ballard_2021_MK2075"
  units <- list(
    time = "h",
    dosing = "(none; PD-only direct-effect model driven by terminal total plasma concentration CONC_MK2075_UM)",
    concentration = "uM (driving covariate CONC_MK2075_UM); tail_flick_latency is in s"
  )

  covariateData <- list(
    CONC_MK2075_UM = list(
      description = "Terminal total plasma concentration of MK-2075 measured once per mouse at study termination (1-1.5 h post-SC injection).",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Total (bound plus unbound) plasma concentration C in Ballard 2021",
        "Eq. 3; observed values in Figure 3 span 0 (vehicle) to ~320 uM.",
        "Mouse plasma fraction unbound fu,p = 0.026 and mouse in vitro NaV1.7",
        "IC50 = 3.228 uM (Table 2), giving an in vivo/in vitro unbound scalar",
        "of 1.75 at EC50 = 217 uM. Set to 0 for vehicle baseline (E = E0)."
      ),
      source_name = "C (Plasma Concentration, uM)"
    )
  )

  population <- list(
    species = "mouse (BALB/c, male)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    sex_female_pct = 0,
    disease_state = "Healthy male BALB/c mice (acute thermal nociception assay)",
    dose_range = "Subcutaneous vehicle or MK-2075 in 10 mL/kg (specific SC dose levels not tabulated; terminal plasma concentrations 0 to ~320 uM in Figure 3)",
    notes = paste(
      "Randomized, blinded design. Radiant heat applied ~2.5 cm from tail tip",
      "with intensity adjusted to 3-5 s baseline and 15 s tissue-injury cutoff.",
      "Latency measured at 40, 60, and 80 min post-SC dose; final time point",
      "(60 or 80 min) paired with terminal plasma sample (1-1.5 h post-dose)",
      "and fitted in Phoenix 64 (Build 8.1.0.3530). Figure 3A prints E0 =",
      "4.39 +/- 0.33 sec (Results text rounds to 4.4 +/- 0.3 s)."
    )
  )

  paper_specific_compartments <- c("tail_flick_latency")

  ini({
    # Ballard 2021 Eq. 3, Results text, and Figure 3A panel annotation
    le0 <- log(4.39)
    label("Baseline tail-flick latency at zero plasma concentration, E0 (s)") # Figure 3A, E0 = 4.39 +/- 0.33 sec (Results text: 4.4 +/- 0.3 s)
    lec50 <- log(217)
    label("Total plasma concentration producing 50% of maximal tail-flick latency increase, EC50 (uM)") # Results & Table 2 & Figure 3A, EC50 = 217 +/- 23 uM
    lhill <- log(0.94)
    label("Hill coefficient of tail-flick exposure-response, h (unitless)") # Results & Figure 3A, h = 0.94 +/- 0.14

    # Residual error not reported in Ballard 2021; held at zero for
    # deterministic prediction.
    addSd <- fixed(0)
    label("Additive residual error SD on tail-flick latency; not reported in source (s)") # not reported in paper
  })

  model({
    e0 <- exp(le0)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # Emax constrained to (15 s cutoff - E0) per Methods and Eq. 3
    emax <- 15 - e0

    # Ballard 2021 Eq. 3: E = E0 + Emax * C^h / (EC50^h + C^h)
    tail_flick_latency <- e0 + emax * CONC_MK2075_UM^hill / (ec50^hill + CONC_MK2075_UM^hill)
    tail_flick_latency ~ add(addSd)
  })
}
