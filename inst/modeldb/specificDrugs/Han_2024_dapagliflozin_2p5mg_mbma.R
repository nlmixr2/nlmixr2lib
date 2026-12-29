Han_2024_dapagliflozin_2p5mg_mbma <- function() {
  description <- paste0(
    "MBMA. Model-based meta-analysis of the placebo-corrected percentage ",
    "change from baseline in body weight under dapagliflozin 2.5 mg/day ",
    "in adults with type 2 diabetes mellitus, fitted in NONMEM 7 to study-arm ",
    "mean data from the 5 dapagliflozin 2.5 mg/day arms of ",
    "5 randomised controlled trials (652 treated patients; ",
    "Han 2024 Table I). The endpoint is the drug-arm change minus the ",
    "concurrent control-arm change, both expressed as a percentage of ",
    "baseline weight, and follows an Emax-in-time curve ",
    "bw_pctcfb = Emax * t / (ET50 + t) with Emax = -3.04 percent and ",
    "ET50 = 30.8 weeks (Han 2024 Equation XI, Table II model ",
    "A). The paper fitted one separate model per dose level; the ",
    "other three doses are modellib('Han_2024_dapagliflozin_5mg_mbma'), ",
    "modellib('Han_2024_dapagliflozin_10mg_mbma') and modellib('Han_2024_dapagliflozin_20mg_mbma'). ",
    "Source, body weight and age were screened as covariates and none was ",
    "retained. Between-study variability is ADDITIVE on both Emax and ET50, one draw per study arm; ",
    "because the effect is additive on ET50 the typical-value curve is ",
    "always well behaved but a fraction of simulated arms draws a ",
    "non-positive ET50 (see the vignette). The residual error is additive ",
    "and weighted by arm size as SD / sqrt(N / 100). Suitable for simulating ",
    "study-arm mean weight-change trajectories; NOT suitable for ",
    "individual-patient simulation."
  )

  reference <- paste(
    "Han Y, Li YF, Ye CW, Gu YY, Chen X, Gu Q, Xu QQ, Wang XM, He SM, Wang DD.",
    "Effects of dapagliflozin on body weight in patients with type 2 diabetes",
    "mellitus: Evidence-based practice. Exp Ther Med. 2024;27(4):173.",
    "doi:10.3892/etm.2024.12461.",
    sep = " "
  )
  vignette <- "Han_2024_dapagliflozin_mbma"

  units <- list(
    time = "week (duration of dapagliflozin treatment; ET50 is reported in weeks)",
    dosing = "n/a (one model per dose level; this model is the 2.5 mg/day fit and consumes no rxode2 dose events)",
    concentration = "percent/percent (bw_pctcfb is the study-arm mean PLACEBO-CORRECTED percentage change from baseline in body weight, drug-arm change minus control-arm change; negative = weight loss. There is no drug-concentration output. The slash satisfies checkModelConventions unit parsing.)"
  )

  # Han 2024 Methods (Model establishment, equations VIII-X) screened the
  # source (study region), body weight and age as covariates; Results:
  # 'it was not found that the clinicopathological characteristics of the
  # patients may have influenced their weight loss outcomes'. None was
  # retained and no estimate is printed. Source / region has no canonical
  # column for a free-text multi-country region and is documented in
  # population$notes instead.
  covariatesDataExcluded <- list(
    WT = list(
      description = "Arm-mean baseline body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Han 2024 equations VIII-X, linear, centred-linear and power forms) and NOT retained; no estimate printed. Arm-level aggregate, not an individual weight."
    ),
    AGE = list(
      description = "Arm-mean age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Han 2024 equations VIII-X) and NOT retained; no estimate printed. Arm-level aggregate, not an individual age."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 652L,
    n_studies = 5L,
    n_arms = 5L,
    age_range = "arm-mean age 55.0-59.9 years (not reported for Bailey 2013) (Han 2024 Table I)",
    weight_range = "arm-mean baseline body weight 81.9-93.0 kg (Han 2024 Table I)",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported; trials from North and South America, Europe, Asia and South Africa (Han 2024 Table I 'Source' column)",
    disease_state = "adults with type 2 diabetes mellitus in randomised controlled trials of dapagliflozin with a concurrent control arm",
    dose_range = "dapagliflozin 2.5 mg once daily",
    treatment_duration = "12-104 weeks",
    trials = "Schumm-Draeger 2015, Wilding 2014, Bailey 2013, Strojek 2011 and List 2009",
    regions = "multinational (USA, Canada, Latin America, Europe, South Africa, China, Japan, Korea, India and other Asian countries)",
    notes = "Study-arm-level MBMA: each record is one dapagliflozin arm's mean percentage weight change minus that of the same trial's control arm at one time point. n_subjects counts the patients in the 2.5 mg/day dapagliflozin arms only; the whole analysis pooled 8,545 patients (treated plus control) from 24 trials and 44 dapagliflozin arms (Han 2024 Abstract and Results). Study region ('source') was screened as a covariate and not retained."
  )

  ini({
    # ============================================================
    # Han 2024 Table II, model A (dapagliflozin 2.5 mg/day), and
    # Equation XI: E = -3.04% x time / (30.8 + time).
    # Both fixed effects are kept on the linear scale: Emax is negative
    # (weight loss) and the between-study effect on ET50 is ADDITIVE
    # (Methods equations IV-V), so a log-scale ET50 would change the
    # random-effect model.
    # ============================================================
    emax <- -3.04
    label("Maximum placebo-corrected percentage change from baseline in body weight, dapagliflozin 2.5 mg/day; negative = loss (%)")  # Han 2024 Table II model A 'Emax, %' = -3.04; Abstract and Equation XI

    et50 <- 30.8
    label("Treatment duration to reach half of Emax, dapagliflozin 2.5 mg/day (week)")  # Han 2024 Table II model A 'ET50, week' = 30.8; Abstract and Equation XI

    # ============================================================
    # Between-study variability, ADDITIVE (Han 2024 Methods equations
    # IV-V: F = F_typical + eta). The Methods offer additive or
    # exponential forms without naming the final one; the printed
    # omegas are on the parameter's own scale (an exponential
    # omega of 17 on ET50 would be meaningless), so the final model is
    # additive. Table II prints omega as an SD, not a variance: the
    # 2.5th / 97.5th percentile bands of the Figure 3 visual predictive
    # checks are reproduced by the SD reading in all four panels; the
    # variance reading misses panels A, B and D (see the vignette).
    # ini() holds
    # the variance, omega^2.
    # ============================================================
    eta_study_emax ~ 1.8496  # Han 2024 Table II model A 'omega Emax' = 1.360, an SD on the additive (percent) scale; variance = 1.360^2 = 1.8496

    eta_study_et50 ~ 291.999744  # Han 2024 Table II model A 'omega ET50' = 17.088 weeks, an SD on the additive scale; variance = 17.088^2 = 291.999744

    # ============================================================
    # Residual error. Han 2024 Equation III adds eps / sqrt(N / 100) to
    # the prediction, eps ~ N(0, sigma^2), so the residual SD of an arm
    # of N patients is sigma / sqrt(N / 100) and sigma is the SD at
    # N = 100. Table II 'epsilon' is taken as that SD, on the same
    # scale as the omegas of the same table. nlmixr2's add() takes a
    # constant SD, so the arm-size weighting is applied downstream:
    # multiply addSd by sqrt(100 / N) for an arm of N patients.
    # ============================================================
    addSd <- 0.062
    label("Additive residual SD of the placebo-corrected percentage weight change for an arm of 100 patients; scale by sqrt(100 / N) for an arm of N (%)")  # Han 2024 Table II model A 'epsilon' = 0.062; weighting per Equation III
  })

  model({
    # No ODE and no dosing: the endpoint is an algebraic function of the
    # treatment duration `time` (weeks).
    #
    # Additive between-study effects (Han 2024 equations IV-V). An arm
    # that draws et50Arm <= 0 (about 3.6 percent of arms at the
    # published omega) has no physical meaning; the expression is left
    # as published so simulations reproduce the paper's Figure 3 bands.
    emaxArm <- emax + eta_study_emax
    et50Arm <- et50 + eta_study_et50

    # Placebo-corrected percentage change from baseline in body weight
    # (Han 2024 Equations II-III and XI): 0 at time 0, Emax / 2 at
    # time = ET50, approaching Emax as time grows.
    bw_pctcfb <- emaxArm * time / (et50Arm + time)
    bw_pctcfb ~ add(addSd)
  })
}
