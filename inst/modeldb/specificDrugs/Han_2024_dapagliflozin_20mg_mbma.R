Han_2024_dapagliflozin_20mg_mbma <- function() {
  description <- paste0(
    "MBMA. Model-based meta-analysis of the placebo-corrected percentage ",
    "change from baseline in body weight under dapagliflozin 20 mg/day ",
    "in adults with type 2 diabetes mellitus, fitted in NONMEM 7 to study-arm ",
    "mean data from the 4 dapagliflozin 20 mg/day arms of ",
    "3 randomised controlled trials (165 treated patients; ",
    "Han 2024 Table I). The endpoint is the drug-arm change minus the ",
    "concurrent control-arm change, both expressed as a percentage of ",
    "baseline weight, and follows an Emax-in-time curve ",
    "bw_pctcfb = Emax * t / (ET50 + t) with Emax = -3.23 percent and ",
    "ET50 = 4.23 weeks (Han 2024 Equation XIV, Table II model ",
    "D). The paper fitted one separate model per dose level; the ",
    "other three doses are modellib('Han_2024_dapagliflozin_2p5mg_mbma'), ",
    "modellib('Han_2024_dapagliflozin_5mg_mbma') and modellib('Han_2024_dapagliflozin_10mg_mbma'). ",
    "Source, body weight and age were screened as covariates and none was ",
    "retained. Between-study variability is ADDITIVE on ET50 only; the paper reports no between-study variability on Emax for this dose, one draw per study arm; ",
    "because the effect is additive on ET50 the typical-value curve is ",
    "always well behaved but a fraction of simulated arms draws a ",
    "non-positive ET50 (see the vignette). The residual error is additive ",
    "and weighted by arm size as SD / sqrt(N / 100). Suitable for simulating ",
    "study-arm mean weight-change trajectories; NOT suitable for ",
    "individual-patient simulation. Every 20 mg arm was observed at 12 weeks only, so the time course beyond 12 weeks is an extrapolation of the fitted curve."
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
    dosing = "n/a (one model per dose level; this model is the 20 mg/day fit and consumes no rxode2 dose events)",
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
    n_subjects = 165L,
    n_studies = 3L,
    n_arms = 4L,
    age_range = "arm-mean age 55.0-57.0 years (Han 2024 Table I)",
    weight_range = "arm-mean baseline body weight 86.6-104 kg (Han 2024 Table I)",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported; trials from North and South America, Europe, Asia and South Africa (Han 2024 Table I 'Source' column)",
    disease_state = "adults with type 2 diabetes mellitus in randomised controlled trials of dapagliflozin with a concurrent control arm",
    dose_range = "dapagliflozin 20 mg once daily",
    treatment_duration = "12 weeks in every arm",
    trials = "Zhang 2010 (two cohorts), Wilding 2009 and List 2009",
    regions = "multinational (USA, Canada, Latin America, Europe, South Africa, China, Japan, Korea, India and other Asian countries)",
    notes = "Study-arm-level MBMA: each record is one dapagliflozin arm's mean percentage weight change minus that of the same trial's control arm at one time point. n_subjects counts the patients in the 20 mg/day dapagliflozin arms only; the whole analysis pooled 8,545 patients (treated plus control) from 24 trials and 44 dapagliflozin arms (Han 2024 Abstract and Results). Study region ('source') was screened as a covariate and not retained."
  )

  ini({
    # ============================================================
    # Han 2024 Table II, model D (dapagliflozin 20 mg/day), and
    # Equation XIV: E = -3.23% x time / (4.23 + time).
    # Both fixed effects are kept on the linear scale: Emax is negative
    # (weight loss) and the between-study effect on ET50 is ADDITIVE
    # (Methods equations IV-V), so a log-scale ET50 would change the
    # random-effect model.
    # ============================================================
    emax <- -3.23
    label("Maximum placebo-corrected percentage change from baseline in body weight, dapagliflozin 20 mg/day; negative = loss (%)")  # Han 2024 Table II model D 'Emax, %' = -3.23; Abstract and Equation XIV

    et50 <- 4.23
    label("Treatment duration to reach half of Emax, dapagliflozin 20 mg/day (week)")  # Han 2024 Table II model D 'ET50, week' = 4.23; Abstract and Equation XIV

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
    # No eta on Emax: Han 2024 Table II model D prints '-' for
    # 'omega Emax', i.e. between-study variability on Emax was not
    # estimated for this dose.

    eta_study_et50 ~ 10.903204  # Han 2024 Table II model D 'omega ET50' = 3.302 weeks, an SD on the additive scale; variance = 3.302^2 = 10.903204

    # ============================================================
    # Residual error. Han 2024 Equation III adds eps / sqrt(N / 100) to
    # the prediction, eps ~ N(0, sigma^2), so the residual SD of an arm
    # of N patients is sigma / sqrt(N / 100) and sigma is the SD at
    # N = 100. Table II 'epsilon' is taken as that SD, on the same
    # scale as the omegas of the same table. nlmixr2's add() takes a
    # constant SD, so the arm-size weighting is applied downstream:
    # multiply addSd by sqrt(100 / N) for an arm of N patients.
    # ============================================================
    addSd <- 0.010
    label("Additive residual SD of the placebo-corrected percentage weight change for an arm of 100 patients; scale by sqrt(100 / N) for an arm of N (%)")  # Han 2024 Table II model D 'epsilon' = 0.010; weighting per Equation III
  })

  model({
    # No ODE and no dosing: the endpoint is an algebraic function of the
    # treatment duration `time` (weeks).
    #
    # Additive between-study effects (Han 2024 equations IV-V). An arm
    # that draws et50Arm <= 0 (about 10.0 percent of arms at the
    # published omega) has no physical meaning; the expression is left
    # as published so simulations reproduce the paper's Figure 3 bands.
    emaxArm <- emax
    et50Arm <- et50 + eta_study_et50

    # Placebo-corrected percentage change from baseline in body weight
    # (Han 2024 Equations II-III and XIV): 0 at time 0, Emax / 2 at
    # time = ET50, approaching Emax as time grows.
    bw_pctcfb <- emaxArm * time / (et50Arm + time)
    bw_pctcfb ~ add(addSd)
  })
}
