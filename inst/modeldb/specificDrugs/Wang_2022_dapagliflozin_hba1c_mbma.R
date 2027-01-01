Wang_2022_dapagliflozin_hba1c_mbma <- function() {
  description <- paste0(
    "MBMA. Model-based meta-analysis of the placebo-corrected relative ",
    "(percentage) change from baseline in glycated haemoglobin (HbA1c) under ",
    "dapagliflozin 5 or 10 mg/day added to insulin in adults with type 1 ",
    "diabetes mellitus, fitted in NONMEM 7 to study-arm mean data from five ",
    "dapagliflozin arms (two 5 mg/day, three 10 mg/day) of three randomised ",
    "controlled trials (Wang 2022). The endpoint is the drug-arm percentage ",
    "change minus the concurrent control-arm percentage change and follows ",
    "an Emax-in-time curve multiplied by an exponential rebound term, ",
    "hba1c_pctcfb = Emax * t / (ET50 + t) * exp(-kdecay * t), with ",
    "Emax = -8.08 percent, ET50 = 1.23 weeks and kdecay = 0.0145 per week ",
    "(the paper's rebound rate tau = -0.0145 per week). The typical curve ",
    "reaches its deepest value, -6.24 percent, at week 9 and wanes ",
    "thereafter. No covariate was retained; in particular dose (5 versus ",
    "10 mg/day) had no effect. Between-study variability is exponential on ",
    "Emax and ET50, one draw per study arm, and the additive residual error ",
    "is weighted by arm size as SD / sqrt(N / 100). Suitable for simulating ",
    "study-arm mean HbA1c-change trajectories; NOT suitable for ",
    "individual-patient simulation."
  )

  reference <- paste(
    "Wang DD, Zhang C, Hu K, He SM, Zhu P, Chen X.",
    "Therapeutic effect and rebound evaluation of dapagliflozin on glycated",
    "hemoglobin (HbA1c) in type 1 diabetes mellitus patients.",
    "Front Pharmacol. 2022;13:972878. doi:10.3389/fphar.2022.972878.",
    sep = " "
  )
  vignette <- "Wang_2022_dapagliflozin_hba1c_mbma"

  units <- list(
    time = "week (duration of dapagliflozin treatment; ET50 and the rebound rate are reported in weeks)",
    dosing = "n/a (dose was not retained as a covariate; the model consumes no rxode2 dose events)",
    concentration = "percent/percent (hba1c_pctcfb is the study-arm mean PLACEBO-CORRECTED relative change from baseline in HbA1c, 100 * (HbA1c(t) - HbA1c(0)) / HbA1c(0) in the dapagliflozin arm minus the same quantity in the control arm; negative = improvement. It is a percentage OF BASELINE, not a change in HbA1c percentage points. There is no drug-concentration output. The slash satisfies checkModelConventions unit parsing.)"
  )

  population <- list(
    species = "human",
    n_subjects = 1594L,
    n_studies = 3L,
    n_arms = 5L,
    age_range = "arm-mean age 41.9-55.0 years (Wang 2022 Results 4.1)",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported; multinational trials",
    disease_state = "adults with type 1 diabetes mellitus inadequately controlled on insulin, in randomised controlled trials of adjunct dapagliflozin with a concurrent control arm",
    dose_range = "dapagliflozin 5 mg once daily (two arms) or 10 mg once daily (three arms), added to insulin",
    treatment_duration = "12-52 weeks",
    baseline_hba1c = "arm-mean baseline HbA1c 7.40-8.53 percent (Wang 2022 Results 4.1)",
    diabetes_duration = "arm-mean duration of type 1 diabetes 18.98-30 years (Wang 2022 Results 4.1)",
    baseline_insulin = "arm-mean total baseline insulin dose 44.7-63.1 IU (Wang 2022 Results 4.1)",
    trials = "Kuhadiya 2016, Dandona 2018 and Mathieu 2020",
    regions = "multinational",
    notes = "Study-arm-level MBMA: each record is one dapagliflozin arm's mean percentage change from baseline in HbA1c minus that of the same trial's control arm at one time point. n_subjects is the paper's stated total of 1,594 patients enrolled for analysis from the three trials. The per-arm data (sizes, time points, baseline values) are said to be in the paper's Supplementary Data, which is not part of the open-access deposit. Dose, and when available other arm-level characteristics (age, diabetes duration, baseline HbA1c, baseline insulin dose), were considered as covariates on Emax, ET50 and tau; none was retained and no estimate is printed."
  )

  paper_specific_compartments <- c("hba1c_pctcfb")

  ini({
    # ============================================================
    # Wang 2022 Table 1 and Equation 13:
    # E_actual = -8.08% x Time / (1.23 + Time) x exp(-0.0145 x Time).
    # Emax is negative (HbA1c falls), so it stays on the linear scale
    # with an exponential random effect (Equation 7) multiplying it.
    # ============================================================
    emax <- -8.08
    label("Theoretical maximum placebo-corrected percentage change from baseline in HbA1c before rebound; negative = improvement (%)") # Wang 2022 Table 1 'Emax, %' = -8.08; Results 4.2 and Equation 13

    let50 <- log(1.23)
    label("Treatment duration to reach half of Emax, log-transformed (week)") # Wang 2022 Table 1 'ET50, week' = 1.23; Results 4.2 and Equation 13

    # The paper's rebound rate tau multiplies the Emax curve as exp(tau * Time)
    # with tau = -0.0145 per week (Equations 3 and 13). kdecay = -tau, so
    # exp(-kdecay * Time) is the same factor with a positive, log-transformable
    # rate. Table 1 prints no random effect on tau.
    lkdecay <- log(0.0145)
    label("First-order rate of the rebound (waning) of the dapagliflozin effect, kdecay = -tau, log-transformed (1/week)") # Wang 2022 Table 1 'tau, week-1' = -0.0145; Results 4.2 and Equation 13

    # ============================================================
    # Between-study variability, EXPONENTIAL (Wang 2022 Equations 7-8).
    # The Methods offer additive (Equations 4-6) or exponential
    # (Equations 7-9) forms without naming the final one, and Table 1
    # labels the terms 'omega Emax' and 'omega ET50' without saying
    # whether they are SDs or variances. The 2.5th and 97.5th percentile
    # curves of the Figure 4 prediction-corrected VPC are reproduced only
    # by the exponential form with the printed omega as an SD (see the
    # vignette). ini() holds the variance, omega^2.
    # ============================================================
    eta_study_emax ~ 0.035721 # Wang 2022 Table 1 'omega Emax' = 0.189, an SD on the log scale; variance = 0.189^2

    eta_study_let50 ~ 0.550564 # Wang 2022 Table 1 'omega ET50' = 0.742, an SD on the log scale; variance = 0.742^2

    # ============================================================
    # Residual error. Wang 2022 Equation 3 adds eps / sqrt(N / 100) to
    # the prediction, eps ~ N(0, sigma^2), so the residual SD of an arm of
    # N patients is sigma / sqrt(N / 100) and sigma is the SD at N = 100.
    # Table 1 'epsilon' is taken as that SD, on the same scale as the
    # omegas of the same table. nlmixr2's add() takes a constant SD, so
    # the arm-size weighting is applied downstream: multiply addSd by
    # sqrt(100 / N) for an arm of N patients.
    # ============================================================
    addSd <- 0.301
    label("Additive residual SD of the placebo-corrected percentage change in HbA1c for an arm of 100 patients; scale by sqrt(100 / N) for an arm of N (%)") # Wang 2022 Table 1 'epsilon' = 0.301; weighting per Equation 3
  })

  model({
    # No ODE and no dosing: the endpoint is an algebraic function of the
    # treatment duration `time` (weeks).
    #
    # Exponential between-study effects (Wang 2022 Equations 7-8); one draw
    # per study arm.
    emaxArm <- emax * exp(eta_study_emax)
    et50 <- exp(let50 + eta_study_let50)
    kdecay <- exp(lkdecay)

    # Placebo-corrected percentage change from baseline in HbA1c
    # (Wang 2022 Equations 1-3 and 13): 0 at time 0, falling to a minimum
    # (-6.24 percent at week 9 for the typical arm) and then waning
    # towards 0 as the rebound term exp(-kdecay * time) decays.
    hba1c_pctcfb <- emaxArm * time / (et50 + time) * exp(-kdecay * time)
    hba1c_pctcfb ~ add(addSd)
  })
}
