Wang_2018_alzheimer_progression <- function() {
  description <- paste(
    "Semiparametric cognitive disease-progression model (no drug input) for",
    "autosomal-dominant Alzheimer's disease (ADAD), fit by Wang et al. (2018)",
    "to 225 mutation carriers in the Dominantly Inherited Alzheimer Network",
    "(DIAN) observational study. The DIAN cognitive composite z-score (mean of",
    "four standardised tests; mean 0 and SD about 1 in the healthy state) is",
    "modelled on the estimated-years-from-symptom-onset (EYO) axis, which is",
    "the model time, as a subject-level healthy-state intercept plus a",
    "monotonically decreasing piecewise-linear decline f() with knots at each",
    "integer EYO from -15 to +15 (0 before EYO -15, flat after EYO +15). A",
    "subject-level shift of the EYO axis captures the uncertainty in the",
    "estimated age of onset. A proportional treatment effect, the cognitive",
    "progression ratio CPR = exp(theta), scales the rate of decline after",
    "treatment starts at EYO T_ENTRY in treated subjects (TRT = 1); CPR is not",
    "estimated in the paper and defaults to 1 (natural history), to be set by",
    "the user for trial simulation (for example 0.7 or 0.3 as in Figure 1)."
  )
  reference <- paste(
    "Wang G, Berry S, Xiong C, Hassenstab J, Quintana M, McDade EM, Delmar P,",
    "Vestrucci M, Sethuraman G, Bateman RJ; for the Dominantly Inherited",
    "Alzheimer Network Trials Unit.",
    "A novel cognitive disease progression model for clinical trials in",
    "autosomal-dominant Alzheimer's disease.",
    "Stat Med. 2018;37(21):3047-3055.",
    "doi:10.1002/sim.7811.",
    sep = " "
  )
  vignette <- "Wang_2018_alzheimer_progression"
  units <- list(
    time = "year",
    dosing = "(none; disease-progression model with no drug input)",
    concentration = "(cognitive composite z-score, unitless)"
  )

  covariateData <- list(
    TRT = list(
      description = "Treatment-arm indicator: 1 = experimental treatment, 0 = natural history or placebo.",
      units = "(binary)",
      type = "categorical",
      reference_category = "0 (natural history / placebo; CPR = 1).",
      notes = "Gates the proportional treatment effect: cpr applies to the post-T_ENTRY decline only when TRT = 1, so placebo and natural-history subjects follow f() with CPR = 1 (Section 2.6; Section 2.7 'a treatment CPR value (1 for placebo, and different values of CPR for the experimental treatment)'). Time-fixed per subject.",
      source_name = "(treatment arm; no column name given in the paper)"
    ),
    T_ENTRY = list(
      description = "Treatment start time T_i on the EYO axis (the model time), i.e. the subject's EYO at the start of the experimental treatment (trial entry).",
      units = "year",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per subject. Section 2.6: 'if a treatment is provided to subject i at time T_i, measured on the time scale of EYO'. For EYO <= T_ENTRY the decline is f(EYO + delta_i); after it the decline from f(T_ENTRY + delta_i) onwards is multiplied by CPR. The comparison EYO > T_ENTRY is made on the unshifted EYO axis, as printed. Ignored when TRT = 0.",
      source_name = "T_i"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 225L,
    n_studies = 1L,
    age_range = "not reported in this paper (ADAD mutation carriers; age of onset typically 30-50 years, Introduction)",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    race_ethnicity = NULL,
    disease_state = "Autosomal-dominant Alzheimer's disease: confirmed carriers of a causal APP, PSEN1 or PSEN2 mutation, asymptomatic and symptomatic, at EYO from about -15 to +15",
    dose_range = "(not applicable; natural-history disease-progression model)",
    regions = "International multisite (DIAN observational study)",
    eyo_range = "-15 to +15 years (knot range of the decline spline)",
    data_period = "DIAN quality-controlled data July 2008 to January 2015",
    notes = "Section 2.1: 225 confirmed mutation carriers from the DIAN observational study; demographics are reported in the cited DIAN publications (Bateman 2012), not in this paper. EYO = age at assessment minus the estimated age of onset for the carrier's mutation (Section 2.2)."
  )

  paper_specific_compartments <- c("cog_comp")

  paper_specific_parameters <- c(
    "dpm_alpha_m15",
    "dpm_alpha_m14",
    "dpm_alpha_m13",
    "dpm_alpha_m12",
    "dpm_alpha_m11",
    "dpm_alpha_m10",
    "dpm_alpha_m9",
    "dpm_alpha_m8",
    "dpm_alpha_m7",
    "dpm_alpha_m6",
    "dpm_alpha_m5",
    "dpm_alpha_m4",
    "dpm_alpha_m3",
    "dpm_alpha_m2",
    "dpm_alpha_m1",
    "dpm_alpha_0",
    "dpm_alpha_p1",
    "dpm_alpha_p2",
    "dpm_alpha_p3",
    "dpm_alpha_p4",
    "dpm_alpha_p5",
    "dpm_alpha_p6",
    "dpm_alpha_p7",
    "dpm_alpha_p8",
    "dpm_alpha_p9",
    "dpm_alpha_p10",
    "dpm_alpha_p11",
    "dpm_alpha_p12",
    "dpm_alpha_p13",
    "dpm_alpha_p14",
    "dpm_alpha_p15",
    "dpm_gamma",
    "dpm_delta",
    "lratio_cognitive_progression"
  )

  ini({
    # Table 1: posterior mean (SD) of the mean cognitive decline alpha_EYO at
    # each integer EYO, from the monotone model fit to the DIAN observational
    # data (Section 2.5).
    dpm_alpha_m15 <- fixed(0); label("Mean decline of the cognitive composite from the healthy state at EYO -15; anchored at 0 for identifiability; z-score units (unitless)") # Table 1 EYO -15: 0 (0); Section 2.4 'we assume that the mean cognitive score at EYO -15 ... is 0'
    dpm_alpha_m14 <- -0.07; label("Mean decline of the cognitive composite from the healthy state at EYO -14; z-score units (unitless)") # Table 1 EYO -14: -0.07 (posterior SD 0.06)
    dpm_alpha_m13 <- -0.14; label("Mean decline of the cognitive composite from the healthy state at EYO -13; z-score units (unitless)") # Table 1 EYO -13: -0.14 (posterior SD 0.08)
    dpm_alpha_m12 <- -0.21; label("Mean decline of the cognitive composite from the healthy state at EYO -12; z-score units (unitless)") # Table 1 EYO -12: -0.21 (posterior SD 0.09)
    dpm_alpha_m11 <- -0.27; label("Mean decline of the cognitive composite from the healthy state at EYO -11; z-score units (unitless)") # Table 1 EYO -11: -0.27 (posterior SD 0.09)
    dpm_alpha_m10 <- -0.33; label("Mean decline of the cognitive composite from the healthy state at EYO -10; z-score units (unitless)") # Table 1 EYO -10: -0.33 (posterior SD 0.10)
    dpm_alpha_m9 <- -0.39; label("Mean decline of the cognitive composite from the healthy state at EYO -9; z-score units (unitless)") # Table 1 EYO -9: -0.39 (posterior SD 0.10)
    dpm_alpha_m8 <- -0.46; label("Mean decline of the cognitive composite from the healthy state at EYO -8; z-score units (unitless)") # Table 1 EYO -8: -0.46 (posterior SD 0.11)
    dpm_alpha_m7 <- -0.53; label("Mean decline of the cognitive composite from the healthy state at EYO -7; z-score units (unitless)") # Table 1 EYO -7: -0.53 (posterior SD 0.11)
    dpm_alpha_m6 <- -0.61; label("Mean decline of the cognitive composite from the healthy state at EYO -6; z-score units (unitless)") # Table 1 EYO -6: -0.61 (posterior SD 0.12)
    dpm_alpha_m5 <- -0.68; label("Mean decline of the cognitive composite from the healthy state at EYO -5; z-score units (unitless)") # Table 1 EYO -5: -0.68 (posterior SD 0.12)
    dpm_alpha_m4 <- -0.76; label("Mean decline of the cognitive composite from the healthy state at EYO -4; z-score units (unitless)") # Table 1 EYO -4: -0.76 (posterior SD 0.12)
    dpm_alpha_m3 <- -0.83; label("Mean decline of the cognitive composite from the healthy state at EYO -3; z-score units (unitless)") # Table 1 EYO -3: -0.83 (posterior SD 0.13)
    dpm_alpha_m2 <- -0.9; label("Mean decline of the cognitive composite from the healthy state at EYO -2; z-score units (unitless)") # Table 1 EYO -2: -0.90 (posterior SD 0.13)
    dpm_alpha_m1 <- -0.98; label("Mean decline of the cognitive composite from the healthy state at EYO -1; z-score units (unitless)") # Table 1 EYO -1: -0.98 (posterior SD 0.14)
    dpm_alpha_0 <- -1.06; label("Mean decline of the cognitive composite from the healthy state at EYO 0; z-score units (unitless)") # Table 1 EYO 0: -1.06 (posterior SD 0.14)
    dpm_alpha_p1 <- -1.2; label("Mean decline of the cognitive composite from the healthy state at EYO 1; z-score units (unitless)") # Table 1 EYO 1: -1.20 (posterior SD 0.18)
    dpm_alpha_p2 <- -1.4; label("Mean decline of the cognitive composite from the healthy state at EYO 2; z-score units (unitless)") # Table 1 EYO 2: -1.40 (posterior SD 0.29)
    dpm_alpha_p3 <- -1.7; label("Mean decline of the cognitive composite from the healthy state at EYO 3; z-score units (unitless)") # Table 1 EYO 3: -1.70 (posterior SD 0.41)
    dpm_alpha_p4 <- -2.15; label("Mean decline of the cognitive composite from the healthy state at EYO 4; z-score units (unitless)") # Table 1 EYO 4: -2.15 (posterior SD 0.44)
    dpm_alpha_p5 <- -2.66; label("Mean decline of the cognitive composite from the healthy state at EYO 5; z-score units (unitless)") # Table 1 EYO 5: -2.66 (posterior SD 0.38)
    dpm_alpha_p6 <- -2.93; label("Mean decline of the cognitive composite from the healthy state at EYO 6; z-score units (unitless)") # Table 1 EYO 6: -2.93 (posterior SD 0.34)
    dpm_alpha_p7 <- -3.11; label("Mean decline of the cognitive composite from the healthy state at EYO 7; z-score units (unitless)") # Table 1 EYO 7: -3.11 (posterior SD 0.38)
    dpm_alpha_p8 <- -3.37; label("Mean decline of the cognitive composite from the healthy state at EYO 8; z-score units (unitless)") # Table 1 EYO 8: -3.37 (posterior SD 0.37)
    dpm_alpha_p9 <- -3.71; label("Mean decline of the cognitive composite from the healthy state at EYO 9; z-score units (unitless)") # Table 1 EYO 9: -3.71 (posterior SD 0.24)
    dpm_alpha_p10 <- -3.86; label("Mean decline of the cognitive composite from the healthy state at EYO 10; z-score units (unitless)") # Table 1 EYO 10: -3.86 (posterior SD 0.24)
    dpm_alpha_p11 <- -4.07; label("Mean decline of the cognitive composite from the healthy state at EYO 11; z-score units (unitless)") # Table 1 EYO 11: -4.07 (posterior SD 0.27)
    dpm_alpha_p12 <- -4.29; label("Mean decline of the cognitive composite from the healthy state at EYO 12; z-score units (unitless)") # Table 1 EYO 12: -4.29 (posterior SD 0.37); footnote a: beyond the composite minimum of -4.11, a monotone extrapolation
    dpm_alpha_p13 <- -6.1; label("Mean decline of the cognitive composite from the healthy state at EYO 13; z-score units (unitless)") # Table 1 EYO 13: -6.10 (posterior SD 0.94); footnote a: beyond the composite minimum of -4.11, a monotone extrapolation
    dpm_alpha_p14 <- -7.77; label("Mean decline of the cognitive composite from the healthy state at EYO 14; z-score units (unitless)") # Table 1 EYO 14: -7.77 (posterior SD 1.51); footnote a: beyond the composite minimum of -4.11, a monotone extrapolation
    dpm_alpha_p15 <- -9.22; label("Mean decline of the cognitive composite from the healthy state at EYO 15; z-score units (unitless)") # Table 1 EYO 15: -9.22 (posterior SD 1.73); footnote a: beyond the composite minimum of -4.11, a monotone extrapolation
    # Proportional treatment effect (Section 2.6). theta is not estimated in
    # the paper: it is the quantity a trial analysis estimates. Default
    # CPR = 1 gives the natural-history / placebo trajectory; the paper's
    # Figure 1 uses CPR = 0.7 and 0.3 and Figure 2 a range of 0.2 to 1.
    lratio_cognitive_progression <- fixed(log(1)); label("Log cognitive progression ratio theta; CPR = exp(theta) multiplies the rate of decline after treatment start (unitless)") # Section 2.6 'The value of e^theta ... is referred as the cognitive progression ratio (CPR)'; not estimated, 1 = no effect

    # Subject-level random effects (Section 2.4): gamma_i is the healthy-state
    # composite, delta_i the shift of the EYO axis for age-of-onset
    # uncertainty. Their means are 0 and their variances are fixed (they are
    # specified, not estimated: gamma_i ~ N(0, 1), delta_i ~ N(0, 2)).
    dpm_gamma <- fixed(0); label("Mean healthy-state cognitive composite gamma; z-score units (unitless)") # Section 2.4 'gamma_i ~ N(0, 1)'; Section 2.3 composite has mean zero in the healthy state
    dpm_delta <- fixed(0); label("Mean shift of the EYO axis for age-of-onset uncertainty delta (year)") # Section 2.4 'delta_i ~ N(0, 2)'

    etadpm_gamma ~ fixed(1) # Section 2.4 'gamma_i ~ N(0, 1)' (variance 1)
    etadpm_delta ~ fixed(2) # Section 2.4 'delta_i ~ N(0, 2)' (variance 2 year^2)

    addSd <- 0.333; label("Additive residual error SD of the cognitive composite (unitless)") # Section 2.5 'The posterior mean of the model standard error ... sigma, is 0.333 with a SD of 0.019'
  })

  model({
    # Individual parameters
    gamma_i <- dpm_gamma + etadpm_gamma
    delta_i <- dpm_delta + etadpm_delta
    ratio_cognitive_progression <- exp(lratio_cognitive_progression)
    cpr_i <- 1 + (ratio_cognitive_progression - 1) * TRT

    # Equation (1): f(x) is linear interpolation between the knots
    # dpm_alpha_<EYO>, 0 for x <= -15 and dpm_alpha_p15 for x > 15. Clamping
    # x to [-15, 15] and summing hat functions max(0, 1 - |x - k|) reproduces
    # the paper's floor-based form exactly. f is evaluated at the shifted EYO
    # of the observation (time + delta_i) and of the treatment start
    # (T_ENTRY + delta_i).
    x_obs <- min(max(time + delta_i, -15), 15)
    x_start <- min(max(T_ENTRY + delta_i, -15), 15)
    f_obs <-
      dpm_alpha_m15 * max(0, 1 - abs(x_obs + 15)) +
      dpm_alpha_m14 * max(0, 1 - abs(x_obs + 14)) +
      dpm_alpha_m13 * max(0, 1 - abs(x_obs + 13)) +
      dpm_alpha_m12 * max(0, 1 - abs(x_obs + 12)) +
      dpm_alpha_m11 * max(0, 1 - abs(x_obs + 11)) +
      dpm_alpha_m10 * max(0, 1 - abs(x_obs + 10)) +
      dpm_alpha_m9 * max(0, 1 - abs(x_obs + 9)) +
      dpm_alpha_m8 * max(0, 1 - abs(x_obs + 8)) +
      dpm_alpha_m7 * max(0, 1 - abs(x_obs + 7)) +
      dpm_alpha_m6 * max(0, 1 - abs(x_obs + 6)) +
      dpm_alpha_m5 * max(0, 1 - abs(x_obs + 5)) +
      dpm_alpha_m4 * max(0, 1 - abs(x_obs + 4)) +
      dpm_alpha_m3 * max(0, 1 - abs(x_obs + 3)) +
      dpm_alpha_m2 * max(0, 1 - abs(x_obs + 2)) +
      dpm_alpha_m1 * max(0, 1 - abs(x_obs + 1)) +
      dpm_alpha_0 * max(0, 1 - abs(x_obs)) +
      dpm_alpha_p1 * max(0, 1 - abs(x_obs - 1)) +
      dpm_alpha_p2 * max(0, 1 - abs(x_obs - 2)) +
      dpm_alpha_p3 * max(0, 1 - abs(x_obs - 3)) +
      dpm_alpha_p4 * max(0, 1 - abs(x_obs - 4)) +
      dpm_alpha_p5 * max(0, 1 - abs(x_obs - 5)) +
      dpm_alpha_p6 * max(0, 1 - abs(x_obs - 6)) +
      dpm_alpha_p7 * max(0, 1 - abs(x_obs - 7)) +
      dpm_alpha_p8 * max(0, 1 - abs(x_obs - 8)) +
      dpm_alpha_p9 * max(0, 1 - abs(x_obs - 9)) +
      dpm_alpha_p10 * max(0, 1 - abs(x_obs - 10)) +
      dpm_alpha_p11 * max(0, 1 - abs(x_obs - 11)) +
      dpm_alpha_p12 * max(0, 1 - abs(x_obs - 12)) +
      dpm_alpha_p13 * max(0, 1 - abs(x_obs - 13)) +
      dpm_alpha_p14 * max(0, 1 - abs(x_obs - 14)) +
      dpm_alpha_p15 * max(0, 1 - abs(x_obs - 15))
    f_start <-
      dpm_alpha_m15 * max(0, 1 - abs(x_start + 15)) +
      dpm_alpha_m14 * max(0, 1 - abs(x_start + 14)) +
      dpm_alpha_m13 * max(0, 1 - abs(x_start + 13)) +
      dpm_alpha_m12 * max(0, 1 - abs(x_start + 12)) +
      dpm_alpha_m11 * max(0, 1 - abs(x_start + 11)) +
      dpm_alpha_m10 * max(0, 1 - abs(x_start + 10)) +
      dpm_alpha_m9 * max(0, 1 - abs(x_start + 9)) +
      dpm_alpha_m8 * max(0, 1 - abs(x_start + 8)) +
      dpm_alpha_m7 * max(0, 1 - abs(x_start + 7)) +
      dpm_alpha_m6 * max(0, 1 - abs(x_start + 6)) +
      dpm_alpha_m5 * max(0, 1 - abs(x_start + 5)) +
      dpm_alpha_m4 * max(0, 1 - abs(x_start + 4)) +
      dpm_alpha_m3 * max(0, 1 - abs(x_start + 3)) +
      dpm_alpha_m2 * max(0, 1 - abs(x_start + 2)) +
      dpm_alpha_m1 * max(0, 1 - abs(x_start + 1)) +
      dpm_alpha_0 * max(0, 1 - abs(x_start)) +
      dpm_alpha_p1 * max(0, 1 - abs(x_start - 1)) +
      dpm_alpha_p2 * max(0, 1 - abs(x_start - 2)) +
      dpm_alpha_p3 * max(0, 1 - abs(x_start - 3)) +
      dpm_alpha_p4 * max(0, 1 - abs(x_start - 4)) +
      dpm_alpha_p5 * max(0, 1 - abs(x_start - 5)) +
      dpm_alpha_p6 * max(0, 1 - abs(x_start - 6)) +
      dpm_alpha_p7 * max(0, 1 - abs(x_start - 7)) +
      dpm_alpha_p8 * max(0, 1 - abs(x_start - 8)) +
      dpm_alpha_p9 * max(0, 1 - abs(x_start - 9)) +
      dpm_alpha_p10 * max(0, 1 - abs(x_start - 10)) +
      dpm_alpha_p11 * max(0, 1 - abs(x_start - 11)) +
      dpm_alpha_p12 * max(0, 1 - abs(x_start - 12)) +
      dpm_alpha_p13 * max(0, 1 - abs(x_start - 13)) +
      dpm_alpha_p14 * max(0, 1 - abs(x_start - 14)) +
      dpm_alpha_p15 * max(0, 1 - abs(x_start - 15))

    # Section 2.6: g = f(EYO + delta) up to T_ENTRY; afterwards
    # g = f(T_ENTRY + delta) + CPR * (f(EYO + delta) - f(T_ENTRY + delta)).
    on_trt <- time > T_ENTRY
    decline <- f_obs + on_trt * (cpr_i - 1) * (f_obs - f_start)

    cog_comp <- gamma_i + decline
    cog_comp ~ add(addSd)
  })
}
