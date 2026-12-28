Lv_2025_melatonin <- function() {
  description <- paste(
    "Indirect-effect turnover model with a nighttime surge function for the",
    "circadian rhythm of endogenous salivary melatonin in normal sleepers",
    "and patients with delayed sleep-wake phase disorder (DSWPD) (Lv 2025).",
    "A single melatonin state follows dR/dt = Kin * Surge(t) - Kout * R with",
    "zero-order production Kin = Kout * Baseline and first-order elimination",
    "Kout; the surge Surge(t) = 1 + AMP / (((t - T0) / WID)^N + 1) raises",
    "production around the night-time peak time T0 (reused as the acrophase",
    "parameter), with amplitude AMP, half-width WID and a fixed even slope",
    "exponent N = 12. Disease status enters as an exponential categorical",
    "covariate on T0 (DSWPD peak time delayed) and on Baseline (DSWPD",
    "baseline lower). Model time zero is 07:00 clock time, so the normal",
    "typical peak T0 = 16.98 h is 23:59."
  )
  reference <- paste(
    "Lv Z, Zhang Z, Wang L, Zhou S, Sun J, Wang X, Shao F. Indirect Effect",
    "Model with Surge Function for Describing Melatonin Circadian Rhythm:",
    "Quantitative Comparison and Application between Normal Sleepers and",
    "Patients with Delayed Sleep-Wake Phase Disorder. Neuroendocrinology.",
    "2025. doi:10.1159/000546125. PMID 40288357.",
    sep = " "
  )
  vignette <- "Lv_2025_melatonin"
  units <- list(
    time = "h (time zero = 07:00 clock time)",
    dosing = "n/a (endogenous rhythm; no dosing)",
    concentration = "pg/mL"
  )

  compartmentData <- list(
    melatonin = list(
      analyte = "melatonin",
      units = "pg/mL",
      specimen = "saliva",
      verified = TRUE
    )
  )

  covariateData <- list(
    DIS_DELAYED_SLEEP_WAKE_PHASE = list(
      description = "Delayed sleep-wake phase disorder (DSWPD) patient indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal sleeper)",
      notes = paste(
        "Time-fixed per subject. 1 = DSWPD patient, 0 = normal sleeper",
        "(reference). Lv 2025 included disease status as a categorical",
        "covariate on T0 and Baseline."
      ),
      source_name = "disease status (DSWPD vs normal sleeper)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 36L,
    n_studies = 2L,
    age_range = "normal sleepers 33.6 +/- 11.22 years; DSWPD patients 21.73 +/- 4.98 years (mean +/- SD)",
    weight_range = "normal sleepers 66.43 +/- 7.07 kg; DSWPD patients not reported",
    sex_female_pct = 38.9,
    disease_state = paste(
      "10 normal sleepers (NCT06467851) and 26 DSWPD patients (digitised",
      "from Micic et al. individual profiles); no melatonin-affecting",
      "medication or phototherapy; dim-light salivary sampling."
    ),
    regions = "China (normal sleepers); DSWPD profiles from Micic et al.",
    notes = paste(
      "1,740 salivary melatonin concentrations (180 from 10 normal sleepers,",
      "1,560 from 26 DSWPD patients). Phoenix NLME 8.3.5, FOCE-ELS. Samples",
      "collected hourly 16:00-07:00 and 2-hourly 07:00-11:00 in dim light.",
      "Racial variation was not incorporated (Titone et al. found no",
      "significant racial differences). An external set (3 normal sleepers",
      "from Burgess et al.; 3 DSWPD patients from Burgess et al.) was used",
      "for Bayesian application, not for estimation."
    )
  )

  ini({
    # ---------------------------------------------------------------------
    # Structural model, normal-sleeper reference typical values (Table 2).
    # Indirect-effect turnover with a nighttime surge (Eqs 2-4):
    #   dR/dt = Kin * Surge(t) - Kout * R,  Kin = Kout * Baseline,
    #   Surge(t) = 1 + AMP / (((t - T0) / WID)^N + 1).
    # Time zero is 07:00 clock time: the printed tv T0 = 23:59 is 16.98 h
    # after 07:00. This origin is pinned by three independent numeric checks
    # (Table 2 95% CI 22:37-01:22 = 16.98 h +/- RSE 4.13% * 1.96; the Table 3
    # simulated T0 SDs under omega^2 = 0.01; and the Table 4 Bayesian DLMO
    # times); see the vignette source trace.
    # ---------------------------------------------------------------------
    lsurge_amp <- log(7.95); label("Surge peak amplitude AMP (unitless)") # Table 2: tv AMP = 7.95 (RSE 15.47%)
    ltacro <- log(16.9833); label("Night-time melatonin peak time T0, hours after 07:00; 16.98 h = 23:59 (h)") # Table 2: tv T0 = 23:59 (RSE 4.13%), 95% CI 22:37-01:22; t = 0 at 07:00
    lsurge_width <- log(4.12); label("Surge peak half-width WID (h)") # Table 2: tv WID = 4.12 (RSE 5.78%)
    lkout <- log(1.23); label("Melatonin first-order elimination rate constant Kout (1/h)") # Table 2: tv Kout = 1.23 /h (RSE 21.82%)
    lrbase <- log(3.21); label("Baseline (daytime) melatonin concentration (pg/mL)") # Table 2: tv Baseline = 3.21 pg/mL (RSE 23.27%)
    surge_shape <- fixed(12); label("Surge-function slope exponent N, even integer (unitless)") # Discussion: N = 12 gave the optimal fit

    # ---------------------------------------------------------------------
    # Disease-status (DSWPD) categorical covariate effects, exponential
    # form P = tvP * exp(beta * DIS_DELAYED_SLEEP_WAKE_PHASE), normal
    # sleepers as reference (0). Table 2 omits both coefficients and never
    # prints the covariate equation; they are back-solved from the Table 3
    # Monte Carlo summary (normal vs DSWPD) and cross-checked against the
    # text and Figs 3/5 (see vignette Errata). An author query is logged.
    #   T0:       beta = log(21.03 / 16.98) = +0.2136 -> DSWPD T0 ~ 04:02,
    #             a +4.05 h delay matching the text's 'approximately 4.06 h'.
    #   Baseline: beta = log(1.14 / 3.58) = -1.144  (Table 3 means; the
    #             log-normal inflation cancels in the ratio), so the DSWPD
    #             typical Baseline is 3.21 * exp(-1.144) = 1.02 pg/mL.
    # ---------------------------------------------------------------------
    cov_dis_delayed_sleep_wake_phase_tacro <- 0.2136; label("Exponential effect of DSWPD on peak time T0 (unitless)") # Back-solved from Table 3 (04:02 vs 23:59); text 'approximately 4.06 h' delay
    cov_dis_delayed_sleep_wake_phase_rbase <- -1.144; label("Exponential effect of DSWPD on baseline melatonin (unitless)") # Back-solved from Table 3 means (1.14 vs 3.58 pg/mL)

    # ---------------------------------------------------------------------
    # Exponential interindividual variability (Eq 5), diagonal Omega.
    # Table 2 reports the five diagonal variances. The graphical covariance
    # among AMP, Baseline and WID was retained in the fit (-2LL -17) but the
    # three off-diagonal covariances are not printed and cannot be uniquely
    # recovered, so they are set to zero (diagonal Omega); see Errata.
    # ---------------------------------------------------------------------
    etaltacro ~ 0.01 # Table 2: omega^2 T0 = 0.01 (RSE 19.95%)
    etalkout ~ 1.01 # Table 2: omega^2 Kout = 1.01 (RSE 33.02%)
    etalsurge_amp ~ 0.85 # Table 2: omega^2 AMP = 0.85 (RSE 26.67%)
    etalrbase ~ 0.21 # Table 2: omega^2 Baseline = 0.21 (RSE 53.38%)
    etalsurge_width ~ 0.06 # Table 2: omega^2 WID = 0.06 (RSE 72.33%)

    # ---------------------------------------------------------------------
    # Residual error: proportional (Phoenix 'Stev0', a multiplicative SD).
    # ---------------------------------------------------------------------
    propSd <- 0.21; label("Proportional residual error on melatonin (fraction)") # Table 2: Stev0 = 0.21 (RSE 6.72%)
  })

  model({
    # Individual parameters (exponential IIV; DSWPD covariate on T0 and
    # Baseline enters on the log scale as an additive beta * DIS term).
    surge_amp <- exp(lsurge_amp + etalsurge_amp)
    tacro <- exp(
      ltacro + etaltacro +
        cov_dis_delayed_sleep_wake_phase_tacro * DIS_DELAYED_SLEEP_WAKE_PHASE
    )
    surge_width <- exp(lsurge_width + etalsurge_width)
    kout <- exp(lkout + etalkout)
    baseline <- exp(
      lrbase + etalrbase +
        cov_dis_delayed_sleep_wake_phase_rbase * DIS_DELAYED_SLEEP_WAKE_PHASE
    )

    # Zero-order production tuned so that, with the surge off (Surge = 1),
    # the steady-state melatonin equals Baseline (Eq 4).
    kin <- kout * baseline

    # Surge function (Eqs 2-3). The paper evaluates a single night-time peak
    # at tacro (16.98 h after 07:00). Before tacro - 12 h the literal
    # distance is used (no surge the night before); from tacro - 12 h on the
    # distance is wrapped into [-12, 12) h so the surge recurs every night.
    # The two forms agree over the whole sampled window and the wrap is
    # continuous because the slope exponent N is even.
    tsurge <- t - tacro
    if (tsurge >= -12) {
      tsurge <- tsurge - 24 * floor((tsurge + 12) / 24)
    }
    surge <- 1 + surge_amp / ((abs(tsurge) / surge_width)^surge_shape + 1)

    d/dt(melatonin) <- kin * surge - kout * melatonin
    melatonin(0) <- baseline

    melatonin ~ prop(propSd)
  })
}
