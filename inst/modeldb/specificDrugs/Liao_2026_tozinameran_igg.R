Liao_2026_tozinameran_igg <- function() {
  description <- "Exponential immunodynamic model of anti-spike IgG (ELISA, U/mL) after two-dose BNT162b2 (tozinameran, 10 ug) primary vaccination and subsequent immunity-conferring events (breakthrough SARS-CoV-2 infection, homologous booster, reinfection) in SARS-CoV-2-naive children aged 5-12 years (Liao 2026). After each event the level grows first-order for a shared time-to-peak and then decays first-order; the two-dose primary series is one event at day 0 and all later events share one growth rate and one decay rate. Each event is a unit bolus into the paper-specific marker compartment stim."
  reference <- paste(
    "Liao Y, Chua HK, Law BK, et al. Mechanisms underlying immunodynamics of",
    "layered defenses elicited by mRNA vaccination in children.",
    "BMC Med. 2026;24:324. doi:10.1186/s12916-026-04852-6.",
    sep = " "
  )
  vignette <- "Liao_2026_tozinameran"
  units <- list(
    time = "day",
    dosing = "event (unit marker bolus per immunity-conferring event)",
    concentration = "U/mL"
  )
  dosing <- "stim"

  # `stim` counts immunity-conferring events. Its value (1 after the primary
  # series, 2 or more after any later event) selects the event-specific
  # kinetics and tad(stim) is the time since the most recent event.
  paper_specific_compartments <- "stim"

  compartmentData <- list(
    stim = list(
      analyte = "immunity-conferring event counter (primary vaccination, breakthrough infection, booster, reinfection)",
      units = "events",
      specimen = "not applicable",
      verified = TRUE
    ),
    igg = list(
      analyte = "anti-SARS-CoV-2 spike IgG (full-length trimeric S protein ELISA)",
      units = "U/mL",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested as a fixed effect on the decay rates and not retained (no improvement in AIC / BICc); Liao 2026 Methods 'Sensitivity analyses for immunodynamic models' and Supplementary Table S4."
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Tested as a fixed effect on the decay rates and not retained (no improvement in AIC / BICc); Liao 2026 Methods 'Sex as a biological variable' and Supplementary Table S4."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 70L,
    n_studies = 1L,
    age_range = "5-12 years (median 8.0, IQR 7.0-10.0)",
    weight_range = "Median 26.28 kg (IQR 23.53-37.76)",
    sex_female_pct = 65.7,
    race_ethnicity = c(Chinese = 77.1, Malay = 7.1, Indian = 4.3, Eurasian = 2.9, Other = 8.6),
    disease_state = "Healthy SARS-CoV-2-naive children; 55 (78.6%) had a symptomatic breakthrough infection and 35 (50.0%) received a booster during follow-up",
    dose_range = "BNT162b2 (tozinameran) 10 ug x 2 doses 21 days apart; optional homologous 10 ug booster at least 5 months after dose 2",
    regions = "Singapore",
    notes = "MARVELS cohort (110 enrolled; 16 infected between doses, 4 lost to follow-up and 20 with asymptomatic infection of unknown timing excluded). Blood sampled pre-vaccination and about 10 days, 3, 6 and 12 months after dose 1 (mean 10, 123, 217 and 392 days). Liao 2026 Table 1 and Results 'Study cohort and infection events'. Anti-S IgG above the 500 U/mL upper limit of quantification (19 samples) was set to 5000 U/mL for fitting (Supplementary Methods)."
  )

  ini({
    # Supplementary Table S2, anti-S IgG column. Fixed effects are lognormal
    # (Monolix); the printed random-effect SDs are on the log scale, so the
    # eta variances below are SD^2.
    lrbase <- log(0.670); label("Anti-S IgG level at primary vaccination A0 (U/mL)") # Table S2 'Initial biomarker level' A0 = 0.670 (SE 0.0553)
    lkgrow_prim <- log(0.128); label("Growth rate after primary vaccination k1a (1/day)") # Table S2 k1a = 0.128 (SE 6.61e-3)
    lkdecay_prim <- log(1.75e-3); label("Decay rate after primary vaccination k1b (1/day)") # Table S2 k1b = 1.75e-3 (SE 2.51e-3)
    lkgrow_sub <- log(0.0782); label("Growth rate after each later immunity-conferring event k2a = k3a = k4a (1/day)") # Table S2 k2a = k3a = k4a = 0.0782 (SE 8.99e-3)
    lkdecay_sub <- log(5.87e-3); label("Decay rate after each later immunity-conferring event k2b = k3b = k4b (1/day)") # Table S2 k2b = k3b = k4b = 5.87e-3 (SE 9.57e-4)
    ltpeak_rise <- log(30.7); label("Duration of the rising phase (time to peak) after each event tau (day)") # Table S2 tau = 30.7 (SE 1.30)

    etalrbase ~ 0.274576 # Table S2 omega A0 SD 0.524 -> 0.524^2
    etalkgrow_prim ~ 0.020736 # Table S2 omega k1a SD 0.144 -> 0.144^2
    etalkdecay_prim ~ 0.850084 # Table S2 omega k1b SD 0.922 -> 0.922^2
    etalkgrow_sub ~ 0.032041 # Table S2 omega k2a SD 0.179 -> 0.179^2
    etalkdecay_sub ~ 0.311364 # Table S2 omega k2b SD 0.558 -> 0.558^2
    etaltpeak_rise ~ 0.00769129 # Table S2 omega tau SD 0.0877 -> 0.0877^2

    propSd <- 0.503; label("Proportional residual error b (fraction)") # Table S2 'Error parameter' b = 0.503
  })
  model({
    rbase <- exp(lrbase + etalrbase)
    kgrow_prim <- exp(lkgrow_prim + etalkgrow_prim)
    kdecay_prim <- exp(lkdecay_prim + etalkdecay_prim)
    kgrow_sub <- exp(lkgrow_sub + etalkgrow_sub)
    kdecay_sub <- exp(lkdecay_sub + etalkdecay_sub)
    tpeak_rise <- exp(ltpeak_rise + etaltpeak_rise)

    # Event counter: stim = 1 after the primary series (phi_1 = 0), >= 2 after
    # any later event. Liao 2026 Eq. 1 with k_ma, k_mb shared for m >= 2.
    d/dt(stim) <- 0
    if (stim > 0.5) {
      tev <- tad(stim)
    } else {
      tev <- 0
    }
    kgrow <- kgrow_prim
    kdecay <- kdecay_prim
    if (stim > 1.5) {
      kgrow <- kgrow_sub
      kdecay <- kdecay_sub
    }
    # Liao 2026 Eq. 1: rise at k_ma for phi_m < t <= phi_m + tau, then decay
    # at k_mb; no change before the first event.
    rate_igg <- 0
    if (stim > 0.5) {
      if (tev <= tpeak_rise) {
        rate_igg <- kgrow
      } else {
        rate_igg <- -kdecay
      }
    }
    d/dt(igg) <- rate_igg * igg
    igg(0) <- rbase

    igg ~ prop(propSd)
  })
}
