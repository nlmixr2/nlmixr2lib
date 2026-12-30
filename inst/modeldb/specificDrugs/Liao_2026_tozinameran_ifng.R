Liao_2026_tozinameran_ifng <- function() {
  description <- "Inactivation immunodynamic model of the spike-reactive T-cell response measured as interferon-gamma (pg/mL, whole-blood cytokine release assay after S-peptide stimulation) after two-dose BNT162b2 (tozinameran, 10 ug) primary vaccination and subsequent immunity-conferring events (breakthrough SARS-CoV-2 infection, homologous booster, reinfection) in SARS-CoV-2-naive children aged 5-12 years (Liao 2026). After each event the level is produced at a rate that starts at alpha and decays first-order at gamma, and is lost first-order at beta; the two-dose primary series is one event at day 0, all later events share one set of alpha, gamma and beta, and alpha and beta of the primary event carry correlated variability. Each event is a unit bolus into the paper-specific marker compartment stim."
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
    concentration = "pg/mL"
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
    ifng = list(
      analyte = "interferon-gamma released by spike-reactive T cells (whole-blood cytokine release assay, S overlapping peptides)",
      units = "pg/mL",
      specimen = "whole blood",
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
    notes = "MARVELS cohort (110 enrolled; 16 infected between doses, 4 lost to follow-up and 20 with asymptomatic infection of unknown timing excluded). Blood sampled pre-vaccination and about 10 days, 3, 6 and 12 months after dose 1 (mean 10, 123, 217 and 392 days). Liao 2026 Table 1 and Results 'Study cohort and infection events'."
  )

  ini({
    # Supplementary Table S3, IFN-gamma column. Fixed effects are lognormal
    # (Monolix); the printed random-effect SDs are on the log scale, so the
    # eta variances below are SD^2.
    lrbase <- log(1.281); label("IFN-gamma level at primary vaccination A0 (pg/mL)") # Table S3 'Initial biomarker level' A0 = 1.281 (SE 0.0939)
    lkin_prim <- log(151.1); label("Maximum growth rate after primary vaccination alpha1 (pg/mL/day)") # Table S3 alpha1 = 151.1 (SE 32.4)
    lkin_sub <- log(7.96); label("Maximum growth rate after each later immunity-conferring event alpha2 = alpha3 = alpha4 (pg/mL/day)") # Table S3 alpha2 = alpha3 = alpha4 = 7.96 (SE 7.113)
    lkinact_prim <- log(0.873); label("Degradation rate of the growth rate after primary vaccination gamma1 (1/day)") # Table S3 gamma1 = 0.873 (SE 0.113)
    lkinact_sub <- log(0.166); label("Degradation rate of the growth rate after each later immunity-conferring event gamma2 = gamma3 = gamma4 (1/day)") # Table S3 gamma2 = gamma3 = gamma4 = 0.166 (SE 0.159)
    lkdecay_prim <- log(9.15e-3); label("Decay rate after primary vaccination beta1 (1/day)") # Table S3 beta1 = 9.15e-3 (SE 1.36e-3)
    lkdecay_sub <- log(3.79e-3); label("Decay rate after each later immunity-conferring event beta2 = beta3 = beta4 (1/day)") # Table S3 beta2 = beta3 = beta4 = 3.79e-3 (SE 6.62e-4)

    etalrbase ~ 0.178929 # Table S3 omega A0 SD 0.423 -> 0.423^2
    # Table S3 omega alpha1 SD 1.29, omega beta1 SD 1.018, corr(alpha1, beta1) 0.818:
    # cov = 0.818 * 1.29 * 1.018
    etalkin_prim + etalkdecay_prim ~ c(1.6641, 1.074214, 1.036324)
    etalkin_sub ~ 0.751689 # Table S3 omega alpha2 SD 0.867 -> 0.867^2
    etalkinact_prim ~ 0.126736 # Table S3 omega gamma1 SD 0.356 -> 0.356^2
    etalkinact_sub ~ 0.126736 # Table S3 omega gamma2 SD 0.356 -> 0.356^2
    etalkdecay_sub ~ 8.98704e-05 # Table S3 omega beta2 SD 9.48e-3 -> (9.48e-3)^2

    propSd <- 0.456; label("Proportional residual error b (fraction)") # Table S3 'Error parameter' b = 0.456
  })
  model({
    rbase <- exp(lrbase + etalrbase)
    kin_prim <- exp(lkin_prim + etalkin_prim)
    kin_sub <- exp(lkin_sub + etalkin_sub)
    kinact_prim <- exp(lkinact_prim + etalkinact_prim)
    kinact_sub <- exp(lkinact_sub + etalkinact_sub)
    kdecay_prim <- exp(lkdecay_prim + etalkdecay_prim)
    kdecay_sub <- exp(lkdecay_sub + etalkdecay_sub)

    # Event counter: stim = 1 after the primary series (phi_1 = 0), >= 2 after
    # any later event. Liao 2026 Eq. 2 with alpha_m, gamma_m, beta_m shared for
    # m >= 2; the kinetics of the most recent event apply.
    d/dt(stim) <- 0
    if (stim > 0.5) {
      tev <- tad(stim)
    } else {
      tev <- 0
    }
    kin <- kin_prim
    kinact <- kinact_prim
    kdecay <- kdecay_prim
    if (stim > 1.5) {
      kin <- kin_sub
      kinact <- kinact_sub
      kdecay <- kdecay_sub
    }
    # Liao 2026 Eq. 2: dA/dt = alpha_m * exp(-gamma_m * (t - phi_m)) - beta_m * A
    # for t > phi_m; no change before the first event.
    prod_ifng <- 0
    loss_ifng <- 0
    if (stim > 0.5) {
      prod_ifng <- kin * exp(-kinact * tev)
      loss_ifng <- kdecay
    }
    d/dt(ifng) <- prod_ifng - loss_ifng * ifng
    ifng(0) <- rbase

    ifng ~ prop(propSd)
  })
}
