Liao_2026_tozinameran_mbc <- function() {
  description <- "Inactivation immunodynamic model of spike-specific (S+) memory B cells (% of total B cells, flow cytometry) after two-dose BNT162b2 (tozinameran, 10 ug) primary vaccination in SARS-CoV-2-naive children aged 5-12 years (Liao 2026). After the primary series (one event at day 0) the level is produced at a rate that starts at alpha1 and decays first-order at gamma1, and is lost first-order at beta1. Later breakthrough infections and boosters do not change the memory B-cell kinetics (the authors assumed no event-driven increase after the primary series), so the model reads only the time since the first event; event records into the paper-specific marker compartment stim after the first are ignored."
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
    concentration = "% of total B cells"
  )
  dosing <- "stim"

  # `stim` marks immunity-conferring events; this model uses only
  # tafd(stim), the time since the primary series.
  paper_specific_compartments <- "stim"

  compartmentData <- list(
    stim = list(
      analyte = "immunity-conferring event counter (primary vaccination, breakthrough infection, booster, reinfection)",
      units = "events",
      specimen = "not applicable",
      verified = TRUE
    ),
    bcell_memory = list(
      analyte = "spike-specific (S+) memory B cells as a percentage of total B cells (flow cytometry of PBMCs)",
      units = "% of total B cells",
      specimen = "blood cell",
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
    # Supplementary Table S3, S+ MBCs (%) column. Fixed effects are lognormal
    # (Monolix); the printed random-effect SDs are on the log scale, so the
    # eta variances below are SD^2. Only the primary-event parameters exist
    # for this biomarker (Table S3 prints '--' for alpha2, gamma2, beta2).
    lrbase <- log(0.0216); label("S+ memory B cells at primary vaccination A0, percent of total B cells (%)") # Table S3 'Initial biomarker level' A0 = 0.0216 (SE 3.26e-3)
    lkin_prim <- log(4.71e-4); label("Maximum growth rate after primary vaccination alpha1, percent of total B cells per day (%/day)") # Table S3 alpha1 = 4.71e-4 (SE 1.11e-4)
    lkinact_prim <- log(5.68e-3); label("Degradation rate of the growth rate after primary vaccination gamma1 (1/day)") # Table S3 gamma1 = 5.68e-3 (SE 3.68e-3)
    lkdecay_prim <- log(1.07e-3); label("Decay rate after primary vaccination beta1 (1/day)") # Table S3 beta1 = 1.07e-3 (SE 5.91e-4)

    etalrbase ~ 1.2321 # Table S3 omega A0 SD 1.11 -> 1.11^2
    etalkin_prim ~ 0.206116 # Table S3 omega alpha1 SD 0.454 -> 0.454^2
    etalkinact_prim ~ 0.046656 # Table S3 omega gamma1 SD 0.216 -> 0.216^2
    etalkdecay_prim ~ 0.094864 # Table S3 omega beta1 SD 0.308 -> 0.308^2

    propSd <- 0.481; label("Proportional residual error b (fraction)") # Table S3 'Error parameter' b = 0.481
  })
  model({
    rbase <- exp(lrbase + etalrbase)
    kin_prim <- exp(lkin_prim + etalkin_prim)
    kinact_prim <- exp(lkinact_prim + etalkinact_prim)
    kdecay_prim <- exp(lkdecay_prim + etalkdecay_prim)

    # Liao 2026 Eq. 2 for the primary event only (phi_1 = 0):
    # dA/dt = alpha1 * exp(-gamma1 * t) - beta1 * A; no change before it.
    d/dt(stim) <- 0
    prod_bcell_memory <- 0
    loss_bcell_memory <- 0
    if (stim > 0.5) {
      tprim <- tafd(stim)
      prod_bcell_memory <- kin_prim * exp(-kinact_prim * tprim)
      loss_bcell_memory <- kdecay_prim
    }
    d/dt(bcell_memory) <- prod_bcell_memory - loss_bcell_memory * bcell_memory
    bcell_memory(0) <- rbase

    bcell_memory ~ prop(propSd)
  })
}
