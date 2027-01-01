Gibiansky_2021_igg_turnover_qsp <- function() {
  description <- "QSP. Two-compartment IgG turnover model with FcRn-mediated recycling, calibrated to IgG suppression and FcRn receptor occupancy following an anti-FcRn monoclonal antibody (M281) in healthy adults"
  reference <- "Gibiansky L, Gibiansky E. Calibration of an IgG turnover model using data from administration of monoclonal antibodies targeting FcRn receptor. PAGE 29 (2021) Abstr 9945 [www.page-meeting.org/?abstract=9945]."
  vignette <- "Gibiansky_2021_igg_turnover_qsp"
  units <- list(
    time = "day",
    dosing = "umol",
    concentration = "umol/L"
  )
  # No IgG doses are given: the endogenous IgG pool is held at its baseline and
  # suppressed through the time-varying covariate FCRN_UNBOUND_FRAC (the fraction
  # of FcRn receptors not occupied by the anti-FcRn mAb). The mAb PK / receptor
  # occupancy model that generates that trajectory is not part of this model.
  dosing <- "central"

  covariateData <- list(
    FCRN_UNBOUND_FRAC = list(
      description = "Fraction of FcRn receptors not occupied (unbound) by the anti-FcRn mAb; 1 = fully unoccupied (baseline, full recycling), 0 = complete blockade (no recycling)",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying PD-driver input, 0-1. Scales FcRn-mediated recycling. Gibiansky 2021 Methods: recycling proportional to the fraction of unoccupied receptors; the occupancy trajectory was digitized from Ling 2019 (M281 receptor-occupancy figures). default_value = 1 (no anti-FcRn mAb present => full recycling).",
      default_value = 1,
      source_name = "Ffree"
    )
  )

  # Both ODE states hold IgG AMOUNTS (umol); the observed quantity is the central
  # IgG concentration central/vc. Gibiansky 2021 Eq. (2): A1, A2 are IgG amounts in
  # central and peripheral compartments.
  compartmentData <- list(
    central = list(analyte = "Immunoglobulin G", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "Immunoglobulin G", units = "umol", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "not reported (healthy adults)",
    disease_state = "Healthy volunteers",
    dose_range = "(no IgG doses; endogenous IgG at baseline, suppressed via FcRn blockade)",
    notes = "No new subjects were studied. IgG concentrations and FcRn receptor occupancy were digitized from the M281 (anti-FcRn mAb) first-in-human study of Ling et al. 2019 (Clin Pharmacol Ther 105:1031-1039; single and multiple ascending doses) and used to re-calibrate the IgG turnover model. V1, V2, and Q were fixed to typical IgG values; CL, R = Vmax/KM, and KM were estimated."
  )

  paper_specific_parameters <- c("lr_fcrn")

  ini({
    # Gibiansky 2021 Results. Estimated with high precision (RSE < 7%).
    lcl <- log(0.575)
    label("IgG clearance in absence of FcRn recycling, CL (L/day)") # Results: 'CL=0.575 L/day' (RSE<7%)
    # R = Vmax/KM, the maximal first-order recycling rate ratio; estimated (RSE<7%).
    # Vmax itself was never printed; it is derived as vmax = r_fcrn * km in model().
    lr_fcrn <- log(0.176)
    label("Maximal first-order FcRn recycling rate ratio R = Vmax/KM (1/day)") # Results: 'R=Vmax/KM=0.176 1/day' (RSE<7%)
    # KM estimated with high uncertainty (RSE 65%).
    lkm <- log(1220)
    label("Michaelis-Menten constant for FcRn recycling, KM (umol/L)") # Results: 'KM=1220 umol/L' (RSE=65%)

    # Fixed to typical IgG values (Gibiansky 2021 Results: 'Fixing V1, V2, and Q to
    # the typical values for IgG (V1=V2=3 L, Q=0.38 L/day)').
    lvc <- fixed(log(3))
    label("Central volume V1 (L)") # Results: 'V1=3 L' fixed
    lvp <- fixed(log(3))
    label("Peripheral volume V2 (L)") # Results: 'V2=3 L' fixed
    lq <- fixed(log(0.38))
    label("Inter-compartment clearance Q (L/day)") # Results: 'Q=0.38 L/day' fixed

    # Baseline (typical) IgG concentration, fixed; sets the initial condition and
    # balances the zero-order production so the system rests at baseline when
    # FCRN_UNBOUND_FRAC = 1.
    lrbase <- fixed(log(80))
    label("Baseline (typical) IgG concentration IgG0 (umol/L)") # Results: 'typical IgG concentration of IgG0=80 umol/L' fixed

    # IIV not reported in the abstract or poster; held at zero (see Errata). The
    # model was calibrated to digitized typical IgG / occupancy profiles.
    etalcl ~ fixed(0) # Gibiansky 2021 reports no IIV
    etalr_fcrn ~ fixed(0) # Gibiansky 2021 reports no IIV
    etalkm ~ fixed(0) # Gibiansky 2021 reports no IIV

    propSd <- 0.123
    label("Proportional residual error (fraction)") # Results/poster: 'Coefficient of variation of the proportional residual error was 12.3%'
  })
  model({
    f_fcrn_unbound <- FCRN_UNBOUND_FRAC

    cl <- exp(lcl + etalcl)
    r_fcrn <- exp(lr_fcrn + etalr_fcrn)
    km <- exp(lkm + etalkm)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    igg0 <- exp(lrbase)

    # Vmax recovered from the estimated ratio R and KM (umol/(L*day)).
    vmax <- r_fcrn * km

    k10 <- cl / vc
    k12 <- q / vc # k12 = Q/V1
    k21 <- q / vp # k21 = Q/V2 (abstract; poster writes Q/V1, equal since V1=V2)

    # Zero-order IgG production balancing the baseline (FcRn recycling evaluated at
    # IgG0, i.e. Ffree = 1): Gibiansky 2021 Eq. (2) I01, I02.
    i01 <- (k10 - vmax / (km + igg0)) * igg0 * vc
    i02 <- (k10 - vmax / (km + igg0)) * igg0 * vp

    # Gibiansky 2021 Eq. (2): IgG synthesis, non-specific elimination, and
    # FcRn recycling (scaled by the unoccupied-receptor fraction) in BOTH
    # compartments.
    d/dt(central) <- i01 - (k10 - f_fcrn_unbound * vmax / (km + central / vc)) * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- i02 - (k10 - f_fcrn_unbound * vmax / (km + peripheral1 / vp)) * peripheral1 + k12 * central - k21 * peripheral1
    central(0) <- igg0 * vc
    peripheral1(0) <- igg0 * vp

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
