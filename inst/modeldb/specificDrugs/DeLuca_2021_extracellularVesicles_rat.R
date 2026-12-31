DeLuca_2021_extracellularVesicles_rat <- function() {
  description <- "Preclinical (rat). Three-compartment population PK model for cell-culture-derived small extracellular vesicles (sEVs) labelled with an internalized cel-miR-39 tracer oligonucleotide and given as a single intravenous bolus to conscious Sprague-Dawley rats (De Luca 2021), with linear elimination from the central compartment, proportional residual error, and the EV source cell line (clone 9 hepatocyte reference, RFL-6 lung fibroblast, RMC kidney mesangial) acting exponentially on the deep peripheral volume, the shallow peripheral volume and its intercompartmental clearance, and the elimination clearance."
  reference <- "De Luca T, Stratford RE, Edwards ME, Ferreira CR, Benson EA. Novel Quantification of Extracellular Vesicles with Unaltered Surface Membranes Using an Internalized Oligonucleotide Tracer and Applied Pharmacokinetic Multiple Compartment Modeling. Pharm Res. 2021;38(10):1677. doi:10.1007/s11095-021-03102-z"
  vignette <- "DeLuca_2021_extracellularVesicles"
  units <- list(time = "h", dosing = "ug", concentration = "ug/mL")
  dosing <- c("central")

  compartmentData <- list(
    central = list(
      analyte = "small extracellular vesicles (cel-miR-39 tracer, as EV protein)",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "small extracellular vesicles (cel-miR-39 tracer, as EV protein)",
      units = "ug",
      specimen = "tissue",
      verified = FALSE
    ),
    peripheral2 = list(
      analyte = "small extracellular vesicles (cel-miR-39 tracer, as EV protein)",
      units = "ug",
      specimen = "tissue",
      verified = FALSE
    )
  )

  covariateData <- list(
    FORM_EV_RFL6 = list(
      description = "Extracellular-vesicle source indicator: 1 = sEVs isolated from RFL-6 rat lung fibroblast culture medium, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (with FORM_EV_RMC = 0: sEVs from clone 9 rat liver hepatocytes)",
      notes = "Per-animal indicator; each rat received sEVs from one cell line. Decomposes the Phoenix categorical covariate CellLinenum (0 = clone 9, 1 = RFL-6, 2 = RMC; Supplementary Data 2 sheet 'data_input' column Cell_line_number) into binary indicators: FORM_EV_RFL6 = (CellLinenum == 1). FORM_EV_RFL6 and FORM_EV_RMC are mutually exclusive.",
      source_name = "CellLinenum"
    ),
    FORM_EV_RMC = list(
      description = "Extracellular-vesicle source indicator: 1 = sEVs isolated from RMC rat kidney mesangial cell culture medium, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (with FORM_EV_RFL6 = 0: sEVs from clone 9 rat liver hepatocytes)",
      notes = "Per-animal indicator; each rat received sEVs from one cell line. FORM_EV_RMC = (CellLinenum == 2) in the Phoenix model code (Supplementary Note). FORM_EV_RFL6 and FORM_EV_RMC are mutually exclusive.",
      source_name = "CellLinenum"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight at injection",
      units = "g",
      type = "continuous",
      notes = "Screened on the three-compartment model and not retained: only the cell-line covariate gave a meaningful AIC decrease (Results, 'In Vivo Kinetics'). Observed range 313-423 g (Supplementary Data 2 sheet 'data_input')."
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 28L,
    n_studies = 1L,
    age_range = "adult (age not reported)",
    weight_range = "313-423 g at injection (mean 372 +/- 6 g SE)",
    sex_female_pct = 0,
    disease_state = "Healthy male Hsd:Sprague Dawley rats with jugular vein catheters, dosed conscious.",
    dose_range = "Single intravenous bolus of 1000 ug sEV protein (920-935 ug in four animals) at 2 ug/uL through the jugular catheter.",
    regions = "United States (Indiana University-Purdue University Indianapolis).",
    formulations = "sEVs from three rat cell lines transfected with an XMc39 (cel-miR-39 plus exosome localization motif) lentivector, isolated with Total Exosome Isolation reagent and size-exclusion spin columns; 86.5% of particles 45-195 nm.",
    observations = "279 plasma concentrations: tracer copy number by droplet digital PCR, normalized to EV protein against the dose aliquot (ug/uL in the source data), sampled at 2, 7.5, 15, 30, 60, 120, 240, 480, 960 and 1440 min.",
    notes = "30 rats dosed (10 per cell line); one RFL-6 animal (cross-sample contamination) and one RMC animal (failed negative-control QC) excluded, leaving clone 9 n = 10, RFL-6 n = 9, RMC n = 9. Phoenix NLME 8.1, FOCE-ELS."
  )

  ini({
    # Structural parameters -- final estimates from the executed Phoenix run
    # in the Supplementary Note ('Optimal parameters'); reference = clone 9
    # sEVs. The source model works in uL and uL/h (Supplementary Data 2
    # sheet 'halflife_AUC' header units); each value is divided by 1000 for
    # mL and mL/h, matching the mL / ml/hr rounding of Table II.
    lvc <- log(27.683136); label("Central volume V for clone 9 sEVs (mL)") # Suppl. Note THETA1 tvV = 0.27683136E+05 uL; Table II V1 28 mL
    lvp <- log(3056.5508); label("Deep peripheral volume V2 for clone 9 sEVs (mL)") # Suppl. Note THETA2 tvV2 = 0.30565508E+07 uL; Table II V2 3,057 mL
    lvp2 <- log(16.007238); label("Shallow peripheral volume V3 for clone 9 sEVs (mL)") # Suppl. Note THETA3 tvV3 = 0.16007238E+05 uL; Table II V3 16 mL
    lcl <- log(93.498288); label("Elimination clearance Cl for clone 9 sEVs (mL/h)") # Suppl. Note THETA4 tvCl = 0.93498288E+05 uL/h; Table II Cl1 93 ml/hr
    lq <- log(111.15596); label("Intercompartmental clearance Cl2, central to deep peripheral (mL/h)") # Suppl. Note THETA5 tvCl2 = 0.11115596E+06 uL/h; Table II Cl2 111 ml/hr
    lq2 <- log(21.223484); label("Intercompartmental clearance Cl3, central to shallow peripheral, for clone 9 sEVs (mL/h)") # Suppl. Note THETA6 tvCl3 = 0.21223484E+05 uL/h; Table II Cl3 21 ml/hr

    # Cell-line effects -- Supplementary Note model code:
    # P = tvP * exp(dPdCellLinenum1 * (CellLinenum == 1)) *
    #     exp(dPdCellLinenum2 * (CellLinenum == 2)) * exp(eta).
    cov_form_ev_rfl6_vp <- -0.024705900; label("Log-scale effect of RFL-6 vs clone 9 sEVs on V2 (unitless)") # Suppl. Note THETA7 dV2dCellLinenum1 = -0.24705900E-01
    cov_form_ev_rmc_vp <- -1.4021015; label("Log-scale effect of RMC vs clone 9 sEVs on V2 (unitless)") # Suppl. Note THETA8 dV2dCellLinenum2 = -0.14021015E+01
    cov_form_ev_rfl6_vp2 <- 1.7229560; label("Log-scale effect of RFL-6 vs clone 9 sEVs on V3 (unitless)") # Suppl. Note THETA9 dV3dCellLinenum1 = 0.17229560E+01
    cov_form_ev_rmc_vp2 <- 0.077727348; label("Log-scale effect of RMC vs clone 9 sEVs on V3 (unitless)") # Suppl. Note THETA10 dV3dCellLinenum2 = 0.77727348E-01
    cov_form_ev_rfl6_cl <- -1.5698417; label("Log-scale effect of RFL-6 vs clone 9 sEVs on Cl (unitless)") # Suppl. Note THETA11 dCldCellLinenum1 = -0.15698417E+01
    cov_form_ev_rmc_cl <- -0.34293142; label("Log-scale effect of RMC vs clone 9 sEVs on Cl (unitless)") # Suppl. Note THETA12 dCldCellLinenum2 = -0.34293142E+00
    cov_form_ev_rfl6_q2 <- 1.7677641; label("Log-scale effect of RFL-6 vs clone 9 sEVs on Cl3 (unitless)") # Suppl. Note THETA13 dCl3dCellLinenum1 = 0.17677641E+01
    cov_form_ev_rmc_q2 <- 1.0907973; label("Log-scale effect of RMC vs clone 9 sEVs on Cl3 (unitless)") # Suppl. Note THETA14 dCl3dCellLinenum2 = 0.10907973E+01

    # IIV -- diagonal, log-normal (Pi = Ptv * exp(eta_i)); variances from the
    # Supplementary Note final OMEGA block, ranef(diag(nV, nV2, nCl, nCl2,
    # nV3, nCl3)). Eta shrinkage there: nV 0.988, nV3 0.875, nCl3 0.989.
    etalvc ~ 3.3918246e-05 # Suppl. Note OMEGA(1,1) nV = 0.33918246E-04
    etalvp ~ 0.87934107 # Suppl. Note OMEGA(2,2) nV2 = 0.87934107E+00
    etalcl ~ 0.76042537 # Suppl. Note OMEGA(3,3) nCl = 0.76042537E+00
    etalq ~ 0.24375324 # Suppl. Note OMEGA(4,4) nCl2 = 0.24375324E+00
    etalvp2 ~ 0.0047036575 # Suppl. Note OMEGA(5,5) nV3 = 0.47036575E-02
    etalq2 ~ 5.3393923e-05 # Suppl. Note OMEGA(6,6) nCl3 = 0.53393923E-04

    # Residual error -- multiplicative, CObs = C * (1 + CEps) (Methods, 'EV
    # Pharmacokinetic Modeling'); Phoenix estimates the SD of CEps.
    propSd <- 0.44825609; label("Proportional residual error (fraction)") # Suppl. Note EPS_STD_DEV = 0.44825609E+00; Table II Stdev0 0.45
  })

  model({
    # Individual parameters (Supplementary Note stparm() statements).
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + cov_form_ev_rfl6_vp * FORM_EV_RFL6 + cov_form_ev_rmc_vp * FORM_EV_RMC + etalvp)
    vp2 <- exp(lvp2 + cov_form_ev_rfl6_vp2 * FORM_EV_RFL6 + cov_form_ev_rmc_vp2 * FORM_EV_RMC + etalvp2)
    cl <- exp(lcl + cov_form_ev_rfl6_cl * FORM_EV_RFL6 + cov_form_ev_rmc_cl * FORM_EV_RMC + etalcl)
    q <- exp(lq + etalq)
    q2 <- exp(lq2 + cov_form_ev_rfl6_q2 * FORM_EV_RFL6 + cov_form_ev_rmc_q2 * FORM_EV_RMC + etalq2)

    # cfMicro(A1, Cl/V, Cl2/V, Cl2/V2, Cl3/V, Cl3/V3): Phoenix compartment 2
    # (V2, Cl2) is peripheral1 and compartment 3 (V3, Cl3) is peripheral2.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # Dose in ug EV protein and V in mL give ug/mL (1000-fold the ug/uL of
    # the source data).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
