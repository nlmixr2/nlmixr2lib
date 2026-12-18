Kurita_2022_remimazolam_swine_baseline_sef95 <- function() {
  description <- paste(
    "Preclinical (swine). Three-compartment pharmacokinetic and effect-site",
    "inhibitory sigmoid Emax pharmacodynamic model of intravenous remimazolam",
    "on the 95% spectral edge frequency (SEF95) in normovolaemic swine (the",
    "baseline condition of Kurita 2022) after a 150 mg/h infusion for 10 min",
    "(25 mg total, approximately 1 mg/kg in a 24.5 kg pig). Kurita 2022",
    "fitted each of nine pigs individually by unweighted least squares in",
    "Microsoft Excel Solver and reported only group means and SDs, so no",
    "between-animal variability or residual-error magnitude is available:",
    "every parameter is fixed at its Table 2 or Table 3 baseline mean and",
    "both additive residual SDs are fixed at zero. Pharmacokinetic states are",
    "expressed per kg body weight (amounts in ug/kg, volumes in mL/kg),",
    "giving plasma and effect-site concentrations directly in ug/mL.",
    "Companion models from the same study cover baseline BIS",
    "(modellib('Kurita_2022_remimazolam_swine_baseline_bis')), haemorrhagic",
    "shock BIS (modellib('Kurita_2022_remimazolam_swine_hemorrhagicShock_bis'))",
    "and haemorrhagic shock SEF95",
    "(modellib('Kurita_2022_remimazolam_swine_hemorrhagicShock_sef95'))."
  )
  reference <- paste(
    "Kurita T, Kawashima S, Khaleelullah MMSI, Morita K, Kurosawa Y, Naito T,",
    "Nakajima Y (2022). The influence of haemorrhagic shock on the",
    "pharmacokinetic and pharmacodynamic effects of remimazolam in a swine",
    "model: A laboratory study. Eur J Anaesthesiol Intensive Care 1(4):e007.",
    "doi:10.1097/EA9.0000000000000007. PMCID: PMC11783651."
  )
  vignette <- "Kurita_2022_remimazolam_swine"
  units <- list(time = "min", dosing = "ug/kg", concentration = "ug/mL")

  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "remimazolam", units = "ug/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "remimazolam", units = "ug/kg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "remimazolam", units = "ug/kg", specimen = "plasma", verified = TRUE),
    effect = list(analyte = "remimazolam", units = "ug/mL", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "swine",
    n_subjects = 9L,
    n_studies = 1L,
    age_range = "approximately 2 months",
    weight_range = "23.8-25.5 kg (mean +/- SD 24.5 +/- 0.5 kg across 10 enrolled pigs)",
    sex_female_pct = 80,
    disease_state = paste(
      "Healthy normovolaemic swine (baseline condition) after isoflurane",
      "washout to end-tidal isoflurane < 0.2% and return to awake EEG",
      "conditions, mechanically ventilated with jugular-vein and bilateral",
      "femoral-artery catheters."
    ),
    dose_range = "remimazolam 150 mg/h IV for 10 min (25 mg total, approximately 1 mg/kg)",
    regions = "Japan (Hamamatsu University School of Medicine, Hamamatsu)",
    n_observations = paste(
      "16 arterial plasma samples per animal per state (4, 8, 10, 11, 12, 13,",
      "14, 15, 17.5, 20, 25, 30, 40, 60, 120 and 180 min) and SEF95 recorded",
      "every 2 s (fitted at 2-min intervals for ke0 hysteresis minimisation)."
    ),
    biomarkers = "95% spectral edge frequency (SEF95, Hz), recorded via Aspect A-1000 (software v3.0).",
    notes = paste(
      "Ten swine (2 males, 8 females) were enrolled; one animal died after",
      "750 mL bleeding before the second infusion, leaving n = 9 pigs for",
      "paired baseline and haemorrhagic-shock analysis (Results; Table 1",
      "haemodynamics and metabolic variables). Body temperature maintained at",
      "37.0-38.5 C; isotonic saline maintenance 100 mL/h. Arterial plasma",
      "remimazolam assayed by LC-MS/MS (LOD 0.4 ng/mL, linear range",
      "0.4-4500 ng/mL). Isoflurane was restarted after the 120-min sample."
    )
  )

  ini({
    # -----------------------------------------------------------------
    # Three-compartment PK parameters, Kurita 2022 Table 2 ('Baseline'
    # column, mean +/- SD across n = 9 pigs). Individual animals were
    # fitted by least squares in Microsoft Excel Solver.
    # -----------------------------------------------------------------
    lvc <- fixed(log(99)); label("Central compartment volume, V1 (mL/kg)") # Table 2, Baseline 'Central compartment: V1 (ml kg-1)' = 99 +/- 36
    lvp <- fixed(log(395)); label("Rapid peripheral compartment volume, V2 (mL/kg)") # Table 2, Baseline 'Rapid peripheral compartment: V2 (ml kg-1)' = 395 +/- 280
    lvp2 <- fixed(log(684)); label("Slow peripheral compartment volume, V3 (mL/kg)") # Table 2, Baseline 'Slow peripheral compartment: V3 (ml kg-1)' = 684 +/- 548
    lcl <- fixed(log(64)); label("Elimination clearance, Cl1 (mL/min/kg)") # Table 2, Baseline 'Elimination clearance: Cl1 (ml kg-1 min-1)' = 64 +/- 18
    lq <- fixed(log(58)); label("Fast distribution clearance, Cl2 (mL/min/kg)") # Table 2, Baseline 'Fast distribution clearance: Cl2 (ml kg-1 min-1)' = 58 +/- 33
    lq2 <- fixed(log(18)); label("Slow distribution clearance, Cl3 (mL/min/kg)") # Table 2, Baseline 'Slow distribution clearance: Cl3 (ml kg-1 min-1)' = 18 +/- 12

    # -----------------------------------------------------------------
    # SEF95 effect-site and inhibitory sigmoid Emax parameters, Kurita 2022
    # Table 3 ('95% spectral edge frequency (SEF95)', 'Baseline' column,
    # mean +/- SD). Methods equation:
    #   dCe/dt = ke0 * (Cp - Ce)
    #   E = E0 - (E0 - Emax) * [Ce^gamma / (Ce^gamma + EC50^gamma)]
    # Here Emax is the maximal-effect nadir (minimum SEF95 in Hz), not the
    # drop from baseline.
    # -----------------------------------------------------------------
    lke0 <- fixed(log(0.84)); label("Effect-site equilibration rate constant for SEF95, ke0 (1/min)") # Table 3, SEF95 Baseline 'ke0 (min-1)' = 0.84 +/- 0.36
    le0 <- fixed(log(27.0)); label("Baseline SEF95 effect level, E0 (Hz)") # Table 3, SEF95 Baseline 'E0' = 27.0 +/- 1.4 Hz
    lemax <- fixed(log(16.2)); label("Maximal SEF95 effect level (nadir), Emax (Hz)") # Table 3, SEF95 Baseline 'Emax' = 16.2 +/- 1.1 Hz
    hill <- fixed(2.3); label("Hill curve-steepness parameter for SEF95, gamma (unitless)") # Table 3, SEF95 Baseline 'gamma' = 2.3 +/- 1.1; natural-scale Solver estimate
    lec50 <- fixed(log(0.09)); label("Effect-site concentration producing 50% of maximal SEF95 effect, EC50 (ug/mL)") # Table 3, SEF95 Baseline 'EC50 (ug ml-1)' = 0.09 +/- 0.03

    # -----------------------------------------------------------------
    # Residual variability: unweighted least-squares regression in Excel
    # Solver implies additive error; SD magnitudes were not reported.
    # -----------------------------------------------------------------
    addSd <- fixed(0); label("Additive residual SD on plasma remimazolam; not reported (ug/mL)") # Methods, unweighted least squares; SD not reported
    addSd_SEF95 <- fixed(0); label("Additive residual SD on SEF95; not reported (Hz)") # Methods, unweighted least squares; SD not reported (Fig. 4 R2 = 0.91 +/- 0.10)
  })

  model({
    # 1. Typical PK and PD parameters
    vc <- exp(lvc)
    vp <- exp(lvp)
    vp2 <- exp(lvp2)
    cl <- exp(lcl)
    q <- exp(lq)
    q2 <- exp(lq2)

    ke0 <- exp(lke0)
    e0 <- exp(le0)
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # 2. Micro-constants of the three-compartment disposition model
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # 3. Three-compartment remimazolam PK ODEs (amounts in ug/kg)
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # 4. Arterial plasma concentration (ug/mL)
    Cc <- central / vc

    # 5. Effect-site concentration compartment (ug/mL)
    d/dt(effect) <- ke0 * (Cc - effect)

    # 6. Inhibitory sigmoid Emax model on SEF95. Clamp effect >= 0 so numeric
    # integration undershoot past washout cannot make eff_pos^hill NaN.
    eff_pos <- max(effect, 0)
    SEF95 <- e0 - (e0 - emax) * (eff_pos^hill / (eff_pos^hill + ec50^hill))

    Cc ~ add(addSd)
    SEF95 ~ add(addSd_SEF95)
  })
}
