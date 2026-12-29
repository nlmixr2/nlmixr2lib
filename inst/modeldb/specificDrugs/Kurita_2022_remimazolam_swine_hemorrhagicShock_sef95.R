Kurita_2022_remimazolam_swine_hemorrhagicShock_sef95 <- function() {
  description <- paste(
    "Preclinical (swine). Three-compartment pharmacokinetic and effect-site",
    "inhibitory sigmoid Emax pharmacodynamic model of intravenous remimazolam",
    "on the 95% spectral edge frequency (SEF95) in swine during unresuscitated",
    "haemorrhagic shock (750 mL arterial blood withdrawal, about 43% of",
    "estimated blood volume, maintained for 40 min; Kurita 2022) after a",
    "150 mg/h infusion for 10 min (25 mg total, approximately 1 mg/kg in a",
    "24.5 kg pig). Kurita 2022 fitted each of nine pigs individually by",
    "unweighted least squares in Microsoft Excel Solver and reported only",
    "group means and SDs, so no between-animal variability or residual-error",
    "magnitude is available: every parameter is fixed at its Table 2 or",
    "Table 3 haemorrhagic-shock mean and both additive residual SDs are fixed",
    "at zero. Pharmacokinetic states are expressed per kg body weight",
    "(amounts in ug/kg, volumes in mL/kg), giving plasma and effect-site",
    "concentrations directly in ug/mL. Companion models from the same study",
    "cover baseline BIS",
    "(modellib('Kurita_2022_remimazolam_swine_baseline_bis')), baseline SEF95",
    "(modellib('Kurita_2022_remimazolam_swine_baseline_sef95')) and",
    "haemorrhagic shock BIS",
    "(modellib('Kurita_2022_remimazolam_swine_hemorrhagicShock_bis'))."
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
      "Unresuscitated isobaric haemorrhagic shock in swine: arterial blood",
      "withdrawn to MAP 50 mmHg for 20 min up to a maximum of 750 mL",
      "(approximately 43% of estimated circulatory volume; all pigs reached",
      "750 mL), maintained for 40 min with isoflurane washed out to < 0.2%",
      "before remimazolam re-infusion (240 min after the baseline infusion)."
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
      "paired baseline and haemorrhagic-shock analysis (Results; Table 1:",
      "pre-infusion CO fell from 3.1 +/- 0.5 to 2.0 +/- 0.5 L/min, MAP from",
      "99 +/- 18 to 72 +/- 14 mmHg, lactate rose from 2.1 +/- 0.6 to",
      "4.4 +/- 1.8 mmol/L). Residual plasma remimazolam just before the second",
      "infusion was 0.00041 +/- 0.00035 ug/mL (n = 4 tested). Arterial plasma",
      "assayed by LC-MS/MS (LOD 0.4 ng/mL, linear range 0.4-4500 ng/mL)."
    )
  )

  ini({
    # -----------------------------------------------------------------
    # Three-compartment PK parameters, Kurita 2022 Table 2 ('Haemorrhagic
    # shock' column, mean +/- SD across n = 9 pigs). Individual animals
    # were fitted by least squares in Microsoft Excel Solver.
    # -----------------------------------------------------------------
    lvc <- fixed(log(69)); label("Central compartment volume, V1 (mL/kg)") # Table 2, Haemorrhagic shock 'Central compartment: V1 (ml kg-1)' = 69 +/- 20
    lvp <- fixed(log(304)); label("Rapid peripheral compartment volume, V2 (mL/kg)") # Table 2, Haemorrhagic shock 'Rapid peripheral compartment: V2 (ml kg-1)' = 304 +/- 258
    lvp2 <- fixed(log(882)); label("Slow peripheral compartment volume, V3 (mL/kg)") # Table 2, Haemorrhagic shock 'Slow peripheral compartment: V3 (ml kg-1)' = 882 +/- 507
    lcl <- fixed(log(40)); label("Elimination clearance, Cl1 (mL/min/kg)") # Table 2, Haemorrhagic shock 'Elimination clearance: Cl1 (ml kg-1 min-1)' = 40 +/- 15
    lq <- fixed(log(28)); label("Fast distribution clearance, Cl2 (mL/min/kg)") # Table 2, Haemorrhagic shock 'Fast distribution clearance: Cl2 (ml kg-1 min-1)' = 28 +/- 16
    lq2 <- fixed(log(18)); label("Slow distribution clearance, Cl3 (mL/min/kg)") # Table 2, Haemorrhagic shock 'Slow distribution clearance: Cl3 (ml kg-1 min-1)' = 18 +/- 13

    # -----------------------------------------------------------------
    # SEF95 effect-site and inhibitory sigmoid Emax parameters, Kurita 2022
    # Table 3 ('95% spectral edge frequency (SEF95)', 'Haemorrhagic shock'
    # column, mean +/- SD). Methods equation:
    #   dCe/dt = ke0 * (Cp - Ce)
    #   E = E0 - (E0 - Emax) * [Ce^gamma / (Ce^gamma + EC50^gamma)]
    # Here Emax is the maximal-effect nadir (minimum SEF95 in Hz), not the
    # drop from baseline.
    # -----------------------------------------------------------------
    lke0 <- fixed(log(0.51)); label("Effect-site equilibration rate constant for SEF95, ke0 (1/min)") # Table 3, SEF95 Haemorrhagic shock 'ke0 (min-1)' = 0.51 +/- 0.35
    le0 <- fixed(log(25.9)); label("Baseline SEF95 effect level, E0 (Hz)") # Table 3, SEF95 Haemorrhagic shock 'E0' = 25.9 +/- 1.8 Hz
    lemax <- fixed(log(16.8)); label("Maximal SEF95 effect level (nadir), Emax (Hz)") # Table 3, SEF95 Haemorrhagic shock 'Emax' = 16.8 +/- 1.4 Hz
    hill <- fixed(1.7); label("Hill curve-steepness parameter for SEF95, gamma (unitless)") # Table 3, SEF95 Haemorrhagic shock 'gamma' = 1.7 +/- 0.5; natural-scale Solver estimate
    lec50 <- fixed(log(0.11)); label("Effect-site concentration producing 50% of maximal SEF95 effect, EC50 (ug/mL)") # Table 3, SEF95 Haemorrhagic shock 'EC50 (ug ml-1)' = 0.11 +/- 0.04

    # -----------------------------------------------------------------
    # Residual variability: unweighted least-squares regression in Excel
    # Solver implies additive error; SD magnitudes were not reported.
    # -----------------------------------------------------------------
    addSd <- fixed(0); label("Additive residual SD on plasma remimazolam; not reported (ug/mL)") # Methods, unweighted least squares; SD not reported
    addSd_SEF95 <- fixed(0); label("Additive residual SD on SEF95; not reported (Hz)") # Methods, unweighted least squares; SD not reported (Fig. 4 R2 = 0.71 +/- 0.22)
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
