Kurian_2026_fentanyl <- function() {
  description <- paste(
    "QSP (fentanyl PK-PD submodel of a cardio-respiratory model).",
    "Two-compartment IV fentanyl PK (Yassen 2007) whose clearance and",
    "volumes shift with cardiac output, feeding a first-order effect-site",
    "compartment and an inhibitory Emax (Imax = 1) that drives the",
    "fentanyl-induced reduction in minute ventilation MVPD (Olofsen 2022",
    "PD form, with keo and C50 recalibrated by Kurian 2026 against",
    "atmospheric-air ventilation data). Cardiac output enters as the",
    "Q_TOTAL_LPM covariate: at the baseline 5 L/min the PK reduces to the",
    "healthy Yassen fit; a hemorrhage-reduced cardiac output lowers",
    "clearance and raises fentanyl concentration and ventilatory",
    "depression (empirical gains derived from Han 2007 burn-vs-healthy",
    "ratios). Outputs plasma fentanyl Cc and effect-site Ce (ug/L) and",
    "minute ventilation MV (L/min). The full Kurian 2026 paper embeds this",
    "module in a 148-ODE cardio-respiratory model (Jin 2023/2025, Kurian",
    "2025a,b) via an algebraic PaO2/PaCO2 transformation; that backbone is",
    "not reproduced here (see the validation vignette Errata)."
  )
  reference <- paste(
    "Kurian V, Jin X, Wallqvist A, Reifman J, Nagaraja S.",
    "A model to simulate cardio-respiratory responses to fentanyl",
    "analgesia after traumatic injury.",
    "Front Physiol. 2026;17:1907767. doi:10.3389/fphys.2026.1907767.",
    "PMID 42761088. PMCID PMC13585624.",
    "Upstream PK: Yassen A, Olofsen E, Kan J, Dahan A, Danhof M.",
    "Pharmacokinetic-pharmacodynamic modeling of the respiratory",
    "depressant effect of norbuprenorphine/fentanyl; two-compartment",
    "fentanyl PK (structural parameters re-tabulated in Kurian 2026",
    "Supplementary Table S1 as Cl0, Vc0, Q0, Vp0).",
    "Upstream PD form: Olofsen E et al. (2022) effect-site inhibitory",
    "Emax for fentanyl respiratory depression.",
    "Cardiac-output PK gains derived from Han T et al. (2007)",
    "burn-patient vs healthy fentanyl PK ratios, adapted from the",
    "Birkholz 2018 swine study."
  )
  vignette <- "Kurian_2026_fentanyl"
  units <- list(
    time = "min",
    dosing = "mg",
    concentration = "ug/L"
  )

  # Empirical cardiac-output sensitivity gains (Kurian 2026 Eqs 3-6) and the
  # two physiological baselines (cardiac output COB, minute ventilation MVB)
  # are specific to this model's mechanism, so they are declared here rather
  # than registered as reusable canonical parameters.
  paper_specific_parameters <- c(
    "theta_cl",
    "theta_vc",
    "theta_q",
    "theta_vp",
    "co_baseline",
    "mv_baseline"
  )

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  compartmentData <- list(
    central = list(analyte = "fentanyl", units = "mg", specimen = "plasma", verified = FALSE),
    peripheral1 = list(analyte = "fentanyl", units = "mg", specimen = "plasma", verified = FALSE),
    effect = list(analyte = "fentanyl", units = "ug/L", specimen = "not applicable", verified = FALSE)
  )

  covariateData <- list(
    Q_TOTAL_LPM = list(
      description = paste(
        "Cardiac output (CO), driving the empirical shift of fentanyl",
        "clearance and volumes under pathological conditions such as",
        "hemorrhage (Kurian 2026 Eqs 3-6)."
      ),
      units = "L/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Kurian 2026 holds the healthy-individual baseline cardiac output",
        "at COB = 5 L/min (co_baseline); at CO = 5 the gain terms vanish",
        "and the PK reduces to the healthy Yassen 2007 fit. Standalone",
        "use should leave Q_TOTAL_LPM at 5 L/min. A hemorrhage-reduced",
        "cardiac output decreases clearance (and volumes) and so raises",
        "plasma fentanyl concentration and ventilatory depression; a 42%",
        "blood-volume hemorrhage raised concentrations by ~64% in the",
        "swine validation (Study 8). The 4.87 L/min baseline noted in the",
        "register entry is the Mann 2022 FDA-code baseline and does not",
        "apply here."
      ),
      source_name = "CO"
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 8L,
    age_range = NA_character_,
    weight_range = "70 kg reference adult",
    sex_female_pct = NA_real_,
    race_ethnicity = NULL,
    disease_state = paste(
      "Healthy adults (PK-PD calibration and validation) with an",
      "empirical cardiac-output extension intended for hemorrhagic-injury",
      "and airway-obstruction trauma scenarios. The PK-PD parameters are",
      "human; Study 8 (swine, ~42% blood-volume hemorrhage) was used only",
      "to qualitatively validate the cardiac-output-driven kinetic shift."
    ),
    dose_range = paste(
      "IV fentanyl 0.71-50.00 ug/kg across eight calibration/validation",
      "studies (0.71-4.00 ug/kg healthy human boluses; 50 ug/kg swine)."
    ),
    regions = NA_character_,
    notes = paste(
      "PK structural parameters (Cl0, Vc0, Q0, Vp0) are the Yassen 2007",
      "two-compartment fentanyl fit re-tabulated in Kurian 2026",
      "Supplementary Table S1. keo and C50 were recalibrated by Kurian",
      "2026 against atmospheric-air minute-ventilation data (Mildh 1998,",
      "2001). Cardiac-output gains (theta) were derived from Han 2007",
      "burn-vs-healthy fentanyl PK ratios. The model is deterministic",
      "(no IIV, no residual error reported)."
    )
  )

  ini({
    # ===== Two-compartment fentanyl PK (Yassen 2007; Kurian 2026 Suppl Table S1) =====
    # Values are the healthy-individual ('0' subscript) parameters that
    # apply when cardiac output equals its baseline COB = 5 L/min.
    lcl <- fixed(log(0.98))
    label("Elimination clearance Cl0 in healthy individuals (L/min)") # Suppl Table S1 P1: Cl0 = 0.98 L/min (Yassen 2007)
    lvc <- fixed(log(19.50))
    label("Central compartment volume Vc0 in healthy individuals (L)") # Suppl Table S1 P2: Vc0 = 19.50 L (Yassen 2007)
    lq <- fixed(log(3.51))
    label("Intercompartmental clearance Q0 in healthy individuals (L/min)") # Suppl Table S1 P3: Q0 = 3.51 L/min (Yassen 2007)
    lvp <- fixed(log(150.00))
    label("Peripheral compartment volume Vp0 in healthy individuals (L)") # Suppl Table S1 P4: Vp0 = 150.00 L (Yassen 2007)

    # ===== Effect-site PD (Olofsen 2022 form; keo, C50 recalibrated by Kurian 2026) =====
    lke0 <- fixed(log(0.31))
    label("Effect-site equilibration rate constant keo (1/min)") # Suppl Table S1 P5: keo = 0.31 /min (calibrated, Mildh 1998/2001)
    lec50 <- fixed(log(5.20))
    label("Fentanyl concentration for half-maximal respiratory depression C50 (ug/L)") # Suppl Table S1 P6: C50 = 5.20e-6 g/L = 5.20 ug/L (calibrated)

    # ===== Cardiac-output sensitivity gains (Kurian 2026 Eqs 3-6, Suppl Table S1) =====
    # Fentanyl parameter X = X0 * (1 + theta_X * (CO - COB) / COB).
    theta_cl <- fixed(1.09)
    label("Cardiac-output gain on clearance (unitless)") # Suppl Table S1 P11: thetaCl = 1.09 (from Han 2007 ratios)
    theta_vc <- fixed(1.01)
    label("Cardiac-output gain on central volume (unitless)") # Suppl Table S1 P12: thetaVc = 1.01 (from Han 2007 ratios)
    theta_q <- fixed(0.27)
    label("Cardiac-output gain on intercompartmental clearance (unitless)") # Suppl Table S1 P13: thetaQ = 0.27 (from Han 2007 ratios)
    theta_vp <- fixed(0.75)
    label("Cardiac-output gain on peripheral volume (unitless)") # Suppl Table S1 P14: thetaVp = 0.75 (from Han 2007 ratios)

    # ===== Physiological baselines (Kurian 2026 main text) =====
    co_baseline <- fixed(5.0)
    label("Baseline cardiac output COB (L/min)") # Main text, Eqs 3-6: COB = 5 L/min
    mv_baseline <- fixed(6.62)
    label("Baseline minute ventilation MVB (L/min)") # Main text, Eq 8: MVB = 6.62 L/min
  })

  model({
    # Cardiac-output modulation of the PK parameters (Eqs 3-6). CO is the
    # Q_TOTAL_LPM covariate; at CO = COB the deviation is 0 and the
    # parameters take their healthy Yassen 2007 values.
    co_dev <- (Q_TOTAL_LPM - co_baseline) / co_baseline
    cl <- exp(lcl) * (1 + theta_cl * co_dev)
    vc <- exp(lvc) * (1 + theta_vc * co_dev)
    q <- exp(lq) * (1 + theta_q * co_dev)
    vp <- exp(lvp) * (1 + theta_vp * co_dev)
    ke0 <- exp(lke0)
    ec50 <- exp(lec50)

    # Two-compartment IV disposition (Eqs 1-2), amounts in mg. IV fentanyl
    # is dosed into central; no elimination from the peripheral compartment.
    d/dt(central) <- -(cl + q) / vc * central + q / vp * peripheral1
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1

    # Plasma fentanyl concentration (mg/L * 1000 -> ug/L).
    conc <- central / vc * 1000

    # Effect-site equilibration (Eq 7) tracking plasma concentration (ug/L),
    # and the inhibitory-Emax respiratory depression (Eq 8, Imax = 1).
    d/dt(effect) <- ke0 * (conc - effect)
    mvpd <- mv_baseline * (1 - effect / (ec50 + effect))

    Cc <- conc # plasma fentanyl concentration (ug/L)
    Ce <- effect # effect-site fentanyl concentration (ug/L)
    MV <- mvpd # fentanyl-induced minute ventilation MVPD (L/min)
  })
}
