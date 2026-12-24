RigbyJones_2010_org25435_pd <- function() {
  description <- paste(
    "Sequential population PK/PD model for the anaesthetic Org 25435 in",
    "healthy male volunteers (Rigby-Jones 2010, Table 4). The final",
    "four-compartment weight-proportional PK model (Table 3) drives a",
    "hypothetical effect compartment through the blood-brain equilibration",
    "rate constant Ke0, and electroencephalogram absolute theta-band power",
    "(3.25-8.0 Hz) is described by a sigmoid Emax function of the",
    "effect-site concentration. The PK was taken from the final population",
    "fit and individualised (post-hoc Bayesian) estimates were used as",
    "inputs for the PD estimation; this file reproduces both layers for",
    "simulation. Inter-individual variability (proportional / log-normal)",
    "was estimated on the PD parameters, and PD residual error is additive.",
    sep = " "
  )
  reference <- paste(
    "Rigby-Jones AE, Sneyd JR, Vohra P, Bryan P, Cole M. (2010).",
    "First administration to man of Org 25435, an intravenous anaesthetic:",
    "A Phase 1 Clinical Trial. BMC Anesthesiol 10:10.",
    "doi:10.1186/1471-2253-10-10.",
    sep = " "
  )
  vignette <- "RigbyJones_2010_org25435"
  units <- list(time = "min", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "All PK clearances and volumes scale in direct proportion to body",
        "weight (the ini values are weight-normalised, e.g. mL/kg/min); the",
        "model() applies the subject's weight linearly. Mean weight of the",
        "cohort was 75.2 kg (Results)."
      ),
      source_name = "WT"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "org25435",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "org25435",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "org25435",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral3 = list(
      analyte = "org25435",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    effect = list(
      analyte = "org25435",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 14L,
    n_studies = 1L,
    age_range = "mean 27.7 years (SD 4.8)",
    weight_range = "mean 75.2 kg (SD 7.6)",
    sex_female_pct = 0,
    disease_state = "Healthy male volunteers.",
    dose_range = "1-4 mg/kg intravenously over 1 minute (short infusion study)",
    regions = "United Kingdom (single-centre Phase 1 unit, Plymouth)",
    notes = paste(
      "PD estimated from electroencephalogram theta-band power in the 14",
      "short-infusion volunteers receiving 1-4 mg/kg (Pharmacodynamic",
      "modelling). The PK structure is the 25-subject final model (Table 3);",
      "PK parameters were fixed to individual post-hoc estimates during the",
      "sequential PD fit."
    )
  )

  ini({
    # --- Final PK model (Table 3), weight-proportional ---
    lcl <- log(8.31)
    label("Clearance, weight-normalised (mL/kg/min)") # Table 3 CL
    lq <- log(13.7)
    label("Inter-compartmental clearance to peripheral1, weight-normalised (mL/kg/min)") # Table 3 Q2
    lq2 <- log(62.8)
    label("Inter-compartmental clearance to peripheral2, weight-normalised (mL/kg/min)") # Table 3 Q3
    lq3 <- log(12.4)
    label("Inter-compartmental clearance to peripheral3, weight-normalised (mL/kg/min)") # Table 3 Q4
    lvc <- log(38.7)
    label("Central volume, weight-normalised (mL/kg)") # Table 3 V1
    lvp <- log(56.2)
    label("Rapid peripheral (peripheral1) volume, weight-normalised (mL/kg)") # Table 3 V2
    lvp2 <- log(642)
    label("Slower peripheral (peripheral2) volume, weight-normalised (mL/kg)") # Table 3 V3
    lvp3 <- log(1380)
    label("Slowest peripheral (peripheral3) volume, weight-normalised (mL/kg)") # Table 3 V4

    # PK IIV (Table 3 CV%; variance = (CV%/100)^2).
    etalcl ~ 0.097969 # Table 3 'CL' CV% = 31.3; 0.313^2
    etalq2 ~ 0.376996 # Table 3 'Q3' CV% = 61.4; 0.614^2
    etalq3 ~ 0.125316 # Table 3 'Q4' CV% = 35.4; 0.354^2
    etalvp2 ~ 0.469225 # Table 3 'V3' CV% = 68.5; 0.685^2
    etalvp3 ~ 0.007225 # Table 3 'V4' CV% = 8.5; 0.085^2

    propSd <- 0.203
    label("Proportional residual error on plasma concentration (fraction)") # Table 3 residual 20.3%

    # --- PD model (Table 4): effect-compartment sigmoid Emax on theta power ---
    # Table 4 'E0' = 0.158 (95% CI -0.02-0.336); baseline theta power.
    lrbase <- log(0.158)
    label("Baseline theta-band power E0; absolute EEG power, unit not printed by the source (not stated)")

    # Table 4 'Emax' = 17.8 (95% CI 15.6-19.9); maximum (asymptotic) theta power.
    lemax <- log(17.8)
    label("Maximum theta-band power Emax; absolute EEG power, unit not printed by the source (not stated)")

    # Table 4 'EC50 ng/mL' = 7580 (95% CI 6699-8461); effect-site concentration
    # giving half the maximal change from baseline.
    lec50 <- log(7580)
    label("Effect-site concentration at half-maximal effect EC50 (ng/mL)")

    # Table 4 'Gamma' = 6.28 (95% CI 5.03-7.53); sigmoidicity (Hill) coefficient.
    hill <- 6.28
    label("Hill coefficient (unitless)")

    # Table 4 'Ke0 (min-1)' = 0.808 (95% CI 0.746-0.870); blood-brain
    # equilibration rate constant.
    lke0 <- log(0.808)
    label("Effect-compartment equilibration rate constant Ke0 (1/min)")

    # PD IIV (Table 4 CV%; proportional / log-normal variance = (CV%/100)^2).
    etalrbase ~ 1.2996 # Table 4 'E0' CV% = 114; 1.14^2
    etalemax ~ 0.870489 # Table 4 'Emax' CV% = 93.3; 0.933^2
    etalec50 ~ 0.049284 # Table 4 'EC50' CV% = 22.2; 0.222^2
    etahill ~ 0.126736 # Table 4 'Gamma' CV% = 35.6; 0.356^2
    etalke0 ~ 0.015876 # Table 4 'Ke0' CV% = 12.6; 0.126^2

    # Table 4 'Residual error' = 1.98 (95% CI 1.55-2.34); additive on theta.
    addSd_theta <- 1.98
    label("Additive residual error on theta-band power; EEG power unit not printed by the source (not stated)")
  })

  model({
    # Weight-proportional PK structural parameters. exp(l*) is the
    # weight-normalised value (mL/kg or mL/kg/min); multiply by body weight
    # and divide by 1000 to convert mL to L (clearances L/min, volumes L).
    cl <- exp(lcl + etalcl) * WT / 1000
    q <- exp(lq) * WT / 1000
    q2 <- exp(lq2 + etalq2) * WT / 1000
    q3 <- exp(lq3 + etalq3) * WT / 1000
    vc <- exp(lvc) * WT / 1000
    vp <- exp(lvp) * WT / 1000
    vp2 <- exp(lvp2 + etalvp2) * WT / 1000
    vp3 <- exp(lvp3 + etalvp3) * WT / 1000

    # PD individual parameters (log-normal / proportional IIV).
    rbase <- exp(lrbase + etalrbase)
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50 + etalec50)
    gamma <- hill * exp(etahill)
    ke0 <- exp(lke0 + etalke0)

    # Micro-constants (1/min).
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2
    k14 <- q3 / vc
    k41 <- q3 / vp3

    # ODE system (amounts in mg). Intravenous administration only.
    d/dt(central) <- -(kel + k12 + k13 + k14) * central +
      k21 * peripheral1 + k31 * peripheral2 + k41 * peripheral3
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2
    d/dt(peripheral3) <- k14 * central - k41 * peripheral3

    # central is in mg and vc in L, so central / vc is mg/L; multiply by
    # 1000 for ng/mL (the assay units and the units of EC50).
    Cc <- 1000 * central / vc

    # Effect compartment: the effect-site concentration (ng/mL) equilibrates
    # with plasma at rate ke0 (first-order). The state starts drug-free, so
    # theta begins at its baseline value.
    d/dt(effect) <- ke0 * (Cc - effect)

    # Sigmoid Emax on absolute theta-band power:
    # theta = E0 + (Emax - E0) * CE^gamma / (EC50^gamma + CE^gamma).
    theta <- rbase + (emax - rbase) * effect^gamma / (ec50^gamma + effect^gamma)

    Cc ~ prop(propSd)
    theta ~ add(addSd_theta)
  })
}
