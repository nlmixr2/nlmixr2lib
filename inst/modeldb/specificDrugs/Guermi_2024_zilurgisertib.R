Guermi_2024_zilurgisertib <- function() {
  description <- paste(
    "Sequential three-compartment population PK and circadian effect-compartment",
    "PD model for oral zilurgisertib (INCB00928, a selective ALK2 inhibitor)",
    "and blood hepcidin concentrations in healthy individuals and patients with",
    "myelofibrosis (Guermi 2024, PAGE 32 Abstract 11088). Oral absorption passes",
    "through a single transit compartment (depot -> transit1 -> central, both at",
    "rate ka) with an exponential dose-dependent relative bioavailability",
    "Fr = Fr0 + (1 - Fr0) * (1 - exp(-k * DOSE)). Plasma concentration (nmol/L)",
    "equilibrates with an effect compartment at rate ke0, suppressing blood",
    "hepcidin (ng/L) via Edrug = exp(-slope * effect^pow_effect) around a",
    "24-hour cosine circadian rhythm with disease-status (healthy vs",
    "myelofibrosis) effects on baseline hepcidin, baseline IIV, slope, and power,",
    "and a baseline plasma ferritin effect on baseline hepcidin."
  )
  reference <- paste(
    "Guermi I, Guglieri-Lopez B, Wang P, Lamothe B, McBride A, Sheng J, Chen X,",
    "Yang Y. Development of a pharmacokinetic-pharmacodynamic model to describe",
    "blood hepcidin levels in patients with myelofibrosis and assess target",
    "engagement of zilurgisertib, an ALK2 inhibitor. PAGE 32 (2024) Abstr 11088",
    "[www.page-meeting.org/?abstract=11088]."
  )
  vignette <- "Guermi_2024_zilurgisertib"
  units <- list(
    time = "h",
    dosing = "nmol",
    concentration = "nmol/L (Cc); ng/L (hep)"
  )
  dosing <- "depot"

  # Paper-specific empirical constants: the exponential dose-bioavailability
  # rate constant k (1/mg) in Equation 1 and the disease-stratified power
  # exponents in Equation 3 (Edrug = exp(-slope * EC^power)).
  paper_specific_parameters <- c(
    "lk_fdepot_dose",
    "pow_effect_hv",
    "pow_effect_patient"
  )

  compartmentData <- list(
    depot = list(
      analyte = "zilurgisertib",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "zilurgisertib",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "zilurgisertib",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "zilurgisertib",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "zilurgisertib",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect = list(
      analyte = "zilurgisertib",
      units = "nmol/L",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    DOSE = list(
      description = "Administered oral zilurgisertib dose level driving dose-dependent relative bioavailability (Equation 1)",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Per-administration oral dose in mg (studied range 10-600 mg QD).",
        "Because the poster reports plasma concentrations in nmol/L without",
        "stating molecular weight, depot dosing amounts (amt) are entered in",
        "nmol while DOSE carries the mg dose for Equation 1."
      ),
      source_name = "dose"
    ),
    DIS_MF = list(
      description = "Myelofibrosis disease-state indicator: 1 = patient with myelofibrosis (MF), 0 = healthy individual",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (healthy individuals)",
      notes = paste(
        "Time-fixed per subject. Stratifies baseline hepcidin concentration",
        "Ebase (10,389 ng/L healthy vs 39,749 ng/L MF), baseline hepcidin IIV",
        "(77% CV healthy vs 38% CV MF), PD slope (0.019 healthy vs 0.018 MF),",
        "and PD power exponent (0.629 healthy vs 0.412 MF)."
      ),
      source_name = "disease status (healthy individuals vs patients with MF)"
    ),
    FERRITIN_BL = list(
      description = "Baseline plasma ferritin concentration",
      units = "ug/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject. Poster Table 1 reports 'Ferritin effect on",
        "Ebase' = 0.385 (RSE 35.2%) without stating functional form, units, or",
        "reference value. Encoded as a power relationship",
        "(FERRITIN_BL / 100)^cov_ferritin_bl_rbase anchored at a rounded adult",
        "clinical reference of 100 ug/L (100 ng/mL); see vignette Assumptions",
        "and deviations."
      ),
      source_name = "plasma ferritin level"
    ),
    TCLOCK = list(
      description = "Wall-clock time of day at each observation, in decimal hours (0-24)",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      no_reference = "Clock time for a 24-hour cosine rhythm; phase is anchored by acrophase (tacro).",
      notes = paste(
        "Time-varying per record. Poster Equation 2 writes",
        "cos(2 * pi * (time - acrophase) / 24) without specifying the time",
        "origin; TCLOCK carries clock hours after midnight (0-24 h)."
      ),
      source_name = "time"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 196L,
    n_studies = 3L,
    age_range = "not reported in abstract or poster",
    weight_range = "not reported in abstract or poster",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in abstract or poster",
    disease_state = paste(
      "Healthy individuals (2 Phase 1 studies: INCB 00928-101, INCB 00928-102)",
      "and patients with myelofibrosis (1 Phase 1/2 study: INCB 00928-104)."
    ),
    dose_range = "10-600 mg oral zilurgisertib once daily (QD), plus placebo cohorts",
    notes = paste(
      "Combined analysis dataset comprised 3,033 plasma zilurgisertib PK",
      "samples from 177 participants and 3,501 blood hepcidin measurements",
      "from 196 participants (including placebo cohorts), analysed sequentially",
      "with FOCEI in Pumas 2.4.1. Baseline demographic distributions and",
      "ferritin summary statistics were not reported in the PAGE 32 (2024)",
      "abstract or poster."
    )
  )

  ini({
    # PK structural parameters (Poster Table 1)
    lcl <- log(10.63); label("Apparent clearance, CL (L/h)") # Poster Table 1: 'Clearance, L/hr' = 10.63 (RSE 5.7%)
    lvc <- log(204.8); label("Central volume of distribution, Vc (L)") # Poster Table 1: 'Volume of distribution central compartment, L' = 204.8 (RSE 6.6%)
    lka <- log(1.678); label("First-order absorption and transit rate constant, Ka (1/h)") # Poster Table 1: 'Absorption rate constant, 1/hr' = 1.678 (RSE 3.7%); Figure 1 shows Ka on both Depot->Transit and Transit->Central
    lq <- log(16.77); label("Intercompartmental clearance 1, Q1 (L/h)") # Poster Table 1: 'Intercompartmental clearance 1, L/hr' = 16.77 (RSE 9.1%)
    lvp <- log(104.2); label("Peripheral compartment 1 volume of distribution, Vp1 (L)") # Poster Table 1: 'Volume of distribution peripheral compartment 1, L' = 104.2 (RSE 7.5%)
    lq2 <- log(1.196); label("Intercompartmental clearance 2, Q2 (L/h)") # Poster Table 1: 'Intercompartmental clearance 2, L/hr' = 1.196 (RSE 13.5%)
    lvp2 <- log(56.68); label("Peripheral compartment 2 volume of distribution, Vp2 (L)") # Poster Table 1: 'Volume of distribution peripheral compartment 2, L' = 56.68 (RSE 8.3%)
    lfdepot <- log(0.523); label("Relative bioavailability at dose 0, Fr0 (fraction)") # Poster Table 1: 'Relative bioavailability for dose' = 0.523 (RSE 7.0%); Equation 1 footnote 'FR0, relative bioavailability for dose 0'
    lk_fdepot_dose <- log(0.0056); label("Exponential dose-bioavailability rate constant, k (1/mg)") # Poster Table 1: 'Constant governing the exponential increase in relative bioavailability per mg of dose' = 0.0056 (RSE 25.3%)

    # PD structural parameters (Poster Table 1, Equations 2 and 3)
    lrbase_hv <- log(10389); label("Baseline hepcidin concentration in healthy individuals, Ebase (ng/L)") # Poster Table 1: 'Baseline hepcidin concentration in healthy individuals, ng/L' = 10,389 (RSE 6.4%)
    lrbase_patient <- log(39749); label("Baseline hepcidin concentration in patients with myelofibrosis, Ebase (ng/L)") # Poster Table 1: 'Baseline hepcidin concentration in patients with MF, ng/L' = 39,749 (RSE 36.3%)
    lamp <- log(0.275); label("Log-scale circadian cosine amplitude on hepcidin (unitless)") # Poster Table 1: 'Amplitude' = 0.275 (RSE 10.4%); Equation 2
    ltacro <- log(7.327); label("Circadian acrophase of hepcidin cosine rhythm (h)") # Poster Table 1: 'Acrophase, hr' = 7.327 (RSE 8.5%); Equation 2
    cov_ferritin_bl_rbase <- 0.385; label("Power exponent of baseline plasma ferritin on baseline hepcidin Ebase (unitless)") # Poster Table 1: 'Ferritin effect on Ebase' = 0.385 (RSE 35.2%)
    lke0 <- log(0.010); label("Equilibrium rate constant for effect compartment, Ke (1/h)") # Poster Table 1: 'Equilibrium rate constant for effect compartment, 1/hr' = 0.010 (RSE 23.6%)
    lslope_hv <- log(0.019); label("Drug-effect power-function slope in healthy individuals (not stated)") # Poster Table 1: 'Slope, healthy individuals' = 0.019 (RSE 57.9%); Equation 3
    lslope_patient <- log(0.018); label("Drug-effect power-function slope in patients with myelofibrosis (not stated)") # Poster Table 1: 'Slope, patients with MF' = 0.018 (RSE 90.1%); Equation 3
    pow_effect_hv <- 0.629; label("Drug-effect power exponent on effect-compartment concentration in healthy individuals (unitless)") # Poster Table 1: 'Power, healthy individuals' = 0.629 (RSE 13.5%); Equation 3
    pow_effect_patient <- 0.412; label("Drug-effect power exponent on effect-compartment concentration in patients with myelofibrosis (unitless)") # Poster Table 1: 'Power, patients with MF' = 0.412 (RSE 34.6%); Equation 3

    # Inter-individual variability (Poster Table 1, CV% converted via omega^2 = log(CV^2 + 1))
    etalcl ~ 0.09176 # Poster Table 1: 'Clearance, L/hr' IIV 31% CV (shrinkage 3%); log(0.31^2 + 1)
    etalvc ~ 0.14159 # Poster Table 1: 'Volume of distribution central compartment, L' IIV 39% CV (shrinkage 5%); log(0.39^2 + 1)
    etalka ~ 0.10337 # Poster Table 1: 'Absorption rate constant, 1/hr' IIV 33% CV (shrinkage 15%); log(0.33^2 + 1)
    etalvp ~ 0.03546 # Poster Table 1: 'Volume of distribution peripheral compartment 1, L' IIV 19% CV (shrinkage 45%); log(0.19^2 + 1)
    etalrbase_hv ~ 0.46556 # Poster Table 1: 'Baseline hepcidin concentration in healthy individuals, ng/L' IIV 77% CV (shrinkage 10%); log(0.77^2 + 1)
    etalrbase_patient ~ 0.13488 # Poster Table 1: 'Baseline hepcidin concentration in patients with MF, ng/L' IIV 38% CV (shrinkage 71%); log(0.38^2 + 1)
    etalamp ~ 0.16246 # Poster Table 1: 'Amplitude' IIV 42% CV (shrinkage 29%); log(0.42^2 + 1)
    etaltacro ~ 0.32527 # Poster Table 1: 'Acrophase, hr' IIV 62% CV (shrinkage 14%); log(0.62^2 + 1)
    etalslope ~ 0.54378 # Poster Table 1: 'Slope, healthy individuals' and 'Slope, patients with MF' shared IIV 85% CV (shrinkage 28%); log(0.85^2 + 1)

    # Residual variability (Poster Table 1, CV% as proportional SD fraction)
    propSd <- 0.167; label("Proportional residual error for plasma zilurgisertib (fraction)") # Poster Table 1: 'sigma_prop_zilurgisertib' = 16.7% CV (shrinkage 8%)
    propSd_hep <- 0.44; label("Proportional residual error for blood hepcidin (fraction)") # Poster Table 1: 'sigma_prop_hepcidin' = 44% CV (shrinkage 6%)
  })

  model({
    # 1. Derived bioavailability and covariate terms
    fdepot0 <- exp(lfdepot)
    k_fdepot_dose <- exp(lk_fdepot_dose)
    fdepot <- fdepot0 + (1 - fdepot0) * (1 - exp(-k_fdepot_dose * DOSE))

    ferritin_eff <- (FERRITIN_BL / 100)^cov_ferritin_bl_rbase

    # 2. Individual PK parameters
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    ka <- exp(lka + etalka)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    q2 <- exp(lq2)
    vp2 <- exp(lvp2)

    # 3. Individual PD parameters
    rbase_hv <- exp(lrbase_hv + etalrbase_hv)
    rbase_patient <- exp(lrbase_patient + etalrbase_patient)
    rbase <- (rbase_hv * (1 - DIS_MF) + rbase_patient * DIS_MF) * ferritin_eff
    amp <- exp(lamp + etalamp)
    tacro <- exp(ltacro + etaltacro)
    ke0 <- exp(lke0)
    slope <- (
      exp(lslope_hv) * (1 - DIS_MF) +
        exp(lslope_patient) * DIS_MF
    ) * exp(etalslope)
    pow_effect <- pow_effect_hv * (1 - DIS_MF) + pow_effect_patient * DIS_MF

    # 4. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # 5. ODE system (3-compartment PK with 1 transit compartment + effect compartment)
    d/dt(depot) <- -ka * depot
    d/dt(transit1) <- ka * depot - ka * transit1
    d/dt(central) <- ka * transit1 - kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    Cc <- central / vc
    d/dt(effect) <- ke0 * (Cc - effect)

    # 6. Bioavailability
    f(depot) <- fdepot

    # 7. PD observation and residual error models (Equations 2 and 3)
    ec_pos <- max(effect, 0)
    edrug <- exp(-slope * ec_pos^pow_effect)
    hep <- rbase * exp(amp * cos(2 * pi * (TCLOCK - tacro) / 24)) * edrug

    Cc ~ prop(propSd)
    hep ~ prop(propSd_hep)
  })
}
