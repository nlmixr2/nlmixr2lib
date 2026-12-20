Chae_2024_rocuronium <- function() {
  description <- paste(
    "Population PKPD model for rocuronium-induced neuromuscular blockade",
    "and intraoperative motor-evoked potential (MEP) amplitudes in 100",
    "adults undergoing brain tumor removal surgery under",
    "propofol/remifentanil total intravenous anesthesia (Chae 2024).",
    "Two-compartment rocuronium PK and an effect-site equilibration rate",
    "constant ke0 are fixed from Kleijn 2011 (Supplement Table S1; Q =",
    "0.22 L/min matching the Kleijn 2011 Asian value). Effect-site",
    "rocuronium concentration (uM) drives five simultaneous inhibitory",
    "sigmoid Emax PD outputs: the train-of-four first-twitch ratio T1/Tc",
    "(t1tc, fraction) and peak-to-peak MEP amplitudes (uV) in four",
    "muscles -- deltoid, abductor pollicis brevis, tibialis anterior, and",
    "abductor hallucis. Each muscle baseline MEP amplitude carries both",
    "between-subject variability and per-channel within-subject",
    "variability nested on MEP_CHANNEL. Dosing is in umol into the",
    "central compartment (0.6 mg/kg rocuronium bromide converted with",
    "salt MW 609.70 g/mol). Companion model Chae_2024_rocuronium_mepcv.R",
    "encodes the separate bi-exponential within-subject MEP CV regression.",
    sep = " "
  )
  reference <- paste(
    "Chae D, Kim HC, Park HH, Yoo J, Park YG, Kwak KW, Kim D, Park J,",
    "Han DW. Quantitative Analysis of the Effect of Neuromuscular",
    "Blockade on Motor-Evoked Potentials in Patients Undergoing Brain",
    "Tumor Removal Surgery: A Prospective, Single-Arm, Open-Label",
    "Observational Study. J Clin Med. 2024;13(15):4281.",
    "doi:10.3390/jcm13154281. PMID: 39124548. PMCID: PMC11312558.",
    "Rocuronium PK structure and parameters adapted from Kleijn HJ,",
    "Zollinger DP, van den Heuvel MW, Kerbusch T (2011) Br J Clin",
    "Pharmacol 72(3):415-433 (doi:10.1111/j.1365-2125.2011.04000.x);",
    "see modellib('Kleijn_2011_sugammadex_rocuronium').",
    sep = " "
  )
  vignette <- "Chae_2024_rocuronium"
  units <- list(
    time = "min",
    dosing = "umol",
    concentration = "umol/L"
  )

  compartmentData <- list(
    central = list(
      analyte = "rocuronium",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "rocuronium",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    effect = list(
      analyte = "rocuronium",
      units = "umol/L",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    MEP_CHANNEL = list(
      description = "Intraoperative MEP subdermal recording electrode / channel identifier within a patient (1, 2, ...)",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Simultaneous subdermal recording channels per muscle within a",
        "subject (Chae 2024 Figure 2B-C and Table 2 'SD of WSV').",
        "Consumed by the ini() nesting syntax",
        "'etaiov_le0_mep_<muscle> ~ SD^2 | MEP_CHANNEL', giving each",
        "recording channel its own log-normal deviation on baseline MEP",
        "amplitude mu0. Not referenced in model(). As with MD_CATHETER,",
        "rxode2 draws one eta per (subject, channel) pair only when at",
        "least one subject carries two or more MEP_CHANNEL levels; when",
        "simulating a single channel per subject, include an evid = 2",
        "record with a second MEP_CHANNEL level on one subject and",
        "verify with assertDrawsPerLevel().",
        sep = " "
      ),
      source_name = "recording electrode"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 100L,
    n_studies = 1L,
    age_range = ">= 19 years (adult inclusion criterion; summary statistics not reported in Table 1)",
    weight_range = "mean 64 +/- 12 kg (Table 1)",
    sex_female_pct = 59.0,
    race_ethnicity = "Not reported (single-centre Korean surgical cohort, Seoul)",
    disease_state = "Adults (ASA Physical Status I-III) undergoing brain tumor removal surgery under propofol/remifentanil total intravenous anesthesia with intraoperative MEP monitoring",
    dose_range = "Single intubating IV bolus of rocuronium bromide 0.6 mg/kg",
    regions = "South Korea (Yonsei University Gangnam Severance Hospital, Seoul; NCT04768400)",
    notes = paste(
      "Baseline demographics from Table 1 (100 enrolled of 102 screened;",
      "41 male, 59 female; height 163 +/- 8 cm; BMI 24 +/- 4 kg/m^2;",
      "concomitant disease: hypertension 31%, diabetes mellitus 13%,",
      "chronic kidney disease 4%, coronary artery disease 3%; anesthesia",
      "duration 397 +/- 186 min; surgical position: supine 54%, left",
      "lateral decubitus 28%, right lateral decubitus 15%, prone 3%;",
      "anesthetic infusion rates: propofol 6.6 +/- 1.6 mg/kg/h,",
      "remifentanil 8.8 +/- 2.3 ug/kg/h, phenylephrine 12.7 +/- 13.9",
      "ug/kg/h). No covariates were retained in the final PD model",
      "(Results Section 3.2). Fitted in Monolix 2023R1 with rocuronium",
      "PK fixed from Supplement Table S1 (adapted from Kleijn 2011).",
      sep = " "
    )
  )

  ini({
    # Rocuronium 2-compartment PK + effect compartment (Supplement Table S1,
    # adapted from Kleijn 2011; held constant during PD estimation).
    lcl  <- fixed(log(0.27)); label("Rocuronium elimination clearance CL; from Kleijn 2011 (L/min)")                  # Supplement Table S1: CL = 0.27 L/min
    lvc  <- fixed(log(4.73)); label("Rocuronium central volume of distribution V; from Kleijn 2011 (L)")             # Supplement Table S1: V = 4.73 L
    lq   <- fixed(log(0.22)); label("Rocuronium intercompartmental distribution clearance Q; from Kleijn 2011 (L/min)") # Supplement Table S1: Q = 0.22 L/min
    lvp  <- fixed(log(6.76)); label("Rocuronium peripheral volume of distribution V2; from Kleijn 2011 (L)")         # Supplement Table S1: V2 = 6.76 L
    lke0 <- fixed(log(0.13)); label("Rocuronium effect-site equilibration rate constant ke0; from Kleijn 2011 (1/min)") # Supplement Table S1: ke0 = 0.13 /min

    # PK BSV (Supplement Table S1; Monolix log-normal SD squared to variance).
    # ke0 carries no random effect ('-' in Supplement Table S1).
    etalcl ~ fixed(0.32^2) # Supplement Table S1: CL random effect SD = 0.32
    etalvc ~ fixed(0.24^2) # Supplement Table S1: V random effect SD = 0.24
    etalq  ~ fixed(0.32^2) # Supplement Table S1: Q random effect SD = 0.32
    etalvp ~ fixed(0.42^2) # Supplement Table S1: V2 random effect SD = 0.42

    # PD fixed effects: T1/Tc inhibitory sigmoid Emax (Table 2; Eq. S4)
    lec50_t1tc <- log(2.69); label("Rocuronium effect-site EC50 for T1/Tc suppression (uM)") # Table 2: T1/Tc EC50 = 2.69 uM (RSE 2.62%)
    hill_t1tc  <- 2.23;      label("Hill exponent for T1/Tc suppression (unitless)")         # Table 2: T1/Tc Hill coefficient = 2.23 (RSE 4.98%)

    # PD fixed effects: Deltoid MEP amplitude (Table 2; Eq. S5)
    le0_mep_deltoid   <- log(366);  label("Baseline unblocked MEP amplitude in deltoid muscle (uV)")        # Table 2: Del Baseline mu = 366 uV (RSE 10.5%)
    lec50_mep_deltoid <- log(3.05); label("Rocuronium effect-site EC50 for deltoid MEP suppression (uM)")   # Table 2: Del EC50 = 3.05 uM (RSE 7.06%)
    hill_mep_deltoid  <- 2.67;      label("Hill exponent for deltoid MEP suppression (unitless)")           # Table 2: Del Hill coefficient = 2.67 (RSE 6.31%)

    # PD fixed effects: Abductor pollicis brevis (APB) MEP amplitude (Table 2; Eq. S5)
    le0_mep_abductor_pollicis_brevis   <- log(1520); label("Baseline unblocked MEP amplitude in abductor pollicis brevis muscle (uV)")      # Table 2: APB Baseline mu = 1520 uV (RSE 9.62%)
    lec50_mep_abductor_pollicis_brevis <- log(2.64); label("Rocuronium effect-site EC50 for abductor pollicis brevis MEP suppression (uM)") # Table 2: APB EC50 = 2.64 uM (RSE 7.92%)
    hill_mep_abductor_pollicis_brevis  <- 2.03;      label("Hill exponent for abductor pollicis brevis MEP suppression (unitless)")         # Table 2: APB Hill coefficient = 2.03 (RSE 8.03%)

    # PD fixed effects: Tibialis anterior (TA) MEP amplitude (Table 2; Eq. S5)
    le0_mep_tibialis_anterior   <- log(738);  label("Baseline unblocked MEP amplitude in tibialis anterior muscle (uV)")      # Table 2: TA Baseline mu = 738 uV (RSE 11.2%)
    lec50_mep_tibialis_anterior <- log(2.46); label("Rocuronium effect-site EC50 for tibialis anterior MEP suppression (uM)") # Table 2: TA EC50 = 2.46 uM (RSE 7.62%)
    hill_mep_tibialis_anterior  <- 2.43;      label("Hill exponent for tibialis anterior MEP suppression (unitless)")         # Table 2: TA Hill coefficient = 2.43 (RSE 9.22%)

    # PD fixed effects: Abductor hallucis (AH) MEP amplitude (Table 2; Eq. S5)
    le0_mep_abductor_hallucis   <- log(737);  label("Baseline unblocked MEP amplitude in abductor hallucis muscle (uV)")      # Table 2: AH Baseline mu = 737 uV (RSE 11.7%)
    lec50_mep_abductor_hallucis <- log(1.83); label("Rocuronium effect-site EC50 for abductor hallucis MEP suppression (uM)") # Table 2: AH EC50 = 1.83 uM (RSE 12.6%)
    hill_mep_abductor_hallucis  <- 1.59;      label("Hill exponent for abductor hallucis MEP suppression (unitless)")         # Table 2: AH Hill coefficient = 1.59 (RSE 7.56%)

    # PD BSV (Table 2 'SD of BSV'; Monolix log-normal SD squared to variance)
    etalec50_t1tc ~ 0.153^2 # Table 2: T1/Tc 'SD of BSV' EC50 = 0.153 (RSE 17.7%)
    etahill_t1tc  ~ 0.39^2  # Table 2: T1/Tc 'SD of BSV' Hill = 0.39 (RSE 12.2%)

    etale0_mep_deltoid   ~ 0.976^2 # Table 2: Del 'SD of BSV' Baseline = 0.976 (RSE 7.77%)
    etalec50_mep_deltoid ~ 0.59^2  # Table 2: Del 'SD of BSV' EC50 = 0.59 (RSE 9.36%)
    etahill_mep_deltoid  ~ 0.485^2 # Table 2: Del 'SD of BSV' Hill = 0.485 (RSE 10.5%)

    etale0_mep_abductor_pollicis_brevis   ~ 0.883^2 # Table 2: APB 'SD of BSV' Baseline = 0.883 (RSE 7.8%)
    etalec50_mep_abductor_pollicis_brevis ~ 0.647^2 # Table 2: APB 'SD of BSV' EC50 = 0.647 (RSE 9.86%)
    etahill_mep_abductor_pollicis_brevis  ~ 0.678^2 # Table 2: APB 'SD of BSV' Hill = 0.678 (RSE 8.95%)

    etale0_mep_tibialis_anterior   ~ 1.07^2  # Table 2: TA 'SD of BSV' Baseline = 1.07 (RSE 8.37%)
    etalec50_mep_tibialis_anterior ~ 0.648^2 # Table 2: TA 'SD of BSV' EC50 = 0.648 (RSE 9.62%)
    etahill_mep_tibialis_anterior  ~ 0.808^2 # Table 2: TA 'SD of BSV' Hill = 0.808 (RSE 8.47%)

    etale0_mep_abductor_hallucis   ~ 1.09^2  # Table 2: AH 'SD of BSV' Baseline = 1.09 (RSE 8.79%)
    etalec50_mep_abductor_hallucis ~ 1.03^2  # Table 2: AH 'SD of BSV' EC50 = 1.03 (RSE 11.7%)
    etahill_mep_abductor_hallucis  ~ 0.596^2 # Table 2: AH 'SD of BSV' Hill = 0.596 (RSE 11.2%)

    # PD within-subject (per-channel) variability on baseline MEP amplitude
    # (Table 2 'SD of WSV'; Figure 2C per-electrode curves).
    etaiov_le0_mep_deltoid                  ~ 0.0436^2 | MEP_CHANNEL # Table 2: Del 'SD of WSV' Baseline = 0.0436 (RSE 57.0%)
    etaiov_le0_mep_abductor_pollicis_brevis ~ 0.0549^2 | MEP_CHANNEL # Table 2: APB 'SD of WSV' Baseline = 0.0549 (RSE 17.1%)
    etaiov_le0_mep_tibialis_anterior        ~ 0.0915^2 | MEP_CHANNEL # Table 2: TA 'SD of WSV' Baseline = 0.0915 (RSE 13.8%)
    etaiov_le0_mep_abductor_hallucis        ~ 0.124^2  | MEP_CHANNEL # Table 2: AH 'SD of WSV' Baseline = 0.124 (RSE 12.4%)

    # Residual error: not reported for any endpoint in Chae 2024; held at 0.
    addSd_t1tc                         <- fixed(0); label("Additive residual SD on T1/Tc; not reported in source (fraction)")                              # Not reported in Chae 2024
    addSd_mep_deltoid                  <- fixed(0); label("Additive residual SD on deltoid MEP amplitude; not reported in source (uV)")                    # Not reported in Chae 2024
    addSd_mep_abductor_pollicis_brevis <- fixed(0); label("Additive residual SD on abductor pollicis brevis MEP amplitude; not reported in source (uV)")   # Not reported in Chae 2024
    addSd_mep_tibialis_anterior        <- fixed(0); label("Additive residual SD on tibialis anterior MEP amplitude; not reported in source (uV)")          # Not reported in Chae 2024
    addSd_mep_abductor_hallucis        <- fixed(0); label("Additive residual SD on abductor hallucis MEP amplitude; not reported in source (uV)")          # Not reported in Chae 2024
  })

  model({
    # Individual PK parameters (Supplement Table S1)
    cl  <- exp(lcl  + etalcl)
    vc  <- exp(lvc  + etalvc)
    q   <- exp(lq   + etalq)
    vp  <- exp(lvp  + etalvp)
    ke0 <- exp(lke0)

    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # Rocuronium 2-compartment PK + effect-site concentration (Supplement Eqs. S1-S3)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1
    Cc <- central / vc
    d/dt(effect)      <- ke0 * (Cc - effect)

    # Individual PD parameters (Table 2; Monolix log-normal IIV, plus per-channel WSV on mu0)
    ec50_t1tc   <- exp(lec50_t1tc + etalec50_t1tc)
    hill_t1tc_i <- hill_t1tc * exp(etahill_t1tc)

    e0_mep_deltoid     <- exp(le0_mep_deltoid + etale0_mep_deltoid + etaiov_le0_mep_deltoid)
    ec50_mep_deltoid   <- exp(lec50_mep_deltoid + etalec50_mep_deltoid)
    hill_mep_deltoid_i <- hill_mep_deltoid * exp(etahill_mep_deltoid)

    e0_mep_abductor_pollicis_brevis     <- exp(le0_mep_abductor_pollicis_brevis + etale0_mep_abductor_pollicis_brevis + etaiov_le0_mep_abductor_pollicis_brevis)
    ec50_mep_abductor_pollicis_brevis   <- exp(lec50_mep_abductor_pollicis_brevis + etalec50_mep_abductor_pollicis_brevis)
    hill_mep_abductor_pollicis_brevis_i <- hill_mep_abductor_pollicis_brevis * exp(etahill_mep_abductor_pollicis_brevis)

    e0_mep_tibialis_anterior     <- exp(le0_mep_tibialis_anterior + etale0_mep_tibialis_anterior + etaiov_le0_mep_tibialis_anterior)
    ec50_mep_tibialis_anterior   <- exp(lec50_mep_tibialis_anterior + etalec50_mep_tibialis_anterior)
    hill_mep_tibialis_anterior_i <- hill_mep_tibialis_anterior * exp(etahill_mep_tibialis_anterior)

    e0_mep_abductor_hallucis     <- exp(le0_mep_abductor_hallucis + etale0_mep_abductor_hallucis + etaiov_le0_mep_abductor_hallucis)
    ec50_mep_abductor_hallucis   <- exp(lec50_mep_abductor_hallucis + etalec50_mep_abductor_hallucis)
    hill_mep_abductor_hallucis_i <- hill_mep_abductor_hallucis * exp(etahill_mep_abductor_hallucis)

    # Guard against tiny negative ODE solver undershoot before fractional Hill power
    ce_pos <- max(effect, 0)

    # Inhibitory sigmoid Emax PD outputs (Supplement Eqs. S4-S5)
    t1tc                         <- 1 / (1 + (ce_pos / ec50_t1tc)^hill_t1tc_i)
    mep_deltoid                  <- e0_mep_deltoid / (1 + (ce_pos / ec50_mep_deltoid)^hill_mep_deltoid_i)
    mep_abductor_pollicis_brevis <- e0_mep_abductor_pollicis_brevis / (1 + (ce_pos / ec50_mep_abductor_pollicis_brevis)^hill_mep_abductor_pollicis_brevis_i)
    mep_tibialis_anterior        <- e0_mep_tibialis_anterior / (1 + (ce_pos / ec50_mep_tibialis_anterior)^hill_mep_tibialis_anterior_i)
    mep_abductor_hallucis        <- e0_mep_abductor_hallucis / (1 + (ce_pos / ec50_mep_abductor_hallucis)^hill_mep_abductor_hallucis_i)

    t1tc                         ~ add(addSd_t1tc)
    mep_deltoid                  ~ add(addSd_mep_deltoid)
    mep_abductor_pollicis_brevis ~ add(addSd_mep_abductor_pollicis_brevis)
    mep_tibialis_anterior        ~ add(addSd_mep_tibialis_anterior)
    mep_abductor_hallucis        ~ add(addSd_mep_abductor_hallucis)
  })
}
