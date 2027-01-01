Lu_2020_vismodegib_spasm_ctmm <- function() {
  description <- paste(
    "Continuous-time Markov model (CTMM) for the longitudinal ordered-categorical",
    "muscle-spasm adverse event (grade 0, 1 or pooled 2/3) of vismodegib in",
    "adults with operable basal cell carcinoma (Lu 2020). Three occupancy-",
    "probability states exchange by first-order transitions between neighbouring",
    "and non-neighbouring grades (0 <-> 1, 0 <-> 2/3, 1 <-> 2/3). Worsening",
    "transitions are linear in the unbound plasma vismodegib concentration",
    "(slopes with exponential IIV); recovery transitions are a baseline rate",
    "reduced linearly by the concentration and floored at zero. Unbound",
    "vismodegib is predicted by the",
    "Lu 2015 one-compartment population PK model with saturable fast-equilibrium",
    "binding to alpha-1-acid glycoprotein, held at its typical values (no PK",
    "IIV) as in the source analysis. Sibling of Lu_2020_vismodegib_spasm_po",
    "and Lu_2020_vismodegib_spasm_dtmm, fitted to the same weekly-spaced data.",
    sep = " "
  )
  reference <- paste(
    "Lu T, Yang Y, Jin JY, Kagedal M.",
    "Analysis of Longitudinal-Ordered Categorical Data for Muscle Spasm Adverse",
    "Event of Vismodegib: Comparison Between Different Pharmacometric Models.",
    "CPT Pharmacometrics Syst Pharmacol. 2020;9(2):96-105.",
    "doi:10.1002/psp4.12487.",
    "PK layer: Lu T, Wang B, Gao Y, Dresser M, Graham RA, Jin JY.",
    "CPT Pharmacometrics Syst Pharmacol. 2015;4(11):680-689,",
    "doi:10.1002/psp4.12039 (see modellib('Lu_2015_vismodegib')).",
    sep = " "
  )
  vignette <- "Lu_2020_vismodegib_spasm"
  units <- list(time = "day", dosing = "mg", concentration = "umol/L")

  paper_specific_parameters <- c(
    "lk_muscle_spasm_g1_g0",
    "lslp01_ae",
    "lslp02_ae",
    "lslp10_ae",
    "lslp20_ae"
  )

  compartmentData <- list(
    depot = list(analyte = "vismodegib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "vismodegib (total, bound + unbound)", units = "mg", specimen = "plasma", verified = TRUE),
    s_muscle_spasm_g0 = list(
      analyte = "probability of muscle spasm grade 0 (none)",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    s_muscle_spasm_g1 = list(
      analyte = "probability of muscle spasm grade 1",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    s_muscle_spasm_g23 = list(
      analyte = "probability of muscle spasm grade 2/3",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    AGE = list(
      description = "Subject age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on the apparent clearance of unbound vismodegib, (AGE / 60)^-0.527 (Model S1 'SAGE = THETA(9)*LOG(AGE/60)'). The source analysis used each patient's actual age.",
      source_name = "AGE"
    ),
    WT = list(
      description = "Baseline body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on the apparent central volume, (WT / 75)^0.66 (Model S1 'SWT = THETA(10)*LOG(BWT/75)'). The source analysis used each patient's baseline weight.",
      source_name = "BWT"
    ),
    AAG = list(
      description = "Plasma alpha-1-acid glycoprotein concentration, the binding protein of the saturable fast-equilibrium vismodegib binding.",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the binding quadratic structurally (Model S1 'T1 = BAAG - CTOT + KD'). AAG was not measured in the muscle-spasm study, so the source analysis set it to the typical value of 30 uM for every patient (Methods, Model structure). Units uM as in Lu 2015 (1 g/L ~ 24.4 uM).",
      source_name = "BAAG"
    ),
    DIS_HEALTHY = list(
      description = "Healthy-volunteer indicator (1 = healthy volunteer, 0 = patient).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (patient)",
      notes = "Carried from the Lu 2015 PK model (Model S1 'HV = 0; IF (PTS.EQ.0) HV = 1'), where it shifts ka and the Phase I relative bioavailability. Every subject of the muscle-spasm analysis was a patient (PTS = 1), so set DIS_HEALTHY = 0 to reproduce the source.",
      source_name = "PTS (inverted)"
    ),
    FORM_VISMO_PHASEI = list(
      description = "Vismodegib formulation indicator (1 = Phase I dry-blend capsule, 0 = Phase II / commercial wet-granulation capsule).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Phase II / commercial capsule, F = 1)",
      notes = "Carried from the Lu 2015 PK model (Model S1 'IF (FRMU.EQ.1) F1 = EXP(THETA(6)+HV*THETA(7))' and the ka shift THETA(8)). The muscle-spasm data set codes FRMU = 2 (Data S1), i.e. FORM_VISMO_PHASEI = 0.",
      source_name = "FRMU (FRMU == 1)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 74L,
    n_studies = 1L,
    age_range = "not reported in Lu 2020",
    weight_range = "not reported in Lu 2020",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in Lu 2020",
    disease_state = "Adults with operable basal cell carcinoma (phase II study SHH4812g, NCT01201915) followed by Mohs surgery.",
    dose_range = "Vismodegib 150 mg orally once daily in three intermittent regimens: 12 weeks on (cohort 1, n = 24); 12 weeks on / 24 weeks off (cohort 2, n = 25); 8 weeks on / 4 weeks off / 8 weeks on (cohort 3, n = 25). Each patient's dose was the individual average dose from pill counts (mean 136 mg).",
    regions = "not reported in Lu 2020",
    biomarkers = "Muscle spasm graded per NCI CTCAE v4.0 from patient-reported start and end dates of each episode; grades 2 and 3 pooled (only 3 of 74 patients had grade 3). Weekly-spaced data set (day 1 = week 0).",
    notes = "Muscle-spasm incidence 72-79% across cohorts; 2 of 74 patients discontinued for muscle spasm (Methods, Clinical study design). PK covariates were each patient's age and weight with AAG fixed at the typical 30 uM."
  )

  paper_specific_compartments <- c("s_muscle_spasm_g0", "s_muscle_spasm_g1", "s_muscle_spasm_g23", "muscle_spasm_grade")

  ini({
    # PK layer: Lu 2015 population PK at typical values, all FIXED in the
    # Lu 2020 control stream (Model S1 $THETA 1-10, identical in the PO, DTMM
    # and CTMM streams). No PK IIV was carried into the AE analysis.
    lka <- fixed(2.2); label("Log absorption rate constant, Phase II capsule in patients (1/day)") # Model S1 THETA(4) LN(KA) = 2.2 FIXED
    lcl <- fixed(7.19); label("Log apparent clearance of unbound vismodegib at AGE = 60 y (L/day)") # Model S1 THETA(1) LN(CL/F) = 7.19 FIXED
    lvc <- fixed(4.06); label("Log apparent central volume at WT = 75 kg (L)") # Model S1 THETA(2) LN(V/F) = 4.06 FIXED
    lkd_aag <- fixed(-2.88); label("Log dissociation constant of vismodegib-AAG binding (uM)") # Model S1 THETA(3) LN(KDAAG) = -2.88 FIXED
    cov_healthy_ka <- fixed(0.671); label("Additive effect of healthy-volunteer status on log ka (unitless)") # Model S1 THETA(5) population on Ka = 0.671 FIXED
    cov_form_phaseI_f <- fixed(-1.06); label("Log relative bioavailability of the Phase I capsule in patients (unitless)") # Model S1 THETA(6) LN(F1) = -1.06 FIXED
    cov_healthy_f <- fixed(0.881); label("Additive effect of healthy-volunteer status on log F of the Phase I capsule (unitless)") # Model S1 THETA(7) population on F = 0.881 FIXED
    cov_form_phaseI_ka <- fixed(-0.602); label("Additive effect of the Phase I capsule on log ka (unitless)") # Model S1 THETA(8) formulation on Ka = -0.602 FIXED
    cov_age_cl <- fixed(-0.527); label("Power exponent of AGE on unbound clearance; reference 60 y (unitless)") # Model S1 THETA(9) age on CL = -0.527 FIXED
    cov_wt_vc <- fixed(0.66); label("Power exponent of WT on central volume; reference 75 kg (unitless)") # Model S1 THETA(10) weight on V = 0.66 FIXED

    # Muscle-spasm CTMM, weekly-spaced data set (Table 1 'CTMM' rows;
    # Table S1c 'Weekly' column). Slopes and the baseline recovery rate were
    # estimated on the log scale (Table 1 footnote c; Model S1 THETA(12)-(16)).
    lslp01_ae <- log(0.053); label("Slope of unbound vismodegib on the grade 0 -> 1 transition rate (1/(day*uM))") # Table 1 CTMM Slope01 = 0.053 (Model S1 THETA(12) final -2.93)
    lslp10_ae <- log(32.14); label("Slope of unbound vismodegib reducing the grade 1 -> 0 recovery rate (1/uM)") # Table 1 CTMM Slope10 = 32.14 (Model S1 THETA(13) final 3.47)
    lslp02_ae <- log(0.014); label("Slope of unbound vismodegib on the grade 0 -> 2/3 transition rate (1/(day*uM))") # Table 1 CTMM Slope02 = 0.014 (Model S1 THETA(14) final -4.28)
    lslp20_ae <- log(8.94); label("Slope of unbound vismodegib reducing the grade 2/3 -> 0 recovery rate (1/uM)") # Table 1 CTMM Slope20 = 8.94 (Model S1 THETA(15) final 2.19)
    lk_muscle_spasm_g1_g0 <- log(0.115); label("Baseline grade 1 -> 0 recovery rate constant without drug, K10 (1/day)") # Table 1 CTMM K10 = 0.115 /day (Model S1 THETA(16) final -2.16)

    # IIV: Table 1 'CV%' values are SDs of eta (sqrt(omega)*100), so
    # omega = (CV/100)^2. Model S1 estimates two OMEGA BLOCK(2)s,
    # (slope01, slope02) and (slope10, slope20); their covariances are not
    # reported, so the blocks are carried as diagonal (see the vignette).
    etalslp01_ae ~ 0.7396 # Table 1 CTMM CV% (slope01) = 86.0 -> omega = 0.860^2
    etalslp10_ae ~ 0.950625 # Table 1 CTMM CV% (slope10) = 97.5 -> omega = 0.975^2
    etalslp02_ae ~ 2.140369 # Table 1 CTMM CV% (slope02) = 146.3 -> omega = 1.463^2
    etalslp20_ae ~ 0.646416 # Table 1 CTMM CV% (slope20) = 80.4 -> omega = 0.804^2
  })

  model({
    # Vismodegib molecular weight (Model S1 'MW = 421.3').
    mw_vismo <- 421.3

    # Individual PK parameters (Model S1 $PK). The 0 / 1 indicators reproduce
    # 'HV' (= DIS_HEALTHY) and 'FM' (= FORM_VISMO_PHASEI).
    ka <- exp(lka + cov_healthy_ka * DIS_HEALTHY + cov_form_phaseI_ka * FORM_VISMO_PHASEI)
    cl_unbound <- exp(lcl + cov_age_cl * log(AGE / 60))
    vc <- exp(lvc + cov_wt_vc * log(WT / 75))
    kdAAG <- exp(lkd_aag)
    F_rel <- exp(FORM_VISMO_PHASEI * (cov_form_phaseI_f + cov_healthy_f * DIS_HEALTHY))

    # Total plasma concentration (uM) from the total amount in mg, and the
    # unbound concentration from the fast-equilibrium binding quadratic
    # (Model S1 'CTOT', 'T1', 'U449').
    Cc <- central * 1000 / mw_vismo / vc
    bind_b <- AAG - Cc + kdAAG
    Cc_unbound <- (-bind_b + sqrt(bind_b * bind_b + 4 * Cc * kdAAG)) / 2

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - cl_unbound * Cc_unbound * mw_vismo / 1000
    f(depot) <- F_rel

    # Individual transition parameters (Model S1 $PK). The fixed relations
    # of Table 1 hold for every subject: slope12 = 0.1 x the TYPICAL slope01
    # (Model S1 'SLP12=0.1*EXP(MU_1)', no eta), K20 = K10 and K21 = 0.01 x K10.
    slp01 <- exp(lslp01_ae + etalslp01_ae)
    slp10 <- exp(lslp10_ae + etalslp10_ae)
    slp02 <- exp(lslp02_ae + etalslp02_ae)
    slp20 <- exp(lslp20_ae + etalslp20_ae)
    slp12 <- 0.1 * exp(lslp01_ae)
    lambda10_base <- exp(lk_muscle_spasm_g1_g0)
    lambda20_base <- lambda10_base
    lambda21 <- 0.01 * lambda10_base

    # Transition rate constants (Eqs. 11-13; Model S1 $DES). The drug driver
    # is the unbound plasma concentration (no biophase in the final CTMM).
    # Recovery rates are floored at zero ('IF (KT10.LT.0) KT10=0').
    lambda01 <- slp01 * Cc_unbound
    lambda02 <- slp02 * Cc_unbound
    lambda12 <- slp12 * Cc_unbound
    k_muscle_spasm_g1_g0 <- lambda10_base * (1 - slp10 * Cc_unbound)
    if (k_muscle_spasm_g1_g0 < 0) k_muscle_spasm_g1_g0 <- 0
    lambda20 <- lambda20_base * (1 - slp20 * Cc_unbound)
    if (lambda20 < 0) lambda20 <- 0

    # Occupancy probabilities of grade 0, 1 and 2/3 (Eqs. 8-10). Every
    # subject starts free of muscle spasm.
    s_muscle_spasm_g0(0) <- 1
    d/dt(s_muscle_spasm_g0) <- k_muscle_spasm_g1_g0 * s_muscle_spasm_g1 + lambda20 * s_muscle_spasm_g23 - (lambda01 + lambda02) * s_muscle_spasm_g0
    d/dt(s_muscle_spasm_g1) <- lambda01 * s_muscle_spasm_g0 + lambda21 * s_muscle_spasm_g23 - (k_muscle_spasm_g1_g0 + lambda12) * s_muscle_spasm_g1
    d/dt(s_muscle_spasm_g23) <- lambda02 * s_muscle_spasm_g0 + lambda12 * s_muscle_spasm_g1 - (lambda20 + lambda21) * s_muscle_spasm_g23

    # Ordinal output: rxode2 categories 1-3 = muscle spasm grade 0, 1 and
    # 2/3. The probabilities are bounded away from 0 as in Model S1
    # ('Y=1E-16+A(5)').
    p0 <- max(s_muscle_spasm_g0, 1e-16)
    p1 <- max(s_muscle_spasm_g1, 1e-16)
    p23 <- max(s_muscle_spasm_g23, 1e-16)
    muscle_spasm_grade ~ c(p0, p1)
  })
}
