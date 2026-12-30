Lu_2020_vismodegib_spasm_po <- function() {
  description <- paste(
    "Proportional-odds (PO) model for the longitudinal ordered-categorical",
    "muscle-spasm adverse event (grade 0, 1 or pooled 2/3) of vismodegib in",
    "adults with operable basal cell carcinoma (Lu 2020). The cumulative logits",
    "of grade >= 1 and grade >= 2/3 are a baseline plus a linear drug effect",
    "(slope with exponential IIV) of the unbound vismodegib concentration in an",
    "effect (biophase) compartment. Unbound vismodegib is predicted by the",
    "Lu 2015 one-compartment population PK model with saturable fast-equilibrium",
    "binding to alpha-1-acid glycoprotein, held at its typical values (no PK",
    "IIV) as in the source analysis. Sibling of Lu_2020_vismodegib_spasm_dtmm",
    "and Lu_2020_vismodegib_spasm_ctmm, fitted to the same weekly-spaced data.",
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
    "b1_ae",
    "b2b1_ae",
    "lslp_ae"
  )

  compartmentData <- list(
    depot = list(analyte = "vismodegib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "vismodegib (total, bound + unbound)", units = "mg", specimen = "plasma", verified = TRUE),
    effect = list(
      analyte = "vismodegib (unbound, biophase)",
      units = "umol/L",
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

  paper_specific_compartments <- c("muscle_spasm_grade")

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

    # Muscle-spasm PO model, weekly-spaced data set (Table 1 'PO' rows;
    # Table S1a 'Weekly' column).
    lke0 <- log(0.034); label("Effect-compartment equilibration rate constant ke0 (1/day)") # Table 1 PO keo = 0.034 /day (estimated as log; Model S1 THETA(11) final -3.38)
    b1_ae <- -4.03; label("Baseline cumulative logit of muscle spasm grade >= 1 (unitless)") # Table 1 PO B1 = -4.03
    b2b1_ae <- -4.33; label("Increment from the grade >= 1 to the grade >= 2/3 baseline cumulative logit, B2 - B1; constrained negative (unitless)") # Table 1 PO B2-B1 = -4.33
    lslp_ae <- log(20.0); label("Slope of the effect-site unbound vismodegib effect on both cumulative logits (1/uM)") # Table 1 PO Slope = 20.0

    # Table 1 'CV% (slope)' = 78.9 is the SD of eta derived as sqrt(omega)*100
    # (Table 1 footnote a), so omega = 0.789^2. SLP = THETA(14)*EXP(ETA(1)).
    etalslp_ae ~ 0.622521 # Table 1 PO CV% (slope) = 78.9 -> omega = 0.789^2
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

    ke0 <- exp(lke0)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - cl_unbound * Cc_unbound * mw_vismo / 1000
    # Biophase driven by the unbound plasma concentration (Eq. 1; Model S1
    # 'DADT(4) = KE0*U449 - KE0*A(4)'); the state is a concentration in uM.
    d/dt(effect) <- ke0 * (Cc_unbound - effect)
    f(depot) <- F_rel

    # Proportional-odds model (Eqs. 2-6; Model S1 $ERROR). The same slope
    # shifts both cumulative logits (the PO assumption).
    slp_ae <- exp(lslp_ae + etalslp_ae)
    eff_ae <- slp_ae * effect
    lgt1 <- b1_ae + eff_ae
    lgt2 <- b1_ae + b2b1_ae + eff_ae
    pge1 <- expit(lgt1)
    pge2 <- expit(lgt2)
    p0 <- 1 - pge1
    p1 <- pge1 - pge2
    p23 <- pge2

    # Ordinal likelihood: rxode2 numbers the categories 1-3, i.e. muscle
    # spasm grade 0, 1 and 2/3 (the source codes DV = 0, 1, 2 or 3 with 2
    # and 3 sharing P23).
    muscle_spasm_grade ~ c(p0, p1)
  })
}
