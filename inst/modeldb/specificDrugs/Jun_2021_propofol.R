Jun_2021_propofol <- function() {
  description <- paste(
    "Pharmacodynamic sigmoid Emax (logistic) model for the probability of",
    "loss of consciousness (LOC) versus propofol effect-site concentration",
    "(Ce, ug/mL) during target-controlled-infusion (TCI) induction, fit",
    "jointly across three arms of a single trial (Jun 2021): patients with",
    "normal kidney function (Control), end-stage kidney disease patients under",
    "general anesthesia (ESKD), and ESKD patients who additionally received a",
    "cervical epidural block (ESKD-CEB), 15 per arm. Each arm has its own",
    "effect-site concentration at 50% probability of LOC (Ce50 = 4.56 / 3.75 /",
    "3.21 ug/mL for Control / ESKD / ESKD-CEB) and the three arms share one",
    "Hill exponent gamma = 6.21. The arm is selected by the mutually-exclusive",
    "STUDYARM_CONTROL / STUDYARM_ESKD / STUDYARM_ESKD_CEB indicators.",
    "Propofol PK is not fit in the source paper -- the per-record effect-site",
    "propofol concentration is supplied as the time-varying covariate CEFFECT",
    "(driven by the Schnider 1998/1999 TCI controller in the source study).",
    "NONMEM Bernoulli LAPLACE likelihood in the source paper, with the IIV of",
    "Ce50 fixed at zero; this implementation exposes the typical-value",
    "probability of LOC with a placeholder additive residual error (see",
    "vignette Assumptions and deviations), following the Koo_2012_propofol.R /",
    "Shin_2014_sevoflurane.R and Komatsu_2016_penicillinG_clinical_success.R",
    "precedents.",
    sep = " "
  )
  reference <- paste(
    "Jun MR, Kim MG, Han KS, Park JE, Cho HB, Park SY, Song S, Yoo JH,",
    "Chung JW, Kim SH. (2021). Potency of propofol for inducing loss of",
    "consciousness in end-stage kidney disease patients.",
    "PLoS ONE 16(8):e0254520. doi:10.1371/journal.pone.0254520.",
    sep = " "
  )
  vignette <- "Jun_2021_propofol"
  units <- list(
    time = "min",
    dosing = "(not applicable; effect-site propofol concentration is supplied as the time-varying covariate CEFFECT)",
    concentration = "ug/mL (propofol effect-site concentration via CEFFECT)"
  )

  covariateData <- list(
    CEFFECT = list(
      description = "Time-varying propofol effect-site concentration (ug/mL) supplied as the PD driver of the sigmoid Emax probability of LOC",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "For this model the canonical effect-site PD driver CEFFECT carries",
        "the propofol effect-site concentration in ug/mL. In the source study,",
        "CEFFECT is the Ce delivered and predicted by the Schnider 1998/1999",
        "propofol TCI controller (Orchestra Base Primea pump), started at 0.5",
        "ug/mL and increased in 0.5 ug/mL increments every 3 min until the",
        "patient stopped responding to a verbal command (Jun 2021 Study",
        "procedure). Observed Ce at LOC was 4.3 +/- 0.9, 3.7 +/- 0.9 and 3.3",
        "+/- 1.0 ug/mL for the Control, ESKD and ESKD-CEB arms (Jun 2021",
        "Results / Table 2). For downstream simulations, users supply CEFFECT",
        "from a Schnider-style TCI simulation, from a propofol PK + effect-site",
        "model in the registry (e.g. modellib('Knibbe_2005_propofol_human')",
        "chained with an external effect-site link), or from observed plasma",
        "concentrations equilibrated with an effect-site rate constant."
      ),
      source_name = "CE"
    ),
    STUDYARM_CONTROL = list(
      description = "Indicator (1/0) that the subject is in the Control arm (normal kidney function)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (the ESKD and ESKD-CEB arms)",
      notes = paste(
        "Mutually exclusive with STUDYARM_ESKD and STUDYARM_ESKD_CEB; exactly",
        "one is 1 per subject. Selects the Control-arm Ce50 (ec50_control =",
        "4.56 ug/mL). Control arm = 15 patients with normal kidney function",
        "scheduled for elective surgery (Jun 2021 Patient population). Derived",
        "in the source data from the GRP column (GRP = 0)."
      ),
      source_name = "GRP == 0"
    ),
    STUDYARM_ESKD = list(
      description = "Indicator (1/0) that the subject is in the ESKD arm (end-stage kidney disease, general anesthesia)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (the Control and ESKD-CEB arms)",
      notes = paste(
        "Mutually exclusive with STUDYARM_CONTROL and STUDYARM_ESKD_CEB;",
        "exactly one is 1 per subject. Selects the ESKD-arm Ce50 (ec50_eskd =",
        "3.75 ug/mL). ESKD arm = 15 end-stage kidney disease patients who",
        "received general anesthesia (Jun 2021 Patient population). Derived in",
        "the source data from the GRP column (GRP = 1)."
      ),
      source_name = "GRP == 1"
    ),
    STUDYARM_ESKD_CEB = list(
      description = "Indicator (1/0) that the subject is in the ESKD-CEB arm (end-stage kidney disease plus cervical epidural block)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (the Control and ESKD arms)",
      notes = paste(
        "Mutually exclusive with STUDYARM_CONTROL and STUDYARM_ESKD; exactly",
        "one is 1 per subject. Selects the ESKD-CEB-arm Ce50 (ec50_eskd_ceb =",
        "3.21 ug/mL). ESKD-CEB arm = 15 end-stage kidney disease patients who",
        "received a cervical epidural block (15 ml of 0.45% ropivacaine at",
        "C7-T1) and monitored anesthesia care (Jun 2021 Patient population /",
        "Study procedure). Derived in the source data from the GRP column",
        "(GRP = 2)."
      ),
      source_name = "GRP == 2"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 45L,
    n_studies = 1L,
    n_arms = 3L,
    age_range = paste(
      "arm means +/- SD: Control 49.7 +/- 9.5, ESKD 59.1 +/- 13.9,",
      "ESKD-CEB 66.1 +/- 11.6 years (Jun 2021 Table 1)"
    ),
    weight_range = paste(
      "arm means +/- SD: Control 68.4 +/- 12.6, ESKD 56.4 +/- 9.9,",
      "ESKD-CEB 52.4 +/- 11.0 kg (Jun 2021 Table 1)"
    ),
    sex_female_pct = 100 * (7 + 9 + 8) / 45,
    disease_state = paste(
      "Three arms (15 each): (1) Control -- patients with normal kidney",
      "function scheduled for elective surgery under general anesthesia;",
      "(2) ESKD -- end-stage kidney disease patients presenting for",
      "arteriovenous fistula surgery under general anesthesia; (3) ESKD-CEB --",
      "ESKD patients who received a cervical epidural block and monitored",
      "anesthesia care. All ESKD patients were dialyzed the day before",
      "surgery. Exclusion: neurological / psychological disease, liver",
      "function abnormality, BMI >= 30, hearing impairment, soybean or",
      "propofol / local-anesthetic allergy, kidney transplantation, or",
      "CNS-active medication."
    ),
    dose_range = paste(
      "Propofol effect-site TCI (Orchestra Base Primea pump, Fresenius Vial,",
      "France) with the Schnider 1998/1999 PK + effect-site model; target Ce",
      "started at 0.5 ug/mL and increased in 0.5 ug/mL increments every 3 min",
      "until loss of consciousness (no response to the verbal command 'open",
      "your eyes'). Total propofol at LOC (median, IQR): Control 124.0",
      "(99.2-152.0), ESKD 94.5 (68.5-120.0), ESKD-CEB 81.0 (62.3-95.0) mg",
      "(Jun 2021 Table 2)."
    ),
    regions = "Korea (single-centre)",
    notes = paste(
      "Prospective study, ESKD enrolment October 2016 - April 2018;",
      "registered on the International Clinical Trials Registry Platform",
      "(Ref. 2016-05-006-003). Effect-site Ce at LOC (mean +/- SD): Control",
      "4.3 +/- 0.9, ESKD 3.7 +/- 0.9, ESKD-CEB 3.3 +/- 1.0 ug/mL (Results);",
      "median (IQR) Ce at LOC: 4.0 (3.5-5.0), 4.0 (3.0-4.0), 3.0 (2.5-3.5)",
      "ug/mL (Table 2). BIS at LOC median (IQR): 77 (68-81), 71 (65-77), 73",
      "(68-84). PD parameters estimated with NONMEM 7 level 3 LIKELIHOOD",
      "LAPLACE METHOD=conditional; the IIV of Ce50 was fixed at zero",
      "(Methods)."
    )
  )

  paper_specific_compartments <- c("prob_loc")

  ini({
    # Arm-specific typical effect-site Ce50 (ug/mL). Jun 2021 fit three
    # INDEPENDENT Ce50 THETAs selected by the GRP data column (supplement S1
    # $PRED: IF(GRP.EQ.0) CE50=TH1*EXP(ETA(1)); IF(GRP.EQ.1) CE50=TH2*EXP(ETA(2));
    # IF(GRP.EQ.2) CE50=TH3*EXP(ETA(3))). THETA is on the natural scale with
    # exponential IIV, so the typical value takes the bare 'ec50' stem (not
    # 'lec50'). Final estimates and %RSE are the Fig 2 inset table; the
    # abstract restates 4.56 / 3.75 / 3.21.
    ec50_control <- 4.56
    label("Effect-site propofol Ce50 for the Control arm (ug/mL)")
    # Jun 2021 Fig 2 inset: Control Ce50 = 4.56 ug/mL (%RSE 8.97); abstract.

    ec50_eskd <- 3.75
    label("Effect-site propofol Ce50 for the ESKD arm (ug/mL)")
    # Jun 2021 Fig 2 inset: ESRD Ce50 = 3.75 ug/mL (%RSE 7.47); abstract.

    ec50_eskd_ceb <- 3.21
    label("Effect-site propofol Ce50 for the ESKD-CEB arm (ug/mL)")
    # Jun 2021 Fig 2 inset: ESRD-CEB Ce50 = 3.21 ug/mL (%RSE 10.09); abstract.

    # Shared Hill exponent (gamma). Supplement S1 $PRED GAM=TH4*EXP(ETA(4)),
    # $THETA (1, 3): natural-scale THETA, so the bare 'hill' stem per the
    # 2026-12-01 scale ruling. gamma IIV is 0 FIX in the control stream.
    hill <- 6.21
    label("Shared Hill exponent gamma of the probability-of-LOC sigmoid (unitless)")
    # Jun 2021 Fig 2 inset: gamma = 6.21 (shared across all three arms).

    # IIV: the Methods state 'The IIV (random inter-individual effect) of the
    # Ce50 was fixed at zero' and no final IIV value is reported; Fig 2 shows
    # deterministic typical-value sigmoid curves. The model therefore carries
    # no eta. (The supplement control stream lists $OMEGA 0.2 as INITIAL
    # estimates for the three Ce50 etas and 0 FIX for the gamma eta; the
    # printed-text statement that the final Ce50 IIV was fixed at zero governs.
    # See vignette Assumptions and deviations.)

    # Residual-error placeholder. Jun 2021's likelihood is Bernoulli (NONMEM
    # LIKELIHOOD LAPLACE METHOD=conditional), which nlmixr2 / rxode2 do not
    # natively express for a probability output; the typical-value probability
    # is emitted with a tiny fixed placeholder additive residual, mirroring
    # Komatsu_2016_penicillinG_clinical_success.R. See vignette 'Assumptions
    # and deviations'.
    addSd_prob_loc <- fixed(0.001)
    label("Placeholder additive residual SD on the typical-value probability of LOC; the source likelihood is Bernoulli; NOT from Jun 2021 (fraction)")
  })

  model({
    # 1. Per-record effect-site propofol concentration (ug/mL).
    conc <- CEFFECT

    # 2. Arm-specific Ce50 selected by the mutually-exclusive STUDYARM_
    #    indicators (exactly one is 1 per subject), reproducing the source
    #    GRP-conditional selection.
    ec50 <- ec50_control * STUDYARM_CONTROL +
      ec50_eskd * STUDYARM_ESKD +
      ec50_eskd_ceb * STUDYARM_ESKD_CEB

    # 3. Sigmoid Emax probability of loss of consciousness. Jun 2021 eq1 and
    #    supplement S1 $PRED: PROB = CE**GAM / (CE50**GAM + CE**GAM), with
    #    IPRED = PROB for DV = 1 (LOC). P rises monotonically from 0 at Ce = 0
    #    to 1 as Ce -> infinity, with P = 0.5 at Ce = Ce50.
    prob_loc <- conc^hill / (ec50^hill + conc^hill)

    # 4. Observation. Placeholder additive residual on the typical-value
    #    probability; see ini() and vignette 'Assumptions and deviations'.
    prob_loc ~ add(addSd_prob_loc)
  })
}
