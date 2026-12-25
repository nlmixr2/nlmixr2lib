Chigutsa_2020_abemaciclib_updated <- function() {
  description <- paste(
    "Semi-mechanistic population PK model of oral abemaciclib and its two",
    "active CYP3A metabolites M2 (N-desethylabemaciclib, LSN2839567) and",
    "M20 (hydroxyabemaciclib, LSN3106726), re-estimated after adding",
    "MONARCH 2 and two healthy-subject studies (Chigutsa 2020, Table S2).",
    "Parallel dual absorption: a lagged zero-order route straight into a",
    "well-stirred liver compartment, and a four-transit route whose last",
    "compartment forms M2 and M20 in the gut wall and feeds the liver",
    "through saturable (Michaelis-Menten) uptake. Hepatic first-pass and",
    "systemic elimination of all three moieties follow the well-stirred",
    "liver model (fixed unbound fractions and blood-to-plasma ratios,",
    "allometric hepatic blood flow, liver volume from body-surface area);",
    "parent distributes into two compartments, each metabolite into one",
    "(metabolite central volume fixed to the parent's). Between-subject",
    "variability on intrinsic clearance differs between patients and",
    "healthy subjects, and patients carry inter-occasion variability."
  )
  reference <- paste(
    "Chigutsa E, Kambhampati SRP, Karen Sykes A, Posada MM,",
    "van der Walt JS, Turner PK. Development and Application of a",
    "Mechanistic Population Modeling Approach to Describe Abemaciclib",
    "Pharmacokinetics. CPT Pharmacometrics Syst Pharmacol.",
    "2020;9(9):523-533. doi:10.1002/psp4.12544."
  )
  vignette <- "Chigutsa_2020_abemaciclib"
  units <- list(time = "h", dosing = "mg", concentration = "umol/L")

  # etaruv scales all three residual SDs (control stream:
  # Y = LOG(IPRED) + (EPS(prop) + EPS(add)/IPRED) * EXP(ETA(18))).
  # etalclint / etalclint_healthy are the patient and healthy-subject BSV on
  # the total intrinsic clearance, which has no single fixed effect of its
  # own (it is the sum of the two formation clearances).
  paper_specific_etas <- c("etaruv", "etalclint_healthy")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling to 70 kg: exponent 1 on the central and",
        "peripheral volumes (and so on the metabolite volumes), 0.75 on",
        "intercompartmental clearance, hepatic blood flow and all intrinsic",
        "clearances; also enters the body-surface area that sets the liver",
        "volume (supplementary control stream)."
      ),
      source_name = "WTE"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the DuBois body-surface area that sets the liver volume",
        "(Urata 1995 equation). The control stream imputes a missing height",
        "as the median, 164 cm."
      ),
      source_name = "HTE"
    ),
    AE_DIARRHEA = list(
      description = "Diarrhea indicator (onset-and-persist)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Additive shift of -1.28 on the logit of the fraction absorbed (Fa)",
        "(Table S2; its footnote d states an 8% decrease in Fa). In the source model the",
        "switch turns on at the first diarrhea event (or at baseline for",
        "pre-existing diarrhea) and stays on, so carry AE_DIARRHEA = 1 from",
        "first onset onwards."
      ),
      source_name = "SWITCH (from MOTIL / MDSFL)"
    ),
    FORM_ABEMACICLIB_C2 = list(
      description = "Abemaciclib 50 mg 50% w/w capsule (C2) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "1 = C2 capsule; 0 = otherwise. Multiplies the absorption lag time",
        "by (1 + 0.822). Reference formulations are the 25 mg / 150 mg",
        "drug-in-capsule (C1) and the oral solution."
      ),
      source_name = "FORMU == 3"
    ),
    FORM_ABEMACICLIB_C3 = list(
      description = "Abemaciclib 50 mg 25% w/w capsule (C3, commercial-equivalent) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "1 = C3 capsule; 0 = otherwise. Multiplies the absorption lag time",
        "by (1 + 1.06) and the maximum saturable absorption rate by",
        "(1 - 0.16). MONARCH 2 and MONARCH 3 used the C3 capsule."
      ),
      source_name = "FORMU == 4"
    ),
    DIS_HEALTHY = list(
      description = "Healthy-subject indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "1 = healthy subject; 0 = patient with cancer (control stream",
        "POPU = 1). Selects the between-subject variance of the total",
        "intrinsic clearance (41.2% CV healthy, 44.5% CV patients) and",
        "switches the inter-occasion variability off for healthy subjects.",
        "No fixed effect: the typical values are shared."
      ),
      source_name = "POPU (1 = patient)"
    ),
    OCC = list(
      description = "Dose occasion index for the inter-occasion variability on intrinsic clearance",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Integer 1-6 selecting one of six occasion-level etas (104.9% CV)",
        "that multiply the parent and both metabolite intrinsic clearances",
        "in patients. The paper does not define the occasions beyond the",
        "control-stream column OCC_DOSE; any other value carries no",
        "inter-occasion term, as in the control stream."
      ),
      source_name = "OCC_DOSE"
    )
  )

  paper_specific_parameters <- c(

    "bpr_m2",

    "bpr_m20"

  )

  compartmentData <- list(
    depot = list(analyte = "abemaciclib", units = "umol", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "abemaciclib", units = "umol", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "abemaciclib", units = "umol", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "abemaciclib", units = "umol", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "abemaciclib", units = "umol", specimen = "administration site", verified = TRUE),
    liver = list(analyte = "abemaciclib", units = "umol", specimen = "tissue", verified = TRUE),
    central = list(analyte = "abemaciclib", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "abemaciclib", units = "umol", specimen = "plasma", verified = TRUE),
    liver_m2 = list(analyte = "M2 (N-desethylabemaciclib)", units = "umol", specimen = "tissue", verified = TRUE),
    central_m2 = list(analyte = "M2 (N-desethylabemaciclib)", units = "umol", specimen = "plasma", verified = TRUE),
    liver_m20 = list(analyte = "M20 (hydroxyabemaciclib)", units = "umol", specimen = "tissue", verified = TRUE),
    central_m20 = list(analyte = "M20 (hydroxyabemaciclib)", units = "umol", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 991,
    n_studies = 12,
    age_range = "24-91 years",
    weight_range = "36.0-175.1 kg",
    disease_state = paste(
      "Patients with advanced cancer (solid tumors, relapsed or refractory",
      "mantle cell lymphoma, HR+/HER2- advanced or metastatic breast cancer",
      "on abemaciclib plus fulvestrant) and healthy subjects."
    ),
    dose_range = paste(
      "Abemaciclib 50-275 mg orally, single dose or every 12 h (MONARCH 2:",
      "150 or 200 mg every 12 h with 50 mg dose reductions), as oral",
      "solution or C1 / C2 / C3 capsules; plus an intravenous 13C8-",
      "abemaciclib tracer in the absolute-bioavailability study (JPBS)."
    ),
    regions = "Multinational.",
    notes = paste(
      "The model-development data set (486 individuals from 9 studies,",
      "Table 1) augmented with healthy-subject studies JPBU (30) and JPBV",
      "(10 with PK) and MONARCH 2 (JPBL, 465 with PK) (Table S1); n_subjects",
      "is the sum of the 'n with PK' counts. Parameters were re-estimated",
      "without further model development and used, without re-estimation,",
      "to predict MONARCH 3 (JPBM)."
    )
  )

  ini({
    logitfa <- logit(0.92); label("Fraction of dose entering the gut, Fa, logit scale (unitless)") # Table S2: THETA1 'Fraction of dose entering gut compartment, Fa' = 0.92
    logitfdepot <- logit(0.493); label("Fraction of Fa absorbed via the transit route, logit scale (unitless)") # Table S2: THETA12 = 0.493
    ltmax_abs <- log(94.1); label("Maximum saturable absorption rate from the last transit compartment, ka,max (umol/h)") # Table S2: THETA2 ka,max = 94.1 umol/h
    lkt_abs <- log(53.6); label("Amount in the last transit compartment giving half-maximal absorption, Km (umol)") # Table S2: THETA18 Km = 53.6 umol
    lmtt <- log(1.54); label("Mean transit time of the transit route (h)") # Table S2: THETA3 MTT = 1.54 h
    lvc <- log(549); label("Central volume for 70 kg (L)") # Table S2: THETA4 central volume = 549 L
    lq <- log(4.37); label("Intercompartmental clearance for 70 kg (L/h)") # Table S2: THETA5 = 4.37 L/h
    lvp <- log(174); label("Peripheral volume for 70 kg (L)") # Table S2: THETA6 peripheral volume = 174 L
    ld1 <- log(2.84); label("Duration of the zero-order absorption route into the liver (h)") # Table S2: THETA7 zero-order absorption duration = 2.84 h
    ltlag <- log(1.71); label("Lag time of the zero-order absorption route (h)") # Table S2: THETA9 absorption lag time = 1.71 h
    lkgutex_m2 <- log(0.347); label("Rate constant of gut-wall formation of M2 from the last transit compartment (1/h)") # Table S2: THETA8 = 0.347 /h
    lkgutex_m20 <- log(0.259); label("Rate constant of gut-wall formation of M20 from the last transit compartment (1/h)") # Table S2: THETA15 = 0.259 /h
    lclint_form_m2 <- log(285); label("Unbound hepatic intrinsic clearance of abemaciclib forming M2, 70 kg (L/h)") # Table S2: THETA10 'CLint to form M2 in liver' = 285 L/h
    lclint_form_m20 <- log(819); label("Unbound hepatic intrinsic clearance of abemaciclib forming M20, 70 kg (L/h)") # Table S2: THETA11 'CLint to form M20 in liver' = 819 L/h
    lclint_m2 <- log(259); label("Unbound hepatic intrinsic clearance of M2, 70 kg (L/h)") # Table S2: THETA13 'CLint of M2 in liver' = 259 L/h
    lclint_m20 <- log(452); label("Unbound hepatic intrinsic clearance of M20, 70 kg (L/h)") # Table S2: THETA14 'CLint of M20 in liver' = 452 L/h
    boxcox_ld1 <- 0.292; label("Box-Cox shape of the zero-order-duration random effect (unitless)") # Table S2: THETA16 = 0.292
    e_ae_diarrhea_fa <- -1.28; label("Additive effect of diarrhea on logit(Fa) (unitless)") # Table S2: THETA17 diarrhea effect on Fa = -1.28 (footnote d: logit scale)
    e_form_c2_tlag <- 0.822; label("Fractional increase in lag time for the C2 capsule (unitless)") # Table S2: THETA19 = 0.822 (footnote e)
    e_form_c3_tlag <- 1.06; label("Fractional increase in lag time for the C3 capsule (unitless)") # Table S2: THETA20 = 1.06 (footnote e)
    e_form_c3_tmax_abs <- -0.16; label("Fractional change in ka,max for the C3 capsule (unitless)") # Table S2: THETA21 = -0.16 (footnote f)
    fu <- fixed(0.027); label("Fraction unbound of abemaciclib in plasma (unitless)") # control stream: FU = 0.027 (measured)
    bpr <- fixed(0.84); label("Blood-to-plasma concentration ratio of abemaciclib (unitless)") # control stream: EH uses FU/0.84
    fu_m2 <- fixed(0.107); label("Fraction unbound of M2 in plasma (unitless)") # control stream: FUMET2 = 0.107 (measured)
    bpr_m2 <- fixed(0.815); label("Blood-to-plasma concentration ratio of M2 (unitless)") # control stream: EHEP_MET2 uses FUMET2/0.815
    fu_m20 <- fixed(0.064); label("Fraction unbound of M20 in plasma (unitless)") # control stream: FUM20 = 0.064 (measured)
    bpr_m20 <- fixed(0.728); label("Blood-to-plasma concentration ratio of M20 (unitless)") # control stream: EHEP_M20 uses FUM20/0.728

    # IIV: omega^2 = log(1 + CV^2) from the Table S2 %CV (footnote a).
    etaltmax_abs ~ 0.316342 # Table S2: omega(1,1) ka,max 61.0% CV
    etald1 + etalmtt ~ c(2.78995, 0.381398, 0.46459) # Table S2: zero-order duration 390.9% CV, MTT 76.9% CV, correlation 0.335
    etalvc ~ 0.401597 # Table S2: omega(10,10) central volume 70.3% CV
    etalclint ~ 0.180674 # Table S2: omega(25,25) total CLint BSV in patients 44.5% CV
    etalclint_healthy ~ 0.156785 # Table S2: omega(17,17) total CLint BSV in healthy subjects 41.2% CV
    etaiov_clint_1 ~ 0.742128 # Table S2: omega(19,19) CLint WSV in patients 104.9% CV
    etaiov_clint_2 ~ fixed(0.742128) # Table S2: omega(20,20), SAME as omega(19,19)
    etaiov_clint_3 ~ fixed(0.742128) # Table S2: omega(21,21), SAME as omega(19,19)
    etaiov_clint_4 ~ fixed(0.742128) # Table S2: omega(22,22), SAME as omega(19,19)
    etaiov_clint_5 ~ fixed(0.742128) # Table S2: omega(23,23), SAME as omega(19,19)
    etaiov_clint_6 ~ fixed(0.742128) # Table S2: omega(24,24), SAME as omega(19,19)
    etalclint_m2 + etalclint_m20 ~ c(0.0946054, 0.0827482, 0.0934621) # Table S2: CLint of M2 31.5% CV, of M20 31.3% CV, correlation 0.88
    etalogitfa ~ fixed(0.005) # Table S2: omega(4,4) Fa 7.1% (OMEGA 0.005, not estimated; footnote b)
    etalogitfdepot ~ fixed(0.005) # Table S2: omega(9,9) transit fraction 7.1% (OMEGA 0.005, not estimated)
    etalkt_abs ~ fixed(0.005) # Table S2: omega(15,15) Km 7.1% (OMEGA 0.005, not estimated)
    etalq ~ fixed(0.005) # Table S2: omega(13,13) Q 7.1% (OMEGA 0.005, not estimated)
    etalvp ~ fixed(0.005) # Table S2: omega(14,14) peripheral volume 7.1% (OMEGA 0.005, not estimated)
    etaltlag ~ fixed(0.005) # Table S2: omega(16,16) lag time 7.1% (OMEGA 0.005, not estimated)
    etalkgutex_m2 ~ fixed(0.005) # Table S2: omega(11,11) gut M2 formation 7.1% (OMEGA 0.005, not estimated)
    etalkgutex_m20 ~ fixed(0.005) # Table S2: omega(12,12) gut M20 formation 7.1% (OMEGA 0.005, not estimated)
    etalclint_form_m2 ~ fixed(0.005) # control stream: ETA(5) on CLint forming M2, OMEGA 0.005, not estimated (not listed in Table S2)
    etalclint_form_m20 ~ fixed(0.005) # control stream: ETA(8) on CLint forming M20, OMEGA 0.005, not estimated (not listed in Table S2)
    etaruv ~ 0.357909 # Table S2: omega(18,18) interindividual variability for residual error 65.6% CV

    # Residual error on log concentration (umol/L); see model() for the form.
    expSd <- 0.170; label("Proportional (log-scale) residual error SD, abemaciclib (unitless)") # Table S2: delta(1,1) proportional error parent drug (oral) 17.0%
    addSd <- fixed(0.000001); label("Additive residual error, abemaciclib (umol/L)") # Table S2: delta(6,6) additive error parent (oral) 0.000001 umol/L (not estimated)
    expSd_m2 <- 0.157; label("Proportional (log-scale) residual error SD, M2 (unitless)") # Table S2: delta(2,2) proportional error M2 15.7%
    addSd_m2 <- fixed(0.000001); label("Additive residual error, M2 (umol/L)") # Table S2: delta(7,7) additive error M2 0.000001 umol/L (not estimated)
    expSd_m20 <- 0.104; label("Proportional (log-scale) residual error SD, M20 (unitless)") # Table S2: delta(3,3) proportional error M20 10.4%
    addSd_m20 <- fixed(0.000001); label("Additive residual error, M20 (umol/L)") # Table S2: delta(8,8) additive error M20 0.000001 umol/L (not estimated)
  })

  model({
    # Doses are in mg; the model runs in umol (abemaciclib 506.6 g/mol,
    # consistent with the paper's 91.1 umol/h = 46.2 mg/h).
    mw <- 0.5066 # mg/umol

    # Body-surface area (DuBois, as written in the control stream), liver
    # volume (Urata 1995, L) and hepatic blood flow (1.35 L/min at 70 kg).
    bsa <- WT^0.4245 * HT^0.725 * 0.007184
    vliv <- (706.2 * bsa + 2.4) / 1000
    qh <- 1.35 * 60 * (WT / 70)^0.75

    # ---- Absorption ----
    fa <- expit(logitfa + etalogitfa + e_ae_diarrhea_fa * AE_DIARRHEA)
    fdepot <- expit(logitfdepot + etalogitfdepot)
    tmax_abs <- exp(ltmax_abs + etaltmax_abs) * (1 + e_form_c3_tmax_abs * FORM_ABEMACICLIB_C3)
    kt_abs <- exp(lkt_abs + etalkt_abs)
    mtt <- exp(lmtt + etalmtt)
    ktr_abs <- (4 + 1) / mtt
    bc_d1 <- (exp(etald1)^boxcox_ld1 - 1) / boxcox_ld1
    d1 <- exp(ld1 + bc_d1)
    tlag <- exp(ltlag + etaltlag) * (1 + e_form_c2_tlag * FORM_ABEMACICLIB_C2) *
      (1 + e_form_c3_tlag * FORM_ABEMACICLIB_C3)
    kgutex_m2 <- exp(lkgutex_m2 + etalkgutex_m2)
    kgutex_m20 <- exp(lkgutex_m20 + etalkgutex_m20)

    # ---- Distribution (metabolite volumes fixed to the parent's) ----
    vc <- exp(lvc + etalvc) * (WT / 70)
    vp <- exp(lvp + etalvp) * (WT / 70)
    q <- exp(lq + etalq) * (WT / 70)^0.75
    vc_m2 <- vc
    vc_m20 <- vc

    # ---- Intrinsic clearance random effects ----
    # Patients: BSV + inter-occasion term; healthy subjects: BSV only.
    patient <- 1 - DIS_HEALTHY
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    oc6 <- (OCC == 6)
    iov_clint <- patient * (oc1 * etaiov_clint_1 + oc2 * etaiov_clint_2 +
      oc3 * etaiov_clint_3 + oc4 * etaiov_clint_4 + oc5 * etaiov_clint_5 +
      oc6 * etaiov_clint_6)
    bsv_clint <- patient * etalclint + DIS_HEALTHY * etalclint_healthy

    # ---- Well-stirred liver: parent ----
    clint_form_m2 <- exp(lclint_form_m2 + etalclint_form_m2) * exp(bsv_clint + iov_clint) * (WT / 70)^0.75
    clint_form_m20 <- exp(lclint_form_m20 + etalclint_form_m20) * exp(bsv_clint + iov_clint) * (WT / 70)^0.75
    clint <- clint_form_m2 + clint_form_m20
    eh <- clint * (fu / bpr) / (qh + clint * fu / bpr)
    eh_form_m2 <- eh * clint_form_m2 / clint
    eh_form_m20 <- eh * clint_form_m20 / clint

    # ---- Well-stirred liver: metabolites (inter-occasion term only) ----
    clint_m2 <- exp(lclint_m2 + etalclint_m2) * (WT / 70)^0.75 * exp(iov_clint)
    clint_m20 <- exp(lclint_m20 + etalclint_m20) * (WT / 70)^0.75 * exp(iov_clint)
    eh_m2 <- clint_m2 * (fu_m2 / bpr_m2) / (qh + clint_m2 * fu_m2 / bpr_m2)
    eh_m20 <- clint_m20 * (fu_m20 / bpr_m20) / (qh + clint_m20 * fu_m20 / bpr_m20)

    # ---- ODEs (amounts in umol) ----
    abs_sat <- tmax_abs * transit4 / (kt_abs + transit4)
    d/dt(depot) <- -ktr_abs * depot
    d/dt(transit1) <- ktr_abs * depot - ktr_abs * transit1
    d/dt(transit2) <- ktr_abs * transit1 - ktr_abs * transit2
    d/dt(transit3) <- ktr_abs * transit2 - ktr_abs * transit3
    d/dt(transit4) <- ktr_abs * transit3 - abs_sat - kgutex_m2 * transit4 - kgutex_m20 * transit4
    d/dt(liver) <- abs_sat + qh / vc * central - qh * (1 - eh) / vliv * liver -
      qh * eh_form_m2 / vliv * liver - qh * eh_form_m20 / vliv * liver
    d/dt(central) <- qh * (1 - eh) / vliv * liver - qh / vc * central -
      q / vc * central + q / vp * peripheral1
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    d/dt(liver_m2) <- kgutex_m2 * transit4 + qh * eh_form_m2 / vliv * liver +
      qh / vc_m2 * central_m2 - qh * (1 - eh_m2) / vliv * liver_m2 - qh * eh_m2 / vliv * liver_m2
    d/dt(central_m2) <- qh * (1 - eh_m2) / vliv * liver_m2 - qh / vc_m2 * central_m2
    d/dt(liver_m20) <- kgutex_m20 * transit4 + qh * eh_form_m20 / vliv * liver +
      qh / vc_m20 * central_m20 - qh * (1 - eh_m20) / vliv * liver_m20 - qh * eh_m20 / vliv * liver_m20
    d/dt(central_m20) <- qh * (1 - eh_m20) / vliv * liver_m20 - qh / vc_m20 * central_m20

    # Each oral dose is entered twice with the same amt (mg): once into depot
    # (transit route) and once into liver with rate = -2 (lagged zero-order
    # route). An intravenous dose (mg) goes into central.
    f(depot) <- fa * fdepot / mw
    f(liver) <- fa * (1 - fdepot) / mw
    alag(liver) <- tlag
    dur(liver) <- d1
    f(central) <- 1 / mw

    # ---- Observations (umol/L) ----
    Cc <- central / vc
    Cc_m2 <- central_m2 / vc_m2
    Cc_m20 <- central_m20 / vc_m20

    # The source fits log concentrations with
    #   Y = LOG(IPRED) + (EPS(prop) + EPS(add) / IPRED) * EXP(ETA(18)),
    # i.e. a log-scale SD of sqrt(prop^2 + add^2 / IPRED^2) * exp(eta).
    # The prediction is floored at 1e-8 umol/L, as in the control stream.
    cfl <- Cc
    if (cfl < 1e-8) cfl <- 1e-8
    cfl_m2 <- Cc_m2
    if (cfl_m2 < 1e-8) cfl_m2 <- 1e-8
    cfl_m20 <- Cc_m20
    if (cfl_m20 < 1e-8) cfl_m20 <- 1e-8
    sdCc <- sqrt(expSd^2 + addSd^2 / cfl^2) * exp(etaruv)
    sdCc_m2 <- sqrt(expSd_m2^2 + addSd_m2^2 / cfl_m2^2) * exp(etaruv)
    sdCc_m20 <- sqrt(expSd_m20^2 + addSd_m20^2 / cfl_m20^2) * exp(etaruv)
    Cc ~ lnorm(sdCc)
    Cc_m2 ~ lnorm(sdCc_m2)
    Cc_m20 ~ lnorm(sdCc_m20)
  })
}
