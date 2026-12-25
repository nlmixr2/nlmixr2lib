Chigutsa_2020_abemaciclib <- function() {
  description <- paste(
    "Semi-mechanistic population PK model of oral abemaciclib and its two",
    "active CYP3A metabolites M2 (N-desethylabemaciclib, LSN2839567) and",
    "M20 (hydroxyabemaciclib, LSN3106726) in 421 cancer patients and 65",
    "healthy subjects (Chigutsa 2020, model-development fit, Table 2).",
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
        "Additive shift of -0.417 on the logit of the fraction absorbed (Fa),",
        "a 6% decrease in Fa (Table 2 footnote d). In the source model the",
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
        "by (1 + 0.846). Reference formulations are the 25 mg / 150 mg",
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
        "by (1 + 0.968) and the maximum saturable absorption rate by",
        "(1 - 0.513)."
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
        "intrinsic clearance (44.9% CV healthy, 57.9% CV patients) and",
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
        "Integer 1-6 selecting one of six occasion-level etas (68.1% CV)",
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
    n_subjects = 486,
    n_studies = 9,
    age_range = "24-89 years",
    weight_range = "37.2-175.1 kg",
    sex_female_pct = 75.3,
    race_ethnicity = "White 84% (Results); Japanese patients in study JPBC",
    disease_state = paste(
      "421 patients with advanced cancer (solid tumors, relapsed or",
      "refractory mantle cell lymphoma, HR+/HER2- metastatic breast cancer)",
      "and 65 healthy subjects."
    ),
    dose_range = paste(
      "Abemaciclib 50-275 mg orally, single dose or every 12 h, as oral",
      "solution or C1 / C2 / C3 capsules; plus an intravenous 13C8-",
      "abemaciclib tracer in the absolute-bioavailability study (JPBS)."
    ),
    regions = "Multinational (United States, Europe, Japan).",
    notes = paste(
      "Seven phase I and two phase II studies (JPBA, JPBB, JPBC, JPBD, JPBE,",
      "JPBF, JPBG, JPBN = MONARCH 1, JPBS; Table 1): 8633 abemaciclib, 8637",
      "M2 and 8570 M20 concentrations. 86.6% patients with cancer."
    )
  )

  ini({
    logitfa <- logit(0.868); label("Fraction of dose entering the gut, Fa, logit scale (unitless)") # Table 2: 'Fraction of dose entering gut compartment, Fa' = 0.868
    logitfdepot <- logit(0.458); label("Fraction of Fa absorbed via the transit route, logit scale (unitless)") # Table 2: 'Fraction of Fa absorbed via transit compartment' = 0.458
    ltmax_abs <- log(91.1); label("Maximum saturable absorption rate from the last transit compartment, ka,max (umol/h)") # Table 2: ka,max = 91.1 umol/h
    lkt_abs <- log(52.7); label("Amount in the last transit compartment giving half-maximal absorption, Km (umol)") # Table 2: Km for saturable absorption = 52.7 umol
    lmtt <- log(1.44); label("Mean transit time of the transit route (h)") # Table 2: MTT = 1.44 h
    lvc <- log(588); label("Central volume for 70 kg (L)") # Table 2: central volume = 588 L
    lq <- log(4.57); label("Intercompartmental clearance for 70 kg (L/h)") # Table 2: intercompartmental clearance = 4.57 L/h
    lvp <- log(159); label("Peripheral volume for 70 kg (L)") # Table 2: peripheral volume = 159 L
    ld1 <- log(3.18); label("Duration of the zero-order absorption route into the liver (h)") # Table 2: zero-order absorption duration = 3.18 h
    ltlag <- log(1.74); label("Lag time of the zero-order absorption route (h)") # Table 2: absorption lag time = 1.74 h
    lkgutex_m2 <- log(0.361); label("Rate constant of gut-wall formation of M2 from the last transit compartment (1/h)") # Table 2: rate constant for formation of M2 from gut = 0.361 /h
    lkgutex_m20 <- log(0.284); label("Rate constant of gut-wall formation of M20 from the last transit compartment (1/h)") # Table 2: rate constant for formation of M20 from gut = 0.284 /h
    lclint_form_m2 <- log(280); label("Unbound hepatic intrinsic clearance of abemaciclib forming M2, 70 kg (L/h)") # Table 2: 'CLint to form M2 in liver' = 280 L/h
    lclint_form_m20 <- log(705); label("Unbound hepatic intrinsic clearance of abemaciclib forming M20, 70 kg (L/h)") # Table 2: 'CLint to form M20 in liver' = 705 L/h
    lclint_m2 <- log(254); label("Unbound hepatic intrinsic clearance of M2, 70 kg (L/h)") # Table 2: 'CLint of M2 in liver' = 254 L/h
    lclint_m20 <- log(431); label("Unbound hepatic intrinsic clearance of M20, 70 kg (L/h)") # Table 2: 'CLint of M20 in liver' = 431 L/h
    boxcox_ld1 <- 0.19; label("Box-Cox shape of the zero-order-duration random effect (unitless)") # Table 2: Box-Cox shape for zero-order duration ETAs = 0.19
    e_ae_diarrhea_fa <- -0.417; label("Additive effect of diarrhea on logit(Fa) (unitless)") # Table 2: diarrhea effect on Fa = -0.417 (footnote d: logit scale)
    e_form_c2_tlag <- 0.846; label("Fractional increase in lag time for the C2 capsule (unitless)") # Table 2: C2 formulation on absorption lag = 0.846 (footnote e)
    e_form_c3_tlag <- 0.968; label("Fractional increase in lag time for the C3 capsule (unitless)") # Table 2: C3 formulation on absorption lag = 0.968 (footnote e)
    e_form_c3_tmax_abs <- -0.513; label("Fractional change in ka,max for the C3 capsule (unitless)") # Table 2: formulation on ka,max = -0.513 (footnote f)
    fu <- fixed(0.027); label("Fraction unbound of abemaciclib in plasma (unitless)") # control stream: FU = 0.027 (measured)
    bpr <- fixed(0.84); label("Blood-to-plasma concentration ratio of abemaciclib (unitless)") # control stream: EH uses FU/0.84
    fu_m2 <- fixed(0.107); label("Fraction unbound of M2 in plasma (unitless)") # control stream: FUMET2 = 0.107 (measured)
    bpr_m2 <- fixed(0.815); label("Blood-to-plasma concentration ratio of M2 (unitless)") # control stream: EHEP_MET2 uses FUMET2/0.815
    fu_m20 <- fixed(0.064); label("Fraction unbound of M20 in plasma (unitless)") # control stream: FUM20 = 0.064 (measured)
    bpr_m20 <- fixed(0.728); label("Blood-to-plasma concentration ratio of M20 (unitless)") # control stream: EHEP_M20 uses FUM20/0.728

    # IIV: omega^2 = log(1 + CV^2) from the Table 2 %CV (footnote a).
    etaltmax_abs ~ 0.468458 # Table 2: ka,max 77.3% CV
    etald1 + etalmtt ~ c(3.73061, 0.590996, 0.416709) # Table 2: zero-order duration 638% CV, MTT 71.9% CV, correlation 0.474
    etalvc ~ 0.385668 # Table 2: central volume 68.6% CV
    etalclint ~ 0.289112 # Table 2: total CLint BSV in patients 57.9% CV
    etalclint_healthy ~ 0.183655 # Table 2: total CLint BSV in healthy subjects 44.9% CV
    etaiov_clint_1 ~ 0.381009 # Table 2: CLint WSV in patients 68.1% CV
    etaiov_clint_2 ~ fixed(0.381009) # control stream OMEGA BLOCK(1) SAME
    etaiov_clint_3 ~ fixed(0.381009) # control stream OMEGA BLOCK(1) SAME
    etaiov_clint_4 ~ fixed(0.381009) # control stream OMEGA BLOCK(1) SAME
    etaiov_clint_5 ~ fixed(0.381009) # control stream OMEGA BLOCK(1) SAME
    etaiov_clint_6 ~ fixed(0.381009) # control stream OMEGA BLOCK(1) SAME
    etalclint_m2 + etalclint_m20 ~ c(0.161745, 0.148967, 0.166044) # Table 2: CLint of M2 41.9% CV, of M20 42.5% CV, correlation 0.909
    etalogitfa ~ fixed(0.005) # Table 2: Fa 7.08% (OMEGA 0.005, not estimated; footnote b)
    etalogitfdepot ~ fixed(0.005) # Table 2: transit fraction 7.08% (OMEGA 0.005, not estimated)
    etalkt_abs ~ fixed(0.005) # Table 2: Km 7.08% (OMEGA 0.005, not estimated)
    etalq ~ fixed(0.005) # Table 2: Q 7.08% (OMEGA 0.005, not estimated)
    etalvp ~ fixed(0.005) # Table 2: peripheral volume 7.08% (OMEGA 0.005, not estimated)
    etaltlag ~ fixed(0.005) # Table 2: lag time 7.08% (OMEGA 0.005, not estimated)
    etalkgutex_m2 ~ fixed(0.005) # Table 2: gut M2 formation 7.08% (OMEGA 0.005, not estimated)
    etalkgutex_m20 ~ fixed(0.005) # Table 2: gut M20 formation 7.08% (OMEGA 0.005, not estimated)
    etalclint_form_m2 ~ fixed(0.005) # control stream: ETA(5) on CLint forming M2, OMEGA 0.005, not estimated
    etalclint_form_m20 ~ fixed(0.005) # control stream: ETA(8) on CLint forming M20, OMEGA 0.005, not estimated
    etaruv ~ 0.189669 # Table 2: interindividual variability for residual error 45.7% CV

    # Residual error on log concentration (umol/L); see model() for the form.
    expSd <- 0.217; label("Proportional (log-scale) residual error SD, abemaciclib (unitless)") # Table 2: proportional error parent drug (oral) 21.7%
    addSd <- 0.000758; label("Additive residual error, abemaciclib (umol/L)") # Table 2: additive error parent (oral) 0.000758 umol/L
    expSd_m2 <- 0.219; label("Proportional (log-scale) residual error SD, M2 (unitless)") # Table 2: proportional error M2 21.9%
    addSd_m2 <- 0.00122; label("Additive residual error, M2 (umol/L)") # Table 2: additive error M2 0.00122 umol/L
    expSd_m20 <- 0.138; label("Proportional (log-scale) residual error SD, M20 (unitless)") # Table 2: proportional error M20 13.8%
    addSd_m20 <- 0.00154; label("Additive residual error, M20 (umol/L)") # Table 2: additive error M20 0.00154 umol/L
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
