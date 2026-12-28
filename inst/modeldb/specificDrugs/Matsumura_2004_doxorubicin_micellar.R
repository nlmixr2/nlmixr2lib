Matsumura_2004_doxorubicin_micellar <- function() {
  description <- paste(
    "Three-compartment pharmacokinetic model of total plasma doxorubicin",
    "(micelle-entrapped plus released) after intravenous infusion of NK911, a",
    "PEG-poly(aspartic acid) block-copolymer micelle encapsulating",
    "doxorubicin, in adults with refractory solid tumours (Matsumura 2004",
    "phase I). Matsumura 2004 fitted each patient individually in WinNonlin",
    "(three-compartment model with zero-order infusion input and elimination",
    "from the central compartment) and reported only dose-group means +/- SD,",
    "so there is no between-subject variability and no residual-error",
    "magnitude: every parameter is fixed at the 50 mg/m^2 group (n = 11, the",
    "recommended phase II dose) summary and the proportional residual SD is",
    "fixed at zero. CL and V1 are the Table 4 group means; the two",
    "intercompartmental clearances and peripheral volumes, which the paper does",
    "not tabulate, are back-solved so that the model reproduces the Table 4",
    "t1/2alpha, t1/2beta, t1/2gamma and Vss exactly. All states are per kg body",
    "weight (amounts in mg/kg doxorubicin equivalent, volumes in L/kg), as the",
    "paper reports its parameters per kg."
  )
  reference <- paste(
    "Matsumura Y, Hamaguchi T, Ura T, Muro K, Yamada Y, Shimada Y, Shirao K,",
    "Okusaka T, Ueno H, Ikeda M, Watanabe N (2004). Phase I clinical trial and",
    "pharmacokinetic evaluation of NK911, a micelle-encapsulated doxorubicin.",
    "Br J Cancer 91(10):1775-1781. doi:10.1038/sj.bjc.6602204"
  )
  vignette <- "Matsumura_2004_doxorubicin_micellar"
  units <- list(time = "h", dosing = "mg/kg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(analyte = "doxorubicin", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "doxorubicin", units = "mg/kg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "doxorubicin", units = "mg/kg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 23,
    n_studies = 1,
    age_range = "48-72 years (median 61.5)",
    sex_female_pct = 34.8,
    race_ethnicity = "Japanese (single centre, National Cancer Center Hospital, Tokyo)",
    disease_state = paste(
      "Metastatic or recurrent solid tumours refractory to conventional",
      "chemotherapy: pancreas 7, colorectal 7, oesophagus 3, gall bladder 3,",
      "stomach 2, leiomyosarcoma 1; ECOG PS 0 (n = 6) or 1 (n = 17); no prior",
      "anthracycline."
    ),
    dose_range = paste(
      "NK911 6, 12, 24, 36, 50 or 67 mg/m^2 doxorubicin equivalent, infused",
      "intravenously at 10 mg/min (58 s to 12 min 15 s) every 3 weeks"
    ),
    regions = "Japan",
    notes = paste(
      "Table 1: 23 patients, 15 male / 8 female, age median 61.5 (range",
      "48-72) years, 0-6 prior chemotherapy regimens (median 2). Body weight",
      "and body-surface area are not reported. Dose-group sizes (Table 4): 6",
      "(n = 1), 12 (n = 1), 24 (n = 1), 36 (n = 3), 50 (n = 11), 67 (n = 6)",
      "mg/m^2. The packaged typical values are the 50 mg/m^2 group means.",
      "Plasma doxorubicin was measured by HPLC with fluorescence detection",
      "and is the total concentration (micelle-entrapped and nonencapsulated)."
    )
  )

  ini({
    # Table 4, NK911 50 mg/m^2 row (n = 11): CLtot 6.7 +/- 1.1 mL/min/kg,
    # V1 0.167 +/- 0.035 L/kg. The model runs in hours: CL = 6.7 * 60 / 1000
    # = 0.402 L/h/kg.
    lcl <- fixed(log(0.402)); label("Clearance CL (L/h/kg)") # Table 4, 50 mg/m^2 'CLtot (ml min-1 kg-1)' = 6.7, x 60 / 1000
    lvc <- fixed(log(0.167)); label("Central volume of distribution V1 (L/kg)") # Table 4, 50 mg/m^2 'V1 (l kg-1)' = 0.167

    # Matsumura 2004 fitted the micro-constants per patient (Methods,
    # Pharmacokinetic analysis) but Table 4 prints only half-lives and Vss.
    # With CL and V1 fixed above, the four remaining micro-constants are the
    # unique positive solution of the three eigenvalue relations of the
    # mammillary three-compartment system (t1/2alpha = 7.5 min, t1/2beta =
    # 2.8 h, t1/2gamma = 64.2 h, Table 4) and V1 * (1 + k12/k21 + k13/k31) =
    # Vss = 14.9 L/kg (Table 4): k12 = 1.556481, k21 = 0.350470, k13 =
    # 1.471823, k31 = 0.017568 1/h. Q = k12 * V1, Vp = Q / k21, Q2 = k13 * V1,
    # Vp2 = Q2 / k31. Vc + Vp + Vp2 = 14.900 L/kg.
    lq <- fixed(log(0.25993)); label("Intercompartmental clearance to the shallow peripheral compartment Q (L/h/kg)") # back-solved from Table 4 50 mg/m^2 half-lives and Vss
    lvp <- fixed(log(0.74167)); label("Shallow peripheral volume of distribution Vp (L/kg)") # back-solved from Table 4 50 mg/m^2 half-lives and Vss
    lq2 <- fixed(log(0.24579)); label("Intercompartmental clearance to the deep peripheral compartment Q2 (L/h/kg)") # back-solved from Table 4 50 mg/m^2 half-lives and Vss
    lvp2 <- fixed(log(13.991)); label("Deep peripheral volume of distribution Vp2 (L/kg)") # back-solved from Table 4 50 mg/m^2 half-lives and Vss

    # Neither the WinNonlin weighting scheme nor a residual-error magnitude
    # is reported.
    propSd <- fixed(0); label("Proportional residual SD; not reported (fraction)") # not reported
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    q2 <- exp(lq2)
    vp2 <- exp(lvp2)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # central / vc is in mg/L; x 1000 gives ng/mL (Table 4 and Figure 2 units)
    Cc <- 1000 * central / vc

    Cc ~ prop(propSd)
  })
}
