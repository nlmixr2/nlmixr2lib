Sy_2017_etirinotecanPegol_sn38_dog <- function() {
  description <- paste(
    "Preclinical (beagle dog). Population pharmacokinetic model of the active",
    "metabolite SN-38 (10-hydroxy-7-ethyl camptothecin) after 1-h intravenous",
    "infusion of etirinotecan pegol (EP, NKTR-102) in beagle dogs (Sy 2017,",
    "Table S2; N = 46). SN-38 disposition is a two-compartment model with",
    "first-order input: the rate constant Kin describes the slow appearance of",
    "SN-38 in plasma and a two-compartment body carries the long terminal",
    "decline. Every structural parameter is apparent (CL/F, Q/F, Vc/F, Vp/F),",
    "relative to EP dose. UNIT-LABEL CORRECTION (maintainers, see the vignette",
    "Errata): Table S2 prints the volumes and clearances with mL labels; those",
    "labels are dimensionally impossible (they over-predict the paper's own",
    "Table 2 SN-38 exposures by about 1000-fold) and are corrected to L/h/kg",
    "and L/kg, with the printed NUMBERS left exactly as published and EP dosed",
    "in mg/kg.",
    sep = " "
  )
  reference <- paste(
    "Sy SKB, Zhang X, Hoch U, Nagapudi K, Eldon MA (2017).",
    "Etirinotecan pegol administration is associated with lower incidences of",
    "neutropenia compared to irinotecan administration.",
    "Cancer Chemother Pharmacol 79(1):57-67.",
    "doi:10.1007/s00280-016-3192-6. PMCID: PMC5225190.",
    "Parameters from supplemental Table S2 with the mL unit labels corrected",
    "to L (see the vignette).",
    sep = " "
  )
  vignette <- "Sy_2017_etirinotecanPegol_neutropenia"
  units <- list(time = "h", dosing = "mg/kg", concentration = "ng/mL")

  covariateData <- list(
    OCC = list(
      description = "Occasion: 1 = all observation times before the fourth weekly dose; 2 = observation times after the fourth weekly dose",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Selects the between-occasion etas on CL/F and Vc/F. Sy 2017 Methods",
        "('Pharmacokinetic model description'): 'Dummy variables were",
        "introduced to distinguish separate occasions, where 1 designated the",
        "first occasion for all observation times prior to the fourth weekly",
        "dose and 2 indicated observation times after the fourth weekly dose.'"
      ),
      source_name = "OCC"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "etirinotecan pegol", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "SN-38", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "SN-38", units = "mg/kg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "beagle dog (Marshall)",
    n_subjects = 46L,
    n_studies = 1L,
    age_range = "6-7 months",
    sex_female_pct = 50,
    disease_state = "Healthy laboratory beagle dogs in a repeat-dose toxicology study",
    dose_range = paste(
      "Etirinotecan pegol 6, 15, 20, 25 or 40/25 mg/kg (irinotecan-equivalent)",
      "by 1-h intravenous infusion once weekly on Days 1, 8, 15 and 22. The",
      "40/25 group received 40 mg/kg on Days 1 and 8, then 25 mg/kg on Days 15",
      "and 22."
    ),
    notes = paste(
      "SN-38 was quantified by LC-MS/MS up to 50 days post-dose. Two dogs",
      "(4004D and 4504E, 25 mg/kg EP) with 3- to 4-fold higher SN-38",
      "concentrations were excluded from the analysis (supplement, 'Excluded",
      "Data from Analysis'). Model estimated in NONMEM with FOCE-I and ADVAN6.",
      "Baseline body weights were not reported in the paper."
    )
  )

  ini({
    # Structural parameters are Sy 2017 supplemental Table S2 (final model
    # mean), with the printed mL unit labels corrected to L per the maintainers'
    # dimensional analysis (see the vignette Errata). The printed NUMBERS are
    # used verbatim. Parameters are apparent (CL/F etc.), relative to EP dose.
    lcl <- log(22.9)
    label("Apparent SN-38 clearance CL/F relative to EP dose (L/h/kg)") # Table S2 'Apparent clearance (CL)' 22.9 (SE 2.63); printed mL/h/kg corrected to L/h/kg
    lvc <- log(6800)
    label("Apparent SN-38 central volume Vc/F relative to EP dose (L/kg)") # Table S2 'Apparent volume of central compartment (Vc)' 6800 (SE 463); printed mL/kg corrected to L/kg
    lvp <- log(5170)
    label("Apparent SN-38 peripheral volume Vp/F relative to EP dose (L/kg)") # Table S2 'Apparent volume of peripheral compartment (Vp)' 5170 (SE 586); printed mL/kg corrected to L/kg
    lq <- log(93.5)
    label("Apparent SN-38 intercompartmental clearance Q/F relative to EP dose (L/h/kg)") # Table S2 'Intercompartmental clearance (Q)' 93.5 (SE 13.2); printed mL/h/kg corrected to L/h/kg
    lkin <- log(3.63)
    label("First-order rate constant for SN-38 appearance in plasma (1/h)") # Table S2 'Appearance of SN38 rate constant (Kin)' 3.63 (SE 1.77)

    # Between-subject variability. Table S2 reports '%CV' for an exponential
    # model P = Pbar * exp(eta + kappa); following the same first author's
    # convention in Sy 2018 (where the tabulated %CV equals sqrt(variance)),
    # the omega variance on the log scale is (CV/100)^2. BSV is on CL, Vc and Q
    # (Methods: 'BSV was characterized by an exponential model on CL/F, Vc/F,
    # and Q/F').
    etalcl ~ 0.531441 # Table S2 IIV '%CV of CL' 72.9 (SE 19.1); var = 0.729^2
    etalvc ~ 0.068121 # Table S2 IIV '%CV of Vc' 26.1 (SE 3.17); var = 0.261^2
    etalq ~ 0.178084 # Table S2 IIV '%CV of Q' 42.2 (SE 19.4); var = 0.422^2

    # Between-occasion variability on CL and Vc, correlated. Methods: 'BOV was
    # associated with CL/F and Vc/F, also as an exponential model'. Corr(CL,Vc)
    # = 0.962 is applied to this IOV block, following its placement immediately
    # beneath the two-parameter IOV rows in Table S2 (operator ruling; see the
    # vignette Errata). cov = 0.962 * sqrt(0.244036 * 0.068121) = 0.124034. The
    # second occasion shares the same covariance matrix (fix()).
    etaiov_cl_1 + etaiov_vc_1 ~ c(
      0.244036, # Table S2 IOV '%CV of CL' 49.4 (SE 6.88); var = 0.494^2
      0.124034, # Corr(CL,Vc) 96.2 (SE 6.35) -> cov = 0.962 * sqrt(var_cl * var_vc)
      0.068121 # Table S2 IOV '%CV of Vc' 26.1 (SE 3.67); var = 0.261^2
    )
    etaiov_cl_2 + etaiov_vc_2 ~ fix(0.244036, 0.124034, 0.068121) # second occasion, same covariance (NONMEM BLOCK SAME)

    propSd <- 0.214
    label("SN-38 proportional residual error (fraction)") # Table S2 'Proportional residual error (%)' 21.4 (SE 0.49)
  })

  model({
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2
    iov_vc <- oc1 * etaiov_vc_1 + oc2 * etaiov_vc_2

    cl <- exp(lcl + etalcl + iov_cl)
    vc <- exp(lvc + etalvc + iov_vc)
    vp <- exp(lvp)
    q <- exp(lq + etalq)
    kin <- exp(lkin)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # First-order input of SN-38 from the EP depot; two-compartment SN-38
    # disposition. States hold apparent amounts per kg body weight (dose in
    # mg/kg), so amount / volume is a concentration in mg/L; * 1000 converts to
    # ng/mL.
    d/dt(depot) <- -kin * depot
    d/dt(central) <- kin * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
