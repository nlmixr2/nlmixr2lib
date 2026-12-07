Swierczek_2020_lisofylline_pentoxifylline_endotoxemia <- function() {
  description <- paste(
    "Preclinical (rat). PK/PD model of the TNF-alpha response to the",
    "interconverting non-selective PDE inhibitors (+/-)-lisofylline",
    "((+/-)-LSF) and pentoxifylline (PTX) in male Wistar rats with",
    "LPS-induced endotoxemia (Swierczek 2020). PK fixed from Swierczek",
    "2017: after (+/-)-LSF IV, (+/-)-LSF with Michaelis-Menten elimination",
    "interconverts with a PTX metabolite compartment; after PTX IV, PTX with",
    "first-order elimination interconverts with a (+/-)-LSF metabolite",
    "compartment. PD: a modified indirect-response model in which an",
    "LPS-triggered zero-order production of a TNF-alpha precursor, limited",
    "to the first tlag minutes after LPS, is inhibited by (+/-)-LSF and PTX",
    "under an additive (multiplicative-inhibition) interaction (Imax fixed",
    "to 1, one IC50 each); the precursor feeds four signal-transduction",
    "transit compartments delivering plasma TNF-alpha. Every pool starts at",
    "the healthy baseline R0 = 12.7 pg/mL. One PD parameter set was fitted",
    "jointly to the (+/-)-LSF- and PTX-dosed groups. Deterministic",
    "typical-value model (ADAPT weighted least squares)."
  )
  reference <- paste(
    "Swierczek A, Pociecha K, Slusarczyk M, Chlon-Rzepa G, Bas S,",
    "Mlynarski J, Wieckowski K, Zadrozna M, Nowak B, Wyska E.",
    "Comparative Assessment of the New PDE7 Inhibitor - GRMS-55 and",
    "Lisofylline in Animal Models of Immune-Related Disorders:",
    "A PK/PD Modeling Approach. Pharm Res. 2020;37(2):19.",
    "doi:10.1007/s11095-019-2727-z.",
    "Erratum: Pharm Res. 2020;37(3):37. doi:10.1007/s11095-020-2764-7.",
    "PK fixed from Swierczek A, Wyska E, Bas S, Woyciechowska M,",
    "Mlynarski J. PK/PD studies on non-selective PDE inhibitors in rats",
    "using cAMP as a marker of pharmacological response. Naunyn",
    "Schmiedebergs Arch Pharmacol. 2017;390(10):1047-1059.",
    "doi:10.1007/s00210-017-1406-z.",
    sep = " "
  )
  vignette <- "Swierczek_2020_pde_inhibitors_endotoxemia_arthritis"
  units <- list(
    time = "min",
    dosing = "mg/kg",
    concentration = "mg/L ((+/-)-LSF, PTX); the tnf output is in pg/mL (= ng/L)"
  )

  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "(+/-)-lisofylline given as the parent drug", units = "mg/kg", specimen = "plasma", verified = TRUE),
    ptxm = list(analyte = "pentoxifylline formed from (+/-)-lisofylline", units = "mg/kg", specimen = "plasma", verified = TRUE),
    ptx = list(analyte = "pentoxifylline given as the parent drug", units = "mg/kg", specimen = "plasma", verified = TRUE),
    lsfm = list(analyte = "(+/-)-lisofylline formed from pentoxifylline, divided by the fraction metabolized fm", units = "mg/kg", specimen = "plasma", verified = TRUE),
    precursor1 = list(analyte = "hypothetical TNF-alpha precursor (e.g. TNF-alpha mRNA)", units = "pg/mL", specimen = "not applicable", verified = TRUE),
    transit1 = list(analyte = "TNF-alpha signal-transduction intermediate", units = "pg/mL", specimen = "not applicable", verified = TRUE),
    transit2 = list(analyte = "TNF-alpha signal-transduction intermediate", units = "pg/mL", specimen = "not applicable", verified = TRUE),
    transit3 = list(analyte = "TNF-alpha signal-transduction intermediate", units = "pg/mL", specimen = "not applicable", verified = TRUE),
    transit4 = list(analyte = "TNF-alpha signal-transduction intermediate", units = "pg/mL", specimen = "not applicable", verified = TRUE),
    tnf = list(analyte = "TNF-alpha", units = "pg/mL", specimen = "plasma", verified = TRUE)
  )

  # (+/-)-LSF and PTX interconvert, so each is both a parent and a metabolite
  # depending on which one is dosed. The two PK models of Swierczek 2017
  # (Fig 3a, PTX dosed; Fig 3b, (+/-)-LSF dosed) have different structures
  # and parameters, so the two dosing routes keep separate states: central
  # and ptxm after (+/-)-LSF dosing, ptx and lsfm after PTX dosing.
  paper_specific_compartments <- c("ptxm", "ptx", "lsfm")

  population <- list(
    species = "rat (male Wistar)",
    n_subjects = 4L,
    n_studies = 1L,
    age_range = "8-12 weeks",
    sex_female_pct = 0,
    disease_state = "LPS-induced endotoxemia (1 mg/kg LPS IV into the tail vein)",
    dose_range = paste(
      "(+/-)-LSF or PTX IV at 40 or 80 mg/kg given with LPS; TNF-alpha",
      "sampled at 0, 15, 30, 60, 90, 120 and 180 min"
    ),
    regions = "Poland (Jagiellonian University Medical College)",
    notes = paste(
      "n = 4 per group (Fig 6). TNF-alpha measured by rat TNF-alpha",
      "Quantikine ELISA (linear 12.5-800 pg/mL). The baseline R0 = 12.7",
      "pg/mL is the mean of 4 healthy male Wistar rats. The (+/-)-LSF and",
      "PTX PK in LPS-challenged Wistar rats was taken from Swierczek 2017",
      "(reference 9) and fixed during the PK/PD fit."
    )
  )

  ini({
    # --- PK after (+/-)-LSF IV (Swierczek 2017 Fig 3b, Table 2 '(+/-)-LSF
    # (parent drug)'; repeated in Swierczek 2020 Table II, Male Wistar). Fixed.
    lvc <- fixed(log(1.22))
    label("Volume of distribution of (+/-)-LSF V_LSF (L/kg)") # Swierczek 2017 Table 2 / 2020 Table II Male Wistar: VLSF = 1.22 (CV 3.4%)
    lvptxm <- fixed(log(2.01))
    label("Volume of distribution of PTX formed as a metabolite V_PTXm (L/kg)") # Swierczek 2017 Table 2 / 2020 Table II Male Wistar: VPTXm = 2.01 (CV 9.5%)
    lvmax <- fixed(log(0.433))
    label("Maximal elimination rate of (+/-)-LSF Vmax (mg/min/kg)") # Swierczek 2017 Table 2 / 2020 Table II Male Wistar: Vmax = 0.433 (CV 56.9%)
    lkm <- fixed(log(6.02))
    label("Michaelis-Menten constant of (+/-)-LSF elimination Km (mg/L)") # Swierczek 2017 Table 2 / 2020 Table II Male Wistar: Km = 6.02 (CV 91.8%)
    lkm12 <- fixed(log(0.203))
    label("Conversion rate constant (+/-)-LSF to PTX km12 (1/min)") # Swierczek 2017 Table 2 / 2020 Table II Male Wistar: km12 = 0.203 (CV 12.7%)
    lkm21 <- fixed(log(0.095))
    label("Conversion rate constant PTX to (+/-)-LSF km21 (1/min)") # Swierczek 2017 Table 2 / 2020 Table II Male Wistar: km21 = 0.095 (CV 12.9%)
    lkem <- fixed(log(0.116))
    label("Elimination rate constant of PTX formed as a metabolite kem (1/min)") # Swierczek 2017 Table 2 / 2020 Table II Male Wistar: kem = 0.116 (CV 9.8%)

    # --- PK after PTX IV (Swierczek 2017 Fig 3a, Table 2 'PTX (parent
    # drug)'). Fixed.
    lvptx <- fixed(log(1.07))
    label("Volume of distribution of PTX V_PTX (L/kg)") # Swierczek 2017 Table 2 PTX (parent drug): VPTX = 1.07 (CV 1.24%)
    lvlsfm <- fixed(log(1.77))
    label("Volume of (+/-)-LSF formed as a metabolite divided by fm, V_LSFm/fm (L/kg)") # Swierczek 2017 Table 2 PTX (parent drug): VLSFm/fm = 1.77 (CV 15.23%)
    lke_ptx <- fixed(log(0.056))
    label("Disappearance rate constant of PTX ke (1/min)") # Swierczek 2017 Table 2 PTX (parent drug): ke = 0.056 (CV 3.04%)
    lkm21_ptx <- fixed(log(0.015))
    label("Conversion rate constant (+/-)-LSF metabolite to PTX km21 (1/min)") # Swierczek 2017 Table 2 PTX (parent drug): km21 = 0.015 (CV 9.89%)
    lkem_ptx <- fixed(log(0.157))
    label("Elimination rate constant of (+/-)-LSF formed as a metabolite kem (1/min)") # Swierczek 2017 Table 2 PTX (parent drug): kem = 0.157 (CV 15.34%)

    # --- PD: Swierczek 2020 Table III. kout, kin, tlag and tau from the
    # (+/-)-LSF column (one set fitted jointly to the (+/-)-LSF- and
    # PTX-dosed groups); IC50 from the (+/-)-LSF and PTX columns.
    lkin <- log(0.827 * 1000)
    label("Zero-order TNF-alpha precursor production rate kin (pg/mL/min)") # Table III (+/-)-LSF: kin = 0.827 (CV 16.16%), printed 'ng L-1 min-1'; read as ng/mL/min (x1000 to pg/mL/min) -- see vignette
    lkout <- log(0.034)
    label("First-order TNF-alpha precursor degradation rate constant kout (1/min)") # Table III (+/-)-LSF: kout = 0.034 (CV 15.9%)
    ltlag_prod <- log(60.0)
    label("Duration of TNF-alpha precursor production after LPS tlag (min)") # Table III (+/-)-LSF: tlag = 60.0 (CV 13.4%)
    lmtt <- log(7.3)
    label("Mean transit time of each signal-transduction compartment tau (min)") # Table III (+/-)-LSF: tau = 7.3 (CV 15.1%)
    lic50 <- log(5.80)
    label("(+/-)-LSF concentration producing 50% of Imax IC50_LSF (mg/L)") # Table III (+/-)-LSF: IC50 = 5.80 (CV 19.7%)
    lic50_ptx <- log(14.00)
    label("PTX concentration producing 50% of Imax IC50_PTX (mg/L)") # Table III PTX: IC50 = 14.00 (CV 32.2%)
    imax <- fixed(1)
    label("Maximal inhibitory effect of (+/-)-LSF Imax_LSF (fraction)") # Table III: Imax = 1, fixed (footnote a)
    imax_ptx <- fixed(1)
    label("Maximal inhibitory effect of PTX Imax_PTX (fraction)") # Table III: Imax = 1, fixed (footnote a)
    lrbase <- fixed(log(12.7))
    label("Basal plasma TNF-alpha in healthy rats R0 (pg/mL)") # Methods 'PK/PD Model of PDE Inhibitors in Endotoxemic Rats': R0 = 12.7 pg/mL, mean of 4 healthy rats

    # ADAPT weighted least squares; no residual-error magnitude reported.
    propSd <- fixed(0)
    label("Proportional residual error on plasma TNF-alpha (fraction; not reported in the source)")
  })

  model({
    vc <- exp(lvc)
    vptxm <- exp(lvptxm)
    vmax <- exp(lvmax)
    km <- exp(lkm)
    km12 <- exp(lkm12)
    km21 <- exp(lkm21)
    kem <- exp(lkem)
    vptx <- exp(lvptx)
    vlsfm <- exp(lvlsfm)
    ke_ptx <- exp(lke_ptx)
    km21_ptx <- exp(lkm21_ptx)
    kem_ptx <- exp(lkem_ptx)

    kin <- exp(lkin)
    kout <- exp(lkout)
    tlag_prod <- exp(ltlag_prod)
    mtt <- exp(lmtt)
    ic50 <- exp(lic50)
    ic50_ptx <- exp(lic50_ptx)
    rbase <- exp(lrbase)

    # (+/-)-LSF dosed into central (Swierczek 2017 Fig 3b): Michaelis-Menten
    # elimination of (+/-)-LSF, reversible first-order conversion of amounts
    # between (+/-)-LSF and the PTX metabolite compartment.
    Cc <- central / vc
    d/dt(central) <- -vmax * Cc / (km + Cc) - km12 * central + km21 * ptxm
    d/dt(ptxm) <- km12 * central - (km21 + kem) * ptxm

    # PTX dosed into ptx (Swierczek 2017 Fig 3a). lsfm is the metabolite
    # amount divided by fm, so the formation flux is ke * ptx and the
    # concentration is lsfm / (V_LSFm / fm); the back-conversion uses the
    # same scaled amount, as in Swierczek 2020 Eqs 18-19.
    d/dt(ptx) <- -ke_ptx * ptx + km21_ptx * lsfm
    d/dt(lsfm) <- ke_ptx * ptx - (km21_ptx + kem_ptx) * lsfm

    Cc_lsf <- Cc + lsfm / vlsfm
    Cc_ptx <- ptx / vptx + ptxm / vptxm

    # Swierczek 2020 Eq 8 and Eqs 10-12. Time zero is the LPS challenge.
    # Production of the precursor runs only while t < tlag; first-order loss
    # kout continues afterwards (see vignette for this reading of Eq 8).
    prod_on <- (t < tlag_prod)
    inh <- (1 - imax_ptx * Cc_ptx / (ic50_ptx + Cc_ptx)) * (1 - imax * Cc_lsf / (ic50 + Cc_lsf))
    d/dt(precursor1) <- prod_on * kin * inh - kout * precursor1
    d/dt(transit1) <- (precursor1 - transit1) / mtt
    d/dt(transit2) <- (transit1 - transit2) / mtt
    d/dt(transit3) <- (transit2 - transit3) / mtt
    d/dt(transit4) <- (transit3 - transit4) / mtt
    d/dt(tnf) <- (transit4 - tnf) / mtt

    precursor1(0) <- rbase
    transit1(0) <- rbase
    transit2(0) <- rbase
    transit3(0) <- rbase
    transit4(0) <- rbase
    tnf(0) <- rbase

    tnf ~ prop(propSd)
  })
}
