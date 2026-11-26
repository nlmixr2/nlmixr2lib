Swierczek_2020_lisofylline <- function() {
  description <- paste(
    "Preclinical (rat). PK/PD model of the TNF-alpha response to the",
    "non-selective PDE inhibitor (+/-)-lisofylline ((+/-)-LSF) and its",
    "interconverting metabolite pentoxifylline (PTX) in male Wistar rats",
    "with LPS-induced endotoxemia (Swierczek 2020). PK (fixed from",
    "Swierczek 2017): (+/-)-LSF in a central compartment with",
    "Michaelis-Menten elimination and reversible interconversion to a PTX",
    "metabolite compartment (first-order km12 / km21), PTX eliminated",
    "first-order (kem). PD: a modified indirect-response model in which an",
    "LPS-triggered, time-limited (0 to tlag) zero-order production of a",
    "TNF-alpha precursor is inhibited multiplicatively and additively by",
    "(+/-)-LSF and PTX (Imax fixed to 1, independent IC50 each), the",
    "precursor feeding four signal-transduction transit compartments that",
    "deliver the observed plasma TNF-alpha. All pools start at the healthy",
    "baseline R0 = 12.7 pg/mL. Deterministic typical-value model (ADAPT",
    "weighted least squares; no IIV or residual error reported)."
  )
  reference <- paste(
    "Swierczek A, Pociecha K, Slusarczyk M, Chlon-Rzepa G, Bas S,",
    "Mlynarski J, Wieckowski K, Zadrozna M, Nowak B, Wyska E.",
    "Comparative Assessment of the New PDE7 Inhibitor - GRMS-55 and",
    "Lisofylline in Animal Models of Immune-Related Disorders:",
    "A PK/PD Modeling Approach. Pharm Res. 2020;37(2):19.",
    "doi:10.1007/s11095-019-2727-z.",
    "Erratum: Pharm Res. 2020;37(3):37. doi:10.1007/s11095-020-2764-7.",
    "(+/-)-LSF / PTX PK fixed from Swierczek et al.,",
    "Naunyn Schmiedebergs Arch Pharmacol. 2017;390(10):1047-1059;",
    "doi:10.1007/s00210-017-1406-z; see modellib('Swierczek_2020_lisofylline').",
    sep = " "
  )
  vignette <- "Swierczek_2020_lisofylline"
  units <- list(
    time = "min",
    dosing = "mg",
    concentration = "mg/L ((+/-)-LSF, PTX); the tnf output is in pg/mL"
  )

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "(+/-)-lisofylline",
      units = "mg (per kg body weight)",
      specimen = "plasma",
      verified = TRUE
    ),
    ptx = list(
      analyte = "pentoxifylline (interconverting metabolite of (+/-)-lisofylline)",
      units = "mg (per kg body weight)",
      specimen = "plasma",
      verified = TRUE
    ),
    precursor1 = list(
      analyte = "hypothetical TNF-alpha precursor (e.g. TNF-alpha mRNA)",
      units = "pg/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit1 = list(analyte = "TNF-alpha signal-transduction intermediate", units = "pg/mL", specimen = "not applicable", verified = TRUE),
    transit2 = list(analyte = "TNF-alpha signal-transduction intermediate", units = "pg/mL", specimen = "not applicable", verified = TRUE),
    transit3 = list(analyte = "TNF-alpha signal-transduction intermediate", units = "pg/mL", specimen = "not applicable", verified = TRUE),
    transit4 = list(analyte = "TNF-alpha signal-transduction intermediate", units = "pg/mL", specimen = "not applicable", verified = TRUE),
    tnf = list(analyte = "TNF-alpha", units = "pg/mL", specimen = "plasma", verified = TRUE)
  )

  # PTX is the interconverting pentoxifylline metabolite compartment; it is
  # not a registered metabolite suffix (LSF and PTX interconvert rather than
  # being a strict parent -> downstream metabolite pair), so the state is
  # declared paper-specific.
  paper_specific_compartments <- c("ptx")

  population <- list(
    species = "rat (male Wistar)",
    n_subjects = 4L,
    n_studies = 1L,
    age_range = "8-12 weeks",
    sex_female_pct = 0,
    disease_state = "LPS-induced endotoxemia (1 mg/kg LPS IV into the tail vein)",
    dose_range = paste(
      "(+/-)-LSF and PTX each dosed IV at 40 and 80 mg/kg concomitantly",
      "with LPS; TNF-alpha sampled at 0, 15, 30, 60, 90, 120 and 180 min"
    ),
    regions = "Poland (Jagiellonian University Medical College)",
    notes = paste(
      "Methods 'Induction of Endotoxemia' and 'PK/PD Model of PDE",
      "Inhibitors in Endotoxemic Rats'. TNF-alpha measured by rat TNF-alpha",
      "Quantikine ELISA (linear 12.5-800 pg/mL). The baseline R0 = 12.7",
      "pg/mL is the mean of 4 healthy male Wistar rats. PK of (+/-)-LSF and",
      "PTX in Wistar rats was taken from Swierczek 2017 (reference 9) and",
      "fixed during the PK/PD fit."
    )
  )

  ini({
    # --- PK: fixed from Swierczek 2017 (Table II, Male Wistar column, as
    # corrected by the 2020 erratum; = Swierczek 2017 Table 2). Amounts per kg
    # body weight; concentrations in mg/L. (+/-)-LSF given IV into central,
    # PTX formed in the metabolite compartment (Fig 3b of Swierczek 2017).
    lvlsf <- fixed(log(1.22))
    label("Volume of distribution of (+/-)-LSF (L/kg)") # Swierczek 2017 Table 2 / 2020 Table II Wistar: V_LSF = 1.22 (CV 3.4%)
    lvptx <- fixed(log(2.01))
    label("Volume of distribution of PTX metabolite (L/kg)") # Swierczek 2017 Table 2 / 2020 Table II Wistar: V_PTXm = 2.01 (CV 9.5%)
    lvmax <- fixed(log(0.433))
    label("Maximal elimination rate of (+/-)-LSF Vmax (mg/min/kg)") # Swierczek 2017 Table 2 / 2020 Table II Wistar: Vmax = 0.433 (CV 56.9%)
    lkm <- fixed(log(6.02))
    label("Michaelis-Menten constant for (+/-)-LSF elimination Km (mg/L)") # Swierczek 2017 Table 2 / 2020 Table II Wistar: Km = 6.02 (CV 91.8%)
    lkm12 <- fixed(log(0.203))
    label("Conversion rate constant (+/-)-LSF -> PTX km12 (1/min)") # Swierczek 2017 Table 2 / 2020 Table II Wistar: km12 = 0.203 (CV 12.7%)
    lkm21 <- fixed(log(0.095))
    label("Conversion rate constant PTX -> (+/-)-LSF km21 (1/min)") # Swierczek 2017 Table 2 / 2020 Table II Wistar: km21 = 0.095 (CV 12.9%)
    lkem <- fixed(log(0.116))
    label("Elimination rate constant of PTX kem (1/min)") # Swierczek 2017 Table 2 / 2020 Table II Wistar: kem = 0.116 (CV 9.8%)

    # --- PD: estimated typical values (Swierczek 2020 Table III, (+/-)-LSF
    # column for the system parameters; IC50 for (+/-)-LSF and PTX from the
    # (+/-)-LSF and PTX columns). No IIV or residual error reported.
    lkin <- log(0.827)
    label("Zero-order TNF-alpha precursor production rate kin (pg/mL/min)") # Table III (+/-)-LSF: kin = 0.827 (CV 16.16%)
    lkout <- log(0.034)
    label("First-order TNF-alpha precursor degradation rate constant kout (1/min)") # Table III (+/-)-LSF: kout = 0.034 (CV 15.9%)
    ltlag <- log(60.0)
    label("Duration of TNF-alpha precursor production tlag (min)") # Table III (+/-)-LSF: tlag = 60.0 (CV 13.4%)
    lmtt <- log(7.3)
    label("Mean transit time of the signal-transduction chain tau (min)") # Table III (+/-)-LSF: tau = 7.3 (CV 15.1%)
    lic50_lsf <- log(5.80)
    label("(+/-)-LSF concentration for 50% of Imax IC50LSF (mg/L)") # Table III (+/-)-LSF: IC50 = 5.80 (CV 19.7%)
    lic50_ptx <- log(14.00)
    label("PTX concentration for 50% of Imax IC50PTX (mg/L)") # Table III PTX: IC50 = 14.00 (CV 32.2%)
    imax_lsf <- fixed(1)
    label("Maximal inhibitory effect of (+/-)-LSF Imax (unitless)") # Table III: Imax fixed to 1
    imax_ptx <- fixed(1)
    label("Maximal inhibitory effect of PTX Imax (unitless)") # Table III: Imax fixed to 1
    lrbase <- fixed(log(12.7))
    label("Baseline plasma TNF-alpha in healthy rats R0 (pg/mL)") # Methods: R0 = 12.7 pg/mL (mean of 4 healthy rats); initial condition of every pool

    # No IIV or residual error was reported (ADAPT weighted least squares,
    # deterministic typical-value fit). A nominal proportional residual error
    # is supplied for simulation only; it is NOT a paper-derived value.
    propSd <- 0.2
    label("Proportional residual error on plasma TNF-alpha (fraction) -- nominal simulation default, not reported in the paper")
  })

  model({
    # --- PK parameters (fixed)
    vlsf <- exp(lvlsf)
    vptx <- exp(lvptx)
    vmax <- exp(lvmax)
    km <- exp(lkm)
    km12 <- exp(lkm12)
    km21 <- exp(lkm21)
    kem <- exp(lkem)

    # --- PD parameters
    kin <- exp(lkin)
    kout <- exp(lkout)
    tlag <- exp(ltlag)
    mtt <- exp(lmtt)
    ic50_lsf <- exp(lic50_lsf)
    ic50_ptx <- exp(lic50_ptx)
    rbase <- exp(lrbase)

    # --- (+/-)-LSF / PTX interconversion PK (Swierczek 2017 Fig 3b; amounts
    # per kg, concentrations in mg/L). Michaelis-Menten elimination of
    # (+/-)-LSF plus reversible interconversion with the PTX compartment.
    clsf <- central / vlsf
    cptx <- ptx / vptx
    d/dt(central) <- -vmax * clsf / (km + clsf) - km12 * central + km21 * ptx
    d/dt(ptx) <- km12 * central - km21 * ptx - kem * ptx

    # --- Additive-interaction indirect-response TNF-alpha model
    # (Swierczek 2020 Eq 8, Eqs 10-12). Production is time-limited to
    # t < tlag; Imax fixed to 1 so each bracket is (1 - C / (IC50 + C)).
    inh_lsf <- 1 - imax_lsf * clsf / (ic50_lsf + clsf)
    inh_ptx <- 1 - imax_ptx * cptx / (ic50_ptx + cptx)
    prod_on <- (t < tlag)
    d/dt(precursor1) <- prod_on * (kin * inh_ptx * inh_lsf - kout * precursor1)
    d/dt(transit1) <- (precursor1 - transit1) / mtt
    d/dt(transit2) <- (transit1 - transit2) / mtt
    d/dt(transit3) <- (transit2 - transit3) / mtt
    d/dt(transit4) <- (transit3 - transit4) / mtt
    d/dt(tnf) <- (transit4 - tnf) / mtt

    # Every pool starts at the healthy baseline R0 (Swierczek 2020 Eqs 8-12).
    precursor1(0) <- rbase
    transit1(0) <- rbase
    transit2(0) <- rbase
    transit3(0) <- rbase
    transit4(0) <- rbase
    tnf(0) <- rbase

    tnf ~ prop(propSd)
  })
}
