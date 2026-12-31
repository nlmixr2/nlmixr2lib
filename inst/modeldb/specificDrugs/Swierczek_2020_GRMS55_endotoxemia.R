Swierczek_2020_GRMS55_endotoxemia <- function() {
  description <- paste(
    "Preclinical (rat). PK/PD model of the TNF-alpha response to the PDE7",
    "inhibitor GRMS-55 in male Wistar rats with LPS-induced endotoxemia",
    "(Swierczek 2020). PK: one-compartment model with linear elimination",
    "after IV dosing, fixed from the male-Wistar fit. PD: a modified",
    "indirect-response model in which an LPS-triggered zero-order",
    "production of a TNF-alpha precursor, limited to the first tlag minutes",
    "after LPS, is inhibited by GRMS-55 (Imax fixed to 1); the precursor",
    "feeds four signal-transduction transit compartments delivering plasma",
    "TNF-alpha. Every pool starts at the healthy baseline R0 = 12.7 pg/mL.",
    "Deterministic typical-value model (ADAPT weighted least squares)."
  )
  reference <- paste(
    "Swierczek A, Pociecha K, Slusarczyk M, Chlon-Rzepa G, Bas S,",
    "Mlynarski J, Wieckowski K, Zadrozna M, Nowak B, Wyska E.",
    "Comparative Assessment of the New PDE7 Inhibitor - GRMS-55 and",
    "Lisofylline in Animal Models of Immune-Related Disorders:",
    "A PK/PD Modeling Approach. Pharm Res. 2020;37(2):19.",
    "doi:10.1007/s11095-019-2727-z.",
    "Erratum: Pharm Res. 2020;37(3):37. doi:10.1007/s11095-020-2764-7.",
    sep = " "
  )
  vignette <- "Swierczek_2020_pde_inhibitors_endotoxemia"
  units <- list(
    time = "min",
    dosing = "mg/kg",
    concentration = "mg/L (GRMS-55); the tnf output is in pg/mL (= ng/L)"
  )

  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "GRMS-55", units = "mg/kg", specimen = "plasma", verified = TRUE),
    precursor1 = list(
      analyte = "hypothetical TNF-alpha precursor (e.g. TNF-alpha mRNA)",
      units = "pg/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "TNF-alpha signal-transduction intermediate",
      units = "pg/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "TNF-alpha signal-transduction intermediate",
      units = "pg/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "TNF-alpha signal-transduction intermediate",
      units = "pg/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit4 = list(
      analyte = "TNF-alpha signal-transduction intermediate",
      units = "pg/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    tnf = list(analyte = "TNF-alpha", units = "pg/mL", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "rat (male Wistar)",
    n_subjects = 4L,
    n_studies = 1L,
    age_range = "8-12 weeks",
    sex_female_pct = 0,
    disease_state = "LPS-induced endotoxemia (1 mg/kg LPS IV into the tail vein)",
    dose_range = "GRMS-55 20 mg/kg IV given with LPS; TNF-alpha sampled at 30, 60, 90, 120 and 180 min",
    regions = "Poland (Jagiellonian University Medical College)",
    notes = paste(
      "n = 4 per group (Fig 6c), with its own LPS + vehicle control group.",
      "GRMS-55 PK was estimated in healthy male Wistar rats (20 mg/kg IV) and",
      "fixed during the PK/PD fit. R0 = 12.7 pg/mL is the mean of 4 healthy",
      "male Wistar rats."
    )
  )

  ini({
    # --- PK: Swierczek 2020 Table II, Male Wistar GRMS-55 (erratum units,
    # clearance per kg). Fixed during the PK/PD fit.
    lvc <- fixed(log(1.59))
    label("Volume of distribution of GRMS-55 V (L/kg)") # Table II Male Wistar: V(GRMS-55) = 1.59 (CV 9.2%)
    lcl <- fixed(log(0.051))
    label("Total clearance of GRMS-55 Clt (L/min/kg)") # Table II Male Wistar: Clt(GRMS-55) = 0.051 (CV 6.4%); unit per erratum

    # --- PD: Swierczek 2020 Table III, GRMS-55 column.
    lkin <- log(0.809 * 1000)
    label("Zero-order TNF-alpha precursor production rate kin (pg/mL/min)") # Table III GRMS-55: kin = 0.809 (CV 18.5%), printed 'ng L-1 min-1'; read as ng/mL/min (x1000 to pg/mL/min) -- see vignette
    lkout <- log(0.059)
    label("First-order TNF-alpha precursor degradation rate constant kout (1/min)") # Table III GRMS-55: kout = 0.059 (CV 41.5%)
    ltlag_prod <- log(57.1)
    label("Duration of TNF-alpha precursor production after LPS tlag (min)") # Table III GRMS-55: tlag = 57.1 (CV 19.5%)
    lmtt <- log(8.0)
    label("Mean transit time of each signal-transduction compartment tau (min)") # Table III GRMS-55: tau = 8.0 (CV 27.7%)
    lic50 <- log(1.06)
    label("GRMS-55 concentration producing 50% of Imax IC50 (mg/L)") # Table III GRMS-55: IC50 = 1.06 (CV 77.3%)
    imax <- fixed(1)
    label("Maximal inhibitory effect of GRMS-55 Imax (fraction)") # Table III: Imax = 1, fixed (footnote a)
    lrbase <- fixed(log(12.7))
    label("Basal plasma TNF-alpha in healthy rats R0 (pg/mL)") # Methods 'PK/PD Model of PDE Inhibitors in Endotoxemic Rats': R0 = 12.7 pg/mL

    # ADAPT weighted least squares; no residual-error magnitude reported.
    propSd <- fixed(0)
    label("Proportional residual error on plasma TNF-alpha, not reported in the source (fraction)")
  })

  model({
    vc <- exp(lvc)
    cl <- exp(lcl)
    kin <- exp(lkin)
    kout <- exp(lkout)
    tlag_prod <- exp(ltlag_prod)
    mtt <- exp(lmtt)
    ic50 <- exp(lic50)
    rbase <- exp(lrbase)

    # Swierczek 2020 Eq 5.
    kel <- cl / vc
    d/dt(central) <- -kel * central
    Cc <- central / vc

    # Swierczek 2020 Eq 9 and Eqs 10-12. Time zero is the LPS challenge.
    # Production of the precursor runs only while t < tlag; first-order loss
    # kout continues afterwards (see vignette for this reading of Eq 9).
    prod_on <- (t < tlag_prod)
    d/dt(precursor1) <- prod_on * kin * (1 - imax * Cc / (ic50 + Cc)) - kout * precursor1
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
