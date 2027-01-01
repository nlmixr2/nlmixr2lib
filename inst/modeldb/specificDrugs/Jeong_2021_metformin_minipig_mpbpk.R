Jeong_2021_metformin_minipig_mpbpk <- function() {
  description <- paste(
    "mPBPK (minimal physiologically based). Preclinical (minipig).",
    "Metformin minimal PBPK model fitted to the minipig intravenous and oral plasma profiles",
    "alone (Jeong 2021 Table 5, separate fitting). A blood compartment exchanges with two",
    "lumped tissue pools by permeability-limited distribution: Tissue 2 is skin plus muscle",
    "(Q2 = QSK + QMU, V2 = VSK + VMU) and Tissue 1 is the remaining non-blood body",
    "(Q1 = QCO - Q2, V1 = BW - VB - V2), each with its own fractional distribution parameter",
    "(fd1, fd2) and tissue-to-plasma partition coefficient (Kp1, Kp2). Elimination is a linear",
    "clearance from blood; oral absorption is first order from a depot with bioavailability F.",
    "Body weight, blood volume, cardiac output and the skin and muscle volumes and blood flows",
    "are fixed at the minipig values of Supplementary Table S2. Deterministic fit in ADAPT 5",
    "with no between-subject variability. The jointly fitted nine-species intravenous model is",
    "Jeong_2021_metformin_mpbpk.",
    sep = " "
  )
  reference <- paste(
    "Jeong YS, Jusko WJ. Meta-assessment of metformin absorption and disposition",
    "pharmacokinetics in nine species. Pharmaceuticals (Basel). 2021;14(6):545.",
    "doi:10.3390/ph14060545.",
    sep = " "
  )
  vignette <- "Jeong_2021_metformin_interspecies"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/mL",
    weight = "kg"
  )
  dosing <- c("depot", "central")

  # `central` is Jeong 2021's Blood compartment (Figure 2, Eq. 10): its amount
  # divided by VB*Rb is the PLASMA concentration Cp. `peripheral1` is Tissue 1
  # (the non-blood body other than skin and muscle) and `peripheral2` is
  # Tissue 2 (skin plus muscle); `depot` is the oral absorption site Xa of
  # Eqs. 13-14.
  paper_specific_parameters <- c(
    "fd_tissue1",
    "fd_tissue2"
  )

  compartmentData <- list(
    depot = list(analyte = "metformin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "metformin", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "metformin", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "metformin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "minipig (Hanford)",
    n_subjects = NA_integer_,
    weight_range = "14 kg (typical body weight used by the model; Supplementary Table S2)",
    sex = "male",
    disease_state = "Healthy",
    dose_range = "0.5 mg/kg intravenous; 5 mg/kg oral",
    notes = paste(
      "Mean plasma concentration-time profiles of metformin digitized from Patel 2017 (Hanford minipigs, 14.3 kg; 0.5 mg/kg intravenous, 5 mg/kg oral) (Table 1). The 48-h oral sample was excluded from the fit as an outlier (Results 2.3).",
      "The fit is naive-pooled and deterministic (maximum likelihood in ADAPT 5), so there is",
      "no between-subject variability and n_subjects is not applicable.",
      sep = " "
    )
  )

  ini({
    # ---------------------------------------------------------------------
    # Distribution, elimination and absorption parameters (Table 5, Minipig
    # column). Model time is hours; CL is tabulated in mL/min and converted
    # in model().
    # ---------------------------------------------------------------------
    lkp_tissue1 <- log(0.875); label("Tissue-to-plasma partition coefficient of tissue 1, Kp1 (unitless)") # Table 5 Minipig Kp1 = 0.875 (CV% 20.5)
    lkp_tissue2 <- log(4.13); label("Tissue-to-plasma partition coefficient of tissue 2 (skin + muscle), Kp2 (unitless)") # Table 5 Minipig Kp2 = 4.13 (CV% 20.8)
    fd_tissue1 <- 0.966; label("Fractional distribution parameter of tissue 1, fd1, as a fraction of Q1 (unitless)") # Table 5 Minipig fd1 = 0.966 (CV% 34.9)
    fd_tissue2 <- 0.0472; label("Fractional distribution parameter of tissue 2, fd2, as a fraction of Q2 (unitless)") # Table 5 Minipig fd2 = 0.0472 (CV% 22.7)
    lcl <- log(131); label("Elimination clearance from blood (mL/min)") # Table 5 Minipig CL = 131 mL/min (CV% 9.72)
    lka <- log(0.390); label("First-order oral absorption rate constant (1/h)") # Table 5 Minipig ka = 0.390 /h (CV% 15.7)
    lfdepot <- log(0.474); label("Oral bioavailability F (fraction)") # Table 5 Minipig F = 0.474 (CV% 13.6)
    bpr <- fixed(1); label("Blood-to-plasma concentration ratio Rb (unitless)") # Methods 4.2-4.3: Rb = 1 and fup = 1 'found to be in unity'

    # ---------------------------------------------------------------------
    # Physiology (Supplementary Table S2, Minipig column).
    # ---------------------------------------------------------------------
    bw <- fixed(14); label("Body weight (kg)") # Supplementary Table S2 Minipig BW = 14 kg
    v_blood <- fixed(875); label("Blood volume VB (mL)") # Supplementary Table S2 Minipig VB = 875 mL
    v_skin <- fixed(1200); label("Skin volume VSK (mL)") # Supplementary Table S2 Minipig VSK = 1200 mL
    v_muscle <- fixed(6390); label("Muscle volume VMU (mL)") # Supplementary Table S2 Minipig VMU = 6390 mL
    q_cardiac_output <- fixed(1700); label("Cardiac output QCO (mL/min)") # Supplementary Table S2 Minipig QCO = 1700 mL/min
    q_skin <- fixed(94.8); label("Skin blood flow QSK (mL/min)") # Supplementary Table S2 Minipig QSK = 94.8 mL/min
    q_muscle <- fixed(863); label("Muscle blood flow QMU (mL/min)") # Supplementary Table S2 Minipig QMU = 863 mL/min

    # ---------------------------------------------------------------------
    # Residual error. ADAPT variance model V = (sigma1 + sigma2 * Y)^2
    # (Eq. 15); neither variance parameter is reported, so both magnitudes
    # are fixed at zero. See the vignette Errata.
    # ---------------------------------------------------------------------
    addSd <- fixed(0); label("Additive residual error, sigma1; not published (ug/mL)")
    propSd <- fixed(0); label("Proportional residual error, sigma2; not published (fraction)")
  })

  model({
    # Physiology (Methods 4.3). Flows and clearance are tabulated in mL/min and
    # converted to mL/h (x 60) because model time is in hours. Tissue volumes
    # assume unit tissue density, so body weight in kg becomes mL by x 1000.
    kp1 <- exp(lkp_tissue1)
    kp2 <- exp(lkp_tissue2)
    fd1 <- fd_tissue1
    fd2 <- fd_tissue2
    cl <- exp(lcl) * 60
    ka <- exp(lka)
    q2 <- (q_skin + q_muscle) * 60
    q1 <- q_cardiac_output * 60 - q2
    v2 <- v_skin + v_muscle
    v1 <- bw * 1000 - v_blood - v2

    # ODEs, Eqs. 10-14 on the amount scale (mg). Blood amount = VB*Rb*Cp, so an
    # intravenous bolus into `central` reproduces Cp(0) = Dose/(VB*Rb). An oral
    # dose goes into `depot`; f(depot) = F gives the paper's Input = F*ka*Xa.
    cp <- central / (v_blood * bpr)
    c1 <- peripheral1 / v1
    c2 <- peripheral2 / v2

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot + q1 * fd1 * bpr * (c1 / kp1 - cp) + q2 * fd2 * bpr * (c2 / kp2 - cp) - cl * cp
    d/dt(peripheral1) <- q1 * fd1 * bpr * (cp - c1 / kp1)
    d/dt(peripheral2) <- q2 * fd2 * bpr * (cp - c2 / kp2)

    f(depot) <- exp(lfdepot)

    # Plasma concentration in ug/mL (dose in mg, volumes in mL: 1 mg/mL = 1000 ug/mL).
    Cc <- cp * 1000

    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
