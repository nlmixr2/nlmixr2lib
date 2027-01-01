Jeong_2021_metformin_cat_mpbpk <- function() {
  description <- paste(
    "mPBPK (minimal physiologically based). Preclinical (cat).",
    "Metformin minimal PBPK model fitted to the cat intravenous and oral plasma profiles",
    "alone (Jeong 2021 Table 5, separate fitting). A blood compartment exchanges with two",
    "lumped tissue pools by permeability-limited distribution: Tissue 2 is skin plus muscle",
    "(Q2 = QSK + QMU, V2 = VSK + VMU) and Tissue 1 is the remaining non-blood body",
    "(Q1 = QCO - Q2, V1 = BW - VB - V2), each with its own fractional distribution parameter",
    "(fd1, fd2) and tissue-to-plasma partition coefficient (Kp1, Kp2). Elimination is a linear",
    "clearance from blood; oral absorption is first order from a depot with bioavailability F.",
    "Body weight, blood volume, cardiac output and the skin and muscle volumes and blood flows",
    "are fixed at the cat values of Supplementary Table S2. Deterministic fit in ADAPT 5",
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
    species = "cat (domestic shorthair)",
    n_subjects = NA_integer_,
    weight_range = "5 kg (typical body weight used by the model; Supplementary Table S2)",
    sex = "male (Nelson 2004); not reported (Michels 1999)",
    disease_state = "Healthy",
    dose_range = "25 mg/kg intravenous and oral; 50 mg oral",
    notes = paste(
      "Mean plasma concentration-time profiles of metformin digitized from Michels 1999 (25 mg/kg intravenous and oral) and Nelson 2004 (50 mg oral, a flat dose) (Table 1).",
      "The fit is naive-pooled and deterministic (maximum likelihood in ADAPT 5), so there is",
      "no between-subject variability and n_subjects is not applicable. Cat clearance is far below renal plasma flow (Figure 1).",
      sep = " "
    )
  )

  ini({
    # ---------------------------------------------------------------------
    # Distribution, elimination and absorption parameters (Table 5, Cat
    # column). Model time is hours; CL is tabulated in mL/min and converted
    # in model().
    # ---------------------------------------------------------------------
    lkp_tissue1 <- log(0.405); label("Tissue-to-plasma partition coefficient of tissue 1, Kp1 (unitless)") # Table 5 Cat Kp1 = 0.405 (CV% 20.6)
    lkp_tissue2 <- log(2.69); label("Tissue-to-plasma partition coefficient of tissue 2 (skin + muscle), Kp2 (unitless)") # Table 5 Cat Kp2 = 2.69 (CV% 18.6)
    fd_tissue1 <- 0.0789; label("Fractional distribution parameter of tissue 1, fd1, as a fraction of Q1 (unitless)") # Table 5 Cat fd1 = 0.0789 (CV% 38.5)
    fd_tissue2 <- 0.0321; label("Fractional distribution parameter of tissue 2, fd2, as a fraction of Q2 (unitless)") # Table 5 Cat fd2 = 0.0321 (CV% 14.3)
    lcl <- log(13.9); label("Elimination clearance from blood (mL/min)") # Table 5 Cat CL = 13.9 mL/min (CV% 7.11)
    lka <- log(0.402); label("First-order oral absorption rate constant (1/h)") # Table 5 Cat ka = 0.402 /h (CV% 11.1)
    lfdepot <- log(0.501); label("Oral bioavailability F (fraction)") # Table 5 Cat F = 0.501 (CV% 8.63)
    bpr <- fixed(1); label("Blood-to-plasma concentration ratio Rb (unitless)") # Methods 4.2-4.3: Rb = 1 and fup = 1 'found to be in unity'

    # ---------------------------------------------------------------------
    # Physiology (Supplementary Table S2, Cat column).
    # ---------------------------------------------------------------------
    bw <- fixed(5); label("Body weight (kg)") # Supplementary Table S2 Cat BW = 5 kg
    v_blood <- fixed(300); label("Blood volume VB (mL)") # Supplementary Table S2 Cat VB = 300 mL
    v_skin <- fixed(469); label("Skin volume VSK (mL)") # Supplementary Table S2 Cat VSK = 469 mL
    v_muscle <- fixed(1980); label("Muscle volume VMU (mL)") # Supplementary Table S2 Cat VMU = 1980 mL
    q_cardiac_output <- fixed(786); label("Cardiac output QCO (mL/min)") # Supplementary Table S2 Cat QCO = 786 mL/min
    q_skin <- fixed(50.4); label("Skin blood flow QSK (mL/min)") # Supplementary Table S2 Cat QSK = 50.4 mL/min
    q_muscle <- fixed(151); label("Muscle blood flow QMU (mL/min)") # Supplementary Table S2 Cat QMU = 151 mL/min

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
