Jeong_2021_metformin_rabbit_mpbpk <- function() {
  description <- paste(
    "mPBPK (minimal physiologically based). Preclinical (rabbit).",
    "Metformin minimal PBPK model fitted to the rabbit intravenous and oral plasma profiles",
    "alone (Jeong 2021 Table 5, separate fitting). A blood compartment exchanges with two",
    "lumped tissue pools by permeability-limited distribution: Tissue 2 is skin plus muscle",
    "(Q2 = QSK + QMU, V2 = VSK + VMU) and Tissue 1 is the remaining non-blood body",
    "(Q1 = QCO - Q2, V1 = BW - VB - V2), each with its own fractional distribution parameter",
    "(fd1, fd2) and tissue-to-plasma partition coefficient (Kp1, Kp2). Elimination is a linear",
    "clearance from blood; oral absorption is first order from a depot with bioavailability F.",
    "Body weight, blood volume, cardiac output and the skin and muscle volumes and blood flows",
    "are fixed at the rabbit values of Supplementary Table S2. Deterministic fit in ADAPT 5",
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
    species = "rabbit (New Zealand White)",
    n_subjects = NA_integer_,
    weight_range = "2 kg (typical body weight used by the model; Supplementary Table S2)",
    sex = "female and male",
    disease_state = "Healthy",
    dose_range = "5 mg/kg intravenous; 5 and 15 mg/kg oral",
    notes = paste(
      "Mean plasma concentration-time profiles of metformin digitized from Bouriche 2020 (female; 5 mg/kg intravenous and oral) and Choi and Choi 2003 (male; 15 mg/kg oral) (Table 1).",
      "The fit is naive-pooled and deterministic (maximum likelihood in ADAPT 5), so there is",
      "no between-subject variability and n_subjects is not applicable. Rabbit clearance is far below renal plasma flow (Figure 1).",
      sep = " "
    )
  )

  ini({
    # ---------------------------------------------------------------------
    # Distribution, elimination and absorption parameters (Table 5, Rabbit
    # column). Model time is hours; CL is tabulated in mL/min and converted
    # in model().
    # ---------------------------------------------------------------------
    lkp_tissue1 <- log(0.479); label("Tissue-to-plasma partition coefficient of tissue 1, Kp1 (unitless)") # Table 5 Rabbit Kp1 = 0.479 (CV% 19.9)
    lkp_tissue2 <- log(2.15); label("Tissue-to-plasma partition coefficient of tissue 2 (skin + muscle), Kp2 (unitless)") # Table 5 Rabbit Kp2 = 2.15 (CV% 93.5)
    fd_tissue1 <- 0.106; label("Fractional distribution parameter of tissue 1, fd1, as a fraction of Q1 (unitless)") # Table 5 Rabbit fd1 = 0.106 (CV% 36.2)
    fd_tissue2 <- 0.0184; label("Fractional distribution parameter of tissue 2, fd2, as a fraction of Q2 (unitless)") # Table 5 Rabbit fd2 = 0.0184 (CV% 29.0)
    lcl <- log(2.60); label("Elimination clearance from blood (mL/min)") # Table 5 Rabbit CL = 2.60 mL/min (CV% 38.2)
    lka <- log(0.424); label("First-order oral absorption rate constant (1/h)") # Table 5 Rabbit ka = 0.424 /h (CV% 16.0)
    lfdepot <- log(0.334); label("Oral bioavailability F (fraction)") # Table 5 Rabbit F = 0.334 (CV% 11.0)
    bpr <- fixed(1); label("Blood-to-plasma concentration ratio Rb (unitless)") # Methods 4.2-4.3: Rb = 1 and fup = 1 'found to be in unity'

    # ---------------------------------------------------------------------
    # Physiology (Supplementary Table S2, Rabbit column).
    # ---------------------------------------------------------------------
    bw <- fixed(2); label("Body weight (kg)") # Supplementary Table S2 Rabbit BW = 2 kg
    v_blood <- fixed(120); label("Blood volume VB (mL)") # Supplementary Table S2 Rabbit VB = 120 mL
    v_skin <- fixed(88); label("Skin volume VSK (mL)") # Supplementary Table S2 Rabbit VSK = 88 mL
    v_muscle <- fixed(1080); label("Muscle volume VMU (mL)") # Supplementary Table S2 Rabbit VMU = 1080 mL
    q_cardiac_output <- fixed(395); label("Cardiac output QCO (mL/min)") # Supplementary Table S2 Rabbit QCO = 395 mL/min
    q_skin <- fixed(35.6); label("Skin blood flow QSK (mL/min)") # Supplementary Table S2 Rabbit QSK = 35.6 mL/min
    q_muscle <- fixed(116); label("Muscle blood flow QMU (mL/min)") # Supplementary Table S2 Rabbit QMU = 116 mL/min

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
