Patel_2014_etoposide <- function() {
  description <- paste(
    "Semi-mechanistic (Friberg) PK/PD model of etoposide-induced",
    "neutropenia, assembled by Patel 2014 to study the pharmacokinetic",
    "driver of the neutrophil nadir under alternative dose schedules. A",
    "fixed two-compartment literature PK model (Toffoli 2004) drives a",
    "Friberg 2002 myelosuppression chain (proliferating pool, three transit",
    "compartments and a circulating pool with the (Circ0/circ)^gamma",
    "feedback). The etoposide effect on proliferation is an inhibitory Emax",
    "(Imax) function of the plasma concentration, 1 - Imax*Cc/(IC50+Cc),",
    "with the PD parameters taken from Friberg 2006; etoposide is the",
    "strongly nonlinear case (plasma concentrations exceed the IC50). All",
    "parameters are fixed typical values used for simulation; the source",
    "applied inter-individual variability on Circ0, MTT and the drug-effect",
    "parameters but did not report its magnitude (see the vignette).",
    sep = " "
  )
  reference <- paste(
    "Patel M, Palani S, Chakravarty A, Yang J, Shyu WC, Mettetal JT.",
    "Dose schedule optimization and the pharmacokinetic driver of",
    "neutropenia. PLoS One. 2014;9(10):e109892.",
    "doi:10.1371/journal.pone.0109892. PMCID: PMC4215876.",
    "PD parameters: Table 2 (from Friberg et al. 2006). PK parameters:",
    "Table S1 (from Toffoli, Corona et al. 2004). Model structure:",
    "Figure 1a and Methods S1 (Supplement).",
    sep = " "
  )
  vignette <- "Patel_2014_neutropenia_schedule"
  units <- list(
    time = "h",
    dosing = "umol",
    concentration = "umol/L",
    anc = "10^9 cells/L"
  )

  compartmentData <- list(
    central = list(analyte = "etoposide", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "etoposide", units = "umol", specimen = "plasma", verified = TRUE),
    prol = list(analyte = "neutrophils", units = "10^9 cells/L", specimen = "not applicable", verified = TRUE),
    transit1 = list(analyte = "neutrophils", units = "10^9 cells/L", specimen = "not applicable", verified = TRUE),
    transit2 = list(analyte = "neutrophils", units = "10^9 cells/L", specimen = "not applicable", verified = TRUE),
    transit3 = list(analyte = "neutrophils", units = "10^9 cells/L", specimen = "not applicable", verified = TRUE),
    circ = list(analyte = "neutrophils", units = "10^9 cells/L", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    disease_state = "Simulated virtual cancer population receiving etoposide chemotherapy",
    dose_range = paste(
      "Simulation schedules at an equivalent total dose of 50 mg/m^2 (low)",
      "or 100 mg/m^2 (high) given as 30-min infusions for 5 days every",
      "3 weeks, and fractionated over various days-on/days-off patterns",
      "(Table 1)"
    ),
    notes = paste(
      "No subjects were fitted in this paper: the Friberg PD parameters are",
      "from Friberg et al. 2006 and the PK parameters from Toffoli et al.",
      "2004. Population simulations used 1000 virtual patients with",
      "inter-individual variability on Circ0, MTT and the drug-effect",
      "parameters, but the variance magnitudes are not reported here (they",
      "derive from the cited references, which are not on disk), so the",
      "packaged model is typical-value only."
    )
  )

  ini({
    # ---- Etoposide PK (fixed; Table S1, Toffoli et al. 2004).
    # Two-compartment model. The source reports the micro-rate constants
    # K12 = 0.14 1/h and K21 = 0.06 1/h; these are re-expressed as the
    # canonical Q and Vp: Q = K12 * Vc = 0.14 * 6 = 0.84 L/h, and
    # Vp = Q / K21 = 0.84 / 0.06 = 14 L. Amounts in umol, concentrations in
    # umol/L (convert a mg dose with the etoposide molar mass 588.6 g/mol). ----
    lcl <- fixed(log(1.14))
    label("Etoposide clearance CL (L/h)") # Table S1: CL = 1.14 L/h
    lvc <- fixed(log(6))
    label("Etoposide central volume Vc (L)") # Table S1: V = 6 L
    lq <- fixed(log(0.84))
    label("Etoposide intercompartmental clearance Q (L/h)") # Table S1: Q = K12 * Vc = 0.14 * 6
    lvp <- fixed(log(14))
    label("Etoposide peripheral volume Vp (L)") # Table S1: Vp = Q / K21 = 0.84 / 0.06

    # ---- Myelosuppression PD (fixed; Table 2, from Friberg et al. 2006).
    # Inhibitory Emax effect on proliferation. ----
    lcirc0 <- fixed(log(5.45))
    label("Baseline absolute neutrophil count Circ0 (10^9 cells/L)") # Table 2: Circ0 = 5.45 x10^9/L
    lmtt <- fixed(log(135))
    label("Mean transit time MTT through the maturation chain (h)") # Table 2: MTT = 135 h
    pow_feedback <- fixed(0.174)
    label("Feedback exponent gamma on (Circ0/circ) (unitless)") # Table 2: gamma = 0.174
    limax <- fixed(log(1.57))
    label("Maximum inhibitory etoposide effect on proliferation Imax (unitless)") # Table 2: Imax = 1.57
    lic50 <- fixed(log(5.2))
    label("Etoposide concentration at half-maximal effect IC50 (umol/L)") # Table 2: IC50 = 5.2 uM

    # Placeholder residual so rxode2 accepts the ANC observation; the source
    # reports no residual error for this simulation model (not from source).
    propSd <- fixed(0.05)
    label("Placeholder proportional residual error on ANC (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # ---- Etoposide two-compartment PK ----
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc

    # ---- Friberg myelosuppression PD (Figure 1a; Methods S1 Eqs. S1-S6).
    # Three transit compartments, so ktr = (3 + 1) / MTT. ----
    circ0 <- exp(lcirc0)
    mtt <- exp(lmtt)
    imax <- exp(limax)
    ic50 <- exp(lic50)
    ktr <- 4 / mtt

    edrug <- 1 - imax * Cc / (ic50 + Cc)
    feed <- abs(circ0 / circ)^pow_feedback

    d/dt(prol) <- ktr * prol * edrug * feed - ktr * prol
    d/dt(transit1) <- ktr * prol - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(circ) <- ktr * transit3 - ktr * circ

    prol(0) <- circ0
    transit1(0) <- circ0
    transit2(0) <- circ0
    transit3(0) <- circ0
    circ(0) <- circ0

    ANC <- circ
    ANC ~ prop(propSd)
  })
}
