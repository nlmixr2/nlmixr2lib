Patel_2014_docetaxel <- function() {
  description <- paste(
    "Semi-mechanistic (Friberg) PK/PD model of docetaxel-induced",
    "neutropenia, assembled by Patel 2014 to study the pharmacokinetic",
    "driver of the neutrophil nadir under alternative dose schedules. A",
    "fixed three-compartment literature PK model (Sandstrom 2005) drives a",
    "Friberg 2002 myelosuppression chain (proliferating pool, three transit",
    "compartments and a circulating pool with the (Circ0/circ)^gamma",
    "feedback). The docetaxel effect on proliferation is an inhibitory Emax",
    "(Imax) function of the plasma concentration, 1 - Imax*Cc/(IC50+Cc),",
    "with the PD parameters taken from Friberg 2006. All parameters are",
    "fixed typical values used for simulation; the source applied",
    "inter-individual variability on Circ0, MTT and the drug-effect",
    "parameters but did not report its magnitude (see the vignette).",
    sep = " "
  )
  reference <- paste(
    "Patel M, Palani S, Chakravarty A, Yang J, Shyu WC, Mettetal JT.",
    "Dose schedule optimization and the pharmacokinetic driver of",
    "neutropenia. PLoS One. 2014;9(10):e109892.",
    "doi:10.1371/journal.pone.0109892. PMCID: PMC4215876.",
    "PD parameters: Table 2 (from Friberg et al. 2006). PK parameters:",
    "Table S1 (from Sandstrom, Lindman et al. 2005). Model structure:",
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
    central = list(analyte = "docetaxel", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "docetaxel", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "docetaxel", units = "umol", specimen = "plasma", verified = TRUE),
    prol = list(analyte = "neutrophils", units = "10^9 cells/L", specimen = "not applicable", verified = TRUE),
    transit1 = list(analyte = "neutrophils", units = "10^9 cells/L", specimen = "not applicable", verified = TRUE),
    transit2 = list(analyte = "neutrophils", units = "10^9 cells/L", specimen = "not applicable", verified = TRUE),
    transit3 = list(analyte = "neutrophils", units = "10^9 cells/L", specimen = "not applicable", verified = TRUE),
    circ = list(analyte = "neutrophils", units = "10^9 cells/L", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    disease_state = "Simulated virtual cancer population receiving docetaxel chemotherapy",
    dose_range = paste(
      "Simulation schedules at an equivalent total dose of 60 mg/m^2 (low)",
      "or 100 mg/m^2 (high) every 3 weeks, given as IV bolus and fractionated",
      "over various days-on/days-off patterns (Table 1, Figure 1b)"
    ),
    notes = paste(
      "No subjects were fitted in this paper: the Friberg PD parameters are",
      "from Friberg et al. 2006 and the PK parameters from Sandstrom et al.",
      "2005. Population simulations used 1000 virtual patients with",
      "inter-individual variability on Circ0, MTT and the drug-effect",
      "parameters, but the variance magnitudes are not reported here (they",
      "derive from the cited references, which are not on disk), so the",
      "packaged model is typical-value only."
    )
  )

  ini({
    # ---- Docetaxel PK (fixed; Table S1, Sandstrom et al. 2005).
    # Three-compartment model. Amounts in umol, concentrations in umol/L
    # (convert a mg dose with the docetaxel molar mass 807.9 g/mol). ----
    lcl <- fixed(log(39.5))
    label("Docetaxel clearance CL (L/h)") # Table S1: CL = 39.5 L/h
    lvc <- fixed(log(11.1))
    label("Docetaxel central volume Vc (L)") # Table S1: V = 11.1 L
    lq <- fixed(log(8.76))
    label("Docetaxel intercompartmental clearance Q, central <-> first peripheral (L/h)") # Table S1: Q2 = 8.76 L/h
    lvp <- fixed(log(15.4))
    label("Docetaxel first peripheral volume Vp (L)") # Table S1: V2 = 15.4 L
    lq2 <- fixed(log(31.3))
    label("Docetaxel intercompartmental clearance Q2, central <-> second peripheral (L/h)") # Table S1: Q3 = 31.3 L/h
    lvp2 <- fixed(log(2340))
    label("Docetaxel second peripheral volume Vp2 (L)") # Table S1: V3 = 2340 L

    # ---- Myelosuppression PD (fixed; Table 2, from Friberg et al. 2006).
    # Inhibitory Emax effect on proliferation. ----
    lcirc0 <- fixed(log(5.05))
    label("Baseline absolute neutrophil count Circ0 (10^9 cells/L)") # Table 2: Circ0 = 5.05 x10^9/L
    lmtt <- fixed(log(88.7))
    label("Mean transit time MTT through the maturation chain (h)") # Table 2: MTT = 88.7 h
    pow_feedback <- fixed(0.161)
    label("Feedback exponent gamma on (Circ0/circ) (unitless)") # Table 2: gamma = 0.161
    limax <- fixed(log(83.9))
    label("Maximum inhibitory docetaxel effect on proliferation Imax (unitless)") # Table 2: Imax = 83.9
    lic50 <- fixed(log(7.17))
    label("Docetaxel concentration at half-maximal effect IC50 (umol/L)") # Table 2: IC50 = 7.17 uM

    # Placeholder residual so rxode2 accepts the ANC observation; the source
    # reports no residual error for this simulation model (not from source).
    propSd <- fixed(0.05)
    label("Placeholder proportional residual error on ANC (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # ---- Docetaxel three-compartment PK ----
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

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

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
