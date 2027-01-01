Patel_2014_topotecan <- function() {
  description <- paste(
    "Semi-mechanistic (Friberg) PK/PD model of topotecan-induced",
    "neutropenia, assembled by Patel 2014 to study the pharmacokinetic",
    "driver of the neutrophil nadir under alternative dose schedules. A",
    "fixed two-compartment literature PK model (Leger 2004) drives a Friberg",
    "2002 myelosuppression chain (proliferating pool, three transit",
    "compartments and a circulating pool with the (Circ0/circ)^gamma",
    "feedback). The topotecan effect on proliferation is a linear function",
    "of the plasma concentration, 1 - Slope*Cc, with the PD parameters taken",
    "from Kloft 2006. All parameters are fixed typical values used for",
    "simulation; the source applied inter-individual variability on Circ0,",
    "MTT and the drug-effect parameter but did not report its magnitude",
    "(see the vignette).",
    sep = " "
  )
  reference <- paste(
    "Patel M, Palani S, Chakravarty A, Yang J, Shyu WC, Mettetal JT.",
    "Dose schedule optimization and the pharmacokinetic driver of",
    "neutropenia. PLoS One. 2014;9(10):e109892.",
    "doi:10.1371/journal.pone.0109892. PMCID: PMC4215876.",
    "PD parameters: Table 2 (from Kloft et al. 2006). PK parameters:",
    "Table S1 (from Leger, Loos et al. 2004). Model structure:",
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
    central = list(analyte = "topotecan", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "topotecan", units = "umol", specimen = "plasma", verified = TRUE),
    prol = list(analyte = "neutrophils", units = "10^9 cells/L", specimen = "not applicable", verified = TRUE),
    transit1 = list(analyte = "neutrophils", units = "10^9 cells/L", specimen = "not applicable", verified = TRUE),
    transit2 = list(analyte = "neutrophils", units = "10^9 cells/L", specimen = "not applicable", verified = TRUE),
    transit3 = list(analyte = "neutrophils", units = "10^9 cells/L", specimen = "not applicable", verified = TRUE),
    circ = list(analyte = "neutrophils", units = "10^9 cells/L", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    disease_state = "Simulated virtual cancer population receiving topotecan chemotherapy",
    dose_range = paste(
      "Simulation schedules at an equivalent total dose of 1.5 mg/m^2 (low)",
      "or 4 mg/m^2 (high) given as 30-min infusions on days 1, 3 and 5 every",
      "3 weeks, and fractionated over various days-on/days-off patterns",
      "(Table 1)"
    ),
    notes = paste(
      "No subjects were fitted in this paper: the Friberg PD parameters are",
      "from Kloft et al. 2006 and the PK parameters from Leger et al. 2004.",
      "Population simulations used 1000 virtual patients with",
      "inter-individual variability on Circ0, MTT and the drug-effect",
      "parameter, but the variance magnitudes are not reported here (they",
      "derive from the cited references, which are not on disk), so the",
      "packaged model is typical-value only."
    )
  )

  ini({
    # ---- Topotecan PK (fixed; Table S1, Leger et al. 2004).
    # Two-compartment model. Amounts in umol, concentrations in umol/L
    # (convert a mg dose with the topotecan free-base molar mass
    # 421.45 g/mol). ----
    lcl <- fixed(log(25.48))
    label("Topotecan clearance CL (L/h)") # Table S1: CL = 25.48 L/h
    lvc <- fixed(log(39.9))
    label("Topotecan central volume Vc (L)") # Table S1: V = 39.9 L
    lq <- fixed(log(49.9))
    label("Topotecan intercompartmental clearance Q (L/h)") # Table S1: Q = 49.9 L/h
    lvp <- fixed(log(44.5))
    label("Topotecan peripheral volume Vp (L)") # Table S1: V2 = 44.5 L

    # ---- Myelosuppression PD (fixed; Table 2, from Kloft et al. 2006).
    # Linear effect on proliferation. ----
    lcirc0 <- fixed(log(5.02))
    label("Baseline absolute neutrophil count Circ0 (10^9 cells/L)") # Table 2: Circ0 = 5.02 x10^9/L
    lmtt <- fixed(log(137))
    label("Mean transit time MTT through the maturation chain (h)") # Table 2: MTT = 137 h
    pow_feedback <- fixed(0.101)
    label("Feedback exponent gamma on (Circ0/circ) (unitless)") # Table 2: gamma = 0.101
    lslope <- fixed(log(60.8))
    label("Linear topotecan effect Slope on proliferation (L/umol)") # Table 2: Slope = 60.8 uM^-1

    # Placeholder residual so rxode2 accepts the ANC observation; the source
    # reports no residual error for this simulation model (not from source).
    propSd <- fixed(0.05)
    label("Placeholder proportional residual error on ANC (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # ---- Topotecan two-compartment PK ----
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
    slope <- exp(lslope)
    ktr <- 4 / mtt

    edrug <- 1 - slope * Cc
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
