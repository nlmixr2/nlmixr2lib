Cao_2017_oseltamivir_tiv_qsp <- function() {
  description <- paste(
    "QSP. Target cell-limited (TIV) within-host influenza A virus dynamic",
    "model coupled to a one-compartment oral oseltamivir / plasma oseltamivir",
    "carboxylate (OC) pharmacokinetic model (Cao and McCaw 2017). Three",
    "within-host ODE states track free virus (virus, EID50/mL), uninfected",
    "susceptible upper respiratory tract epithelial cells (target, cells) with",
    "logistic regrowth, and virus-infected epithelial cells (infected, cells),",
    "with no innate or adaptive immune response compartments. Oral oseltamivir",
    "dosed into depot (mg; standard regimen 75 mg every 12 h starting 28 h",
    "post-infection) is absorbed at rate ka into plasma OC (central, mg;",
    "concentration Cc = omega_oc * central in ng/mL, oscillating between 167",
    "and 332 ng/mL at steady state), reducing viral production by",
    "1 - emax * Cc / (Cc + ec50). The viral-dynamic parameters are taken from",
    "Cao et al. (2016) calibrated to murine influenza infection (Miao et al.",
    "2010), coupled to human adult oseltamivir carboxylate PK parameters.",
    "Deterministic typical-value ODE model: no between-subject variability and",
    "no residual error. Time 0 is the start of infection; EC50 defaults to",
    "30 ng/mL as in the authors' supplementary MATLAB code and is varied across",
    "10-800 ng/mL in the paper's analyses. The companion immune-response model",
    "is modellib('Cao_2017_oseltamivir_ir_qsp').",
    sep = " "
  )
  reference <- paste(
    "Cao P, McCaw JM. (2017). The Mechanisms for Within-Host Influenza Virus",
    "Control Affect Model-Based Assessment and Prediction of Antiviral",
    "Treatment. Viruses 9(8):197. doi:10.3390/v9080197.",
    "Equations (1)-(3) and (15)-(16), parameter values from Table 1 and",
    "Sections 2.2-2.3, and the authors' MATLAB implementation in Supplementary",
    "Material Section 2. Viral-dynamic parameters were adopted from Cao et al.",
    "(2016) PLoS Comput Biol 12:e1005272 (fitted to murine data from Miao et",
    "al. 2010 J Virol 84:6687-6698); human OC PK parameters from Canini et al.",
    "(2014) PLoS Comput Biol 10:e1003568 and Wattanagoon et al. (2009)",
    "Antimicrob Agents Chemother 53:945-952.",
    sep = " "
  )
  vignette <- "Cao_2017_oseltamivir_influenza"

  dosing <- "depot"

  paper_specific_parameters <- c("kuptake_virus", "sf_cc_oc", "prod_virus")
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "ng/mL for plasma oseltamivir carboxylate Cc; EID50/mL for free virus; cells for target and infected epithelial cells"
  )

  # Verified against Cao 2017 Sections 2.1, 2.3, Table 1, and Supplementary
  # Material Section 2 (MATLAB code).
  compartmentData <- list(
    depot = list(
      analyte = "oseltamivir",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "oseltamivir carboxylate",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    virus = list(
      analyte = "free influenza A virus",
      units = "EID50/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    target = list(
      analyte = "uninfected susceptible upper respiratory tract epithelial cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected = list(
      analyte = "virus-infected upper respiratory tract epithelial cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  # Deterministic typical-value QSP model; no subject-level covariates.
  covariateData <- list()

  population <- list(
    species = "human + mouse",
    n_subjects = "Typical-value simulation model (no individual-level fitting in Cao 2017)",
    age_range = "13 years and older (recommended age range for standard 75 mg twice-daily oseltamivir PK regimen)",
    disease_state = "Within-host influenza A virus infection of the upper respiratory tract (TIV target cell-limited model, considered representative of in vitro assays or immunocompromised/immunosuppressed hosts)",
    dose_range = "Oseltamivir 75 mg orally every 12 h starting at 28 h post-infection (varied from 12 to 96 h post-infection in timing analyses; no-drug control uses zero dose)",
    notes = paste(
      "Hybrid mechanistic QSP simulation study. Viral-dynamic parameters",
      "(Table 1) were adopted from Cao et al. (2016), where the immune-response",
      "model was fitted to murine influenza infection data (Miao et al. 2010),",
      "and reused identically in the TIV model. The one-compartment oral",
      "oseltamivir / plasma oseltamivir carboxylate PK model (Section 2.3) uses",
      "human adult parameters (ka = 11.04 /day, ke = 2.64 /day, omega = 4.63",
      "1/kL) reproducing the observed human steady-state plasma OC range of",
      "167-332 ng/mL (Wattanagoon et al. 2009; Canini et al. 2014). EC50 is",
      "varied across 10-800 ng/mL (within a plausible 0.2-9900 ng/mL range)",
      "to examine antiviral efficacy.",
      sep = " "
    )
  )

  ini({
    # ==================================================================
    # Pharmacokinetic parameters -- Section 2.3 and Supplement Section 2.
    # All parameters in Cao 2017 are literature simulation inputs (not
    # estimated in this paper) and are wrapped in fixed().
    # ==================================================================
    lka <- fixed(log(11.04))
    label("Oseltamivir absorption rate constant, ka (1/day)") # Section 2.3: ka = 11.04 /day; Supplement Section 2 line 15
    lkel <- fixed(log(2.64))
    label("Oseltamivir carboxylate elimination rate constant, ke (1/day)") # Section 2.3: ke = 2.64 /day; Supplement Section 2 line 16
    sf_cc_oc <- fixed(4.63)
    label("Dose-to-plasma OC concentration conversion factor, omega (1/kL)") # Section 2.3: omega = 4.63 1/kL (1 mg/kL = 1 ng/mL); Supplement Section 2 line 19

    # ==================================================================
    # Antiviral pharmacodynamic parameters -- Section 2.3 and Supplement
    # Section 2. EC50 defaults to 30 ng/mL as in the authors' MATLAB code
    # and is varied across 10-800 ng/mL in Figures 4-5 and 8-9.
    # ==================================================================
    emax <- fixed(0.98)
    label("Maximum antiviral inhibition of viral production, epsilon_max (fraction)") # Section 2.3: epsilon_max = 0.98; Supplement Section 2 line 18
    lec50 <- fixed(log(30))
    label("Plasma OC concentration for half-maximal antiviral effect, EC50 (ng/mL)") # Supplement Section 2 line 17: EC50 = 30 ng/mL (varied 10-800 ng/mL in Figures 4-9)

    # ==================================================================
    # Within-host viral-dynamic parameters (TIV model) -- Table 1,
    # Section 2.2, and Supplement Section 2. Viral load unit [uV] is
    # EID50/mL (encoded as U/mL in the unit slot).
    # ==================================================================
    target0 <- fixed(7e7)
    label("Initial and carrying-capacity number of URT epithelial cells, T0 (cells)") # Table 1: T0 = 7e7 cells; Supplement Section 2 line 9
    virus0 <- fixed(1e4)
    label("Initial free influenza virus load at infection, V0; EID50/mL (U/mL)") # Section 2.2: V(0) = 1e4; Supplement Section 2 line 8
    kgrow_target <- fixed(0.8)
    label("Basal regrowth rate of healthy target cells, gT (1/day)") # Table 1: gT = 0.8 /day; Supplement Section 2 line 10
    prod_virus <- fixed(210)
    label("Viral production rate per infected cell, pV; EID50/mL per cell per day ((U/mL)/cell/day)") # Table 1: pV = 210 [uV]/cell/day; Supplement Section 2 line 5
    kel_virus <- fixed(5)
    label("Nonspecific free-virus clearance rate, deltaV (1/day)") # Table 1: deltaV = 5 /day; Supplement Section 2 line 11
    kdeath_infected <- fixed(2)
    label("Nonspecific death rate of infected cells, deltaI (1/day)") # Table 1: deltaI = 2 /day; Supplement Section 2 line 12
    kuptake_virus <- fixed(5e-7)
    label("Rate of viral consumption by binding to target cells, beta (1/cell/day)") # Table 1: beta = 5e-7 /cell/day; Supplement Section 2 line 6
    kinfect <- fixed(3e-8)
    label("Rate of target-cell infection by free virus, beta'; per EID50/mL per day (1/(U/mL)/day)") # Table 1: beta' = 3e-8 /[uV]/day; Supplement Section 2 line 7
  })

  model({
    ka <- exp(lka)
    kel <- exp(lkel)
    ec50 <- exp(lec50)

    # ------------------------------------------------------------------
    # PK model -- Equation (15) and Supplement Section 2 (TIVmodel lines
    # 11-12). Keeping central as an amount in mg and scaling Cc =
    # omega_oc * central (mg * 1/kL = ng/mL) is mathematically identical
    # to dD/dt = omega * ka * De - ke * D.
    # ------------------------------------------------------------------
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- sf_cc_oc * central

    # Antiviral inhibition of viral production -- Equation (16).
    # max(Cc, 0) guards against tiny negative solver noise at zero dose.
    cc_pos <- max(Cc, 0)
    eps_drug <- emax * cc_pos / (cc_pos + ec50)

    # ------------------------------------------------------------------
    # TIV viral-dynamic ODEs -- Equations (1)-(3) and Supplement Section 2
    # (TIVmodel lines 6-8).
    # ------------------------------------------------------------------
    d/dt(virus) <- (1 - eps_drug) * prod_virus * infected - kel_virus * virus - kuptake_virus * virus * target
    d/dt(target) <- kgrow_target * target * (1 - (target + infected) / target0) - kinfect * virus * target
    d/dt(infected) <- kinfect * virus * target - kdeath_infected * infected

    # Initial conditions -- Section 2.2: (V, T, I) = (1e4, T0, 0).
    virus(0) <- virus0
    target(0) <- target0
    infected(0) <- 0

    # Derived log10 viral load (plotted in Figures 4, 8A, 9A, S1, S3).
    log10_virus <- log10(max(virus, 1e-12))
  })
}
