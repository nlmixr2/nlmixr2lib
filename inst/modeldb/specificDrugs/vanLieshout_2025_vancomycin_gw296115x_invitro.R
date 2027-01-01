vanLieshout_2025_vancomycin_gw296115x_invitro <- function() {
  description <- paste(
    "In vitro (HeLa cells infected with methicillin-resistant Staphylococcus",
    "aureus USA300 LAC JE2). Semi-mechanistic host-pathogen pharmacodynamic",
    "model (Model 4) of extracellular and intracellular S. aureus dynamics",
    "under monotherapy and combination therapy with the antibiotic vancomycin",
    "and the host-directed therapy (HDT) kinase modulator GW296115X. Uninfected",
    "target host cells (target) are infected by extracellular bacteria",
    "(bact_extracellular) at second-order rate beta, taking up N0 bacteria per",
    "newly infected host cell into the first of 18 infection-stage transit",
    "compartments (infected0..infected17, n = 17 steps). Intracellular",
    "bacterial growth (kgrow_intracellular) starts after lag tdelay and is",
    "approximated by host-cell transit at rate sg = kgrow_intracellular / rg",
    "with per-stage bacterial load N0 * (1 + rg)^k, where",
    "rg = (N / N0)^(1 / n) - 1; terminal infected cells (infected17) lyse at",
    "rate delta, releasing N bacteria into bact_extracellular. Extracellular",
    "bacteria grow logistically with carrying capacity K and post-dosing growth",
    "reduction fgrow_lysis_reduction. Vancomycin inhibits/kills extracellular",
    "bacteria proportionally to extracellular growth via a sigmoidal Emax",
    "function (CONC_VANCOMYCIN_NM), whereas GW296115X mediates first-order",
    "clearance of infected host cells across all transit stages back to",
    "uninfected target cells via a sigmoidal Emax function (CONC_GW296115X_NM).",
    "Experimental timeline starts at infection (t = 0 h, MOI 10); extracellular",
    "bacteria are removed by gentamicin wash at t = 1.0 h (evid = 5,",
    "cmt = 'bact_extracellular', amt = 0), and static drug treatment starts at",
    "tdose = 1.25 h through 17.25 h (16 h post-dosing). Source: PAGE 33 (2025)",
    "abstract 11723 and poster."
  )
  reference <- "van Lieshout B, van den Biggelaar R, van Hasselt C, Saris A, van Wijk R. A Model-Based Framework for Intracellular Pathogen Pharmacodynamics to Accelerate the Translation of Host-Directed Therapies. PAGE 33 (2025) Abstr 11723 [www.page-meeting.org/?abstract=11723]."
  vignette <- "vanLieshout_2025_vancomycin_gw296115x_invitro"

  paper_specific_compartments <- c("bact_extracellular")
  paper_specific_compartment_pattern <- "^infected[0-9]+$"
  paper_specific_parameters <- c(
    "fgrow_lysis_reduction",
    "log10_carrying_capacity",
    "lbact_extracellular0",
    "lburst_size",
    "luptake_n0",
    "n_transit",
    "t_drug_start"
  )

  units <- list(
    time = "h",
    dosing = "nM (static bath concentrations supplied as covariates CONC_VANCOMYCIN_NM and CONC_GW296115X_NM)",
    concentration = "CFU (total bacterial burden cfu = bact_extracellular + bact_intracellular)"
  )

  covariateData <- list(
    CONC_VANCOMYCIN_NM = list(
      description = "Static bath concentration of vancomycin in the in vitro HeLa/S. aureus co-culture assay",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested across an 8-point concentration range: 0, 10, 30, 100, 300,",
        "1000, 3000 and 10000 nM (0 and 10^1, 10^1.5, ..., 10^4 nM; Poster",
        "Figures 1 and 6C) in monotherapy and full 8x8 checkerboard",
        "combination with GW296115X. Applied after tdose = 1.25 h (0 h",
        "post-dosing)."
      ),
      source_name = "Vancomycin (nM)"
    ),
    CONC_GW296115X_NM = list(
      description = "Static bath concentration of the host-directed therapy (HDT) kinase modulator GW296115X in the in vitro HeLa/S. aureus co-culture assay",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested across an 8-point concentration range: 0, 10, 30, 100, 300,",
        "1000, 3000 and 10000 nM (0 and 10^1, 10^1.5, ..., 10^4 nM; Poster",
        "Figures 1 and 6C) in monotherapy and full 8x8 checkerboard",
        "combination with vancomycin. Applied after tdose = 1.25 h (0 h",
        "post-dosing)."
      ),
      source_name = "GW296115X (nM)"
    )
  )

  compartmentData <- list(
    bact_extracellular = list(
      analyte = "Staphylococcus aureus USA300 LAC JE2, extracellular bacteria",
      units = "CFU",
      specimen = "culture medium",
      verified = TRUE
    ),
    target = list(
      analyte = "uninfected HeLa host cells",
      units = "cells",
      specimen = "culture medium",
      verified = TRUE
    ),
    infected0 = list(
      analyte = "Staphylococcus aureus-infected HeLa host cells, transit stage 0 (initial uptake N0 CFU/cell)",
      units = "cells",
      specimen = "culture medium",
      verified = TRUE
    ),
    infected1 = list(
      analyte = "Staphylococcus aureus-infected HeLa host cells, transit stage 1",
      units = "cells",
      specimen = "culture medium",
      verified = TRUE
    ),
    infected2 = list(
      analyte = "Staphylococcus aureus-infected HeLa host cells, transit stage 2",
      units = "cells",
      specimen = "culture medium",
      verified = TRUE
    ),
    infected3 = list(
      analyte = "Staphylococcus aureus-infected HeLa host cells, transit stage 3",
      units = "cells",
      specimen = "culture medium",
      verified = TRUE
    ),
    infected4 = list(
      analyte = "Staphylococcus aureus-infected HeLa host cells, transit stage 4",
      units = "cells",
      specimen = "culture medium",
      verified = TRUE
    ),
    infected5 = list(
      analyte = "Staphylococcus aureus-infected HeLa host cells, transit stage 5",
      units = "cells",
      specimen = "culture medium",
      verified = TRUE
    ),
    infected6 = list(
      analyte = "Staphylococcus aureus-infected HeLa host cells, transit stage 6",
      units = "cells",
      specimen = "culture medium",
      verified = TRUE
    ),
    infected7 = list(
      analyte = "Staphylococcus aureus-infected HeLa host cells, transit stage 7",
      units = "cells",
      specimen = "culture medium",
      verified = TRUE
    ),
    infected8 = list(
      analyte = "Staphylococcus aureus-infected HeLa host cells, transit stage 8",
      units = "cells",
      specimen = "culture medium",
      verified = TRUE
    ),
    infected9 = list(
      analyte = "Staphylococcus aureus-infected HeLa host cells, transit stage 9",
      units = "cells",
      specimen = "culture medium",
      verified = TRUE
    ),
    infected10 = list(
      analyte = "Staphylococcus aureus-infected HeLa host cells, transit stage 10",
      units = "cells",
      specimen = "culture medium",
      verified = TRUE
    ),
    infected11 = list(
      analyte = "Staphylococcus aureus-infected HeLa host cells, transit stage 11",
      units = "cells",
      specimen = "culture medium",
      verified = TRUE
    ),
    infected12 = list(
      analyte = "Staphylococcus aureus-infected HeLa host cells, transit stage 12",
      units = "cells",
      specimen = "culture medium",
      verified = TRUE
    ),
    infected13 = list(
      analyte = "Staphylococcus aureus-infected HeLa host cells, transit stage 13",
      units = "cells",
      specimen = "culture medium",
      verified = TRUE
    ),
    infected14 = list(
      analyte = "Staphylococcus aureus-infected HeLa host cells, transit stage 14",
      units = "cells",
      specimen = "culture medium",
      verified = TRUE
    ),
    infected15 = list(
      analyte = "Staphylococcus aureus-infected HeLa host cells, transit stage 15",
      units = "cells",
      specimen = "culture medium",
      verified = TRUE
    ),
    infected16 = list(
      analyte = "Staphylococcus aureus-infected HeLa host cells, transit stage 16",
      units = "cells",
      specimen = "culture medium",
      verified = TRUE
    ),
    infected17 = list(
      analyte = "Staphylococcus aureus-infected HeLa host cells, terminal transit stage 17 (lysis at burst size N CFU/cell)",
      units = "cells",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (HeLa cells co-cultured with luminescent methicillin-resistant Staphylococcus aureus USA300 LAC JE2)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Luminescent methicillin-resistant Staphylococcus aureus USA300 LAC JE2",
    host_cell_line = "HeLa cells (2e4 cells seeded, overnight incubation)",
    infection_protocol = "MOI 10 (2e5 CFU / 2e4 HeLa cells) for 1 h (-1.25 to -0.25 h relative to dosing), followed by gentamicin wash at -0.25 h removing extracellular bacteria (~50% host cells infected) and dosing at 0 h (Poster Figure 1)",
    concentration_range = "0, 10, 30, 100, 300, 1000, 3000, 10000 nM of vancomycin and GW296115X in monotherapy and 8x8 checkerboard combination",
    assay = "Bacterial luminescence (relative light units, RLU) measured every 15 min for 16 h post-dosing; LLOQ 14.4 RLU handled with the M3 method in NONMEM 7.5",
    disease_state = "not applicable (in vitro intracellular MRSA infection assay)",
    notes = paste(
      "Source is PAGE 33 (2025) abstract 11723 and accompanying poster; in vitro",
      "assay data originally described in van den Biggelaar et al. (2024)",
      "Front Cell Infect Microbiol 14. Structural models 1-4 were first",
      "characterized in rxode2 and the final Model 4 was fitted in NONMEM 7.5.",
      "Number of experimental replicates per checkerboard cell is not stated;",
      "the CFU-to-RLU luminescence scaling factor and any inter-replicate/IIV",
      "terms are not reported in the abstract or poster (see vignette Errata)."
    )
  )

  ini({
    # --- Bacterial growth and host-pathogen structural parameters (Poster Fig 6B) ---
    lkgrow_extracellular <- fixed(log(1.63))
    label("Extracellular bacterial growth rate constant pre-dosing, kg^e (1/h)") # Poster Fig 6B: k_g^e = 1.63 h^-1 (Fixed)

    fgrow_lysis_reduction <- 0.759
    label("Post-dosing fractional reduction in extracellular bacterial growth rate, kg,lysis^e (unitless)") # Poster Fig 6B: k_{g,lysis}^e = 0.759 (95% CI 0.748-0.77); sw1 = 1 - 0.759 = 0.241 -> post-dose k_g^e = 0.393 1/h

    lkgrow_intracellular <- log(0.5)
    label("Intracellular bacterial growth rate constant, kg^i (1/h)") # Poster Fig 6B: k_g^i = 0.5 h^-1 (95% CI 0.485-0.515)

    log10_carrying_capacity <- fixed(7.73)
    label("System carrying capacity for total bacterial burden, K (log10 CFU)") # Poster Fig 6B: K = 7.73 log10(CFU) (Fixed)

    ltlag_growth_intracellular <- log(2.92)
    label("Delay from infection onset before intracellular bacterial growth begins, tdelay (h)") # Poster Fig 6B: t_delay = 2.92 h (95% CI 2.827-3.013)

    lbact_extracellular0 <- fixed(log(2e5))
    label("Initial extracellular bacterial inoculum at infection, Be(t=0) (CFU)") # Poster Fig 6B: B^cov_{t=0} = 2*10^5 CFU (Fixed); Fig 1 MOI 10

    ltarget0 <- fixed(log(2e4))
    label("Initial uninfected HeLa host cell count at infection, T(t=0) (cells)") # Poster Fig 6B: T_{t=0} = 2*10^4 cells (Fixed)

    lkinfect <- fixed(log(1.5e-6))
    label("Second-order host-cell infection rate constant, beta (1/(CFU*h))") # Poster Fig 6B: beta = 1.5*10^-6 (printed as h^-1; dimensionally 1/(CFU*h), Fixed)

    lkdeath_infected <- log(10^0.942)
    label("First-order lysis rate constant of terminal infected host cells, delta (1/h)") # Poster Fig 6B: delta = 0.942 log10(h^-1) (95% CI 0.258-1.626), i.e. 10^0.942 = 8.75 1/h

    lburst_size <- log(98.4)
    label("Intracellular bacterial carrying capacity or burst size per lysing host cell, N (CFU)") # Poster Fig 6B: N = 98.4 CFU (95% CI 90.19-106.61)

    luptake_n0 <- fixed(log(2.745))
    label("Extracellular bacterial uptake per newly infected host cell, N0 (CFU)") # Poster Fig 6B: N_0 = 2.745 CFU (Fixed)

    n_transit <- fixed(17)
    label("Number of intracellular growth transit steps, n (unitless)") # Poster Fig 6B: n = 17 (Fixed); defines 18 states infected0..infected17

    t_drug_start <- fixed(1.25)
    label("Time of drug administration relative to infection start, tdose (h)") # Poster Fig 1: infection at -1.25 h, wash at -0.25 h (t = 1.0 h), dose at 0 h (t = 1.25 h)

    # --- Host-directed therapy (GW296115X) pharmacodynamics (Poster Fig 6B) ---
    lemax_hdt <- log(0.378)
    label("Maximum first-order infected-cell clearance rate constant for GW296115X, EMAX_HDT (1/h)") # Poster Fig 6B: EMAX_HDT = 0.378 h^-1 (95% CI 0.361-0.395); Abstract: 0.38 /h

    lec50_hdt <- log(10^3.18)
    label("Half-maximal effective concentration of GW296115X, EC50_HDT (nM)") # Poster Fig 6B: EC50_HDT = 3.18 log10(nM) (95% CI 3.149-3.211) = 1513.6 nM; Abstract: 1.51 uM

    hill_hdt <- 1.53
    label("Hill exponent for GW296115X sigmoidal Emax effect, Hill_HDT (unitless)") # Poster Fig 6B: Hill_HDT = 1.53 (95% CI 1.297-1.763)

    # --- Antibiotic (vancomycin) pharmacodynamics (Poster Fig 6B) ---
    lemax_antibiotic <- log(4.16)
    label("Maximum proportional effect of vancomycin on extracellular growth, EMAX_AB (unitless)") # Poster Fig 6B: EMAX_AB = 4.16 unitless '-' (95% CI 3.074-5.246); Abstract prints '4.16 /h'

    lec50_antibiotic <- log(10^3.75)
    label("Half-maximal effective concentration of vancomycin, EC50_AB (nM)") # Poster Fig 6B: EC50_AB = 3.75 log10(nM) (95% CI 3.619-3.881) = 5623.4 nM; Abstract: 5.62 uM

    hill_antibiotic <- 2.21
    label("Hill exponent for vancomycin sigmoidal Emax effect, Hill_AB (unitless)") # Poster Fig 6B: Hill_AB = 2.21 (95% CI 1.644-2.776)

    # --- Inter-individual / inter-replicate variability ---
    # Not reported in the PAGE 2025 abstract or poster; encoded as fixed(0)
    # rather than substituting class-typical placeholders (see vignette Errata).
    etalkgrow_intracellular ~ fixed(0) # IIV not reported in PAGE 2025 abstract or poster
    etalemax_hdt ~ fixed(0)            # IIV not reported in PAGE 2025 abstract or poster
    etalemax_antibiotic ~ fixed(0)     # IIV not reported in PAGE 2025 abstract or poster

    # --- Residual error (Poster Fig 6B) ---
    propSd <- 0.396
    label("Proportional residual unexplained variability, RUV_prop (fraction)") # Poster Fig 6B: RUV_prop = 39.6 CV% (95% CI 38.4-40.8); Fig 6C LLOQ 14.4 RLU (M3)
  })

  model({
    # 1. Structural and PD parameters
    kgrow_extracellular <- exp(lkgrow_extracellular)
    kgrow_intracellular <- exp(lkgrow_intracellular + etalkgrow_intracellular)
    carrying_capacity <- 10^log10_carrying_capacity
    tlag_growth_intracellular <- exp(ltlag_growth_intracellular)
    bact_extracellular0 <- exp(lbact_extracellular0)
    target0 <- exp(ltarget0)
    kinfect <- exp(lkinfect)
    kdeath_infected <- exp(lkdeath_infected)
    burst_size <- exp(lburst_size)
    uptake_n0 <- exp(luptake_n0)

    emax_hdt <- exp(lemax_hdt + etalemax_hdt)
    ec50_hdt <- exp(lec50_hdt)
    emax_antibiotic <- exp(lemax_antibiotic + etalemax_antibiotic)
    ec50_antibiotic <- exp(lec50_antibiotic)

    # 2. Derived intracellular transit-growth rate (Poster Fig 3, Model 4)
    # Per-stage bacterial growth factor rg and infection-stage transit rate sg.
    rg <- (burst_size / uptake_n0)^(1 / n_transit) - 1
    sg_base <- kgrow_intracellular / rg

    # Growth delay tdelay from infection onset (t = 0 h -> 1.67 h post-dosing)
    sg <- 0
    if (t > tlag_growth_intracellular) {
      sg <- sg_base
    }

    # Post-dosing extracellular growth switch sw1 (Poster Fig 6A) and drug
    # exposure activation after tdose = 1.25 h (Poster Fig 1).
    sw1 <- 1
    eff_hdt <- 0
    eff_ab <- 0
    if (t > t_drug_start) {
      sw1 <- 1 - fgrow_lysis_reduction
      eff_hdt <- emax_hdt * (CONC_GW296115X_NM^hill_hdt) /
        (ec50_hdt^hill_hdt + CONC_GW296115X_NM^hill_hdt)
      eff_ab <- emax_antibiotic * (CONC_VANCOMYCIN_NM^hill_antibiotic) /
        (ec50_antibiotic^hill_antibiotic + CONC_VANCOMYCIN_NM^hill_antibiotic)
    }

    # 3. Derived intracellular bacterial burden and total infected host cells
    # Model 4 (Poster Fig 3): Bi(t) = sum_{k=0}^{n} I_k(t) * N0 * (1 + rg)^k
    bact_intracellular <- uptake_n0 * (
      infected0 +
        infected1 * (1 + rg)^1 +
        infected2 * (1 + rg)^2 +
        infected3 * (1 + rg)^3 +
        infected4 * (1 + rg)^4 +
        infected5 * (1 + rg)^5 +
        infected6 * (1 + rg)^6 +
        infected7 * (1 + rg)^7 +
        infected8 * (1 + rg)^8 +
        infected9 * (1 + rg)^9 +
        infected10 * (1 + rg)^10 +
        infected11 * (1 + rg)^11 +
        infected12 * (1 + rg)^12 +
        infected13 * (1 + rg)^13 +
        infected14 * (1 + rg)^14 +
        infected15 * (1 + rg)^15 +
        infected16 * (1 + rg)^16 +
        infected17 * (1 + rg)^17
    )

    infected_total <- infected0 + infected1 + infected2 + infected3 +
      infected4 + infected5 + infected6 + infected7 + infected8 +
      infected9 + infected10 + infected11 + infected12 + infected13 +
      infected14 + infected15 + infected16 + infected17

    # 4. ODE system (Poster Figs 2, 3, and 6A)
    # Extracellular bacteria: logistic growth modulated by sw1 and vancomycin
    # proportional effect (1 - eff_ab), uptake into newly infected host cells
    # (-N0 * beta * Be * T), and release from lysing terminal infected cells
    # (+delta * N * I_17).
    d/dt(bact_extracellular) <- kgrow_extracellular *
      (1 - (bact_extracellular + bact_intracellular) / carrying_capacity) *
      sw1 * (1 - eff_ab) * bact_extracellular -
      uptake_n0 * kinfect * bact_extracellular * target +
      kdeath_infected * burst_size * infected17

    # Uninfected target HeLa cells: depleted by infection (-beta * Be * T) and
    # replenished by HDT-mediated intracellular clearance across all transit
    # stages (+sum_{k=0}^{n} I_k * EFF_HDT; Poster Fig 6A).
    d/dt(target) <- -kinfect * bact_extracellular * target + eff_hdt * infected_total

    # Infected host-cell transit chain (I_0 .. I_17, Poster Fig 3 & Fig 6A)
    d/dt(infected0) <- kinfect * bact_extracellular * target - sg * infected0 - eff_hdt * infected0
    d/dt(infected1) <- sg * (infected0 - infected1) - eff_hdt * infected1
    d/dt(infected2) <- sg * (infected1 - infected2) - eff_hdt * infected2
    d/dt(infected3) <- sg * (infected2 - infected3) - eff_hdt * infected3
    d/dt(infected4) <- sg * (infected3 - infected4) - eff_hdt * infected4
    d/dt(infected5) <- sg * (infected4 - infected5) - eff_hdt * infected5
    d/dt(infected6) <- sg * (infected5 - infected6) - eff_hdt * infected6
    d/dt(infected7) <- sg * (infected6 - infected7) - eff_hdt * infected7
    d/dt(infected8) <- sg * (infected7 - infected8) - eff_hdt * infected8
    d/dt(infected9) <- sg * (infected8 - infected9) - eff_hdt * infected9
    d/dt(infected10) <- sg * (infected9 - infected10) - eff_hdt * infected10
    d/dt(infected11) <- sg * (infected10 - infected11) - eff_hdt * infected11
    d/dt(infected12) <- sg * (infected11 - infected12) - eff_hdt * infected12
    d/dt(infected13) <- sg * (infected12 - infected13) - eff_hdt * infected13
    d/dt(infected14) <- sg * (infected13 - infected14) - eff_hdt * infected14
    d/dt(infected15) <- sg * (infected14 - infected15) - eff_hdt * infected15
    d/dt(infected16) <- sg * (infected15 - infected16) - eff_hdt * infected16
    d/dt(infected17) <- sg * infected16 - kdeath_infected * infected17 - eff_hdt * infected17

    # 5. Initial conditions at infection start (t = 0 h, MOI 10; Poster Fig 6B)
    # To simulate the experimental gentamicin wash at t = 1.0 h (-0.25 h
    # relative to dosing), include an event row with
    # evid = 5, cmt = "bact_extracellular", amt = 0, time = 1.0.
    bact_extracellular(0) <- bact_extracellular0
    target(0) <- target0

    # 6. Observation and residual error
    # Total bacterial burden in CFU (CFU-to-RLU luminescence scaling factor is
    # not reported in the PAGE 2025 abstract or poster; proportional error
    # RUV_prop = 39.6% CV is scale-invariant).
    cfu <- bact_extracellular + bact_intracellular
    cfu ~ prop(propSd)
  })
}
