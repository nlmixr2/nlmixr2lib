Volkova_2012_ceftiofur_cattle_qsp <- function() {
  description <- paste(
    "QSP. Veterinary (cattle). Deterministic mechanistic PK/PD model of",
    "plasmid-mediated (blaCMY-2) resistance to ceftiofur in commensal",
    "enteric Escherichia coli in the cattle large intestine (Volkova 2012).",
    "Tracks three ODE states: ceftiofur equivalents (CE) in the large",
    "intestine (gut_lumen, amount in mg; concentration Cgut_lumen in",
    "mg/L = ug/mL = ug/g feces at 1 g/mL density, biodegrading first-order",
    "at rate lambda = 0.2 1/h), ceftiofur-sensitive E. coli",
    "(bact_susceptible, CFU/g feces), and ceftiofur-resistant",
    "blaCMY-2-carrying E. coli (bact_resistant, CFU/g feces). Parenteral",
    "ceftiofur doses (mg CE) are directed to gut_lumen with biliary-excreted",
    "fraction f_bile = 0.37 and passage lag tlag = 6 h; uniform hourly",
    "biliary excretion over 1-6 h post-injection (excretion pattern 2, the",
    "paper's primary repeated-dose form) is represented by six equal hourly",
    "D/6 boluses at T_j + 1..6 h, and excretion pattern 1 by a single bolus",
    "D at T_j + 1 h. Bacterial dynamics include logistic density-dependent",
    "net growth (rate r with fitness cost alpha for resistant cells),",
    "frequency-dependent horizontal plasmid transfer (beta), equal hourly",
    "fractional in-flow and out-flow (gamma, with resistant in-flow fraction",
    "upsilon), and multiplicative sigmoidal Emax pharmacodynamic modulation",
    "(Emax = 2, Hill = 1.5, MICs = 1 ug/mL, MICr = 8 ug/mL) that switches",
    "from reduced growth below MIC to bacterial kill above MIC. Default",
    "parameters represent an adult dairy cow (scenario R2: V = 20 L,",
    "Nmax = 10^4.3 CFU/g, pAMR = 0.007, upsilon = 0.0042); override these",
    "four Table 1 parameters via ini() for 6-month beef calves, 6-month",
    "dairy calves, or post-partum/lactating dairy cows, or for global",
    "sensitivity analysis. Deterministic literature-parameterised model with",
    "no between-subject random effects and no residual error.",
    sep = " "
  )
  reference <- paste(
    "Volkova VV, Lanzas C, Lu Z, Grohn YT. Mathematical Model of",
    "Plasmid-Mediated Resistance to Ceftiofur in Commensal Enteric",
    "Escherichia coli of Cattle. PLoS ONE. 2012;7(5):e36738.",
    "doi:10.1371/journal.pone.0036738. PMID:22615803. PMCID:PMC3353932.",
    "Model equations: main-text Equations 1-10; parameter values: main-text",
    "Table 1 and Materials and Methods; treatment scenarios: Supporting",
    "Information Table S1.",
    sep = " "
  )
  vignette <- "Volkova_2012_ceftiofur_cattle_qsp"
  paper_specific_parameters <- c(
    "fitcost",
    "f_init_nmax",
    "f_res_inflow",
    "k_flow",
    "k_plasmid",
    "log10_nmax",
    "pamr_init"
  )
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/mL"
  )

  # Parenteral ceftiofur doses (mg CE) enter gut_lumen after biliary fraction
  # f(gut_lumen) = f_bile and intestinal passage lag alag(gut_lumen) = tlag.
  dosing <- "gut_lumen"

  # Verified against Volkova 2012 Materials and Methods (Eqs 1-10) and Table 1.
  # Cgut_lumen = gut_lumen / v_gut_lumen gives mg/L = ug/mL = ug/g feces
  # (paper explicitly assumes fecal weight-to-volume ratio of 1).
  compartmentData <- list(
    gut_lumen = list(
      analyte = "ceftiofur equivalents",
      units = "mg",
      specimen = "faeces",
      verified = TRUE
    ),
    bact_susceptible = list(
      analyte = "ceftiofur-sensitive commensal enteric Escherichia coli",
      units = "CFU/g",
      specimen = "faeces",
      verified = TRUE
    ),
    bact_resistant = list(
      analyte = "ceftiofur-resistant (blaCMY-2-carrying) commensal enteric Escherichia coli",
      units = "CFU/g",
      specimen = "faeces",
      verified = TRUE
    )
  )

  # All physiological and bacterial-ecology parameters (including the four
  # cattle-class-specific parameters V, Nmax, pAMR, upsilon) live in ini() so
  # users can switch between Table 1 cattle classes or run the paper's Latin
  # Hypercube sensitivity analysis directly via ini() / params.
  covariateData <- list()

  population <- list(
    species = "cattle (Bos taurus: 6-month beef calves, 6-month dairy calves, adult dairy cows, and post-partum/lactating dairy cows)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = "6 months (calves) to adult",
    weight_range = "180 kg (6-month dairy), 220 kg (6-month beef), 600 kg (adult and post-partum/lactating dairy)",
    disease_state = "Commensal enteric E. coli in cattle without treatment and during parenteral ceftiofur therapy for interdigital necrobacillosis, bovine respiratory disease (BRD) metaphylaxis/treatment, pneumonia, or acute post-partum metritis",
    dose_range = "Repeated IM: 2.2 mg CE/kg (and 1.1 mg CE/kg sensitivity check) q24h for 5 days (scenarios R1-R3); sustained-release SC: 4.4 or 6.6 mg CE/kg once or on days 0, 6, and 13 (scenarios SB1-SB3, SD1)",
    notes = paste(
      "Deterministic ODE model solved by 4th-order Runge-Kutta in Vensim PLE",
      "Plus and parameterised from published cattle microbiological, ecological,",
      "pharmacokinetic, and pharmacodynamic literature (Table 1 and Table S1).",
      "Four cattle classes are tabulated in Table 1: (1) adult dairy (600 kg,",
      "scenario R2, model defaults): V = 20 L, Nmax = 4.3 log10 CFU/g,",
      "pAMR = 0.007, upsilon = 0.0042; (2) post-partum/lactating dairy (600 kg,",
      "scenarios R3 and SD1): V = 20 L, Nmax = 4.3, pAMR = 0.018,",
      "upsilon = 0.0110; (3) 6-month dairy calf (180 kg, scenario R1):",
      "V = 5 L, Nmax = 6.5, pAMR = 0.050, upsilon = 0.0310; (4) 6-month beef",
      "calf (220 kg, scenarios SB1-SB3): V = 5 L, Nmax = 5.5, pAMR = 0.018,",
      "upsilon = 0.0110. Global sensitivity analysis (Figures 5-8) used 500",
      "Latin Hypercube samples over uniform parameter bounds.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Enteric E. coli ecology -- Volkova 2012 Table 1 ('Bacteria').
    # All parameters are literature-sourced deterministic values (no NLME
    # estimation), so every entry is wrapped in fixed().
    # ------------------------------------------------------------------
    lkgrow <- fixed(log(0.17))
    label("Specific net growth rate of enteric E. coli, r (1/h)") # Table 1: r = 0.17 h^-1 (4 h doubling time, estimated from [39])

    k_flow <- fixed(0.01)
    label("Fractional in-flow and out-flow rate of enteric E. coli, gamma (1/h)") # Table 1: gamma = 0.01 h^-1 (daily total 0.24, estimated from [27])

    # Cattle-class carrying capacity (Table 1, Nmax):
    #   adult dairy (600 kg, R2 default)       : 4.3 log10 CFU/g [90]
    #   post-partum/lactating dairy (600 kg)   : 4.3 log10 CFU/g
    #   6-mos beef (220 kg)                    : 5.5 log10 CFU/g [31]
    #   6-mos dairy (180 kg)                   : 6.5 log10 CFU/g [27]
    log10_nmax <- fixed(4.3)
    label("Maximum enteric E. coli carrying capacity, Nmax; adult dairy default (log10 CFU/g)") # Table 1: Nmax = 4.3 log10 CFU/g for adult dairy (600 kg)

    f_init_nmax <- fixed(0.9)
    label("Initial total enteric E. coli count as a fraction of Nmax (fraction)") # Methods 'Parameterization' and 'Model Solving': starting total E. coli N set at 90% of Nmax

    # ------------------------------------------------------------------
    # Antimicrobial resistance (blaCMY-2 plasmid) -- Table 1 ('AMR').
    # ------------------------------------------------------------------
    # Cattle-class initial resistant fraction (Table 1, pAMR):
    #   adult dairy (600 kg, R2 default)       : 0.007 [79]
    #   post-partum/lactating dairy (600 kg)   : 0.018
    #   6-mos beef (220 kg)                    : 0.018 [80]
    #   6-mos dairy (180 kg)                   : 0.050 [78]
    pamr_init <- fixed(0.007)
    label("Initial fraction of ceftiofur-resistant enteric E. coli, pAMR; adult dairy default (fraction)") # Table 1: pAMR = 0.007 for adult dairy (600 kg)

    k_plasmid <- fixed(0.004)
    label("Horizontal blaCMY-2 plasmid transmission rate constant, beta (1/h)") # Table 1: beta = 0.004 h^-1 (from [27, 42])

    # Kept untransformed because the global sensitivity analysis explores
    # alpha ~ U(-0.2, 0.2) (allowing a negative fitness cost = fitness gain).
    fitcost <- fixed(0.05)
    label("Resistance fitness cost as a fraction of specific growth rate r, alpha (fraction)") # Table 1: a (text alpha) = 0.05 (from [42])

    # Cattle-class resistant fraction in ingested in-flow (Table 1, upsilon;
    # approximately 0.6 * pAMR based on [31]):
    #   adult dairy (600 kg, R2 default)       : 0.0042
    #   post-partum/lactating dairy (600 kg)   : 0.0110
    #   6-mos beef (220 kg)                    : 0.0110
    #   6-mos dairy (180 kg)                   : 0.0310
    f_res_inflow <- fixed(0.0042)
    label("Resistant E. coli fraction in ingested in-flow, upsilon; adult dairy default (fraction)") # Table 1: upsilon = 0.0042 for adult dairy (600 kg)

    # ------------------------------------------------------------------
    # Biliary ceftiofur metabolites & pharmacodynamics -- Table 1 and
    # Materials and Methods (Eqs 3-8).
    # ------------------------------------------------------------------
    f_bile <- fixed(0.37)
    label("Bile-excreted fraction of injected ceftiofur dose, p (fraction)") # Table 1: p = 0.37 (from [47, 51])

    ltlag_gut_lumen <- fixed(log(6))
    label("Passage time of biliary metabolites to the large intestine, T_delta (h)") # Table 1: Tdelta = 6 h

    # Cattle-class large intestine volume (Table 1, V):
    #   adult cattle (600 kg, R2 default)      : 20 L
    #   6-mos beef or dairy calf               :  5 L
    lv_gut_lumen <- fixed(log(20))
    label("Volume of the large intestine, V; adult cattle default (L)") # Table 1: V = 20 L for adult cattle (5 L for 6-mos calf)

    lkdecay <- fixed(log(0.2))
    label("Biodegradation decay constant of ceftiofur equivalents in large intestine, lambda (1/h)") # Table 1: lambda = 0.2 h^-1 (estimated from [48, 60])

    emax <- fixed(2)
    label("Maximum fractional inhibitory PD effect on E. coli net growth, Emax (unitless)") # Methods Eqs 7-8: Emax = 2 (multiplier reaches -1 at saturating CE)

    hill <- fixed(1.5)
    label("Hill coefficient in the sigmoidal Emax PD model, H (unitless)") # Table 1: H = 1.5 (estimated using [68])

    lmic_s <- fixed(log(1))
    label("Minimum inhibitory concentration for ceftiofur-sensitive E. coli, MICs (ug/mL)") # Table 1: MICs = 1 ug/mL (= ug/g feces)

    lmic_r <- fixed(log(8))
    label("Minimum inhibitory concentration for ceftiofur-resistant E. coli, MICr (ug/mL)") # Table 1: MICr = 8 ug/mL (= ug/g feces)
  })

  model({
    # 1. Back-transformed structural parameters
    kgrow <- exp(lkgrow)
    tlag_gut_lumen <- exp(ltlag_gut_lumen)
    v_gut_lumen <- exp(lv_gut_lumen)
    kdecay <- exp(lkdecay)
    mic_s <- exp(lmic_s)
    mic_r <- exp(lmic_r)
    nmax <- 10^log10_nmax

    # Small positive floor to protect division and log10() from solver noise.
    eps <- 1e-30

    # 2. Large-intestine concentration of ceftiofur equivalents (mg/L = ug/mL
    #    = ug/g feces assuming weight-to-volume ratio of 1; Methods p. 49).
    #    Floor at 0 before raising to non-integer Hill power (hill = 1.5) so
    #    post-washout integration noise cannot produce NaN.
    Cgut_lumen <- gut_lumen / v_gut_lumen
    ce_pos <- max(Cgut_lumen, 0)

    # 3. Fractional inhibitory Emax pharmacodynamic multipliers (Eqs 7-8).
    #    At C = 0: Es = Er = 1 (reduces Eqs 9-10 to no-treatment Eqs 1-2).
    #    At C = MIC: E = 0 (stationary). As C -> Inf: E -> 1 - Emax = -1.
    es <- 1 - emax * ce_pos^hill / (mic_s^hill + ce_pos^hill)
    er <- 1 - emax * ce_pos^hill / (mic_r^hill + ce_pos^hill)

    # 4. Total enteric E. coli count (CFU/g feces)
    n_total <- bact_susceptible + bact_resistant
    n_total_safe <- max(n_total, eps)

    # 5. ODE system (Eqs 3-6 for gut_lumen; Eqs 9-10 for bacterial dynamics)
    d/dt(gut_lumen) <- -kdecay * gut_lumen

    d/dt(bact_susceptible) <- kgrow * (1 - n_total / nmax) * es * bact_susceptible -
      k_plasmid * bact_resistant * bact_susceptible / n_total_safe +
      (1 - f_res_inflow) * k_flow * n_total -
      k_flow * bact_susceptible

    d/dt(bact_resistant) <- kgrow * (1 - fitcost) * (1 - n_total / nmax) * er * bact_resistant +
      k_plasmid * bact_resistant * bact_susceptible / n_total_safe +
      f_res_inflow * k_flow * n_total -
      k_flow * bact_resistant

    # 6. Initial conditions (Methods: total N = 90% of Nmax, split by pAMR)
    bact_susceptible(0) <- f_init_nmax * nmax * (1 - pamr_init)
    bact_resistant(0) <- f_init_nmax * nmax * pamr_init

    # 7. Biliary excretion fraction (p) and intestinal passage lag (T_delta)
    f(gut_lumen) <- f_bile
    alag(gut_lumen) <- tlag_gut_lumen

    # 8. Derived pharmacodynamic outputs (deterministic model; no residual error)
    frac_resistant <- bact_resistant / n_total_safe
    log10_cfu_total <- log10(max(n_total, eps))
    log10_susceptible_cfu <- log10(max(bact_susceptible, eps))
    log10_resistant_cfu <- log10(max(bact_resistant, eps))
  })
}
