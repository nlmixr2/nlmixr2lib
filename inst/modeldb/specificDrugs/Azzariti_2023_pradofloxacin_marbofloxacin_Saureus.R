Azzariti_2023_pradofloxacin_marbofloxacin_Saureus <- function() {
  description <- "In vitro (Staphylococcus aureus canine pyoderma isolates). Semi-mechanistic time-kill pharmacodynamic model (Nielsen and Friberg two-state form) of pradofloxacin and marbofloxacin against 4 marbofloxacin-susceptible and 4 marbofloxacin-resistant S. aureus isolates, fitted jointly to both drugs. Bacteria grow in a drug-susceptible state S at kgrowth = kgrowthmax * (1 - exp(-alpha * t)), die in S and in a non-growing drug-insensitive persister state P at the natural death rate kdeath, and transfer from S to P at kSP = (kgrowth - kdeath) * (S + P) / Bmax. Each fluoroquinolone adds a sigmoidal Emax kill rate on S; EC50 is isolate-specific, while Emax and the Hill coefficient are shared by all 8 isolates for each drug. Between-isolate variability on Bmax; exponential residual error on the viable count (Azzariti 2023)."
  reference <- paste(
    "Azzariti S, Bond R, Loeffler A, Zendri F, Timofte D, Chang YM, Pelligand L.",
    "Time-Kill Analysis of Canine Skin Pathogens: A Comparison of Pradofloxacin and Marbofloxacin.",
    "Antibiotics (Basel). 2023;12(10):1548. doi:10.3390/antibiotics12101548.",
    "Equations: Supplementary Text S1. Estimates: Table 1 (growth system),",
    "Table 3 / Supplementary Table S4 (drug effect, residual error).",
    sep = " "
  )
  vignette <- "Azzariti_2023_fluoroquinolone_timekill"
  units <- list(
    time = "h",
    dosing = "none (static drug concentrations are supplied as covariates in mg/L)",
    concentration = "CFU/mL (bacterial states and observation); mg/L (drug covariates)"
  )

  # The two bacterial states follow Nielsen_2007_semimechanistic_antibiotic_pd.R:
  # S (growing, drug-susceptible) is bact_susceptible and P (non-growing,
  # drug-insensitive persisters) is bact_resting.
  paper_specific_compartments <- c("bact_susceptible", "bact_resting")

  compartmentData <- list(
    bact_susceptible = list(
      analyte = "Staphylococcus aureus, growing drug-susceptible state (S)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_resting = list(
      analyte = "Staphylococcus aureus, non-growing drug-insensitive persister state (P)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONC_PRADOFLOXACIN_MGL = list(
      description = "Pradofloxacin concentration in the cation-adjusted Mueller-Hinton broth of the time-kill experiment",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Static (0, 0.5, 1, 2, 4 and 8 x the isolate's MIC) in the fitted experiments; set to 0 for growth controls and for marbofloxacin experiments. Protein-free broth, so the concentration is the unbound concentration; a time-varying unbound plasma profile may be supplied, as the source did for its in silico dose fractionation."
    ),
    CONC_MARBOFLOXACIN_MGL = list(
      description = "Marbofloxacin concentration in the cation-adjusted Mueller-Hinton broth of the time-kill experiment",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Static (0, 0.5, 1, 2, 4 and 8 x the isolate's MIC) in the fitted experiments; set to 0 for growth controls and for pradofloxacin experiments. The two drugs were never combined; the model sums their kill rates, which is untested for a combination."
    ),
    BACT = list(
      description = "Isolate indicator selecting the isolate-specific EC50 of each drug.",
      units = "(categorical)",
      type = "categorical",
      source_name = "Isolate",
      reference_category = NULL,
      notes = paste(
        "Levels follow the row order of Table 3 / Supplementary Table S4.",
        "Marbofloxacin-susceptible pool: 1 = MSSA 476, 2 = MSSA B98, 3 = MRSA A53, 4 = MRSA A54.",
        "Marbofloxacin-resistant pool (gyrA + grlA mutations, MIC >= 4 ug/mL): 5 = MSSA B53, 6 = MSSA B94, 7 = MRSA A009, 8 = MRSA A69.",
        "Emax and the Hill coefficient are shared by both pools for S. aureus, so BACT selects only the EC50 pair. There is no reference level."
      )
    )
  )

  population <- list(
    species = "in vitro (Staphylococcus aureus, canine clinical isolates)",
    n_subjects = 8L,
    n_studies = 1L,
    organism = "Staphylococcus aureus from canine pyoderma or skin-wound cases (UK); 4 marbofloxacin-susceptible wild-type isolates (2 MSSA, 2 MRSA) and 4 marbofloxacin-resistant isolates (2 MSSA, 2 MRSA)",
    system = "Static time-kill curves in 96-well plates, 100 uL per well, viable counts at 0, 0.5, 1, 2, 4, 8 and 24 h; each experiment in duplicate on separate days",
    medium = "Cation-adjusted Mueller-Hinton broth",
    temperature = "37 C",
    duration = "24 h",
    starting_inoculum = "5 x 10^5 CFU/mL (nominal)",
    limit_of_detection = "40 CFU/mL (limit of enumeration)",
    concentration_range = "0, 0.5, 1, 2, 4 and 8 x MIC of each drug",
    disease_state = "not applicable (in vitro); isolates from canine pyoderma",
    notes = "n_subjects counts isolates. Model fitted in Phoenix NLME 8.3 to the 8 isolates x 2 drugs simultaneously, with the growth-system parameters shared by both drugs; bootstrap (n = 30) for precision. Applies to static concentrations; the in silico dose fractionation in the source drove the same model with digitised unbound plasma profiles of dogs."
  )

  ini({
    # ---- Experimental design input -----------------------------------------
    inoculum <- fixed(5e5); label("Starting inoculum; experimental design input (CFU/mL)") # Methods 4.2: final inoculum of 5 x 10^5 CFU/mL

    # ---- Bacterial growth system (Table 1, S. aureus) ----------------------
    lkgrow <- log(1.36); label("Maximal growth rate constant kgrowthmax (1/h)") # Table 1: KGROWTHMAX = 1.36 1/h (bootstrap median 1.36, 1.23-1.50)
    lkdeath <- fixed(log(0.179)); label("Natural death rate constant of S and P (1/h)") # Table 1: KDEATH = 0.179 Fixed; Text S1 (fixed from Nielsen 2011)
    lkdecay_growth_delay <- log(0.77); label("Rate constant of the delay to maximal growth rate, alpha (1/h)") # Table 1: Alpha = 0.77 1/h (bootstrap median 0.79, 0.58-9.99)
    lbmax <- log(6.60e9); label("Maximum bacterial density Bmax (CFU/mL)") # Table 1: BMAX = 6.60 x 10^9 CFU/mL (bootstrap median 7.16e9, 5.59e9-1.07e10)

    # ---- Pradofloxacin (Table 3 / Supplementary Table S4) -----------------
    lemax_prado <- log(2.17); label("Pradofloxacin maximal kill rate, all isolates (1/h)") # Table 3: Emax_Pradofloxacin = 2.17 1/h (1.88-2.69)
    lhill_prado <- log(2.06); label("Pradofloxacin Hill coefficient, all isolates (unitless)") # Table 3: Gamma_Pradofloxacin = 2.06 (1.14-2.68)
    lec50_prado_bact1 <- log(0.061); label("Pradofloxacin EC50, MSSA 476 (mg/L)") # Table 3: EC50_Pradofloxacin MSSA_476 = 0.061
    lec50_prado_bact2 <- log(0.072); label("Pradofloxacin EC50, MSSA B98 (mg/L)") # Table 3: EC50_Pradofloxacin MSSA_B98 = 0.072
    lec50_prado_bact3 <- log(0.051); label("Pradofloxacin EC50, MRSA A53 (mg/L)") # Table 3: EC50_Pradofloxacin MRSA_A53 = 0.051
    lec50_prado_bact4 <- log(0.031); label("Pradofloxacin EC50, MRSA A54 (mg/L)") # Table 3: EC50_Pradofloxacin MRSA_A54 = 0.031
    lec50_prado_bact5 <- log(1.29); label("Pradofloxacin EC50, MSSA B53 (mg/L)") # Table 3: EC50_Pradofloxacin MSSA_B53 = 1.29
    lec50_prado_bact6 <- log(1.34); label("Pradofloxacin EC50, MSSA B94 (mg/L)") # Table 3: EC50_Pradofloxacin MSSA_B94 = 1.34
    lec50_prado_bact7 <- log(1.34); label("Pradofloxacin EC50, MRSA A009 (mg/L)") # Table 3: EC50_Pradofloxacin MRSA_A009 = 1.34
    lec50_prado_bact8 <- log(4.46); label("Pradofloxacin EC50, MRSA A69 (mg/L)") # Table 3: EC50_Pradofloxacin MRSA_A69 = 4.46

    # ---- Marbofloxacin (Table 3 / Supplementary Table S4) -----------------
    lemax_marbo <- log(1.97); label("Marbofloxacin maximal kill rate, all isolates (1/h)") # Table 3: Emax_Marbofloxacin = 1.97 1/h (1.67-2.23)
    lhill_marbo <- log(2.34); label("Marbofloxacin Hill coefficient, all isolates (unitless)") # Table 3: Gamma_Marbofloxacin = 2.34 (1.80-2.86)
    lec50_marbo_bact1 <- log(0.32); label("Marbofloxacin EC50, MSSA 476 (mg/L)") # Table 3: EC50_Marbofloxacin MSSA_476 = 0.32
    lec50_marbo_bact2 <- log(0.31); label("Marbofloxacin EC50, MSSA B98 (mg/L)") # Table 3: EC50_Marbofloxacin MSSA_B98 = 0.31
    lec50_marbo_bact3 <- log(0.28); label("Marbofloxacin EC50, MRSA A53 (mg/L)") # Table 3: EC50_Marbofloxacin MRSA_A53 = 0.28
    lec50_marbo_bact4 <- log(0.25); label("Marbofloxacin EC50, MRSA A54 (mg/L)") # Table 3: EC50_Marbofloxacin MRSA_A54 = 0.25
    lec50_marbo_bact5 <- log(15.47); label("Marbofloxacin EC50, MSSA B53 (mg/L)") # Table 3: EC50_Marbofloxacin MSSA_B53 = 15.47
    lec50_marbo_bact6 <- log(17.05); label("Marbofloxacin EC50, MSSA B94 (mg/L)") # Table 3: EC50_Marbofloxacin MSSA_B94 = 17.05
    lec50_marbo_bact7 <- log(16.30); label("Marbofloxacin EC50, MRSA A009 (mg/L)") # Table 3: EC50_Marbofloxacin MRSA_A009 = 16.30
    lec50_marbo_bact8 <- log(60.60); label("Marbofloxacin EC50, MRSA A69 (mg/L)") # Table 3: EC50_Marbofloxacin MRSA_A69 = 60.60

    # ---- Between-isolate variability -------------------------------------
    etalbmax ~ 0.93122 # Table 1: 'CV% BMAX (inter-strain variability)' = 124%; omega^2 = log(1 + 1.24^2)

    # ---- Residual error ----------------------------------------------------
    expSd <- 1.53; label("Exponential residual error SD on the natural-log viable count (unitless)") # Supplementary Table S4: 'Error term stdev (Ln domain)' = 1.53
  })
  model({
    kgrow <- exp(lkgrow)
    kdeath <- exp(lkdeath)
    kdecay_growth_delay <- exp(lkdecay_growth_delay)
    bmax <- exp(lbmax + etalbmax)

    emax_prado <- exp(lemax_prado)
    emax_marbo <- exp(lemax_marbo)
    hill_prado <- exp(lhill_prado)
    hill_marbo <- exp(lhill_marbo)

    ec50_prado <- exp(lec50_prado_bact1) * (BACT == 1) + exp(lec50_prado_bact2) * (BACT == 2) +
      exp(lec50_prado_bact3) * (BACT == 3) + exp(lec50_prado_bact4) * (BACT == 4) +
      exp(lec50_prado_bact5) * (BACT == 5) + exp(lec50_prado_bact6) * (BACT == 6) +
      exp(lec50_prado_bact7) * (BACT == 7) + exp(lec50_prado_bact8) * (BACT == 8)
    ec50_marbo <- exp(lec50_marbo_bact1) * (BACT == 1) + exp(lec50_marbo_bact2) * (BACT == 2) +
      exp(lec50_marbo_bact3) * (BACT == 3) + exp(lec50_marbo_bact4) * (BACT == 4) +
      exp(lec50_marbo_bact5) * (BACT == 5) + exp(lec50_marbo_bact6) * (BACT == 6) +
      exp(lec50_marbo_bact7) * (BACT == 7) + exp(lec50_marbo_bact8) * (BACT == 8)

    # Text S1: growth rate rises from 0 to kgrowthmax with rate constant alpha.
    kgrow_eff <- kgrow * (1 - exp(-kdecay_growth_delay * t))

    # Text S1 Hill equation for the drug kill rate, added to kdeath on S only.
    kdrug_prado <- emax_prado * CONC_PRADOFLOXACIN_MGL^hill_prado /
      (ec50_prado^hill_prado + CONC_PRADOFLOXACIN_MGL^hill_prado)
    kdrug_marbo <- emax_marbo * CONC_MARBOFLOXACIN_MGL^hill_marbo /
      (ec50_marbo^hill_marbo + CONC_MARBOFLOXACIN_MGL^hill_marbo)
    kdrug <- kdrug_prado + kdrug_marbo

    # Text S1: density-dependent transfer from S to P.
    ksp <- (kgrow_eff - kdeath) * (bact_susceptible + bact_resting) / bmax

    d/dt(bact_susceptible) <- kgrow_eff * bact_susceptible - (kdeath + kdrug) * bact_susceptible -
      ksp * bact_susceptible
    d/dt(bact_resting) <- ksp * bact_susceptible - kdeath * bact_resting

    bact_susceptible(0) <- inoculum

    # Viable count (S + P) in CFU/mL; Phoenix fitted the exponential error
    # Y = F * exp(eps) as an additive error on log(CFU/mL) (Text S1). The
    # 1e-6 CFU/mL floor, far below the 40 CFU/mL limit of enumeration, only
    # keeps the log defined when the solver takes an eradicated population
    # marginally below zero; it does not enter the ODEs.
    cfu <- max(bact_susceptible + bact_resting, 1e-6)
    log10_cfu <- log10(cfu)
    cfu ~ lnorm(expSd)
  })
}
