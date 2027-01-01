Azzariti_2023_pradofloxacin_marbofloxacin_Spseudintermedius <- function() {
  description <- "In vitro (Staphylococcus pseudintermedius canine pyoderma isolates). Semi-mechanistic time-kill pharmacodynamic model (Nielsen and Friberg two-state form) of pradofloxacin and marbofloxacin against 4 marbofloxacin-susceptible and 4 marbofloxacin-resistant S. pseudintermedius isolates, fitted jointly to both drugs. Bacteria grow in a drug-susceptible state S at kgrowth = kgrowthmax * (1 - exp(-alpha * t)), die in S and in a non-growing drug-insensitive persister state P at the natural death rate kdeath, and transfer from S to P at kSP = (kgrowth - kdeath) * (S + P) / Bmax. Each fluoroquinolone adds a sigmoidal Emax kill rate on S; EC50 is isolate-specific, Emax is specific to the susceptible or the resistant isolate pool, and the Hill coefficient is shared by all isolates for each drug. Between-isolate variability on Bmax; exponential residual error on the viable count (Azzariti 2023)."
  reference <- paste(
    "Azzariti S, Bond R, Loeffler A, Zendri F, Timofte D, Chang YM, Pelligand L.",
    "Time-Kill Analysis of Canine Skin Pathogens: A Comparison of Pradofloxacin and Marbofloxacin.",
    "Antibiotics (Basel). 2023;12(10):1548. doi:10.3390/antibiotics12101548.",
    "Equations: Supplementary Text S1. Estimates: Table 1 (growth system),",
    "Table 2 / Supplementary Table S3 (drug effect, residual error).",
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
      analyte = "Staphylococcus pseudintermedius, growing drug-susceptible state (S)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_resting = list(
      analyte = "Staphylococcus pseudintermedius, non-growing drug-insensitive persister state (P)",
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
      description = "Isolate indicator selecting the isolate-specific EC50 of each drug and, through the susceptible (1-4) or resistant (5-8) pool, the pool-specific Emax.",
      units = "(categorical)",
      type = "categorical",
      source_name = "Isolate",
      reference_category = NULL,
      notes = paste(
        "Levels follow the row order of Table 2 / Supplementary Table S3.",
        "Marbofloxacin-susceptible pool: 1 = MSSP 22219, 2 = MSSP 108, 3 = MRSP 1726, 4 = MRSP 41.",
        "Marbofloxacin-resistant pool (gyrA + grlA mutations, MIC >= 4 ug/mL): 5 = MSSP 98, 6 = MSSP 115, 7 = MRSP 38, 8 = MRSP 67.",
        "There is no reference level; each level selects its own EC50 pair."
      )
    )
  )

  population <- list(
    species = "in vitro (Staphylococcus pseudintermedius, canine clinical isolates)",
    n_subjects = 8L,
    n_studies = 1L,
    organism = "Staphylococcus pseudintermedius from canine pyoderma or skin-wound cases (UK); 4 marbofloxacin-susceptible wild-type isolates (2 MSSP, 2 MRSP) and 4 marbofloxacin-resistant isolates (2 MSSP, 2 MRSP)",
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

    # ---- Bacterial growth system (Table 1, S. pseudintermedius) ------------
    lkgrow <- log(1.41); label("Maximal growth rate constant kgrowthmax (1/h)") # Table 1: KGROWTHMAX = 1.41 1/h (bootstrap median 1.36, 1.22-1.56)
    lkdeath <- fixed(log(0.179)); label("Natural death rate constant of S and P (1/h)") # Table 1: KDEATH = 0.179 Fixed; Text S1 (fixed from Nielsen 2011)
    lkdecay_growth_delay <- log(0.39); label("Rate constant of the delay to maximal growth rate, alpha (1/h)") # Table 1: Alpha = 0.39 1/h (bootstrap median 0.41, 0.33-0.52)
    lbmax <- log(6.02e9); label("Maximum bacterial density Bmax (CFU/mL)") # Table 1: BMAX = 6.02 x 10^9 CFU/mL (bootstrap median 6.72e9, 5.45e9-8.91e9)

    # ---- Pradofloxacin (Table 2 / Supplementary Table S3) -----------------
    lemax_prado_susc <- log(2.23); label("Pradofloxacin maximal kill rate, susceptible isolate pool (1/h)") # Table 2: Emax_Pradofloxacin susceptible = 2.23 1/h (1.74-2.87)
    lemax_prado_res <- log(1.80); label("Pradofloxacin maximal kill rate, resistant isolate pool (1/h)") # Table 2: Emax_Pradofloxacin resistant = 1.80 1/h (1.54-2.03)
    lhill_prado <- log(1.90); label("Pradofloxacin Hill coefficient, all isolates (unitless)") # Table 2: Gamma_Pradofloxacin = 1.90 (1.67-2.54)
    lec50_prado_bact1 <- log(0.037); label("Pradofloxacin EC50, MSSP 22219 (mg/L)") # Table 2: EC50_Pradofloxacin MSSP_22219 = 0.037
    lec50_prado_bact2 <- log(0.041); label("Pradofloxacin EC50, MSSP 108 (mg/L)") # Table 2: EC50_Pradofloxacin MSSP_108 = 0.041
    lec50_prado_bact3 <- log(0.033); label("Pradofloxacin EC50, MRSP 1726 (mg/L)") # Table 2: EC50_Pradofloxacin MRSP_1726 = 0.033
    lec50_prado_bact4 <- log(0.031); label("Pradofloxacin EC50, MRSP 41 (mg/L)") # Table 2: EC50_Pradofloxacin MRSP_41 = 0.031
    lec50_prado_bact5 <- log(0.25); label("Pradofloxacin EC50, MSSP 98 (mg/L)") # Table 2: EC50_Pradofloxacin MSSP_98 = 0.25
    lec50_prado_bact6 <- log(0.82); label("Pradofloxacin EC50, MSSP 115 (mg/L)") # Table 2: EC50_Pradofloxacin MSSP_115 = 0.82
    lec50_prado_bact7 <- log(1.49); label("Pradofloxacin EC50, MRSP 38 (mg/L)") # Table 2: EC50_Pradofloxacin MRSP_38 = 1.49
    lec50_prado_bact8 <- log(1.21); label("Pradofloxacin EC50, MRSP 67 (mg/L)") # Table 2: EC50_Pradofloxacin MRSP_67 = 1.21

    # ---- Marbofloxacin (Table 2 / Supplementary Table S3) -----------------
    lemax_marbo_susc <- log(1.85); label("Marbofloxacin maximal kill rate, susceptible isolate pool (1/h)") # Table 2: Emax_Marbofloxacin susceptible = 1.85 1/h (1.53-2.04)
    lemax_marbo_res <- log(1.64); label("Marbofloxacin maximal kill rate, resistant isolate pool (1/h)") # Table 2: Emax_Marbofloxacin resistant = 1.64 1/h (1.44-1.86)
    lhill_marbo <- log(2.58); label("Marbofloxacin Hill coefficient, all isolates (unitless)") # Table 2: Gamma_Marbofloxacin = 2.58 (2.30-3.01)
    lec50_marbo_bact1 <- log(0.17); label("Marbofloxacin EC50, MSSP 22219 (mg/L)") # Table 2: EC50_Marbofloxacin MSSP_22219 = 0.17
    lec50_marbo_bact2 <- log(0.49); label("Marbofloxacin EC50, MSSP 108 (mg/L)") # Table 2: EC50_Marbofloxacin MSSP_108 = 0.49
    lec50_marbo_bact3 <- log(0.18); label("Marbofloxacin EC50, MRSP 1726 (mg/L)") # Table 2: EC50_Marbofloxacin MRSP_1726 = 0.18
    lec50_marbo_bact4 <- log(0.18); label("Marbofloxacin EC50, MRSP 41 (mg/L)") # Table 2: EC50_Marbofloxacin MRSP_41 = 0.18
    lec50_marbo_bact5 <- log(2.63); label("Marbofloxacin EC50, MSSP 98 (mg/L)") # Table 2: EC50_Marbofloxacin MSSP_98 = 2.63
    lec50_marbo_bact6 <- log(8.41); label("Marbofloxacin EC50, MSSP 115 (mg/L)") # Table 2: EC50_Marbofloxacin MSSP_115 = 8.41
    lec50_marbo_bact7 <- log(19.94); label("Marbofloxacin EC50, MRSP 38 (mg/L)") # Table 2: EC50_Marbofloxacin MRSP_38 = 19.94
    lec50_marbo_bact8 <- log(22.83); label("Marbofloxacin EC50, MRSP 67 (mg/L)") # Table 2: EC50_Marbofloxacin MRSP_67 = 22.83

    # ---- Between-isolate variability -------------------------------------
    etalbmax ~ 0.98954 # Table 1: 'CV% BMAX (inter-strain variability)' = 130%; omega^2 = log(1 + 1.30^2)

    # ---- Residual error ----------------------------------------------------
    expSd <- 1.29; label("Exponential residual error SD on the natural-log viable count (unitless)") # Supplementary Table S3: 'Error term stdev (Ln domain)' = 1.29
  })
  model({
    kgrow <- exp(lkgrow)
    kdeath <- exp(lkdeath)
    kdecay_growth_delay <- exp(lkdecay_growth_delay)
    bmax <- exp(lbmax + etalbmax)

    # Isolate pools: BACT 1-4 marbofloxacin-susceptible, 5-8 resistant.
    res_pool <- (BACT >= 5)

    emax_prado <- exp(lemax_prado_susc) * (1 - res_pool) + exp(lemax_prado_res) * res_pool
    emax_marbo <- exp(lemax_marbo_susc) * (1 - res_pool) + exp(lemax_marbo_res) * res_pool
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
