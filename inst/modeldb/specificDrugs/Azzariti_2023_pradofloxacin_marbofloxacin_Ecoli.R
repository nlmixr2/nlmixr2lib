Azzariti_2023_pradofloxacin_marbofloxacin_Ecoli <- function() {
  description <- "In vitro (Escherichia coli canine pyoderma isolates). Semi-mechanistic pre-existing heterogeneous-population time-kill pharmacodynamic model of pradofloxacin and marbofloxacin against 4 marbofloxacin-susceptible and 4 marbofloxacin-resistant E. coli isolates, fitted jointly to both drugs. The starting inoculum is split between a dominant susceptible subpopulation S1 (fraction F1) and a subdominant less-susceptible subpopulation S2 (1 - F1); both grow at a constant kgrowth, die at the natural death rate kdeath and transfer to a non-growing drug-insensitive persister state P at kSP = (kgrowth - kdeath) * (S1 + S2 + P) / Bmax. Each fluoroquinolone adds a sigmoidal Emax kill rate on S1 and S2; EC50 for S1 is isolate-specific and EC50 for S2 is FOLD x EC50_S1, while Emax and the Hill coefficient are specific to the susceptible or the resistant isolate pool. No growth delay and no between-isolate variability; exponential residual error on the viable count (Azzariti 2023)."
  reference <- paste(
    "Azzariti S, Bond R, Loeffler A, Zendri F, Timofte D, Chang YM, Pelligand L.",
    "Time-Kill Analysis of Canine Skin Pathogens: A Comparison of Pradofloxacin and Marbofloxacin.",
    "Antibiotics (Basel). 2023;12(10):1548. doi:10.3390/antibiotics12101548.",
    "Equations: Supplementary Text S1 and Figure 2. Estimates: Table 1 (growth system),",
    "Table 4 / Supplementary Table S5 (drug effect, FOLD, F1, residual error).",
    sep = " "
  )
  vignette <- "Azzariti_2023_fluoroquinolone_timekill"
  units <- list(
    time = "h",
    dosing = "none (static drug concentrations are supplied as covariates in mg/L)",
    concentration = "CFU/mL (bacterial states and observation); mg/L (drug covariates)"
  )

  # S1 and S2 are the dominant susceptible and the subdominant less-susceptible
  # growing subpopulations of Figure 2; P (non-growing, drug-insensitive
  # persisters) is bact_resting, as in Nielsen_2007_semimechanistic_antibiotic_pd.R.
  paper_specific_compartments <- c("bact_susceptible1", "bact_susceptible2", "bact_resting")
  paper_specific_parameters <- c(
    "fold_ec50_marbo",
    "fold_ec50_prado",
    "fsusc1"
  )

  compartmentData <- list(
    bact_susceptible1 = list(
      analyte = "Escherichia coli, dominant fluoroquinolone-susceptible growing subpopulation (S1)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_susceptible2 = list(
      analyte = "Escherichia coli, subdominant less fluoroquinolone-susceptible growing subpopulation (S2)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_resting = list(
      analyte = "Escherichia coli, non-growing drug-insensitive persister state (P)",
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
      description = "Isolate indicator selecting the isolate-specific S1 EC50 of each drug and, through the susceptible (1-4) or resistant (5-8) pool, the pool-specific Emax and Hill coefficient.",
      units = "(categorical)",
      type = "categorical",
      source_name = "Isolate",
      reference_category = NULL,
      notes = paste(
        "Levels follow the row order of Table 4 / Supplementary Table S5.",
        "Marbofloxacin-susceptible pool: 1 = E. coli 14L-1510, 2 = 16L-1242, 3 = 17L-0826, 4 = 17L-1562.",
        "Marbofloxacin-resistant pool (gyrA + parC mutations, two with PMQR genes; MIC >= 4 ug/mL): 5 = E. coli 2443, 6 = 10L-2253, 7 = 10L-3690, 8 = 15L-3275.",
        "There is no reference level; each level selects its own EC50 pair."
      )
    )
  )

  population <- list(
    species = "in vitro (Escherichia coli, canine clinical isolates)",
    n_subjects = 8L,
    n_studies = 1L,
    organism = "Escherichia coli from canine pyoderma or skin-wound cases (UK); 4 marbofloxacin-susceptible wild-type isolates and 4 marbofloxacin-resistant isolates (gyrA/parC mutations; aac(6')-Ib-cr in 10L-3690 and qnrB in 15L-3275)",
    system = "Static time-kill curves in 96-well plates, 100 uL per well, viable counts at 0, 0.5, 1, 2, 4, 8 and 24 h; each experiment in duplicate on separate days",
    medium = "Cation-adjusted Mueller-Hinton broth",
    temperature = "37 C",
    duration = "24 h",
    starting_inoculum = "5 x 10^5 CFU/mL (nominal)",
    limit_of_detection = "40 CFU/mL (limit of enumeration)",
    concentration_range = "0, 0.5, 1, 2, 4 and 8 x MIC of each drug",
    disease_state = "not applicable (in vitro); isolates from canine pyoderma",
    notes = "n_subjects counts isolates. Model fitted in Phoenix NLME 8.3 to the 8 isolates x 2 drugs simultaneously, with the growth-system parameters shared by both drugs; precision from the Hessian (CV%). Applies to static concentrations; the in silico dose fractionation in the source drove the same model with digitised unbound plasma profiles of dogs."
  )

  ini({
    # ---- Experimental design input -----------------------------------------
    inoc <- fixed(5e5); label("Starting inoculum SLoad; experimental design input (CFU/mL)") # Methods 4.2: final inoculum of 5 x 10^5 CFU/mL

    # ---- Bacterial growth system (Table 1, E. coli) ------------------------
    lkgrow <- log(2.00); label("Growth rate constant kgrowthmax, constant from time 0 (1/h)") # Table 1: KGROWTHMAX = 2.00 1/h (CV 2.57%, 1.90-2.10); no alpha for E. coli (Results 2.3)
    lkdeath <- fixed(log(0.179)); label("Natural death rate constant of S1, S2 and P (1/h)") # Table 1: KDEATH = 0.179 Fixed; Text S1 (fixed from Nielsen 2011)
    lbmax <- log(6.84e9); label("Maximum bacterial density Bmax (CFU/mL)") # Table 1: BMAX = 6.84 x 10^9 CFU/mL (CV 15.96%, 4.70e9-8.98e9)
    fsusc1 <- 0.99999998; label("Fraction F1 of the starting inoculum in the dominant susceptible subpopulation S1 (fraction)") # Table 4 footnote: F = 99.999998%; Results 2.3 rounds it to 0.99

    # ---- Pradofloxacin (Table 4 / Supplementary Table S5) -----------------
    lemax_prado_susc <- log(8.73); label("Pradofloxacin maximal kill rate, susceptible isolate pool (1/h)") # Table 4: Emax_Pradofloxacin susceptible = 8.73 1/h (CV 3.63%)
    lemax_prado_res <- log(3.11); label("Pradofloxacin maximal kill rate, resistant isolate pool (1/h)") # Table 4: Emax_Pradofloxacin resistant = 3.11 1/h (CV 3.03%)
    lhill_prado_susc <- log(1.17); label("Pradofloxacin Hill coefficient, susceptible isolate pool (unitless)") # Table 4: Gamma_Pradofloxacin susceptible = 1.17 (CV 5.58%)
    lhill_prado_res <- log(2.37); label("Pradofloxacin Hill coefficient, resistant isolate pool (unitless)") # Table 4: Gamma_Pradofloxacin resistant = 2.37 (CV 10.08%)
    fold_ec50_prado <- 1.97; label("Pradofloxacin potency ratio EC50_S2 / EC50_S1, all isolates (unitless)") # Table 4: EC50_Pradofloxacin_S2 = 1.97 x EC50_Pradofloxacin_S1; Supplementary Table S5: FOLD_P = 1.97
    lec50_prado_bact1 <- log(0.047); label("Pradofloxacin EC50 for S1, E. coli 14L-1510 (mg/L)") # Table 4: EC50_Pradofloxacin_S1 14L_1510 = 0.047
    lec50_prado_bact2 <- log(0.052); label("Pradofloxacin EC50 for S1, E. coli 16L-1242 (mg/L)") # Table 4: EC50_Pradofloxacin_S1 16L_1242 = 0.052
    lec50_prado_bact3 <- log(0.033); label("Pradofloxacin EC50 for S1, E. coli 17L-0826 (mg/L)") # Table 4: EC50_Pradofloxacin_S1 17L_0826 = 0.033
    lec50_prado_bact4 <- log(0.076); label("Pradofloxacin EC50 for S1, E. coli 17L-1562 (mg/L)") # Table 4: EC50_Pradofloxacin_S1 17L_1562 = 0.076
    lec50_prado_bact5 <- log(1.81); label("Pradofloxacin EC50 for S1, E. coli 2443 (mg/L)") # Table 4: EC50_Pradofloxacin_S1 2443 = 1.81
    lec50_prado_bact6 <- log(2.07); label("Pradofloxacin EC50 for S1, E. coli 10L-2253 (mg/L)") # Table 4: EC50_Pradofloxacin_S1 10L_2253 = 2.07
    lec50_prado_bact7 <- log(7.43); label("Pradofloxacin EC50 for S1, E. coli 10L-3690 (mg/L)") # Table 4: EC50_Pradofloxacin_S1 10L_3690 = 7.43
    lec50_prado_bact8 <- log(13.38); label("Pradofloxacin EC50 for S1, E. coli 15L-3275 (mg/L)") # Table 4: EC50_Pradofloxacin_S1 15L_3275 = 13.38

    # ---- Marbofloxacin (Table 4 / Supplementary Table S5) -----------------
    lemax_marbo_susc <- log(17.14); label("Marbofloxacin maximal kill rate, susceptible isolate pool (1/h)") # Table 4: Emax_Marbofloxacin susceptible = 17.14 1/h (CV 4.22%)
    lemax_marbo_res <- log(2.85); label("Marbofloxacin maximal kill rate, resistant isolate pool (1/h)") # Table 4: Emax_Marbofloxacin resistant = 2.85 1/h (CV 2.64%)
    lhill_marbo_susc <- log(1.12); label("Marbofloxacin Hill coefficient, susceptible isolate pool (unitless)") # Table 4: Gamma_Marbofloxacin susceptible = 1.12 (CV 3.91%)
    lhill_marbo_res <- log(2.80); label("Marbofloxacin Hill coefficient, resistant isolate pool (unitless)") # Table 4: Gamma_Marbofloxacin resistant = 2.80 (CV 8.22%)
    fold_ec50_marbo <- 1.67; label("Marbofloxacin potency ratio EC50_S2 / EC50_S1, all isolates (unitless)") # Table 4: EC50_Marbofloxacin_S2 = 1.67 x EC50_Marbofloxacin_S1; Supplementary Table S5: FOLD_M = 1.67
    lec50_marbo_bact1 <- log(0.119); label("Marbofloxacin EC50 for S1, E. coli 14L-1510 (mg/L)") # Table 4: EC50_Marbofloxacin_S1 14L_1510 = 0.119
    lec50_marbo_bact2 <- log(0.178); label("Marbofloxacin EC50 for S1, E. coli 16L-1242 (mg/L)") # Table 4: EC50_Marbofloxacin_S1 16L_1242 = 0.178
    lec50_marbo_bact3 <- log(0.157); label("Marbofloxacin EC50 for S1, E. coli 17L-0826 (mg/L)") # Table 4: EC50_Marbofloxacin_S1 17L_0826 = 0.157
    lec50_marbo_bact4 <- log(0.642); label("Marbofloxacin EC50 for S1, E. coli 17L-1562 (mg/L)") # Table 4: EC50_Marbofloxacin_S1 17L_1562 = 0.642
    lec50_marbo_bact5 <- log(4.03); label("Marbofloxacin EC50 for S1, E. coli 2443 (mg/L)") # Table 4: EC50_Marbofloxacin_S1 2443 = 4.03
    lec50_marbo_bact6 <- log(7.81); label("Marbofloxacin EC50 for S1, E. coli 10L-2253 (mg/L)") # Table 4: EC50_Marbofloxacin_S1 10L_2253 = 7.81
    lec50_marbo_bact7 <- log(23.55); label("Marbofloxacin EC50 for S1, E. coli 10L-3690 (mg/L)") # Table 4: EC50_Marbofloxacin_S1 10L_3690 = 23.55
    lec50_marbo_bact8 <- log(15.91); label("Marbofloxacin EC50 for S1, E. coli 15L-3275 (mg/L)") # Table 4: EC50_Marbofloxacin_S1 15L_3275 = 15.91

    # ---- Residual error ----------------------------------------------------
    expSd <- 2.17; label("Exponential residual error SD on the natural-log viable count (unitless)") # Supplementary Table S5: 'Error term stdev (Ln domain)' = 2.17
  })
  model({
    kgrowth <- exp(lkgrow)
    kdeath <- exp(lkdeath)
    bmax <- exp(lbmax)

    # Isolate pools: BACT 1-4 marbofloxacin-susceptible, 5-8 resistant.
    res_pool <- (BACT >= 5)

    emax_prado <- exp(lemax_prado_susc) * (1 - res_pool) + exp(lemax_prado_res) * res_pool
    emax_marbo <- exp(lemax_marbo_susc) * (1 - res_pool) + exp(lemax_marbo_res) * res_pool
    hill_prado <- exp(lhill_prado_susc) * (1 - res_pool) + exp(lhill_prado_res) * res_pool
    hill_marbo <- exp(lhill_marbo_susc) * (1 - res_pool) + exp(lhill_marbo_res) * res_pool

    ec50_prado <- exp(lec50_prado_bact1) * (BACT == 1) + exp(lec50_prado_bact2) * (BACT == 2) +
      exp(lec50_prado_bact3) * (BACT == 3) + exp(lec50_prado_bact4) * (BACT == 4) +
      exp(lec50_prado_bact5) * (BACT == 5) + exp(lec50_prado_bact6) * (BACT == 6) +
      exp(lec50_prado_bact7) * (BACT == 7) + exp(lec50_prado_bact8) * (BACT == 8)
    ec50_marbo <- exp(lec50_marbo_bact1) * (BACT == 1) + exp(lec50_marbo_bact2) * (BACT == 2) +
      exp(lec50_marbo_bact3) * (BACT == 3) + exp(lec50_marbo_bact4) * (BACT == 4) +
      exp(lec50_marbo_bact5) * (BACT == 5) + exp(lec50_marbo_bact6) * (BACT == 6) +
      exp(lec50_marbo_bact7) * (BACT == 7) + exp(lec50_marbo_bact8) * (BACT == 8)
    ec50_prado_s2 <- fold_ec50_prado * ec50_prado
    ec50_marbo_s2 <- fold_ec50_marbo * ec50_marbo

    # Figure 2 / Text S1: separate Hill kill rates on S1 and S2. Only the
    # EC50 differs between the subpopulations (FOLD); Emax and gamma are the
    # pool-level values of Table 4 for both.
    kdrug_prado_s1 <- emax_prado * CONC_PRADOFLOXACIN_MGL^hill_prado /
      (ec50_prado^hill_prado + CONC_PRADOFLOXACIN_MGL^hill_prado)
    kdrug_prado_s2 <- emax_prado * CONC_PRADOFLOXACIN_MGL^hill_prado /
      (ec50_prado_s2^hill_prado + CONC_PRADOFLOXACIN_MGL^hill_prado)
    kdrug_marbo_s1 <- emax_marbo * CONC_MARBOFLOXACIN_MGL^hill_marbo /
      (ec50_marbo^hill_marbo + CONC_MARBOFLOXACIN_MGL^hill_marbo)
    kdrug_marbo_s2 <- emax_marbo * CONC_MARBOFLOXACIN_MGL^hill_marbo /
      (ec50_marbo_s2^hill_marbo + CONC_MARBOFLOXACIN_MGL^hill_marbo)
    kdrug_s1 <- kdrug_prado_s1 + kdrug_marbo_s1
    kdrug_s2 <- kdrug_prado_s2 + kdrug_marbo_s2

    # Text S1: density-dependent transfer from S1 and S2 to P.
    ksp <- (kgrowth - kdeath) * (bact_susceptible1 + bact_susceptible2 + bact_resting) / bmax

    d/dt(bact_susceptible1) <- kgrowth * bact_susceptible1 - (kdeath + kdrug_s1) * bact_susceptible1 -
      ksp * bact_susceptible1
    d/dt(bact_susceptible2) <- kgrowth * bact_susceptible2 - (kdeath + kdrug_s2) * bact_susceptible2 -
      ksp * bact_susceptible2
    d/dt(bact_resting) <- ksp * (bact_susceptible1 + bact_susceptible2) - kdeath * bact_resting

    # Text S1: S1 = SLoad x F1 and S2 = SLoad x (1 - F1).
    bact_susceptible1(0) <- inoc * fsusc1
    bact_susceptible2(0) <- inoc * (1 - fsusc1)

    # Viable count (S1 + S2 + P) in CFU/mL; Phoenix fitted the exponential
    # error Y = F * exp(eps) as an additive error on log(CFU/mL) (Text S1).
    # The 1e-6 CFU/mL floor, far below the 40 CFU/mL limit of enumeration,
    # only keeps the log defined when the solver takes an eradicated
    # population marginally below zero; it does not enter the ODEs.
    cfu <- max(bact_susceptible1 + bact_susceptible2 + bact_resting, 1e-6)
    log10_cfu <- log10(cfu)
    cfu ~ lnorm(expSd)
  })
}
