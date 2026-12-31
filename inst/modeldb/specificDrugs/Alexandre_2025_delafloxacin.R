Alexandre_2025_delafloxacin <- function() {
  description <- paste(
    "In vitro (Escherichia coli ATCC 25922, EC02, EC11) with human clinical PK.",
    "Semi-mechanistic pharmacokinetic/pharmacodynamic model of pH-dependent",
    "delafloxacin bactericidal activity against three isogenic Escherichia coli",
    "strains at physiological (pH 7.3) and acidic (pH 5.0) conditions.",
    "One-compartment linear intravenous pharmacokinetics (volume of",
    "distribution and elimination rate constant adapted from Shiu et al. 2019",
    "with unbound fraction 0.16) drives unbound drug concentration into a",
    "two-subpopulation bacterial growth-and-killing model (susceptible S and",
    "pre-existing resistant R, sharing logistic carrying capacity Pop_max with",
    "relative resistant growth fitness Fr and sigmoidal Emax killing using a",
    "shared Emax and Hill coefficient and subpopulation-specific EC50 values).",
    "Covariates BACT (strain) and PH_MEDIUM (medium pH) select the",
    "strain-specific growth parameters and the strain-by-pH drug-activity",
    "parameters. Static in vitro time-kill assays can also be reproduced by",
    "overriding lvc = log(1), lkel = log(0.0005), and fu = 1.",
    "Sibling model: Alexandre_2025_ciprofloxacin.",
    sep = " "
  )
  reference <- paste(
    "Alexandre K, Murillo-Torres M, Docobo-Perez F, Pascual A,",
    "Rodriguez-Martinez JM. Effect of pH on antimicrobial activity of",
    "delafloxacin against Escherichia coli isogenic strains carrying diverse",
    "chromosomal and plasmid-mediated fluoroquinolone resistance mechanisms.",
    "Microbiol Spectr. 2025;13(12):e02338-25.",
    "doi:10.1128/spectrum.02338-25. PMID: 41165356. PMCID: PMC12671115.",
    "Structural equations: Materials and Methods ('Mechanism-based modeling')",
    "and Supplemental Material Text S1 (spectrum.02338-25-s0001.txt).",
    "Parameter estimates: Supplemental Material Table S2",
    "(spectrum.02338-25-s0003.docx). Human delafloxacin PK parameters",
    "(V = 34.2 L, ke = 0.064 1/h, fu = 0.16) adapted from Shiu J, Ting G,",
    "Kiang TK. Clinical Pharmacokinetics and Pharmacodynamics of Delafloxacin.",
    "Eur J Drug Metab Pharmacokinet. 2019;44(3):305-317.",
    sep = " "
  )
  vignette <- "Alexandre_2025_delafloxacin_ciprofloxacin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  paper_specific_parameters <- c(
    "cfu0r",
    "ratio_kgrow_resistant_susceptible_atcc",
    "ratio_kgrow_resistant_susceptible_ec02",
    "ratio_kgrow_resistant_susceptible_ec11"
  )

  compartmentData <- list(
    central = list(
      analyte = "delafloxacin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    bact_susceptible = list(
      analyte = "Escherichia coli, susceptible subpopulation (S)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_resistant = list(
      analyte = "Escherichia coli, pre-existing resistant subpopulation (R)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    BACT = list(
      description = "Bacterial-strain indicator selecting the strain-specific growth parameters and, jointly with PH_MEDIUM, the delafloxacin drug-activity parameters.",
      units = "(categorical)",
      type = "categorical",
      reference_category = NULL,
      source_name = "Strain",
      notes = paste(
        "25922 = Escherichia coli ATCC 25922 (wild-type reference strain; delafloxacin modal MIC 0.016 mg/L at pH 7.3 and 0.004 mg/L at pH 5.0, Table S3).",
        "2 = Escherichia coli EC02 (isogenic chromosomal mutant carrying gyrA-S83L; delafloxacin modal MIC 0.25 mg/L at pH 7.3 and 0.06 mg/L at pH 5.0, Table S3).",
        "11 = Escherichia coli EC11 (isogenic PMQR strain carrying pBK-qnrB1; delafloxacin modal MIC 4 mg/L at pH 7.3 and 1 mg/L at pH 5.0, Table S3).",
        "There is no reference level: each strain selects its own bacterial growth parameters (shared across drugs and pH) and, jointly with PH_MEDIUM, its own Emax, Hill coefficient, EC50_S, and EC50_R.",
        sep = " "
      )
    ),
    PH_MEDIUM = list(
      description = "pH of the Mueller-Hinton broth medium (or simulated acidic/neutral infection microenvironment), jointly with BACT selecting the delafloxacin drug-activity parameter set.",
      units = "pH units",
      type = "continuous",
      reference_category = NULL,
      source_name = "pH",
      notes = paste(
        "Time-kill assays and PD parameter estimation were conducted at two pH levels: 7.3 +/- 0.1 (physiological/neutral MHB) and 5.0 +/- 0.1 (acidic MHB adjusted with HCl).",
        "Only these two pH levels were characterised in the PD model (Table S2). The model switches at the midpoint threshold 6.15 rather than interpolating: PH_MEDIUM < 6.15 selects the pH 5.0 parameter set and PH_MEDIUM >= 6.15 selects the pH 7.3 parameter set.",
        sep = " "
      )
    )
  )

  population <- list(
    species = "in vitro (Escherichia coli ATCC 25922, EC02, EC11); human pharmacokinetics (literature-adapted)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Three isogenic Escherichia coli strains derived from ATCC 25922: wild-type ATCC 25922, EC02 (gyrA-S83L chromosomal mutant), and EC11 (pBK-qnrB1 plasmid-mediated quinolone resistance strain) (Table S1)",
    system = "Static time-kill assays in Mueller-Hinton broth at 37 C adjusted to pH 7.3 +/- 0.1 or pH 5.0 +/- 0.1, inoculated at 5 x 10^5 CFU/mL, exposed to 0x (control) and 0.125x to 8x MIC in log2 increments in duplicate over 24 h; lower limit of quantification 10^2 CFU/mL",
    disease_state = "In vitro antimicrobial time-kill pharmacodynamics coupled to simulated adult clinical intravenous exposure (urinary tract, abscess, and biofilm acidic microenvironments)",
    dose_range = "In vitro TKA: 0x and 0.125x-8x strain- and pH-specific MIC; clinical simulation: delafloxacin 350 mg q12h IV over 120 h",
    notes = paste(
      "PD parameters were estimated in Monolix 2024R1 using SAEM with Fisher information matrix linearization for %RSE (Table S2). No inter-individual variability (omega) or residual error (sigma) values were reported; the published Monte Carlo 90% CIs (n = 10,000, Figure 3) propagated parameter uncertainty (%RSE).",
      "Human 1-compartment PK parameters (V = 34.2 L, ke = 0.064 1/h, fu = 0.16) were adapted from Shiu et al. 2019 (Table S2 footnote a) and held constant. For in vitro TKA fitting, the authors fixed ke = 0.0005 1/h (98.8% chemical stability at 24 h) and fu = 1.",
      "Sibling model Alexandre_2025_ciprofloxacin implements the parallel ciprofloxacin arm from the same study.",
      sep = " "
    )
  )

  ini({
    # ---- Human clinical PK parameters (Table S2, DEL columns, footnote a) ----
    # Adapted from Shiu et al. (2019); not estimated in this paper.
    # For static in vitro TKA simulation, override lvc = log(1), lkel = log(0.0005), fu = 1.
    lvc  <- fixed(log(34.2))  ; label("Central volume of distribution, delafloxacin, from Shiu 2019 (L)")      # Table S2: Volume of distribution = 34.2 L (footnote a)
    lkel <- fixed(log(0.064)) ; label("Elimination rate constant, delafloxacin, from Shiu 2019 (1/h)")         # Table S2: Constant of elimination = 0.064 h-1 (footnote a)
    fu   <- fixed(0.16)       ; label("Unbound fraction of delafloxacin in plasma, from Shiu 2019 (fraction)") # Table S2: Free fraction of drug = 0.16 (footnote a)

    # ---- Strain-specific bacterial growth parameters (Table S2, shared across drug and pH) ----
    linoculum_atcc <- log(2.6e5)  ; label("Initial susceptible bacterial population, ATCC 25922 (CFU/mL)") # Table S2: Initial S population = 2.6e5 CFU/mL (2.1% RSE)
    linoculum_ec02 <- log(2.29e5) ; label("Initial susceptible bacterial population, EC02 (CFU/mL)")       # Table S2: Initial S population = 2.29e5 CFU/mL (2.6% RSE)
    linoculum_ec11 <- log(1.06e5) ; label("Initial susceptible bacterial population, EC11 (CFU/mL)")       # Table S2: Initial S population = 1.06e5 CFU/mL (1.4% RSE)
    cfu0r     <- fixed(1)    ; label("Initial pre-existing resistant bacterial population (CFU/mL)")  # Methods and Text S1: R_0 = 1 CFU/mL (low spontaneous mutation frequency <= 10^-8)

    lkgrow_atcc <- log(1.03) ; label("Specific growth rate constant of susceptible population, ATCC 25922 (1/h)") # Table S2: Growth rate S population = 1.03 h-1 (5.5% RSE)
    lkgrow_ec02 <- log(1.03) ; label("Specific growth rate constant of susceptible population, EC02 (1/h)")       # Table S2: Growth rate S population = 1.03 h-1 (7.1% RSE)
    lkgrow_ec11 <- log(1.09) ; label("Specific growth rate constant of susceptible population, EC11 (1/h)")       # Table S2: Growth rate S population = 1.09 h-1 (8.7% RSE)

    lbmax_atcc <- log(1.03e9) ; label("Maximum bacterial population capacity, ATCC 25922 (CFU/mL)") # Table S2: Maximum S population = 1.03e9 CFU/mL (17.6% RSE)
    lbmax_ec02 <- log(9.67e8) ; label("Maximum bacterial population capacity, EC02 (CFU/mL)")       # Table S2: Maximum S population = 9.67e8 CFU/mL (10.8% RSE)
    lbmax_ec11 <- log(7.35e8) ; label("Maximum bacterial population capacity, EC11 (CFU/mL)")       # Table S2: Maximum S population = 7.35e8 CFU/mL (11.2% RSE)

    ratio_kgrow_resistant_susceptible_atcc <- 0.95 ; label("Relative growth rate ratio of resistant to susceptible population, ATCC 25922 (fraction)") # Table S2: Relative growth rate of R compared to S = 0.95 (0.16% RSE)
    ratio_kgrow_resistant_susceptible_ec02 <- 0.95 ; label("Relative growth rate ratio of resistant to susceptible population, EC02 (fraction)")       # Table S2: Relative growth rate of R compared to S = 0.95 (0.15% RSE)
    ratio_kgrow_resistant_susceptible_ec11 <- 0.97 ; label("Relative growth rate ratio of resistant to susceptible population, EC11 (fraction)")       # Table S2: Relative growth rate of R compared to S = 0.97 (0.20% RSE)

    # ---- Delafloxacin drug-activity parameters: ATCC 25922 (Table S2, DEL columns) ----
    lemax_atcc_ph73  <- log(3.5)    ; label("Maximum killing rate constant, ATCC 25922 at pH 7.3 (1/h)")               # Table S2 (ATCC25922 DEL pH 7.3): Maximum Effect = 3.5 h-1 (0.1% RSE)
    hill_atcc_ph73   <- 1.06        ; label("Hill coefficient, ATCC 25922 at pH 7.3 (unitless)")                       # Table S2 (ATCC25922 DEL pH 7.3): Hill coefficient = 1.06 (1.8% RSE)
    lec50_s_atcc_ph73 <- log(0.016)  ; label("Unbound EC50 on susceptible population, ATCC 25922 at pH 7.3 (mg/L)")     # Table S2 (ATCC25922 DEL pH 7.3): EC50 on S population = 0.016 mg/L (2.8% RSE)
    lec50_r_atcc_ph73 <- log(0.12)   ; label("Unbound EC50 on resistant population, ATCC 25922 at pH 7.3 (mg/L)")       # Table S2 (ATCC25922 DEL pH 7.3): EC50 on R population = 0.12 mg/L (8.5% RSE)

    lemax_atcc_ph50  <- log(2.99)   ; label("Maximum killing rate constant, ATCC 25922 at pH 5.0 (1/h)")               # Table S2 (ATCC25922 DEL pH 5.0): Maximum Effect = 2.99 h-1 (3.3% RSE)
    hill_atcc_ph50   <- 1.33        ; label("Hill coefficient, ATCC 25922 at pH 5.0 (unitless)")                       # Table S2 (ATCC25922 DEL pH 5.0): Hill coefficient = 1.33 (1.5% RSE)
    lec50_s_atcc_ph50 <- log(0.0051) ; label("Unbound EC50 on susceptible population, ATCC 25922 at pH 5.0 (mg/L)")     # Table S2 (ATCC25922 DEL pH 5.0): EC50 on S population = 0.0051 mg/L (11.0% RSE)
    lec50_r_atcc_ph50 <- log(0.038)  ; label("Unbound EC50 on resistant population, ATCC 25922 at pH 5.0 (mg/L)")       # Table S2 (ATCC25922 DEL pH 5.0): EC50 on R population = 0.038 mg/L (27.3% RSE)

    # ---- Delafloxacin drug-activity parameters: EC02 gyrA-S83L (Table S2, DEL columns) ----
    lemax_ec02_ph73  <- log(3.44)   ; label("Maximum killing rate constant, EC02 at pH 7.3 (1/h)")                     # Table S2 (EC02 DEL pH 7.3): Maximum Effect = 3.44 h-1 (0.7% RSE)
    hill_ec02_ph73   <- 1.07        ; label("Hill coefficient, EC02 at pH 7.3 (unitless)")                             # Table S2 (EC02 DEL pH 7.3): Hill coefficient = 1.07 (5.2% RSE)
    lec50_s_ec02_ph73 <- log(0.14)   ; label("Unbound EC50 on susceptible population, EC02 at pH 7.3 (mg/L)")           # Table S2 (EC02 DEL pH 7.3): EC50 on S population = 0.14 mg/L (8.0% RSE)
    lec50_r_ec02_ph73 <- log(5.24)   ; label("Unbound EC50 on resistant population, EC02 at pH 7.3 (mg/L)")             # Table S2 (EC02 DEL pH 7.3): EC50 on R population = 5.24 mg/L (7.2% RSE)

    lemax_ec02_ph50  <- log(3.49)   ; label("Maximum killing rate constant, EC02 at pH 5.0 (1/h)")                     # Table S2 (EC02 DEL pH 5.0): Maximum Effect = 3.49 h-1 (0.1% RSE)
    hill_ec02_ph50   <- 1.31        ; label("Hill coefficient, EC02 at pH 5.0 (unitless)")                             # Table S2 (EC02 DEL pH 5.0): Hill coefficient = 1.31 (0.1% RSE)
    lec50_s_ec02_ph50 <- log(0.062)  ; label("Unbound EC50 on susceptible population, EC02 at pH 5.0 (mg/L)")           # Table S2 (EC02 DEL pH 5.0): EC50 on S population = 0.062 mg/L (0.1% RSE)
    lec50_r_ec02_ph50 <- log(1.45)   ; label("Unbound EC50 on resistant population, EC02 at pH 5.0 (mg/L)")             # Table S2 (EC02 DEL pH 5.0): EC50 on R population = 1.45 mg/L (0.1% RSE)

    # ---- Delafloxacin drug-activity parameters: EC11 qnrB1 (Table S2, DEL columns) ----
    lemax_ec11_ph73  <- log(3.5)    ; label("Maximum killing rate constant, EC11 at pH 7.3 (1/h)")                     # Table S2 (EC11 DEL pH 7.3): Maximum Effect = 3.5 h-1 (12.6% RSE)
    hill_ec11_ph73   <- 1.58        ; label("Hill coefficient, EC11 at pH 7.3 (unitless)")                             # Table S2 (EC11 DEL pH 7.3): Hill coefficient = 1.58 (3.4% RSE)
    lec50_s_ec11_ph73 <- log(2.66)   ; label("Unbound EC50 on susceptible population, EC11 at pH 7.3 (mg/L)")           # Table S2 (EC11 DEL pH 7.3): EC50 on S population = 2.66 mg/L (5.1% RSE)
    lec50_r_ec11_ph73 <- log(8.08)   ; label("Unbound EC50 on resistant population, EC11 at pH 7.3 (mg/L)")             # Table S2 (EC11 DEL pH 7.3): EC50 on R population = 8.08 mg/L (23.9% RSE)

    lemax_ec11_ph50  <- log(3.49)   ; label("Maximum killing rate constant, EC11 at pH 5.0 (1/h)")                     # Table S2 (EC11 DEL pH 5.0): Maximum Effect = 3.49 h-1 (0.1% RSE)
    hill_ec11_ph50   <- 1.01        ; label("Hill coefficient, EC11 at pH 5.0 (unitless)")                             # Table S2 (EC11 DEL pH 5.0): Hill coefficient = 1.01 (13.8% RSE)
    lec50_s_ec11_ph50 <- log(0.95)   ; label("Unbound EC50 on susceptible population, EC11 at pH 5.0 (mg/L)")           # Table S2 (EC11 DEL pH 5.0): EC50 on S population = 0.95 mg/L (2.1% RSE)
    lec50_r_ec11_ph50 <- log(2.34)   ; label("Unbound EC50 on resistant population, EC11 at pH 5.0 (mg/L)")             # Table S2 (EC11 DEL pH 5.0): EC50 on R population = 2.34 mg/L (2.7% RSE)

    # ---- Residual error (not reported in source; held at 0 for typical-value simulation) ----
    addSd         <- fixed(0) ; label("Additive residual SD on total delafloxacin concentration; not reported (mg/L)")         # Source paper and Table S2 report no residual error magnitude
    addSd_log_cfu <- fixed(0) ; label("Additive residual SD on log10 total bacterial population; not reported (log10 CFU/mL)") # Source paper and Table S2 report no residual error magnitude
  })

  model({
    # Guard against log10() of a non-positive solver excursion at near-extinction counts.
    eps <- 1e-30

    # ---- 1. Strain and medium-pH parameter selection (BACT x PH_MEDIUM) ----
    if (BACT == 25922) {
      inoc <- exp(linoculum_atcc)
      kg_s <- exp(lkgrow_atcc)
      bmax <- exp(lbmax_atcc)
      fr_r <- ratio_kgrow_resistant_susceptible_atcc
      if (PH_MEDIUM < 6.15) {
        emax   <- exp(lemax_atcc_ph50)
        hill   <- hill_atcc_ph50
        ec50_s <- exp(lec50_s_atcc_ph50)
        ec50_r <- exp(lec50_r_atcc_ph50)
      } else {
        emax   <- exp(lemax_atcc_ph73)
        hill   <- hill_atcc_ph73
        ec50_s <- exp(lec50_s_atcc_ph73)
        ec50_r <- exp(lec50_r_atcc_ph73)
      }
    } else if (BACT == 2) {
      inoc <- exp(linoculum_ec02)
      kg_s <- exp(lkgrow_ec02)
      bmax <- exp(lbmax_ec02)
      fr_r <- ratio_kgrow_resistant_susceptible_ec02
      if (PH_MEDIUM < 6.15) {
        emax   <- exp(lemax_ec02_ph50)
        hill   <- hill_ec02_ph50
        ec50_s <- exp(lec50_s_ec02_ph50)
        ec50_r <- exp(lec50_r_ec02_ph50)
      } else {
        emax   <- exp(lemax_ec02_ph73)
        hill   <- hill_ec02_ph73
        ec50_s <- exp(lec50_s_ec02_ph73)
        ec50_r <- exp(lec50_r_ec02_ph73)
      }
    } else {
      inoc <- exp(linoculum_ec11)
      kg_s <- exp(lkgrow_ec11)
      bmax <- exp(lbmax_ec11)
      fr_r <- ratio_kgrow_resistant_susceptible_ec11
      if (PH_MEDIUM < 6.15) {
        emax   <- exp(lemax_ec11_ph50)
        hill   <- hill_ec11_ph50
        ec50_s <- exp(lec50_s_ec11_ph50)
        ec50_r <- exp(lec50_r_ec11_ph50)
      } else {
        emax   <- exp(lemax_ec11_ph73)
        hill   <- hill_ec11_ph73
        ec50_s <- exp(lec50_s_ec11_ph73)
        ec50_r <- exp(lec50_r_ec11_ph73)
      }
    }

    # ---- 2. One-compartment IV pharmacokinetics (Text S1: pkmodel(V, k)) ----
    vc  <- exp(lvc)
    kel <- exp(lkel)
    d/dt(central) <- -kel * central
    Cc    <- central / vc
    cdrug <- max(Cc * fu, 0)

    # ---- 3. Subpopulation growth and Emax killing rates (Equations 2, 4, 5; Text S1) ----
    kg_r    <- fr_r * kg_s
    inhib_s <- emax * cdrug^hill / (ec50_s^hill + cdrug^hill)
    inhib_r <- emax * cdrug^hill / (ec50_r^hill + cdrug^hill)

    # ---- 4. Two-subpopulation bacterial dynamics (Text S1) ----
    # Floor bacterial states at zero inside the logistic RHS so tiny negative
    # ODE solver excursions after eradication cannot trigger finite-time
    # divergence to -Inf during post-dose washout; identical on the physical
    # domain (S >= 0, R >= 0).
    s_pos   <- max(bact_susceptible, 0)
    r_pos   <- max(bact_resistant, 0)
    pop_total <- s_pos + r_pos
    cap     <- 1 - pop_total / bmax
    d/dt(bact_susceptible) <- kg_s * cap * s_pos - inhib_s * s_pos
    d/dt(bact_resistant)   <- kg_r * cap * r_pos - inhib_r * r_pos

    bact_susceptible(0) <- inoc
    bact_resistant(0)   <- cfu0r

    # ---- 5. Observations ----
    log_cfu <- log10(max(pop_total, eps))
    Cc      ~ add(addSd)
    log_cfu ~ add(addSd_log_cfu)
  })
}
