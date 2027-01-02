Pelligand_2019_florfenicol_Pmultocida <- function() {
  description <- paste0(
    "In vitro time-kill (Pasteurella multocida) coupled to calf pharmacokinetics. ",
    "Semi-mechanistic time-kill-curve pharmacodynamic model of florfenicol against ",
    "Pasteurella multocida (6 field strains from calf pneumonia), adapted from ",
    "Nielsen and Friberg (2013) as drawn in Pelligand 2019 Figure 1, and coupled for ",
    "simulation to a fixed two-compartment subcutaneous calf population pharmacokinetic ",
    "model. The bacterial system has two states: a growing drug-susceptible population ",
    "(bact_susceptible, paper S) and a non-growing, drug-insusceptible persister ",
    "population (bact_resting, paper P). Susceptible bacteria grow at a lag-mitigated ",
    "first-order rate kgrowth = KGROWTHMAX * (1 - exp(-kgrow_lag * t)) (Equation 1), die ",
    "in both states at natural death rate kdeath, and transfer irreversibly from S to P at ",
    "rate kSP = (KGROWTHMAX - kdeath) * (1 - exp(-kgrow_lag * t)) * (S + P) / Bmax, so the ",
    "total count plateaus at Bmax at stationary phase. Florfenicol adds a sigmoidal Emax ",
    "killing rate kdrug = Emax * C^gamma / (EC50^gamma + C^gamma) (Equation 2) to the ",
    "susceptible population only. The driving concentration C is the free plasma ",
    "florfenicol concentration (florfenicol plasma protein binding is negligible, so free ",
    "equals total); it is taken from the static covariate CONC_FLORFENICOL_MGL when that is ",
    "non-negative (the constant-concentration time-kill assay the parameters were fitted to, ",
    "Figure 3) and otherwise from the coupled pharmacokinetic model (the in silico dose ",
    "simulations, Figures 4-5 and Table 2). Inter-strain variability is on Bmax only; the ",
    "residual error is log-additive on the natural-log count. The pharmacokinetic parameters ",
    "are fixed (not estimated here) and are reproduced from the companion calf population ",
    "pharmacokinetic model of Toutain et al. 2019 (Supplementary File S3). Sibling from the ",
    "same paper: Pelligand_2019_florfenicol_Mhaemolytica."
  )
  reference <- paste(
    "Pelligand L, Lees P, Sidhu PK, Toutain PL.",
    "Semi-Mechanistic Modeling of Florfenicol Time-Kill Curves and in silico Dose",
    "Fractionation for Calf Respiratory Pathogens.",
    "Front Microbiol. 2019;10:1237. doi:10.3389/fmicb.2019.01237. PMCID: PMC6579883.",
    "Time-kill model structure: Figure 1 and Equations 1-5.",
    "Pharmacodynamic parameter estimates: Table 1 (Pasteurella multocida).",
    "PD structure adapted from Nielsen EI, Friberg LE. Pharmacol Rev. 2013;65(3):1053-1090.",
    "doi:10.1124/pr.111.005769, and Nielsen EI, Viberg A, Lowdin E, Cars O, Karlsson MO,",
    "Sandstrom M. Antimicrob Agents Chemother. 2007;51(1):128-136. doi:10.1128/AAC.00604-06.",
    "Calf pharmacokinetic parameters: Supplementary File S3 (Supplementary Table 1-S3),",
    "reproduced from Toutain PL, Sidhu PK, Lees P, Rassouli A, Pelligand L.",
    "Front Microbiol. 2019;10:1310. doi:10.3389/fmicb.2019.01310.",
    sep = " "
  )
  vignette <- "Pelligand_2019_florfenicol"

  units <- list(
    time = "h",
    dosing = "mg/kg (subcutaneous florfenicol dose to the calf)",
    concentration = "natural log CFU/mL (observation: total bacterial density)"
  )

  depends <- "CONC_FLORFENICOL_MGL"

  compartmentData <- list(
    depot = list(analyte = "florfenicol", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "florfenicol", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "florfenicol", units = "mg/kg", specimen = "plasma", verified = TRUE),
    bact_susceptible = list(
      analyte = "Pasteurella multocida, growing drug-susceptible subpopulation (S)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_resting = list(
      analyte = "Pasteurella multocida, non-growing drug-insusceptible persister subpopulation (P)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  paper_specific_compartments <- c("bact_susceptible", "bact_resting")

  covariateData <- list(
    CONC_FLORFENICOL_MGL = list(
      description = paste0(
        "Static (time-invariant) florfenicol concentration in the time-kill flask, driving ",
        "the sigmoidal Emax killing rate kdrug on the susceptible bacterial population. In the ",
        "Pelligand 2019 time-kill assays each tube held a fixed multiple of the strain MIC ",
        "(0 = growth control, 0.25, 0.5, 1, 2 or 4 x MIC); florfenicol was assumed static with ",
        "no degradation over 24 h. Set to 0 for drug-free growth controls. Set to any NEGATIVE ",
        "value to switch the model to the coupled pharmacokinetic concentration instead of a ",
        "static one, for the in silico dose-fractionation simulations (Figures 4-5, Table 2)."
      ),
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      source_name = "C(t) (Pelligand 2019 Equation 2)"
    )
  )

  population <- list(
    species = "in vitro (Pasteurella multocida); pharmacokinetics from calves",
    n_subjects = 6L,
    n_studies = 1L,
    organism = paste0(
      "Six field strains of Pasteurella multocida (VLA references 3722, 3979, 4072, 4096, 4121, ",
      "4323) isolated from cases of calf pneumonia in the United Kingdom, 2004-2007 (Supplementary ",
      "File S1). Average florfenicol MIC 0.4 mg/L (per-strain 0.35-0.45 mg/L), below the EUCAST ",
      "epidemiological cut-off of 1 mg/L."
    ),
    system = paste0(
      "Static-concentration time-kill assay in Mueller-Hinton broth: initial inoculum ",
      "5e6 to 7e7 CFU/mL (nominal 1e7), florfenicol at 0-4 x MIC, sampled at 0, 1, 2, 4, 8 and ",
      "24 h. Lowest detectable count 33 CFU/mL. For P. multocida no counts were below the ",
      "quantification limit (re-growth at 24 h). Fitted in Phoenix NLME 8.0 by the Laplace engine."
    ),
    disease_state = "in vitro; strains from calf (bovine) respiratory disease",
    regions = "United Kingdom",
    dose_range = paste0(
      "The coupled calf pharmacokinetic model describes a single 40 mg/kg subcutaneous dose of a ",
      "long-acting florfenicol formulation; the published in silico simulations spanned 0-80 mg/kg ",
      "given as 1, 2 or 4 administrations over 96 h (Toutain et al. 2019 population pharmacokinetics)."
    ),
    notes = paste0(
      "Pharmacodynamic parameters are typical values from Table 1 (P. multocida). Inter-strain ",
      "variability was estimated on Bmax only (CV 89%); eta-shrinkage 12%. The residual error is ",
      "log-additive on the natural-log count (stdev0 1.11 on the ln scale, 156% CV). The calf ",
      "pharmacokinetic parameters are fixed, reproduced from Toutain et al. 2019 (Supplementary ",
      "File S3): the closed-form macro-constants (Ka 0.975, A 5.05 ug/mL, Alpha 0.0442, B 0.781 ",
      "ug/mL, Beta 0.0104) at the studied 40 mg/kg subcutaneous dose convert exactly to the ",
      "two-compartment constants below. No pharmacokinetic inter-individual variability is carried ",
      "in this file; the published dose-fractionation simulations used typical-value pharmacokinetics."
    )
  )

  ini({
    # ================= Calf pharmacokinetics (fixed; Toutain 2019 S3) ========
    # Supplementary File S3 reports the disposition as closed-form
    # macro-constants at the single studied 40 mg/kg SC dose:
    #   C(t) = A exp(-Alpha t) + B exp(-Beta t) - (A+B) exp(-Ka t)
    # with A = 5.05, B = 0.781 ug/mL, Alpha = 0.0442, Beta = 0.0104, Ka = 0.975
    # 1/h. Those convert exactly (max abs diff 9e-16 on the profile) to the
    # canonical two-compartment SC constants below (A/F, V/F etc. are apparent,
    # relative to the unknown SC bioavailability). Not estimated in this paper,
    # hence fixed().
    lka <- fixed(log(0.975)); label("First-order SC absorption rate constant Ka (1/h)")                # S3 Table 1-S3: tvKa 0.975 1/h
    lcl <- fixed(log(0.21815)); label("Apparent clearance CL/F (L/h/kg)")                               # S3: derived from A, B, Alpha, Beta, Ka at 40 mg/kg
    lvc <- fixed(log(7.1508)); label("Apparent central volume of distribution Vc/F (L/kg)")             # S3: derived; Dref / (A_iv + B_iv)
    lq <- fixed(log(0.06455)); label("Apparent intercompartmental clearance Q/F (L/h/kg)")              # S3: derived
    lvp <- fixed(log(4.2835)); label("Apparent peripheral volume of distribution Vp/F (L/kg)")          # S3: derived

    # ================= Bacterial growth system (Table 1, P. multocida) =======
    lkgrow <- log(0.97); label("Log maximal growth rate constant of susceptible bacteria KGROWTHMAX (1/h)") # Table 1 (PM): KGROWTHMAX 0.97 1/h, CV 5.1%
    lkdeath <- log(0.12); label("Log natural death rate constant, both bacterial states KDEATH (1/h)")  # Table 1 (PM): KDEATH 0.12 1/h, CV 11.9%
    lbmax <- log(5.2e9); label("Log maximum bacterial density at stationary phase Bmax (CFU/mL)")       # Table 1 (PM): BMAX 5.2e9 CFU/mL, CV 38.1%
    lkgrow_lag <- log(0.22); label("Log growth lag-phase adaptation rate constant alpha (1/h)")         # Table 1 (PM): alpha 0.22 1/h, CV 8.9%

    # ================= Florfenicol drug effect (Table 1, P. multocida) =======
    lec50 <- log(0.46); label("Log florfenicol EC50, in vitro concentration for half-maximal kill (mg/L)") # Table 1 (PM): EC50 0.46 mg/L, CV 7.5%
    lhill <- log(2.74); label("Log Hill coefficient gamma, slope of the concentration-effect curve (unitless)") # Table 1 (PM): gamma 2.74, CV 8.9%
    lemax <- log(2.00); label("Log maximal florfenicol killing rate Emax, additional to KDEATH (1/h)")  # Table 1 (PM): EMAX 2.00 1/h, CV 2.4%

    # ================= Starting inoculum =====================================
    linoculum <- fixed(log(1e7)); label("Log starting bacterial inoculum; all susceptible at t = 0 (CFU/mL)") # Methods: nominal initial inoculum 1e7 CFU/mL

    # ================= Random effects and residual error =====================
    # Eq 4: CV% = 100 * sqrt(exp(omega^2) - 1). Results: inter-strain CV on
    # Bmax 89% -> omega^2 = log(1 + 0.89^2) = 0.58341.
    etalbmax ~ 0.58341 # Results (PM): inter-strain CV on Bmax 89%; omega^2 = log(1 + 0.89^2)

    # Eq 5: log-additive residual error on the natural-log count (Phoenix
    # log-transforms both sides for a single exponential error model).
    addSd <- 1.11; label("Additive residual SD, log-additive error on the natural-log count (unitless)") # Table 1 (PM): stdev0 1.11 (156% CV), CV 9.9%
  })

  model({
    # ---- 1. Individual pharmacokinetic parameters ---------------------------
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # ---- 2. Two-compartment subcutaneous plasma pharmacokinetics ------------
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # central (mg/kg) / vc (L/kg) = mg/L = ug/mL. Florfenicol plasma protein
    # binding is negligible (fu ~ 1), so free equals total plasma concentration.
    Cc <- central / vc

    # ---- 3. Back-transformed bacterial / drug parameters --------------------
    kgrow <- exp(lkgrow)
    kdeath <- exp(lkdeath)
    bmax <- exp(lbmax + etalbmax)
    kgrow_lag <- exp(lkgrow_lag)
    ec50 <- exp(lec50)
    hill <- exp(lhill)
    emax <- exp(lemax)
    inoculum <- exp(linoculum)

    # ---- 4. Driving concentration (static assay or coupled PK) --------------
    # The static covariate reproduces the constant-concentration time-kill fit
    # (Figure 3); a negative covariate switches to the coupled pharmacokinetic
    # concentration for the in silico dose simulations (Figures 4-5, Table 2).
    if (CONC_FLORFENICOL_MGL >= 0) {
      cfree <- CONC_FLORFENICOL_MGL
    } else {
      cfree <- Cc
    }

    # ---- 5. Lag-mitigated growth, transfer and drug kill (Equations 1-2, 5) -
    # Equation 1: growth ramps from 0 to KGROWTHMAX with mean lag 1/alpha.
    lag_growth <- 1 - exp(-kgrow_lag * t)
    kgrow_t <- kgrow * lag_growth

    # Irreversible susceptible -> persister transfer carrying the same growth
    # lag, so the total count plateaus at Bmax at stationary phase. Using
    # (KGROWTHMAX - kdeath) with the lag keeps the net rate non-negative for all
    # t >= 0 (the form that reproduces the Figure 3 VPCs; see the vignette).
    bact_total <- bact_susceptible + bact_resting
    ksp <- (kgrow - kdeath) * lag_growth * bact_total / bmax

    # Equation 2: sigmoidal Emax kill on the susceptible population only.
    # max(cfree, 0) guards the non-integer Hill power against a slightly
    # negative solver excursion in the coupled-PK washout tail.
    cc_pos <- max(cfree, 0)
    kdrug <- emax * cc_pos^hill / (ec50^hill + cc_pos^hill)

    # ---- 6. Bacterial system (Equations 3-5 of the Nielsen-Friberg model) ---
    d/dt(bact_susceptible) <- kgrow_t * bact_susceptible -
      (kdeath + kdrug) * bact_susceptible -
      ksp * bact_susceptible
    d/dt(bact_resting) <- ksp * bact_susceptible - kdeath * bact_resting

    # All bacteria start in the growing, drug-sensitive stage (Figure 1).
    bact_susceptible(0) <- inoculum
    bact_resting(0) <- 0

    # ---- 7. Observation: natural-log total CFU/mL ---------------------------
    # Phoenix fitted ln(count) with additive residual error (Equation 5). The
    # +1 floor keeps the output finite when the population is driven below one
    # organism in the coupled-PK simulations.
    log_cfu <- log(bact_total + 1)
    log_cfu ~ add(addSd)
  })
}
