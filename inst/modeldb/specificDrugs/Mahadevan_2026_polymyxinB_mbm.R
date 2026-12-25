Mahadevan_2026_polymyxinB_mbm <- function() {
  description <- "In vitro (Acinetobacter baumannii, two isolates). Mechanism-based PK/PD (MBM) bacterial-killing model for polymyxin B (PMB), developed from static concentration time-kill (SCTK) data (S-ADAPT v1.57, importance sampling) -- the pharmacodynamic half of Mahadevan 2026. Each of two pre-existing subpopulations, PMB-susceptible (S) and PMB-resistant (R), follows a two-state replication life cycle (Bulitta / Wicha): a state-1 pool and a state-2 pool cycle with a slow growth-controlling transition k12 and a rapid doubling transition k21 (fixed 50/h), so the net growth rate reproduces the subpopulation mean generation time (MGT). Logistic capacity limits total growth through REP = 2*(1 - CFUtot/(CFUmax + CFUtot)). PMB kills the state-1 and state-2 pools of each subpopulation with a power (slope) function Kill = Kslope * C^h on the free drug concentration. Parameters are strain-specific (Table S7, isolates labelled GR936 and GR1010) and selected by the BACT covariate; the drug concentration is held in the static `pmb` state (bath concentration for SCTK; in the integrated PBPK-MBM framework it is driven by the PBPK-simulated unbound ELF concentration). Deterministic typical-value simulator; the only variability term is the additive residual on log10 CFU/mL."
  reference <- paste(
    "Mahadevan R, Yeshwante S, Sharma R, Valle Q, Cheng C, Sellers RS,",
    "Ramirez MS, Li J, Zhou QT, D'Argenio DZ, Rao GG. (2026).",
    "Physiologically Based Pharmacokinetic Modeling of Inhaled Polymyxin B:",
    "From Rabbit Optimization to Human Predictions.",
    "Pharm Res. doi:10.1007/s11095-026-04194-1. PMID 42754780. PMCID PMC13736267.",
    "MBM equations: Supplementary 'MECHANISM-BASED PK/PD MODEL' (Eqs. 4-7) and Figure S8.",
    "Parameter estimates: Supplementary Table S7. Life-cycle growth structure from",
    "Mahadevan et al. 2025 (doi:10.1128/aac.00782-25).",
    sep = " "
  )
  vignette <- "Mahadevan_2026_polymyxinB"

  units <- list(
    time = "h",
    dosing = "mg/L (static bath concentration)",
    concentration = "mg/L",
    amount = "CFU/mL"
  )

  # Static in vitro system: the "dose" is the bath PMB concentration placed
  # directly into the `pmb` state at time 0 (SCTK convention, following
  # Nielsen 2007 / HernandezLozano 2025). Bacterial inocula are set as initial
  # conditions, not dosed.
  dosing <- c("pmb")

  # Bulitta / Wicha two-state replication life cycle, crossed with the two
  # pre-existing susceptibility subpopulations: s = PMB-susceptible,
  # r = PMB-resistant; digit 1 / 2 = the two life-cycle states (Figure S8).
  paper_specific_compartments <- c(
    "pmb",
    "bact_s1",
    "bact_s2",
    "bact_r1",
    "bact_r2"
  )
  paper_specific_parameters <- c(
    "kslope_r_1010",
    "kslope_r_936",
    "kslope_s_1010",
    "kslope_s_936",
    "log10_cfu0_1010",
    "log10_cfu0_936",
    "log10_cfumax_1010",
    "log10_cfumax_936",
    "logmf_r_1010",
    "logmf_r_936",
    "mgt_r_1010",
    "mgt_r_936",
    "mgt_s_1010",
    "mgt_s_936"
  )

  compartmentData <- list(
    pmb = list(analyte = "polymyxin B", units = "mg/L", specimen = "administration site", verified = TRUE),
    bact_s1 = list(
      analyte = "Acinetobacter baumannii, PMB-susceptible subpopulation, life-cycle state 1",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_s2 = list(
      analyte = "Acinetobacter baumannii, PMB-susceptible subpopulation, life-cycle state 2",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_r1 = list(
      analyte = "Acinetobacter baumannii, PMB-resistant subpopulation, life-cycle state 1",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_r2 = list(
      analyte = "Acinetobacter baumannii, PMB-resistant subpopulation, life-cycle state 2",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    BACT = list(
      description = "Bacterial-isolate indicator selecting the full strain-specific parameter set (initial inoculum, maximum population, mean generation times, resistant mutant frequency, PMB kill slopes and Hill coefficient, and residual SD) of the SCTK fit.",
      units = "(categorical)",
      type = "categorical",
      source_name = "STRAIN",
      reference_category = NULL,
      notes = paste(
        "936 = Table S7 column 'GR936'; 1010 = Table S7 column 'GR1010'.",
        "The two columns are the two Acinetobacter baumannii isolates used in the SCTK assays,",
        "ATCC19606 (PMB-susceptible, MIC 0.5 mg/L) and Ab124 (PMB-resistant clinical isolate, MIC 4 mg/L)",
        "(main text, Figure S9). The on-disk sources do not state which Table S7 column (GR936 / GR1010)",
        "corresponds to which clinical isolate name, so the codes follow the Table S7 column labels;",
        "see the vignette Errata. There is no reference level -- each code selects its own parameter set."
      )
    )
  )

  population <- list(
    species = "in vitro (Acinetobacter baumannii ATCC19606 and Ab124)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Acinetobacter baumannii ATCC19606 (PMB-susceptible, MIC 0.5 mg/L) and Ab124 (PMB-resistant clinical isolate from Dr Ramirez, MIC 4 mg/L)",
    system = "Static concentration time-kill (SCTK) assays over 24 h in cation-adjusted Mueller-Hinton broth, 37 C",
    starting_inoculum = "approximately 10^6 CFU/mL (model-estimated LogCFU0 6.39 and 6.69 for the two isolates)",
    limit_of_quantification = "1.3 log10 CFU/mL",
    concentration_range = "PMB 1, 16, 64, 128 and 256 mg/L (static)",
    disease_state = "not applicable (in vitro)",
    notes = paste(
      "SCTK concentrations span clinically achievable steady-state plasma (Cmax,ss 2-14 mg/L)",
      "and inhaled ELF concentrations (20.6-97.6 mg/L). Viable counts at 0, 1, 2, 4, 6, 8 and 24 h.",
      "Observations below the LLOQ were handled by the Beal M3 method; residual error additive on",
      "log10 CFU/mL. Fitted in S-ADAPT v1.57 (importance sampling, pmethod=4) via SADAPT-TRAN."
    )
  )

  ini({
    # Free fraction of PMB in the SCTK medium. Protein-free broth -> the total
    # bath concentration IS the free concentration, so fu = 1. Exposed so the
    # same PD block can be driven by an unbound ELF concentration in the
    # integrated PBPK-MBM framework (where fu < 1).
    fu <- fixed(1); label("Fraction of PMB unbound in the growth medium (unitless)")                      # Protein-free CAMHB: total = free concentration
    lk21 <- fixed(log(50)); label("Rapid life-cycle doubling transition rate constant (1/h)")             # Table S7: k21 = 50 (fixed) for both strains

    # ---- Strain GR936 (Table S7) -----------------------------------------
    log10_cfu0_936 <- 6.39; label("Initial bacterial inoculum, GR936 (log10 CFU/mL)")                        # Table S7 GR936 LogCFU0 = 6.39 (CV 1.52%)
    log10_cfumax_936 <- 8.49; label("Maximum population size, GR936 (log10 CFU/mL)")                         # Table S7 GR936 LogCFUmax = 8.49 (CV 1.16%)
    mgt_s_936 <- 97.7; label("Mean generation time of the susceptible subpopulation, GR936 (min)")        # Table S7 GR936 MGT PMB-S = 97.7 (CV 12.1%)
    mgt_r_936 <- 34.9; label("Mean generation time of the resistant subpopulation, GR936 (min)")          # Table S7 GR936 MGT PMB-R = 34.9 (CV 8.69%)
    logmf_r_936 <- -6.80; label("Log10 mutant frequency of the resistant subpopulation at baseline, GR936 (unitless)")  # Table S7 GR936 log10 MF PMB-R = -6.80 (CV 1.56%)
    kslope_s_936 <- 5.48; label("PMB kill slope on the susceptible subpopulation, GR936 (1/h)")      # Table S7 GR936 Kslope,PMB,S = 5.48 (CV 8.35%)
    kslope_r_936 <- 0.13; label("PMB kill slope on the resistant subpopulation, GR936 (1/h)")        # Table S7 GR936 Kslope,PMB,R = 0.13 (CV 6.78%)
    hill_936 <- 0.68; label("Hill coefficient of the PMB kill function, GR936 (unitless)")                # Table S7 GR936 Hill coefficient = 0.68 (CV 5.58%)
    addSd_936 <- 0.32; label("Additive residual SD on log10 bacterial count, GR936 (log10 CFU/mL)")       # Table S7 GR936 additive residual variability = 0.32 (CV 17.8%)

    # ---- Strain GR1010 (Table S7) ----------------------------------------
    log10_cfu0_1010 <- 6.69; label("Initial bacterial inoculum, GR1010 (log10 CFU/mL)")                      # Table S7 GR1010 LogCFU0 = 6.69 (CV 5.09%)
    log10_cfumax_1010 <- 8.34; label("Maximum population size, GR1010 (log10 CFU/mL)")                       # Table S7 GR1010 LogCFUmax = 8.34 (CV 2.26%)
    mgt_s_1010 <- 52.8; label("Mean generation time of the susceptible subpopulation, GR1010 (min)")      # Table S7 GR1010 MGT PMB-S = 52.8 (CV 7.53%)
    mgt_r_1010 <- 38.3; label("Mean generation time of the resistant subpopulation, GR1010 (min)")        # Table S7 GR1010 MGT PMB-R = 38.3 (CV 10.3%)
    logmf_r_1010 <- -2.38; label("Log10 mutant frequency of the resistant subpopulation at baseline, GR1010 (unitless)")  # Table S7 GR1010 log10 MF PMB-R = -2.38 (CV 4.79%)
    kslope_s_1010 <- 9.93; label("PMB kill slope on the susceptible subpopulation, GR1010 (1/h)")     # Table S7 GR1010 Kslope,PMB,S = 9.93 (CV 16.9%)
    kslope_r_1010 <- 0.47; label("PMB kill slope on the resistant subpopulation, GR1010 (1/h)")       # Table S7 GR1010 Kslope,PMB,R = 0.47 (CV 6.01%)
    hill_1010 <- 0.71; label("Hill coefficient of the PMB kill function, GR1010 (unitless)")              # Table S7 GR1010 Hill coefficient = 0.71 (CV 5.29%)
    addSd_1010 <- 0.24; label("Additive residual SD on log10 bacterial count, GR1010 (log10 CFU/mL)")     # Table S7 GR1010 additive residual variability = 0.24 (CV 19.2%)
  })

  model({
    # ---- 1. Select the strain-specific parameter set (BACT) ---------------
    if (BACT == 1010) {
      logcfu0 <- log10_cfu0_1010
      logcfumax <- log10_cfumax_1010
      mgt_s <- mgt_s_1010
      mgt_r <- mgt_r_1010
      logmf_r <- logmf_r_1010
      kslope_s <- kslope_s_1010
      kslope_r <- kslope_r_1010
      hill <- hill_1010
      addSd <- addSd_1010
    } else {
      logcfu0 <- log10_cfu0_936
      logcfumax <- log10_cfumax_936
      mgt_s <- mgt_s_936
      mgt_r <- mgt_r_936
      logmf_r <- logmf_r_936
      kslope_s <- kslope_s_936
      kslope_r <- kslope_r_936
      hill <- hill_936
      addSd <- addSd_936
    }

    k21 <- exp(lk21)
    cfu0 <- 10^logcfu0
    cfumax <- 10^logcfumax
    mf_r <- 10^logmf_r

    # ---- 2. Growth transition rate constants (1/h) ------------------------
    # The paper reports the mean generation time (doubling time) per
    # subpopulation. In the two-state life cycle with a fast k21, the net
    # growth rate reproduces the doubling time when the slow transition
    # k12 = ln(2) / MGT. MGT is tabulated in minutes, so convert to 1/h.
    # (Reconstruction: the paper reports MGT, not k12; the exact definition is
    # in the cited life-cycle paper, Mahadevan 2025. See the vignette Errata.)
    k12_s <- log(2) * 60 / mgt_s
    k12_r <- log(2) * 60 / mgt_r

    # ---- 3. Logistic replication factor and drug kill ---------------------
    cfu_tot <- bact_s1 + bact_s2 + bact_r1 + bact_r2
    rep <- 2 * (1 - cfu_tot / (cfumax + cfu_tot))

    conc <- fu * pmb
    kill_s <- kslope_s * conc^hill
    kill_r <- kslope_r * conc^hill

    # ---- 4. Static drug ---------------------------------------------------
    d/dt(pmb) <- 0

    # ---- 5. Two-state life cycle per subpopulation (Eqs. 5-6) -------------
    # State 1 receives the doubled flux REP*k21 from state 2 and loses k12 to
    # state 2; state 2 receives k12 from state 1 and loses k21. PMB kills both
    # states of each subpopulation.
    d/dt(bact_s1) <- rep * k21 * bact_s2 - k12_s * bact_s1 - kill_s * bact_s1
    d/dt(bact_s2) <- -k21 * bact_s2 + k12_s * bact_s1 - kill_s * bact_s2
    d/dt(bact_r1) <- rep * k21 * bact_r2 - k12_r * bact_r1 - kill_r * bact_r1
    d/dt(bact_r2) <- -k21 * bact_r2 + k12_r * bact_r1 - kill_r * bact_r2

    # ---- 6. Initial conditions (Eqs. 5-6) ---------------------------------
    # All bacteria start in state 1, split between the susceptible main
    # population and the resistant mutant fraction; state 2 starts empty.
    bact_s1(0) <- cfu0 * (1 - mf_r)
    bact_r1(0) <- cfu0 * mf_r

    # ---- 7. Observation ---------------------------------------------------
    log_cfu <- log10(cfu_tot + 1e-6)
    log_cfu ~ add(addSd)
  })
}
