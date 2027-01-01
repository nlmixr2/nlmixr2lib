Kroemer_2022_ceftazidime_fosfomycin_tkc <- function() {
  description <- "In vitro (Escherichia coli, clinical isolate carrying CTX-M-15 + OXA-48). Semi-mechanistic PK/PD model of static time-kill experiments for ceftazidime/avibactam (avibactam held constant at 4 mg/L) and fosfomycin: a susceptible and a reduced-susceptibility bacterial subpopulation under a shared capacity limit, with sigmoidal Emax (ceftazidime on both subpopulations, fosfomycin on the resistant subpopulation) or power-model (fosfomycin on the susceptible subpopulation) mono-drug kill, and a single general pharmacodynamic interaction (GPDI) term by which ceftazidime, as perpetrator, lowers the fosfomycin EC50 on the resistant subpopulation. Drug concentrations are static covariates (no dosing events). This PAGE 2022 abstract model is an earlier, smaller model than the later Kroemer_2024_ceftazidime_avibactam_fosfomycin_tkc / Kroemer_2024_ceftazidime_avibactam_fosfomycin_hfim: here avibactam is fixed (not an estimated drug effect) and the only interaction is ceftazidime shifting the fosfomycin EC50, whereas the 2024 models estimate separate avibactam effects and avibactam-on-ceftazidime interactions and add a hollow-fiber part."
  reference <- "Kroemer N, Decousser JW, Nordmann P, Wicha SG. A general pharmacodynamic interaction modelling approach to assess semi-mechanistic synergy of ceftazidime/avibactam and fosfomycin in time kill experiments. PAGE 30 (2022) Abstr 10127 [www.page-meeting.org/?abstract=10127]. Structural equations: poster Methods, Eqs 1-3. Parameter estimates: poster Table 1 (with 95% confidence intervals)."
  vignette <- "Kroemer_2022_ceftazidime_fosfomycin"
  units <- list(time = "h", dosing = "mg/L", concentration = "mg/L")

  # Bacterial subpopulations of the static time-kill model (poster Fig. 2).
  # Neither maps onto a canonical PK compartment name. Names shared with the
  # sibling Kroemer_2024 models so the two line up.
  paper_specific_compartments <- c("bact_susceptible", "bact_resistant")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed from the model description;
  # units derived from the units block. verified = FALSE means NOT checked
  # against the source.
  compartmentData <- list(
    bact_susceptible = list(
      analyte = "Escherichia coli (susceptible subpopulation)",
      units = NA_character_,
      specimen = "bile",
      verified = FALSE
    ),
    bact_resistant = list(
      analyte = "Escherichia coli (reduced-susceptibility subpopulation)",
      units = NA_character_,
      specimen = "bile",
      verified = FALSE
    )
  )

  covariateData <- list(
    CONC_CEFTAZIDIME_MGL = list(
      description = "Static (time-invariant) ceftazidime concentration in the time-kill tube. Drives the sigmoidal Emax kill of both bacterial subpopulations and, as perpetrator, the GPDI shift of the fosfomycin EC50 on the resistant subpopulation. Avibactam was held constant at 4 mg/L throughout, so the ceftazidime effect here is the effect of ceftazidime/avibactam (the abstract's CZA).",
      units = "mg/L",
      type = "continuous",
      notes = "Held constant for the 30-h experiment; the static model has no PK component. Reference: n/a -- 0 mg/L is the drug-free growth control.",
      source_name = "CAZ"
    ),
    CONC_FOSFOMYCIN_MGL = list(
      description = "Static (time-invariant) fosfomycin concentration in the time-kill tube. Drives a power-model kill of the susceptible subpopulation and a sigmoidal Emax kill (with a ceftazidime-shifted EC50) of the resistant subpopulation.",
      units = "mg/L",
      type = "continuous",
      notes = "Held constant for the 30-h experiment. Reference: n/a -- 0 mg/L is the drug-free growth control.",
      source_name = "FOS"
    )
  )

  population <- list(
    species = "in vitro (Escherichia coli, single clinical isolate)",
    n_subjects = 1L,
    n_studies = 1L,
    disease_state = "Clinical E. coli strain expressing genes coding for CTX-M-15 (extended-spectrum beta-lactamase) and OXA-48 (carbapenemase).",
    model_system = "Static time-kill experiments over 30 h against ceftazidime (with avibactam held at 4 mg/L) and fosfomycin, alone and in combination. Developed in NONMEM 7.5.0; parameter uncertainty from the SIR routine in PsN 5.0.",
    initial_inoculum = "10^6.81 CFU/mL estimated for the susceptible subpopulation, 10^2.83 CFU/mL for the resistant subpopulation",
    dose_range = "Static concentrations of ceftazidime/avibactam and fosfomycin, alone and in combination; avibactam fixed at 4 mg/L.",
    notes = paste(
      "The PD model has two bacterial subpopulations: an (S) population susceptible to both drugs and an (R) population with reduced susceptibility to both.",
      "Mono-drug effects are sigmoidal Emax except fosfomycin on (S), which is a power (slope) model.",
      "The combined effect uses Bliss independence; the CAZ-FOS interaction is a single GPDI term with ceftazidime as perpetrator shifting the fosfomycin EC50 on (R).",
      "Inter-experimental variability is carried as exponential interindividual variability on the inoculum of the resistant subpopulation (36% CV).",
      "Later, larger sibling models fitted by the same group: Kroemer_2024_ceftazidime_avibactam_fosfomycin_tkc and Kroemer_2024_ceftazidime_avibactam_fosfomycin_hfim."
    )
  )

  ini({
    # --- Structural growth model (poster Table 1) ---
    # Inoculum and capacity are tabulated as log10(CFU/mL); growth rates in 1/h.
    # Names shared with Kroemer_2024_ceftazidime_avibactam_fosfomycin_tkc.
    log10_cfu0_s <- 6.81
    label("Inoculum of the susceptible subpopulation (log10 CFU/mL)") # Table 1: 6.81 [6.68-6.95]
    log10_cfu0_r <- 2.83
    label("Inoculum of the resistant subpopulation (log10 CFU/mL)") # Table 1: 2.83 [2.51-3.15]
    log10_cfumax <- 8.84
    label("Maximum bacterial capacity Bmax (log10 CFU/mL)") # Table 1: 8.84 [8.64-9.07]
    kgrow_susceptible <- 1.47
    label("Growth rate of the susceptible subpopulation (1/h)") # Table 1: 1.47 [1.11-1.94]
    kgrow_resistant <- 0.54
    label("Growth rate of the resistant subpopulation (1/h)") # Table 1: 0.54 [0.43-0.67]

    # --- Mono-drug PD, susceptible subpopulation (poster Table 1) ---
    # Ceftazidime uses the sigmoidal Emax form (Eq 1); fosfomycin uses the power form (Eq 2).
    emax_caz_s <- 3.37
    label("Emax of ceftazidime on the susceptible subpopulation (1/h)") # Table 1: 3.37 [2.72-4.23]
    ec50_caz_s <- 0.05
    label("EC50 of ceftazidime on the susceptible subpopulation (mg/L)") # Table 1: 0.05 [0.04-0.07]
    hill_caz_s <- 1.48
    label("Hill factor of ceftazidime on the susceptible subpopulation (unitless)") # Table 1: 1.48 [0.90-2.41]
    slope_fof_s <- 2.51
    label("Power-model slope of fosfomycin on the susceptible subpopulation (L/(mg*h))") # Table 1: 2.51 [2.17-2.93]
    hill_fof_s <- 0.32
    label("Power-model exponent of fosfomycin on the susceptible subpopulation (unitless)") # Table 1: 0.32 [0.28-0.37]

    # --- Mono-drug PD, resistant subpopulation (poster Table 1) ---
    emax_caz_r <- 0.74
    label("Emax of ceftazidime on the resistant subpopulation (1/h)") # Table 1: 0.74 [0.63-0.88]
    ec50_caz_r <- 0.08
    label("EC50 of ceftazidime on the resistant subpopulation (mg/L)") # Table 1: 0.08 [0.07-0.10]; abstract quotes 0.0852 ug/mL
    hill_caz_r <- 3.45
    label("Hill factor of ceftazidime on the resistant subpopulation (unitless)") # Table 1: 3.45 [2.26-5.18]
    emax_fof_r <- 0.71
    label("Emax of fosfomycin on the resistant subpopulation (1/h)") # Table 1: 0.71 [0.60-0.86]
    ec50_fof_r <- 5.07
    label("EC50 of fosfomycin on the resistant subpopulation (mg/L)") # Table 1: 5.07 [4.13-6.18]
    hill_fof_r <- 2.57
    label("Hill factor of fosfomycin on the resistant subpopulation (unitless)") # Table 1: 2.57 [1.76-3.96]

    # --- GPDI: ceftazidime shifts the fosfomycin EC50 on (R) (poster Table 1, Eq 3) ---
    # The poster tabulates INT and the interaction EC50 on the natural scale.
    # They are stored here on the log scale (INT = exp(theta) - 1; EC50int =
    # exp(theta)) to match the parameterisation of the sibling Kroemer_2024
    # models, which share these names.
    linteraction_caz_fof_r <- -2.207275
    label("Log-scale INT: maximum change of the fosfomycin EC50 on (R) mediated by ceftazidime; INT = exp(theta) - 1 (unitless)") # Table 1: maximum interaction shift INT = -0.89 [-0.91 to -0.86]; log(1 + -0.89) = log(0.11)
    lec50_interaction_caz_fof_r <- -6.812445
    label("Log EC50 of ceftazidime in the interaction on the fosfomycin EC50 on (R) (mg/L)") # Table 1: EC50 of the interaction = 0.0011 [0.0004-0.0015]; log(0.0011); abstract quotes 0.001 ug/mL
    hill_interaction_caz_fof_r <- 5.28
    label("Hill factor of ceftazidime in the interaction on the fosfomycin EC50 on (R) (unitless)") # Table 1: 5.28 [2.23-14.75]

    # --- Variability model (poster Table 1) ---
    # Exponential inter-experimental variability on the inoculum of (R), 36% CV.
    # omega^2 = log(CV^2 + 1).
    etalog10_cfu0_r ~ log(1 + 0.36^2) # Table 1: inter-experimental variability on the inoculum of (R) = 36 %CV [31-44]

    addSd <- 1.63
    label("Additive residual SD on the log10 bacterial count (log10 CFU/mL)") # Table 1: additive residual variability = 1.63 [1.55-1.77]
  })

  model({
    # ---- 0. Guard against log10() of a non-positive solver excursion ----
    eps <- 1e-30

    # ---- 1. Back-transform the log10 growth parameters to CFU/mL ----
    # Inter-experimental variability enters as an exponential coefficient of
    # variation on the tabulated log10 inoculum of (R). The abstract does not
    # state whether the exponential eta multiplies the log10-scale inoculum or
    # the linear CFU count; the log10-scale reading is used to match the sibling
    # Kroemer_2024 encoding (see the vignette Assumptions section).
    inoc_s <- 10^log10_cfu0_s # CFU/mL
    inoc_r <- 10^(log10_cfu0_r * exp(etalog10_cfu0_r)) # CFU/mL
    bmax <- 10^log10_cfumax # CFU/mL

    # ---- 2. GPDI term (poster Eq 3) ----
    #   Theta_GPDI = Theta * (1 + INT * C^H_INT / (EC50_INT^H_INT + C^H_INT))
    # Ceftazidime (perpetrator) shifts the fosfomycin EC50 on the resistant
    # subpopulation. INT and EC50_INT are stored on the log scale.
    interaction_caz_fof_r <- exp(linteraction_caz_fof_r) - 1
    ec50_interaction_caz_fof_r <- exp(lec50_interaction_caz_fof_r)
    ec50_fof_r_eff <- ec50_fof_r *
      (1 + interaction_caz_fof_r * CONC_CEFTAZIDIME_MGL^hill_interaction_caz_fof_r /
        (ec50_interaction_caz_fof_r^hill_interaction_caz_fof_r + CONC_CEFTAZIDIME_MGL^hill_interaction_caz_fof_r))

    # ---- 3. Mono-drug effects (poster Eq 1 sigmoidal Emax, Eq 2 power) ----
    e_caz_s <- emax_caz_s * CONC_CEFTAZIDIME_MGL^hill_caz_s /
      (ec50_caz_s^hill_caz_s + CONC_CEFTAZIDIME_MGL^hill_caz_s)
    e_fof_s <- slope_fof_s * CONC_FOSFOMYCIN_MGL^hill_fof_s

    e_caz_r <- emax_caz_r * CONC_CEFTAZIDIME_MGL^hill_caz_r /
      (ec50_caz_r^hill_caz_r + CONC_CEFTAZIDIME_MGL^hill_caz_r)
    e_fof_r <- emax_fof_r * CONC_FOSFOMYCIN_MGL^hill_fof_r /
      (ec50_fof_r_eff^hill_fof_r + CONC_FOSFOMYCIN_MGL^hill_fof_r)

    # ---- 4. Combined kill rates ----
    # The abstract and poster do not print the exact additive form of Bliss
    # independence on the kill rates; the two mono-drug kill rates are added on
    # each subpopulation (see the vignette Assumptions section).
    e_s <- e_caz_s + e_fof_s
    e_r <- e_caz_r + e_fof_r

    # ---- 5. Bacterial ODEs (logistic growth with a shared capacity, kill subtracted) ----
    d/dt(bact_susceptible) <-
      bact_susceptible * kgrow_susceptible *
      (1 - (bact_susceptible + bact_resistant) / bmax) -
      bact_susceptible * e_s
    d/dt(bact_resistant) <-
      bact_resistant * kgrow_resistant *
      (1 - (bact_susceptible + bact_resistant) / bmax) -
      bact_resistant * e_r

    bact_susceptible(0) <- inoc_s
    bact_resistant(0) <- inoc_r

    # ---- 6. Output: total viable count on the log10 scale ----
    log_cfu <- log10(bact_susceptible + bact_resistant + eps)
    log_cfu ~ add(addSd)
  })
}
