Stenfeldt_2026_fmdv_cattle <- function() {
  description <- paste(
    "Veterinary (cattle). Within-host foot-and-mouth disease virus (FMDV)",
    "kinetic model for the nasal and serum viral-load trajectories of an",
    "individual bovine host, the agent-level sub-model of the three-scale",
    "agent-based model Stenfeldt 2026 used to simulate incubation-phase",
    "(preclinical) FMDV transmission in cattle. Two ODE states carry the",
    "log10 FMDV RNA load in nasal secretion and in serum; each grows",
    "logistically toward its own carrying capacity against a first-order",
    "immune-clearance loss, with the growth-rate constant held at its",
    "typical value until a matrix-specific inflection time, waning",
    "exponentially thereafter, and switched off entirely once viral growth",
    "ceases. The viral load at the moment of infection is the exposure dose",
    "scaled by a Hill-type dose-efficiency sigmoid of the infecting animal's",
    "nasal load relative to its carrying capacity, which is what makes the",
    "incubation period dose-dependent. Infectiousness and clinical onset are",
    "returned as indicator outputs by comparing the two states against their",
    "per-animal thresholds, so latent, preclinical-infectious and incubation",
    "phase durations can be read off a solve. Between-animal variability is",
    "the per-agent parameter draw of the published simulation code. This is",
    "the within-host layer only: the room-to-room, within-herd and",
    "between-farm agent interaction layers of the paper are discrete",
    "stochastic contact processes and are not expressible as ODEs. The",
    "per-hour process-noise term of the published equation is likewise not",
    "encoded; the ODEs are its deterministic skeleton.",
    sep = " "
  )

  reference <- paste(
    "Stenfeldt C, Humphreys JM, Arzt J. (2026).",
    "Incubation phase transmission of foot-and-mouth disease virus in",
    "cattle: experimental evidence and simulated impacts.",
    "Sci Rep 16:4023. doi:10.1038/s41598-025-34132-x.",
    "Structural detail and all parameter values are taken from the authors'",
    "published simulation code, which the paper names as the implementation",
    "of record: the challengeABM R package",
    "(https://github.com/geoepi/challengeABM, functions",
    "update_agent_virus_dynamics(), infect_agent() and",
    "check_and_transmit_infection(), and ODD_Decription.md section 7) and",
    "the calibrated configuration file config/base_config_fmdv.yaml of the",
    "accompanying analysis repository",
    "(https://github.com/geoepi/fmdv-preclinical, archived at",
    "https://doi.org/10.17605/OSF.IO/P6XKE).",
    sep = " "
  )

  vignette <- "Stenfeldt_2026_fmdv_cattle"

  # The two states are the log10 FMDV RNA load in a named matrix. The
  # register carries the unqualified `log10_viral_load`; a model with one
  # trajectory per matrix needs a matrix-suffixed pair.
  paper_specific_compartments <- c(
    "log10_viral_load_nasal",
    "log10_viral_load_serum"
  )

  # Mechanism parameters of this paper's within-host sub-model: the
  # piecewise growth-waning trio, the two clinical and one infectiousness
  # threshold, and the four parameters of the dose-efficiency sigmoid.
  paper_specific_parameters <- c(
    "tinflect_nasal",
    "tinflect_serum_offset",
    "ltwane",
    "tcease",
    "thresh_infectious_nasal",
    "thresh_clinical_nasal",
    "thresh_clinical_serum",
    "doseeff_max",
    "doseeff_lambda",
    "doseeff_ratio_ref",
    "doseeff_at_ratio_ref"
  )

  units <- list(
    time = "day",
    dosing = "no dosing events; the exposure dose enters as the covariate DOSE_FMDV_LOG10CPML and sets the initial condition of both states",
    concentration = "log10 FMDV RNA copies/mL"
  )

  covariateData <- list(
    DOSE_FMDV_LOG10CPML = list(
      description = paste(
        "FMDV exposure dose: the nasal FMDV RNA load of the infecting",
        "animal(s) at the moment of transmission. In the published",
        "simulation this is the mean nasal load across the transmitting",
        "agents sharing the room or herd, and it serves both as the dose D",
        "and, divided by the carrying capacity, as the driver of the",
        "dose-efficiency sigmoid."
      ),
      units = "log10 copies/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Only values at or above the infectiousness threshold",
        "(6.1 log10 copies/mL) occur in the published simulation, because",
        "an agent below it does not transmit; the carrying capacity",
        "(10 log10 copies/mL) is the upper bound."
      ),
      source_name = "dose"
    )
  )

  compartmentData <- list(
    log10_viral_load_nasal = list(
      analyte = "foot-and-mouth disease virus RNA",
      units = "log10 copies/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    log10_viral_load_serum = list(
      analyte = "foot-and-mouth disease virus RNA",
      units = "log10 copies/mL",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "cattle (Holstein heifers, approximately 400 lb)",
    n_subjects = 18L,
    n_studies = 1L,
    age_range = "Not reported.",
    weight_range = "Approximately 400 lb (about 180 kg) at procurement.",
    sex_female_pct = 100,
    race_ethnicity = "Not applicable.",
    disease_state = paste(
      "Experimental foot-and-mouth disease. Two donor heifers were infected",
      "with FMDV strain A24 Cruzeiro by intra-nasopharyngeal deposition of",
      "10^6 TCID50 at hour 0 and were then moved at 24 h intervals through",
      "four isolation rooms holding four naive contact heifers each, so",
      "each contact group was exposed for 24 h at a different stage of the",
      "donors' infection."
    ),
    dose_range = paste(
      "Donors: 10^6 TCID50 intra-nasopharyngeal inoculum. Contacts: natural",
      "aerosol and contact exposure over 24 h; the effective dose is the",
      "donors' nasal viral load during that window."
    ),
    regions = "United States (BSL3-Ag facility, Plum Island Animal Disease Center, New York).",
    notes = paste(
      "Methods, 'Virus and animals' and 'Study design'. Nasal swabs and",
      "serum were collected at 24 h intervals and assayed for FMDV RNA by",
      "RT-qPCR, and clinical signs were scored daily. The within-host",
      "parameters were calibrated by minimising the sum of squared",
      "differences between simulated and observed viral-load trajectories",
      "for these 18 animals (Methods, 'Model calibration and simulation",
      "design'); the per-animal standard deviations encoded here as IIV are",
      "the draw distributions of the published configuration file, not",
      "estimation standard errors."
    )
  )

  ini({
    # =========================================================================
    # Logistic growth of the viral load in each matrix. The published
    # configuration reports the growth rates per day; infect_agent() divides
    # the draw by 24 because the simulation steps in hours.
    # =========================================================================
    kgrow_nasal <- 3.1
    label("Nasal FMDV growth-rate constant (1/day)") # base_config_fmdv.yaml growth_rate_nasal_mean
    kgrow_serum <- 2.6
    label("Serum FMDV growth-rate constant (1/day)") # base_config_fmdv.yaml growth_rate_serum_mean
    popmax_nasal <- 10
    label("Nasal FMDV carrying capacity (log10 copies/mL)") # base_config_fmdv.yaml nasal_ccap_mean
    popmax_serum <- 9
    label("Serum FMDV carrying capacity (log10 copies/mL)") # base_config_fmdv.yaml serum_ccap_mean

    # Immune clearance: one draw per animal, shared by both matrices
    # (update_agent_virus_dynamics() sets dynamic_clearance_nasal and
    # dynamic_clearance_serum to the same clearance_rate). Log-parameterised
    # because infect_agent() draws it from a log-normal.
    lkdeath <- log(0.6)
    label("Immune clearance rate of FMDV (1/day)") # base_config_fmdv.yaml clearance_rate_mean

    # =========================================================================
    # Piecewise waning of the growth-rate constant. The constant holds until
    # the matrix-specific inflection time, then decays exponentially with a
    # time constant of exp(ltwane) days, and is switched off once growth
    # ceases.
    # =========================================================================
    tinflect_nasal <- 5.6
    label("Time from infection to the nasal growth inflection (day)") # base_config_fmdv.yaml inflection_point_mean
    tinflect_serum_offset <- fixed(2)
    label("Serum growth inflection advance relative to nasal (day)") # challengeABM infect_agent(): serum inflection fixed 48 h earlier
    ltwane <- log(1.1)
    label("Time constant of the post-inflection growth-rate decay (day)") # base_config_fmdv.yaml exponential_factor_mean
    tcease <- 5
    label("Time from infection at which viral growth ceases (day)") # base_config_fmdv.yaml growth_cease_mean = 120 h

    # =========================================================================
    # Per-animal thresholds. An animal becomes infectious once its nasal load
    # reaches thresh_infectious_nasal, and shows clinical signs once the
    # nasal AND serum loads both reach their clinical thresholds
    # (simulate_room_to_room(), score update).
    # =========================================================================
    thresh_infectious_nasal <- 6.1
    label("Nasal load at which the animal becomes infectious (log10 copies/mL)") # base_config_fmdv.yaml infect_threshold_mean
    thresh_clinical_nasal <- 7.8
    label("Nasal load required for clinical signs (log10 copies/mL)") # base_config_fmdv.yaml nasal_threshold_mean
    thresh_clinical_serum <- 6.7
    label("Serum load required for clinical signs (log10 copies/mL)") # base_config_fmdv.yaml serum_threshold_mean

    # =========================================================================
    # Dose-efficiency sigmoid (paper Eq. 2 and ODD section 7 submodel 2).
    # doseeff_ratio_ref and doseeff_at_ratio_ref are the calibration anchors
    # the authors chose, not fitted quantities: the adjusted threshold is
    # solved so that the sigmoid returns doseeff_at_ratio_ref exactly at
    # doseeff_ratio_ref.
    # =========================================================================
    doseeff_max <- 0.4
    label("Maximum dose efficiency Emax (fraction)") # base_config_fmdv.yaml dose_max_efficiency
    doseeff_lambda <- 10
    label("Dose-response steepness lambda (unitless)") # base_config_fmdv.yaml dose_scaling_factor
    doseeff_ratio_ref <- fixed(0.8)
    label("Viral-load ratio at which the dose efficiency is anchored (fraction)") # base_config_fmdv.yaml dose_threshold
    doseeff_at_ratio_ref <- fixed(0.15)
    label("Dose efficiency at the anchor ratio (fraction)") # base_config_fmdv.yaml dose_efficiency_at_threshold

    # =========================================================================
    # Between-animal variability. infect_agent() and initialize_abm_agents()
    # draw one value per animal from the mean/SD pairs of the configuration
    # file; the SDs below are those draw SDs, so the etas are additive on the
    # natural scale where the source draws from a normal (rnorm) and additive
    # on the log scale where it draws from a log-normal (rlnorm). None of
    # these are estimation standard errors.
    # =========================================================================
    etakgrow_nasal ~ 0.04 # growth_rate_nasal_sd = 0.2, rnorm
    etakgrow_serum ~ 0.04 # growth_rate_serum_sd = 0.2, rnorm
    etalkdeath ~ 0.04 # clearance_rate_sd = 0.2, rlnorm sdlog
    etapopmax_nasal ~ 0.04 # nasal_ccap_sd = 0.2, rnorm
    etapopmax_serum ~ 0.04 # serum_ccap_sd = 0.2, rnorm
    etatinflect_nasal ~ 0.04 # inflection_point_sd = 0.2 day, rnorm
    etaltwane ~ 0.04 # exponential_factor_sd = 0.2, rlnorm sdlog
    etatcease ~ 0.00694444 # growth_cease_sd = 2 h = 1/12 day, rnorm
    etathresh_infectious_nasal ~ 0.04 # infect_threshold_sd = 0.2, rnorm
    etathresh_clinical_nasal ~ 0.04 # nasal_threshold_sd = 0.2, rnorm
    etathresh_clinical_serum ~ 0.04 # serum_threshold_sd = 0.2, rnorm
  })

  model({
    # =========================================================================
    # 1. Individual parameters. Additive etas reproduce the rnorm draws of
    # initialize_abm_agents() / infect_agent(); exponentiated etas reproduce
    # its rlnorm draws.
    # =========================================================================
    rNasal <- kgrow_nasal + etakgrow_nasal
    rSerum <- kgrow_serum + etakgrow_serum
    capNasal <- popmax_nasal + etapopmax_nasal
    capSerum <- popmax_serum + etapopmax_serum
    kdeath <- exp(lkdeath + etalkdeath)
    twane <- exp(ltwane + etaltwane)
    tInflNasal <- tinflect_nasal + etatinflect_nasal
    tInflSerum <- tInflNasal - tinflect_serum_offset
    tCease <- tcease + etatcease
    threshInfNasal <- thresh_infectious_nasal + etathresh_infectious_nasal
    threshClinNasal <- thresh_clinical_nasal + etathresh_clinical_nasal
    threshClinSerum <- thresh_clinical_serum + etathresh_clinical_serum

    # =========================================================================
    # 2. Dose-efficiency sigmoid and the viral load at infection
    # (paper Eq. 2 and Eq. 3; challengeABM check_and_transmit_infection()).
    #   ratioAdj = theta + log(Emax / E_theta - 1) / lambda
    #   doseEff  = Emax / (1 + exp(-lambda * (D / K - ratioAdj)))
    #   V(0)     = doseEff * D,   the same value for both matrices
    # D is the infecting animal's nasal load; the ratio is taken against the
    # nasal carrying capacity, which is the infecting animal's in the source
    # and this animal's here (the draws share one distribution).
    # =========================================================================
    ratioAdj <- doseeff_ratio_ref + log(doseeff_max / doseeff_at_ratio_ref - 1) / doseeff_lambda
    doseEff <- doseeff_max / (1 + exp(-doseeff_lambda * (DOSE_FMDV_LOG10CPML / capNasal - ratioAdj)))
    v0 <- doseEff * DOSE_FMDV_LOG10CPML

    # =========================================================================
    # 3. Effective growth-rate constants. Held at the typical value until the
    # inflection time, decaying exponentially after it, and zero once growth
    # has ceased (update_agent_virus_dynamics()). Time is measured from
    # infection, so t = 0 is the moment of exposure.
    # =========================================================================
    rEffNasal <- ifelse(
      t > tCease, 0,
      ifelse(t <= tInflNasal, rNasal, rNasal * exp(-(t - tInflNasal) / twane))
    )
    rEffSerum <- ifelse(
      t > tCease, 0,
      ifelse(t <= tInflSerum, rSerum, rSerum * exp(-(t - tInflSerum) / twane))
    )

    # =========================================================================
    # 4. Within-host ODEs (paper Eq. 1, ODD section 7 submodel 1):
    #   dV/dt = r * V * (1 - V / K) - c * V   (+ a process-noise term that is
    #   not encoded here; see the vignette).
    # =========================================================================
    d/dt(log10_viral_load_nasal) <-
      rEffNasal * log10_viral_load_nasal * (1 - log10_viral_load_nasal / capNasal) -
      kdeath * log10_viral_load_nasal
    d/dt(log10_viral_load_serum) <-
      rEffSerum * log10_viral_load_serum * (1 - log10_viral_load_serum / capSerum) -
      kdeath * log10_viral_load_serum

    # =========================================================================
    # 5. Initial conditions: both matrices start at the effective dose
    # (infect_agent() sets virus_serum to virus_nasal at infection).
    # =========================================================================
    log10_viral_load_nasal(0) <- v0
    log10_viral_load_serum(0) <- v0

    # =========================================================================
    # 6. Status outputs. isInfectious is 1 once the nasal load has reached the
    # infectiousness threshold; isClinical is 1 once BOTH loads have reached
    # their clinical thresholds. No residual error is defined: the published
    # model carries process noise inside the difference equation rather than
    # an observation-error model, and process noise is not expressible here.
    # =========================================================================
    isInfectious <- (log10_viral_load_nasal >= threshInfNasal)
    isClinical <- (log10_viral_load_nasal >= threshClinNasal) *
      (log10_viral_load_serum >= threshClinSerum)
  })
}
