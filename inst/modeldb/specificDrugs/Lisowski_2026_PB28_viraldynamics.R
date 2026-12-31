Lisowski_2026_PB28_viraldynamics <- function() {
  description <- paste(
    "QSP. In vitro (A549-ACE2 cells). Stage-structured SARS-CoV-2 viral",
    "dynamics model of infection in A549-ACE2 cells with a Hill-type",
    "inhibition of virus production by the sigma-1 receptor antagonist",
    "PB28 (Lisowski 2026), adapted from Bernhauerova et al. 2021. A",
    "proportion of susceptible cells (target, initial value 1) is infected",
    "by free virus at rate constant beta; infected cells pass through a",
    "4-stage latent (eclipse) chain lat1-lat4 of mean duration tauL before",
    "becoming virus-producing infectious cells (infected, mean duration",
    "tauI); infectious cells release virus at rate p. PB28 reduces virus",
    "release by the factor (1 - eff), with eff a Hill function of the",
    "static applied PB28 concentration CONC_PB28_UM (emax fixed to 1). A",
    "one-time medium wash ~1 h after infection removes residual inoculum,",
    "modelled as a narrow Gaussian loss term omega(t) on virus (omega0",
    "estimated; timing omega_t = 1 h and width omega_d = 0.05 h fixed). The",
    "initial viral inoculum V0 is supplied as a bolus into the virus",
    "compartment (8,000 PFUe/mL for 96-well end-point infections; 16,000",
    "PFUe/mL for 6-well time-resolved infections). Deterministic",
    "typical-value model (no between-subject variability, no residual",
    "error), reproducing the joint maximum-likelihood fit to end-point and",
    "time-resolved infection data (Table 2). The static end-point",
    "concentration-response of viral load is modellib(",
    "'Lisowski_2026_PB28_inhibition') and the cell-viability",
    "concentration-response is modellib('Lisowski_2026_PB28_viability')."
  )
  reference <- paste(
    "Lisowski B, Bernhauerova V, et al. In Vitro Analysis and Dynamic",
    "Modeling of SARS-CoV-2 Infection Inhibition by Sigma-1 Receptor",
    "Antagonist PB28. Bull Math Biol. 2026. doi:10.1007/s11538-026-01642-2;",
    "PMID 42176142; PMCID PMC13198474.",
    "Viral dynamics ODEs are Equations (1)-(5), the PB28 inhibition Hill",
    "function is Equation (6), the wash term is Equation (7); parameter",
    "values are the joint 'End-point & time-resolved' maximum-likelihood",
    "column of Table 2. Authors' Python/MCMC code:",
    "https://github.com/VBernhauer/PB28-inhibition-SARS-CoV-2-model--Supplementary-Code."
  )
  vignette <- "Lisowski_2026_PB28"
  units <- list(
    time = "h",
    dosing = "PFUe/mL (initial viral inoculum bolus into the virus compartment)",
    concentration = "PFUe/mL (virus); CONC_PB28_UM is the static applied PB28 concentration in uM"
  )

  # Initial viral inoculum is given as a bolus into the virus compartment.
  dosing <- "virus"

  covariateData <- list(
    CONC_PB28_UM = list(
      description = paste(
        "Static (time-invariant) PB28 concentration applied to the",
        "A549-ACE2 culture medium (uM). Drives the Hill inhibition of",
        "virus release; set to 0 for the untreated control."
      ),
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "End-point (96-well) infections tested 0, 0.01, 0.1, 0.2, 0.5, 2",
        "and 10 uM; time-resolved (6-well) infections tested 0, 0.5 and 5",
        "uM (Materials and Methods)."
      ),
      source_name = "C"
    )
  )

  paper_specific_parameters <- c("larea_kwash", "n_transit_eclipse", "sd_time_wash", "time_wash")

  compartmentData <- list(
    target = list(
      analyte = "susceptible (uninfected) A549-ACE2 cells, proportion of the initial count",
      units = "proportion",
      specimen = "not applicable",
      verified = TRUE
    ),
    lat1 = list(
      analyte = "latent (eclipse) infected cells, stage 1",
      units = "proportion",
      specimen = "not applicable",
      verified = TRUE
    ),
    lat2 = list(
      analyte = "latent (eclipse) infected cells, stage 2",
      units = "proportion",
      specimen = "not applicable",
      verified = TRUE
    ),
    lat3 = list(
      analyte = "latent (eclipse) infected cells, stage 3",
      units = "proportion",
      specimen = "not applicable",
      verified = TRUE
    ),
    lat4 = list(
      analyte = "latent (eclipse) infected cells, stage 4",
      units = "proportion",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected = list(
      analyte = "virus-producing infectious A549-ACE2 cells, proportion of the initial count",
      units = "proportion",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(
      analyte = "free SARS-CoV-2 virus",
      units = "PFUe/mL",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (A549-ACE2 cells)",
    n_subjects = NA_integer_,
    disease_state = "n/a (in-vitro SARS-CoV-2 infection assay)",
    dose_range = "PB28 0-10 uM; MOI 0.1 PFU/cell",
    notes = paste(
      "A549 cells stably expressing ACE2, infected with SARS-CoV-2",
      "(BetaCoV/France/IDF0372/2020) at MOI 0.1 PFU/cell. End-point",
      "infections in 96-well plates (viral load at 73 h; V0 = 8,000",
      "PFUe/mL); time-resolved infections in 6-well plates (viral load at",
      "17, 25, 49, 73, 97 h; V0 = 16,000 PFUe/mL). Viral load by RT-qPCR",
      "(N gene), expressed as plaque-forming-unit equivalents per mL. Fit",
      "with the emcee MCMC sampler; parameters are the joint maximum-",
      "likelihood estimates (Table 2, End-point & time-resolved column)."
    )
  )

  ini({
    # -------------------------------------------------------------------
    # SARS-CoV-2 viral dynamics (Equations 1-5), joint maximum-likelihood
    # fit to end-point and time-resolved data (Table 2, 'End-point &
    # time-resolved' column). Deterministic typical-value model: no IIV
    # and no residual error (the authors' sigma is a per-concentration SD
    # of the data, not a tabulated model parameter).
    # -------------------------------------------------------------------
    lkinfect <- log(2.85e-7)
    label("Infection rate constant beta (mL/(PFUe*h))") # Table 2 beta = 2.85e-7 (joint); 95% CI [1.49, 7.96]e-7
    lmtt_eclipse <- log(11.96)
    label("Mean duration of the latent (eclipse) phase tauL (h)") # Table 2 tauL = 11.96 (joint); 95% CI [1.94, 16.77]
    lmtt_infected <- log(4.50)
    label("Mean duration of the infectious phase tauI (h)") # Table 2 tauI = 4.50 (joint); 95% CI [1.12, 85.51]
    n_transit_eclipse <- fixed(4)
    label("Number of latent-phase compartments nL (unitless)") # Table 2 nL = 4 (joint; discrete, 95% CI [2, 48])
    lprod_virus <- log(3.09e5)
    label("Virus production rate constant p (PFUe/(h*mL))") # Table 2 p = 3.09e5 (joint); 95% CI [0.38, 11.77]e5
    larea_kwash <- log(0.62)
    label("Washing rate constant omega0 (unitless)") # Table 2 omega0 = 0.62 (joint); 95% CI [0.41, 0.86]
    time_wash <- fixed(1)
    label("Timing of the one-time medium wash omega_t (h)") # Methods: omega_t = 1 h (fixed, as in Bernhauerova 2021)
    sd_time_wash <- fixed(0.05)
    label("Standard deviation (width) of the wash omega_d (h)") # Methods: omega_d = 0.05 h (fixed; ~3 min wash)

    # -------------------------------------------------------------------
    # PB28 inhibition of virus production (Equation 6). emax fixed to 1
    # (complete inhibition at high concentration; Table 2).
    # -------------------------------------------------------------------
    emax <- fixed(1)
    label("Maximum PB28 inhibition efficacy emax (unitless)") # Table 2 emax = 1 (fixed)
    lic50 <- log(0.257)
    label("PB28 half-maximum inhibition constant IC50,eps (uM)") # Table 2 IC50,eps = 0.257 (joint); 95% CI [0.186, 0.401]
    hill <- 0.86
    label("Hill coefficient of PB28 inhibition N_eps (unitless)") # Table 2 N_eps = 0.86 (joint); 95% CI [0.72, 1.09]
  })

  model({
    kinfect <- exp(lkinfect)
    tauL <- exp(lmtt_eclipse)
    tauI <- exp(lmtt_infected)
    prod_virus <- exp(lprod_virus)
    area_kwash <- exp(larea_kwash)
    ic50 <- exp(lic50)

    # PB28 inhibition efficacy (Equation 6); CONC_PB28_UM is the static
    # applied PB28 concentration (0 for the untreated control).
    pb28 <- CONC_PB28_UM
    eff <- emax * pb28^hill / (ic50^hill + pb28^hill)

    # One-time medium wash ~1 h after infection (Equation 7): a narrow
    # Gaussian first-order loss on free virus.
    wash <- area_kwash / sqrt(2 * pi * sd_time_wash^2) *
      exp(-(time - time_wash)^2 / (2 * sd_time_wash^2))

    # Latent-chain progression rate (nL stages of mean total duration tauL).
    ktr <- n_transit_eclipse / tauL

    # Equations 1-5. The 4-stage latent chain lat1-lat4 is written out
    # because nL = 4 for the joint fit.
    d/dt(target) <- -kinfect * virus * target
    d/dt(lat1) <- kinfect * virus * target - ktr * lat1
    d/dt(lat2) <- ktr * (lat1 - lat2)
    d/dt(lat3) <- ktr * (lat2 - lat3)
    d/dt(lat4) <- ktr * (lat3 - lat4)
    d/dt(infected) <- ktr * lat4 - infected / tauI
    d/dt(virus) <- (1 - eff) * prod_virus * infected - wash * virus

    # Susceptible cells start at proportion 1; the latent/infected states
    # start at 0 (rxode2 default) and virus starts from the inoculum bolus.
    target(0) <- 1

    # Viral load as plotted by the paper (log10 scale).
    log10_viral_load <- log10(virus + 1)
  })
}
