Jamieson_2025_legionella_withinhost <- function() {
  description <- paste0(
    "QSP. Deterministic within-host birth-death model of Legionnaires' ",
    "disease (Jamieson 2025, Eq. 2.1): extracellular Legionella in the lung ",
    "(bacteria_extracellular) are phagocytosed by alveolar macrophages at a ",
    "total rate kphag_survive + kphag_kill; the kphag_survive fraction ",
    "survives phagocytosis and converts the macrophage into an infected one ",
    "(infected), which ruptures at rate delta and releases burst_size ",
    "extracellular Legionella back into the lung. The macrophage pool is ",
    "assumed effectively infinite (order 1e9 alveolar macrophages), so both ",
    "phagocytosis terms are first-order in the extracellular count and the ",
    "system is linear. The inhaled dose is given into bacteria_extracellular ",
    "and multiplied by the deposition probability fdeposition, so the state ",
    "starts at the deposited dose. Symptom onset is taken to occur when the ",
    "extracellular count reaches thresh_illness, a surrogate for the ",
    "inflammation level; the closed-form crossing time is Eq. 2.3-2.4, ",
    "reported here as t_illness_pred alongside the integrated trajectory. ",
    "Mean rupture size burst_size comes from the companion intracellular ",
    "growth model modellib('Jamieson_2025_legionella_intracellular') ",
    "evaluated at the median rupture time 1 / delta. This is the mean-field ",
    "counterpart of the continuous-time Markov chain the authors simulated ",
    "with the Gillespie algorithm; it cannot clear an infection, so it ",
    "always reaches thresh_illness eventually. The dose-response and ",
    "time-dose-response summaries of that Markov chain are ",
    "modellib('Jamieson_2025_legionella_doseresponse') and ",
    "modellib('Jamieson_2025_legionella_timedoseresponse'). Fitted by ",
    "nonlinear least squares to animal data; no between-subject variability ",
    "and no residual error are reported."
  )

  reference <- paste(
    "Jamieson N, Charalambous C, Schultz DM, Hall I. (2025).",
    "A within-host birth-death and time-dose-response model for",
    "Legionnaires' disease. R Soc Open Sci 12(8):250226.",
    "doi:10.1098/rsos.250226. PMC12368862.",
    "Structural model: Eq. 2.1 (ODEs), Eq. 2.2 (closed-form solution),",
    "Eq. 2.3-2.4 (time to symptom onset); electronic supplementary",
    "material S1 Appendix 'System of Equations' for the derivation from",
    "the finite-macrophage nonlinear system.",
    "Parameter estimates: Table 3, at the full precision carried in the",
    "authors' deposited code (github.com/NyallJamieson/WH-paper,",
    "Zenodo doi:10.5281/zenodo.15528397).",
    sep = " "
  )

  vignette <- "Jamieson_2025_legionella"

  # The free extracellular bacterial pool has no canonical compartment; the
  # infected-macrophage state reuses the canonical `infected`.
  paper_specific_compartments <- c("bacteria_extracellular")
  paper_specific_parameters <- c(
    "burst_size",
    "fdeposition",
    "lburst_size",
    "lfdeposition",
    "lthresh_illness",
    "t_incub_lowdose",
    "thresh_illness"
  )

  dosing <- "bacteria_extracellular"

  units <- list(
    time = "h",
    dosing = "bacteria (number of Legionella inhaled)",
    concentration = "bacteria (both states are counts of organisms, not concentrations)"
  )

  compartmentData <- list(
    bacteria_extracellular = list(
      analyte = "Legionella pneumophila, extracellular (free in the alveolar region of the lung)",
      units = "bacteria",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "alveolar macrophages harbouring replicating intracellular Legionella pneumophila",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human (parameterised from mouse, guinea-pig and human-cell-line data)",
    n_subjects = NA_integer_,
    disease_state = "Legionnaires' disease after short-term inhalation of Legionella-containing aerosol; the model describes one exposed individual from deposition to symptom onset or clearance.",
    dose_range = "Deposited doses of 1 to 500 Legionella were simulated; the predicted ID50 is 8.9 to 10 deposited organisms.",
    notes = paste0(
      "No human within-host data exist, so every parameter is estimated from ",
      "animal or cell-culture experiments and assumed transferable to humans ",
      "(Discussion, 'Empirically, animal data were used ...'): the rupture ",
      "rate delta from mouse bone-marrow-derived macrophages (Speir 2017), ",
      "the phagocytosis rates from Legionella counts in mouse lung (Gobin ",
      "2009), the rupture size from U937-derived human macrophages (Xiong ",
      "2017), the low-dose incubation period from guinea pigs (Fitzgeorge ",
      "1983) and the deposition probability from the MPPD human-airway ",
      "deposition model with a lognormal aerosol size distribution. No ",
      "individual-level data and no between-subject variability."
    )
  )

  ini({
    # ---- Within-host rates (Table 3; full precision from the authors' code) ----
    lkdeath_infected <- fixed(log(0.04050593))
    label("Rupture rate of an infected macrophage lambda (1/h)") # Table 3 lambda = 0.041 (0.039, 0.042) 1/h; code 'CTMC Gillespie constant simulation.R' params lambda = 0.04050593
    lkphag_survive <- fixed(log(0.08944449))
    label("Rate at which an extracellular Legionella is phagocytosed and survives, infecting the macrophage, alpha (1/h)") # Table 3 alpha = 0.089 (0.009, 0.242) 1/h; code params alpha = 0.08944449
    lkphag_kill <- fixed(log(1.088102))
    label("Rate at which an extracellular Legionella is phagocytosed and killed beta (1/h)") # Table 3 beta = 1.088 (0.113, 2.563) 1/h; code params beta = 1.088102
    lburst_size <- fixed(log(62.326))
    label("Mean number of Legionella released by one macrophage rupture G (organisms)") # Table 3 G = 62.326 (38.618, 90.412) bacteria; G = g(1 / lambda) of the companion intracellular model

    # ---- Exposure and illness threshold ----
    lfdeposition <- fixed(log(0.249))
    label("Probability that an inhaled Legionella is deposited in the lung phi (fraction)") # Table 3 phi = 0.249 (0.219, 0.280); median of a beta(191.18, 577.26) fit to 100 MPPD deposition runs
    lthresh_illness <- fixed(log(50661))
    label("Extracellular Legionella count at which symptoms begin T_L (organisms)") # Table 3 T_L = 50661 (13452, 122967) bacteria; code threshold = 50661
    t_incub_lowdose <- fixed(108.955)
    label("Incubation period after a deposited dose of one Legionella eta (h)") # Table 3 eta = 108.955 (98.478, 159.209) h
  })

  model({
    kdeath_infected <- exp(lkdeath_infected)
    kphag_survive <- exp(lkphag_survive)
    kphag_kill <- exp(lkphag_kill)
    burst_size <- exp(lburst_size)
    fdeposition <- exp(lfdeposition)
    thresh_illness <- exp(lthresh_illness)

    # Eq. 2.1. The infinite-macrophage assumption makes both phagocytosis
    # terms first-order in the extracellular count.
    d/dt(bacteria_extracellular) <- kdeath_infected * burst_size * infected -
      (kphag_survive + kphag_kill) * bacteria_extracellular
    d/dt(infected) <- kphag_survive * bacteria_extracellular - kdeath_infected * infected

    # The dose is the inhaled number of Legionella; only the fdeposition
    # fraction reaches the lung, so the state starts at the deposited dose
    # (Eq. 2.2 initial condition L(0) = phi * d_I, M(0) = 0).
    f(bacteria_extracellular) <- fdeposition

    # Eq. 2.2 eigenvalues. kappa is the paper's kappa (theta in the
    # supplementary derivation); x1 > 0 governs the long-run exponential
    # growth and x2 < 0 the decaying transient. Eq. 2.4 writes the
    # dose-dependent time to symptom onset as
    # t_T = t_incub_lowdose - log(inhaled dose) / x1, which the vignette
    # checks against the time the integrated state crosses thresh_illness.
    kappa <- sqrt((kdeath_infected - kphag_survive - kphag_kill)^2 +
      4 * kdeath_infected * kphag_survive * burst_size)
    x1 <- 0.5 * (-kdeath_infected - kphag_survive - kphag_kill + kappa)
    x2 <- 0.5 * (-kdeath_infected - kphag_survive - kphag_kill - kappa)

    # Eq. 2.4 rearranged for the threshold, the step the authors' code takes
    # to turn the guinea-pig incubation period into T_L. Reported so the
    # round trip against lthresh_illness can be checked.
    thresh_illness_from_eta <- fdeposition * (x1 + kdeath_infected) *
      exp(t_incub_lowdose * x1) / kappa

    # Symptom onset in the deterministic model is the first time this reaches 1.
    frac_illness_threshold <- bacteria_extracellular / thresh_illness
  })
}
