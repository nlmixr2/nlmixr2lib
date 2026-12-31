ParraGuillen_2021_V937_invitro <- function() {
  description <- paste(
    "In vitro (human melanoma / rhabdomyosarcoma cell lines). QSP. Viral-dynamic",
    "model of the oncolytic Coxsackievirus A21 strain V937 (CAVATAK) replicating",
    "in cultured tumour cells (Au et al. 2005 data). Three ODE states follow the",
    "classical extracellular viral-dynamics structure (Perelson 2002): uninfected",
    "tumour cells (uTC) are infected by extracellular virus (VLEC) through a",
    "second-order infectivity rate (beta), infected cells (iTC) die at a",
    "first-order lysis rate (delta) releasing alpha virions each, and total",
    "measured viral load is the sum of free virus and intracellular virus",
    "(VLEC + alpha*iTC) per well volume. Over the short in vitro experiment viral",
    "degradation (KVIR) and net cell proliferation (lambda) were assumed",
    "negligible and fixed to zero. alpha and beta estimated here are reused,",
    "fixed, in the in vivo model (see modellib('ParraGuillen_2021_V937_invivo')).",
    "Naive-pooled deterministic fit (one pooled ID): no between-subject",
    "variability, log-scale additive residual error only.",
    sep = " "
  )
  reference <- paste(
    "Parra-Guillen ZP, Freshwater T, Cao Y, Mayawala K, Zalba S, Garrido MJ,",
    "de Alwis D, Troconiz IF. Mechanistic Modeling of a Novel Oncolytic Virus,",
    "V937, to Describe Viral Kinetic and Dynamic Processes Following Intratumoral",
    "and Intravenous Administration. Front Pharmacol. 2021;12:705443.",
    "doi:10.3389/fphar.2021.705443.",
    sep = " "
  )
  vignette <- "ParraGuillen_2021_V937"

  paper_specific_parameters <- c(
    "kvir"
  )

  units <- list(
    time = "h",
    dosing = "TCID50",
    concentration = "TCID50/mL"
  )
  dosing <- c("VLEC")

  covariateData <- list()

  compartmentData <- list(
    uTC = list(
      analyte = "Uninfected tumour cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    iTC = list(
      analyte = "V937-infected tumour cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    VLEC = list(
      analyte = "Extracellular V937 virus in the culture medium",
      units = "TCID50",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  population <- list(
    species = paste(
      "in vitro (human melanoma SK-Mel-28 and ME4405; rhabdomyosarcoma",
      "RD-ICAM-1 transfected with ICAM-1)",
      sep = " "
    ),
    disease_state = "cultured tumour cell monolayers (6-well plates)",
    dose_range = "approximately 1e6 TCID50 of V937 applied over 1 h",
    notes = paste(
      "In vitro V937 replication data extracted from Au et al. 2005 by the",
      "study authors with WebPlotDigitizer. Cells seeded to confluence",
      "(1.2e6 cells/well); viral yield assayed by end-point titration at 0, 2,",
      "4, 6, 8, 10, 12, 24 and 48 h. delta differed by cell line (see ini);",
      "alpha and beta did not differ across the three lines.",
      sep = " "
    )
  )

  # Mechanistic in vitro viral-dynamic states, not canonical compartments.
  paper_specific_compartments <- c("uTC", "iTC", "VLEC")

  ini({
    n_burst <- 208
    label("Infectious virions released per infected cell over its life span (TCID50/cells)") # Table 2 (alpha = 208, RSE 27.2%)
    kinfect <- 0.489e-8
    label("Second-order viral infectivity rate constant (1/(TCID50*h))") # Table 2 (beta = 0.489e-8 1/TCID50/h, RSE 32%)
    kdeath_infected <- 55
    label("First-order death (lysis) rate of infected cells (1/h)") # Table 2 (delta invitro = 55 1/h for RD-ICAM-1 and SK-Mel-28, RSE 60.7%; override to 332 for ME4405)
    kgrow_net_tumour <- fixed(0)
    label("Net tumour-cell growth rate constant; assumed negligible in vitro (1/h)") # Methods: lambda assumed zero over the short in vitro experiment
    kvir <- fixed(0)
    label("First-order viral degradation rate in medium; assumed negligible in vitro (1/h)") # Methods: KVIR assumed zero over the short in vitro experiment
    expSd_viral_load <- 0.958
    label("Additive log-scale residual SD of viral load (fraction)") # Table 2 (additive error, log TCID50/mL = 0.958, RSE 16.2%; applied as natural-log additive error)
  })
  model({
    # Units: time in h; virus in TCID50; cells as counts. Measured viral load is
    # a concentration (TCID50/mL) using 3 mL medium per 6-well-plate well.
    WELL_VOL <- 3 # mL per well (6-well plate)

    # Second-order infection flux consuming virus and uninfected cells.
    infect <- kinfect * uTC * VLEC

    # ODEs (eqs 1-3). In vitro lambda and kvir are fixed to zero, so their terms
    # vanish; they are kept explicit to document the assumed-negligible processes.
    d/dt(uTC) <- kgrow_net_tumour * uTC - infect
    d/dt(iTC) <- infect - kdeath_infected * iTC
    d/dt(VLEC) <- -infect + kdeath_infected * n_burst * iTC - kvir * VLEC

    # Seeded cells at confluence; virus enters VLEC as the administered dose.
    uTC(0) <- 1.2e6

    # Total viral load = free + intracellular virus, per well volume (TCID50/mL).
    viral_load <- (VLEC + n_burst * iTC) / WELL_VOL
    viral_load ~ lnorm(expSd_viral_load)
  })
}
