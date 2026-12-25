deSousa_2010_hdv <- function() {
  description <- paste(
    "QSP. de Sousa 2010 hepatitis B virus (HBV) / hepatitis delta virus",
    "(HDV) viral dynamics in an adult human liver: six ODEs for uninfected",
    "hepatocytes, hepatocytes infected with HBV only, HDV only or both, and",
    "free HBV and HDV virions in blood. HDV virions are produced only by",
    "co-infected cells, which may also produce HBV at a reduced rate.",
    "Antiviral therapy is a time window with two constant efficacies: one",
    "inhibiting new infections (interferon-alpha) and one inhibiting HBV",
    "virion production (lamivudine). Co-infection is an HBV plus HDV",
    "inoculum at time 0; super-infection is an HDV inoculum into an",
    "established HBV infection (day 200 in the paper). Simulation model,",
    "not fitted to data: no IIV and no residual error.",
    sep = " "
  )
  reference <- paste(
    "de Sousa BC, Cunha C (2010). Development of mathematical models for",
    "the analysis of hepatitis delta virus viral dynamics. PLoS One",
    "5(9):e12512. doi:10.1371/journal.pone.0012512. PMCID: PMC2940762.",
    "Constants from Table 1 and the Methods text, which take them from the",
    "HBV model of Tsiang and Gibbs (paper reference 24).",
    sep = " "
  )
  vignette <- "deSousa_2010_hdv"
  dosing <- c("virus_hbv", "virus_hdv")

  # The uninfected hepatocytes reuse the canonical viral-dynamics target-cell
  # state. The three infected-cell pools and the two virion pools split the
  # canonical single-virus 'infected' / 'virus' states by virus; this is the
  # first two-virus model in the library, so the split names stay
  # paper-specific.
  paper_specific_compartments <- c(
    "infected_hbv",
    "infected_hdv",
    "infected_hbv_hdv",
    "virus_hbv",
    "virus_hdv"
  )
  paper_specific_parameters <- c(
    "dur_ther",
    "eff_infect",
    "eff_prod_hbv",
    "kinf_hbv",
    "kinf_hdv",
    "kprod_hbv",
    "kprod_hdv",
    "lifespan_infected_hbv",
    "lifespan_infected_hbv_hdv",
    "lifespan_infected_hdv",
    "lifespan_virus_hbv",
    "lifespan_virus_hdv",
    "ncell_liver",
    "tstart_ther"
  )

  units <- list(
    time = "day",
    dosing = "copies/mL (a viral inoculum is a bolus of blood viral load into virus_hbv or virus_hdv)",
    concentration = "copies/mL (virions); cells/mL of blood (hepatocyte pools)"
  )

  covariateData <- list()

  compartmentData <- list(
    target = list(analyte = "uninfected hepatocytes", units = "cells/mL", specimen = "tissue", verified = TRUE),
    infected_hbv = list(
      analyte = "hepatocytes infected with HBV only",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected_hdv = list(
      analyte = "hepatocytes infected with HDV only",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected_hbv_hdv = list(
      analyte = "hepatocytes infected with both HBV and HDV",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus_hbv = list(analyte = "free HBV virions (HBV DNA)", units = "copies/mL", specimen = "plasma", verified = TRUE),
    virus_hdv = list(analyte = "free HDV virions (HDV RNA)", units = "copies/mL", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = "adult",
    disease_state = paste(
      "Theoretical adult with hepatitis B and hepatitis delta virus",
      "co-infection (simultaneous inoculation) or super-infection (HDV",
      "inoculation into chronic HBV infection), untreated or treated with",
      "lamivudine and/or pegylated interferon-alpha. No patients were studied.",
      sep = " "
    ),
    dose_range = paste(
      "Inocula of 400, 1e4 or 1e6 copies/mL of each virus (figures use 400",
      "copies/mL); therapy for 168 days with lamivudine efficacy 0.95 and/or",
      "interferon efficacy 0.3, 0.7 or 0.9.",
      sep = " "
    ),
    notes = paste(
      "A deterministic simulation model solved in Matlab 7.5. Liver size,",
      "blood volume, hepatocyte turnover, infection and production rates are",
      "literature values for HBV (Tsiang and Gibbs 1999) and are assumed to",
      "hold for HDV. Virion and infected-cell life-spans were explored over",
      "15-92 h and 10-100 days; the therapy simulations use 92 h, 20 days and",
      "no HDV inhibition of HBV production, which are the defaults here.",
      sep = " "
    )
  )

  ini({
    # All values are fixed constants of the published simulation (Table 1
    # and Methods 'Solving the Mathematical Model'); none was estimated.

    # --- Liver and blood (Table 1).
    ncell_liver <- fixed(1e12) ; label("Number of hepatocytes in an adult liver (cells)") # Table 1 'Liver cell number' = 1 x 10^12
    v_blood <- fixed(6000) ; label("Adult blood volume (mL)") # Table 1 'Blood volume' = 6000 mL
    frac_mitosis <- fixed(0.003) ; label("Fraction of hepatocytes dividing per day (1/day)") # Table 1 'Cell division rate' = 0.3%/day

    # --- Infection rates b1 = b2 (Table 1; Methods b_j = 4 x 10^-10).
    kinf_hbv <- fixed(4e-10) ; label("HBV infection rate constant b1 (mL/copies/day)") # Table 1 'Infection rate' = 4 x 10^-10 mL/copies per day
    kinf_hdv <- fixed(4e-10) ; label("HDV infection rate constant b2 (mL/copies/day)") # Methods: b_j = 4 x 10^-10 for j = 1, 2

    # --- Virion production rates k1 = k2 (Table 1; Methods k1 = k2 = 6.24).
    kprod_hbv <- fixed(6.24) ; label("HBV production per HBV-infected cell k1 (copies/cell/day)") # Table 1 'Viral production rate' = 6.24/day
    kprod_hdv <- fixed(6.24) ; label("HDV production per co-infected cell k2 (copies/cell/day)") # Methods: k1 = k2 = 6.24
    frac_prod_hbv_coinf <- fixed(1) ; label("HBV production by a co-infected cell relative to an HBV-only cell, c in k3 = c * k1 (fraction)") # Methods: c = 0.1(0.1)1; therapy simulations c = 1 (no inhibition)

    # --- Life-spans (Methods: u_j^-1 in {15, 24, 37, 92}/24 days, d_i^-1 in
    #     {10, 15, 20, 50, 100} days). Defaults are the therapy-simulation
    #     values: virion 92 h, infected cell 20 days, for i = 1, 2, 3 and
    #     j = 1, 2.
    lifespan_infected_hbv <- fixed(20) ; label("Mean life-span of HBV-only infected cells 1/d1 (day)") # Results 'Model considering Antiviral Therapy': d_i = 92 hours, u_j = 20 days (symbols swapped in print; life-spans 1/u = 92 h, 1/d = 20 d per Figures 7, 10-15)
    lifespan_infected_hdv <- fixed(20) ; label("Mean life-span of HDV-only infected cells 1/d2 (day)") # as above, 1/d_i = 20 days, i = 1, 2, 3
    lifespan_infected_hbv_hdv <- fixed(20) ; label("Mean life-span of co-infected cells 1/d3 (day)") # as above, 1/d_i = 20 days, i = 1, 2, 3
    lifespan_virus_hbv <- fixed(92) ; label("Mean life-span of HBV virions in plasma 1/u1 (h)") # as above, 1/u_j = 92 hours, j = 1, 2; Table 1 'Virion life-span in plasma' = 15-92 hours
    lifespan_virus_hdv <- fixed(92) ; label("Mean life-span of HDV virions in plasma 1/u2 (h)") # as above, 1/u_j = 92 hours, j = 1, 2

    # --- Antiviral therapy (Methods 'The Model considering Antiviral
    #     Therapy'). Efficacies default to 0 (untreated).
    eff_infect <- fixed(0) ; label("Efficacy of inhibiting new infections, eta; interferon-alpha (fraction)") # Methods: eta = 0.3, 0.7 or 0.9 with IFN, 0 without
    eff_prod_hbv <- fixed(0) ; label("Efficacy of inhibiting HBV virion production, epsilon; lamivudine (fraction)") # Methods: epsilon = 0.95 with LMV, 0 without
    tstart_ther <- fixed(700) ; label("Start of antiviral therapy (day)") # read by the maintainers from the dashed therapy lines of Figures 11-15 (therapy started at the infection equilibrium)
    dur_ther <- fixed(168) ; label("Duration of antiviral therapy (day)") # Methods: therapy applied for 168 days
  })

  model({
    # Methods 'Solving the Mathematical Model': x(0) = 1e12 / 6000 cells/mL
    # (printed 1.7e8), lambda = 0.003 * 1e12 / 6000 = 5e5 cells/mL/day,
    # and delta = lambda / x(0) = 0.003/day so the uninfected liver is at
    # equilibrium before infection.
    target0 <- ncell_liver / v_blood
    ksyn_target <- frac_mitosis * ncell_liver / v_blood
    kdeath_target <- ksyn_target / target0

    kdeath_infected_hbv <- 1 / lifespan_infected_hbv
    kdeath_infected_hdv <- 1 / lifespan_infected_hdv
    kdeath_infected_hbv_hdv <- 1 / lifespan_infected_hbv_hdv
    kclear_virus_hbv <- 24 / lifespan_virus_hbv
    kclear_virus_hdv <- 24 / lifespan_virus_hdv
    kprod_hbv_coinf <- frac_prod_hbv_coinf * kprod_hbv

    # Therapy is on for tstart_ther <= t < tstart_ther + dur_ther.
    on_ther <- (t >= tstart_ther) * (t < tstart_ther + dur_ther)
    inh_infect <- 1 - eff_infect * on_ther
    inh_prod <- 1 - eff_prod_hbv * on_ther

    # Simultaneous infection of an uninfected cell by both viruses, printed
    # as b1 * b2 * min(v1, v2) * x.
    coinf_simul <- kinf_hbv * kinf_hdv * min(virus_hbv, virus_hdv) * target

    # Equation system (1) of the Methods with the therapy terms of the
    # antiviral model; with both efficacies 0 it is system (1), and with
    # virus_hdv = 0 it reduces to the HBV-only system (2).
    d/dt(target) <- ksyn_target - kdeath_target * target -
      inh_infect * (kinf_hbv * virus_hbv * target + kinf_hdv * virus_hdv * target + coinf_simul)
    d/dt(infected_hbv) <- inh_infect * kinf_hbv * virus_hbv * target -
      kdeath_infected_hbv * infected_hbv - inh_infect * kinf_hdv * virus_hdv * infected_hbv
    d/dt(infected_hdv) <- inh_infect * kinf_hdv * virus_hdv * target -
      kdeath_infected_hdv * infected_hdv - inh_infect * kinf_hbv * virus_hbv * infected_hdv
    d/dt(infected_hbv_hdv) <- inh_infect * (kinf_hdv * virus_hdv * infected_hbv +
      kinf_hbv * virus_hbv * infected_hdv + coinf_simul) -
      kdeath_infected_hbv_hdv * infected_hbv_hdv
    d/dt(virus_hbv) <- inh_prod * (kprod_hbv * infected_hbv + kprod_hbv_coinf * infected_hbv_hdv) -
      kclear_virus_hbv * virus_hbv
    d/dt(virus_hdv) <- kprod_hdv * infected_hbv_hdv - kclear_virus_hdv * virus_hdv

    target(0) <- target0
  })
}
