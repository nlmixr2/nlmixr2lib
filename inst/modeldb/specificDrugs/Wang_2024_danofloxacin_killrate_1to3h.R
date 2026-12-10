Wang_2024_danofloxacin_killrate_1to3h <- function() {
  description <- "In vitro (Actinobacillus pleuropneumoniae strain CVCC259). Sigmoid Emax kill-rate model for danofloxacin against A. pleuropneumoniae fitted to static time-kill curves in tryptic soy broth over the 1-3 h window. Wang 2024 Materials and methods (Analysis of the kill rate and DAN concentration, Formula 1) fits E = E0 + (Emax - E0) * Ce^N / (Ce^N + EC50^N) in WinNonlin, where E is the kill rate in log10 CFU/mL per hour (the negative slope of the kill curve over the window, POSITIVE = killing), E0 is the kill rate at zero concentration (NEGATIVE = net growth), Emax is the saturating kill rate itself and Ce is the static danofloxacin concentration. Parameters from Wang 2024 Table 3, row 1-3 h (R2 = 0.991): Emax = 0.70, EC50 = 0.01 ug/mL, E0 = -0.80, Hill N = 0.81. The bacterial density bact (linear CFU/mL) is integrated as d/dt(bact) = -ln(10) * E * bact so that log10(bact) falls at exactly E log10 CFU/mL per hour at any constant concentration. The fit describes the second and third hours of exposure, after the rapid first-hour kill (sibling Wang_2024_danofloxacin_killrate_0to1h): time zero of a simulation is the 1 h sample, so set log10_cfu0 to the 1 h count and read time as hours after 1 h; simulating more than 2 h extrapolates beyond the fit. The kill rate saturates near 0.6-0.7 log10 CFU/mL/h above 16 x MIC because the counts fell to the detection limit within the window. Sibling models from the same paper: Wang_2024_danofloxacin_killrate_0to1h and Wang_2024_danofloxacin_killrate_0to3h (the same equation fitted to the 0-1 h and 0-3 h windows) and Wang_2024_danofloxacin_aucmic (inhibitory sigmoid Emax on AUC24h/MIC99 in a peristaltic pump model). Wang 2024 reports no between-replicate variability and no residual error magnitude, so no eta parameters are present and addSd is held at zero for typical-value simulation."
  reference <- paste(
    "Wang H, Liao C, Ding K, Zhang L, Wang L. (2024).",
    "Evaluation the kill rate and mutant selection window of danofloxacin against",
    "Actinobacillus pleuropneumoniae in a peristaltic pump model.",
    "BMC Veterinary Research 20:241.",
    "doi:10.1186/s12917-024-04016-9. PMCID: PMC11145865.",
    sep = " "
  )
  vignette <- "Wang_2024_danofloxacin"
  units <- list(
    time = "h",
    dosing = "ug/mL (danofloxacin broth concentration placed directly into the static `danofloxacin` state at time 0)",
    concentration = "log10 CFU/mL (observation)"
  )

  # The dosing target is a static in vitro broth rather than `depot` or
  # `central`: the dose is the broth concentration itself.
  dosing <- c("danofloxacin")

  paper_specific_compartments <- c("danofloxacin", "bact")

  compartmentData <- list(
    danofloxacin = list(
      analyte = "danofloxacin",
      units = "ug/mL",
      specimen = "administration site",
      verified = TRUE
    ),
    bact = list(
      analyte = "Actinobacillus pleuropneumoniae strain CVCC259",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (Actinobacillus pleuropneumoniae strain CVCC259 culture)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Actinobacillus pleuropneumoniae standard strain CVCC259, serovar 1 (Chinese Veterinary Culture Collection Center, Qingdao), cultured in tryptic soy broth with 4% newborn bovine serum and 1% NAD. Danofloxacin MIC 0.016 ug/mL in TSB by broth microdilution at a 10^5 CFU/mL inoculum; this MIC sets the x MIC multiples of the time-kill study",
    system = "Static time-kill curves in 15 mL centrifuge tubes (100 uL danofloxacin solution + 1 mL log-phase culture at 10^7 CFU/mL + 8.9 mL TSB), 37 C, 5% CO2, 24 h",
    starting_inoculum = "10^6 CFU/mL (1 mL of 10^7 CFU/mL in 10 mL)",
    limit_of_detection = "50 CFU/mL (1.7 log10 CFU/mL)",
    concentration_range = "0 (growth control) and 0.5, 1, 2, 4, 8, 16, 32 and 64 x MIC (0.008 to 1.024 ug/mL)",
    sampling = "Counts at 0, 1, 3, 6, 9, 12 and 24 h by the agar plate method; triplicate experiments",
    disease_state = "not applicable (in vitro)",
    regions = "China",
    notes = "Wang 2024 Table 3 fits the kill rate over three windows (0-1 h, 1-3 h and 0-3 h; R2 0.991-0.996); only windows within 0-3 h were analysed because no bacteria were detected after 3 h at 32 and 64 x MIC. This file packages the 1-3 h window; the other two are sibling models. Table 2 lists the observed kill rates the fit was made to."
  )

  ini({
    # Wang 2024 Formula 1 (Analysis of the kill rate and DAN concentration):
    #   E = E0 + (Emax - E0) * Ce^N / (Ce^N + EC50^N)
    # E is the kill rate in log10 CFU/mL per hour (positive = killing).
    # In this form Emax is the saturating kill rate itself, matching the
    # paper's definition 'Emax is the maximum kill rate of DAN during each
    # time period'.
    # e0 stays on the natural scale because the kill rate at zero
    # concentration is sign-unconstrained (negative in the 1-3 h and
    # 0-3 h windows).
    e0 <- -0.80
    label("Kill rate at zero danofloxacin concentration E0 (log10 CFU/mL/h)") # Wang 2024 Table 3, row 1-3 h, E0 = -0.80 Log10 CFU/mL/h
    lemax <- log(0.70)
    label("Log maximum kill rate Emax (log10 CFU/mL/h)") # Wang 2024 Table 3, row 1-3 h, Emax = 0.70 Log10 CFU/mL/h
    lec50 <- log(0.01)
    label("Log danofloxacin concentration producing half the maximal change in kill rate EC50 (ug/mL)") # Wang 2024 Table 3, row 1-3 h, EC50 = 0.01 ug/mL
    lhill <- log(0.81)
    label("Log Hill coefficient N of the concentration-kill-rate curve (unitless)") # Wang 2024 Table 3, row 1-3 h, N = 0.81

    # Experimental design input, not an estimated parameter.
    log10_cfu0 <- fixed(6)
    label("log10 A. pleuropneumoniae density at the start of the window; default is the 10^6 CFU/mL inoculum, replace with the 1 h count (log10 CFU/mL)") # Wang 2024 MIC and kill curves: 1 mL of 10^7 CFU/mL culture in a 10 mL tube

    # Wang 2024 Table 3 reports R2 only, no residual SD.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported in Wang 2024 (unitless)") # Wang 2024 Table 3 reports R2 only
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # Static in vitro exposure: a bolus of `amt` into `danofloxacin` sets
    # the broth concentration in ug/mL, which then stays constant.
    d/dt(danofloxacin) <- 0

    # max(., 0) keeps the non-integer Hill power finite if integration
    # noise ever takes the state slightly negative.
    conc_pos <- max(danofloxacin, 0)
    kill_log10 <- e0 + (emax - e0) * conc_pos^hill / (ec50^hill + conc_pos^hill)

    # d(log10 N)/dt = -kill_log10  =>  dN/dt = -ln(10) * kill_log10 * N
    d/dt(bact) <- -log(10) * kill_log10 * bact
    bact(0) <- 10^log10_cfu0

    # 1 CFU/mL floor keeps the log finite if bact falls below 1 CFU/mL.
    log_cfu <- log10(bact + 1)
    log_cfu ~ add(addSd)
  })
}
