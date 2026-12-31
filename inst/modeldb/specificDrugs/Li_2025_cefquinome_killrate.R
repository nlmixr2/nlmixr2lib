Li_2025_cefquinome_killrate <- function() {
  description <- "In vitro (Streptococcus uberis S0). Sigmoid Emax kill-rate model for cefquinome against S. uberis fitted to static time-kill curves at constant concentrations of 1/4 to 32 x MIC (MIC 0.0156 ug/mL). Li 2025 Materials and methods ('Time-killing curve fitting and analysis') estimates the kill rate at each concentration as the slope of the log10 count against time by linear regression and fits E = Emax * Ce^N / (EC50^N + Ce^N) in DAS 2.1, where E is the kill rate in log10 CFU/mL per hour (POSITIVE = killing). The equation has no baseline term, so the kill rate is zero in the absence of drug (the drug-free growth seen in Figure 2 is not part of the fit). Parameters from Li 2025 Table 1, which is the fit plotted in Figure 3 for the 0-48 h slope window: Emax = 0.14 h^-1, EC50 = 0.02 ug/mL, Hill N = 3.45 (R^2 = 0.99). The 'maximum kill rate of 0.22 h-1' quoted in the Results belongs to the steeper 0-24 h window, whose parameters are not printed. The bacterial density bact (CFU/mL) is integrated as d/dt(bact) = -ln(10) * E * bact so that log10(bact) changes at exactly -E log10 units per hour, which is the definition of the fitted kill rate. Exposure is static: the assay was a single drug addition to a 5 mL culture, so the `cefquinome` state holds the bath concentration in ug/mL with d/dt(cefquinome) = 0. The fit describes the average 0-48 h decline only: the model has no limit-of-detection floor (10 CFU/mL in the assay), no regrowth and no carrying capacity, so it should not be used to extrapolate counts past 48 h. No variability or residual error magnitude was reported, so no eta parameters are present and addSd is FIXED at 0. Sibling models from the same paper: Li_2025_cefquinome_invitro_pk, Li_2025_cefquinome_tmbc and Li_2025_cefquinome_aucmbc."
  reference <- paste(
    "Li C, Wang J, Guo F, Zhang F, Chen B, Wang Z, Cao D, Yu Z. (2025).",
    "Pharmacokinetic and pharmacodynamic integration and resistance analysis",
    "of cefquinome against Streptococcus uberis in vitro dynamic model.",
    "Frontiers in Microbiology 16:1533892. doi:10.3389/fmicb.2025.1533892.",
    "PMCID: PMC12325258.",
    "Model equation: Materials and methods, 'Time-killing curve fitting and",
    "analysis'. Parameter estimates: Table 1. Fitted curve: Figure 3.",
    "Time-kill design: 'Time-kill curve studies'; time-kill data: Figure 2.",
    sep = " "
  )
  vignette <- "Li_2025_cefquinome"
  units <- list(
    time = "h",
    dosing = "ug/mL (cefquinome bath concentration placed directly into the static `cefquinome` state at time 0)",
    concentration = "log10 CFU/mL (observation)"
  )

  # The dosing target is a static in vitro bath rather than `depot` or
  # `central`: the dose is the bath concentration itself.
  dosing <- c("cefquinome")

  paper_specific_compartments <- c("cefquinome", "bact")

  compartmentData <- list(
    cefquinome = list(
      analyte = "cefquinome",
      units = "ug/mL",
      specimen = "administration site",
      verified = TRUE
    ),
    bact = list(
      analyte = "Streptococcus uberis S0",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (Streptococcus uberis S0 culture)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Streptococcus uberis S0, isolated from the milk of a dairy cow with clinical mastitis. Cefquinome MIC 0.0156 ug/mL, MBC 0.125 ug/mL and MPC 0.02 ug/mL by broth microdilution (MIC, MBC) and agar plating of 1.2 x 10^10 CFU (MPC)",
    system = "Static time-kill curves (4 mL sterile medium + 0.5 mL of 10x drug + 0.5 mL bacterial suspension), 37 C, 48 h",
    starting_inoculum = "10^6-10^7 CFU/mL (about 6.9 log10 CFU/mL at time 0 in Figure 2)",
    limit_of_detection = "10 CFU/mL (1 log10 CFU/mL)",
    concentration_range = "Growth control and multiples of the MIC; Methods list 1/2 to 64 x MIC while Figure 2 shows 1/4 to 32 x MIC (0.0039 to 0.5 ug/mL)",
    sampling = "100 uL aliquots at 0, 2, 4, 6, 8, 10, 12, 24 and 48 h, ten-fold serial dilution and plating; triplicate experiments",
    disease_state = "not applicable (in vitro)",
    regions = "China (Nanjing Agricultural University)",
    notes = "Li 2025 Figure 3 plots the 0-48 h kill rate at each concentration, rising from about 0 below 1 x MIC to a plateau of about 0.135 log10 CFU/mL per hour. Table 1 prints EC50 to one significant figure (0.02 ug/mL); the plotted curve reaches half its plateau at about 0.017 ug/mL, inside the rounding interval."
  )

  ini({
    # Li 2025 'Time-killing curve fitting and analysis':
    #   E = Emax * Ce^N / (EC50^N + Ce^N)
    # E is the kill rate in log10 CFU/mL per hour (positive = killing).
    lemax <- log(0.14)
    label("Log maximum kill rate Emax (log10 CFU/mL/h)") # Li 2025 Table 1, Emax = 0.14; Figure 3 axis 'Kill rate (h-1)'
    lec50 <- log(0.02)
    label("Log cefquinome concentration producing half the maximum kill rate EC50 (ug/mL)") # Li 2025 Table 1, EC50 = 0.02; concentration axis of Figure 3 in ug/mL
    lhill <- log(3.45)
    label("Log Hill coefficient N of the concentration-kill-rate curve (unitless)") # Li 2025 Table 1, Hill's slope = 3.45

    # Experimental design input, not an estimated parameter.
    log10_cfu0 <- fixed(6.9)
    label("log10 starting S. uberis density in the time-kill culture (log10 CFU/mL)") # Read from Li 2025 Figure 2 by the maintainers: all arms start at about 6.9 log10 CFU/mL (Methods: 10^6-7 CFU/mL)

    # Li 2025 Table 1 reports R^2 = 0.99 only, no residual SD.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported in Li 2025 (log10 CFU/mL)") # Li 2025 Table 1 reports R^2 only
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # Static in vitro exposure: a bolus of `amt` into `cefquinome` sets
    # the bath concentration in ug/mL, which then stays constant.
    d/dt(cefquinome) <- 0

    kill_log10 <- emax * cefquinome^hill / (ec50^hill + cefquinome^hill)

    # d(log10 N)/dt = -kill_log10  =>  dN/dt = -ln(10) * kill_log10 * N
    d/dt(bact) <- -log(10) * kill_log10 * bact
    bact(0) <- 10^log10_cfu0

    # 1 CFU/mL floor keeps the log finite if bact falls below 1 CFU/mL.
    log_cfu <- log10(bact + 1)
    log_cfu ~ add(addSd)
  })
}
