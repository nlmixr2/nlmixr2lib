Zhang_2026_ceftiofur_killrate <- function() {
  description <- paste0(
    "In vitro (Klebsiella pneumoniae GZJC2922). Inhibitory sigmoid Emax model of the net ",
    "bacterial growth/killing rate of K. pneumoniae GZJC2922 (a chicken-derived clinical isolate, ",
    "ceftiofur MIC 0.5 ug/mL) at static ceftiofur concentrations of 0 to 32 x MIC (0 to 16 ug/mL) ",
    "in cation-adjusted Mueller-Hinton broth. Zhang 2026 fits the average net growth/killing rate ",
    "at each concentration as psi(C) = Kgrowth - Emax * C^gamma / (EC50^gamma + C^gamma) with ",
    "Kgrowth = 0.661 1/h, Emax = 2.01 1/h, EC50 = 0.295 ug/mL and gamma = 1.39 (Table 1). The ",
    "paper does not state the averaging window or the log base of the rate; the reading that ",
    "reproduces Figure 2 is a natural-log rate averaged over 0 to 8 h (the drug-free control ",
    "rises about 2.3 log10 CFU/mL in 8 h, i.e. 0.66 1/h on the ln scale, while the 0 to 4 h and ",
    "0 to 24 h windows give about 1.2 and 0.32 1/h). The bacterial density bact (CFU/mL) is ",
    "therefore integrated as d/dt(bact) = psi(C) * bact. Exposure is static (single drug addition ",
    "to a 5 mL culture), so the `ceftiofur` state holds the bath concentration in ug/mL with ",
    "d/dt(ceftiofur) = 0. The model has no carrying capacity and no detection-limit floor ",
    "(50 CFU/mL in the assay), so it describes the first 8 h of the time-kill curves and should ",
    "not be used to extrapolate counts beyond that window (the observed 24 h control reached ",
    "10.13 log10 CFU/mL, whereas exponential growth at 0.661 1/h would give about 13.7). No ",
    "variability or residual error was reported, so there are no etas and addSd is fixed at 0. ",
    "Sibling models from the same paper: Zhang_2026_ceftiofur_lung_aucmic, ",
    "Zhang_2026_ceftiofur_lung_cmaxmic and Zhang_2026_ceftiofur_lung_tmic."
  )
  reference <- paste(
    "Zhang T, Bai M, Wei C, Zhao H, Ding H. (2026).",
    "Pulmonary pharmacokinetic/pharmacodynamic relationships and dose-fractionation",
    "effects of ceftiofur against Klebsiella pneumoniae in chicks.",
    "Poultry Science 105:108011. doi:10.1016/j.psj.2026.108011.",
    "PMID: 42966117. PMCID: PMC13744857.",
    "Model: Materials and methods, 'In vitro pharmacodynamic characterization of",
    "ceftiofur against the selected challenge isolate'. Parameter estimates: Table 1.",
    "Time-kill data and fitted curve: Figure 2.",
    sep = " "
  )
  vignette <- "Zhang_2026_ceftiofur"

  units <- list(
    time = "h",
    dosing = "ug/mL (ceftiofur bath concentration placed directly into the static `ceftiofur` state at time 0)",
    concentration = "log10 CFU/mL (observation)"
  )

  # Static in vitro system: the dose is the bath concentration itself.
  dosing <- c("ceftiofur")

  paper_specific_compartments <- c("ceftiofur", "bact")

  compartmentData <- list(
    ceftiofur = list(
      analyte = "ceftiofur",
      units = "ug/mL",
      specimen = "administration site",
      verified = TRUE
    ),
    bact = list(
      analyte = "Klebsiella pneumoniae GZJC2922",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (Klebsiella pneumoniae GZJC2922 culture)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Klebsiella pneumoniae GZJC2922, a chicken-derived clinical isolate (Veterinary Pharmacology Laboratory, South China Agricultural University) selected from 12 isolates for the most stable pulmonary colonization in chicks. Ceftiofur MIC 0.5 ug/mL and MBC 2 ug/mL by broth microdilution in CAMHB (MBC/MIC = 4); Escherichia coli ATCC 25922 was the quality-control strain",
    system = "Static time-kill curves in 5 mL CAMHB cultures at 37 C, nominal starting inoculum about 10^6 CFU/mL (measured mean 6.83 log10 CFU/mL)",
    starting_inoculum = "6.83 log10 CFU/mL (measured mean)",
    limit_of_detection = "50 CFU/mL (1.7 log10 CFU/mL)",
    concentration_range = "0 (growth control) and 0.5, 1, 2, 4, 8, 16 and 32 x MIC (0.25 to 16 ug/mL)",
    sampling = "0, 2, 4, 8, 12 and 24 h; tenfold dilution and drop plating on drug-free MHA; three independent experiments",
    disease_state = "not applicable (in vitro)",
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = "The fitted rate at each concentration is the average net growth/killing rate plotted in Figure 2B (about 0.65 1/h for the control and about -1.48 1/h at 16 ug/mL)."
  )

  ini({
    # Zhang 2026 'In vitro pharmacodynamic characterization ...':
    #   psi(C) = Kgrowth - Emax * C^gamma / (EC50^gamma + C^gamma)
    # psi is the average net growth/killing rate (1/h); Figure 2B plots it
    # against the ceftiofur concentration. All four parameters are positive
    # and are carried on the log scale.
    lkgrow <- log(0.661)
    label("Log net growth rate of K. pneumoniae in the absence of drug Kgrowth (1/h)") # Zhang 2026 Table 1, Kgrowth = 0.661 hr-1
    lemax <- log(2.01)
    label("Log maximum drug-induced killing rate Emax (1/h)") # Zhang 2026 Table 1, Emax = 2.01 h-1
    lec50 <- log(0.295)
    label("Log ceftiofur concentration producing 50% of Emax EC50 (ug/mL)") # Zhang 2026 Table 1, EC50 = 0.295 ug/mL
    lhill <- log(1.39)
    label("Log Hill coefficient gamma of the concentration-effect curve (unitless)") # Zhang 2026 Table 1, gamma = 1.39

    # Experimental design input, not an estimated parameter.
    log10_cfu0 <- fixed(6.83)
    label("log10 starting bacterial density in the time-kill culture (log10 CFU/mL)") # Zhang 2026 Results, 'In vitro bactericidal activity': mean starting burden approximately 6.83 log10 CFU/mL

    # Table 1 reports point estimates only.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported in Zhang 2026 (unitless)") # Zhang 2026 Table 1 reports point estimates only
  })

  model({
    kgrow <- exp(lkgrow)
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # Static bath: a bolus of `amt` into `ceftiofur` sets the concentration
    # in ug/mL, which then stays constant.
    d/dt(ceftiofur) <- 0

    kkill <- emax * ceftiofur^hill / (ec50^hill + ceftiofur^hill)

    # Net rate on the natural-log scale: d(ln N)/dt = kgrow - kkill.
    d/dt(bact) <- (kgrow - kkill) * bact
    bact(0) <- 10^log10_cfu0

    # 1 CFU/mL floor keeps the log finite if bact falls below 1 CFU/mL.
    log_cfu <- log10(bact + 1)
    log_cfu ~ add(addSd)
  })
}
