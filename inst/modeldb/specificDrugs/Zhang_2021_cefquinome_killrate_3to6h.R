Zhang_2021_cefquinome_killrate_3to6h <- function() {
  description <- "In vitro (Actinobacillus pleuropneumoniae strain CVCC259). Sigmoid Emax kill-rate model for cefquinome against A. pleuropneumoniae fitted to static time-kill curves in tryptic soy broth over the 3-6 h window. Zhang 2021 Materials and methods ('Calculation and Integration of Kill Rate and Concentration') fits E = E0 + (Emax - E0) * Ce^N / (Ce^N + EC50^N) in WinNonlin 5.2.1, where E is the kill rate in log10 CFU/mL per hour (the change in the count over the window divided by its length, POSITIVE = killing), E0 is the kill rate in the drug-free control (NEGATIVE = net growth), Emax is the saturating kill rate itself and Ce is the static cefquinome concentration in ug/mL. Parameters from Zhang 2021 Table 2, row 3-6 h (R2 = 0.9627), one of seven windows Zhang 2021 fitted; the paper identifies 0-9 h (Zhang_2021_cefquinome_killrate_0to9h) as the best fit: Emax = 0.4743, EC50 = 0.0045 ug/mL, E0 = -0.2585, Hill N = 0.8631. The concentration enters as the covariate CONC_CEFQUINOME_MGL. The bacterial density bact (linear CFU/mL) is integrated as d/dt(bact) = -ln(10) * E * bact so that log10(bact) falls at exactly E log10 CFU/mL per hour at any constant concentration. The window starts 3 h into the incubation, so time zero of a simulation is the 3 h sample: set log10_cfu0 to the 3 h count and read time as hours after 3 h. Simulating beyond the 3 h length of the window extrapolates beyond the fit; the analysis stops at 9 h because counts at 16-64 x MIC were below the 50 CFU/mL detection limit after 9 h. Sibling models from the same paper: the six other kill-rate windows (Zhang_2021_cefquinome_killrate_0to1h, Zhang_2021_cefquinome_killrate_1to3h, Zhang_2021_cefquinome_killrate_6to9h, Zhang_2021_cefquinome_killrate_0to3h, Zhang_2021_cefquinome_killrate_0to6h, Zhang_2021_cefquinome_killrate_0to9h) and the ex vivo AUC24h/MIC models Zhang_2021_cefquinome_serum_aucmic and Zhang_2021_cefquinome_tcf_aucmic. Zhang 2021 reports no between-replicate variability and no residual error magnitude, so no eta parameters are present and addSd is held at zero for typical-value simulation."
  reference <- paste(
    "Zhang L, Xie H, Wang H, Ding H, Zhang G, Hu J. (2021).",
    "Kill Rate and Evaluation of Ex Vivo PK/PD Integration of Cefquinome",
    "Against Actinobacillus pleuropneumoniae.",
    "Frontiers in Veterinary Science 8:751957.",
    "doi:10.3389/fvets.2021.751957. PMID: 34966804. PMCID: PMC8710486.",
    "Model equation: Materials and methods, 'Calculation and Integration of Kill",
    "Rate and Concentration'. Parameter estimates: Table 2, row 3-6 h.",
    "Observed kill rates: Table 1.",
    sep = " "
  )
  vignette <- "Zhang_2021_cefquinome"

  units <- list(
    time = "h",
    dosing = "mg/L (static cefquinome broth concentration, supplied as the covariate CONC_CEFQUINOME_MGL)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("CONC_CEFQUINOME_MGL")

  covariateData <- list(
    CONC_CEFQUINOME_MGL = list(
      description = "Static (time-invariant) cefquinome concentration in the tryptic soy broth of the in vitro time-kill experiment",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Zhang 2021 tested 0 (growth control) and 0.5, 1, 2, 4, 8, 16, 32 and 64 x MIC (MIC 0.008 ug/mL in TSB), prepared as 100 uL of 0.39-50 ug/mL stock in a 10 mL tube, i.e. 0.0039-0.5 ug/mL. The fitted EC50 is in ug/mL (= mg/L), so supply the absolute concentration, not the MIC multiple. Set to 0 for the drug-free control, where the kill rate equals e0.",
      source_name = "Ce (Zhang 2021 Materials and methods, sigmoid Emax kill-rate equation; Figure 2 x-axis)"
    )
  )

  paper_specific_compartments <- c("bact")

  compartmentData <- list(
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
    organism = "Actinobacillus pleuropneumoniae strain CVCC259 (Chinese Veterinary Culture Collection Center, Qingdao), cultured in tryptic soy broth with 4% newborn bovine serum and 1% NAD. Cefquinome MIC 0.008 ug/mL in TSB by broth microdilution at a 5 x 10^5 CFU/mL inoculum; this MIC sets the x MIC multiples of the time-kill study",
    system = "Static time-kill curves in 15 mL sterile tubes (100 uL cefquinome solution + 1 mL log-phase culture at about 10^7 CFU/mL + 8.9 mL preheated TSB), 37 C, 5% CO2, 24 h",
    starting_inoculum = "about 10^6 CFU/mL (1 mL of 10^7 CFU/mL in 10 mL)",
    limit_of_detection = "50 CFU/mL (1.7 log10 CFU/mL)",
    concentration_range = "0 (growth control) and 0.5, 1, 2, 4, 8, 16, 32 and 64 x MIC (0.0039 to 0.5 ug/mL)",
    sampling = "Counts at 0, 1, 3, 6, 9, 12 and 24 h by drop plating on MHA; triplicate experiments",
    disease_state = "not applicable (in vitro)",
    regions = "China (Henan Institute of Science and Technology, Xinxiang; South China Agricultural University, Guangzhou)",
    notes = "Zhang 2021 Table 2 fits the kill rate over seven windows (0-1, 1-3, 3-6, 6-9, 0-3, 0-6 and 0-9 h; R2 0.9183-0.9955); only windows within 0-9 h were analysed because counts at 16-64 x MIC fell below the detection limit after 9 h. This file packages the 3-6 h window; the other six are sibling models. Table 1 lists the observed kill rates the fits were made to."
  )

  ini({
    # Zhang 2021 Materials and methods ('Calculation and Integration of
    # Kill Rate and Concentration'):
    #   E = E0 + (Emax - E0) * Ce^N / (Ce^N + EC50^N)
    # E is the kill rate in log10 CFU/mL per hour (positive = killing).
    # Emax is the saturating kill rate itself, matching the Results
    # statement 'The maximum kill rate was 0.48 Log10 CFU/mL/h' (0-9 h).
    # e0 stays on the natural scale because the drug-free kill rate is
    # sign-unconstrained (negative = net growth).
    e0 <- -0.2585
    label("Kill rate in drug-free broth E0 (log10 CFU/mL/h)") # Zhang 2021 Table 2, row 3-6 h, E0 = -0.2585 Log10 CFU/mL/h
    lemax <- log(0.4743)
    label("Log maximum kill rate Emax (log10 CFU/mL/h)") # Zhang 2021 Table 2, row 3-6 h, Emax = 0.4743 Log10 CFU/mL/h
    lec50 <- log(0.0045)
    label("Log cefquinome concentration producing half the maximal change in kill rate EC50 (ug/mL)") # Zhang 2021 Table 2, row 3-6 h, EC50 = 0.0045 ug/mL
    lhill <- log(0.8631)
    label("Log Hill coefficient N of the concentration-kill-rate curve (unitless)") # Zhang 2021 Table 2, row 3-6 h, N = 0.8631

    # Experimental design input, not an estimated parameter.
    log10_cfu0 <- fixed(6)
    label("log10 A. pleuropneumoniae density at the start of the window; default is the 10^6 CFU/mL inoculum, replace with the 3 h count (log10 CFU/mL)") # Zhang 2021 Determination of MIC and Time-Kill Curves: 1 mL of about 10^7 CFU/mL culture in a 10 mL tube

    # Zhang 2021 Table 2 reports R2 only, no residual SD.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported in Zhang 2021 (unitless)") # Zhang 2021 Table 2 reports R2 = 0.9627 only
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    ce <- CONC_CEFQUINOME_MGL
    kill_log10 <- e0 + (emax - e0) * ce^hill / (ec50^hill + ce^hill)

    # d(log10 N)/dt = -kill_log10  =>  dN/dt = -ln(10) * kill_log10 * N
    d/dt(bact) <- -log(10) * kill_log10 * bact
    bact(0) <- 10^log10_cfu0

    # 1 CFU/mL floor keeps the log finite if bact falls below 1 CFU/mL.
    log_cfu <- log10(bact + 1)
    log_cfu ~ add(addSd)
  })
}
