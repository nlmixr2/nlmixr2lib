Wu_2026_olpasiran_mouse <- function() {
  description <- "Preclinical (mouse). Kinetic-pharmacodynamic (K-PD) model of the baseline-normalized serum or plasma lipoprotein(a) (Lp(a)) pharmacodynamic response to the liver-targeted GalNAc-siRNA Olpasiran (target LPA (Apo(a)) mRNA; apolipoprotein(a)) in mouse, from the cross-species K-PD framework of Wu 2026. A virtual biophase compartment (dose in mg/kg, first-order elimination kel) drives a sigmoidal inhibition (Hill coefficient) of the zero-order synthesis of a dimensionless baseline-normalized indirect-response pool (kin = kout, baseline 1); the drug-input rate dr = kel * depot_kpd and the half-maximal inhibitory dose rate IDK50 is in mg/kg/day. Deterministic typical-value reproduction of a maximum-likelihood fit to digitized mean PD time-course data (no between-subject variability); the residual is a log-scale SD of the fit."
  reference <- paste(
    "Wu H, Zhang Y, Yin F, et al.",
    "Cross-Species Translation and Target-Dependent Pharmacology of GalNAc-siRNAs",
    "Using a Multi-Parameter K-PD Framework for Biophase Kinetics, Apparent Potency,",
    "and Pharmacodynamic Turnover.",
    "Drug Des Devel Ther. 2026;20. doi:10.2147/DDDT.S638364"
  )
  vignette <- "Wu_2026_galnac_sirna_kpd"
  units <- list(time = "day", dosing = "mg/kg", concentration = "fraction of baseline", dose_rate = "mg/kg/day")
  dosing <- "depot_kpd"

  compartmentData <- list(
    depot_kpd = list(analyte = "Olpasiran", units = "mg/kg", specimen = "administration site", verified = TRUE),
    response_norm = list(
      analyte = "serum or plasma lipoprotein(a) (Lp(a))",
      units = "fraction of baseline",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse",
    n_subjects = NA_integer_,
    disease_state = "Compiled PD data for the GalNAc-siRNA Olpasiran (clinical stage: Phase III; target LPA (Apo(a)) mRNA, apolipoprotein(a)). PD biomarker: serum or plasma lipoprotein(a) (Lp(a)).",
    dose_range = "Dose normalized by body weight (reported weight, else 70 kg assumed); IDK50 reported in mg/kg/day.",
    data_source = "Baseline-normalized mean PD time-course digitized from published figures (WebPlotDigitizer 4.8) and other public sources; fit deterministically to the aggregated mean profile (no individual-level data).",
    notes = "One of 63 compound-species fits in Wu 2026 (30 compounds across up to four species: human 30, mouse 16, monkey 14, rat 3). Target-action category II."
  )

  ini({
    lkel <- log(0.0557)
    label("Biophase first-order elimination rate kel (1/day)") # Table S1 Olpasiran mouse: Ke = 0.0557 /day
    hill <- 1.12
    label("Hill coefficient of the sigmoidal inhibition of synthesis (unitless)") # Table S1 Olpasiran mouse: Hill = 1.12
    ledk50 <- log(0.002)
    label("Drug-input dose rate giving half-maximal inhibition IDK50 (mg/kg/day)") # Table S1 Olpasiran mouse: IDK50 = 0.002 mg/kg/day
    lkout <- log(0.431)
    label("Response-pool turnover rate kout = kin (1/day)") # Table S1 Olpasiran mouse: Kout = 0.431 /day
    expSd <- 0.279
    label("Log-scale residual SD of the normalized PD response (unitless)") # Table S1 Olpasiran mouse: Sigma = 0.279
  })

  model({
    kel <- exp(lkel)
    edk50 <- exp(ledk50)
    kout <- exp(lkout)
    kin <- kout # eq 7: kin = kout, so the drug-free steady state response = 1

    # Virtual biophase: dose (mg/kg) enters depot_kpd, first-order loss (eq 1).
    d/dt(depot_kpd) <- -kel * depot_kpd
    dr <- kel * depot_kpd # eq 3: drug input rate IR(t) = ke * A(t)

    # eq 4: sigmoidal inhibition fraction of synthesis (Emax = 1).
    E <- dr^hill / (edk50^hill + dr^hill)

    # eq 5/6: inhibitory indirect response, baseline-normalized (R(0) = 1).
    d/dt(response_norm) <- kin * (1 - E) - kout * response_norm
    response_norm(0) <- 1

    # Observed quantity is the baseline-normalized response itself; the fit
    # minimized a log-scale negative log-likelihood (see vignette Errata).
    response_norm ~ lnorm(expSd)
  })
}
