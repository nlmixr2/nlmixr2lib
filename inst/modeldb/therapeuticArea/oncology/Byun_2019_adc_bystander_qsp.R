Byun_2019_adc_bystander_qsp <- function() {
  description <- paste(
    "QSP. In vitro (theoretical heterogeneous Ag+/Ag- tumor cells).",
    "Mechanistic ODE model of antibody-drug conjugate (ADC) intracellular",
    "payload diffusion and bystander-killing tumor growth inhibition (TGI)",
    "in heterogeneous antigen-positive (Ag+) and antigen-negative (Ag-)",
    "tumor populations (Byun and Jung 2019, Eqs. 1-2). Tracks released",
    "payload concentration in Ag+ cells (cint_p), Ag- cells (cint_n), and",
    "extracellular space (cext_p) as a closed 3-compartment mass-conserving",
    "exchange system driven by cellular influx (kin), efflux (kout), and",
    "the Ag+ cell fraction (beta_agpos). Independent Emax inhibition",
    "functions drive logistic TGI ODEs for Ag+ (tumor_pos, T1) and Ag-",
    "(tumor_neg, T2) tumor subpopulations; setting kout = 0 reproduces the",
    "no-bystander-killing control (T3, T4). Deterministic model with all",
    "parameters drawn from literature and simulation settings; no IIV or",
    "residual error.",
    sep = " "
  )
  reference <- paste(
    "Byun JH, Jung IH (2019). Modeling to capture bystander-killing effect",
    "by released payload in target positive tumor cells.",
    "BMC Cancer 19:194. doi:10.1186/s12885-019-5336-7.",
    "PMID:30832603. PMCID:PMC6399851.",
    sep = " "
  )
  vignette <- "Byun_2019_adc_bystander_qsp"

  # Paper-mechanistic intracellular/extracellular payload and Ag+/Ag-
  # tumor subpopulation states.
  paper_specific_compartments <- c(
    "cint_p",
    "cint_n",
    "cext_p",
    "tumor_pos",
    "tumor_neg"
  )

  paper_specific_parameters <- c("beta_agpos", "c_growth", "tumor_max")
  units <- list(
    time = "day",
    dosing = "nM (initial intracellular payload concentration c0 in cint_p at t = 0; set c0 = 0 for untreated control or to dose via event table)",
    concentration = "nM (payload states cint_p, cint_n, cext_p) and mm^3 (tumor volumes tumor_pos, tumor_neg, tumor_total)"
  )

  compartmentData <- list(
    cint_p = list(
      analyte = "ADC cytotoxic payload (e.g., MMAE)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    cint_n = list(
      analyte = "ADC cytotoxic payload (e.g., MMAE)",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    cext_p = list(
      analyte = "ADC cytotoxic payload (e.g., MMAE)",
      units = "nM",
      specimen = "culture medium",
      verified = TRUE
    ),
    tumor_pos = list(
      analyte = "antigen-positive (Ag+) tumor cell volume T1",
      units = "mm^3",
      specimen = "not applicable",
      verified = TRUE
    ),
    tumor_neg = list(
      analyte = "antigen-negative (Ag-) tumor cell volume T2",
      units = "mm^3",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (theoretical heterogeneous Ag+/Ag- tumor cells)",
    n_subjects = 0L,
    n_studies = 0L,
    disease_state = "heterogeneous solid tumor with target-positive (Ag+) and target-negative (Ag-) subpopulations",
    dose_range = "initial intracellular payload C0 = 0, 10, 100, and 200 nM in Ag+ cells (default 200 nM); efflux/influx ratio k = kout/kin = 1, 2, 3 (default 2) and kout = 0 for no bystander killing; Ag+ fraction beta in (0, 1]",
    notes = paste(
      "Theoretical mechanistic QSP model without subject-level data fitting.",
      "In vitro conditions are assumed (no extracellular payload clearance).",
      "Parameter values are drawn from published ADC and mAb literature",
      "(Shah et al. 2012, Khera et al. 2018, Vasalou et al. 2015) and",
      "simulation settings in Methods and Results of Byun and Jung (2019).",
      "No inter-individual variability or residual error model is reported.",
      sep = " "
    )
  )

  ini({
    # ---- Payload cellular transport (Eq. 2; Methods & Results) ----------
    kin <- fixed(1)
    label("Payload cellular influx rate constant kin (1/day)") # Results: scaled to kin = 1/day (literature Khera 2018 [16]: 8.46e-2/min = 121.824/day)
    kout <- fixed(2)
    label("Payload cellular efflux rate constant kout; 0 turns off bystander killing (1/day)") # Results: k = kout/kin = 2 with kin = 1/day (swept k = 1, 2, 3; kout = 0 for no bystander killing in Fig. 4a)
    beta_agpos <- fixed(0.5)
    label("Proportion of target-positive Ag+ tumor cells beta (fraction)") # Methods & Results: beta in (0, 1]; default 0.5 (Fig. 2a-b); swept 0.1 to 1.0 in Figs. 2c, 3, 4
    c0 <- fixed(200)
    label("Initial intracellular payload concentration in Ag+ cells C0 (nM)") # Methods: Cint,p(0) = 200 nM (swept 0, 10, 100, 200 nM in Results)

    # ---- Emax growth-inhibition function (Methods, unnumbered Eq. before Eq. 1) ----
    e0 <- fixed(120)
    label("Baseline response factor when payload is zero E0 (nM)") # Methods: E0 = 120 nM from Khera 2018 [16]
    emax <- fixed(0.6931)
    label("Maximum fractional inhibition Emax (unitless)") # Methods: Emax = 0.6931 from Vasalou 2015 [17]
    ec50 <- fixed(300)
    label("Payload concentration for half-maximal inhibition IC50 (nM)") # Methods: IC50 = 300 nM from Shah 2012 [12]
    hill <- fixed(1)
    label("Hill coefficient gamma in Emax inhibition function (unitless)") # Methods: gamma = 1 assumed

    # ---- Logistic tumor growth inhibition (Eq. 1; Methods & Results) ----
    c_growth <- fixed(4.6e-3)
    label("Tumor growth scaling coefficient c (1/(nM*day))") # Results: c = 4.6e-3 per day (with E0 = 120 nM gives c*E0 = 0.552/day)
    kdeg <- fixed(0.5)
    label("Tumor cell degradation rate constant lambda (1/day)") # Methods: degradation rate lambda = 0.5 per day
    lrbase <- fixed(log(1000))
    label("Initial total tumor volume T0 (mm^3)") # Methods: initial tumor size T0 = 1000 mm^3; T1(0) = beta*T0, T2(0) = (1 - beta)*T0
    tumor_max <- fixed(20000)
    label("Maximum tumor volume carrying capacity Tmax (mm^3)") # Results: Tmax = 2e4 mm^3 assumed for logistic growth F(t) = 1 - T/Tmax
  })

  model({
    rbase <- exp(lrbase)

    # Initial conditions (Methods)
    cint_p(0) <- c0
    cint_n(0) <- 0
    cext_p(0) <- 0
    tumor_pos(0) <- beta_agpos * rbase
    tumor_neg(0) <- (1 - beta_agpos) * rbase

    # Eq. 2: Intracellular and extracellular payload exchange (closed in vitro system)
    d/dt(cint_p) <- beta_agpos * kin * cext_p - kout * cint_p
    d/dt(cint_n) <- (1 - beta_agpos) * kin * cext_p - kout * cint_n
    d/dt(cext_p) <- -kin * cext_p + kout * cint_p + kout * cint_n

    # Independent Emax inhibition functions for Ag+ and Ag- tumor subpopulations (Methods)
    e_pos <- e0 * (1 - emax * cint_p^hill / (ec50^hill + cint_p^hill))
    e_neg <- e0 * (1 - emax * cint_n^hill / (ec50^hill + cint_n^hill))

    # Eq. 1: Independent logistic TGI ODEs for Ag+ (T1) and Ag- (T2) subpopulations
    d/dt(tumor_pos) <- c_growth * e_pos * (1 - tumor_pos / tumor_max) * tumor_pos - kdeg * tumor_pos
    d/dt(tumor_neg) <- c_growth * e_neg * (1 - tumor_neg / tumor_max) * tumor_neg - kdeg * tumor_neg

    # Derived observables (Figs. 2-4)
    cint_total <- cint_p + cint_n
    tumor_total <- tumor_pos + tumor_neg
    tumor_total_pct <- 100 * (tumor_total / rbase - 1)
  })
}
