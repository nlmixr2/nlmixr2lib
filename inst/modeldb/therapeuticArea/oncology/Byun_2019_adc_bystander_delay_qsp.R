Byun_2019_adc_bystander_delay_qsp <- function() {
  description <- paste(
    "QSP. In vitro (theoretical heterogeneous Ag+/Ag- tumor cells).",
    "Age-structured Erlang-transit extension of the Byun and Jung (2019)",
    "ADC bystander-killing TGI model (Eqs. 2-3, Fig. 5). Couples the closed",
    "3-compartment intracellular/extracellular payload exchange system",
    "(cint_p, cint_n, cext_p) to 3-stage Erlang delay chains (fphi_pos1..3,",
    "fphi_neg1..3; stage time constant theta_delay = 0.1 day; Erlang shape",
    "n = 3 inferred from Figure 5) governing delayed logistic growth of",
    "antigen-positive (tumor_pos, T1) and antigen-negative (tumor_neg, T2)",
    "tumor subpopulations. Reproduces the initial tumor-inhibition delay",
    "during the first 1-2 days after payload exposure; setting kout = 0",
    "reproduces the no-bystander-killing control (T3, T4). Deterministic",
    "model with all parameters drawn from literature and simulation",
    "settings; no IIV or residual error.",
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

  # Paper-mechanistic intracellular/extracellular payload states, Ag+/Ag-
  # tumor subpopulation states, and 3-stage Erlang age-structure transit
  # chains (F_phi^1..3 for Ag+ and Ag- subpopulations).
  paper_specific_compartments <- c(
    "cint_p",
    "cint_n",
    "cext_p",
    "fphi_pos1",
    "fphi_pos2",
    "fphi_pos3",
    "tumor_pos",
    "fphi_neg1",
    "fphi_neg2",
    "fphi_neg3",
    "tumor_neg"
  )

  paper_specific_parameters <- c("f_agpos", "c_growth", "tumor_max")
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
    fphi_pos1 = list(
      analyte = "Erlang age-structure transit stage 1 for Ag+ tumor growth F_phi^1",
      units = "mm^3",
      specimen = "not applicable",
      verified = TRUE
    ),
    fphi_pos2 = list(
      analyte = "Erlang age-structure transit stage 2 for Ag+ tumor growth F_phi^2",
      units = "mm^3",
      specimen = "not applicable",
      verified = TRUE
    ),
    fphi_pos3 = list(
      analyte = "Erlang age-structure transit stage 3 for Ag+ tumor growth F_phi^3",
      units = "mm^3",
      specimen = "not applicable",
      verified = TRUE
    ),
    tumor_pos = list(
      analyte = "antigen-positive (Ag+) tumor cell volume T1",
      units = "mm^3",
      specimen = "not applicable",
      verified = TRUE
    ),
    fphi_neg1 = list(
      analyte = "Erlang age-structure transit stage 1 for Ag- tumor growth F_phi^1",
      units = "mm^3",
      specimen = "not applicable",
      verified = TRUE
    ),
    fphi_neg2 = list(
      analyte = "Erlang age-structure transit stage 2 for Ag- tumor growth F_phi^2",
      units = "mm^3",
      specimen = "not applicable",
      verified = TRUE
    ),
    fphi_neg3 = list(
      analyte = "Erlang age-structure transit stage 3 for Ag- tumor growth F_phi^3",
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
    dose_range = "initial intracellular payload C0 = 200 nM in Ag+ cells; efflux/influx ratio k = kout/kin = 2 (kout = 0 for no bystander killing); Ag+ fraction beta in (0, 1]",
    notes = paste(
      "Theoretical mechanistic QSP model without subject-level data fitting.",
      "Extends Byun_2019_adc_bystander_qsp with an age-structured Erlang",
      "transit chain (Eq. 3; Additional file 1 Appendix) with stage time",
      "constant theta = 0.1 day and n = 3 stages (n is not stated in the",
      "text and is uniquely inferred from Figure 5). No inter-individual",
      "variability or residual error model is reported.",
      sep = " "
    )
  )

  ini({
    # ---- Payload cellular transport (Eq. 2; Methods & Results) ----------
    kin <- fixed(1)
    label("Payload cellular influx rate constant kin (1/day)") # Results: scaled to kin = 1/day (literature Khera 2018 [16]: 8.46e-2/min = 121.824/day)
    kout <- fixed(2)
    label("Payload cellular efflux rate constant kout; 0 turns off bystander killing (1/day)") # Results: k = kout/kin = 2 with kin = 1/day (kout = 0 for no bystander killing in Fig. 5a)
    f_agpos <- fixed(0.5)
    label("Proportion of target-positive Ag+ tumor cells beta (fraction)") # Methods & Results: beta in (0, 1]; swept 0.1 to 1.0 in Fig. 5
    c0 <- fixed(200)
    label("Initial intracellular payload concentration in Ag+ cells C0 (nM)") # Methods: Cint,p(0) = 200 nM

    # ---- Emax growth-inhibition function (Methods, unnumbered Eq. before Eq. 1) ----
    e0 <- fixed(120)
    label("Baseline response factor when payload is zero E0 (nM)") # Methods: E0 = 120 nM from Khera 2018 [16]
    emax <- fixed(0.6931)
    label("Maximum fractional inhibition Emax (unitless)") # Methods: Emax = 0.6931 from Vasalou 2015 [17]
    ec50 <- fixed(300)
    label("Payload concentration for half-maximal inhibition IC50 (nM)") # Methods: IC50 = 300 nM from Shah 2012 [12]
    hill <- fixed(1)
    label("Hill coefficient gamma in Emax inhibition function (unitless)") # Methods: gamma = 1 assumed

    # ---- Age-structured Erlang logistic TGI (Eq. 3; Results) ------------
    c_growth <- fixed(4.6e-3)
    label("Tumor growth scaling coefficient c (1/(nM*day))") # Results: c = 4.6e-3 per day (with E0 = 120 nM gives c*E0 = 0.552/day)
    kdeg <- fixed(0.5)
    label("Tumor cell degradation rate constant lambda (1/day)") # Methods: degradation rate lambda = 0.5 per day
    lrbase <- fixed(log(1000))
    label("Initial total tumor volume T0 (mm^3)") # Methods: initial tumor size T0 = 1000 mm^3; T1(0) = beta*T0, T2(0) = (1 - beta)*T0
    tumor_max <- fixed(20000)
    label("Maximum tumor volume carrying capacity Tmax (mm^3)") # Results: Tmax = 2e4 mm^3 assumed for logistic growth F(t) = 1 - T/Tmax
    mtt_delay_stage <- fixed(0.1)
    label("Erlang age-structure stage time constant theta (day)") # Results (Eq. 3): 'The rate parameter theta is chosen as 0.1 days'
  })

  model({
    rbase <- exp(lrbase)
    t1_init <- f_agpos * rbase
    t2_init <- (1 - f_agpos) * rbase

    # Initial conditions (Methods & Results, Eq. 3)
    # Note: the paper states F_phi^1(0) = c*E0*T0 and F_phi^m(0) = 0 for m > 1
    # (dimensionally mm^3/day rather than theta*c*E0*T0 in mm^3); encoded
    # verbatim here to reproduce Figure 5 (see vignette dimensional analysis).
    cint_p(0) <- c0
    cint_n(0) <- 0
    cext_p(0) <- 0
    fphi_pos1(0) <- c_growth * e0 * t1_init
    fphi_pos2(0) <- 0
    fphi_pos3(0) <- 0
    tumor_pos(0) <- t1_init
    fphi_neg1(0) <- c_growth * e0 * t2_init
    fphi_neg2(0) <- 0
    fphi_neg3(0) <- 0
    tumor_neg(0) <- t2_init

    # Eq. 2: Intracellular and extracellular payload exchange (closed in vitro system)
    d/dt(cint_p) <- f_agpos * kin * cext_p - kout * cint_p
    d/dt(cint_n) <- (1 - f_agpos) * kin * cext_p - kout * cint_n
    d/dt(cext_p) <- -kin * cext_p + kout * cint_p + kout * cint_n

    # Independent Emax inhibition functions for Ag+ and Ag- tumor subpopulations (Methods)
    e_pos <- e0 * (1 - emax * cint_p^hill / (ec50^hill + cint_p^hill))
    e_neg <- e0 * (1 - emax * cint_n^hill / (ec50^hill + cint_n^hill))

    # Eq. 3: Age-structured Erlang transit TGI (n = 3 stages, inferred from Fig. 5)
    # Ag+ subpopulation (T1)
    d/dt(fphi_pos1) <- c_growth * e_pos * (1 - tumor_pos / tumor_max) * tumor_pos - (1 / mtt_delay_stage) * fphi_pos1
    d/dt(fphi_pos2) <- (1 / mtt_delay_stage) * (fphi_pos1 - fphi_pos2)
    d/dt(fphi_pos3) <- (1 / mtt_delay_stage) * (fphi_pos2 - fphi_pos3)
    d/dt(tumor_pos) <- (1 / mtt_delay_stage) * fphi_pos3 - kdeg * tumor_pos

    # Ag- subpopulation (T2)
    d/dt(fphi_neg1) <- c_growth * e_neg * (1 - tumor_neg / tumor_max) * tumor_neg - (1 / mtt_delay_stage) * fphi_neg1
    d/dt(fphi_neg2) <- (1 / mtt_delay_stage) * (fphi_neg1 - fphi_neg2)
    d/dt(fphi_neg3) <- (1 / mtt_delay_stage) * (fphi_neg2 - fphi_neg3)
    d/dt(tumor_neg) <- (1 / mtt_delay_stage) * fphi_neg3 - kdeg * tumor_neg

    # Derived observables (Fig. 5)
    cint_total <- cint_p + cint_n
    tumor_total <- tumor_pos + tumor_neg
    tumor_pct_total <- 100 * (tumor_total / rbase - 1)
  })
}
