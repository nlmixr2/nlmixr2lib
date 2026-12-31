Elaiw_2021_covid19_cancer_qsp <- function() {
  description <- paste(
    "QSP (theoretical within-host SARS-CoV-2 / cancer model with immune",
    "responses). Six-state chemostat model of Elaiw and Al Agha (2021): a",
    "nutrient pool 'nutrient' (A) recruited at a constant rate and washed out",
    "first-order is consumed by, and fuels the growth of, healthy epithelial",
    "target cells 'target' (N) and cancer cells 'tumor' (C), which compete for",
    "it. SARS-CoV-2 'virus' (V) infects the epithelial cells by mass action",
    "and replicates in proportion to that infection rate (the infected cells",
    "are not a separate state); cancer-specific cytotoxic T lymphocytes 'ctl'",
    "(W) kill cancer cells and SARS-CoV-2-specific antibodies 'antibody' (Z)",
    "neutralise virus, each expanding in proportion to the kill or",
    "neutralisation it performs. Lymphopenia is the fractional reduction",
    "f_lymph_ctl (rho1) of CTL stimulation and f_lymph_antibody (rho2) of",
    "antibody production, both 0 by default. The chemostat washout rate kdil",
    "(theta) is added to every death rate. This is a mathematical-biology",
    "model analysed for global stability: no data were fitted, the",
    "parameters are the authors' chosen simulation values (Table 2 plus the",
    "per-case values of the Numerical simulations section), and the paper",
    "states no units for time or for any state. Defaults are Case 10, the",
    "coexistence equilibrium E9 with both immune responses active; the other",
    "nine cases are reproduced in the vignette by overriding the varied",
    "parameters. No drug is modelled."
  )
  reference <- paste(
    "Elaiw AM, Al Agha AD. Global dynamics of SARS-CoV-2/cancer model with",
    "immune responses. Appl Math Comput. 2021;408:126364.",
    "doi:10.1016/j.amc.2021.126364"
  )
  vignette <- "Elaiw_2021_covid19_cancer_qsp"

  # The paper names its states only by role (A, N, C, V, W, Z). `target` and
  # `virus` are the canonical uninfected-target-cell and free-virus states of
  # a viral-dynamics model and `tumor` the canonical cancer-cell burden; the
  # nutrient pool and the two adaptive-immune effector pools have no
  # canonical counterpart.
  paper_specific_compartments <- c("nutrient", "ctl", "antibody")

  # Model (1) is non-dimensional as published: neither the text nor Table 2
  # gives a unit for time, for any rate, or for any state concentration.
  paper_specific_parameters <- c(
    "lkdilution",
    "lyield_target",
    "lyield_tumor",
    "lkstim_ctl",
    "lkstim_antibody",
    "lkupt_target",
    "lkupt_tumor",
    "lkneut",
    "lnutrient0",
    "lantibody0",
    "lyield_virus_infection"
  )

  units <- list(
    time = "time_unit",
    dosing = "none",
    concentration = "arbitrary concentration units (not stated in the source)"
  )

  covariateData <- list()

  compartmentData <- list(
    nutrient = list(
      analyte = "nutrient available to epithelial and cancer cells (chemostat substrate)",
      units = "arbitrary units",
      specimen = "not applicable",
      verified = TRUE
    ),
    target = list(
      analyte = "healthy (uninfected) lung epithelial cells",
      units = "arbitrary units",
      specimen = "tissue",
      verified = TRUE
    ),
    tumor = list(
      analyte = "cancer cells",
      units = "arbitrary units",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "free SARS-CoV-2 virus particles",
      units = "arbitrary units",
      specimen = "tissue",
      verified = TRUE
    ),
    ctl = list(
      analyte = "cancer-specific cytotoxic T lymphocytes",
      units = "arbitrary units",
      specimen = "not applicable",
      verified = TRUE
    ),
    antibody = list(
      analyte = "SARS-CoV-2-specific antibodies",
      units = "arbitrary units",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human (theoretical; no subjects)",
    n_subjects = 0L,
    n_studies = 0L,
    age_range = "Not applicable (no data).",
    weight_range = "Not applicable (no data).",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not applicable (no data).",
    disease_state = paste(
      "Hypothetical patient with cancer co-infected with SARS-CoV-2, with or",
      "without lymphopenia-induced impairment of the CTL and antibody",
      "responses."
    ),
    dose_range = "No drug or dosing.",
    regions = "Not applicable.",
    notes = paste(
      "Theoretical model: existence, boundedness and global stability of ten",
      "equilibria (E0-E9) proved with Lyapunov functions; parameters are",
      "illustrative values chosen by the authors, partly taken from earlier",
      "chemostat (Wang et al.), SARS-CoV-2 and immune-response models (Table 2",
      "references [33], [34], [37]), and the rest varied per case to land in",
      "each stability region. Initial conditions A(0) = 0.5, N(0) = 0.1,",
      "C(0) = 0.05, V(0) = 0.02, W(0) = 0.004, Z(0) = 0.002 for every case."
    )
  )

  ini({
    # ---- Fixed across all ten cases (Table 2) --------------------------------
    lkin_nutrient <- fixed(log(0.02))
    label("Recruitment rate of nutrient mu, concentration per time unit (not stated)") # Table 2: mu = 0.02 (ref [37])
    lkdilution <- fixed(log(0.02))
    label("Nutrient decay / chemostat washout rate theta, added to every death rate (1/time_unit)") # Table 2: theta = 0.02 (ref [37])
    lkinfect <- fixed(log(0.55))
    label("Infection rate of epithelial cells by virus eta3, per concentration per time unit (not stated)") # Table 2: eta3 = 0.55 (ref [33])
    lyield_target <- fixed(log(0.8))
    label("Growth yield of epithelial cells per nutrient consumed sigma1 (unitless)") # Table 2: sigma1 = 0.8 (ref [37])
    lyield_tumor <- fixed(log(0.8))
    label("Growth yield of cancer cells per nutrient consumed sigma2 (unitless)") # Table 2: sigma2 = 0.8 (ref [37])
    lyield_virus_infection <- fixed(log(0.24))
    label("Virus produced per infection event sigma3 (unitless)") # Table 2: sigma3 = 0.24 (ref [33])
    lkstim_ctl <- fixed(log(0.1))
    label("CTL stimulation per cancer cell killed sigma4 (unitless)") # Table 2: sigma4 = 0.1 (ref [34])
    lkstim_antibody <- fixed(log(0.2))
    label("Antibody production per virus particle neutralised sigma5 (unitless)") # Table 2: sigma5 = 0.2 (ref [34])

    # ---- Varied per case; defaults are Case 10 (Numerical simulations) -------
    lkupt_target <- fixed(log(0.9))
    label("Uptake rate of nutrient by epithelial cells eta1, per concentration per time unit (not stated)") # Numerical simulations, Case 10: eta1 = 0.9
    lkupt_tumor <- fixed(log(0.5))
    label("Uptake rate of nutrient by cancer cells eta2, per concentration per time unit (not stated)") # Numerical simulations, Case 10: eta2 = 0.5
    lkkill_ctl <- fixed(log(1.7))
    label("Killing rate of cancer cells by CTLs eta4, per concentration per time unit (not stated)") # Numerical simulations, Case 10: eta4 = 1.7
    lkneut <- fixed(log(1.7))
    label("Neutralisation rate of virus by antibodies eta5, per concentration per time unit (not stated)") # Numerical simulations, Case 10: eta5 = 1.7
    lkdeath_target <- fixed(log(0.0001))
    label("Death rate of epithelial cells theta1 (1/time_unit)") # Numerical simulations, Case 10: theta1 = 0.0001
    lkdeath_tumor <- fixed(log(0.0003))
    label("Death rate of cancer cells theta2 (1/time_unit)") # Numerical simulations, Case 10: theta2 = 0.0003
    lkdeath_virus <- fixed(log(0.0003))
    label("Death rate of virus particles theta3 (1/time_unit)") # Numerical simulations, Case 10: theta3 = 0.0003
    lkdeath_ctl <- fixed(log(0.0001))
    label("Decay rate of CTLs theta4 (1/time_unit)") # Numerical simulations, Case 10: theta4 = 0.0001
    lkdeath_antibody <- fixed(log(0.0001))
    label("Decay rate of antibodies theta5 (1/time_unit)") # Numerical simulations, Case 10: theta5 = 0.0001

    # ---- Lymphopenia (0 <= rho < 1; Table 2) ---------------------------------
    f_lymph_ctl <- fixed(0)
    label("Lymphopenia reduction of CTL stimulation rho1 (fraction)") # Numerical simulations: rho1 = rho2 = 0 in all cases; Fig 3 varies it
    f_lymph_antibody <- fixed(0)
    label("Lymphopenia reduction of antibody production rho2 (fraction)") # Numerical simulations: rho1 = rho2 = 0 in all cases; Fig 3 varies it

    # ---- Initial conditions (Numerical simulations, all cases) ---------------
    lnutrient0 <- fixed(log(0.5))
    label("Initial nutrient A(0) (not stated)") # Numerical simulations: A(0) = 0.5
    ltarget0 <- fixed(log(0.1))
    label("Initial epithelial cells N(0) (not stated)") # Numerical simulations: N(0) = 0.1
    ltumor0 <- fixed(log(0.05))
    label("Initial cancer cells C(0) (not stated)") # Numerical simulations: C(0) = 0.05
    lvirus0 <- fixed(log(0.02))
    label("Initial virus V(0) (not stated)") # Numerical simulations: V(0) = 0.02
    lrbase_ctl <- fixed(log(0.004))
    label("Initial CTLs W(0) (not stated)") # Numerical simulations: W(0) = 0.004
    lantibody0 <- fixed(log(0.002))
    label("Initial antibodies Z(0) (not stated)") # Numerical simulations: Z(0) = 0.002
  })

  model({
    kin_nutrient <- exp(lkin_nutrient)
    kdilution <- exp(lkdilution)
    kinfect <- exp(lkinfect)
    yield_target <- exp(lyield_target)
    yield_tumor <- exp(lyield_tumor)
    yield_virus_infection <- exp(lyield_virus_infection)
    kstim_ctl <- exp(lkstim_ctl)
    kstim_antibody <- exp(lkstim_antibody)
    kupt_target <- exp(lkupt_target)
    kupt_tumor <- exp(lkupt_tumor)
    kkill_ctl <- exp(lkkill_ctl)
    kneut <- exp(lkneut)
    kdeath_target <- exp(lkdeath_target)
    kdeath_tumor <- exp(lkdeath_tumor)
    kdeath_virus <- exp(lkdeath_virus)
    kdeath_ctl <- exp(lkdeath_ctl)
    kdeath_antibody <- exp(lkdeath_antibody)

    nutrient(0) <- exp(lnutrient0)
    target(0) <- exp(ltarget0)
    tumor(0) <- exp(ltumor0)
    virus(0) <- exp(lvirus0)
    ctl(0) <- exp(lrbase_ctl)
    antibody(0) <- exp(lantibody0)

    # Model (1). The chemostat washout theta enters every loss term, so the
    # total death rates are Theta_i = theta + theta_i.
    d/dt(nutrient) <- kin_nutrient - kdilution * nutrient -
      kupt_target * nutrient * target - kupt_tumor * nutrient * tumor
    d/dt(target) <- yield_target * kupt_target * nutrient * target -
      kinfect * target * virus - (kdilution + kdeath_target) * target
    d/dt(tumor) <- yield_tumor * kupt_tumor * nutrient * tumor -
      kkill_ctl * tumor * ctl - (kdilution + kdeath_tumor) * tumor
    d/dt(virus) <- yield_virus_infection * kinfect * target * virus -
      kneut * virus * antibody - (kdilution + kdeath_virus) * virus
    d/dt(ctl) <- kstim_ctl * kkill_ctl * (1 - f_lymph_ctl) * tumor * ctl -
      (kdilution + kdeath_ctl) * ctl
    d/dt(antibody) <- kstim_antibody * kneut * (1 - f_lymph_antibody) * virus * antibody -
      (kdilution + kdeath_antibody) * antibody
  })
}
