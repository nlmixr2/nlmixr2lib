Huang_2024_pralurbactam_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic female SPF; thigh infection).",
    "One-compartment pharmacokinetic model with first-order absorption",
    "for intraperitoneal pralurbactam (FL058) in infected neutropenic",
    "mice (Huang 2024, Table 1 Mean). Single ascending doses of 5, 50",
    "and 500 mg/kg alone and 50 and 250 mg/kg combined with 100 mg/kg",
    "meropenem were fitted per dose group in Phoenix WinNonlin 8.1 from",
    "destructive-sampling mean profiles (5 mice per time point), and",
    "the arithmetic mean across the five dose groups (ka = 50.2 1/h,",
    "kel = 2.55 1/h, V/F = 0.72 L/kg) was used by the authors to",
    "simulate the PK/PD indices of the 24 h efficacy regimens. Table 1",
    "prints V/F with unit 'L', which is a typographical omission of",
    "'/kg': doses are in mg/kg, concentrations are in mg/L, and only",
    "0.72 L/kg reproduces the observed plasma profiles (Figure 1),",
    "the Figure 3 exposure axes, and the Discussion 50 mg/kg q2h",
    "%fT > 1 mg/L value (~88%). Mouse plasma free fraction is 100%",
    "(fu = 1, Methods Section 2.5), so unbound concentration Cu equals",
    "total plasma concentration Cc. No between-animal variability or",
    "residual error was reported, so no etas are declared and propSd",
    "is held at 0."
  )
  reference <- paste(
    "Huang Z, Li W, Zhang R, Li Y, Li X, Bian X, Zheng S, Wang X,",
    "Zhang N, Gao C, Guo B, Wang Z, Zhang J, Wu X. (2024).",
    "Pharmacokinetic/pharma-codynamic study of pralurbactam (FL058)",
    "combined with meropenem in a neutropenic murine thigh infection",
    "model. Front Microbiol 15:1516979.",
    "doi:10.3389/fmicb.2024.1516979. PMID: 39741587.",
    "PMCID: PMC11685127.",
    "PK parameters from Section 3.1 Table 1 (Mean row); free fraction",
    "from Section 2.5.",
    sep = " "
  )
  vignette <- "Huang_2024_pralurbactam_mouse"
  units <- list(time = "h", dosing = "mg/kg", concentration = "mg/L")

  # Doses are weight-normalised (mg/kg) and V/F is in L/kg, so central / vc
  # directly gives plasma concentration in mg/L.
  compartmentData <- list(
    depot = list(
      analyte = "pralurbactam",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "pralurbactam",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (SPF grade, female, neutropenic thigh infection model)",
    n_subjects = 200L,
    n_studies = 1L,
    age_range = "6-7 weeks",
    weight_range = "25-30 g",
    sex_female_pct = 100,
    disease_state = paste(
      "Neutropenic murine thigh infection. Mice received intraperitoneal",
      "cyclophosphamide 150 mg/kg at 4 days and 1 day before infection,",
      "then intramuscular injection of 50 uL of 1 x 10^8 CFU/mL",
      "carbapenemase-producing Enterobacterales into both thighs 2 h",
      "before treatment."
    ),
    dose_range = paste(
      "Single intraperitoneal doses of pralurbactam 5, 50 and 500 mg/kg",
      "alone, and 50 and 250 mg/kg combined with 100 mg/kg meropenem",
      "(5 mice sacrificed per time point across 8 sampling times:",
      "0.083, 0.25, 0.5, 1, 2, 3, 4 and 6 h; 40 mice per cohort,",
      "200 mice across the 5 pralurbactam PK cohorts)"
    ),
    regions = "China (Huashan Hospital, Fudan University, Shanghai; West China Hospital, Sichuan University, Chengdu)",
    notes = paste(
      "Assay: validated UPLC-MS/MS, LLOQ 0.125 mg/L (Section 2.4).",
      "Free fraction in mouse plasma: 100% (Section 2.5). Fitted per",
      "dose group in Phoenix WinNonlin 8.1; arithmetic mean across the",
      "5 dose cohorts (Table 1 Mean row) was used for PK/PD index",
      "simulations. Discussion also reports a pooled NONMEM sensitivity",
      "check (ka = 29.1 1/h, kel = 2.34 1/h, V/F = 0.719 L/kg) without",
      "IIV or RUV estimates. No covariates were assessed."
    )
  )

  ini({
    # Section 3.1 Table 1, 'Mean' row across the five single-dose IP cohorts
    # (5, 50, 50+MEM, 250+MEM, 500 mg/kg). Table 1 prints units 'h^1' (typo
    # for h^-1) and 'L' (typo for L/kg).
    lka <- log(50.2)
    label("First-order absorption rate constant from the intraperitoneal depot (1/h)") # Table 1, Mean row, 'Ka' = 50.2 h^-1 (range 13.7-159.4 across 5 cohorts)
    lkel <- log(2.55)
    label("First-order elimination rate constant (1/h)") # Table 1, Mean row, 'Ke' = 2.55 h^-1 (range 1.93-3.83 across 5 cohorts)
    lvc <- log(0.72)
    label("Apparent central volume of distribution V/F (L/kg)") # Table 1, Mean row, 'V/F' = 0.72 (printed unit 'L', physical unit L/kg; range 0.55-0.91)

    # Section 2.5: 'The free fraction of pralurbactam was 100% based on in
    # vitro mouse plasma.'
    fu <- fixed(1)
    label("Fraction of pralurbactam unbound in mouse plasma (fraction)") # Section 2.5: free fraction 100% in vitro mouse plasma

    # Naive-pooled mean profiles fitted in Phoenix WinNonlin 8.1; no residual
    # error model or IIV reported in source.
    propSd <- fixed(0)
    label("Proportional residual error on plasma concentration; not published (fraction)") # not reported in Huang 2024
  })

  model({
    ka <- exp(lka)
    kel <- exp(lkel)
    vc <- exp(lvc)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc
    Cc_unbound <- fu * Cc
    Cc ~ prop(propSd)
  })
}
