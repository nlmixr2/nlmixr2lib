Kim_2020_vancomycin_mu3_low_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic ICR, thigh infection). Hill sigmoid",
    "dose-response pharmacodynamic model for the 24 h net antibacterial",
    "effect of innovator vancomycin (Vancocin CP) and five Korean generic",
    "vancomycin products against hetero-vancomycin-intermediate",
    "Staphylococcus aureus (h-VISA) strain Mu3 (vancomycin MIC 2 mg/L, MBC",
    "4 mg/L) at a low starting inoculum (~10^4 CFU per thigh). Kim 2020",
    "fitted, by least-squares nonlinear regression in SigmaPlot 10.0,",
    "E = Emax * Dose^N / (ED50^N + Dose^N), where Dose is the total 24 h",
    "subcutaneous vancomycin dose (mg/kg/day, given every 6 h as four",
    "injections) and E (output log_cfu, in log10 CFU/g) is the treated-minus-",
    "untreated-control thigh bacterial burden at 24 h (negative = bacterial",
    "killing). All six products yielded valid curves in this cohort (Table 3,",
    "Figure 2C); all five FORM_VANCOMYCIN_GENERIC* indicators equal to 0",
    "selects Vancocin CP, and setting one indicator to 1 selects Generics A,",
    "B, C, D or E. Table 3 prints Generic A's ED50 with a comma decimal typo",
    "('1,22 +/- 5.28'), which is encoded as 1.22 mg/kg/day as confirmed by",
    "consistency with the printed BD and 1LKD. Any invalid indicator",
    "combination returns NaN. Residual SD is not reported (R^2 = 0.931-0.966",
    "only), so addSd is held at 0 for deterministic typical-value simulation.",
    "Exposure enters through DOSE_VANCOMYCIN_MGKGD, so the model consumes no",
    "dose events; primary parameters of the paper's single-dose mouse PK",
    "model were not reported. Companion files cover Mu3 high inoculum (10^8)",
    "and S. aureus ATCC 29213 low (10^4) and high (10^8) inocula."
  )
  reference <- paste(
    "Kim HK, Choi SM, Kang G, Park KH, Lee DG, Park WB, Rhee SJ, Lee S,",
    "Jung SI, Jang HC. (2020). Comparison of In Vivo Pharmacokinetics and",
    "Pharmacodynamics of Vancomycin Products Available in Korea.",
    "Yonsei Med J 61(4):301-309. doi:10.3349/ymj.2020.61.4.301."
  )
  vignette <- "Kim_2020_vancomycin_mouse"
  units <- list(
    time = "h",
    dosing = "mg/kg/day (24 h total subcutaneous vancomycin dose, supplied as covariate DOSE_VANCOMYCIN_MGKGD)",
    concentration = "log10 CFU/g (net 24 h antibacterial effect vs untreated control, log_cfu)"
  )

  covariateData <- list(
    DOSE_VANCOMYCIN_MGKGD = list(
      description = "Total daily subcutaneous vancomycin dose of the treatment group",
      units = "mg/kg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Administered as four subcutaneous injections every 6 h over 24 h, starting 2 h after thigh inoculation. Tested dose levels: 25, 50, 100, 200 and 400 mg/kg/day; 0 for untreated controls (gives log_cfu = 0).",
      source_name = "Dose"
    ),
    FORM_VANCOMYCIN_GENERICA = list(
      description = "Indicator for blinded Korean generic vancomycin product A (90.7% vancomycin factor B)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (innovator Vancocin CP when all five generic indicators are 0)",
      notes = "Mutually exclusive with FORM_VANCOMYCIN_GENERICB..E; selects Generic A's independently fitted Table 3 Hill curve.",
      source_name = "Generic A"
    ),
    FORM_VANCOMYCIN_GENERICB = list(
      description = "Indicator for blinded Korean generic vancomycin product B (90.3% vancomycin factor B)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (innovator Vancocin CP when all five generic indicators are 0)",
      notes = "Mutually exclusive with FORM_VANCOMYCIN_GENERICA, C, D, E; selects Generic B's independently fitted Table 3 Hill curve.",
      source_name = "Generic B"
    ),
    FORM_VANCOMYCIN_GENERICC = list(
      description = "Indicator for blinded Korean generic vancomycin product C (92.2% vancomycin factor B)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (innovator Vancocin CP when all five generic indicators are 0)",
      notes = "Mutually exclusive with FORM_VANCOMYCIN_GENERICA, B, D, E; selects Generic C's independently fitted Table 3 Hill curve.",
      source_name = "Generic C"
    ),
    FORM_VANCOMYCIN_GENERICD = list(
      description = "Indicator for blinded Korean generic vancomycin product D (93.8% vancomycin factor B)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (innovator Vancocin CP when all five generic indicators are 0)",
      notes = "Mutually exclusive with FORM_VANCOMYCIN_GENERICA, B, C, E; selects Generic D's independently fitted Table 3 Hill curve.",
      source_name = "Generic D"
    ),
    FORM_VANCOMYCIN_GENERICE = list(
      description = "Indicator for blinded Korean generic vancomycin product E (92.9% vancomycin factor B)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (innovator Vancocin CP when all five generic indicators are 0)",
      notes = "Mutually exclusive with FORM_VANCOMYCIN_GENERICA, B, C, D; selects Generic E's independently fitted Table 3 Hill curve.",
      source_name = "Generic E"
    )
  )

  population <- list(
    species = "mouse (ICR, pathogen-free, female, neutropenic, thigh-infected)",
    n_subjects = NA_integer_,
    n_studies = 3L,
    age_range = "6 weeks",
    weight_range = "24-28 g",
    sex_female_pct = 100,
    organism = "Staphylococcus aureus Mu3 (h-VISA; vancomycin MIC 2 mg/L, MBC 4 mg/L; Methods and Results)",
    disease_state = "Neutropenic (cyclophosphamide 150 mg/kg day -4 and 100 mg/kg day -1 IP) mice inoculated in both thighs with 100 uL of log-phase culture (~10^4 CFU per thigh, low inoculum); treatment started 2 h post-inoculation",
    dose_range = "Vancomycin 25, 50, 100, 200 and 400 mg/kg/day subcutaneously every 6 h for 24 h (three untreated control mice per experiment)",
    regions = "Republic of Korea (Chonnam National University Hospital, Gwangju)",
    notes = "All six products (innovator Vancocin CP and five commercial generics, blinded as Generics A-E) were evaluated simultaneously in three independent replicate experiments (Methods 'Thigh-infection model with neutropenic mouse and in vivo PD'; Table 3; Figure 2C). Each plotted data point represents the mean CFU/g of both thighs from a single mouse across three experiments."
  )

  ini({
    # Kim 2020 Table 3, S. aureus Mu3 10^4 inoculum (PDP +/- SE).
    # Hill equation: E = -Emax * Dose^N / (ED50^N + Dose^N), where E (log_cfu)
    # is the treated minus untreated-control log10 CFU/g at 24 h.

    # Innovator: Vancocin CP (reference; all FORM_VANCOMYCIN_GENERIC* == 0)
    lemax <- log(9.71)
    label("Maximal antibacterial effect magnitude Emax, Vancocin CP (log10 CFU/g)") # Table 3 Mu3 10^4, Vancocin CP: Emax = -9.71 +/- 2.59 log10 CFU/g
    hill <- 0.41
    label("Hill slope N, Vancocin CP (unitless)") # Table 3 Mu3 10^4, Vancocin CP: Slope (N) = 0.41 +/- 1.40
    led50 <- log(0.19)
    label("Daily dose for half-maximal effect ED50, Vancocin CP (mg/kg/day)") # Table 3 Mu3 10^4, Vancocin CP: ED50 = 0.19 +/- 2.23 mg/kg/day

    # Generic A (Table 3 prints '1,22 +/- 5.28' with a comma decimal typo)
    lemax_gena <- log(9.58)
    label("Maximal antibacterial effect magnitude Emax, Generic A (log10 CFU/g)") # Table 3 Mu3 10^4, Generic A: Emax = -9.58 +/- 1.77 log10 CFU/g
    hill_gena <- 0.56
    label("Hill slope N, Generic A (unitless)") # Table 3 Mu3 10^4, Generic A: Slope (N) = 0.56 +/- 1.11
    led50_gena <- log(1.22)
    label("Daily dose for half-maximal effect ED50, Generic A (mg/kg/day)") # Table 3 Mu3 10^4, Generic A: ED50 = 1.22 +/- 5.28 mg/kg/day (printed '1,22')

    # Generic B
    lemax_genb <- log(9.29)
    label("Maximal antibacterial effect magnitude Emax, Generic B (log10 CFU/g)") # Table 3 Mu3 10^4, Generic B: Emax = -9.29 +/- 0.53 log10 CFU/g
    hill_genb <- 0.93
    label("Hill slope N, Generic B (unitless)") # Table 3 Mu3 10^4, Generic B: Slope (N) = 0.93 +/- 0.76
    led50_genb <- log(4.48)
    label("Daily dose for half-maximal effect ED50, Generic B (mg/kg/day)") # Table 3 Mu3 10^4, Generic B: ED50 = 4.48 +/- 5.44 mg/kg/day

    # Generic C
    lemax_genc <- log(9.18)
    label("Maximal antibacterial effect magnitude Emax, Generic C (log10 CFU/g)") # Table 3 Mu3 10^4, Generic C: Emax = -9.18 +/- 0.55 log10 CFU/g
    hill_genc <- 1.01
    label("Hill slope N, Generic C (unitless)") # Table 3 Mu3 10^4, Generic C: Slope (N) = 1.01 +/- 1.25
    led50_genc <- log(3.77)
    label("Daily dose for half-maximal effect ED50, Generic C (mg/kg/day)") # Table 3 Mu3 10^4, Generic C: ED50 = 3.77 +/- 7.96 mg/kg/day

    # Generic D
    lemax_gend <- log(10.65)
    label("Maximal antibacterial effect magnitude Emax, Generic D (log10 CFU/g)") # Table 3 Mu3 10^4, Generic D: Emax = -10.65 +/- 7.47 log10 CFU/g
    hill_gend <- 0.24
    label("Hill slope N, Generic D (unitless)") # Table 3 Mu3 10^4, Generic D: Slope (N) = 0.24 +/- 0.79
    led50_gend <- log(0.16)
    label("Daily dose for half-maximal effect ED50, Generic D (mg/kg/day)") # Table 3 Mu3 10^4, Generic D: ED50 = 0.16 +/- 0.72 mg/kg/day

    # Generic E
    lemax_gene <- log(9.36)
    label("Maximal antibacterial effect magnitude Emax, Generic E (log10 CFU/g)") # Table 3 Mu3 10^4, Generic E: Emax = -9.36 +/- 1.07 log10 CFU/g
    hill_gene <- 0.66
    label("Hill slope N, Generic E (unitless)") # Table 3 Mu3 10^4, Generic E: Slope (N) = 0.66 +/- 1.28
    led50_gene <- log(1.13)
    label("Daily dose for half-maximal effect ED50, Generic E (mg/kg/day)") # Table 3 Mu3 10^4, Generic E: ED50 = 1.13 +/- 5.53 mg/kg/day

    # Residual error SD is not reported in Kim 2020 (Table 3 reports R^2 only).
    addSd <- fixed(0)
    label("Additive residual SD on log_cfu; not reported (log10 CFU/g)") # Table 3 reports R^2 (0.931-0.966) only, no residual SD
  })

  model({
    ga <- FORM_VANCOMYCIN_GENERICA
    gb <- FORM_VANCOMYCIN_GENERICB
    gc <- FORM_VANCOMYCIN_GENERICC
    gd <- FORM_VANCOMYCIN_GENERICD
    ge <- FORM_VANCOMYCIN_GENERICE

    ok_a <- (ga == 0) + (ga == 1)
    ok_b <- (gb == 0) + (gb == 1)
    ok_c <- (gc == 0) + (gc == 1)
    ok_d <- (gd == 0) + (gd == 1)
    ok_e <- (ge == 0) + (ge == 1)
    n_gen <- ga + gb + gc + gd + ge
    a_ref <- (n_gen == 0)

    is_valid <- (ok_a * ok_b * ok_c * ok_d * ok_e == 1) * (n_gen <= 1)
    nan_if_invalid <- sqrt(-(1 - is_valid))

    emax <- a_ref * exp(lemax) + ga * exp(lemax_gena) + gb * exp(lemax_genb) +
      gc * exp(lemax_genc) + gd * exp(lemax_gend) + ge * exp(lemax_gene) +
      nan_if_invalid
    n_hill <- a_ref * hill + ga * hill_gena + gb * hill_genb +
      gc * hill_genc + gd * hill_gend + ge * hill_gene + nan_if_invalid
    ed50 <- a_ref * exp(led50) + ga * exp(led50_gena) + gb * exp(led50_genb) +
      gc * exp(led50_genc) + gd * exp(led50_gend) + ge * exp(led50_gene) +
      nan_if_invalid

    # Kim 2020 Equation 1: net 24 h antibacterial effect relative to untreated
    # control (negative values denote bacterial killing in log10 CFU/g).
    log_cfu <- -emax * DOSE_VANCOMYCIN_MGKGD^n_hill /
      (ed50^n_hill + DOSE_VANCOMYCIN_MGKGD^n_hill)
    log_cfu ~ add(addSd)
  })
}
