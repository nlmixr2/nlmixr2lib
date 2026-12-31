Umezaki_2022_pazufloxacin_mouse_cmaxmic <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic female ddY; Pseudomonas aeruginosa",
    "thigh infection). Inhibitory sigmoid Emax PK/PD-index model of Umezaki",
    "2022 relating the 24 h change in thigh P. aeruginosa ATCC 27853 burden",
    "to the free-drug serum fCmax/MIC (Table 2, R^2 = 0.65; Figure 2b):",
    "E = E0 - Emax * X^gamma / (EC50^gamma + X^gamma) (Methods 4.7) with",
    "E0 = 3.60, Emax = 6.18 log10 CFU/thigh, EC50 = 5.54 and gamma = 2.90 as",
    "printed in Table 2. With these values the stasis, 1-log10 and 2-log10",
    "kill targets are fCmax/MIC 6.21, 8.01 and 12.11, about 12% above the",
    "5.5, 7.1 and 10.8 printed in Table 3 and the Abstract; an EC50 of 4.94",
    "would reproduce Table 3 (see the vignette Errata). dlog10cfu is the",
    "signed change from the start of therapy and log_cfu adds it to the",
    "burden at the start of therapy (4.43 log10 CFU/thigh). There is no PK",
    "component: exposure enters as the covariates CMAX (TOTAL serum peak of",
    "the regimen) and MIC, and the model forms the free index with the",
    "measured serum unbound fraction fu = 0.7975. The parallel fAUC24/MIC fit",
    "is Umezaki_2022_pazufloxacin_mouse_aucmic and the PK model is",
    "Umezaki_2022_pazufloxacin_mouse_pk. No between-animal variability or",
    "residual error was reported."
  )
  reference <- paste(
    "Umezaki Y, Matsumoto K, Ikawa K, Yokoyama Y, Enoki Y, Shigemi A,",
    "Watanabe E, Nakamura K, Ueno K, Terazono H, Morikawa N, Takeda Y. (2022).",
    "Concentration-Dependent Activity of Pazufloxacin against Pseudomonas",
    "aeruginosa: An In Vivo Pharmacokinetic/Pharmacodynamic Study.",
    "Antibiotics (Basel) 11(7):982. doi:10.3390/antibiotics11070982.",
    "PMID: 35884236. PMCID: PMC9312304."
  )
  vignette <- "Umezaki_2022_pazufloxacin_mouse"
  units <- list(
    time = "h",
    dosing = "none (pazufloxacin exposure is supplied as covariates)",
    concentration = "log10 CFU per thigh (log_cfu, dlog10cfu)"
  )

  covariateData <- list(
    CMAX = list(
      description = "TOTAL pazufloxacin serum peak concentration of the daily regimen in the mouse, the numerator of the PK/PD index before the unbound-fraction correction",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Total (not unbound) serum concentration; the peak of the regimen. Umezaki 2022 simulated the serum concentrations of each of the 24 fractionated regimens (2.5-35 mg/kg every 6, 8, 12 or 24 h) from the mean one-compartment estimates (Umezaki_2022_pazufloxacin_mouse_pk) by superposition; the per-regimen values are not tabulated. Under that model the single-dose peak is 0.259 ug/mL per mg/kg at 0.64 h, and with dosing intervals of 6 h or longer the doses do not overlap materially, so the peak of one dose is the peak of the regimen. The model multiplies by fu = 0.7975 to form the paper's fCmax/MIC. Set to 0 for untreated controls.",
      source_name = "Cmax (Umezaki 2022 Methods 4.7; numerator of fCmax/MIC in Table 2)"
    ),
    MIC = list(
      description = "Pazufloxacin MIC against the challenge Pseudomonas aeruginosa isolate by agar dilution",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Umezaki 2022 Results 2.1: 0.5 ug/mL for ATCC 27853, the only strain studied (agar dilution on Mueller-Hinton agar at 0.12-1 ug/mL, Methods 4.2). Must be positive.",
      source_name = "MIC (Umezaki 2022 Results 2.1)"
    )
  )

  population <- list(
    species = "mouse (ddY, female, neutropenic)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "5 weeks at the start of cyclophosphamide",
    sex_female_pct = 100,
    organism = "Pseudomonas aeruginosa ATCC 27853; pazufloxacin MIC 0.5 ug/mL (Results 2.1)",
    disease_state = paste(
      "Neutropenic (cyclophosphamide 150 mg/kg IP for 4 days then 100 mg/kg",
      "for 1 day) mice with a P. aeruginosa thigh infection (100 uL of",
      "6 x 10^4 CFU/mL per posterior thigh); treatment started 2 h after",
      "inoculation and thighs were harvested 24 h after the first dose"
    ),
    dose_range = paste(
      "Dose fractionation: 2.5-35 mg/kg subcutaneously every 6, 8, 12 or 24 h",
      "in 24 dosing patterns (Methods 4.6)"
    ),
    regions = "Japan (Kagoshima University)",
    notes = paste(
      "Burden at the start of therapy 4.43 +/- 0.18 log10 CFU/thigh and in",
      "untreated controls at 24 h 8.82 +/- 0.13 log10 CFU/thigh; the highest",
      "doses reduced the burden to 2.50 +/- 0.53 log10 CFU/thigh (Results",
      "2.3). One thigh per mouse (Figure 2). Fitted by nonlinear least",
      "squares in MULTI. R^2 was 0.72 for fAUC24/MIC, 0.65 for fCmax/MIC and",
      "0.28 for %fT>MIC; no parameters were printed for %fT>MIC."
    )
  )

  ini({
    # Methods 4.7: E = E0 - (Emax * X^gamma) / (EC50^gamma + X^gamma), with E
    # the 24 h change in log10 CFU/thigh and X = fCmax/MIC. E0 and Emax are
    # printed as positive magnitudes and stay on the natural scale.
    e0 <- 3.60
    label("Change in thigh burden over 24 h at zero exposure, E0; per thigh (log10 CFU)") # Table 2, fCmax/MIC row: E0 = 3.60
    emax <- 6.18
    label("Maximum kill relative to E0, Emax; per thigh (log10 CFU)") # Table 2, fCmax/MIC row: Emax = 6.18
    # Table 2 as printed. Table 3, the Abstract and Figure 2b instead imply
    # EC50 = 4.94 with the other three values unchanged; see the vignette Errata.
    lec50 <- log(5.54)
    label("fCmax/MIC giving half the maximal effect, EC50 (unitless)") # Table 2, fCmax/MIC row: EC50 = 5.54
    lhill <- log(2.90)
    label("Hill coefficient gamma of the fCmax/MIC effect curve (unitless)") # Table 2, fCmax/MIC row: gamma = 2.90

    fu <- fixed(0.7975)
    label("Unbound fraction of pazufloxacin in mouse serum (unitless)") # Results 2.2: '%PB of pazufloxacin was 20.25', so fu = 1 - 0.2025

    # Burden at the start of therapy, a design input.
    log10_cfu0 <- fixed(4.43)
    label("Thigh burden of ATCC 27853 at the start of therapy; per thigh (log10 CFU)") # Results 2.3: 4.43 +/- 0.18 log10 CFU/thigh 2 h after inoculation

    addSd <- fixed(0)
    label("Additive residual SD on log_cfu; per thigh (log10 CFU)") # not reported (Table 2 and Figure 2 give R^2 only)
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # Free-drug serum peak divided by the MIC.
    pkpd_index <- fu * CMAX / MIC

    # Signed change in thigh burden over the 24 h of treatment: e0 at zero
    # exposure, approaching e0 - emax at saturating exposure.
    dlog10cfu <- e0 - emax * pkpd_index^hill / (ec50^hill + pkpd_index^hill)
    log_cfu <- log10_cfu0 + dlog10cfu
    log_cfu ~ add(addSd)
  })
}
