Muliaditan_2022_rifampicin_mouse <- function() {
  description <- paste(
    "Preclinical (BALB/c mouse). Sequential population PK/PD drug-disease model for",
    "rifampicin against Mycobacterium tuberculosis H37Rv in BALB/c mouse lungs: a",
    "one-compartment first-order-absorption oral PK model (fitted to Rosenthal 2012",
    "mean serum profiles, fixed during PD estimation) paired with a two-state Verhulst",
    "bacterial growth dynamics model (fast- and slow-growing subpopulations with",
    "density-dependent inter-state transfer) driven by daily average steady-state serum",
    "concentration CSS_RIFAMPICIN (= AUC0-24 / 24 h), with Emax killing against both",
    "subpopulations and infection-route covariate effects (high-dose and low-dose",
    "aerosol relative to intravenous infection) on EC50."
  )
  reference <- paste(
    "Muliaditan M, Della Pasqua O. (2022).",
    "Bacterial growth dynamics and pharmacokinetic-pharmacodynamic relationships of",
    "rifampicin and bedaquiline in BALB/c mice.",
    "Br J Pharmacol 179(6):1251-1263.",
    "doi:10.1111/bph.15688. PMID: 34599506. PMCID: PMC9303191.",
    "Supporting Information (Tables S1-S3, Figures S1-S9).",
    sep = " "
  )
  vignette <- "Muliaditan_2022_rifampicin_bedaquiline_mouse"
  paper_specific_parameters <- c(
    "lknet_fast",
    "lknet_slow",
    "lf0",
    "lec50_fast",
    "lec50_slow"
  )
  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ug/mL"
  )

  covariateData <- list(
    CSS_RIFAMPICIN = list(
      description = "Daily average steady-state rifampicin serum concentration (Css,av = AUC0-24 / 24 h) driving antibacterial killing in Equations 9-10.",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying piecewise-constant daily exposure metric in mg/L (= ug/mL).",
        "Compute per 24 h interval from the model's one-compartment PK solve as",
        "diff(auc_central) / 24 (using 20 g mouse body weight so a 10 mg/kg dose is",
        "200 ug) and supply with covsInterpolation = 'locf'. Set to 0 during the",
        "pre-treatment incubation period and in untreated control arms."
      ),
      source_name = "Css,av"
    ),
    INOC_ROUTE_AEROSOL_HIGHDOSE = list(
      description = "High-dose aerosol (HDA) M. tuberculosis infection route indicator: 1 = HDA infection, 0 = intravenous (IV) reference infection route (or LDA when INOC_ROUTE_AEROSOL_LOWDOSE = 1).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (intravenous infection route, IV)",
      notes = paste(
        "Time-fixed per experiment. Scales both EC50-F and EC50-S by Theta_HDA-effect =",
        "0.667 relative to IV infection (Table 1 footnote c: EC50-F_HDA = 3.25 mg/L,",
        "EC50-S_HDA = 40.2 mg/L vs IV 4.87 and 60.2 mg/L). Mutually exclusive with",
        "INOC_ROUTE_AEROSOL_LOWDOSE."
      ),
      source_name = "HDA"
    ),
    INOC_ROUTE_AEROSOL_LOWDOSE = list(
      description = "Low-dose aerosol (LDA) M. tuberculosis infection route indicator: 1 = LDA infection, 0 = intravenous (IV) reference infection route (or HDA when INOC_ROUTE_AEROSOL_HIGHDOSE = 1).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (intravenous infection route, IV)",
      notes = paste(
        "Time-fixed per experiment. Scales both EC50-F and EC50-S by Theta_LDA-effect =",
        "1.02 relative to IV infection (Table 1 footnote d: EC50-F_LDA = 4.97 mg/L,",
        "EC50-S_LDA = 61.4 mg/L vs IV 4.87 and 60.2 mg/L). Mutually exclusive with",
        "INOC_ROUTE_AEROSOL_HIGHDOSE."
      ),
      source_name = "LDA"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "rifampicin",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "rifampicin",
      units = "ug",
      specimen = "serum",
      verified = TRUE
    ),
    auc_central = list(
      analyte = "rifampicin",
      units = "ug*h/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    fbugs = list(
      analyte = "fast-growing M. tuberculosis H37Rv",
      units = "CFU",
      specimen = "not applicable",
      verified = TRUE
    ),
    sbugs = list(
      analyte = "slow-growing M. tuberculosis H37Rv",
      units = "CFU",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (BALB/c)",
    n_subjects = NA_integer_,
    n_studies = 8L,
    weight_median = "20 g (0.02 kg assumed typical BALB/c mouse weight for mg/kg to ug conversion; verified against Figure S8)",
    disease_state = "Pulmonary Mycobacterium tuberculosis H37Rv infection in BALB/c mice (IV, HDA, and LDA inoculation routes).",
    dose_range = "Oral rifampicin 10-50 mg/kg/day (200-1000 ug/day per 20 g mouse), 5 days/week for 8-12 weeks following a 2-week (or 6-week in Rosenthal 2012 LDA) untreated incubation period; PK calibrated at 10, 20, and 40 mg/kg (10th-13th dose).",
    notes = paste(
      "Digitised literature mean data from multiple BALB/c mouse studies (Methods and",
      "Table S3): untreated bacterial growth from Zhang 2012 (N=3/timepoint) and regrowth",
      "from Swanson 2016 (N=4-5/timepoint); rifampicin PK from Rosenthal 2012 (3-5 mice",
      "per timepoint); rifampicin time-kill training from Hu 2015 (IV infection, 0-50",
      "mg/kg, 12 weeks); external validation from Almeida 2009 (HDA), Hu 2016 (IV),",
      "Rosenthal 2012 (LDA), and Tasneen 2008 (HDA). Because only mean profiles were",
      "available, no inter-individual variability was estimated."
    )
  )

  ini({
    # ---- Rifampicin PK (Table 1 footnote a: fixed during PKPD estimation) ----
    # Fitted to Rosenthal 2012 mean serum profiles (Figure S8, 10/20/40 mg/kg).
    # Dose in ug (20 g mouse: 10 mg/kg = 200 ug), V in mL, CL in mL/h -> Cc in ug/mL (= mg/L).
    lka <- fixed(log(0.537))
    label("First-order oral absorption rate constant (1/h)") # Table 1: Ka = 0.537 h^-1, footnote a

    lcl <- fixed(log(1.44))
    label("Apparent oral clearance (mL/h)") # Table 1: CL/F = 1.44 mL/h, footnote a

    lvc <- fixed(log(8.22))
    label("Apparent central volume of distribution (mL)") # Table 1: Vc/F = 8.22 mL, footnote a

    # ---- Two-state Verhulst bacterial growth dynamics (Table 1 footnote a, Table S2) ----
    # Default experiment-specific BMAX and Inoculum are from Hu 2015 (rifampicin training).
    # Override via ini(lbmax = log(10^...), lf0 = log(10^...)) for Table S3 external studies.
    lknet_fast <- fixed(log(0.0272))
    label("Net growth rate constant of fast-growing M. tuberculosis (1/h)") # Table 1 & Table S2: knetF = 0.0272 h^-1 (MGT 25 h), footnote a

    lknet_slow <- fixed(log(0.00068))
    label("Net growth rate constant of slow-growing M. tuberculosis (1/h)") # Table 1 & Table S2: knetS = 0.00068 h^-1 (MGT 42 days), footnote a

    lbmax <- fixed(log(10^7.26))
    label("Bacterial carrying capacity per lung in Hu 2015 experiment (CFU)") # Table 1: BMAX = 7.26 log10 CFU/lung, footnote a

    lf0 <- fixed(log(10^4.41))
    label("Initial fast-growing bacterial inoculum per lung in Hu 2015 experiment (CFU)") # Table 1: Inoculum = 4.41 log10 CFU/lung, footnote a

    # ---- Rifampicin drug effects (Table 1) ----
    lemax <- fixed(log(0.0671))
    label("Maximum bacterial killing rate constant (1/h)") # Table 1: Emax = 0.0671 h^-1 (FIX); Figure S9

    lec50_fast <- log(4.87)
    label("Rifampicin EC50 against fast-growing bacteria after IV infection (mg/L)") # Table 1: EC50-F_IV = 4.87 mg/L

    lec50_slow <- log(60.2)
    label("Rifampicin EC50 against slow-growing bacteria after IV infection (mg/L)") # Table 1: EC50-S_IV = 60.2 mg/L

    cov_hda_ec50 <- 0.667
    label("High-dose aerosol infection multiplier on EC50 relative to IV (unitless)") # Table 1 footnote c: Theta_HDA-effect = 0.667

    cov_lda_ec50 <- 1.02
    label("Low-dose aerosol infection multiplier on EC50 relative to IV (unitless)") # Table 1 footnote d: Theta_LDA-effect = 1.02

    # ---- Residual error (Table 1) ----
    # No IIV estimated (mean literature data). PK exponential residual error (Supplement p. 5,
    # Figure S8) is not numerically tabulated in the paper; only CFU residual SD is reported.
    addSd <- 0.36
    label("Additive residual SD on log10 CFU per lung (unitless)") # Table 1: sigma = 0.36 log10 CFU/lung (SD verified against Figure 4 90% PI)
  })

  model({
    # 1. One-compartment oral PK (Rosenthal 2012 calibration, Figure S8)
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    Cc <- central / vc
    d/dt(auc_central) <- Cc

    # 2. Bacterial growth dynamics parameters (Verhulst two-state model, Equations 1, 5-8)
    knet_fast <- exp(lknet_fast)
    knet_slow <- exp(lknet_slow)
    bmax <- exp(lbmax)
    f0 <- exp(lf0)

    # 3. Rifampicin potency with infection-route covariate effects (Table 1 footnotes c-d)
    emax <- exp(lemax)
    route_mult <- 1 +
      (cov_hda_ec50 - 1) * INOC_ROUTE_AEROSOL_HIGHDOSE +
      (cov_lda_ec50 - 1) * INOC_ROUTE_AEROSOL_LOWDOSE
    ec50_fast <- exp(lec50_fast) * route_mult
    ec50_slow <- exp(lec50_slow) * route_mult

    # 4. Two-state M. tuberculosis ODEs driven by daily average Css,av (Equations 9-10)
    # Note: published Equation 10 prints knetF in dS/dt as a typographical error for knetS;
    # Equation 6 and numerical reproduction of Figures 4 and 6 confirm knetS.
    total_bact <- fbugs + sbugs
    growth <- 1 - total_bact / bmax
    kfs <- knet_fast * total_bact / bmax
    ksf <- knet_slow * total_bact / bmax

    kill_fast <- emax * CSS_RIFAMPICIN / (ec50_fast + CSS_RIFAMPICIN)
    kill_slow <- emax * CSS_RIFAMPICIN / (ec50_slow + CSS_RIFAMPICIN)

    fbugs(0) <- f0
    sbugs(0) <- 0

    d/dt(fbugs) <- (knet_fast * growth - kill_fast) * fbugs - kfs * fbugs + ksf * sbugs
    d/dt(sbugs) <- (knet_slow * growth - kill_slow) * sbugs + kfs * fbugs - ksf * sbugs

    # 5. Observation: log10 total CFU per lung (floored at 1 CFU = 0 log10 CFU/lung)
    log_cfu <- log10(max(fbugs + sbugs, 1))
    log_cfu ~ add(addSd)
  })
}
