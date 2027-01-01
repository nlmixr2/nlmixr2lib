Muliaditan_2022_bedaquiline_mouse <- function() {
  description <- paste(
    "Preclinical (BALB/c mouse). Sequential population PK/PD drug-disease model for",
    "bedaquiline against Mycobacterium tuberculosis H37Rv in BALB/c mouse lungs: a",
    "two-compartment first-order-absorption oral PK model (fitted to Tasneen 2011",
    "single-dose serum profiles with ka from Irwin 2016, fixed during PD estimation)",
    "paired with a two-state Verhulst bacterial growth dynamics model (fast- and",
    "slow-growing subpopulations with density-dependent inter-state transfer) driven",
    "by daily average steady-state serum concentration CSS_BEDAQUILINE (= AUC0-24 / 24 h),",
    "with Emax killing against both subpopulations following aerosol infection."
  )
  reference <- paste(
    "Muliaditan M, Della Pasqua O. (2022).",
    "Bacterial growth dynamics and pharmacokinetic-pharmacodynamic relationships of",
    "rifampicin and bedaquiline in BALB/c mice.",
    "Br J Pharmacol 179(6):1251-1263.",
    "doi:10.1111/bph.15688. PMID: 34599506. PMCID: PMC9303191.",
    "Supporting Information (Tables S1-S3, Figures S1-S9).",
    "Ka fixed to Irwin et al. (2016) as cited in Table 1 footnote b.",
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
    CSS_BEDAQUILINE = list(
      description = "Daily average steady-state bedaquiline serum concentration (Css,av = AUC0-24 / 24 h) driving antibacterial killing in Equations 9-10.",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying piecewise-constant daily exposure metric in mg/L (= ug/mL).",
        "Compute per 24 h interval from the model's two-compartment PK solve as",
        "diff(auc_central) / 24 (using 20 g mouse body weight so a 25 mg/kg dose is",
        "500 ug) and supply with covsInterpolation = 'locf', preserving bedaquiline",
        "accumulation and weekend carryover under 5-days-per-week dosing. Set to 0",
        "during the pre-treatment incubation period and in untreated control arms."
      ),
      source_name = "Css,av"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "bedaquiline",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "bedaquiline",
      units = "ug",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "bedaquiline",
      units = "ug",
      specimen = "serum",
      verified = TRUE
    ),
    auc_central = list(
      analyte = "bedaquiline",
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
    n_studies = 5L,
    weight_median = "20 g (0.02 kg assumed typical BALB/c mouse weight for mg/kg to ug conversion; verified against Figure S8)",
    disease_state = "Pulmonary Mycobacterium tuberculosis H37Rv infection in BALB/c mice (high-dose aerosol inoculation).",
    dose_range = "Oral bedaquiline 12.5 or 25 mg/kg/day (250 or 500 ug/day per 20 g mouse), 5 days/week for 4 weeks (Tasneen 2015) or 6 weeks (Gupta 2015) following a 2-week untreated incubation period; PK calibrated at 25 mg/kg single dose (Tasneen 2011).",
    notes = paste(
      "Digitised literature mean data from BALB/c mouse studies (Methods and Table S3):",
      "untreated bacterial growth from Zhang 2012 (N=3/timepoint) and regrowth from",
      "Swanson 2016 (N=4-5/timepoint); bedaquiline single-dose PK from Tasneen 2011",
      "(3-5 mice/timepoint); bedaquiline time-kill pooled from Gupta 2015 (6 weeks,",
      "0/12.5/25 mg/kg) and Tasneen 2015 (4 weeks, 0/25 mg/kg). Because only mean",
      "profiles were available, no inter-individual variability was estimated."
    )
  )

  ini({
    # ---- Bedaquiline PK (Table 1 footnotes a-b: fixed during PKPD estimation) ----
    # Fitted to Tasneen 2011 mean single-dose serum profile (Figure S8, 25 mg/kg).
    # Dose in ug (20 g mouse: 25 mg/kg = 500 ug), V in mL, CL/Q in mL/h -> Cc in ug/mL (= mg/L).
    lka <- fixed(log(5.39))
    label("First-order oral absorption rate constant, from Irwin 2016 (1/h)") # Table 1: Ka = 5.39 h^-1, footnotes a & b

    lcl <- fixed(log(24.4))
    label("Apparent oral clearance (mL/h)") # Table 1: CL/F = 24.4 mL/h, footnote a

    lvc <- fixed(log(312))
    label("Apparent central volume of distribution (mL)") # Table 1: Vc/F = 312 mL, footnote a

    lq <- fixed(log(9.95))
    label("Apparent inter-compartmental clearance (mL/h)") # Table 1: Q/F = 9.95 mL/h, footnote a

    lvp <- fixed(log(298))
    label("Apparent peripheral volume of distribution (mL)") # Table 1: Vp/F = 298 mL, footnote a

    # ---- Two-state Verhulst bacterial growth dynamics (Table 1 footnote a, Table S2) ----
    # Default experiment-specific BMAX and Inoculum are from Gupta 2015 (note: Table 1
    # transposed the BMAX = 1.36 and Inoculum = 6.41 cells in the bedaquiline column;
    # Figure 5 and Figure S7 right panel confirm Inoculum = 1.36 and BMAX = 6.41 log10 CFU/lung).
    # For Tasneen 2015 (Table S3), override via ini(lbmax = log(10^6.55), lf0 = log(10^2.44)).
    lknet_fast <- fixed(log(0.0272))
    label("Net growth rate constant of fast-growing M. tuberculosis (1/h)") # Table 1 & Table S2: knetF = 0.0272 h^-1 (MGT 25 h), footnote a

    lknet_slow <- fixed(log(0.00068))
    label("Net growth rate constant of slow-growing M. tuberculosis (1/h)") # Table 1 & Table S2: knetS = 0.00068 h^-1 (MGT 42 days), footnote a

    lbmax <- fixed(log(10^6.41))
    label("Bacterial carrying capacity per lung in Gupta 2015 experiment (CFU)") # Table 1 (un-transposed from Inoculum row; verified against Figure 5 and Figure S7): BMAX = 6.41 log10 CFU/lung

    lf0 <- fixed(log(10^1.36))
    label("Initial fast-growing bacterial inoculum per lung in Gupta 2015 experiment (CFU)") # Table 1 (un-transposed from BMAX row; verified against Figure 5 and Figure S7): Inoculum = 1.36 log10 CFU/lung

    # ---- Bedaquiline drug effects (Table 1; pooled Gupta 2015 + Tasneen 2015, HDA) ----
    lemax <- fixed(log(0.0671))
    label("Maximum bacterial killing rate constant (1/h)") # Table 1: Emax = 0.0671 h^-1 (FIX); Figure S9

    lec50_fast <- log(0.192)
    label("Bedaquiline EC50 against fast-growing bacteria after HDA infection (mg/L)") # Table 1: EC50-F_HDA = 0.192 mg/L

    lec50_slow <- log(3.04)
    label("Bedaquiline EC50 against slow-growing bacteria after HDA infection (mg/L)") # Table 1: EC50-S_HDA = 3.04 mg/L

    # ---- Residual error (Table 1) ----
    # No IIV estimated (mean literature data). PK exponential residual error (Supplement p. 5,
    # Figure S8) is not numerically tabulated in the paper; only CFU residual SD is reported.
    addSd <- 0.31
    label("Additive residual SD on log10 CFU per lung (unitless)") # Table 1: sigma = 0.31 log10 CFU/lung (SD verified against Figure 5 90% PI)
  })

  model({
    # 1. Two-compartment oral PK (Tasneen 2011 calibration, Figure S8)
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    Cc <- central / vc
    d/dt(auc_central) <- Cc

    # 2. Bacterial growth dynamics parameters (Verhulst two-state model, Equations 1, 5-8)
    knet_fast <- exp(lknet_fast)
    knet_slow <- exp(lknet_slow)
    bmax <- exp(lbmax)
    f0 <- exp(lf0)

    # 3. Bedaquiline potency (Table 1, HDA infection route)
    emax <- exp(lemax)
    ec50_fast <- exp(lec50_fast)
    ec50_slow <- exp(lec50_slow)

    # 4. Two-state M. tuberculosis ODEs driven by daily average Css,av (Equations 9-10)
    # Note: published Equation 10 prints knetF in dS/dt as a typographical error for knetS;
    # Equation 6 and numerical reproduction of Figure 5 confirm knetS.
    total_bact <- fbugs + sbugs
    growth <- 1 - total_bact / bmax
    kfs <- knet_fast * total_bact / bmax
    ksf <- knet_slow * total_bact / bmax

    kill_fast <- emax * CSS_BEDAQUILINE / (ec50_fast + CSS_BEDAQUILINE)
    kill_slow <- emax * CSS_BEDAQUILINE / (ec50_slow + CSS_BEDAQUILINE)

    fbugs(0) <- f0
    sbugs(0) <- 0

    d/dt(fbugs) <- (knet_fast * growth - kill_fast) * fbugs - kfs * fbugs + ksf * sbugs
    d/dt(sbugs) <- (knet_slow * growth - kill_slow) * sbugs + kfs * fbugs - ksf * sbugs

    # 5. Observation: log10 total CFU per lung (floored at 1 CFU = 0 log10 CFU/lung)
    log_cfu <- log10(max(fbugs + sbugs, 1))
    log_cfu ~ add(addSd)
  })
}
