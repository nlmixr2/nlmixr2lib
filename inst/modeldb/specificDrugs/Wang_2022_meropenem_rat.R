Wang_2022_meropenem_rat <- function() {
  description <- paste0(
    "Preclinical (rat). One-compartment subcutaneous PK model of meropenem in ",
    "neutropenic Sprague-Dawley rats with Pseudomonas aeruginosa intra-abdominal ",
    "sepsis, with first-order absorption (Ka), linear first-order elimination (Ke), ",
    "and apparent whole-blood volume of distribution (Vd). Outputs total whole-blood ",
    "concentration (Cc) and unbound plasma concentration (Cu = Cc * fu / bpr) via ",
    "Equation 1 using measured rat plasma protein binding (PPB = 15%, fu = 0.85) and ",
    "blood-to-plasma ratio (BPR = 0.65). Mean parameters only; no IIV or residual ",
    "error reported (Wang 2022)."
  )
  reference <- paste(
    "Wang Y, Liu L, Wu Q, Yin Q, Xie F.",
    "Defining Exposure Predictors of Meropenem That Are Associated with Improved Survival for Severe Bacterial Infection: A Preclinical PK/PD Study in Sepsis Rat Model.",
    "Antibiotics (Basel). 2022;11(11):1660.",
    "doi:10.3390/antibiotics11111660.",
    "PMCID: PMC9686672. PMID: 36421304.",
    sep = " "
  )
  vignette <- "Wang_2022_meropenem_rat"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot")

  covariateData <- list()

  compartmentData <- list(
    depot   = list(analyte = "meropenem", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "meropenem", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species        = "rat (Sprague-Dawley)",
    n_subjects     = 6L,
    n_studies      = 1L,
    weight_range   = "180-220 g",
    sex_female_pct = 50,
    organism       = "Pseudomonas aeruginosa ATCC 9027 (meropenem MIC = 0.125 mg/L, CLSI agar dilution; QC strain ATCC 27853 MIC = 0.5 mg/L)",
    disease_state  = "Neutropenic Sprague-Dawley rats (cyclophosphamide 100 mg/kg IP day 0 + 75 mg/kg IP day 4) with intra-abdominal sepsis induced on day 5 by IP injection of 1e7 CFU P. aeruginosa ATCC 9027",
    dose_range     = "100 mg/kg single SC dose (20 mg for a 200 g rat) 2 h post-infection for PK estimation (n = 6); 50-75 mg/kg SC q2h-q6h for 12 h in PK/PD efficacy and verification cohorts (n = 12/group, 6 sampled per time point)",
    regions        = "China (Central South University, Changsha; Hunan SJA Laboratory Animal Co., Ltd.)",
    sampling       = "Tail-vein whole blood (10 uL) at 0.083, 0.167, 0.5, 1, 1.5, 2, and 4 h post-dose (PK study, UPLC-PDA calibration 0.3-150 ug/mL); 0.083, 0.5, 1.5 h after first dose and 0.167, 1, 2 h after last dose (PK/PD verification, Table S1)",
    notes          = "Compartmental modeling fitted to measured tail-vein whole-blood concentrations in Phoenix WinNonlin 8.1 (Section 4.5); only mean values of Vd, Ka, and Ke are reported (Section 2.3), with no SD, IIV, or residual error. Rat plasma protein binding (PPB = 15%, ultrafiltration at 10 ug/mL, n = 3) and blood-to-plasma ratio (BPR = 0.65, incubated rat blood) were measured separately (Sections 4.4-4.5)."
  )

  ini({
    # Structural PK parameters -- Wang 2022 Section 2.3 (mean WinNonlin 8.1
    # estimates fitted to whole-blood meropenem concentrations after a single
    # 100 mg/kg SC dose in n = 6 neutropenic sepsis Sprague-Dawley rats,
    # 180-220 g). Doses are supplied in mg (e.g., 15 mg for 75 mg/kg in a
    # 200 g rat) so central / vc gives concentration in mg/L.
    lka  <- log(3.602); label("First-order subcutaneous absorption rate constant Ka (1/h)")       # Section 2.3: mean Ka = 3.602 h^-1
    lkel <- log(3.212); label("First-order elimination rate constant Ke (1/h)")                   # Section 2.3: mean Ke = 3.212 h^-1
    lvc  <- log(0.326); label("Apparent central volume of distribution Vd in whole blood (L)")    # Section 2.3: mean Vd = 0.326 L

    # Blood-to-plasma ratio and plasma unbound fraction -- measured in rats
    # (Sections 4.4-4.5) and used in Equation 1 to convert total whole-blood
    # concentration to free plasma concentration: Cfree = Ctotal / BPR * (1 - PPB).
    bpr <- fixed(0.65); label("Blood-to-plasma concentration ratio BPR in rats (unitless)")       # Section 4.5: measured BPR = 0.65
    fu  <- fixed(0.85); label("Fraction of meropenem unbound in rat plasma, 1 - PPB (fraction)")  # Section 4.5: measured PPB = 15% -> fu = 1 - 0.15 = 0.85

    # Residual error -- not reported in Wang 2022 (Phoenix WinNonlin two-stage
    # mean parameters only; no IIV or RUV published). Set to 0 for deterministic
    # typical-profile simulation matching the paper's R 4.2.0 regimen design.
    propSd    <- fixed(0); label("Proportional residual error on total whole-blood Cc; not reported (fraction)")  # Not reported in Wang 2022
    propSd_Cu <- fixed(0); label("Proportional residual error on unbound plasma Cu; not reported (fraction)")     # Not reported in Wang 2022
  })

  model({
    ka  <- exp(lka)
    kel <- exp(lkel)
    vc  <- exp(lvc)

    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # Total whole-blood meropenem concentration (mg/L)
    Cc <- central / vc
    # Unbound plasma meropenem concentration via Equation 1 (mg/L):
    # Cfree = Ctotal / BPR * (1 - PPB) = Cc * fu / bpr
    Cu <- Cc * fu / bpr

    Cc ~ prop(propSd)
    Cu ~ prop(propSd_Cu)
  })
}
