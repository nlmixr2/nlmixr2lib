Wang_2022_ponazuril_piglet <- function() {
  description <- paste0(
    "Preclinical (piglet). Two-compartment population PK model for ponazuril in suckling piglets ",
    "aged 10-14 days after a single 20 mg/kg oral or intravenous dose, with first-order oral ",
    "absorption, absolute oral bioavailability and Michaelis-Menten elimination from the central ",
    "compartment (Wang 2022, Phoenix NLME QRPEM fit of the pooled IV and oral data). Parameters ",
    "are per kg body weight: dose `depot` (oral) or `central` (IV bolus) in mg/kg. Between-animal ",
    "variability is on the central volume, Vmax and the intercompartmental clearance. The ",
    "multiplicative + additive residual error magnitudes were not reported and are FIXED at 0."
  )
  reference <- paste(
    "Wang W, Ma Y, Zhang Y, Nie J, Hu D, Yang W, Shen Y, Cui X, Ding H, Li L, Huang X. (2022).",
    "Pharmacokinetics, bioavailability, and excretion of ponazuril in piglets.",
    "Front Vet Sci 9:1054417. doi:10.3389/fvets.2022.1054417. PMCID: PMC9768325.",
    sep = " "
  )
  vignette <- "Wang_2022_ponazuril_piglet"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL"
  )
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "ponazuril", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ponazuril", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ponazuril", units = "mg/kg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "pig (Yorkshire x Laiwu suckling piglets)",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "10-14 days",
    weight_range = "3.36 +/- 0.32 kg (mean +/- SD over all 18 piglets of the study)",
    disease_state = "Healthy",
    dose_range = "Single 20 mg/kg ponazuril: 5% oral suspension (group A, n = 6) or 5% injection given intravenously (group B, n = 6)",
    sampling = "Anterior vena cava blood to 960 h (oral: 0.5-960 h; IV: 0.17-960 h; 15 samples each); plasma assayed by HPLC-UV at 255 nm (LOQ 0.1 ug/mL, linear 0.1-20 ug/mL)",
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = paste(
      "Six further piglets in metabolic cages received the same oral dose for a faecal and urinary",
      "excretion study (86.42 +/- 2.96% of the dose recovered in faeces and 0.31 +/- 0.08% in",
      "urine over 0-1020 h); those data were not part of the PK model. Sex was not reported.",
      "Animals were fed suckling-pig feed three times a day with artificial milk."
    )
  )

  ini({
    # Wang 2022 Table 3, QRPEM estimates (two-compartment model with
    # Michaelis-Menten elimination, Figure 1). Table 3 reports volumes and
    # clearances in mL/kg; they are converted to L/kg here so that the
    # central amount (mg/kg) over vc (L/kg) is in mg/L = ug/mL.
    lka <- log(0.041)
    label("First-order oral absorption rate constant Ka (1/h)") # Table 3, Ka = 0.041 1/h (CV 11.56%)
    lfdepot <- log(0.81)
    label("Absolute oral bioavailability F (fraction)") # Table 3, F = 81% (CV 10.00%)
    lvc <- log(0.611)
    label("Central volume of distribution V (L/kg)") # Table 3, V = 611 mL/kg (CV 22.96%)
    lvp <- log(0.124)
    label("Peripheral volume of distribution V2 (L/kg)") # Table 3, V2 = 124 mL/kg (CV 64.23%)
    lq <- log(0.00031)
    label("Intercompartmental clearance Cl2 (L/h/kg)") # Table 3, Cl2 = 0.31 mL/h/kg (CV 94.76%)
    lvmax <- log(0.083)
    label("Maximum Michaelis-Menten elimination rate Vm (mg/h/kg)") # Table 3, Vm = 0.083 mg/kg/h (CV 16.02%)
    lkm <- log(10.8)
    label("Michaelis-Menten constant Km (ug/mL)") # Table 3, Km = 10.8 ug/mL (CV 33.15%)

    # Between-animal variability, exponential (Methods Eq. 1). Table 3
    # footnote: BSV CV% = sqrt(exp(omega^2) - 1) * 100, so
    # omega^2 = log(1 + (CV/100)^2).
    etalvc ~ 0.00054744 # Table 3, BSV of V = 2.34%: log(1 + 0.0234^2)
    etalvmax ~ 8.1e-07 # Table 3, BSV of Vm = 0.09%: log(1 + 0.0009^2)
    etalq ~ 0.178628 # Table 3, BSV of Cl2 = 44.32%: log(1 + 0.4432^2)

    # Residual error: Methods name a multiplicative + additive model but the
    # paper reports neither magnitude.
    propSd <- fixed(0)
    label("Proportional residual SD on plasma ponazuril; not reported (fraction)") # Methods 'multiplicative + additive residual error model'; value not reported
    addSd <- fixed(0)
    label("Additive residual SD on plasma ponazuril; not reported (ug/mL)") # Methods 'multiplicative + additive residual error model'; value not reported
  })
  model({
    ka <- exp(lka)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    q <- exp(lq + etalq)
    vmax <- exp(lvmax + etalvmax)
    km <- exp(lkm)

    k12 <- q / vc
    k21 <- q / vp

    Cc <- central / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - vmax * Cc / (km + Cc) - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- exp(lfdepot)

    Cc ~ add(addSd) + prop(propSd)
  })
}
