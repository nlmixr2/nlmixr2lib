Sun_2020_ceftiofur_pk <- function() {
  description <- paste0(
    "Veterinary (pig). Two-compartment pharmacokinetic model with first-order intramuscular ",
    "absorption for ceftiofur, measured as its active metabolite desfuroylceftiofur (DFC), in ",
    "plasma of healthy crossbred piglets after a single 5 mg/kg intramuscular dose of 5% ",
    "ceftiofur hydrochloride (Sun 2020, Additional file 1: Table 1). Ceftiofur is rapidly ",
    "metabolised to DFC in swine (intravenous half-life about 10 min), so plasma DFC ",
    "concentrations represent total active ceftiofur exposure. Sun 2020 fitted each pig (n = 6) ",
    "individually in WinNonlin 5.2.1 and reported the arithmetic mean +/- SD of the micro-rate ",
    "constants (K01 = 1.92 1/h, K10 = 0.09 1/h, K12 = 0.25 1/h, K21 = 0.20 1/h; printed with ",
    "unit 'h' in Additional file 1: Table 1, verified as 1/h from alpha = 0.504 vs 0.5 1/h, ",
    "beta = 0.0357 vs 0.03 1/h and Tmax = 1.15 vs 0.66-2 h) and apparent clearance ",
    "(CL/F = 0.015 L/h/kg). Apparent central volume is derived inside model() as ",
    "vc = cl / kel = 0.1667 L/kg rather than using the printed VZ/F = 0.20 +/- 0.08 L/kg ",
    "(which reflects Jensen's inequality on per-pig CL_i/K10_i means); this parameterisation ",
    "preserves all four reported rate constants and CL/F verbatim and matches the published ",
    "Cmax (21.0 vs 20.3 ug/mL), AUC0-inf (333 vs 364 ug*h/mL), terminal half-life ",
    "(19.4 vs 21.8 h in Additional file 1 and 19.5 h in Table 2) and Figure 4 plasma profile. ",
    "All amounts and volumes are normalised to body weight (dosing in mg/kg, volumes in L/kg, ",
    "clearance in L/h/kg, concentration in ug/mL = mg/L). Neither between-animal variability ",
    "components nor a residual-error SD was estimated (only means +/- SD across individual ",
    "fits are reported), so there are no eta parameters and addSd is held at 0 for typical-value ",
    "simulation. Sibling model: Sun_2020_ceftiofur_pkpd (ex vivo inhibitory sigmoid Emax ",
    "PK/PD-integration model against Actinobacillus pleuropneumoniae BW39)."
  )
  reference <- paste(
    "Sun D, Mi K, Hao H, Xie S, Chen D, Huang L. (2020).",
    "Optimal regimens based on PK/PD cutoff evaluation of ceftiofur against",
    "Actinobacillus pleuropneumoniae in swine.",
    "BMC Veterinary Research 16:366.",
    "doi:10.1186/s12917-020-02589-9. PMID: 32993661. PMCID: PMC7526406.",
    "Compartmental PK parameters from Additional file 1: Table 1;",
    "non-compartmental PK summary from Table 2; plasma concentration-time profile from Figure 4.",
    sep = " "
  )
  vignette <- "Sun_2020_ceftiofur"
  dosing <- c("depot")
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL"
  )

  compartmentData <- list(
    depot = list(
      analyte = "ceftiofur",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "desfuroylceftiofur",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "desfuroylceftiofur",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "pig (crossbred piglet, Duroc x Landrace x Yorkshire)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "6 weeks old at purchase, acclimatised for 1 week before experiment",
    weight_range = "15 +/- 2 kg (mean +/- SD)",
    sex_female_pct = 0,
    disease_state = "Healthy (castrated crossbred piglets)",
    dose_range = "Single 5 mg/kg body weight intramuscular neck injection of 5% ceftiofur hydrochloride (Pfizer Animal Health, Canada)",
    sampling = paste0(
      "5 mL jugular-vein blood at 0, 0.33, 0.66, 1, 1.5, 2, 3, 5, 8, 12, 24, 36, 48, 72 and 96 h; ",
      "plasma assayed for desfuroylceftiofur (DFC) by HPLC-UV at 266 nm (LOD 0.03 ug/mL, ",
      "LOQ 0.08 ug/mL, linear range 0.1-50 ug/mL, recovery 82.95-84.38%)"
    ),
    regions = "China (Huazhong Agricultural University, Wuhan, Hubei)",
    notes = paste0(
      "IACUC approval HZAUSW-2016-007 (Huazhong Agricultural University). Housing at 18-25 C and ",
      "45-65% relative humidity. Plasma protein binding of ceftiofur/DFC in swine taken as 70% ",
      "(fu = 0.30, EMA Naxcel EPAR) for the paper's dose-estimation equation. Both non-compartmental ",
      "(Table 2) and two-compartment (Additional file 1: Table 1) analyses were performed in ",
      "WinNonlin 5.2.1; the ex vivo sigmoid Emax PD model is packaged separately as ",
      "Sun_2020_ceftiofur_pkpd."
    )
  )

  ini({
    # =================================================================
    # Sun 2020 Additional file 1: Table 1 -- two-compartment IM PK fit
    # (WinNonlin 5.2.1, mean +/- SD across n = 6 healthy piglets)
    # =================================================================
    # Additional file 1: Table 1 prints unit 'h' for K01, K10, K12 and
    # K21; these are WinNonlin micro-rate constants in 1/h (verified by
    # macro-constants alpha = 0.504 vs 0.5 +/- 0.35 1/h, beta = 0.0357
    # vs 0.03 +/- 0.01 1/h, and Tmax = 1.15 h within 0.66-2 h).
    lka <- log(1.92)
    label("First-order intramuscular absorption rate constant K01 (1/h)") # Sun 2020 Additional file 1 Table 1, K01 = 1.92 +/- 0.7 (unit printed as h; rate constant in 1/h)

    lcl <- log(0.015)
    label("Apparent plasma clearance CL/F (L/h/kg)") # Sun 2020 Additional file 1 Table 1, CL/F = 0.015 +/- 0 L/kg/h

    lkel <- log(0.09)
    label("Central elimination rate constant K10 (1/h)") # Sun 2020 Additional file 1 Table 1, K10 = 0.09 +/- 0.03 (unit printed as h; rate constant in 1/h)

    lk12 <- log(0.25)
    label("Central-to-peripheral distribution rate constant K12 (1/h)") # Sun 2020 Additional file 1 Table 1, K12 = 0.25 +/- 0.22 (unit printed as h; rate constant in 1/h)

    lk21 <- log(0.20)
    label("Peripheral-to-central distribution rate constant K21 (1/h)") # Sun 2020 Additional file 1 Table 1, K21 = 0.20 +/- 0.12 (unit printed as h; rate constant in 1/h)

    # =================================================================
    # Residual error -- not reported
    # =================================================================
    # Sun 2020 reports only mean +/- SD of per-pig WinNonlin estimates,
    # with no residual error model; held at zero for deterministic
    # typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on plasma desfuroylceftiofur; not reported in Sun 2020 (ug/mL)") # Sun 2020 Additional file 1 Table 1 reports no residual SD
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    # Apparent central volume of distribution V1/F = (CL/F) / K10 (L/kg).
    # Equals 0.1667 L/kg at typical values (vs printed mean VZ/F = 0.20 +/- 0.08 L/kg;
    # see vignette Assumptions and deviations for the Jensen's-inequality comparison).
    vc <- cl / kel

    # Two-compartment extravascular ODE system (amounts in mg/kg)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Plasma desfuroylceftiofur concentration: (mg/kg) / (L/kg) = mg/L = ug/mL
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
