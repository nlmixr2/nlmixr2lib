Zhou_2022_danofloxacin_piglet_im <- function() {
  description <- paste0(
    "Preclinical (pig, crossbred piglet, Duroc x Landrace x Yorkshire). ",
    "One-compartment intramuscular pharmacokinetic model with first-order absorption for ",
    "danofloxacin in healthy piglets receiving a single 2.5 mg/kg IM dose (Zhou 2022 Table 1, ",
    "IM route column; Figure 3). Zhou 2022 fitted each of 12 piglets in a two-period IV/IM ",
    "crossover study in WinNonlin 5.2 (one-compartment first-order absorption model selected ",
    "by AIC for IM; two-compartment model for IV, packaged separately as ",
    "Zhou_2022_danofloxacin_piglet_iv). Directly reported Table 1 IM parameters (mean +/- SD): ",
    "Ka = 4.99 +/- 5.08 1/h, Kel = 0.21 +/- 0.12 1/h, F = 95.2 +/- 21.9%, and ",
    "AUCinfinity = 8.17 +/- 3.51 mg*h/L. Because Table 1 does not print V/F or CL/F for the IM ",
    "fit, clearance and volume are derived from the reported F, Dose (2.5 mg/kg), AUCinfinity, ",
    "and Kel: cl = F * Dose / AUCinfinity = 0.29131 L/h/kg (CL/F = 0.30600 L/h/kg) and ",
    "vc = cl / Kel = 1.38719 L/kg (V/F = 1.45714 L/kg), matching the IV clearance (0.29062 L/h/kg) ",
    "and steady-state volume (1.4124 L/kg) to within 2% and reproducing Table 1 Ka, Kel, F, and ",
    "AUCinfinity simultaneously. Dose into `depot` in mg/kg; Cc is in mg/L. Because Zhou 2022 ",
    "reported per-animal means +/- SD with no mixed-effects variance components or residual SD, ",
    "there are no eta parameters and addSd is held at 0 for typical-value simulation. Sibling ",
    "models from the same paper: Zhou_2022_danofloxacin_piglet_iv, ",
    "Zhou_2022_danofloxacin_Pmultocida, Zhou_2022_danofloxacin_Hparasuis."
  )
  reference <- paste(
    "Zhou Y-F, Sun Z, Wang R-L, Li J-G, Niu C-Y, Li X-A, Feng Y-Y, Sun J, Liu Y-H, Liao X-P. (2022).",
    "Comparison of PK/PD Targets and Cutoff Values for Danofloxacin Against Pasteurella multocida",
    "and Haemophilus parasuis in Piglets.",
    "Frontiers in Veterinary Science 9:811967.",
    "doi:10.3389/fvets.2022.811967. PMID: 35187143. PMCID: PMC8847440.",
    "PK parameters: Table 1 (IM route column), Figure 3, and Supplementary Data Sheet 5.",
    sep = " "
  )
  vignette <- "Zhou_2022_danofloxacin_piglet"
  dosing <- c("depot")
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "mg/L"
  )

  compartmentData <- list(
    depot = list(
      analyte = "danofloxacin",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "danofloxacin",
      units = "mg/kg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "pig (crossbred piglet, Duroc x Landrace x Yorkshire)",
    n_subjects = 12L,
    n_studies = 1L,
    weight_range = "9.3 +/- 1.9 kg (mean +/- SD)",
    disease_state = "Healthy (uninfected piglets)",
    dose_range = "Single 2.5 mg/kg body weight danofloxacin injectable solution (lot no. 190201; Hainan Yuqi Pharmaceutical Co.) given IV and IM",
    design = "Two-period crossover study in 12 healthy piglets receiving 2.5 mg/kg IV and 2.5 mg/kg IM; feed and water ad libitum",
    sampling = "Jugular vein blood into vacutainers without anticoagulant at 0, 0.08, 0.25, 0.5, 0.75, 1, 2, 4, 6, 8, 12, 24, 36, and 48 h post-dose (exact first sampling time 0.083 h in Supplementary Data Sheet 5); serum assayed by HPLC-ESI-MS/MS (linear 0.005-0.5 ug/mL, LOQ 0.002 ug/mL, LOD 0.001 ug/mL; Supplementary Data Sheet 1)",
    regions = "China (South China Agricultural University, Guangzhou; piglets sourced from Jiahe Agricultural Stockbreeding Co., Qingyuan)",
    notes = paste0(
      "Animal ethics approval no. 2018014 (Animal Ethics Committee of South China Agricultural University). ",
      "Sex and age not reported. Individual piglet serum concentrations and individual F% values are ",
      "tabulated in Supplementary Data Sheet 5. Table 1 IM route summary (mean +/- SD across n = 12): ",
      "Ka = 4.99 +/- 5.08 1/h, Kel = 0.21 +/- 0.12 1/h, T1/2Kel = 4.18 +/- 1.81 h, ",
      "T1/2Ka = 0.29 +/- 0.20 h, AUCinfinity = 8.17 +/- 3.51 mg*h/L, Tmax = 1.04 +/- 0.52 h, ",
      "Cmax = 1.19 +/- 0.55 mg/L, F = 95.2 +/- 21.9%. Porcine serum protein binding cited as 44% (fu = 0.56)."
    )
  )

  ini({
    # =================================================================
    # One-compartment IM model -- Zhou 2022 Table 1, IM route column
    # =================================================================
    # Directly reported: Ka = 4.99 1/h, Kel = 0.21 1/h, F = 95.2%,
    # AUCinfinity = 8.17 mg*h/L at Dose = 2.5 mg/kg.
    # Derived exact one-compartment identities:
    #   CL/F = Dose / AUCinfinity = 2.5 / 8.17 = 0.30600 L/h/kg
    #   cl   = F * CL/F = 0.952 * 0.30600 = 0.29131 L/h/kg
    #   vc   = cl / Kel = 0.29131 / 0.21 = 1.38719 L/kg (V/F = 1.45714 L/kg)
    # Check: kel = cl / vc = 0.21000 1/h (exact Table 1 Kel);
    # AUC0-inf = F * Dose / cl = 8.1700 mg*h/L (exact Table 1 AUCinfinity).
    lka <- log(4.99)
    label("Intramuscular first-order absorption rate constant Ka (1/h)") # Zhou 2022 Table 1, IM route, Ka = 4.99 +/- 5.08 1/h
    lfdepot <- log(0.952)
    label("Intramuscular absolute bioavailability F (fraction)") # Zhou 2022 Table 1, IM route, F = 95.2 +/- 21.9%
    lcl <- log(0.29131)
    label("Clearance derived from Table 1 IM F, Dose, and AUCinfinity (L/h/kg)") # DERIVED from Zhou 2022 Table 1, IM route: cl = F * Dose / AUCinfinity = 0.952 * 2.5 / 8.17 = 0.29131 L/h/kg
    lvc <- log(1.38719)
    label("Volume of distribution derived from derived CL and Table 1 IM Kel (L/kg)") # DERIVED from Zhou 2022 Table 1, IM route: vc = cl / Kel = 0.29131 / 0.21 = 1.38719 L/kg; Table 1 Kel = 0.21 +/- 0.12 1/h

    # =================================================================
    # Residual error -- not reported
    # =================================================================
    # Zhou 2022 fitted individual piglets in WinNonlin 5.2 and reported
    # mean +/- SD of per-animal parameter estimates only, with no residual
    # error SD. Held at 0 for deterministic typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on serum danofloxacin; not reported in Zhou 2022 (mg/L)") # Zhou 2022 Table 1 reports mean +/- SD across 12 piglets only; no residual error SD
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)

    kel <- cl / vc

    # One-compartment IM model with first-order absorption (Zhou 2022
    # Table 1, IM route; Figure 3). Dose amt in mg/kg into depot.
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    f(depot) <- exp(lfdepot)

    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
