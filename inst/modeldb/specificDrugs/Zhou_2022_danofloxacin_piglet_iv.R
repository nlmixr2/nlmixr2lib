Zhou_2022_danofloxacin_piglet_iv <- function() {
  description <- paste0(
    "Preclinical (pig, crossbred piglet, Duroc x Landrace x Yorkshire). ",
    "Two-compartment intravenous pharmacokinetic model for danofloxacin in healthy piglets ",
    "receiving a single 2.5 mg/kg IV bolus dose (Zhou 2022 Table 1, IV route column; Figure 3). ",
    "Zhou 2022 fitted each of 12 piglets in a two-period IV/IM crossover study in WinNonlin 5.2 ",
    "(two-compartment model selected by AIC for IV; one-compartment first-order absorption model ",
    "for IM, packaged separately as Zhou_2022_danofloxacin_piglet_im) and reported the IV fit in ",
    "biexponential macro-constant form C(t) = A * exp(-alpha * t) + B * exp(-beta * t) with ",
    "mean +/- SD values A = 1.12 +/- 0.68 mg/L, alpha = 4.44 +/- 2.24 1/h, B = 1.67 +/- 0.89 mg/L, ",
    "and beta = 0.20 +/- 0.05 1/h. Here (cl, vc, q, vp) are derived algebraically from those four ",
    "published macro-constants at the 2.5 mg/kg dose so the ODE reproduces C(t) identically: ",
    "vc = 0.89606 L/kg, vp = 0.51636 L/kg, cl = 0.29062 L/h/kg, q = 1.41375 L/h/kg (giving ",
    "AUC0-inf = 8.60 mg*h/L vs Table 1 mean 9.39 +/- 5.79 mg*h/L, and T1/2beta = 3.47 h vs ",
    "Table 1 mean 3.76 +/- 1.00 h). Dose and volumes are body-weight normalised (amt in mg/kg, ",
    "Cc in mg/L). Because Zhou 2022 fitted individual animals rather than a mixed-effects ",
    "population model and reported no residual error SD, there are no eta parameters and addSd ",
    "is held at 0 for typical-value simulation. Sibling models from the same paper: ",
    "Zhou_2022_danofloxacin_piglet_im, Zhou_2022_danofloxacin_Pmultocida, ",
    "Zhou_2022_danofloxacin_Hparasuis."
  )
  reference <- paste(
    "Zhou Y-F, Sun Z, Wang R-L, Li J-G, Niu C-Y, Li X-A, Feng Y-Y, Sun J, Liu Y-H, Liao X-P. (2022).",
    "Comparison of PK/PD Targets and Cutoff Values for Danofloxacin Against Pasteurella multocida",
    "and Haemophilus parasuis in Piglets.",
    "Frontiers in Veterinary Science 9:811967.",
    "doi:10.3389/fvets.2022.811967. PMID: 35187143. PMCID: PMC8847440.",
    "PK parameters: Table 1 (IV route column), Figure 3, and Supplementary Data Sheet 5.",
    sep = " "
  )
  vignette <- "Zhou_2022_danofloxacin_piglet"
  dosing <- c("central")
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "mg/L"
  )

  compartmentData <- list(
    central = list(
      analyte = "danofloxacin",
      units = "mg/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "danofloxacin",
      units = "mg/kg",
      specimen = "tissue",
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
    sampling = "Jugular vein blood into vacutainers without anticoagulant at 0, 0.08, 0.25, 0.5, 0.75, 1, 2, 4, 6, 8, 12, 24, 36, and 48 h post-dose (exact first sampling time 0.083 h in Supplementary Data Sheet 5); serum assayed by HPLC-ESI-MS/MS (linear 0.005-0.5 ug/mL, samples > 0.5 ug/mL diluted proportionally, LOQ 0.002 ug/mL, LOD 0.001 ug/mL, recovery 93.8-102.6%, intraday CV 3.72-7.99%, interday CV 5.33-9.73%; Supplementary Data Sheet 1)",
    regions = "China (South China Agricultural University, Guangzhou; piglets sourced from Jiahe Agricultural Stockbreeding Co., Qingyuan)",
    notes = paste0(
      "Animal ethics approval no. 2018014 (Animal Ethics Committee of South China Agricultural University). ",
      "Sex and age not reported. Individual piglet serum concentrations for both IV and IM periods are ",
      "tabulated in Supplementary Data Sheet 5. Table 1 IV route summary (mean +/- SD across n = 12): ",
      "A = 1.12 +/- 0.68 mg/L, alpha = 4.44 +/- 2.24 1/h, B = 1.67 +/- 0.89 mg/L, beta = 0.20 +/- 0.05 1/h, ",
      "T1/2alpha = 0.25 +/- 0.24 h, T1/2beta = 3.76 +/- 1.00 h, Vss = 1.90 +/- 1.22 L/kg, ",
      "Cl = 0.39 +/- 0.27 L/kg/h, AUCinfinity = 9.39 +/- 5.79 mg*h/L. ",
      "Porcine serum protein binding cited as 44% (fu = 0.56)."
    )
  )

  ini({
    # =================================================================
    # Two-compartment IV disposition -- DERIVED algebraically from
    # Zhou 2022 Table 1, IV route column macro-constants at Dose = 2.5 mg/kg:
    #   A = 1.12 mg/L, alpha = 4.44 1/h, B = 1.67 mg/L, beta = 0.20 1/h
    # Exact two-compartment IV bolus identities:
    #   vc  = Dose / (A + B) = 2.5 / (1.12 + 1.67) = 0.896057 L/kg
    #   k21 = (A*beta + B*alpha) / (A + B) = 2.737921 1/h
    #   k10 = alpha * beta / k21 = 0.324334 1/h
    #   k12 = alpha + beta - k21 - k10 = 1.577745 1/h
    #   cl  = vc * k10 = 0.290622 L/h/kg
    #   q   = vc * k12 = 1.413750 L/h/kg
    #   vp  = vc * k12 / k21 = 0.516359 L/kg
    # These reproduce C(t) = 1.12*exp(-4.44*t) + 1.67*exp(-0.20*t) exactly
    # (AUC0-inf = A/alpha + B/beta = 8.602 mg*h/L vs Table 1 mean 9.39;
    # T1/2beta = ln(2)/0.20 = 3.466 h vs Table 1 mean 3.76 h). The differences
    # from Table 1 mean Cl (0.39) and Vss (1.90) reflect Jensen's inequality
    # across per-piglet arithmetic means (see vignette).
    # =================================================================
    lcl <- log(0.29062)
    label("Systemic clearance derived from Table 1 IV macro-constants (L/h/kg)") # DERIVED from Zhou 2022 Table 1 IV: A=1.12 mg/L, alpha=4.44 1/h, B=1.67 mg/L, beta=0.20 1/h at Dose=2.5 mg/kg
    lvc <- log(0.89606)
    label("Central volume of distribution derived from Table 1 IV macro-constants (L/kg)") # DERIVED from Zhou 2022 Table 1 IV: vc = 2.5 / (1.12 + 1.67) = 0.89606 L/kg
    lq <- log(1.41375)
    label("Intercompartmental clearance derived from Table 1 IV macro-constants (L/h/kg)") # DERIVED from Zhou 2022 Table 1 IV: q = vc * k12 = 1.41375 L/h/kg
    lvp <- log(0.51636)
    label("Peripheral volume of distribution derived from Table 1 IV macro-constants (L/kg)") # DERIVED from Zhou 2022 Table 1 IV: vp = vc * k12 / k21 = 0.51636 L/kg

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
    cl <- exp(lcl)
    vc <- exp(lvc)
    q  <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment IV model (Zhou 2022 Table 1, IV route; Figure 3).
    # Dose amt in mg/kg into central; vc in L/kg gives Cc in mg/L (= ug/mL).
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
