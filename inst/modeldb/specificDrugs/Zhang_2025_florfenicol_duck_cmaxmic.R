Zhang_2025_florfenicol_duck_cmaxmic <- function() {
  description <- paste0(
    "Preclinical (duck, common shelduck, Tadorna tadorna). Inhibitory sigmoid Emax ",
    "PK/PD-index model for the in vivo antibacterial effect of florfenicol (FF) against ",
    "Riemerella anatipestifer strain CVCC3857 in a systemic shelduck infection model, ",
    "driven by the total plasma Cmax/MIC index. Zhang 2025 Materials and methods ",
    "('PK and PD analyses') parameterises the 24 h antibacterial effect as ",
    "E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N), where E is the SIGNED change in ",
    "bacterial count in log10 CFU/mL over 24 h (negative = net kill, positive = net growth) ",
    "and Ce is the PK/PD index Cmax/MIC. NOTE THE INVERTED PARAMETER LABELS RELATIVE TO ",
    "THIS PACKAGE: Zhang 2025 defines its Emax as the change in the untreated model group ",
    "(+0.51 log10 CFU/mL) and its E0 as the maximum antibacterial effect (-7.4 log10 CFU/mL). ",
    "This file maps the paper's Emax to the canonical e0 (effect at zero exposure) and the ",
    "paper's E0 to the canonical emax (maximal drug effect), writing the algebraically ",
    "identical E = e0 - (e0 - emax) * Ce^N / (EC50^N + Ce^N) without altering any numeric ",
    "value. Parameters from Zhang 2025 Table 3, Cmax/MIC column: e0 = 0.51 log10 CFU/mL, ",
    "emax = -7.4 log10 CFU/mL, EC50 = 29.35, Hill's slope N = 0.34 (R^2 = 0.930). ",
    "Evaluating the curve at the paper's published bactericidal target Cmax/MIC = 15.10 ",
    "returns E = -3.0000 log10 CFU/mL (exact inverse for E = -3 is 15.0989, matching 15.10 ",
    "to four significant figures). There is NO PK component: Zhang 2025 analysed plasma, ",
    "lung and liver florfenicol concentrations non-compartmentally in WinNonlin 6.1 ",
    "(Table 2) and published no compartmental PK model, so exposure enters via the canonical ",
    "covariate CMAX (total plasma peak concentration in ug/mL) divided by the ",
    "challenge-strain MIC (mic = 1 ug/mL, identical in broth and duck plasma). The model ",
    "predicts the signed 24 h change directly rather than integrating a single bacterial ",
    "compartment because the fitted PD data pool seven anatomical matrices (blood, heart, ",
    "liver, spleen, lung, kidney and brain) whose pre-treatment burdens span 4.38 to ",
    "7.67 log10 CFU/mL (Figure 2). Neither between-subject variability nor a residual SD ",
    "was reported (Table 3 prints R^2 only), so no eta parameters are present and addSd is ",
    "held at 0 for deterministic typical-value simulation. Sibling model from the same ",
    "paper: Zhang_2025_florfenicol_duck_aucmic."
  )
  reference <- paste(
    "Zhang HL, Li FL, Chen HY, Qin DM, Sun SJ, Zhang MM, Ding HZ, Liu Y. (2025).",
    "In vivo pharmacokinetic and pharmacodynamic study and cutoff of florfenicol",
    "against Riemerella anatipestifer in ducks.",
    "Poultry Science 104(1):104635.",
    "doi:10.1016/j.psj.2024.104635. PMID: 39647361. PMCID: PMC11667036.",
    "Model equation: Materials and methods, 'PK and PD analyses'.",
    "Parameter estimates: Table 3, Cmax/MIC column.",
    "Non-compartmental PK: Table 2. MIC: Results, 'MIC and ECOFF determination'.",
    sep = " "
  )
  vignette <- "Zhang_2025_florfenicol_duck"
  units <- list(
    time = "h",
    dosing = "ug/mL (florfenicol total plasma Cmax, supplied as the CMAX covariate)",
    concentration = "log10 CFU/mL (observation; signed 24 h change in bacterial count)"
  )

  depends <- c("CMAX")

  covariateData <- list(
    CMAX = list(
      description = "Florfenicol total (bound plus unbound) peak plasma concentration (Cmax), numerator of the Cmax/MIC PK/PD index",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "TOTAL plasma florfenicol concentration (plasma protein binding mean 12.17%, ",
        "fu = 0.8783; fu enters only the Monte Carlo cutoff/dose equations, not the Cmax/MIC ",
        "index). Single-dose peak plasma concentration derived non-compartmentally in ",
        "WinNonlin 6.1 after intramuscular dosing in R. anatipestifer-infected ducks ",
        "(Table 2: 1.86, 13.20, 16.30 and 25.4 ug/mL at 2.5, 10, 20 and 40 mg/kg; Results text ",
        "quotes 1.62-25.4 ug/mL and Discussion quotes 14.7 ug/mL at 20 mg/kg, matching the ",
        "plotted Figure 6 x-axis points). With a plasma elimination half-life of 1.67 h and a ",
        "12 h dosing interval in the split-dose regimen (>7 half-lives), accumulation between ",
        "injections is negligible (<1%), so the single-dose Cmax equals the dosing-interval ",
        "peak. Set to 0 for untreated controls so the sigmoid term vanishes and the predicted ",
        "24 h change equals e0."
      ),
      source_name = "Cmax (Zhang 2025 Materials and methods, 'PK and PD analyses'; Table 2; Table 3; Fig. 6)"
    )
  )

  population <- list(
    species = "duck (common shelduck, Tadorna tadorna)",
    n_subjects = 128L,
    n_studies = 1L,
    age_range = "7 days old at acquisition, acclimatised 1 week before experiments (14 days old at inoculation)",
    weight_range = "130-150 g",
    sex_female_pct = NA_real_,
    organism = paste0(
      "Riemerella anatipestifer strain CVCC3857 (Chinese Veterinary Microorganism Culture ",
      "Collection Center, Beijing); florfenicol MIC = 1 ug/mL in both broth medium and duck ",
      "plasma. Susceptibility was also surveyed across 164 clinical isolates from duck brains ",
      "in Guangdong (n = 76) and Guizhou (n = 88), China, 2017-2022: MIC range 0.25-16 ug/mL, ",
      "MIC50 = 4 ug/mL, MIC90 = 8 ug/mL, ECOFF (COWT) = 1 ug/mL (Table 1, Fig. 1)"
    ),
    disease_state = paste0(
      "Systemic Riemerella anatipestifer infection induced by intraperitoneal injection of ",
      "1 mL saline containing 10^9 CFU/mL; approximately 20% mortality within 12 h; ",
      "antimicrobial therapy initiated 12 h after inoculation when pre-treatment bacterial ",
      "burdens were 4.38 log10 CFU/mL in blood and 6.11-7.67 log10 CFU/mL in heart, liver, ",
      "spleen, lung, kidney and brain (Fig. 2)"
    ),
    dose_range = paste0(
      "PD study (128 surviving ducks): single i.m. injection at 5, 10, 15, 20, 30, 40 or ",
      "80 mg/kg plus untreated saline control (n = 8 per group, 64 ducks), and split-dose ",
      "regimen of two i.m. injections at 0 and 12 h at 2.5, 5, 10, 15, 20, 30 or 40 mg/kg ",
      "per injection plus untreated control (n = 8 per group, 64 ducks). PK study (separate ",
      "cohort of 256 surviving infected ducks): single i.m. dose of 2.5, 10, 20 or 40 mg/kg ",
      "(64 ducks per dose; 8 ducks sampled at each of 8 time points: 0.5, 1, 2, 4, 6, 8, 12 ",
      "and 24 h)"
    ),
    regions = "China (Fuyang Normal University, Anhui; South China Agricultural University, Guangzhou; commercial farm in Guangxi)",
    notes = paste0(
      "Ethics approval 2022A022 (Animal Ethics Committee of South China Agricultural ",
      "University). Non-compartmental plasma PK (Table 2, mean +/- SD across four doses): ",
      "Tmax 0.5 +/- 0.00 h, T1/2kel 1.67 +/- 0.14 h, Vd/F 1.79 +/- 0.27 L/kg, ",
      "Cl/F 0.75 +/- 0.09 L/h/kg, MRT 1.67 +/- 0.12 h; plasma protein binding 12.17% ",
      "(fu = 0.8783). Table 3 reports side-by-side inhibitory sigmoid Emax fits for ",
      "AUC24h/MIC (R^2 = 0.930, bactericidal target 58.56 h, packaged as ",
      "Zhang_2025_florfenicol_duck_aucmic) and Cmax/MIC (R^2 = 0.930, target 15.10); ",
      "%T > MIC (R^2 = 0.858) is plotted in Fig. 6 without tabulated parameter estimates. ",
      "Monte Carlo PK/PD cutoff (COPD) = 1 ug/mL at 30 or 40 mg/kg twice daily; predicted ",
      "24 h dose covering 90% of the 164 clinical isolates = 431 mg/kg."
    )
  )

  ini({
    # =================================================================
    # Zhang 2025 Table 3, Cmax/MIC column
    # =================================================================
    # Printed equation (Materials and methods, 'PK and PD analyses'):
    #   E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N)
    # Zhang 2025 labels the untreated-control change 'Emax' (+0.51) and
    # the maximum antibacterial effect 'E0' (-7.4), the reverse of
    # canonical roles. Mapped here without changing any value:
    #   e0   <- paper 'Emax' =  0.51  (change at zero exposure)
    #   emax <- paper 'E0'   = -7.4   (maximal drug effect)
    # Both are signed log10 CFU/mL changes and stay on the natural scale.
    e0 <- 0.51
    label("Change in bacterial count over 24 h in the untreated control group (log10 CFU/mL)")  # Zhang 2025 Table 3, Cmax/MIC column, 'Emax (Log10CFU/mL)' = 0.51
    emax <- -7.4
    label("Maximal antibacterial change in bacterial count over 24 h; negative = reduction (log10 CFU/mL)")  # Zhang 2025 Table 3, Cmax/MIC column, 'E0 (Log10CFU/mL)' = -7.4
    lec50 <- log(29.35)
    label("Cmax/MIC index producing 50% of the maximal antibacterial effect EC50 (unitless)")  # Zhang 2025 Table 3, Cmax/MIC column, 'EC50' = 29.35
    hill <- 0.34
    label("Hill coefficient N defining the slope of the Cmax/MIC effect curve (unitless)")  # Zhang 2025 Table 3, Cmax/MIC column, 'Hill's slope' = 0.34 (natural scale; paper does not report log-scale estimation)

    # =================================================================
    # Minimum inhibitory concentration (challenge strain)
    # =================================================================
    # Measured property of R. anatipestifer strain CVCC3857, not estimated.
    mic <- fixed(1)
    label("Florfenicol MIC against R. anatipestifer CVCC3857 in broth and duck plasma (ug/mL)")  # Zhang 2025 Results, 'MIC and ECOFF determination': MIC of CVCC3857 was 1 ug/mL in both medium and plasma

    # =================================================================
    # Residual error
    # =================================================================
    # Table 3 reports R^2 = 0.930 only, with no residual SD or standard
    # errors, so addSd is held at 0 for typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on the 24 h change; not published (log10 CFU/mL)")  # Zhang 2025 Table 3 reports R2 only, no residual SD
  })

  model({
    ec50 <- exp(lec50)

    # PK/PD index: total plasma florfenicol peak concentration divided by isolate MIC (unitless).
    cmaxmic <- CMAX / mic

    # Zhang 2025 inhibitory sigmoid Emax equation written with canonical roles
    # (e0 = untreated control change, emax = maximal antibacterial effect).
    # Cc is the signed 24 h change in bacterial count in log10 CFU/mL
    # (negative = reduction, positive = growth).
    Cc <- e0 - (e0 - emax) * cmaxmic^hill / (ec50^hill + cmaxmic^hill)
    Cc ~ add(addSd)
  })
}
