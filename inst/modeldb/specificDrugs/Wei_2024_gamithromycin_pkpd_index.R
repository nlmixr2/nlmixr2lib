Wei_2024_gamithromycin_pkpd_index <- function() {
  description <- paste0(
    "Preclinical (rabbit, ex vivo plasma). Sigmoid Emax PK/PD-index model for the ex vivo ",
    "antibacterial effect of gamithromycin against Pasteurella multocida strain CVCC 434 ",
    "incubated for 24 h in plasma collected from healthy New Zealand rabbits after a single ",
    "6.0 mg/kg subcutaneous dose. Wei 2024 Methods ('Ex vivo antimicrobial activity and PK/PD ",
    "relationship of gamithromycin against P. multocida') prints the equation as ",
    "E = E0 + Emax * C^N / (EC50^N + C^N), where E is the SIGNED change in log10 CFU/mL after ",
    "24 h of incubation (positive = net growth, negative = net kill), E0 is the change in ",
    "drug-free control plasma and C is the PK/PD index AUC24h/MIC (h). As in ",
    "Dorey_2017_florfenicol_Pmultocida_serum, the coefficient multiplying the sigmoid is the ",
    "span from e0 to emax (a literal E0 + Emax * f with E0 = 2.42 and Emax = -5.37 saturates at ",
    "-2.95 and cannot reach Figure 5's -5.37 lower plateau or Table 3's -3 and -4 kill targets), ",
    "so the model is written with canonical roles as E = e0 + (emax - e0) * ce^hill / (ce^hill + ",
    "ec50^hill), where e0 is the Table 3 row 'E0' and emax is the row 'Emax' (the 24 h change at ",
    "saturating exposure). Parameters (means of three independent ex vivo evaluations, Table 3): ",
    "e0 = 2.42, emax = -5.37 log10 CFU/mL, EC50 = 19.5 h, N = 4.12 (R^2 > 0.99). Note that Table 3 ",
    "is not internally self-consistent: its row 'Emax - E0' prints -7.51 +/- 0.11 log10 CFU/mL ",
    "whereas -5.37 - 2.42 = -7.79 (and Figure 5's drawn curve starts near +2.14 rather than +2.42); ",
    "parameters are extracted as printed and the discrepancy is documented in the vignette Errata. ",
    "Solving the mean-parameter curve for E = 0, -3 and -4 returns AUC24h/MIC = 16.07, 23.84 and ",
    "28.37 h against the published means of the three replicate targets, 15.4 +/- 1.79, ",
    "24.9 +/- 2.25 and 27.8 +/- 0.52 h (within 4.3%). There is NO PK component: Wei 2024 analysed ",
    "rabbit IV and SC plasma concentrations non-compartmentally in Phoenix WinNonlin 8.4 (Table 1) ",
    "and published no structural PK model, so exposure enters as the externally supplied covariate ",
    "AUCMIC_GAMITHROMYCIN (h), carried as a ratio because the paper reports two 4-fold-different ",
    "MICs (0.125 mg/L in CAMH broth vs 0.03125 mg/L in rabbit plasma) and does not specify ",
    "consistently whether free or total plasma concentration forms the numerator. The SDs in ",
    "Table 3 describe spread across three independent ex vivo evaluations, not estimated ",
    "population variance components, so there are no eta parameters and addSd is FIXED at 0; ",
    "the model is intended for typical-value simulation."
  )
  reference <- paste(
    "Wei XY, Zhang J, Zhang Y, Fu WZ, Zhong LG, Pan YD, Sun J, Liao XP, Liu YH, Zhou YF. (2024).",
    "Pharmacokinetic/pharmacodynamic evaluation of gamithromycin against rabbit pasteurellosis.",
    "BMC Veterinary Research 20:147.",
    "doi:10.1186/s12917-024-03988-y. PMCID: PMC11031915.",
    "Model equation: Methods, 'Ex vivo antimicrobial activity and PK/PD relationship of",
    "gamithromycin against P. multocida'. Parameter estimates: Table 3. Fitted curve: Figure 5.",
    "Non-compartmental PK: Table 1.",
    sep = " "
  )
  vignette <- "Wei_2024_gamithromycin"

  units <- list(
    time = "h",
    dosing = "h (gamithromycin AUC24h/MIC index, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation: signed 24 h change in bacterial count)"
  )

  depends <- c("AUCMIC_GAMITHROMYCIN")

  covariateData <- list(
    AUCMIC_GAMITHROMYCIN = list(
      description = "Gamithromycin PK/PD index: area under the plasma concentration-time curve over 24 h divided by the MIC of the test isolate (AUC24h/MIC)",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Wei 2024 defines the sigmoid Emax driver C as the AUC24h/MIC ratio (h) from ex vivo ",
        "incubations of rabbit plasma collected 0 to 96 h after a single 6.0 mg/kg SC dose of ",
        "gamithromycin (Methods; Table 3; Figure 5). It is carried as an already-formed ratio ",
        "rather than an absolute AUC divided by a model `mic` parameter because Wei 2024 reports ",
        "two 4-fold-different MICs for P. multocida CVCC 434 (0.125 mg/L in CAMH broth and ",
        "0.03125 mg/L in rabbit plasma) and is not consistent on whether free or total plasma ",
        "concentration forms the numerator: Methods transforms Figure 4 plasma concentrations to ",
        "free drug using 25.7% protein binding, whereas Discussion divides total SC plasma ",
        "AUC0-24h (3.25 mg*h/L, Table 1) directly by the 15.4 h bacteriostatic target to obtain ",
        "MIC < 0.211 mg/L. Set to 0 for drug-free control plasma records so the sigmoid term ",
        "vanishes and the predicted 24 h change reduces to e0."
      ),
      source_name = "AUC24h/MIC (Wei 2024 Methods driver C; Table 3; Figure 5 x-axis)"
    )
  )

  population <- list(
    species = "rabbit (New Zealand; ex vivo plasma)",
    n_subjects = 18L,
    n_studies = 1L,
    weight_range = "1.5-2.0 kg",
    organism = paste0(
      "Pasteurella multocida CVCC 434 (type B, serotype 2; originally isolated from a piglet ",
      "in Jiangsu, China; obtained from the National Center for Veterinary Culture Collection ",
      "of China, Beijing). Gamithromycin MIC 0.125 mg/L and MBC 0.25 mg/L in CAMH broth with ",
      "5% defibrinated sheep blood; MIC 0.03125 mg/L in rabbit plasma (4-fold potentiation). ",
      "Quality-control strain: Streptococcus pneumoniae ATCC 49619"
    ),
    system = paste0(
      "Ex vivo time-kill assay in drug-containing plasma collected from individual rabbits at ",
      "0 to 96 h (0.08, 0.25, 0.5, 1, 2, 4, 8, 12, 24, 48, 72 and 96 h) after a single 6.0 mg/kg ",
      "SC dose of gamithromycin. Plasma was pre-filtered (0.22 um), inoculated with ",
      "logarithmic-phase P. multocida CVCC 434 to approximately 6 x 10^6 CFU/mL, and enumerated ",
      "by drop-plate serial dilution at 3, 6, 9 and 24 h of incubation (limit of detection ",
      "40 CFU/mL). Three independent evaluations; sigmoid Emax fitted in Phoenix WinNonlin 8.4"
    ),
    disease_state = "healthy rabbits (plasma donors); ex vivo challenge with Pasteurella multocida",
    dose_range = "Single 6.0 mg/kg IV (marginal ear vein, n = 9) or SC (loose skin over neck, n = 9) dose of gamithromycin (Zactran 150 mg/mL diluted 10-fold to 15 mg/mL in 0.015 mol/L citrate buffer; injection volume 0.6-0.8 mL)",
    regions = "China (South China Agricultural University, Guangzhou; rabbits supplied by Guangdong Medical Laboratory Animal Center)",
    notes = paste0(
      "Ethics approval No. 2022E019 (IACUC, South China Agricultural University). ",
      "Non-compartmental rabbit plasma PK (Table 1, mean +/- SD, n = 9 per route): SC Cmax ",
      "1.64 +/- 0.86 mg/L, Tmax 0.37 +/- 0.26 h, T1/2_lambda_z 31.5 +/- 5.74 h, AUC0-24h ",
      "3.25 +/- 0.37 mg*h/L, AUC0-inf 4.91 +/- 0.60 mg*h/L, Vz 57.0 +/- 13.2 L/kg, Cl/F ",
      "1.24 +/- 0.15 L/kg/h, F 86.7 +/- 10.7%; IV Cl 1.07 +/- 0.15 L/kg/h, T1/2_lambda_z ",
      "24.5 +/- 6.23 h, Vz 38.8 +/- 12.8 L/kg, AUC0-24h 3.94 +/- 0.56 mg*h/L, AUC0-inf ",
      "5.66 +/- 0.98 mg*h/L. Plasma protein binding by equilibrium dialysis (Table 2, n = 3): ",
      "31.9 +/- 0.54% at 0.1 mg/L, 26.6 +/- 1.24% at 1 mg/L, 18.5 +/- 1.30% at 10 mg/L ",
      "(mean 25.7%). In vitro PAE 1.1-5.3 h (1-4x MIC) and PA-SME 6.2-9.1 h (0.1-0.3x MIC ",
      "after 4x MIC). Table 3 PK/PD targets (AUC24h/MIC): bacteriostatic 15.4 +/- 1.79 h, ",
      "bactericidal 24.9 +/- 2.25 h, eradication 27.8 +/- 0.52 h."
    )
  )

  ini({
    # =================================================================
    # Wei 2024 Table 3 -- sigmoid Emax PK/PD-index model (rabbit plasma)
    # =================================================================
    # Methods equation as printed:
    #   E = E0 + Emax * C^N / (EC50^N + C^N)
    # As in Dorey_2017_florfenicol_Pmultocida_serum, the coefficient
    # multiplying the sigmoid is the span (emax - e0), not the Emax row
    # alone: a literal E0 + Emax * f with E0 = 2.42 and Emax = -5.37
    # saturates at -2.95 and cannot reach Figure 5's -5.37 lower plateau
    # or Table 3's bactericidal (-3) and eradication (-4) targets.
    # Canonical roles: e0 = 24 h change at zero exposure, emax = 24 h
    # change at saturating exposure, written as:
    #   E = e0 + (emax - e0) * ce^hill / (ce^hill + ec50^hill)
    # e0 and emax are signed log10 differences and stay on the natural
    # scale; EC50 and N are strictly positive and carried as logs.
    # Values are means of three independent evaluations (SDs in comments).
    # Table 3 internal inconsistency: printed 'Emax - E0' = -7.51 +/- 0.11
    # vs -5.37 - 2.42 = -7.79; extracted as printed (see vignette Errata).
    e0 <- 2.42
    label("Change in log10 CFU/mL over 24 h in drug-free rabbit plasma E0 (log10 CFU/mL)")  # Wei 2024 Table 3, row 'E0' = 2.42 +/- 0.38 log10 cfu/mL
    emax <- -5.37
    label("Change in log10 CFU/mL over 24 h at saturating gamithromycin exposure Emax; negative = kill (log10 CFU/mL)")  # Wei 2024 Table 3, row 'Emax' = -5.37 +/- 0.01 log10 cfu/mL; row 'Emax - E0' = -7.51 +/- 0.11 log10 cfu/mL
    lec50 <- log(19.5)
    label("AUC24h/MIC producing half the maximal effect EC50 (h)")  # Wei 2024 Table 3, row 'EC50' = 19.5 +/- 1.59 h
    lhill <- log(4.12)
    label("Hill coefficient N, steepness of the AUC24h/MIC-effect curve (unitless)")  # Wei 2024 Table 3, row 'N' = 4.12 +/- 0.67

    # =================================================================
    # Residual error
    # =================================================================
    # Wei 2024 reports R^2 > 0.99 (Figure 5: R^2 = 0.99) and gives no
    # residual standard deviation, so the residual SD is held at zero
    # for deterministic typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on the 24 h change; 0; not reported in Wei 2024 (log10 CFU/mL)")  # Wei 2024 Results and Figure 5 report R^2 > 0.99 only, no residual SD
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index driving the sigmoid, supplied as an already-formed
    # ratio (see covariateData notes).
    ce <- AUCMIC_GAMITHROMYCIN

    # Wei 2024 sigmoid Emax equation with canonical roles. Cc is the
    # SIGNED change in log10 CFU/mL after 24 h of ex vivo incubation in
    # rabbit plasma (positive = net growth, negative = net kill); it
    # equals e0 at zero exposure and approaches emax at saturating
    # exposure.
    Cc <- e0 + (emax - e0) * ce^hill / (ce^hill + ec50^hill)
    Cc ~ add(addSd)
  })
}
