Dorey_2017_oxytetracycline_Apleuropneumoniae_serum <- function() {
  description <- paste0(
    "In vitro (porcine field isolates of A. pleuropneumoniae, serum). ",
    "Static-concentration time-kill sigmoid Emax PK/PD-index model for the antibacterial effect of ",
    "oxytetracycline against six EU pig-pneumonia field isolates of Actinobacillus pleuropneumoniae grown in pig serum. ",
    "Dorey 2017 Figure 2 parameterises the effect as E = E0 + Emax * Ce^N / (EC50^N + Ce^N), where E is ",
    "the SIGNED change in log10 CFU/mL between 0 and 24 h of incubation (positive = net growth, ",
    "negative = net kill), E0 is that change in the drug-free control and Ce is the PK/PD index ",
    "AUC24h/MIC. The coefficient multiplying the sigmoid is the Table 5 row 'Log Emax - Log E0', so the ",
    "model is written with canonical roles as E = e0 + (emax - e0) * Ce^N / (Ce^N + EC50^N), where ",
    "e0 is the Table 5 row 'Log E0' and emax is the row 'Log Emax' (the 24 h change at saturating ",
    "exposure). Parameters (means of six per-isolate fits, Table 5 column 'Serum'): e0 = 2.46, emax = -5.09 log10 CFU/mL, ",
    "EC50 = 40.1 h, N = 3.66. Solving the mean-parameter curve for E = 0, -3 and -4 returns AUC24h/MIC = ",
    "32.9, 52.1 and 65.2 h against the published means of the per-isolate breakpoints, 33.1, 55.4 and 79.7 h. ",
    "There is NO PK component: Dorey 2017 analysed the plasma oxytetracycline concentrations of 14 pigs ",
    "non-compartmentally (WinNonlin 6.5; Table 1) and published no structural PK model, so exposure ",
    "enters as the externally supplied covariate AUCMIC_OXYTETRACYCLINE, carried as the AUC24h/MIC ratio because ",
    "each isolate was exposed to multiples of its own MIC. The SDs in Table 5 describe variability across ",
    "the six isolates, not estimated variance components, so there are no eta parameters and addSd ",
    "is FIXED at 0; the model is intended for typical-value simulation. Sibling models from the same ",
    "paper: Dorey_2017_oxytetracycline_Pmultocida_broth, Dorey_2017_oxytetracycline_Pmultocida_serum, Dorey_2017_oxytetracycline_Apleuropneumoniae_broth."
  )
  reference <- paste(
    "Dorey L, Pelligand L, Cheng Z, Lees P. (2017).",
    "Pharmacokinetic/pharmacodynamic integration and modelling of oxytetracycline for the porcine",
    "pneumonia pathogens Actinobacillus pleuropneumoniae and Pasteurella multocida.",
    "J Vet Pharmacol Ther 40(5):505-516.",
    "doi:10.1111/jvp.12385. PMID: 28090673. PMCID: PMC5600110.",
    "Model equation: Figure 2. Parameter estimates: Table 5, Serum column.",
    sep = " "
  )
  vignette <- "Dorey_2017_oxytetracycline"

  units <- list(
    time = "h",
    dosing = "h (oxytetracycline AUC24h/MIC index, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation: signed 24 h change in bacterial count)"
  )

  depends <- c("AUCMIC_OXYTETRACYCLINE")

  covariateData <- list(
    AUCMIC_OXYTETRACYCLINE = list(
      description = "Oxytetracycline PK/PD index: area under the concentration-time curve over 24 h divided by the MIC of the test isolate (AUC24h/MIC)",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Dorey 2017 exposed each isolate to eight static oxytetracycline concentrations set as ",
        "multiples of that isolate's own MIC (0.25 to 8 x MIC) for 24 h, so the index equals 24 h ",
        "times the MIC multiple (6 to 192 h). It is carried as the ratio rather than as an absolute ",
        "AUC divided by a model `mic` parameter because the six isolates have different MICs and only ",
        "their geometric mean (2.08 ug/mL in pig serum (SD 0.43)) is reported; the fitted EC50 and breakpoints are means of ",
        "per-isolate values each normalised by its own MIC. To drive the model from a plasma exposure, ",
        "form the ratio from the AUC0-24 and the MIC of the isolate of interest measured in the same ",
        "growth matrix as this model (serum). Set to 0 for drug-free control records so the sigmoid ",
        "term vanishes and the predicted 24 h change reduces to e0."
      ),
      source_name = "AUC24h/MIC (Dorey 2017 Figure 2 Ce; Table 5 column 'Serum')"
    )
  )

  population <- list(
    species = "in vitro (porcine field isolates of Actinobacillus pleuropneumoniae)",
    n_subjects = 6L,
    n_studies = 1L,
    organism = "Six EU field isolates of Actinobacillus pleuropneumoniae from cases of pig pneumonia, selected for logarithmic growth in both broth and pig serum, susceptibility to oxytetracycline by disc diffusion, and a spread of broth MICs (highest, lowest and four intermediate). Geometric mean oxytetracycline MIC 2.08 ug/mL in pig serum (SD 0.43)",
    system = "Static-concentration time-kill assay in pig serum: eight oxytetracycline concentrations of 0.25 to 8 x the isolate MIC, 24 h incubation, each isolate tested in triplicate; lower limit of quantification 33 CFU/mL. The sigmoid Emax model was fitted to AUC24h/MIC versus the 24 h change in log10 CFU/mL by nonlinear regression per isolate, and the six per-isolate estimates averaged",
    disease_state = "in vitro; isolates from pig pneumonia",
    notes = paste0(
      "The plasma PK used for PK/PD integration came from 14 healthy Landrace Cross male pigs ",
      "(about 2 months old) given 20 mg/kg oxytetracycline intramuscularly as one of two ",
      "bioequivalent long-acting products (Terramycin LA, n = 6; Alamycin LA, n = 8), analysed ",
      "non-compartmentally: geometric mean Cmax 5.67 mg/L, AUC 84.5 h*mg/L, Cl/F 0.22 L/h/kg, ",
      "harmonic mean T1/2 12.9 h (Table 1). Dorey 2017 fitted the sigmoid Emax model separately for ",
      "each organism in broth and in serum and reports the four parameter sets side by side in ",
      "Tables 4 and 5, so all four are packaged."
    )
  )

  ini({
    # =================================================================
    # Dorey 2017 Table 5, Serum column -- sigmoid Emax PK/PD-index model
    # =================================================================
    # Figure 2 equation as printed:
    #   E = E0 + Emax * Ce^N / (EC50^N + Ce^N) X 100
    # The trailing 'X 100' is a typesetting error: with it the curve
    # would span hundreds of log10 units, while Figure 3 spans about
    # +2 to -5. The coefficient multiplying the sigmoid is the span
    # 'Log Emax - Log E0' (-7.45 here), not the 'Log Emax' row: only the
    # span brings the mean-parameter curves close to the published
    # breakpoints (see the vignette). The file uses canonical roles,
    # e0 = effect at zero exposure and emax = effect at saturating
    # exposure, and writes
    #   E = e0 + (emax - e0) * Ce^N / (Ce^N + EC50^N)
    # e0 and emax are signed log10 differences and stay on the natural
    # scale; EC50 and N are positive and carried as logs. Values are
    # means of six per-isolate fits (SD across isolates in comments).
    # Here the printed span (-7.45) differs by 0.10 from the difference
    # of the 'Log Emax' and 'Log E0' rows (-5.09 - 2.46 = -7.55); the two
    # rows are used as printed, which keeps EC50 at the midpoint of the
    # tabulated E0 and Emax (see the vignette Errata).
    e0 <- 2.46
    label("Change in log10 CFU/mL over 24 h in the drug-free control E0 (log10 CFU/mL)") # Dorey 2017 Table 5, Serum, row 'Log E0 (CFU/mL)' = 2.46 (SD 0.85)
    emax <- -5.09
    label("Change in log10 CFU/mL over 24 h at saturating oxytetracycline exposure Emax; negative = kill (log10 CFU/mL)") # Dorey 2017 Table 5, Serum, row 'Log Emax (CFU/mL)' = -5.09 (SD 2.38); row 'Log Emax - Log E0' = -7.45 (SD 1.53)
    lec50 <- log(40.1)
    label("Log AUC24h/MIC producing half the maximal effect EC50 (h)") # Dorey 2017 Table 5, Serum, row 'AUC24h/MIC50 (h)' = 40.1 (SD 20.4)
    lhill <- log(3.66)
    label("Log Hill coefficient N, steepness of the AUC24h/MIC-effect curve (unitless)") # Dorey 2017 Table 5, Serum, row 'Gamma' = 3.66 (SD 3.02)

    # =================================================================
    # Residual error
    # =================================================================
    # Dorey 2017 reports no residual SD for the sigmoid fits, so the
    # residual SD is held at zero for typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on the 24 h change in log10 CFU/mL; 0; not reported in Dorey 2017 (unitless)") # Dorey 2017 Methods, PK/PD breakpoint determination: no residual error reported
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index driving the sigmoid, supplied as an already-formed
    # ratio (see the covariateData notes).
    ce <- AUCMIC_OXYTETRACYCLINE

    # Dorey 2017 Figure 2 sigmoid Emax equation with canonical roles.
    # Cc is the SIGNED change in log10 CFU/mL between 0 and 24 h of
    # static-concentration incubation (positive = net growth, negative =
    # net kill); it equals e0 at zero exposure and approaches emax at
    # saturating exposure.
    Cc <- e0 + (emax - e0) * ce^hill / (ce^hill + ec50^hill)
    Cc ~ add(addSd)
  })
}
