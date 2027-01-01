Dorey_2017_marbofloxacin_Apleuropneumoniae_serum <- function() {
  description <- paste0(
    "In vitro (porcine field isolates of A. pleuropneumoniae, pig serum). ",
    "Static-concentration time-kill sigmoid Emax PK/PD-index model for the antibacterial effect of ",
    "marbofloxacin against six EU pig-pneumonia field isolates of Actinobacillus pleuropneumoniae grown in pig serum. ",
    "Dorey 2017 Figure 2 parameterises the effect as E = E0 + Emax * Ce^N / (EC50^N + Ce^N), where E is ",
    "the SIGNED change in log10 CFU/mL between 0 and 24 h of incubation (positive = net growth, ",
    "negative = net kill), E0 is that change in the drug-free control and Ce is the PK/PD index ",
    "AUC24h/MIC. The coefficient multiplying the sigmoid is the Table 2 row 'Log Emax - Log E0', so the ",
    "model is written with canonical roles as E = e0 + (emax - e0) * Ce^N / (Ce^N + EC50^N), where ",
    "e0 is the row 'Log E0' and emax is the row 'Log Emax' (the 24 h change at saturating ",
    "exposure). Parameters (means of six per-isolate fits, Table 2 column 'Serum'): e0 = 1.79, emax = -6.71 log10 CFU/mL, ",
    "EC50 = 45.6 h, N = 4.07. Solving the mean-parameter curve for E = 0, -3 and -4 returns AUC24h/MIC = ",
    "33.0, 48.6 and 55.0 h against the published means of the per-isolate breakpoints, 32.4, 48.7 and 55.5 h. ",
    "There is NO PK component: Dorey 2017 used literature non-compartmental marbofloxacin clearances ",
    "(Schneider et al. 2014) for dose prediction and published no structural PK model, so exposure ",
    "enters as the externally supplied covariate AUCMIC_MARBOFLOXACIN, carried as the AUC24h/MIC ratio because ",
    "each isolate was exposed to multiples of its own MIC. The SDs in Table 2 describe variability across ",
    "the six isolates, not estimated variance components, so there are no eta parameters and addSd ",
    "is FIXED at 0; the model is intended for typical-value simulation. Sibling models from the same ",
    "paper: Dorey_2017_marbofloxacin_Pmultocida_broth, Dorey_2017_marbofloxacin_Pmultocida_serum, Dorey_2017_marbofloxacin_Apleuropneumoniae_broth."
  )
  reference <- paste(
    "Dorey L, Pelligand L, Lees P. (2017).",
    "Prediction of marbofloxacin dosage for the pig pneumonia pathogens Actinobacillus",
    "pleuropneumoniae and Pasteurella multocida by pharmacokinetic/pharmacodynamic modelling.",
    "BMC Veterinary Research 13:209.",
    "doi:10.1186/s12917-017-1128-y. PMCID: PMC5493866.",
    "Model equation: Figure 2. Parameter estimates: Table 2, Serum column.",
    sep = " "
  )
  vignette <- "Dorey_2017_marbofloxacin"

  units <- list(
    time = "h",
    dosing = "h (marbofloxacin AUC24h/MIC index, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation: signed 24 h change in bacterial count)"
  )

  depends <- c("AUCMIC_MARBOFLOXACIN")

  covariateData <- list(
    AUCMIC_MARBOFLOXACIN = list(
      description = "Marbofloxacin PK/PD index: area under the concentration-time curve over 24 h divided by the MIC of the test isolate (AUC24h/MIC)",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Dorey 2017 exposed each isolate to eight static marbofloxacin concentrations set as multiples ",
        "of that isolate's own MIC (0.25 to 8 x MIC) for 24 h, so the index equals 24 h times the MIC ",
        "multiple (6 to 192 h). It is carried as the ratio rather than as an absolute AUC divided by a ",
        "model `mic` parameter because the six isolates have different MICs and the paper prints none ",
        "of them (only the serum:broth MIC ratios); the fitted EC50 and breakpoints are means of ",
        "per-isolate values each normalised by its own MIC. To drive the model from a plasma exposure, ",
        "form the ratio from the AUC0-24 and the serum MIC of the isolate of interest (Dorey 2017 corrected broth MIC distributions by the serum:broth MIC ratio, 0.79:1 for A. pleuropneumoniae). Set ",
        "to 0 for drug-free control records so the sigmoid term vanishes and the predicted 24 h change ",
        "reduces to e0."
      ),
      source_name = "AUC24h/MIC (Dorey 2017 Figure 2 Ce; Table 2 column 'Serum')"
    )
  )

  population <- list(
    species = "in vitro (porcine field isolates of Actinobacillus pleuropneumoniae)",
    n_subjects = 6L,
    n_studies = 1L,
    organism = "Six EU field isolates of Actinobacillus pleuropneumoniae from cases of pig pneumonia, selected from twenty for logarithmic growth in both broth and pig serum and for marbofloxacin susceptibility. Individual and mean MICs are not printed; the geometric mean serum:broth MIC ratio was 0.79:1",
    system = "Static-concentration time-kill assay in pig serum: eight marbofloxacin concentrations of 0.25 to 8 x the isolate MIC, 24 h incubation, each isolate tested in triplicate; detection limit 33 CFU/mL. The sigmoid Emax model was fitted by non-linear regression to AUC24h/MIC versus the 24 h change in log10 CFU/mL per isolate, and the six per-isolate estimates averaged",
    disease_state = "in vitro; isolates from pig pneumonia",
    notes = paste0(
      "Dorey 2017 fitted the sigmoid Emax model separately for each organism in broth and in serum ",
      "and reports the four parameter sets in Tables 1 and 2, so all four are packaged. The dose ",
      "predictions combined the breakpoints with literature marbofloxacin PK in healthy pigs aged 12, ",
      "16 and 27 weeks (Schneider et al. 2014), the serum free fraction 50.6% and the de Jong et al. ",
      "2014 European MIC distributions (MIC50 0.03, MIC90 0.06 ug/mL)."
    )
  )

  ini({
    # =================================================================
    # Dorey 2017 Table 2, Serum column -- sigmoid Emax PK/PD-index model
    # =================================================================
    # Figure 2 equation as printed:
    #   E = E0 + Emax * Ce^N / (EC50^N + Ce^N) x 100
    # The trailing 'x 100' is a typesetting error: with it the curve
    # would span hundreds of log10 units, while Figure 5 spans about
    # +3 to -7. The coefficient multiplying the sigmoid is the span
    # 'Log Emax - Log E0' (-8.50 here), not the 'Log Emax' row: only the
    # span brings the mean-parameter curve close to the published
    # breakpoints (see the vignette). The file uses canonical roles,
    # e0 = effect at zero exposure and emax = effect at saturating
    # exposure, and writes
    #   E = e0 + (emax - e0) * Ce^N / (Ce^N + EC50^N)
    # e0 and emax are signed log10 differences and stay on the natural
    # scale; EC50 is positive and carried as a log; the Hill coefficient
    # is carried bare (the paper does not report a log-scale estimate).
    # Values are means of six per-isolate fits (SD across isolates in
    # comments).
    e0 <- 1.79
    label("Change in log10 CFU/mL over 24 h in the drug-free control E0 (log10 CFU/mL)") # Dorey 2017 Table 2, Serum, row 'Log E0 (CFU/mL)' = 1.79 (SD 0.64)
    emax <- -6.71
    label("Change in log10 CFU/mL over 24 h at saturating marbofloxacin exposure Emax; negative = kill (log10 CFU/mL)") # Dorey 2017 Table 2, Serum, row 'Log Emax (CFU/mL)' = -6.71 (SD 0.65); row 'Log Emax - Log E0' = -8.50 (SD 0.01)
    lec50 <- log(45.6)
    label("Log AUC24h/MIC producing half the maximal effect EC50 (h)") # Dorey 2017 Table 2, Serum, row 'AUC24h/MIC50(h)' = 45.6 (SD 9.45)
    hill <- 4.07
    label("Hill coefficient N, steepness of the AUC24h/MIC-effect curve (unitless)") # Dorey 2017 Table 2, Serum, row 'Gamma' = 4.07 (SD 0.77)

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

    # PK/PD index driving the sigmoid, supplied as an already-formed
    # ratio (see the covariateData notes).
    ce <- AUCMIC_MARBOFLOXACIN

    # Dorey 2017 Figure 2 sigmoid Emax equation with canonical roles.
    # Cc is the SIGNED change in log10 CFU/mL between 0 and 24 h of
    # static-concentration incubation (positive = net growth, negative =
    # net kill); it equals e0 at zero exposure and approaches emax at
    # saturating exposure.
    Cc <- e0 + (emax - e0) * ce^hill / (ce^hill + ec50^hill)
    Cc ~ add(addSd)
  })
}
