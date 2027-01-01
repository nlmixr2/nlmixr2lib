Zeng_2018_tildipirosin_mouse <- function() {
  description <- paste0(
    "Preclinical (mouse, neutropenic ICR). Inhibitory Imax PK/PD-index model for the in vivo ",
    "antibacterial effect of subcutaneous tildipirosin against Pasteurella multocida CVCC1669 in a ",
    "murine lung infection model (Zeng 2018). The 24 h change in lung bacterial burden relative to ",
    "the start of treatment (log10 CFU/lung; positive = net growth, negative = net kill) is ",
    "E = e0 - imax * X / (ic50 + X), with X the PK/PD index fAUC0-24h/MIC (h), formed in the model ",
    "as the externally supplied unbound plasma exposure over the 24 h treatment window ",
    "(AUC_TILDIPIROSIN_UNBOUND, h*ug/mL) divided by the serum MIC of CVCC1669 (0.25 ug/mL, a fixed ",
    "parameter that can be changed to re-target the model to another isolate). e0 = 4.16, ",
    "imax = 8.66 log10 CFU/lung and ic50 = 21.57 h are from Table 2; the model has no Hill ",
    "coefficient (equivalently 1). Of the three indices fitted (fAUC0-24h/MIC, fCmax/MIC, ",
    "f%T>MIC), only the fAUC0-24h/MIC fit was retained by the paper and has printed parameters. ",
    "There is no PK component: Zeng 2018 analysed the mouse plasma PK non-compartmentally only ",
    "(Table 1) and predicted multiple-dose exposure by non-parametric superposition. No ",
    "between-animal variability or residual error was reported, so there are no etas and addSd is ",
    "fixed at 0 (typical-value simulation)."
  )
  reference <- paste(
    "Zeng D, Sun M, Lin Z, Li M, Gehring R, Zeng Z. Pharmacokinetics and Pharmacodynamics of",
    "Tildipirosin Against Pasteurella multocida in a Murine Lung Infection Model.",
    "Front Microbiol. 2018;9:1038. doi:10.3389/fmicb.2018.01038. PMID: 29867911.",
    "PMCID: PMC5968193. Imax model equation: Methods 'Data Analysis'. Parameter estimates and",
    "efficacy targets: Table 2. Unbound plasma fAUC0-24h: Table 1. Serum MIC: Results",
    "'In Vitro Susceptibility Testing'.",
    sep = " "
  )
  vignette <- "Zeng_2018_tildipirosin_mouse"

  units <- list(
    time = "h",
    dosing = "h*ug/mL (unbound tildipirosin plasma AUC over the 24 h treatment window, supplied as a covariate)",
    concentration = "log10 CFU/lung (observation: 24 h change in lung bacterial burden)"
  )

  depends <- c("AUC_TILDIPIROSIN_UNBOUND")

  covariateData <- list(
    AUC_TILDIPIROSIN_UNBOUND = list(
      description = "Unbound (free) tildipirosin plasma area under the concentration-time curve over the 24 h treatment window (fAUC0-24h)",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Numerator of the fAUC0-24h/MIC index that drives the inhibitory Imax model (Zeng 2018 ",
        "Methods 'Data Analysis', X = fAUC0-24 h/MIC). Zeng 2018 Table 1 reports fAUC0-24h = ",
        "0.49, 1.00, 1.71, 2.54 and 4.14 ug*h/mL after single subcutaneous doses of 1, 2, 4, 6 ",
        "and 8 mg/kg; these are total plasma AUCs multiplied by a fixed unbound fraction of 0.83 ",
        "(17% protein binding, EMA 2010). For the fractionated q6/q8/q12 h regimens the paper ",
        "obtained the 24 h unbound AUC by non-parametric superposition of the single-dose ",
        "profiles. Set to 0 for untreated controls so the inhibitory term vanishes and the ",
        "predicted 24 h change reduces to e0. Must be UNBOUND exposure; total serum AUC is the ",
        "separate canonical AUC_TILDIPIROSIN."
      ),
      source_name = "fAUC0-24 h -- Zeng 2018 Table 1 (row 'fAUC0-24 h'), Table 2 and Figure 2A (index 'fAUC0-24 h/MIC')"
    )
  )

  population <- list(
    species = "mouse (ICR, female, neutropenic)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "6 weeks at purchase, used after a 1-week acclimation",
    weight_range = "22-24 g",
    sex_female_pct = 100,
    disease_state = paste0(
      "Neutropenic (cyclophosphamide 150 mg/kg intraperitoneally for 4 days, then 100 mg/kg for ",
      "one more day) mice with Pasteurella multocida lung infection (intratracheal 50 uL of about ",
      "10^8 CFU/mL); lung burden at the start of treatment 5.91 +/- 0.56 log10 CFU/lung"
    ),
    dose_range = paste0(
      "PK: single subcutaneous doses of 1, 2, 4, 6 and 8 mg/kg. PD: 20 subcutaneous regimens over ",
      "24 h (1, 2, 4, 6 or 8 mg/kg every 6, 8, 12 or 24 h; 1-32 mg/kg/24 h), started 2 h after ",
      "inoculation"
    ),
    regions = "China (South China Agricultural University, Guangzhou)",
    organism = paste0(
      "Pasteurella multocida CVCC1669 (type B, serotype 2), China Veterinary Culture Collection ",
      "Center; tildipirosin MIC 0.25 ug/mL in serum (CLSI broth microdilution, mean of triplicates)"
    ),
    notes = paste0(
      "PK: blood by retro-orbital puncture at 0.033, 0.083, 0.167, 0.25, 1, 2, 4, 8, 12, 24, 36 ",
      "and 48 h per dose level (n = 4 per time point, 3-4 samples per animal), LC-MS/MS (LOQ ",
      "0.01 ug/mL), non-compartmental analysis in Phoenix WinNonlin 7.0 with a fixed 17% plasma ",
      "protein binding. PD: two mice per regimen, lungs harvested after 24 h of therapy; ",
      "untreated controls sacrificed before treatment and at 24 h (control growth 3.79 +/- 0.07 ",
      "log10 CFU/lung over 24 h). The inhibitory Imax model was fitted by non-linear least ",
      "squares in Phoenix WinNonlin against fAUC0-24h/MIC (R^2 = 0.911), fCmax/MIC (R^2 = 0.824) ",
      "and f%T>MIC (R^2 = 0.894); only the fAUC0-24h/MIC parameters are printed (Table 2). ",
      "Total number of animals not reported."
    )
  )

  ini({
    # =================================================================
    # Zeng 2018 Table 2 -- inhibitory Imax model, index fAUC0-24h/MIC
    # =================================================================
    # Zeng 2018 Methods 'Data Analysis': E = E0 - Imax * X / (IC50 + X),
    # E = change in log10 CFU/lung after 24 h of treatment relative to the
    # burden at the start of treatment. No Hill coefficient. Table 2's
    # '+/- SD' values are the parameter standard errors of the fit.
    #
    # E0 is a signed change (net growth at zero exposure), so it stays on
    # the natural scale; Imax and IC50 are strictly positive and are logs.
    e0 <- 4.16
    label("24 h change in lung P. multocida burden at zero exposure, E0; per lung (log10 CFU)") # Zeng 2018 Table 2, 'E0 (log10CFU/lung)' = 4.16 +/- 0.43
    limax <- log(8.66)
    label("Maximum reduction in the 24 h change in lung burden, Imax; per lung (log10 CFU)") # Zeng 2018 Table 2, 'Imax (log10CFU/lung)' = 8.66 +/- 1.10
    lic50 <- log(21.57)
    label("fAUC0-24h/MIC producing half the maximum effect, IC50 (h)") # Zeng 2018 Table 2, 'IC50' = 21.57 +/- 8.38 (unit h, from the index fAUC0-24 h/MIC)

    # =================================================================
    # Minimum inhibitory concentration of the challenge isolate
    # =================================================================
    # Measured property of CVCC1669, not an estimated parameter. The serum
    # MIC is the denominator of the paper's index. Change it to apply the
    # model to an isolate of different susceptibility.
    mic <- fixed(0.25)
    label("Tildipirosin MIC against P. multocida CVCC1669 in serum (ug/mL)") # Zeng 2018 Results 'In Vitro Susceptibility Testing': average MIC in serum 0.25 ug/mL

    # =================================================================
    # Residual error
    # =================================================================
    # Zeng 2018 reports only R^2 = 0.911 for this fit, no residual SD.
    addSd <- fixed(0)
    label("Additive residual SD on the 24 h change in lung burden; not reported (log10 CFU)") # Zeng 2018 Results reports R^2 = 0.911 only, no residual SD
  })

  model({
    imax <- exp(limax)
    ic50 <- exp(lic50)

    # PK/PD index fAUC0-24h/MIC (h), Zeng 2018 predictor X.
    aucmic_unbound <- AUC_TILDIPIROSIN_UNBOUND / mic

    # Zeng 2018 inhibitory Imax model. Cc is the signed 24 h change in lung
    # P. multocida burden relative to the start of treatment (log10
    # CFU/lung): e0 at zero exposure, approaching e0 - imax (-4.50) at
    # saturating exposure.
    Cc <- e0 - imax * aucmic_unbound / (ic50 + aucmic_unbound)
    Cc ~ add(addSd)
  })
}
