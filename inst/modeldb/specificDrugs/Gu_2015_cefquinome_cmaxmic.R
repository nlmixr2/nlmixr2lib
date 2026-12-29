Gu_2015_cefquinome_cmaxmic <- function() {
  description <- paste(
    "Preclinical (pig, castrated cross-bred piglets; Escherichia coli",
    "tissue-cage infection). Inhibitory sigmoid Emax PK/PD-index model of",
    "Gu 2015 relating Cmax/MIC in tissue-cage fluid to the change in E.",
    "coli count over each 12 h dosing interval. This is one of the three",
    "index fits of Gu 2015 Figure 2; the paper selected %T>MIC",
    "(Gu_2015_cefquinome_tmic) as the best index (R^2 0.90) over Cmax/MIC",
    "(R^2 0.61) and printed parameters for the %T>MIC fit only. The",
    "parameters here are read from the fitted curve drawn in Figure 2",
    "(right panel): e0 = -0.062 and emax = -0.589 log10 CFU/mL per 12 h,",
    "EC50 = 1.07 and Hill coefficient 8.77; none is printed. The index is",
    "formed as CMAX_CEFQUINOME (the tissue-cage-fluid peak concentration of",
    "the current 12 h dosing interval) divided by the strain MIC in",
    "tissue-cage fluid, 0.128 ug/mL. The bacterial density bact (CFU/mL) is",
    "integrated as d/dt(bact) = ln(10) * (E / 12) * bact so that",
    "log10(bact) changes by exactly E across each 12 h interval. There is",
    "no PK component: Gu 2015 analysed the concentrations",
    "non-compartmentally only. No between-animal variability or residual",
    "error was reported, so the model is typical-value only and addSd is",
    "held at 0."
  )
  reference <- paste(
    "Gu M, Zhang N, Zhang L, Xiong M, Yang Y, Gu X, Shen X, Ding H. (2015).",
    "Response of a clinical Escherichia coli strain to repeated cefquinome",
    "exposure in a piglet tissue-cage model.",
    "BMC Veterinary Research 11:169.",
    "doi:10.1186/s12917-015-0486-6.",
    sep = " "
  )
  vignette <- "Gu_2015_cefquinome"
  units <- list(
    time = "h",
    dosing = "none (exposure enters as the CMAX_CEFQUINOME covariate)",
    concentration = "CFU/mL (bact); log10 CFU/mL (log_cfu)"
  )

  depends <- c("CMAX_CEFQUINOME")
  paper_specific_compartments <- c("bact")

  compartmentData <- list(
    bact = list(
      analyte = "Escherichia coli (clinical pig isolate, serotype O29)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    CMAX_CEFQUINOME = list(
      description = "Peak cefquinome concentration in tissue-cage fluid during the current 12 h dosing interval",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying: one value per 12 h dosing interval. Gu 2015 took it directly from the observed tissue-cage-fluid concentrations 1, 3, 6, 9 and 12 h after each dose. The six-dose means were 0.135 (0.2 mg/kg) to 2.069 (4 mg/kg) ug/mL (Table 2). The model divides it by mic (0.128 ug/mL) to form Cmax/MIC. Set to 0 for a drug-free interval.",
      source_name = "Cmax (Gu 2015 Methods 'PK/PD integration and modeling', Table 2, Figure 2 right panel)"
    )
  )

  population <- list(
    species = "pig (castrated cross-bred Duroc x Landrace x Yorkshire piglets)",
    n_subjects = 16L,
    n_studies = 1L,
    weight_range = "25-30 kg",
    sex_female_pct = 0,
    organism = paste(
      "Escherichia coli clinical pig isolate (enteroinvasive, serotype O29);",
      "cefquinome MIC in tissue-cage fluid 0.128 ug/mL. See",
      "Gu_2015_cefquinome_tmic for the isolate selection."
    ),
    disease_state = paste(
      "Subcutaneous tissue cages inoculated with 1.4 x 10^8 CFU E. coli and",
      "left untreated for two days (about 10^7 CFU/mL at the first dose)."
    ),
    dose_range = paste(
      "Cefquinome sulfate intramuscularly at 0.2, 0.4, 0.6, 0.8, 1, 2 or 4",
      "mg/kg every 12 h for 3 days (six doses), or saline control; 8 groups",
      "of 2 piglets (4 cages)."
    ),
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = paste(
      "Steady-state Cmax 0.135-2.069 ug/mL (Table 2), so Cmax/MIC about",
      "1.05-16.2. Sigmoid fits run in WinNonlin; R^2 0.61 for this index."
    )
  )

  ini({
    # Same printed equation as Gu_2015_cefquinome_tmic (paper 'Emax' =
    # zero-exposure change -> canonical e0; paper 'E0' = maximal effect ->
    # canonical emax). Gu 2015 prints no parameters for the Cmax/MIC fit;
    # all four are from a sigmoid fitted to the curve drawn in Figure 2
    # (right panel), digitised by the maintainers. The curve is a near
    # step, so the Hill coefficient is the least certain value (fit RMS
    # 0.60 pixel at N = 8, 0.72 at N = 12, 1.09 at N = 5).
    e0 <- -0.0617
    label("Change in E. coli count over a 12 h interval at zero Cmax/MIC (log10 CFU/mL)") # digitised Figure 2 right panel (curve start; the first visible point is about -0.06)
    emax <- -0.589
    label("Maximal change in E. coli count over a 12 h interval (log10 CFU/mL)") # digitised Figure 2 right panel (plateau -0.587 from Cmax/MIC 8 to 20)
    lec50 <- log(1.07)
    label("Cmax/MIC producing half the maximal effect EC50 (unitless)") # digitised Figure 2 right panel
    lhill <- log(8.77)
    label("Hill coefficient N of the Cmax/MIC effect curve (unitless)") # digitised Figure 2 right panel

    mic <- fixed(0.128)
    label("Cefquinome MIC of the challenge E. coli strain in tissue-cage fluid (ug/mL)") # Results 'MICs of cefquinome for 210 clinical E.coli strains': 0.128 ug/mL in tissue-cage fluid

    log10_cfu0 <- fixed(7)
    label("E. coli density in tissue-cage fluid at the first dose (log10 CFU/mL)") # Results 'PK and PD parameter determination': about 10^7 CFU/mL

    addSd <- fixed(0)
    label("Additive residual SD on log_cfu (log10 CFU/mL)") # not reported (R^2 only, Figure 2)
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # Cmax/MIC of the current 12 h dosing interval.
    ce <- CMAX_CEFQUINOME / mic

    eff_log10 <- e0 - (e0 - emax) * ce^hill / (ce^hill + ec50^hill)

    d/dt(bact) <- log(10) * (eff_log10 / 12) * bact
    bact(0) <- 10^log10_cfu0

    log_cfu <- log10(bact + 1)
    log_cfu ~ add(addSd)
  })
}
