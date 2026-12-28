Sun_2015_marbofloxacin_aucmic <- function() {
  description <- paste0(
    "In vitro (Haemophilus parasuis serovar 5 strain V5). Inhibitory sigmoid Emax PK/PD-index ",
    "model for the antibacterial effect of marbofloxacin against H. parasuis V5 in Sun 2015's ",
    "in-vitro one-compartment dynamic (dilution) model run to mimic the marbofloxacin half-life ",
    "in pigs, driven by the AUC24h/MIC index. Sun 2015 (Pharmacokinetics and PK/PD analysis) ",
    "prints E = E0 + Emax * Ce^N / (EC50^N + Ce^N), where E is the change in log10 CFU/mL between ",
    "0 and 24 h, E0 is the change in the drug-free growth control and Emax is 'the difference in ",
    "effect between the greatest amount of growth ... and the greatest amount of kill'. Table 2 ",
    "tabulates Emax as the positive magnitude 6.8 log10 CFU/mL (E0 = 1.2), so the fitted curve ",
    "falls from +1.2 to 1.2 - 6.8 = -5.6 log10 CFU/mL, as Figure 4 shows. This file carries the ",
    "signed maximal effect emax = -6.8 and writes E = e0 + emax * C^N / (C^N + EC50^N), which is ",
    "the printed equation with Emax's sign made explicit; no magnitude is altered. EC50 = 76 and ",
    "N = 3.2 (Table 2). Solving E = 0, -3 and -4 gives AUC24h/MIC = 47.0, 88.3 and 109.8 against ",
    "Table 2's bacteriostatic, bactericidal and elimination targets of 47, 88 and 110, which ",
    "confirms the sign. The index is formed as AUC_MARBOFLOXACIN / mic with the V5 MIC of ",
    "0.015 ug/mL. The bacterial density (CFU/mL) is integrated as d/dt(bacteria) = ln(10) * ",
    "(E / 24) * bacteria so that log10(bacteria) changes by exactly E across each 24 h window; ",
    "the time course inside the window (fast kill then regrowth in Figure 2) is not modelled. ",
    "There is no PK component: Sun 2015 analysed the apparatus concentrations in WinNonlin and ",
    "printed neither the central-chamber volume nor the target half-life, so exposure enters as ",
    "the covariate AUC_MARBOFLOXACIN. Sibling model: Sun_2015_marbofloxacin_cmaxmic (the same ",
    "fit on Cmax/MIC; Table 1). Sun 2015 reports R2 only (0.9928 / 0.9911), no between-",
    "replicate variability and no residual error magnitude, so there are no etas and addSd is ",
    "fixed at 0; the model is intended for typical-value simulation."
  )
  reference <- paste(
    "Sun J, Xiao X, Huang RJ, Yang T, Chen Y, Fang X, Huang T, Zhou YF, Liu YH. (2015).",
    "In vitro dynamic pharmacokinetic/pharmacodynamic (PK/PD) study and COPD of",
    "marbofloxacin against Haemophilus parasuis.",
    "BMC Veterinary Research 11:293.",
    "doi:10.1186/s12917-015-0604-5. PMCID: PMC4666160.",
    "Sigmoid Emax equation (Pharmacokinetics and PK/PD analysis) and Table 2.",
    sep = " "
  )
  vignette <- "Sun_2015_marbofloxacin"
  units <- list(
    time = "h",
    dosing = "h*ug/mL (marbofloxacin AUC over the first 24 h in the dynamic apparatus, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("AUC_MARBOFLOXACIN")

  compartmentData <- list(
    bacteria = list(
      analyte = "Haemophilus parasuis serovar 5 strain V5 (in vitro dynamic model)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    AUC_MARBOFLOXACIN = list(
      description = "Marbofloxacin area under the central-chamber concentration-time curve over the first 24 h after the single dose in the in-vitro dynamic model (AUC24h)",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Sun 2015 defines the sigmoid Emax driver Ce as AUC24h/MIC, computed from the ",
        "measured apparatus concentrations (WinNonlin) and the V5 MIC of 0.015 mg/L. One ",
        "value per 24 h window. Sun 2015 Results print AUC24h/MIC = 13.8 for the arm whose ",
        "starting concentration equals the MIC (Cmax/MIC = 1), so AUC24h is about 13.8 h times ",
        "the starting (peak) concentration in this apparatus. Set to 0 for the drug-free ",
        "growth control so the sigmoid term vanishes and the predicted 24 h change equals e0."
      ),
      source_name = "AUC24h (numerator of the PK/PD index AUC24h/MIC, Sun 2015 Pharmacokinetics and PK/PD analysis, Table 2, Figure 4)"
    )
  )

  population <- list(
    species = "in vitro (Haemophilus parasuis serovar 5 strain V5 culture)",
    n_subjects = 2L,
    n_studies = 1L,
    organism = paste0(
      "Haemophilus parasuis serovar 5 strain V5 (College of Veterinary Medicine, South China ",
      "Agricultural University); marbofloxacin MIC 0.015 mg/L and MPC 0.04 mg/L. Tryptone soya ",
      "broth with 2% NAD and 5% newborn calf serum"
    ),
    system = paste0(
      "In-vitro one-compartment dynamic model: an inverted 50 mL centrifuge tube closed by a ",
      "0.2 um cellulose-ester membrane holds the bacteria inside a stirred central compartment ",
      "diluted with fresh broth at 0.171 mL/min to simulate the marbofloxacin half-life in ",
      "swine; single dose at time 0 after a 30 min adaptation, inoculum 10^7 CFU/mL, counts at ",
      "0, 3, 6, 9, 12 and 24 h, limit of determination 400 CFU/mL"
    ),
    disease_state = "Not applicable (in-vitro culture)",
    dose_range = "Single doses giving starting concentrations of about 0-0.15 mg/L (Figure 2 legend, printed as mg/mL) and AUC24h/MIC of 0 to about 200 (Figure 4)",
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = paste0(
      "n_subjects counts the duplicate runs of each regimen on different days. MIC ",
      "distribution of 198 clinical H. parasuis isolates from south China (2010-2011): MIC50 2 ",
      "and MIC90 8 mg/L (Figure 1). Table 2 also prints AUC24h/MPC targets of 33 (bactericidal) ",
      "and 42 (elimination), the AUC24h/MIC targets rescaled by MIC/MPC = 0.015/0.04. A 10,000-",
      "trial Monte Carlo simulation on published pig PK (Crystal Ball) with the target ",
      "AUC24h/MIC = 88 gave a PK/PD cutoff (COPD) of 0.5 mg/L for a single 8 mg/kg ",
      "intramuscular dose and a recommended dose of 16 mg/kg for MIC <= 2 mg/L."
    )
  )

  ini({
    # Sun 2015 equation as printed: E = E0 + Emax * Ce^N / (EC50^N + Ce^N),
    # with Table 2 giving E0 = 1.2 (growth control) and Emax = 6.8 as a
    # positive magnitude. The fitted curve in Figure 4 falls from +1.2 to
    # -5.6, so the maximal drug effect is -6.8; it is carried signed here.
    # Check against Table 2's own targets: E = 0, -3, -4 solve to
    # AUC24h/MIC = 47.0, 88.3, 109.8 (published 47, 88, 110).
    e0 <- 1.2
    label("Change in H. parasuis count over 24 h in the drug-free growth control (log10 CFU/mL)") # Sun 2015 Table 2, 'Log E0 (cfu/mL)' = 1.2
    emax <- -6.8
    label("Maximal change in H. parasuis count over 24 h relative to e0; negative = kill (log10 CFU/mL)") # Sun 2015 Table 2, 'Log Emax (cfu/mL)' = 6.8, printed as the magnitude of the growth-to-kill difference
    lec50 <- log(76)
    label("AUC24h/MIC producing half the maximal effect EC50 (h)") # Sun 2015 Table 2, 'AUC24h/MIC EC50' = 76
    lhill <- log(3.2)
    label("Hill coefficient N, steepness of the AUC24h/MIC effect curve (unitless)") # Sun 2015 Table 2, 'Slope (N)' = 3.2

    # Measured property of the challenge strain, not an estimate.
    mic <- fixed(0.015)
    label("Marbofloxacin MIC against H. parasuis V5 (ug/mL)") # Sun 2015 Strains and antibiotic: V5 MIC 0.015 mg/L

    # Experimental design input, not an estimate.
    log10_cfu0 <- fixed(7)
    label("log10 starting bacterial density in the central compartment (log10 CFU/mL)") # Sun 2015 In vitro time kill curves: final concentration of 10^7 CFU/mL

    # No residual SD is reported for the sigmoid Emax fit.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; 0; not reported in Sun 2015 (log10 CFU/mL)") # Sun 2015 Results report only R2 = 0.9928 / 0.9911
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index AUC24h/MIC (h)
    aucmic <- AUC_MARBOFLOXACIN / mic

    # Signed 24 h change in log10 CFU/mL: e0 at zero exposure, e0 + emax at
    # saturation.
    effect <- e0 + emax * aucmic^hill / (aucmic^hill + ec50^hill)

    # Spread the 24 h change uniformly so log10(bacteria) moves by exactly
    # `effect` over each 24 h window:
    #   d(log10 N)/dt = effect / 24  =>  dN/dt = ln(10) * (effect / 24) * N
    d/dt(bacteria) <- log(10) * (effect / 24) * bacteria
    bacteria(0) <- 10^log10_cfu0

    # log10 CFU/mL with a 1 CFU/mL floor so the log stays finite.
    log_cfu <- log10(bacteria + 1)
    log_cfu ~ add(addSd)
  })
}
