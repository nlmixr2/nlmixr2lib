Sun_2015_marbofloxacin_cmaxmic <- function() {
  description <- paste0(
    "In vitro (Haemophilus parasuis serovar 5 strain V5). Inhibitory sigmoid Emax PK/PD-index ",
    "model for the antibacterial effect of marbofloxacin against H. parasuis V5 in Sun 2015's ",
    "in-vitro one-compartment dynamic (dilution) model run to mimic the marbofloxacin half-life ",
    "in pigs, driven by the Cmax/MIC index. Sun 2015 (Pharmacokinetics and PK/PD analysis) ",
    "prints E = E0 + Emax * Ce^N / (EC50^N + Ce^N), where E is the change in log10 CFU/mL between ",
    "0 and 24 h, E0 is the change in the drug-free growth control and Emax is 'the difference in ",
    "effect between the greatest amount of growth ... and the greatest amount of kill'. Table 1 ",
    "tabulates Emax as the positive magnitude 6.8 log10 CFU/mL (E0 = 1.2), so the fitted curve ",
    "falls from +1.2 to 1.2 - 6.8 = -5.6 log10 CFU/mL, as Figure 3 shows. This file carries the ",
    "signed maximal effect emax = -6.8 and writes E = e0 + emax * C^N / (C^N + EC50^N), which is ",
    "the printed equation with Emax's sign made explicit; no magnitude is altered. EC50 = 5.6 and ",
    "N = 3.2 (Table 1; Table 1 and Table 2 print the same E0, Emax and N). Solving E = -3 and -4 ",
    "gives Cmax/MIC = 6.50 and 8.09 against Table 1's bactericidal and elimination targets of ",
    "6.5 and 8, which confirms the sign; E = 0 solves to 3.46 against the bacteriostatic target ",
    "printed as 3 in Table 1 and as 3.5 in the Discussion. The index is formed as ",
    "CMAX_MARBOFLOXACIN / mic with the V5 MIC of 0.015 ug/mL. The bacterial density (CFU/mL) is ",
    "integrated as d/dt(bacteria) = ln(10) * (E / 24) * bacteria so that log10(bacteria) changes ",
    "by exactly E across each 24 h window; the time course inside the window (fast kill then ",
    "regrowth in Figure 2) is not modelled. There is no PK component: Sun 2015 printed neither ",
    "the central-chamber volume nor the target half-life, so exposure enters as the covariate ",
    "CMAX_MARBOFLOXACIN. Sibling model: Sun_2015_marbofloxacin_aucmic (the same fit on ",
    "AUC24h/MIC; Table 2). Sun 2015 reports R2 only, no between-replicate variability and no ",
    "residual error magnitude, so there are no etas and addSd is fixed at 0; the model is ",
    "intended for typical-value simulation."
  )
  reference <- paste(
    "Sun J, Xiao X, Huang RJ, Yang T, Chen Y, Fang X, Huang T, Zhou YF, Liu YH. (2015).",
    "In vitro dynamic pharmacokinetic/pharmacodynamic (PK/PD) study and COPD of",
    "marbofloxacin against Haemophilus parasuis.",
    "BMC Veterinary Research 11:293.",
    "doi:10.1186/s12917-015-0604-5. PMCID: PMC4666160.",
    "Sigmoid Emax equation (Pharmacokinetics and PK/PD analysis) and Table 1.",
    sep = " "
  )
  vignette <- "Sun_2015_marbofloxacin"
  units <- list(
    time = "h",
    dosing = "ug/mL (marbofloxacin peak concentration in the dynamic apparatus, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("CMAX_MARBOFLOXACIN")

  compartmentData <- list(
    bacteria = list(
      analyte = "Haemophilus parasuis serovar 5 strain V5 (in vitro dynamic model)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CMAX_MARBOFLOXACIN = list(
      description = "Marbofloxacin peak central-chamber concentration after the single dose in the in-vitro dynamic model, held over the 24 h window",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Sun 2015 defines the sigmoid Emax driver Ce as Cmax/MIC, computed from the measured ",
        "apparatus concentrations (WinNonlin) and the V5 MIC of 0.015 mg/L. In the ",
        "one-compartment dilution apparatus the dose goes straight into the central ",
        "compartment, so Cmax is the starting concentration (0-0.15 mg/L in the Figure 2 ",
        "legend, printed as mg/mL). One value per 24 h window. Set to 0 for the drug-free ",
        "growth control so the sigmoid term vanishes and the predicted 24 h change equals e0."
      ),
      source_name = "Cmax (numerator of the PK/PD index Cmax/MIC, Sun 2015 Pharmacokinetics and PK/PD analysis, Table 1, Figure 3)"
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
    dose_range = "Single doses giving starting concentrations of about 0-0.15 mg/L (Figure 2 legend, printed as mg/mL) and Cmax/MIC of 0 to about 15 (Figure 3)",
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = paste0(
      "n_subjects counts the duplicate runs of each regimen on different days. MIC ",
      "distribution of 198 clinical H. parasuis isolates from south China (2010-2011): MIC50 2 ",
      "and MIC90 8 mg/L (Figure 1). Table 1 also prints Cmax/MPC targets of 2.5 (bactericidal) ",
      "and 3 (elimination), the Cmax/MIC targets rescaled by MIC/MPC = 0.015/0.04."
    )
  )

  ini({
    # Sun 2015 equation as printed: E = E0 + Emax * Ce^N / (EC50^N + Ce^N),
    # with Table 1 giving E0 = 1.2 (growth control) and Emax = 6.8 as a
    # positive magnitude. The fitted curve in Figure 3 falls from +1.2 to
    # -5.6, so the maximal drug effect is -6.8; it is carried signed here.
    # Check against Table 1's own targets: E = -3, -4 solve to
    # Cmax/MIC = 6.50, 8.09 (published 6.5, 8).
    e0 <- 1.2
    label("Change in H. parasuis count over 24 h in the drug-free growth control (log10 CFU/mL)") # Sun 2015 Table 1, 'Log E0 (cfu/mL)' = 1.2
    emax <- -6.8
    label("Maximal change in H. parasuis count over 24 h relative to e0; negative = kill (log10 CFU/mL)") # Sun 2015 Table 1, 'Log Emax (cfu/mL)' = 6.8, printed as the magnitude of the growth-to-kill difference
    lec50 <- log(5.6)
    label("Cmax/MIC producing half the maximal effect EC50 (unitless)") # Sun 2015 Table 1, 'Cmax/MIC EC50' = 5.6
    lhill <- log(3.2)
    label("Hill coefficient N, steepness of the Cmax/MIC effect curve (unitless)") # Sun 2015 Table 1, 'Slope (N)' = 3.2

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

    # PK/PD index Cmax/MIC (unitless)
    cmaxmic <- CMAX_MARBOFLOXACIN / mic

    # Signed 24 h change in log10 CFU/mL: e0 at zero exposure, e0 + emax at
    # saturation.
    effect <- e0 + emax * cmaxmic^hill / (cmaxmic^hill + ec50^hill)

    # Spread the 24 h change uniformly so log10(bacteria) moves by exactly
    # `effect` over each 24 h window.
    d/dt(bacteria) <- log(10) * (effect / 24) * bacteria
    bacteria(0) <- 10^log10_cfu0

    # log10 CFU/mL with a 1 CFU/mL floor so the log stays finite.
    log_cfu <- log10(bacteria + 1)
    log_cfu ~ add(addSd)
  })
}
