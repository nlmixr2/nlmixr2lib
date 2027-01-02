Wang_2023_rifaximin_aucmic <- function() {
  description <- "Preclinical (mouse, lactating CD-1 with Escherichia coli ATCC 25922 mastitis). Inhibitory sigmoid Emax PK/PD-index model for the antibacterial effect of intramammary rifaximin (Wang 2023). Wang 2023 Materials and methods (PK/PD analysis) fits E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N) in WinNonlin, where E is the change in the gland bacterial count over 24 h of treatment (final minus initial log10 CFU/gland, NEGATIVE = kill, as in Figure 4) and Ce is the PK/PD index AUC24/MIC. Table 4 prints 'Log Emax' = 2.36 log10 CFU/gland, which is the zero-exposure change (growth in the untreated gland; e0 here), and 'Log Emax - log E0' = 6.91 log10 CFU/gland, the span from that value to the change at saturating exposure (the amplitude imax here), with EC50 = 38.85 h and Hill N = 1.35. So E = 2.36 - 6.91 * f, which falls to -4.55 log10 CFU/gland at saturating exposure. This reading reproduces the paper's targets (AUC24/MIC = 57.80 h for a 2 log10 reduction and 73.63 h for 2.5 log10) to 0.01 h, and it overlays the fitted line of Figure 4. The supplementary tables print the effect with the opposite sign (positive = kill), whatever their header says. The index is formed as the covariate AUC_RIFAXIMIN_MAMMARY divided by the parameter mic, which holds the MIC90 of 8 ug/mL. Wang 2023's AUC24 values are model predictions from the mean two-compartment gland PK model (Wang_2023_rifaximin_mouse) for each regimen, and dividing them by 8 reproduces Supplementary Table 8. The output Cc is the predicted change E itself, with no bacterial state, because E is a 24-h endpoint rather than a count at an arbitrary time. AUC/MIC was the index the paper selected (R = 0.9825); no parameters were published for T > MIC or Cmax/MIC. Wang 2023 reports no between-animal variability and no residual error magnitude, so no eta parameters are present and addSd is held at zero."
  reference <- paste(
    "Wang H, Chen C, Liu C, Chen X, Zhang J, Wang Y, Han M, Liu Y, Li X. (2023).",
    "A PK/PD model for the evaluation of clinical rifaximin dosage for the treatment of",
    "dairy cow mastitis induced by Escherichia coli.",
    "BMC Veterinary Research 19:16.",
    "doi:10.1186/s12917-022-03564-2. PMID: 36681807. PMCID: PMC9863146.",
    sep = " "
  )
  vignette <- "Wang_2023_rifaximin"
  units <- list(
    time = "h",
    dosing = "h*ug/g (rifaximin mammary-gland AUC from 0 to 24 h of treatment, supplied as a covariate)",
    concentration = "log10 CFU/gland (observation; the change in the E. coli count in the gland over 24 h of treatment, final minus initial)"
  )

  depends <- c("AUC_RIFAXIMIN_MAMMARY")

  covariateData <- list(
    AUC_RIFAXIMIN_MAMMARY = list(
      description = "Rifaximin area under the mammary-gland tissue concentration-time curve from 0 to 24 h of treatment (all doses given within that 24 h), the numerator of the AUC24/MIC index",
      units = "h*ug/g",
      type = "continuous",
      reference_category = NULL,
      notes = "Wang 2023 did not measure concentrations in the infected glands. The AUC24 values behind Supplementary Table 8 are predictions of the mean two-compartment gland model (Wang_2023_rifaximin_mouse) for 25-800 ug/gland given once (q24h) or twice 12 h apart (q12h); for example 25 ug once gives AUC0-24 = 84.27 h*ug/g, and 84.27 / 8 = 10.53 h versus the printed 10.54 h. Concentration in ug/g and MIC in ug/mL are combined with 1 g of tissue taken as 1 mL, as in the paper. Set to 0 for the untreated control so the sigmoid term vanishes and the prediction equals e0.",
      source_name = "AUC24 (Wang 2023 Table 4 header 'AUC24/MIC'; Supplementary Table 8 as AUC/MIC)"
    )
  )

  population <- list(
    species = "mouse (lactating CD-1)",
    n_subjects = 36L,
    n_studies = 1L,
    weight_range = "30-45 g",
    sex_female_pct = 100,
    organism = "Escherichia coli ATCC 25922 (reference strain); rifaximin MIC of 45 bovine clinical isolates 4-16 ug/mL, MIC50 = MIC90 = 8 ug/mL, and the MIC90 is the index denominator",
    disease_state = "experimental E. coli mastitis: 50 uL of 10^6 CFU/mL injected into each gland of the fourth pair, grown 12 h to about 8.1 log10 CFU/gland before treatment",
    dose_range = "12 regimens: 25, 50, 100, 200, 400 or 800 ug/gland (100 uL) given once (q24h) or twice 12 h apart (q12h) within a 24 h treatment period",
    regions = "China (Beijing)",
    notes = "Wang 2023 Materials and methods (Pharmacodynamics): 36 treated mice (three per regimen, two glands each, so six glands per regimen in Supplementary Table 1) and three untreated infected controls; glands harvested 24 h after the start of treatment and plated on MH agar. The effect is expressed per gland as the change in log10 CFU/gland. The paper defines 2 and 2.5 log10 CFU/gland reductions as the targets carried into a Monte Carlo PTA simulation for dairy cows (100 mg/gland q24h, q12h and q8h) using an unpublished cow milk AUC distribution."
  )

  ini({
    # Wang 2023 Materials and methods (PK/PD analysis), printed equation:
    #   E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N)
    # with Emax the change in the drug-free control. Table 4 prints that
    # control value as 'Log Emax' = 2.36 and the span as 'Log Emax - log E0'
    # = 6.91. The span is carried here as the positive amplitude imax, so
    # E = e0 - imax * f, which reproduces the 57.80 h and 73.63 h targets.
    # e0 is a signed change, so it stays on the natural scale.
    e0 <- 2.36
    label("Change in E. coli count in the untreated gland over 24 h; 'Log Emax' in Wang 2023 Table 4; per gland (log10 CFU)") # Wang 2023 Table 4, Log Emax = 2.36 +/- 0.50
    limax <- log(6.91)
    label("Log span from the zero-exposure change to the change at saturating exposure; 'Log Emax - log E0' in Wang 2023 Table 4; per gland (log10 CFU)") # Wang 2023 Table 4, Log Emax-log E0 = 6.91 +/- 0.63
    lec50 <- log(38.85)
    label("Log AUC24/MIC producing half the maximal span EC50 (h)") # Wang 2023 Table 4, EC50 = 38.85 +/- 4.43 h
    lhill <- log(1.35)
    label("Log Hill coefficient N of the index-effect curve (unitless)") # Wang 2023 Table 4, Slope (N) = 1.35 +/- 0.18

    # The index denominator is the MIC90 of the bovine clinical isolates.
    # FIXED: a measured susceptibility value, not estimated in the fit.
    mic <- fixed(8)
    label("Rifaximin MIC90 against E. coli bovine mastitis isolates (ug/mL)") # Wang 2023 Results, Susceptibility tests: MIC90 = 8 ug/mL; Discussion: MIC90 applied to the PK/PD integration

    # Wang 2023 reports R = 0.9825 for this fit and no residual SD.
    addSd <- fixed(0)
    label("Additive residual SD on the change in the gland count; not reported in Wang 2023; per gland (log10 CFU)") # Wang 2023 Results, PK/PD analysis: reports R only
  })

  model({
    imax <- exp(limax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index AUC24/MIC (units: h)
    aucmic <- AUC_RIFAXIMIN_MAMMARY / mic

    # Change in log10 CFU/gland over 24 h (negative = reduction):
    # e0 at zero exposure, e0 - imax at saturating exposure.
    Cc <- e0 - imax * aucmic^hill / (ec50^hill + aucmic^hill)
    Cc ~ add(addSd)
  })
}
