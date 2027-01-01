Yao_2022_tulathromycin_tmic <- function() {
  description <- paste0(
    "Veterinary (pig). In vivo sigmoid Emax PK/PD-index model for the antibacterial effect of ",
    "tulathromycin against Actinobacillus pleuropneumoniae CVCC259 in a porcine subcutaneous ",
    "tissue cage infection model, driven by %T > MIC (the percentage of the 24 h interval during ",
    "which the tissue cage fluid tulathromycin concentration exceeds the tissue cage fluid MIC of ",
    "0.25 ug/mL) after a single intramuscular dose of 2.5 to 20 mg/kg. Yao 2022 fits ",
    "E = E0 + (Emax - E0) * Ce^N / (EC50^N + Ce^N), where E is the change in log10 CFU/mL in ",
    "tissue cage fluid over 24 h relative to the initial count, E0 the change in the untreated ",
    "control and Emax the maximal antibacterial effect (the usual, non-inverted naming). ",
    "Parameters from Yao 2022 Table 2: e0 = -0.6072, emax = -5.74 log10 CFU/mL, EC50 = 100 %, ",
    "Hill N = 3.671. Solving the model for E = -1 and -3 returns the published 1-log10 and ",
    "bactericidal targets of 50.80 and 96.38 %T > MIC. The index is supplied as the covariate ",
    "FTMIC_TULATHROMYCIN on the percent scale (0-100); the bacterial density bact (CFU/mL) is ",
    "integrated as d/dt(bact) = ln(10) * (E / 24) * bact so that log10(bact) changes by exactly E ",
    "over 24 h. There is no PK component: Yao 2022 reports only non-compartmental tissue cage ",
    "fluid AUC0-24h and Cmax (Table 1). The AUC0-24h/MIC and Cmax/MIC fits are drawn in ",
    "Figures 4 and 5 without printed parameters and are not packaged. No variability or residual ",
    "error magnitude was reported, so there are no etas and addSd is fixed at 0."
  )
  reference <- paste(
    "Yao L, Yang L, Ling Y, Wei Y, Shen X, Ding H. (2022).",
    "Pharmacokinetic/Pharmacodynamic Relationships of Tulathromycin Against",
    "Actinobacillus pleuropneumoniae in a Porcine Tissue Cage Infection Model.",
    "Frontiers in Veterinary Science 9:822432. doi:10.3389/fvets.2022.822432.",
    "PMID: 35419449. PMCID: PMC8995781.",
    "Model equation: Materials and Methods, 'Data Analysis'. Parameter estimates:",
    "Table 2. Index-effect data: Table 3 and Figure 3.",
    sep = " "
  )
  vignette <- "Yao_2022_tulathromycin"
  units <- list(
    time = "h",
    dosing = "none (exposure enters as the FTMIC_TULATHROMYCIN covariate, in percent)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("FTMIC_TULATHROMYCIN")

  covariateData <- list(
    FTMIC_TULATHROMYCIN = list(
      description = "Percentage of the 24 h interval after a single intramuscular tulathromycin dose during which the tissue cage fluid tulathromycin concentration exceeds the tissue cage fluid MIC against A. pleuropneumoniae CVCC259 (%T > MIC)",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      notes = "On the 0-100 percent scale (EC50 = 100 is on the same scale). The MIC threshold is the tissue cage fluid MIC of 0.25 ug/mL (Yao 2022 Results, 'Determination of the Minimum Inhibitory Concentration'). Yao 2022 Table 3 tabulates the per-cage values (0 to 100%). Set to 0 for untreated control cages so the sigmoid term vanishes and the predicted 24 h change reduces to e0.",
      source_name = "%T > MIC (Yao 2022 Table 2, Table 3 'T > MIC (%)' and Figure 3)"
    )
  )

  paper_specific_compartments <- c("bact")

  compartmentData <- list(
    bact = list(
      analyte = "Actinobacillus pleuropneumoniae CVCC259",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "pig (Duroc x Landrace x Yorkshire piglets)",
    n_subjects = 12L,
    n_studies = 1L,
    weight_range = "14-16 kg",
    sex_female_pct = 50,
    organism = "Actinobacillus pleuropneumoniae standard strain CVCC259 (Chinese Veterinary Culture Collection Center, Beijing); MIC 1 ug/mL in supplemented TSB, 0.25 ug/mL in serum and 0.25 ug/mL in tissue cage fluid",
    system = "Two sterile tissue cages implanted subcutaneously on each side of the neck; after 2-3 weeks of healing each cage was inoculated with 0.5 mL of 10^8 CFU/mL A. pleuropneumoniae (Day 0)",
    disease_state = "experimental A. pleuropneumoniae tissue cage infection",
    dose_range = "Single intramuscular dose of tulathromycin (Draxxin) at 2.5, 5, 7.5, 10 or 20 mg/kg; controls received sterile saline",
    sampling = "Tissue cage fluid by percutaneous puncture at 0, 3, 6, 9, 12, 24, 48, 72, 96, 120 and 144 h after dosing, for CFU counts and HPLC-MS/MS (LOQ 10 ng/mL)",
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = "Six castrated male and six female piglets, randomised to one control and five treatment groups (two piglets, four tissue cages per group). Yao 2022 fitted the same sigmoid Emax equation against AUC0-24h/MIC (R^2 = 0.9391), Cmax/MIC (R^2 = 0.8676) and %T > MIC (R^2 = 0.9421) and selected %T > MIC; only the %T > MIC fit has printed parameters (Table 2)."
  )

  ini({
    # Yao 2022 'Data Analysis': E = E0 + (Emax - E0) * Ce^N / (EC50^N + Ce^N),
    # E0 = change in the control group, Emax = maximal antibacterial effect.
    e0 <- -0.6072
    label("Change in A. pleuropneumoniae count over 24 h at zero exposure (log10 CFU/mL)") # Yao 2022 Table 2, E0 = -0.6072
    emax <- -5.74
    label("Maximal change in A. pleuropneumoniae count over 24 h; negative = reduction (log10 CFU/mL)") # Yao 2022 Table 2, Emax = -5.74
    lec50 <- log(100)
    label("Log %T > MIC producing half the maximal effect EC50 (%)") # Yao 2022 Table 2, EC50 = 100 (printed unit 'h'; defined in the footnote as a %T > MIC value)
    lhill <- log(3.671)
    label("Log Hill coefficient N of the index-effect curve (unitless)") # Yao 2022 Table 2, Slope (N) = 3.671

    log10_cfu0 <- fixed(7)
    label("log10 starting bacterial density in tissue cage fluid (log10 CFU/mL)") # Yao 2022 Results 'In vivo Antibacterial Studies': control counts 'maintained at about 10^7 CFU/ml'

    # Yao 2022 reports R^2 only, no residual SD.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported in Yao 2022 (unitless)") # Yao 2022 reports R^2 only
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    ce <- FTMIC_TULATHROMYCIN

    # Change in log10 CFU/mL over 24 h (Yao 2022 sigmoid Emax equation).
    eff_log10 <- e0 + (emax - e0) * ce^hill / (ce^hill + ec50^hill)

    # Spread uniformly over 24 h so log10(bact) moves by exactly eff_log10.
    d/dt(bact) <- log(10) * (eff_log10 / 24) * bact
    bact(0) <- 10^log10_cfu0

    log_cfu <- log10(bact + 1)
    log_cfu ~ add(addSd)
  })
}
