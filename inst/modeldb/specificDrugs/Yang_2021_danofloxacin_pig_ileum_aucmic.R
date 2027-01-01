Yang_2021_danofloxacin_pig_ileum_aucmic <- function() {
  description <- paste0(
    "Preclinical (pig, Duroc x Landrace crossbred piglets). Ex vivo inhibitory sigmoid Emax ",
    "PK/PD-index model for danofloxacin against the enteropathogenic Escherichia coli strain ",
    "HP501 (O158) in ileum ultrafiltrate collected by an implanted ultrafiltration probe after a ",
    "single 2.5 mg/kg intramuscular dose. This file carries the fit driven by the AUC24h/MIC ",
    "index (Yang 2021 Table 5, AUC24h/MIC column). E is the signed change in E. coli count ",
    "(log10 CFU/mL) after 24 h of incubation in the ultrafiltrate sample relative to the ",
    "starting inoculum (about 1.49 x 10^6 CFU/mL); positive = net growth, negative = net kill. ",
    "Yang 2021 prints the fitted curve as E = 2.32 - 6.67 * C^4.51 / (114.78^4.51 + C^4.51), ",
    "i.e. E = e0 - imax * C^N / (EC50^N + C^N) with e0 = 2.32 (the drug-free growth, labelled ",
    "Emax in Table 5) and imax = 6.67 (the Table 5 row 'Emax - E0'); that printed equation ",
    "reproduces every AUC24h/MIC target of Table 5 (99.85, 155.57 and 218.02 h for E = 0, -3 ",
    "and -4). There is NO PK component: the plasma two-compartment fit is reported only as ",
    "half-life, clearance and Vss, and the ultrafiltrate was analysed non-compartmentally, so ",
    "exposure enters as the covariate AUC_DANOFLOXACIN_ILEUM (ileum ultrafiltrate AUC over ",
    "24 h), divided by the fixed strain MIC of 0.5 ug/mL. In the ex vivo design each ",
    "ultrafiltrate sample is incubated at its own constant concentration for 24 h, so its ",
    "AUC24h is 24 times the sample concentration. No residual SD or between-animal variability ",
    "is reported, so there are no etas and addSd is FIXED at 0 (typical-value simulation only). ",
    "Sibling model: Yang_2021_danofloxacin_pig_ileum_cmaxmic."
  )
  reference <- paste(
    "Yang Y, Cheng P, Xiao T, Ulziikhutag J, Yu H, Li J, Liu R, Muhammad I, Zhang X. (2021).",
    "Pharmacokinetics and pharmacodynamics integration of danofloxacin against Eschrichia coli",
    "in piglet ileum ultrafiltration probe model. Scientific Reports 11:681.",
    "doi:10.1038/s41598-020-80272-7. PMCID: PMC7804201.",
    "Model equation: Materials and methods, 'PK-PD integration for DAN in ileum ultrafiltrate',",
    "and the fitted equation printed in Results, 'PK-PD integration for DAN in ileum",
    "ultrafiltrate'. Parameter estimates and targets: Table 5, AUC24h/MIC column.",
    "MIC: Table 3. Non-compartmental ultrafiltrate PK: Table 2. Fitted curve and data: Figure 4A.",
    sep = " "
  )
  vignette <- "Yang_2021_danofloxacin_pig"

  units <- list(
    time = "h",
    dosing = "h*ug/mL (ileum ultrafiltrate AUC over 24 h, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation; the signed 24 h change in E. coli count in the ultrafiltrate sample)"
  )

  depends <- "AUC_DANOFLOXACIN_ILEUM"

  covariateData <- list(
    AUC_DANOFLOXACIN_ILEUM = list(
      description = "Danofloxacin area under the ileum-ultrafiltrate concentration-time curve over 24 h (AUC24h), the numerator of the AUC24h/MIC PK/PD index",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Ileum ultrafiltrate is luminal fluid drawn through an implanted ultrafiltration probe, ",
        "so it carries free (unbound) drug only. In the ex vivo experiment the fit was built on, ",
        "each ultrafiltrate sample was incubated with the inoculum at its own constant ",
        "concentration for 24 h, so AUC_DANOFLOXACIN_ILEUM = 24 * sample concentration; the ",
        "Figure 4 points pair as AUC24h/MIC = 24 * C/MIC (EC50 114.78 h vs 4.79). The in vivo ",
        "non-compartmental AUC0-24 after 2.5 mg/kg intramuscularly was 85.32 +/- 8.57 h*ug/mL ",
        "(Table 2), giving AUC/MIC = 170.64 h (Table 4). Set to 0 for the drug-free control so ",
        "the sigmoid term vanishes and the prediction reduces to e0."
      ),
      source_name = "AUC24h (Yang 2021 Materials and methods, 'PK-PD integration for DAN in ileum ultrafiltrate'; Table 2 AUC0-24, Ultrafiltrate column)"
    )
  )

  population <- list(
    species = "pig (Duroc x Landrace crossbred piglets, castrated males)",
    n_subjects = 6L,
    n_studies = 1L,
    weight_range = "21-35 kg",
    sex_female_pct = 0,
    organism = "Escherichia coli HP501 (O158), an enteropathogenic (EPEC) laboratory strain selected as the most lethal of four O158 strains in a mouse pathogenicity test (Table 1). MIC 0.5 ug/mL, MBC 0.5 ug/mL and MPC 4 ug/mL in Mueller-Hinton broth (Table 3); the broth MIC is the index denominator",
    system = "Ex vivo: ileum ultrafiltrate collected at 0-48 h after dosing through an ultrafiltration probe implanted surgically in the ileal lumen 10 cm from the caecum (dosed 72 h after implantation), incubated for 24 h with E. coli HP501 at an inoculum of about 1.49 x 10^6 CFU/mL",
    disease_state = "healthy (uninfected) piglets; the bacteria were exposed ex vivo",
    dose_range = "single 2.5 mg/kg intramuscular dose of danofloxacin",
    regions = "China (Harbin Veterinary Research Institute; Northeast Agricultural University)",
    notes = "Plasma (0.25-24 h) and ileum ultrafiltrate (1-48 h) were assayed by HPLC-fluorescence (LOQ 0.01 ug/mL). WinNonlin 5.2.1 fitted the plasma to a two-compartment model and the ultrafiltrate non-compartmentally (Table 2). Yang 2021 fitted the same inhibitory sigmoid Emax curve to the ex vivo kill data against AUC24h/MIC and against C/MIC (Cmax/MIC) and reports both in Table 5, so both are packaged."
  )

  ini({
    # =================================================================
    # Yang 2021 Table 5, AUC24h/MIC column
    # =================================================================
    # Results print the fitted curve with numbers:
    #   E = 2.32 - 6.67 * C^4.51 / (114.78^4.51 + C^4.51)
    # which is the Methods form E = Emax - (Emax - E0) * C^N / (EC50^N + C^N)
    # with Table 5 'Emax' = 2.32 (the drug-free growth, despite the Methods
    # wording) and 'Emax - E0' = 6.67. The file uses canonical roles:
    #   E = e0 - imax * C^N / (EC50^N + C^N)
    # e0 = 2.32 is the effect at zero exposure; imax = 6.67 the maximal
    # reduction, so the curve levels off at 2.32 - 6.67 = -4.35 (Table 5
    # 'E0' = -4.36, which differs by rounding). The 6.67 span, not
    # 2.32 + 4.36 = 6.68, is what reproduces the Table 5 targets.
    e0 <- 2.32
    label("Change in E. coli count over 24 h at zero exposure (log10 CFU/mL)") # Yang 2021 Table 5, AUC24h/MIC column, 'Emax' = 2.32 +/- 0.10; Results equation 'E = 2.32 - ...'
    limax <- log(6.67)
    label("Log maximal reduction in the 24 h change in E. coli count Imax (log10 CFU/mL)") # Yang 2021 Table 5, AUC24h/MIC column, 'Emax - E0' = 6.67 +/- 0.20; Results equation '6.67 * C^4.51'
    lec50 <- log(114.78)
    label("Log AUC24h/MIC producing half the maximal reduction EC50 (h)") # Yang 2021 Table 5, AUC24h/MIC column, EC50 = 114.78 +/- 3.79 h
    lhill <- log(4.51)
    label("Log Hill coefficient N of the index-effect curve (unitless)") # Yang 2021 Table 5, AUC24h/MIC column, N = 4.51 +/- 0.40

    # =================================================================
    # Minimum inhibitory concentration (index denominator)
    # =================================================================
    # FIXED: a measured strain property. The Table 2 ultrafiltrate AUC0-24
    # (85.32) divided by 0.5 gives the Table 4 AUC/MIC of 170.64 h.
    mic <- fixed(0.5)
    label("Danofloxacin MIC against E. coli HP501 (O158) in MH broth (ug/mL)") # Yang 2021 Table 3, MIC = 0.5 ug/mL in MH broth

    # =================================================================
    # Residual error
    # =================================================================
    # Table 5 reports R^2 = 0.99 and AIC = 131.23 for this fit and no
    # residual SD.
    addSd <- fixed(0)
    label("Additive residual SD on the 24 h change; 0; not reported in Yang 2021 (log10 CFU/mL)") # Yang 2021 Table 5 reports R^2 and AIC only
  })

  model({
    imax <- exp(limax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index AUC24h/MIC (h)
    aucmic <- AUC_DANOFLOXACIN_ILEUM / mic

    # Signed 24 h change in log10 CFU/mL (positive = growth, negative =
    # kill): e0 at zero exposure, e0 - imax at saturating exposure.
    Cc <- e0 - imax * aucmic^hill / (ec50^hill + aucmic^hill)
    Cc ~ add(addSd)
  })
}
