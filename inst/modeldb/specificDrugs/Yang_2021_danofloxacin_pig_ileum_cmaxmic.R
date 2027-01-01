Yang_2021_danofloxacin_pig_ileum_cmaxmic <- function() {
  description <- paste0(
    "Preclinical (pig, Duroc x Landrace crossbred piglets). Ex vivo inhibitory sigmoid Emax ",
    "PK/PD-index model for danofloxacin against the enteropathogenic Escherichia coli strain ",
    "HP501 (O158) in ileum ultrafiltrate collected by an implanted ultrafiltration probe after a ",
    "single 2.5 mg/kg intramuscular dose. This file carries the fit driven by the Cmax/MIC ",
    "index (Yang 2021 Table 5, Cmax/MIC column; C/MIC in Figure 4B). E is the signed change in E. coli count ",
    "(log10 CFU/mL) after 24 h of incubation in the ultrafiltrate sample relative to the ",
    "starting inoculum (about 1.49 x 10^6 CFU/mL); positive = net growth, negative = net kill. ",
    "The fit is encoded as E = e0 - imax * C^N / (EC50^N + C^N), the form Yang 2021 prints ",
    "with numbers for its AUC24h/MIC sibling, with e0 = 2.32 (the drug-free growth, labelled ",
    "Emax in Table 5) and imax = 6.69 (the Table 5 row 'Emax - E0'); it reproduces every ",
    "Cmax/MIC target of Table 5 (4.16, 6.49 and 9.05 for E = 0, -3 and -4). ",
    "There is NO PK component: the plasma two-compartment fit is reported only as ",
    "half-life, clearance and Vss, and the ultrafiltrate was analysed non-compartmentally, so ",
    "exposure enters as the covariate CMAX_DANOFLOXACIN_ILEUM (peak ileum ultrafiltrate ",
    "concentration), divided by the fixed strain MIC of 0.5 ug/mL. In the ex vivo design each ",
    "ultrafiltrate sample is incubated at its own constant concentration for 24 h, so its ",
    "Cmax is the sample concentration itself. No residual SD or between-animal variability ",
    "is reported, so there are no etas and addSd is FIXED at 0 (typical-value simulation only). ",
    "Sibling model: Yang_2021_danofloxacin_pig_ileum_aucmic."
  )
  reference <- paste(
    "Yang Y, Cheng P, Xiao T, Ulziikhutag J, Yu H, Li J, Liu R, Muhammad I, Zhang X. (2021).",
    "Pharmacokinetics and pharmacodynamics integration of danofloxacin against Eschrichia coli",
    "in piglet ileum ultrafiltration probe model. Scientific Reports 11:681.",
    "doi:10.1038/s41598-020-80272-7. PMCID: PMC7804201.",
    "Model equation: Materials and methods, 'PK-PD integration for DAN in ileum ultrafiltrate',",
    "and the fitted equation printed in Results, 'PK-PD integration for DAN in ileum",
    "ultrafiltrate'. Parameter estimates and targets: Table 5, Cmax/MIC column.",
    "MIC: Table 3. Non-compartmental ultrafiltrate PK: Table 2. Fitted curve and data: Figure 4B.",
    sep = " "
  )
  vignette <- "Yang_2021_danofloxacin_pig"

  units <- list(
    time = "h",
    dosing = "ug/mL (peak ileum ultrafiltrate concentration, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation; the signed 24 h change in E. coli count in the ultrafiltrate sample)"
  )

  depends <- "CMAX_DANOFLOXACIN_ILEUM"

  covariateData <- list(
    CMAX_DANOFLOXACIN_ILEUM = list(
      description = "Danofloxacin peak concentration in ileum ultrafiltrate (Cmax), the numerator of the Cmax/MIC PK/PD index",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Ileum ultrafiltrate is luminal fluid drawn through an implanted ultrafiltration probe, ",
        "so it carries free (unbound) drug only. In the ex vivo experiment the fit was built on, ",
        "each ultrafiltrate sample was incubated with the inoculum at its own constant ",
        "concentration for 24 h, so CMAX_DANOFLOXACIN_ILEUM is the sample concentration ",
        "(Figure 4B axis 'C/MIC'). The in vivo peak after 2.5 mg/kg intramuscularly was ",
        "6.66 +/- 0.92 ug/mL at 6 h (Table 2), giving Cmax/MIC = 13.32 (Table 4). Set to 0 for ",
        "the drug-free control so the sigmoid term vanishes and the prediction reduces to e0."
      ),
      source_name = "C / Cmax (Yang 2021 Materials and methods, 'PK-PD integration for DAN in ileum ultrafiltrate'; Table 2 Cmax, Ultrafiltrate column; Figure 4B 'C/MIC')"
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
    # Yang 2021 Table 5, Cmax/MIC column
    # =================================================================
    # Methods form: E = Emax - (Emax - E0) * C^N / (EC50^N + C^N), where
    # Table 5 'Emax' = 2.32 is the drug-free growth (despite the Methods
    # wording) and 'E0' = -4.37 the saturating level; 'Emax - E0' = 6.69.
    # The file uses canonical roles:
    #   E = e0 - imax * C^N / (EC50^N + C^N)
    # with e0 = 2.32 and imax = 6.69, the same form as the numerically
    # printed AUC24h/MIC equation of the Results.
    e0 <- 2.32
    label("Change in E. coli count over 24 h at zero exposure (log10 CFU/mL)") # Yang 2021 Table 5, Cmax/MIC column, 'Emax' = 2.32 +/- 0.10
    limax <- log(6.69)
    label("Log maximal reduction in the 24 h change in E. coli count Imax (log10 CFU/mL)") # Yang 2021 Table 5, Cmax/MIC column, 'Emax - E0' = 6.69 +/- 0.20
    lec50 <- log(4.79)
    label("Log Cmax/MIC producing half the maximal reduction EC50 (unitless)") # Yang 2021 Table 5, Cmax/MIC column, EC50 = 4.79 +/- 0.16 (printed unit 'h' applies to the AUC24h/MIC column only)
    lhill <- log(4.46)
    label("Log Hill coefficient N of the index-effect curve (unitless)") # Yang 2021 Table 5, Cmax/MIC column, N = 4.46 +/- 0.40

    # =================================================================
    # Minimum inhibitory concentration (index denominator)
    # =================================================================
    # FIXED: a measured strain property. The Table 2 ultrafiltrate Cmax
    # (6.66) divided by 0.5 gives the Table 4 Cmax/MIC of 13.32.
    mic <- fixed(0.5)
    label("Danofloxacin MIC against E. coli HP501 (O158) in MH broth (ug/mL)") # Yang 2021 Table 3, MIC = 0.5 ug/mL in MH broth

    # =================================================================
    # Residual error
    # =================================================================
    # Table 5 reports R^2 = 0.99 and AIC = 131.25 for this fit and no
    # residual SD.
    addSd <- fixed(0)
    label("Additive residual SD on the 24 h change; 0; not reported in Yang 2021 (log10 CFU/mL)") # Yang 2021 Table 5 reports R^2 and AIC only
  })

  model({
    imax <- exp(limax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index Cmax/MIC (unitless)
    cmaxmic <- CMAX_DANOFLOXACIN_ILEUM / mic

    # Signed 24 h change in log10 CFU/mL (positive = growth, negative =
    # kill): e0 at zero exposure, e0 - imax at saturating exposure.
    Cc <- e0 - imax * cmaxmic^hill / (ec50^hill + cmaxmic^hill)
    Cc ~ add(addSd)
  })
}
