Zhang_2020_cefquinome_mouse_thigh <- function() {
  description <- paste0(
    "Preclinical (mouse, neutropenic female ICR; Actinobacillus pleuropneumoniae ",
    "thigh infection). Inhibitory sigmoid Emax PK/PD-integration model for the ",
    "24 h antibacterial effect of free cefquinome in THIGH INTERSTITIAL FLUID ",
    "(measured by microdialysis) against A. pleuropneumoniae CVCC259 (MIC ",
    "0.0078 ug/mL), driven by the %fT>MIC index (percentage of 24 h that free ",
    "thigh cefquinome exceeds the MIC). Zhang 2020 (Materials and Methods, ",
    "'PK/PD Integration of Cefquinome Against A. pleuropneumoniae') ",
    "parameterises the effect as E = Emax - (Emax - E0) * Ce^N / (Ce^N + EC50^N), ",
    "where E is the SIGNED change in thigh bacterial count in log10(CFU/thigh) ",
    "between 0 h (2 h post-infection) and 24 h after start of treatment ",
    "(positive = net growth, negative = net kill), and Ce is %fT>MIC. NOTE ",
    "THE INVERTED NAMING (matching sibling cefquinome models ",
    "Gao_2025_cefquinome_pkpd_index and ",
    "Wei_2026_cefquinome_enrofloxacin_plasma_tmic): Zhang 2020 defines its ",
    "Emax as the bacterial-count change in the untreated control group and ",
    "its E0 as the maximum antibacterial effect after drug administration. ",
    "This file maps Zhang 2020's Emax = 1.60 onto the canonical `e0` (effect ",
    "at zero exposure) and Zhang 2020's E0 = -4.40 onto the canonical `emax` ",
    "(maximal drug effect), writing the algebraically identical ",
    "E = e0 - (e0 - emax) * Ce^N / (Ce^N + EC50^N) without altering any value. ",
    "Parameters from Zhang 2020 Table 3 ('Values in thigh' column; R^2 = 0.96, ",
    "Figure 2): e0 = 1.60, emax = -4.40 log10 CFU/thigh, EC50 = 42.06%, ",
    "Hill N = 1.76. Inverting the packaged model reproduces the three ",
    "published bactericidal thigh %fT>MIC targets in Table 3 to within 0.004 ",
    "percentage points (36.11%, 52.96% and 82.68% for 1-, 2- and 3-log10 ",
    "CFU/thigh reductions); solving E = 0 returns 23.67% (consistent with ",
    "the curve in Figure 2) against the published static target of 21.74% ",
    "(see the vignette Errata). There is NO PK component: Zhang 2020 analysed ",
    "free thigh microdialysate concentrations (in vivo relative recovery ",
    "0.373) non-compartmentally in WinNonlin 5.2 (Table 2; mean T1/2beta = ",
    "0.88 +/- 0.07 h, mean thigh-to-plasma AUC ratio 0.591) and published no ",
    "structural PK model, so exposure enters as the covariate FTMIC_CEFQ ",
    "(0-100%). The model is purely algebraic with no ODE: Zhang 2020 counted ",
    "thigh bacteria only at 0 and 24 h and reported the baseline burden as a ",
    "range (6.23-6.53 log10 CFU/thigh) rather than a single mean. Neither ",
    "between-animal variability nor a residual error magnitude was reported ",
    "(Table 3 gives point estimates and Figure 2 gives R^2 only), so there are ",
    "no eta parameters and addSd is held at 0 for deterministic typical-value ",
    "simulation. The parallel free plasma fit is ",
    "Zhang_2020_cefquinome_mouse_plasma."
  )
  reference <- paste(
    "Zhang L, Zhou Z, Gu X, Huang S, Shen X, Ding H. (2020).",
    "Murine Thigh Microdialysis to Evaluate the Pharmacokinetic/Pharmacodynamic",
    "Integration of Cefquinome Against Actinobacillus pleuropneumoniae.",
    "Frontiers in Veterinary Science 7:448.",
    "doi:10.3389/fvets.2020.00448. PMID: 32851028. PMCID: PMC7419427.",
    "Model equation: Materials and Methods, 'PK/PD Integration of Cefquinome",
    "Against A. pleuropneumoniae'. Parameter estimates and targets: Table 3,",
    "'Values in thigh' column. Fitted curve: Figure 2 (bottom panel).",
    "Non-compartmental PK: Table 2 and Figure 1.",
    sep = " "
  )
  vignette <- "Zhang_2020_cefquinome"
  units <- list(
    time = "h",
    dosing = "percent (free thigh interstitial-fluid cefquinome %fT>MIC index, supplied as covariate FTMIC_CEFQ)",
    concentration = "log10 CFU/thigh (24 h change in bacterial count, log_cfu)"
  )

  depends <- c("FTMIC_CEFQ")

  covariateData <- list(
    FTMIC_CEFQ = list(
      description = "Percentage of the 24 h treatment interval during which the free thigh interstitial-fluid cefquinome concentration (measured by microdialysis) exceeds the MIC (0.0078 ug/mL) of Actinobacillus pleuropneumoniae CVCC259 (%fT>MIC)",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Supplied on the 0-100 percent scale (EC50 = 42.06% is on the same scale). ",
        "Zhang 2020 sampled thigh interstitial fluid via an MD-2000 linear microdialysis ",
        "probe (10 mm membrane, 30 kDa cut-off, Ringer's perfusate at 1.5 uL/min; mean ",
        "in vivo relative recovery by retrodialysis 0.373), analysed free thigh ",
        "concentrations after single subcutaneous doses of 0.04-10 mg/kg non-compartmentally ",
        "in WinNonlin 5.2 (Table 2; mean T1/2beta = 0.88 +/- 0.07 h, mean AUCinf/dose = ",
        "0.94 +/- 0.06 kg*h/L, mean penetration AUCthigh/AUCplasma = 0.59 +/- 0.02), and ",
        "extrapolated %fT>MIC across 30 subcutaneous dosing regimens (0.01-10 mg/kg/24 h ",
        "divided q3h, q6h, q8h, q12h or q24h). Set to 0 for untreated control mice so the ",
        "sigmoid term vanishes and the predicted 24 h change reduces to e0."
      ),
      source_name = "%fT>MIC (Zhang 2020 Materials and Methods, Table 3 'Values in thigh', and Figure 2 x-axis 'fT>MIC (%)')"
    )
  )

  population <- list(
    species = "mouse (ICR, specific-pathogen-free female, neutropenic, thigh-infected)",
    n_subjects = 250L,
    n_studies = 1L,
    age_range = "6 weeks",
    weight_range = "25-30 g",
    sex_female_pct = 100,
    organism = paste0(
      "Actinobacillus pleuropneumoniae standard strain CVCC259 (China Veterinary Culture ",
      "Collection Center, Qingdao, China); cefquinome MIC 0.0078 ug/mL in Tryptic Soy ",
      "Broth supplemented with 4% newborn bovine serum and 10 mg/L NAD by CLSI broth ",
      "microdilution (5 x 10^5 CFU/mL)"
    ),
    disease_state = paste0(
      "Neutropenic murine thigh infection model: cyclophosphamide 150 mg/kg IP 4 days and ",
      "100 mg/kg IP 1 day prior to infection; 0.1 mL of 10^6-10^7 CFU/mL suspension ",
      "injected IM into each thigh; treatment started 2 h post-infection at 6.23-6.53 ",
      "log10 CFU/thigh (nominal 10^6 CFU/thigh); untreated controls grew by 2.07 log10 ",
      "CFU/thigh over 24 h"
    ),
    dose_range = paste0(
      "PK: single SC doses of 0.04, 0.16, 0.63, 2.5 and 10 mg/kg (8 replicates per time ",
      "point; blood sampled 0.08-4 h by retro-orbital puncture, 24 mice/experiment; thigh ",
      "microdialysate sampled q15min for 6 h at 1.5 uL/min, 8 mice/experiment). PD: 6 ",
      "total daily SC doses (0.01, 0.04, 0.16, 0.63, 2.5 and 10 mg/kg/24 h) divided into ",
      "5 dosing intervals (q3h, q6h, q8h, q12h, q24h; 30 regimens, 2 mice/regimen, ",
      "repeated in triplicate)"
    ),
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = paste0(
      "Ethics approval 2017043 (South China Agricultural University). Microdialysis probe ",
      "MD-2000 (10 mm membrane, 30 kDa cut-off, Ringer's perfusate at 1.5 uL/min); mean ",
      "in vivo relative recovery by retrodialysis was 0.373 (range 24.6-43.3%, P = 0.058 ",
      "over 6 h). Plasma protein binding averaged 16.8% (free fraction 0.832). Mean ",
      "penetration ratio AUCthigh/AUCplasma was 0.591 (Table 2: 0.59 +/- 0.02, range ",
      "0.56-0.63). Of the three PK/PD indices tested in Figure 2, %fT>MIC gave the ",
      "highest R^2 in thigh dialysate (0.96 vs 0.87 for fAUC24h/MIC and 0.79 for ",
      "fCmax/MIC) and is the only index with parameters tabulated in Table 3. Sibling ",
      "model for free plasma: Zhang_2020_cefquinome_mouse_plasma."
    )
  )

  ini({
    # =================================================================
    # Zhang 2020 Table 3 -- inhibitory sigmoid Emax PK/PD integration
    # matrix: thigh interstitial fluid (microdialysis)
    # index: %fT>MIC (R^2 = 0.96, Figure 2)
    # =================================================================
    # Zhang 2020 equation as printed (Materials and Methods, 'PK/PD
    # Integration of Cefquinome Against A. pleuropneumoniae'):
    #   E = Emax - (Emax - E0) * Ce^N / (Ce^N + EC50^N)
    # with Zhang 2020's inverted definitions:
    #   'Emax': bacterial count change in the untreated control group
    #   'E0'  : maximum effect after administration of various drug dosages
    # Canonical roles:
    #   e0   <- Zhang 2020 'Emax' =  1.60 (effect at zero exposure)
    #   emax <- Zhang 2020 'E0'   = -4.40 (maximal drug effect)
    # Both are signed log10 changes per thigh and stay on the natural scale.
    # EC50 is strictly positive and carried as log; Hill coefficient N is
    # carried bare (paper does not report log-scale estimation).
    e0 <- 1.60
    label("Change in thigh A. pleuropneumoniae count over 24 h at zero exposure; per thigh (log10 CFU)")  # Zhang 2020 Table 3, 'Values in thigh', row 'Emax (Delta log10 CFU/thigh)' = 1.60
    emax <- -4.40
    label("Maximal change in thigh A. pleuropneumoniae count over 24 h; negative is reduction, per thigh (log10 CFU)")  # Zhang 2020 Table 3, 'Values in thigh', row 'E0 (Delta log10 CFU/thigh)' = -4.40
    lec50 <- log(42.06)
    label("Thigh %fT>MIC producing 50% of maximal antibacterial effect EC50 (%)")  # Zhang 2020 Table 3, 'Values in thigh', row 'EC50 (%)' = 42.06
    hill <- 1.76
    label("Hill coefficient N of the thigh %fT>MIC effect curve (unitless)")  # Zhang 2020 Table 3, 'Values in thigh', row 'Slope (N)' = 1.76 (natural-scale WinNonlin estimate)

    # =================================================================
    # Residual error
    # =================================================================
    # Zhang 2020 Table 3 reports point estimates and Figure 2 reports R^2
    # only, with no residual SD or standard errors, so addSd is held at 0
    # for deterministic typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on 24 h change in thigh bacterial load; not reported, per thigh (log10 CFU)")  # Zhang 2020 Table 3 and Figure 2 report R^2 = 0.96 only, no residual SD
  })

  model({
    ec50 <- exp(lec50)

    # Floor the Hill base at zero so non-integer hill = 1.76 stays finite.
    ce <- max(FTMIC_CEFQ, 0)

    # Zhang 2020 inhibitory sigmoid Emax equation with canonical parameter
    # roles: equals e0 (+1.60) at zero exposure and approaches emax (-4.40)
    # as exposure saturates. Output log_cfu is the signed 24 h change in
    # log10 CFU/thigh (Delta log10 CFU/thigh, negative = net bacterial kill).
    log_cfu <- e0 - (e0 - emax) * ce^hill / (ce^hill + ec50^hill)
    log_cfu ~ add(addSd)
  })
}
