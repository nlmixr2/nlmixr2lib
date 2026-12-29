Chen_2024_cefquinome_pig_tmic <- function() {
  description <- paste0(
    "Preclinical (pig, crossbred Landrace x Large White x Duroc). Inhibitory sigmoid Emax PK/PD-index ",
    "model for the antibacterial effect of intramuscular cefquinome against Actinobacillus ",
    "pleuropneumoniae CVCC259 in an intratracheal porcine lung infection model, driven by %fT>MIC: ",
    "the percentage of the 24 h treatment period during which the FREE (unbound) cefquinome ",
    "concentration in lung interstitial fluid, measured by lung microdialysis, exceeds the MIC of ",
    "0.008 ug/mL. This is the PK/PD index Chen 2024 selected as best describing efficacy ",
    "(R^2 = 0.96), and the only one of its three fits whose parameters are printed. ",
    "Chen 2024 equation 3 parameterises the effect as E = Emax - (Emax - E0) * Ce^N / (Ce^N + EC50^N), ",
    "where E is the change in lung A. pleuropneumoniae count (log10 CFU/g) over the 24 h after the ",
    "first dose, relative to the burden at the start of treatment (3 h after inoculation, mean ",
    "6.57 log10 CFU/g), and Ce is the PK/PD index. ",
    "NOTE THE INVERTED NAMING, identical to Gao_2025_cefquinome_pkpd_index and ",
    "Wei_2026_cefquinome_enrofloxacin_lung_tmic: Chen 2024 defines its Emax as the change in the ",
    "untreated CONTROL group and its E0 as the maximal antibacterial effect. This file maps ",
    "Chen 2024's Emax = 2.28 onto the canonical `e0` (effect at zero exposure) and its E0 = -3.82 ",
    "onto the canonical `emax` (maximal drug effect); no value is altered. ",
    "Parameters from Chen 2024 Table 2: e0 = 2.28, emax = -3.82 log10 CFU/g, EC50 = 27%, Hill N = 2.64. ",
    "There is NO PK component: Chen 2024 fitted one- or two-compartment models to each dose ",
    "group's mean lung dialysate profile separately in WinNonlin but printed only the secondary ",
    "parameters of those fits (Table 1: Tmax, Cmax, half-lives, AUC), and computed the PK/PD ",
    "indices non-compartmentally, so exposure enters as the externally supplied covariate ",
    "FTMIC_CEFQ (percent, 0-100). The output Cc is the paper's 24 h endpoint and is meant to be ",
    "read once per subject. Chen 2024 reports neither between-subject variability nor a residual ",
    "error magnitude, so there are no etas and addSd is FIXED at 0 (typical-value simulation). ",
    "Sibling models from the same paper, digitised from Figure 5: Chen_2024_cefquinome_pig_aucmic ",
    "and Chen_2024_cefquinome_pig_cmaxmic."
  )
  reference <- paste(
    "Chen Y, Li M, Su D, Xiong S, Feng Y, Deng Q, Ding H. (2024).",
    "Lung microdialysis and in vivo PK/PD integration of cefquinome against Actinobacillus",
    "pleuropneumoniae in a porcine experimental lung infection model.",
    "Frontiers in Veterinary Science 11:1390336. doi:10.3389/fvets.2024.1390336.",
    "PMID: 38596468. PMCID: PMC11002211.",
    "Model equation: Materials and methods, 'Data analysis', equation 3.",
    "Parameter estimates and index targets: Table 2. PK/PD-index data: Figure 5C.",
    sep = " "
  )
  vignette <- "Chen_2024_cefquinome_pig"

  units <- list(
    time = "h",
    dosing = "percent (cefquinome %fT>MIC index, supplied as a covariate)",
    concentration = "log10 CFU/g (observation: change in lung bacterial count over 24 h)"
  )

  covariateData <- list(
    FTMIC_CEFQ = list(
      description = "Cefquinome PK/PD index: the percentage of the 24 h treatment period during which the free cefquinome concentration in lung interstitial fluid (lung microdialysis dialysate) exceeds the MIC of 0.008 ug/mL",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Percent scale (0-100), matching the fitted EC50 of 27%. Chen 2024 computed the index ",
        "non-compartmentally from the lung dialysate concentrations of the single-dose PK study ",
        "(Figure 3, Table 1), combined with the A. pleuropneumoniae CVCC259 MIC of 0.008 ug/mL in ",
        "tryptic soy broth, for each of the ten dose-fractionation regimens (total daily doses 0.25, ",
        "0.5, 1, 2 and 4 mg/kg given once or as two equal doses 12 h apart). Set to 0 for an ",
        "untreated record, which returns e0."
      ),
      source_name = "%fT > MIC (Chen 2024 Table 2; Figure 5C x-axis 'fT>MIC (%)')"
    )
  )

  population <- list(
    species = "pig (crossbred Landrace x Large White x Duroc), infected with Actinobacillus pleuropneumoniae",
    n_subjects = 30L,
    n_studies = 1L,
    age_range = "6 weeks",
    weight_range = "13.5-15.0 kg",
    organism = "Actinobacillus pleuropneumoniae standard strain CVCC259 (Chinese Veterinary Microorganism Culture Collection Center); cefquinome MIC 0.008 ug/mL by CLSI broth microdilution in tryptic soy broth with 4% newborn bovine serum and 10 mg/L NAD",
    system = "Intratracheal lung infection: 0.2 mL/kg of an approximately 3.5 x 10^7 CFU/mL suspension. Treatment began 3 h after inoculation, when the lung burden was 5.97-6.88 log10 CFU/g (mean 6.57). Pigs were killed 24 h after the first dose; 5 g of lung from three areas was homogenised and plated in triplicate",
    disease_state = "experimentally induced Actinobacillus pleuropneumoniae pneumonia (porcine pleuropneumonia)",
    dose_range = "Intramuscular cefquinome. PD dose fractionation: total daily doses of 0.25, 0.5, 1, 2 and 4 mg/kg given once (q24h) or as two equal doses 12 h apart (q12h), 3 pigs per regimen. PK study: single doses of 0.125, 0.25, 0.5, 1, 2 and 4 mg/kg, 8 pigs per dose",
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = "n_subjects counts the 30 treated pigs of the dose-fractionation study (10 regimens x 3 pigs) that supplied the fitted effects; untreated saline controls were killed at 0 and 24 h (number not stated). A separate cohort of 48 infected pigs (8 per dose) supplied the lung microdialysis PK. Lung dialysate was sampled with a CMA 20 probe at 1.5 uL/min; in vivo relative recovery by retrodialysis was 47.23%. Chen 2024 fitted the same inhibitory sigmoid Emax model against fAUC24h/MIC (R^2 = 0.84), fCmax/MIC (R^2 = 0.72) and %fT>MIC (R^2 = 0.96) and concluded that cefquinome is time-dependent against A. pleuropneumoniae; %fT>MIC targets for stasis and 1, 2 and 3 log10 CFU/g reductions were 22.45, 28.86, 37.62 and 56.46%"
  )

  ini({
    # Chen 2024 equation 3 as printed (Materials and methods, 'Data
    # analysis'):  E = Emax - (Emax - E0) * Ce^N / (Ce^N + EC50^N)
    # with Chen 2024's own definitions, which INVERT the usual roles:
    #   'Emax represents the change of bacterial count in the control
    #    group lungs, E0 represents the maximum antibacterial effect'
    # Table 2 agrees: Emax = +2.28 (net growth without drug), E0 = -3.82.
    # This file uses canonical roles, e0 = Chen 2024's Emax and
    # emax = Chen 2024's E0, with the algebraically identical
    #   E = e0 - (e0 - emax) * Ce^N / (Ce^N + EC50^N).
    # e0 and emax are signed log10 changes and stay on the natural
    # scale; EC50 and N are strictly positive and are carried as logs.
    e0 <- 2.28
    label("Change in lung A. pleuropneumoniae count over 24 h at zero exposure (log10 CFU/g)") # Chen 2024 Table 2, 'Emax (delta Log10 CFU/g)' = 2.28, defined in Data analysis as the control-group change
    emax <- -3.82
    label("Maximal change in lung A. pleuropneumoniae count over 24 h; negative = reduction (log10 CFU/g)") # Chen 2024 Table 2, 'E0 (delta Log10 CFU/g)' = -3.82, defined in Data analysis as the maximum antibacterial effect
    lec50 <- log(27)
    label("Log %fT>MIC producing 50% of the maximal antibacterial effect EC50 (%)") # Chen 2024 Table 2, 'EC50 (%)' = 27
    lhill <- log(2.64)
    label("Log Hill coefficient N of the %fT>MIC-effect curve (unitless)") # Chen 2024 Table 2, 'Slope (N)' = 2.64

    # Chen 2024 reports R^2 only (Results; Figure 5C), with no residual
    # SD and no standard errors, so the residual SD is held at zero.
    addSd <- fixed(0)
    label("Additive residual SD on the 24 h change in log10 CFU/g; not reported in Chen 2024 (log10 CFU/g)") # not reported; Chen 2024 gives R^2 = 0.96 only
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # %fT>MIC index, supplied as a covariate on the percent scale.
    ce <- FTMIC_CEFQ

    # Chen 2024 equation 3 with canonical parameter roles. Cc is the
    # signed change in lung A. pleuropneumoniae count from the start of
    # treatment to 24 h (log10 CFU/g; negative = reduction).
    Cc <- e0 - (e0 - emax) * ce^hill / (ce^hill + ec50^hill)
    Cc ~ add(addSd)
  })
}
