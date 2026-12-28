Wei_2024_enrofloxacin_lung_tmsw <- function() {
  description <- paste0(
    "Preclinical (chick, Sanhuang). Inhibitory sigmoid Emax PK/PD-index model for the ",
    "antibacterial effect of oral enrofloxacin (ENR, analysed as ENR plus active metabolite ",
    "ciprofloxacin in ENR molar equivalents) against Klebsiella pneumoniae clinical isolate ",
    "ZJ42 in an intratracheal chick pulmonary infection model. This file carries the fit driven ",
    "by the %TMSW index (percentage of a 24 h dosing interval spent inside the mutant selection ",
    "window between MIC = 0.125 ug/mL and MPC = 0.750 ug/mL) computed from total lung-tissue ",
    "PK data. Wei 2024 'PK / PD Integration and Modeling' parameterises the effect as ",
    "E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N), where E is the SIGNED difference in lung ",
    "K. pneumoniae load in log10 CFU/mL between the treated group and the untreated control ",
    "group at 72 h (negative = bacterial reduction), and Ce = %TMSW (0-100 percent scale). ",
    "NOTE THE INVERTED NAMING, identical to the sibling models Wei_2026_cefquinome_enrofloxacin_* ",
    "and Gao_2025_cefquinome_pkpd_index: Wei 2024 defines its Emax as the change in the ",
    "UNTREATED CONTROL group and its E0 as the maximum antibacterial effect, which is the ",
    "reverse of the usual convention. This file therefore maps Wei 2024's Emax = 0.075 onto ",
    "the canonical `e0` (effect at zero exposure) and Wei 2024's E0 = -3.000 onto the canonical ",
    "`emax` (maximal drug effect), and writes the algebraically identical ",
    "E = e0 - (e0 - emax) * Ce^N / (Ce^N + EC50^N). No value is altered by the remapping. ",
    "Parameters from Wei 2024 Table 9, Lung / %TMSW column: e0 = 0.075, emax = -3.000 ",
    "log10 CFU/mL, EC50 = 15.000%, Hill N = 4.000 (R^2 = 0.694). Because lung concentrations ",
    "exceed MPC (0.750 ug/mL) for much of the interval at 40 mg/kg, lung %TMSW turns over ",
    "(56.14% at 20 mg/kg falling to 26.36% at 40 mg/kg), yielding the lowest R^2 of the six ",
    "fits and an asymptotic maximal kill of exactly -3.000 log10 CFU/mL (so Table 9 reports no ",
    "finite 3 log10 CFU/mL target for this fit). ",
    "There is NO PK component: exposure enters directly as the externally supplied duration ",
    "statistic FTMSW_ENROFLOXACIN_LUNG (0-100 percent scale), which is already expressed ",
    "relative to MIC and MPC and has no mic divisor. Wei 2024 reports neither between-subject ",
    "variability nor a residual error magnitude for the PK/PD fit, so there are no eta ",
    "parameters and addSd is FIXED at 0; the model is intended for deterministic typical-value ",
    "simulation. Sibling models from the same paper: Wei_2024_enrofloxacin_plasma_cmaxmic, ",
    "Wei_2024_enrofloxacin_plasma_aucmic, Wei_2024_enrofloxacin_plasma_tmsw, ",
    "Wei_2024_enrofloxacin_lung_cmaxmic and Wei_2024_enrofloxacin_lung_aucmic."
  )
  reference <- paste(
    "Wei Y, Li Y, Zhao H, Zhao Y, Wang Y, Ding H. (2024).",
    "Pharmacokinetic/pharmacodynamic relationships of enrofloxacin against",
    "Klebsiella pneumoniae in an in vivo infection model in young chicks.",
    "Poultry Science 103:103868.",
    "doi:10.1016/j.psj.2024.103868. PMCID: PMC11190714.",
    "Model equation: Materials and Methods, 'PK / PD Integration and Modeling'.",
    "Parameter estimates: Table 9, Lung / %TMSW column.",
    "PK/PD index and effect data: Table 8. Non-compartmental PK: Tables 5 and 6.",
    sep = " "
  )
  vignette <- "Wei_2024_enrofloxacin"

  units <- list(
    time = "h",
    dosing = "percent (enrofloxacin lung-tissue %TMSW index, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("FTMSW_ENROFLOXACIN_LUNG")

  covariateData <- list(
    FTMSW_ENROFLOXACIN_LUNG = list(
      description = "Percentage of a 24 h dosing interval during which the total lung-tissue concentration of enrofloxacin plus active metabolite ciprofloxacin (in enrofloxacin molar equivalents) lies within the mutant selection window (MIC < C < MPC, 0.125-0.750 ug/mL for K. pneumoniae ZJ42)",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Carried whole on the 0-100 percent scale (not a 0-1 fraction) because EC50 = 15.000% is ",
        "on the percent scale and %TMSW is a duration statistic already defined relative to MIC ",
        "(0.125 ug/mL) and MPC (0.750 ug/mL). Wei 2024 Table 8 reports lung %TMSW values of 0, ",
        "16.79, 23.65, 18.91, 30.15, 56.14 and 26.36% for control and 2.5, 5, 7.5, 10, 20 and ",
        "40 mg/kg once daily for 3 days (non-monotone in dose because lung concentrations at ",
        "40 mg/kg spend substantial time above MPC = 0.750 ug/mL). Set to 0 for the untreated ",
        "blank control so the sigmoid term vanishes and the predicted 72 h change reduces to e0. ",
        "Lung-matrix member; use FTMSW_ENROFLOXACIN for the plasma free drug model."
      ),
      source_name = "%TMSW (Wei 2024 Table 6 and Table 8, Lung block)"
    )
  )

  population <- list(
    species = "chick (Sanhuang, Guangdong Academy of Agricultural Sciences), infected with Klebsiella pneumoniae",
    n_subjects = 288L,
    n_studies = 1L,
    age_range = "supplied at 1 day old, inoculated intratracheally at 7 days old",
    weight_range = "35-45 g (at 1 day old)",
    organism = "Klebsiella pneumoniae clinical isolate ZJ42 (16S rDNA confirmed; Veterinary Pharmacology Laboratory, South China Agricultural University). MIC 0.125 ug/mL and MPC 0.750 ug/mL for both enrofloxacin and ciprofloxacin; quality-control strain Escherichia coli ATCC 25922 (MIC 0.063 ug/mL for both)",
    system = "Intratracheal pulmonary infection model: 0.4 mL of 10^8 CFU/mL K. pneumoniae ZJ42 injected intratracheally into 7-day-old chicks. Lungs harvested from 8 chicks per group at 0, 24, 48 and 72 h after oral gavage, homogenised and spread-plated on antibiotic-free MacConkey agar (detection limit 50 CFU/mL)",
    disease_state = "experimentally induced Klebsiella pneumoniae pulmonary infection",
    dose_range = "Oral gavage of enrofloxacin: 6 multiple-dose groups (2.5, 5, 7.5, 10, 20 and 40 mg/kg once daily for 3 days) used for PK/PD fitting, plus untreated blank control and 2 single-dose reference groups (20 and 40 mg/kg once only)",
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = "The 288 chicks are the pharmacodynamic cohort (9 groups of 32 chicks, n = 8 per group per time point at 0, 24, 48 and 72 h; Table 7). A separate 380-chick cohort in 4 dose groups (5, 10, 20 and 40 mg/kg, n = 6 per time point from 0 to 72 h) supplied the non-compartmental PK of Tables 3-6, and 60 chicks (30 tracheal, 30 intraperitoneal) established the infection route (Materials and Methods prints a total of n = 698 1-day-old chicks). Lung %TMSW had the lowest correlation of the six fits (R^2 = 0.694) because pulmonary accumulation pushes the 40 mg/kg profile above MPC (0.750 ug/mL)."
  )

  ini({
    # =================================================================
    # Wei 2024 Table 9 -- inhibitory sigmoid Emax PK/PD-index model
    # matrix: lung   index: %TMSW
    # =================================================================
    # Wei 2024 equation as printed (Materials and Methods, 'PK / PD
    # Integration and Modeling'):
    #   E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N)
    # Canonical remapping (Wei 2024 inverts Emax and E0 labels):
    #   e0   <- Wei 2024 Emax = 0.075   (effect at zero exposure)
    #   emax <- Wei 2024 E0   = -3.000  (maximal drug effect)
    e0 <- 0.075
    label("Difference in lung K. pneumoniae load from untreated control at zero exposure (log10 CFU/mL)")  # Wei 2024 Table 9, Lung block, %TMSW column, 'Emax' = 0.075
    emax <- -3.000
    label("Maximal difference in lung K. pneumoniae load from untreated control; negative = reduction (log10 CFU/mL)")  # Wei 2024 Table 9, Lung block, %TMSW column, 'E0' = -3.000
    lec50 <- log(15.000)
    label("Log lung %TMSW index producing 50% of the maximal antibacterial effect EC50 (%)")  # Wei 2024 Table 9, Lung block, %TMSW column, EC50 = 15.000
    lhill <- log(4.000)
    label("Log Hill coefficient N defining the steepness of the index-effect curve (unitless)")  # Wei 2024 Table 9, Lung block, %TMSW column, Hill's slope = 4.000

    # =================================================================
    # Residual error
    # =================================================================
    addSd <- fixed(0)
    label("Additive residual SD on control-referenced 72 h change; 0, not reported in Wei 2024 (log10 CFU/mL)")  # Wei 2024 Table 9 reports R^2 only, no residual SD or standard errors
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index lung %TMSW (0-100 percent scale), carried whole as a duration statistic.
    ce <- FTMSW_ENROFLOXACIN_LUNG

    # Wei 2024 inhibitory sigmoid Emax equation in canonical parameter roles.
    Cc <- e0 - (e0 - emax) * ce^hill / (ce^hill + ec50^hill)
    Cc ~ add(addSd)
  })
}
