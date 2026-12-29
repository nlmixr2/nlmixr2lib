Wei_2024_enrofloxacin_lung_cmaxmic <- function() {
  description <- paste0(
    "Preclinical (chick, Sanhuang). Inhibitory sigmoid Emax PK/PD-index model for the ",
    "antibacterial effect of oral enrofloxacin (ENR, analysed as ENR plus active metabolite ",
    "ciprofloxacin in ENR molar equivalents) against Klebsiella pneumoniae clinical isolate ",
    "ZJ42 in an intratracheal chick pulmonary infection model. This file carries the fit driven ",
    "by the Cmax/MIC index computed from total lung-tissue PK data. Wei 2024 'PK / PD ",
    "Integration and Modeling' parameterises the effect as ",
    "E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N), where E is the SIGNED difference in lung ",
    "K. pneumoniae load in log10 CFU/mL between the treated group and the untreated control ",
    "group at 72 h (negative = bacterial reduction), and Ce = Cmax/MIC. ",
    "NOTE THE INVERTED NAMING, identical to the sibling models Wei_2026_cefquinome_enrofloxacin_* ",
    "and Gao_2025_cefquinome_pkpd_index: Wei 2024 defines its Emax as the change in the ",
    "UNTREATED CONTROL group and its E0 as the maximum antibacterial effect, which is the ",
    "reverse of the usual convention. This file therefore maps Wei 2024's Emax = 0.001 onto ",
    "the canonical `e0` (effect at zero exposure) and Wei 2024's E0 = -4.998 onto the canonical ",
    "`emax` (maximal drug effect), and writes the algebraically identical ",
    "E = e0 - (e0 - emax) * Ce^N / (Ce^N + EC50^N). No value is altered by the remapping. ",
    "Parameters from Wei 2024 Table 9, Lung / Cmax/MIC column: e0 = 0.001, emax = -4.998 ",
    "log10 CFU/mL, EC50 = 18.347, Hill N = 0.359 (R^2 = 0.929). ",
    "There is NO PK component: Wei 2024 analysed plasma and lung concentrations ",
    "non-compartmentally in Phoenix 8.4 (Tables 5 and 6) and published no structural PK model, ",
    "so exposure enters as the externally supplied covariate CMAX_ENROFLOXACIN_LUNG divided by ",
    "the fixed challenge-strain MIC parameter mic = 0.125 ug/mL (treating 1 g lung tissue as ",
    "1 mL, as Wei 2024 does in Table 6 and Table 8). Wei 2024 reports neither between-subject ",
    "variability nor a residual error magnitude for the PK/PD fit, so there are no eta ",
    "parameters and addSd is FIXED at 0; the model is intended for deterministic typical-value ",
    "simulation. Sibling models from the same paper: Wei_2024_enrofloxacin_plasma_cmaxmic, ",
    "Wei_2024_enrofloxacin_plasma_aucmic, Wei_2024_enrofloxacin_plasma_tmsw, ",
    "Wei_2024_enrofloxacin_lung_aucmic and Wei_2024_enrofloxacin_lung_tmsw."
  )
  reference <- paste(
    "Wei Y, Li Y, Zhao H, Zhao Y, Wang Y, Ding H. (2024).",
    "Pharmacokinetic/pharmacodynamic relationships of enrofloxacin against",
    "Klebsiella pneumoniae in an in vivo infection model in young chicks.",
    "Poultry Science 103:103868.",
    "doi:10.1016/j.psj.2024.103868. PMCID: PMC11190714.",
    "Model equation: Materials and Methods, 'PK / PD Integration and Modeling'.",
    "Parameter estimates: Table 9, Lung / Cmax/MIC column.",
    "PK/PD index and effect data: Table 8. Non-compartmental PK: Tables 5 and 6.",
    sep = " "
  )
  vignette <- "Wei_2024_enrofloxacin"

  units <- list(
    time = "h",
    dosing = "ug/g (enrofloxacin lung-tissue peak concentration Cmax, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("CMAX_ENROFLOXACIN_LUNG")

  covariateData <- list(
    CMAX_ENROFLOXACIN_LUNG = list(
      description = "Peak total lung-tissue concentration (Cmax) of enrofloxacin plus active metabolite ciprofloxacin (converted to enrofloxacin molar equivalents) after oral administration, used as the numerator of the lung Cmax/MIC PK/PD index",
      units = "ug/g",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Divided by the model's fixed mic parameter (0.125 ug/mL for K. pneumoniae ZJ42) to form ",
        "the dimensionless lung Cmax/MIC index driving the sigmoid. Wei 2024 reports lung ",
        "homogenate concentrations in ug/g (Table 4) and writes lung Cmax in ug/mL (Table 6), ",
        "treating 1 g of lung tissue as 1 mL so dividing by MIC in ug/mL yields a dimensionless ",
        "ratio. Measured lung peaks at 5, 10, 20 and 40 mg/kg are 1.289, 2.122, 4.689 and ",
        "11.181 ug/g (reproducing Table 8 lung Cmax/MIC 10.35, 16.98, 37.51 and 89.45); ",
        "interpolated values for 2.5 and 7.5 mg/kg are 0.140 and 1.580 ug/g (Table 8 Cmax/MIC ",
        "1.12 and 12.64). Set to 0 for the untreated blank control so the sigmoid term vanishes ",
        "and the predicted 72 h change reduces to e0. Lung-matrix member; use CMAX_ENROFLOXACIN ",
        "for the plasma free drug model."
      ),
      source_name = "Cmax (Wei 2024 Table 6, drug in lungs; numerator of lung Cmax/MIC in Table 8)"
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
    notes = "The 288 chicks are the pharmacodynamic cohort (9 groups of 32 chicks, n = 8 per group per time point at 0, 24, 48 and 72 h; Table 7). A separate 380-chick cohort in 4 dose groups (5, 10, 20 and 40 mg/kg, n = 6 per time point from 0 to 72 h) supplied the non-compartmental PK of Tables 3-6, and 60 chicks (30 tracheal, 30 intraperitoneal) established the infection route (Materials and Methods prints a total of n = 698 1-day-old chicks). Lung concentrations are total ENR + CIP (in enrofloxacin molar equivalents) and exceed free plasma concentrations by roughly 1.5-2.6x across doses, reflecting pulmonary accumulation."
  )

  ini({
    # =================================================================
    # Wei 2024 Table 9 -- inhibitory sigmoid Emax PK/PD-index model
    # matrix: lung   index: Cmax/MIC
    # =================================================================
    # Wei 2024 equation as printed (Materials and Methods, 'PK / PD
    # Integration and Modeling'):
    #   E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N)
    # Canonical remapping (Wei 2024 inverts Emax and E0 labels):
    #   e0   <- Wei 2024 Emax = 0.001   (effect at zero exposure)
    #   emax <- Wei 2024 E0   = -4.998  (maximal drug effect)
    e0 <- 0.001
    label("Difference in lung K. pneumoniae load from untreated control at zero exposure (log10 CFU/mL)")  # Wei 2024 Table 9, Lung block, Cmax/MIC column, 'Emax' = 0.001
    emax <- -4.998
    label("Maximal difference in lung K. pneumoniae load from untreated control; negative = reduction (log10 CFU/mL)")  # Wei 2024 Table 9, Lung block, Cmax/MIC column, 'E0' = -4.998
    lec50 <- log(18.347)
    label("Log lung Cmax/MIC index producing 50% of the maximal antibacterial effect EC50 (unitless)")  # Wei 2024 Table 9, Lung block, Cmax/MIC column, EC50 = 18.347
    lhill <- log(0.359)
    label("Log Hill coefficient N defining the steepness of the index-effect curve (unitless)")  # Wei 2024 Table 9, Lung block, Cmax/MIC column, Hill's slope = 0.359

    # =================================================================
    # Minimum inhibitory concentration (index denominator)
    # =================================================================
    mic <- fixed(0.125)
    label("Enrofloxacin and ciprofloxacin MIC against K. pneumoniae ZJ42 in MH II broth (ug/mL)")  # Wei 2024 Results, 'Susceptibility Testing': MIC = 0.125 ug/mL for ENR and CIP against ZJ42

    # =================================================================
    # Residual error
    # =================================================================
    addSd <- fixed(0)
    label("Additive residual SD on control-referenced 72 h change; 0, not reported in Wei 2024 (log10 CFU/mL)")  # Wei 2024 Table 9 reports R^2 only, no residual SD or standard errors
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index lung Cmax/MIC (1 g lung treated as 1 mL, per Wei 2024 Table 6).
    ce <- CMAX_ENROFLOXACIN_LUNG / mic

    # Wei 2024 inhibitory sigmoid Emax equation in canonical parameter roles.
    Cc <- e0 - (e0 - emax) * ce^hill / (ce^hill + ec50^hill)
    Cc ~ add(addSd)
  })
}
