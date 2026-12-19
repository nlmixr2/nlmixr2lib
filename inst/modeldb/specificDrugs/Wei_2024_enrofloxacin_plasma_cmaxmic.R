Wei_2024_enrofloxacin_plasma_cmaxmic <- function() {
  description <- paste0(
    "Preclinical (chick, Sanhuang). Inhibitory sigmoid Emax PK/PD-index model for the ",
    "antibacterial effect of oral enrofloxacin (ENR, analysed as ENR plus active metabolite ",
    "ciprofloxacin in ENR molar equivalents) against Klebsiella pneumoniae clinical isolate ",
    "ZJ42 in an intratracheal chick pulmonary infection model. This file carries the fit driven ",
    "by the Cmax/MIC index computed from plasma free drug PK data (plasma protein binding ",
    "20.18% by equilibrium dialysis). Wei 2024 'PK / PD Integration and Modeling' parameterises ",
    "the effect as E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N), where E is the SIGNED ",
    "difference in lung K. pneumoniae load in log10 CFU/mL between the treated group and the ",
    "untreated control group at 72 h (negative = bacterial reduction), and Ce = Cmax/MIC. ",
    "NOTE THE INVERTED NAMING, identical to the sibling models Wei_2026_cefquinome_enrofloxacin_* ",
    "and Gao_2025_cefquinome_pkpd_index: Wei 2024 defines its Emax as the change in the ",
    "UNTREATED CONTROL group and its E0 as the maximum antibacterial effect, which is the ",
    "reverse of the usual convention. This file therefore maps Wei 2024's Emax = 0.002 onto ",
    "the canonical `e0` (effect at zero exposure) and Wei 2024's E0 = -4.644 onto the canonical ",
    "`emax` (maximal drug effect), and writes the algebraically identical ",
    "E = e0 - (e0 - emax) * Ce^N / (Ce^N + EC50^N). No value is altered by the remapping. ",
    "Parameters from Wei 2024 Table 9, Plasma / Cmax/MIC column: e0 = 0.002, emax = -4.644 ",
    "log10 CFU/mL, EC50 = 7.393, Hill N = 0.511 (R^2 = 0.990). These parameters reproduce ",
    "Figure 4A1 and yield R^2 = 0.992 (squared correlation) against Table 8; note that the ",
    "Table 9 '3 Log10 CFU/mL reduction' row prints 9.479 whereas solving E = -3 with these ",
    "parameters gives 24.020 (see vignette Errata: 9.479 is reproduced if -4.644 is replaced by ",
    "-5.644 in the inversion, a one-digit slip in the hand calculation). ",
    "There is NO PK component: Wei 2024 analysed plasma and lung concentrations ",
    "non-compartmentally in Phoenix 8.4 (Tables 5 and 6) and published no structural PK model, ",
    "so exposure enters as the externally supplied covariate CMAX_ENROFLOXACIN divided by the ",
    "fixed challenge-strain MIC parameter mic = 0.125 ug/mL (which reproduces every measured ",
    "plasma Cmax/MIC value in Table 8). Wei 2024 reports neither between-subject variability ",
    "nor a residual error magnitude for the PK/PD fit, so there are no eta parameters and ",
    "addSd is FIXED at 0; the model is intended for deterministic typical-value simulation. ",
    "Sibling models from the same paper: Wei_2024_enrofloxacin_plasma_aucmic, ",
    "Wei_2024_enrofloxacin_plasma_tmsw, Wei_2024_enrofloxacin_lung_cmaxmic, ",
    "Wei_2024_enrofloxacin_lung_aucmic and Wei_2024_enrofloxacin_lung_tmsw."
  )
  reference <- paste(
    "Wei Y, Li Y, Zhao H, Zhao Y, Wang Y, Ding H. (2024).",
    "Pharmacokinetic/pharmacodynamic relationships of enrofloxacin against",
    "Klebsiella pneumoniae in an in vivo infection model in young chicks.",
    "Poultry Science 103:103868.",
    "doi:10.1016/j.psj.2024.103868. PMCID: PMC11190714.",
    "Model equation: Materials and Methods, 'PK / PD Integration and Modeling'.",
    "Parameter estimates: Table 9, Plasma / Cmax/MIC column.",
    "PK/PD index and effect data: Table 8. Non-compartmental PK: Tables 5 and 6.",
    sep = " "
  )
  vignette <- "Wei_2024_enrofloxacin"

  units <- list(
    time = "h",
    dosing = "ug/mL (enrofloxacin free plasma peak concentration Cmax, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("CMAX_ENROFLOXACIN")

  covariateData <- list(
    CMAX_ENROFLOXACIN = list(
      description = "Peak free plasma concentration (Cmax) of enrofloxacin plus active metabolite ciprofloxacin (converted to enrofloxacin molar equivalents) after oral administration, used as the numerator of the Cmax/MIC PK/PD index",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Divided by the model's fixed mic parameter (0.125 ug/mL for K. pneumoniae ZJ42) to form ",
        "the dimensionless Cmax/MIC index driving the sigmoid. Wei 2024 measured plasma ",
        "concentrations of ENR + CIP by HPLC in infected chicks, adjusted for 20.18% plasma ",
        "protein binding (equilibrium dialysis), and derived Cmax non-compartmentally in Phoenix ",
        "8.4 (Table 3 / Table 5: 0.499, 1.348, 3.368 and 7.161 ug/mL at 5, 10, 20 and 40 mg/kg; ",
        "dividing by 0.125 ug/mL reproduces Table 8 Cmax/MIC values 3.99, 10.78, 26.94 and 57.29). ",
        "Values for 2.5 and 7.5 mg/kg (0.170 and 1.090 ug/mL, corresponding to Table 8 Cmax/MIC ",
        "1.36 and 8.72) were interpolated linearly from the four measured doses. Set to 0 for the ",
        "untreated blank control so the sigmoid term vanishes and the predicted 72 h change ",
        "reduces to e0. Plasma-matrix member; use CMAX_ENROFLOXACIN_LUNG for the lung model."
      ),
      source_name = "Cmax (Wei 2024 Table 5, free drug in plasma; numerator of Cmax/MIC in Table 8)"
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
    notes = "The 288 chicks are the pharmacodynamic cohort (9 groups of 32 chicks, n = 8 per group per time point at 0, 24, 48 and 72 h; Table 7). A separate 380-chick cohort in 4 dose groups (5, 10, 20 and 40 mg/kg, n = 6 per time point from 0 to 72 h) supplied the non-compartmental PK of Tables 3-6, and 60 chicks (30 tracheal, 30 intraperitoneal) established the infection route (Materials and Methods prints a total of n = 698 1-day-old chicks). Plasma protein binding was 20.18% by equilibrium dialysis, so plasma PK is reported as FREE drug; ciprofloxacin concentrations were converted to enrofloxacin molar equivalents and summed with enrofloxacin. Wei 2024 fitted the inhibitory sigmoid Emax equation independently to three PK/PD indices (Cmax/MIC, AUC72h/MIC and %TMSW) in two matrices (plasma free drug and lung) and prints all six parameter sets in Table 9, so all six are packaged."
  )

  ini({
    # =================================================================
    # Wei 2024 Table 9 -- inhibitory sigmoid Emax PK/PD-index model
    # matrix: plasma free drug   index: Cmax/MIC
    # =================================================================
    # Wei 2024 equation as printed (Materials and Methods, 'PK / PD
    # Integration and Modeling'):
    #   E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N)
    # with Wei 2024's inverted parameter definitions:
    #   'Emax is the change in the control group (log10 CFU/mL) from 0 h to 72 h'
    #   'E0 is the maximum value of the antibacterial effect'
    # Canonical remapping (no value changed, only label roles):
    #   e0   <- Wei 2024 Emax = 0.002   (effect at zero exposure)
    #   emax <- Wei 2024 E0   = -4.644  (maximal drug effect)
    # E is a signed log10 CFU/mL difference from the untreated control,
    # so e0 and emax stay on the natural scale; EC50 and Hill N are
    # strictly positive and carried on the log scale.
    e0 <- 0.002
    label("Difference in lung K. pneumoniae load from untreated control at zero exposure (log10 CFU/mL)")  # Wei 2024 Table 9, Plasma block, Cmax/MIC column, 'Emax' = 0.002
    emax <- -4.644
    label("Maximal difference in lung K. pneumoniae load from untreated control; negative = reduction (log10 CFU/mL)")  # Wei 2024 Table 9, Plasma block, Cmax/MIC column, 'E0' = -4.644
    lec50 <- log(7.393)
    label("Log Cmax/MIC index producing 50% of the maximal antibacterial effect EC50 (unitless)")  # Wei 2024 Table 9, Plasma block, Cmax/MIC column, EC50 = 7.393
    lhill <- log(0.511)
    label("Log Hill coefficient N defining the steepness of the index-effect curve (unitless)")  # Wei 2024 Table 9, Plasma block, Cmax/MIC column, Hill's slope = 0.511

    # =================================================================
    # Minimum inhibitory concentration (index denominator)
    # =================================================================
    # Measured property of the challenge strain K. pneumoniae ZJ42, not
    # a fitted parameter. Fixed so users can re-target to another MIC.
    mic <- fixed(0.125)
    label("Enrofloxacin and ciprofloxacin MIC against K. pneumoniae ZJ42 in MH II broth (ug/mL)")  # Wei 2024 Results, 'Susceptibility Testing': MIC = 0.125 ug/mL for ENR and CIP against ZJ42

    # =================================================================
    # Residual error
    # =================================================================
    # Wei 2024 Table 9 reports R^2 = 0.990 only, with no residual SD
    # and no parameter standard errors, so addSd is fixed at 0.
    addSd <- fixed(0)
    label("Additive residual SD on control-referenced 72 h change; 0, not reported in Wei 2024 (log10 CFU/mL)")  # Wei 2024 Table 9 reports R^2 only, no residual SD or standard errors
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index Cmax/MIC formed from free plasma peak concentration and strain MIC.
    ce <- CMAX_ENROFLOXACIN / mic

    # Wei 2024 inhibitory sigmoid Emax equation in canonical parameter roles.
    # Cc is the signed difference in lung K. pneumoniae load vs untreated
    # control at 72 h in log10 CFU/mL (negative = reduction).
    Cc <- e0 - (e0 - emax) * ce^hill / (ce^hill + ec50^hill)
    Cc ~ add(addSd)
  })
}
