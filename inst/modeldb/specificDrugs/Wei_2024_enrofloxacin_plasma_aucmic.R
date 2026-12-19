Wei_2024_enrofloxacin_plasma_aucmic <- function() {
  description <- paste0(
    "Preclinical (chick, Sanhuang). Inhibitory sigmoid Emax PK/PD-index model for the ",
    "antibacterial effect of oral enrofloxacin (ENR, analysed as ENR plus active metabolite ",
    "ciprofloxacin in ENR molar equivalents) against Klebsiella pneumoniae clinical isolate ",
    "ZJ42 in an intratracheal chick pulmonary infection model. This file carries the fit driven ",
    "by the AUC72h/MIC index computed from plasma free drug PK data (plasma protein binding ",
    "20.18% by equilibrium dialysis). Wei 2024 'PK / PD Integration and Modeling' parameterises ",
    "the effect as E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N), where E is the SIGNED ",
    "difference in lung K. pneumoniae load in log10 CFU/mL between the treated group and the ",
    "untreated control group at 72 h (negative = bacterial reduction), and Ce = AUC72h/MIC. ",
    "NOTE THE INVERTED NAMING, identical to the sibling models Wei_2026_cefquinome_enrofloxacin_* ",
    "and Gao_2025_cefquinome_pkpd_index: Wei 2024 defines its Emax as the change in the ",
    "UNTREATED CONTROL group and its E0 as the maximum antibacterial effect, which is the ",
    "reverse of the usual convention. This file therefore maps Wei 2024's Emax = 0.000 onto ",
    "the canonical `e0` (effect at zero exposure) and Wei 2024's E0 = -5.998 onto the canonical ",
    "`emax` (maximal drug effect), and writes the algebraically identical ",
    "E = e0 - (e0 - emax) * Ce^N / (Ce^N + EC50^N). No value is altered by the remapping. ",
    "Parameters from Wei 2024 Table 9, Plasma / AUC72h/MIC column: e0 = 0.000, emax = -5.998 ",
    "log10 CFU/mL, EC50 = 378.995 h, Hill N = 0.363 (R^2 = 0.982). This is the fit Wei 2024 ",
    "selected for clinical dose calculation (14.16 mg/kg once daily for 3 days). Solving E = -3 ",
    "returns AUC72h/MIC = 379.692 h against the published 3 log10 CFU/mL target of 379.691 h ",
    "(Table 9 and Abstract), matching to six significant figures. ",
    "There is NO PK component: Wei 2024 analysed plasma and lung concentrations ",
    "non-compartmentally in Phoenix 8.4 (Tables 5 and 6) and published no structural PK model, ",
    "so exposure enters as the externally supplied covariate AUC_ENROFLOXACIN_72H (cumulative ",
    "3-day free plasma AUC) divided by the fixed challenge-strain MIC parameter mic = 0.125 ug/mL. ",
    "Wei 2024 reports neither between-subject variability nor a residual error magnitude for ",
    "the PK/PD fit, so there are no eta parameters and addSd is FIXED at 0; the model is ",
    "intended for deterministic typical-value simulation. Sibling models from the same paper: ",
    "Wei_2024_enrofloxacin_plasma_cmaxmic, Wei_2024_enrofloxacin_plasma_tmsw, ",
    "Wei_2024_enrofloxacin_lung_cmaxmic, Wei_2024_enrofloxacin_lung_aucmic and ",
    "Wei_2024_enrofloxacin_lung_tmsw."
  )
  reference <- paste(
    "Wei Y, Li Y, Zhao H, Zhao Y, Wang Y, Ding H. (2024).",
    "Pharmacokinetic/pharmacodynamic relationships of enrofloxacin against",
    "Klebsiella pneumoniae in an in vivo infection model in young chicks.",
    "Poultry Science 103:103868.",
    "doi:10.1016/j.psj.2024.103868. PMCID: PMC11190714.",
    "Model equation: Materials and Methods, 'PK / PD Integration and Modeling'.",
    "Parameter estimates: Table 9, Plasma / AUC72h/MIC column.",
    "PK/PD index and effect data: Table 8. Non-compartmental PK: Tables 5 and 6.",
    sep = " "
  )
  vignette <- "Wei_2024_enrofloxacin"

  units <- list(
    time = "h",
    dosing = "h*ug/mL (enrofloxacin cumulative 72 h free plasma AUC, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("AUC_ENROFLOXACIN_72H")

  covariateData <- list(
    AUC_ENROFLOXACIN_72H = list(
      description = "Cumulative 72 h free plasma area under the concentration-time curve (AUC72h over three once-daily oral doses) of enrofloxacin plus active metabolite ciprofloxacin (converted to enrofloxacin molar equivalents), used as the numerator of the AUC72h/MIC PK/PD index",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Divided by the model's fixed mic parameter (0.125 ug/mL for K. pneumoniae ZJ42) to form ",
        "the AUC72h/MIC index (h) driving the sigmoid. Note that Wei 2024 Table 5 reports ",
        "SINGLE-DOSE AUC24h and AUC72h (3.02-43.70 ug*h/mL), whereas Table 8's multi-dose ",
        "AUC72h/MIC uses the cumulative 3-day exposure from three daily doses (approximately ",
        "AUC24h + 2 * AUC72h from Table 5: 9.075, 21.460, 45.363 and 128.808 h*ug/mL at 5, 10, ",
        "20 and 40 mg/kg, plus interpolated 0.570 and 16.290 h*ug/mL at 2.5 and 7.5 mg/kg). ",
        "Distinct from AUC_ENRO (24 h intestinal-content AUC in Li 2017): supplying a 24 h AUC ",
        "here would understate exposure roughly 3-fold. Set to 0 for the untreated blank control ",
        "so the sigmoid term vanishes and the predicted 72 h change reduces to e0. Plasma-matrix ",
        "member; use AUC_ENROFLOXACIN_LUNG_72H for the lung model."
      ),
      source_name = "AUC72h (Wei 2024 Table 5 single-dose PK superposed over 3 daily doses; numerator of plasma AUC72h/MIC in Table 8)"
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
    notes = "The 288 chicks are the pharmacodynamic cohort (9 groups of 32 chicks, n = 8 per group per time point at 0, 24, 48 and 72 h; Table 7). A separate 380-chick cohort in 4 dose groups (5, 10, 20 and 40 mg/kg, n = 6 per time point from 0 to 72 h) supplied the non-compartmental PK of Tables 3-6, and 60 chicks (30 tracheal, 30 intraperitoneal) established the infection route (Materials and Methods prints a total of n = 698 1-day-old chicks). Plasma protein binding was 20.18% by equilibrium dialysis, so plasma PK is reported as FREE drug; ciprofloxacin concentrations were converted to enrofloxacin molar equivalents and summed with enrofloxacin. Wei 2024 selected this plasma free AUC72h/MIC fit (R^2 = 0.982, 3 log10 CFU/mL target 379.691 h) to compute its recommended clinical dosage of 14.16 mg/kg once daily for 3 days."
  )

  ini({
    # =================================================================
    # Wei 2024 Table 9 -- inhibitory sigmoid Emax PK/PD-index model
    # matrix: plasma free drug   index: AUC72h/MIC
    # =================================================================
    # Wei 2024 equation as printed (Materials and Methods, 'PK / PD
    # Integration and Modeling'):
    #   E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N)
    # Canonical remapping (Wei 2024 inverts Emax and E0 labels):
    #   e0   <- Wei 2024 Emax = 0.000   (effect at zero exposure)
    #   emax <- Wei 2024 E0   = -5.998  (maximal drug effect)
    e0 <- 0.000
    label("Difference in lung K. pneumoniae load from untreated control at zero exposure (log10 CFU/mL)")  # Wei 2024 Table 9, Plasma block, AUC72h/MIC column, 'Emax' = 0.000
    emax <- -5.998
    label("Maximal difference in lung K. pneumoniae load from untreated control; negative = reduction (log10 CFU/mL)")  # Wei 2024 Table 9, Plasma block, AUC72h/MIC column, 'E0' = -5.998
    lec50 <- log(378.995)
    label("Log AUC72h/MIC index producing 50% of the maximal antibacterial effect EC50 (h)")  # Wei 2024 Table 9, Plasma block, AUC72h/MIC column, EC50 = 378.995
    lhill <- log(0.363)
    label("Log Hill coefficient N defining the steepness of the index-effect curve (unitless)")  # Wei 2024 Table 9, Plasma block, AUC72h/MIC column, Hill's slope = 0.363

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

    # PK/PD index AUC72h/MIC (h) formed from cumulative 72 h free plasma AUC and strain MIC.
    ce <- AUC_ENROFLOXACIN_72H / mic

    # Wei 2024 inhibitory sigmoid Emax equation in canonical parameter roles.
    Cc <- e0 - (e0 - emax) * ce^hill / (ce^hill + ec50^hill)
    Cc ~ add(addSd)
  })
}
