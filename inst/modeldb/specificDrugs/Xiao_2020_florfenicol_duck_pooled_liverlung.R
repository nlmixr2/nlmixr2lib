Xiao_2020_florfenicol_duck_pooled_liverlung <- function() {
  description <- paste0(
    "Preclinical (duck, Gaoyou). Inhibitory sigmoid Emax PK/PD-index model for the in vivo ",
    "antibacterial effect of oral florfenicol against Pasteurella multocida, the two florfenicol-susceptible strains 0825Y1 and 0901J1 pooled in one fit (both florfenicol MIC 0.25 ug/mL in broth, 0.5 ug/mL in duck serum), ",
    "in a tracheal-instillation infection model, driven by the AUC0-24h/MIC index. This file carries ",
    "the fit for the LIVER AND LUNG bacterial loads pooled into one fit; Xiao 2020 Table 3 reports twelve strain-by-organ fits side by side and the ",
    "other eleven are packaged as sibling models. Xiao 2020 fitted Eq. 1, E = E0 - Emax * C^N / (C^N + EC50^N), ",
    "in WinNonlin, where E is the change in log10 CFU per organ after three days of twice-daily dosing and ",
    "C is AUC0-24h/MIC. There is NO PK component: Xiao 2020 analysed serum florfenicol non-compartmentally ",
    "(Table 2) and published no structural PK model, so exposure enters as the covariate AUC_FLOR (serum ",
    "AUC0-24h of the twice-daily regimen) divided by the parameter mic. Xiao 2020 reports no residual SD ",
    "or between-animal variability for the fit, so no eta parameters are present and addSd is FIXED ",
    "at 0 (typical-value simulation only). Sibling models: Xiao_2020_florfenicol_duck_0825Y1_liver, Xiao_2020_florfenicol_duck_0825Y1_lung, Xiao_2020_florfenicol_duck_0825Y1_liverlung, Xiao_2020_florfenicol_duck_0901J1_liver, Xiao_2020_florfenicol_duck_0901J1_lung, Xiao_2020_florfenicol_duck_0901J1_liverlung, Xiao_2020_florfenicol_duck_pooled_liver, Xiao_2020_florfenicol_duck_pooled_lung, Xiao_2020_florfenicol_duck_JY160110_liver, Xiao_2020_florfenicol_duck_JY160110_lung, Xiao_2020_florfenicol_duck_JY160110_liverlung."
  )
  reference <- paste(
    "Xiao X, Lan W, Zhao Y, Li R, Liu Y, Liu J, Wang Z. (2020).",
    "In vivo Pharmacokinetic and Pharmacodynamic (PK/PD) Modeling and Establishment",
    "of the PK/PD Cutoff of Florfenicol Against Pasteurella multocida in Ducks.",
    "Frontiers in Microbiology 11:616685.",
    "doi:10.3389/fmicb.2020.616685. PMCID: PMC7829356.",
    "Model equation: Materials and Methods, 'PK and PD Analyses', Eq. 1.",
    "Parameter estimates and AUC0-24h/MIC targets: Table 3, strain 0825Y1 and 0901J1, column Liver and lung.",
    "MIC: Supplementary Table S1. Non-compartmental PK: Table 2; AUC0-24h per dose:",
    "Results, 'Pharmacokinetics'. Fitted curve and data: Figure 3.",
    sep = " "
  )
  vignette <- "Xiao_2020_florfenicol_duck"

  units <- list(
    time = "h",
    dosing = "h*ug/mL (florfenicol serum AUC0-24h, supplied as a covariate)",
    concentration = "log10 CFU/organ (observation; the signed change in P. multocida load in the liver or lung after the 3-day treatment course)"
  )

  depends <- c("AUC_FLOR")

  covariateData <- list(
    AUC_FLOR = list(
      description = "Florfenicol total serum area under the concentration-time curve from 0 to 24 h of the twice-daily oral regimen, the numerator of the AUC0-24h/MIC PK/PD index driving the in vivo effect",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Xiao 2020 measured serum AUC0-12h non-compartmentally after single oral doses of 1, 15, 30 and ",
        "60 mg/kg (Table 2) and deduced the AUC0-24h of each efficacy-study dose from a linear relationship ",
        "with dose (Results, 'Pharmacokinetics': 4.58, 11.93, 18.19, 22.73 and 45.41 at 2, 5, 8, 10 and ",
        "20 mg/kg). Those values equal twice the least-squares line of AUC0-12h on dose through the 1, 15 ",
        "and 30 mg/kg rows (0.0178 + 1.1343 * dose), i.e. the 24 h exposure of two doses given 12 h apart; ",
        "the Figure 3 x-axis positions (up to about 272 for the susceptible strains and 2.13 for JY160110 ",
        "at 30 mg/kg) match that regression divided by mic. See the vignette. Serum is used as the matrix; ",
        "total serum and total plasma florfenicol are interchangeable for this column. Set to 0 for the ",
        "untreated control so the sigmoid term vanishes and the predicted change equals e0."
      ),
      source_name = "AUC0-24 h (Xiao 2020 Results, 'Pharmacokinetics'; Materials and Methods, 'PK and PD Analyses')"
    )
  )

  population <- list(
    species = "duck (Gaoyou), infected with Pasteurella multocida",
    n_subjects = 90L,
    n_studies = 1L,
    age_range = "6 weeks",
    weight_range = "0.7 +/- 0.1 kg",
    organism = "Pasteurella multocida duck isolate(s): the two florfenicol-susceptible strains 0825Y1 and 0901J1 pooled in one fit (both florfenicol MIC 0.25 ug/mL in broth, 0.5 ug/mL in duck serum). MICs by broth microdilution (CLSI); the broth MIC is the denominator of the AUC0-24h/MIC index",
    system = "Respiratory/systemic infection by tracheal instillation of 0.2 mL of a ~10^2 CFU/mL suspension; treatment started 12 h after inoculation, when the burden was about 6-7.4 log10 CFU in the liver and lung (Table 1)",
    disease_state = "experimental fowl cholera (Pasteurella multocida infection)",
    dose_range = "0 (saline control), 1, 2, 5, 8, 10, 15, 20 and 30 mg/kg florfenicol orally twice daily for 3 days (n = 5 per group per strain); one side of the liver and lung cultured after the final administration",
    regions = "China (Yangzhou University)",
    notes = "135 ducks were used in the efficacy study (three strains x nine dose groups x five). Pharmacokinetics came from 48 separately infected ducks (four single oral doses of 1, 15, 30 and 60 mg/kg, n = 12 per dose, equal numbers of males and females) analysed non-compartmentally. Twelve strain-by-organ fits (strains 0825Y1, 0901J1, both pooled and JY160110; liver, lung and both organs pooled) are reported side by side in Table 3 and are packaged as twelve model files."
  )

  ini({
    # =================================================================
    # Xiao 2020 Table 3, strain 0825Y1 and 0901J1, column 'Liver and lung'
    # =================================================================
    # Printed equation (Materials and Methods, 'PK and PD Analyses', Eq. 1):
    #   E = E0 - Emax * C^N / (C^N + EC50^N)
    # Emax is the positive magnitude of the drop from E0 (the definition
    # under Eq. 1), so it is carried as the canonical inhibitory imax.
    # Inverting the curve with these values returns the Table 3
    # targets: E = 0 at AUC0-24h/MIC = 36.18 (bacteriostatic) and
    # E = -3 at 83.92 (vignette gate).
    e0 <- 3.71
    label("Change in liver or lung P. multocida load in the untreated control E0 (log10 CFU)") # Xiao 2020 Table 3, 0825Y1 and 0901J1, Liver and lung, E0 = 3.71
    limax <- log(7.69)
    label("Log maximal reduction in liver or lung P. multocida load Imax; Emax in Xiao 2020 (log10 CFU)") # Xiao 2020 Table 3, 0825Y1 and 0901J1, Liver and lung, Emax = 7.69
    lec50 <- log(37.27)
    label("Log AUC0-24h/MIC producing half the maximal reduction EC50 (h)") # Xiao 2020 Table 3, 0825Y1 and 0901J1, Liver and lung, EC50 = 37.27
    lhill <- log(2.37)
    label("Log Hill coefficient N of the index-effect curve (unitless)") # Xiao 2020 Table 3, 0825Y1 and 0901J1, Liver and lung, Slope (N) = 2.37

    # =================================================================
    # Minimum inhibitory concentration (index denominator)
    # =================================================================
    # Broth MIC of the challenge strain. FIXED: a measured strain
    # property. The broth rather than the serum MIC is the denominator:
    # the Figure 3 x-axis positions equal the AUC0-24h regression divided
    # by the broth value (vignette).
    mic <- fixed(0.25)
    label("Florfenicol MIC against the challenge strain in broth (ug/mL)") # Xiao 2020 Supplementary Table S1, 'MIC in broth', Florfenicol, 0825Y1 and 0901J1 = 0.25 ug/mL

    # =================================================================
    # Residual error
    # =================================================================
    # Xiao 2020 reports R^2 = 0.9909 for this fit (Figure 3) and no
    # residual SD or standard errors.
    addSd <- fixed(0)
    label("Additive residual SD on the change in log10 CFU; 0; not reported in Xiao 2020 (unitless)") # Xiao 2020 Figure 3 reports R^2 only
  })

  model({
    imax <- exp(limax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index AUC0-24h/MIC (units: h)
    aucmic <- AUC_FLOR / mic

    # Signed change in liver or lung log10 CFU after the 3-day course (negative =
    # reduction): e0 at zero exposure, e0 - imax at saturating exposure.
    Cc <- e0 - imax * aucmic^hill / (ec50^hill + aucmic^hill)
    Cc ~ add(addSd)
  })
}
