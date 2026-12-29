Zhang_2026_ceftiofur_lung_cmaxmic <- function() {
  description <- paste0(
    "Preclinical (chick, Sanhuang). Inhibitory sigmoid Emax PK/PD-index model for the effect of ",
    "intramuscular ceftiofur sodium on the pulmonary burden of Klebsiella pneumoniae GZJC2922 ",
    "(ceftiofur MIC 0.5 ug/mL) in an intratracheal chick infection model. This file carries the ",
    "fit driven by the lung Cmax/MIC index. Zhang 2026 'PK/PD integration and modeling' ",
    "writes E = E0 - Emax * Ce^gamma / (EC50^gamma + Ce^gamma), where E is the change in lung ",
    "burden (log10 CFU/g) at the common endpoint (24 h after the third once-daily dose, 12 h ",
    "after the sixth twice-daily dose) relative to the PRETREATMENT baseline, E0 is the change at ",
    "zero exposure (the untreated burden also fell, by 1.44 log10 CFU/g), Emax is the maximal ",
    "further reduction and Ce is the index. Parameters from Zhang 2026 Table 3, Cmax/MIC ",
    "column: E0 = -1.44 log10 CFU/g, Emax = 3.08 log10 CFU/g, EC50 = 8.66, gamma = 1.02 ",
    "(R^2 = 0.62, AIC = 154.926, the weakest of the three indices). Solving E = -2 and E = -3 ",
    "returns 1.98 and 8.88, the targets printed in Results and Table 3. There is NO PK component: Zhang 2026 analysed mean ",
    "plasma and lung-homogenate profiles non-compartmentally in Phoenix WinNonlin 8.1 (Table 2) ",
    "and reconstructed repeated-dose lung profiles by nonparametric superposition, so exposure ",
    "enters as the covariate CMAX_CEFTIOFUR_LUNG (peak lung concentration over the final 24 h ",
    "before the endpoint, total ceftiofur equivalents) divided by the fixed strain MIC mic = 0.5 ug/mL (1 g lung ",
    "treated as 1 mL, as the paper does). The output log_cfu is the endpoint lung burden, the ",
    "fixed pretreatment burden of 7.79 log10 CFU/g plus E. No variability or residual error was ",
    "reported, so there are no etas and addSd is fixed at 0. Sibling models from the same paper: ",
    "Zhang_2026_ceftiofur_lung_aucmic, Zhang_2026_ceftiofur_lung_tmic (the paper's ",
    "best-fitting index) and Zhang_2026_ceftiofur_killrate."
  )
  reference <- paste(
    "Zhang T, Bai M, Wei C, Zhao H, Ding H. (2026).",
    "Pulmonary pharmacokinetic/pharmacodynamic relationships and dose-fractionation",
    "effects of ceftiofur against Klebsiella pneumoniae in chicks.",
    "Poultry Science 105:108011. doi:10.1016/j.psj.2026.108011.",
    "PMID: 42966117. PMCID: PMC13744857.",
    "Model equation: Materials and methods, 'PK/PD integration and modeling'.",
    "Parameter estimates: Table 3, Cmax/MIC column. Effect data: Figures 5 and 6.",
    "Non-compartmental PK: Table 2.",
    sep = " "
  )
  vignette <- "Zhang_2026_ceftiofur"

  units <- list(
    time = "h",
    dosing = "ug/g (peak lung concentration over the final 24 h before the endpoint, supplied as a covariate)",
    concentration = "log10 CFU/g lung (observation)"
  )

  depends <- c("CMAX_CEFTIOFUR_LUNG")

  covariateData <- list(
    CMAX_CEFTIOFUR_LUNG = list(
      description = "Peak lung-homogenate concentration of total ceftiofur equivalents over the final 24 h before the efficacy endpoint, numerator of the Cmax/MIC index",
      units = "ug/g",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Zhang 2026 derived it from the mean single-dose lung profiles (Table 2, Figure 3B) by ",
        "nonparametric superposition at 24 h (QD) or 12 h (BID) intervals over 3 days, with ",
        "dose-normalised profiles interpolated on the log-dose scale for doses not studied. ",
        "Divided by the model's fixed mic (0.5 ug/mL) to form the unitless index. Set to 0 for the ",
        "untreated control so the sigmoid term vanishes and the predicted change equals e0."
      ),
      source_name = "Cmax (Zhang 2026 'PK/PD integration and modeling'; numerator of Cmax/MIC in Table 3 and Figure 6B)"
    )
  )

  population <- list(
    species = "chick (Sanhuang), infected with Klebsiella pneumoniae",
    n_subjects = 60L,
    n_studies = 1L,
    age_range = "1 day old on arrival, acclimated 7 days before challenge",
    weight_range = "35-45 g (at 1 day old)",
    organism = "Klebsiella pneumoniae GZJC2922, chicken-derived clinical isolate; ceftiofur MIC 0.5 ug/mL, MBC 2 ug/mL",
    system = "Intratracheal pulmonary infection model; lungs homogenised at 1 g/mL, serially diluted and plated on drug-free MHA; burden in log10 CFU/g of wet lung",
    disease_state = "experimentally induced Klebsiella pneumoniae pulmonary infection",
    dose_range = "Intramuscular ceftiofur sodium for 3 days: once daily 5, 10, 15 or 20 mg/kg, or twice daily 2.5, 5, 7.5 or 10 mg/kg at 12 h intervals (matched daily totals); saline control",
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = "The 60 chicks are the efficacy cohort (baseline, control and eight treatment groups, n = 6 each). A separate 312-chick cohort (2, 5, 10 or 20 mg/kg single intramuscular dose, 6 chicks per dose per time point, terminal sampling) supplied the non-compartmental plasma and lung PK of Table 2. Pretreatment burden 7.79 +/- 0.05 log10 CFU/g; untreated endpoint 6.35 +/- 0.10 log10 CFU/g."
  )

  ini({
    # Zhang 2026 'PK/PD integration and modeling':
    #   E = E0 - Emax * Ce^gamma / (EC50^gamma + Ce^gamma)
    # E is the change from the pretreatment burden (log10 CFU/g); E0 is
    # negative because the untreated burden also fell. Emax is the positive
    # maximal further reduction.
    e0 <- -1.44
    label("Change in lung K. pneumoniae burden from pretreatment baseline at zero exposure E0 (log10 CFU/g)") # Zhang 2026 Table 3, Cmax/MIC column, E0 = -1.44
    lemax <- log(3.08)
    label("Log maximal reduction in lung burden below E0 Emax (log10 CFU/g)") # Zhang 2026 Table 3, Cmax/MIC column, Emax = 3.08
    lec50 <- log(8.66)
    label("Log lung Cmax/MIC producing half of Emax EC50 (unitless)") # Zhang 2026 Table 3, Cmax/MIC column, EC50 = 8.66
    lhill <- log(1.02)
    label("Log Hill coefficient gamma of the index-effect curve (unitless)") # Zhang 2026 Table 3, Cmax/MIC column, gamma = 1.02

    # Measured property of the challenge strain, not an estimate.
    mic <- fixed(0.5)
    label("Ceftiofur MIC against K. pneumoniae GZJC2922 (ug/mL)") # Zhang 2026 'PK/PD integration and modeling': indices derived using the GZJC2922 MIC of 0.5 ug/mL

    # Experimental design input, not an estimate.
    log10_cfu0 <- fixed(7.79)
    label("Pretreatment lung burden (log10 CFU/g)") # Zhang 2026 Results, 'Effects of dose and administration frequency': pretreatment burden 7.79 +/- 0.05 log10 CFU/g

    # Table 3 reports R^2 and AIC only.
    addSd <- fixed(0)
    label("Additive residual SD on lung log10 CFU/g; not reported in Zhang 2026 (unitless)") # Zhang 2026 Table 3 reports R^2 (and AIC in Results) only
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index lung Cmax/MIC (unitless).
    ce <- CMAX_CEFTIOFUR_LUNG / mic

    # Change from the pretreatment burden at the common endpoint.
    dlog10cfu <- e0 - emax * ce^hill / (ec50^hill + ce^hill)
    log_cfu <- log10_cfu0 + dlog10cfu
    log_cfu ~ add(addSd)
  })
}
