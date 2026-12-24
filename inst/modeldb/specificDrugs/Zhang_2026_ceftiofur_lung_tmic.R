Zhang_2026_ceftiofur_lung_tmic <- function() {
  description <- paste0(
    "Preclinical (chick, Sanhuang). Inhibitory sigmoid Emax PK/PD-index model for the effect of ",
    "intramuscular ceftiofur sodium on the pulmonary burden of Klebsiella pneumoniae GZJC2922 ",
    "(ceftiofur MIC 0.5 ug/mL) in an intratracheal chick infection model. This file carries the ",
    "fit driven by the lung T%>MIC index, the best-fitting of the three indices and the one the paper used for dose selection. Zhang 2026 'PK/PD integration and modeling' ",
    "writes E = E0 - Emax * Ce^gamma / (EC50^gamma + Ce^gamma), where E is the change in lung ",
    "burden (log10 CFU/g) at the common endpoint (24 h after the third once-daily dose, 12 h ",
    "after the sixth twice-daily dose) relative to the PRETREATMENT baseline, E0 is the change at ",
    "zero exposure (the untreated burden also fell, by 1.44 log10 CFU/g), Emax is the maximal ",
    "further reduction and Ce is the index. Parameters from Zhang 2026 Table 3, T%>MIC ",
    "column: E0 = -1.41 log10 CFU/g, Emax = 3.95 log10 CFU/g, EC50 = 61.88 %, gamma = 2.20 ",
    "(R^2 = 0.90, AIC = 85.357). Solving E = -2 and E = -3 returns 28.06 % and 51.71 %, the ",
    "targets printed in Results and Table 3; the 51.71 % target gave the paper's candidate ",
    "regimen of 2.98 mg/kg every 12 h for 3 days. There is NO PK component: Zhang 2026 analysed mean ",
    "plasma and lung-homogenate profiles non-compartmentally in Phoenix WinNonlin 8.1 (Table 2) ",
    "and reconstructed repeated-dose lung profiles by nonparametric superposition, so exposure ",
    "enters as the covariate FTMIC_CEFTIOFUR_LUNG, the percentage of the final dosing interval ",
    "during which the lung concentration of total ceftiofur equivalents exceeds the strain MIC ",
    "of 0.5 ug/mL (1 g lung treated as 1 mL, as the paper does). The index is carried as an ",
    "already-formed percentage because a time above a threshold cannot be split into an ",
    "exposure divided by a mic parameter. The output log_cfu is the endpoint lung burden, the ",
    "fixed pretreatment burden of 7.79 log10 CFU/g plus E. No variability or residual error was ",
    "reported, so there are no etas and addSd is fixed at 0. Sibling models from the same paper: ",
    "Zhang_2026_ceftiofur_lung_aucmic, Zhang_2026_ceftiofur_lung_cmaxmic and ",
    "Zhang_2026_ceftiofur_killrate."
  )
  reference <- paste(
    "Zhang T, Bai M, Wei C, Zhao H, Ding H. (2026).",
    "Pulmonary pharmacokinetic/pharmacodynamic relationships and dose-fractionation",
    "effects of ceftiofur against Klebsiella pneumoniae in chicks.",
    "Poultry Science 105:108011. doi:10.1016/j.psj.2026.108011.",
    "PMID: 42966117. PMCID: PMC13744857.",
    "Model equation: Materials and methods, 'PK/PD integration and modeling'.",
    "Parameter estimates: Table 3, T%>MIC column. Effect data: Figures 5 and 6.",
    "Non-compartmental PK: Table 2.",
    sep = " "
  )
  vignette <- "Zhang_2026_ceftiofur"

  units <- list(
    time = "h",
    dosing = "percent (lung T%>MIC over the final dosing interval, supplied as a covariate)",
    concentration = "log10 CFU/g lung (observation)"
  )

  depends <- c("FTMIC_CEFTIOFUR_LUNG")

  covariateData <- list(
    FTMIC_CEFTIOFUR_LUNG = list(
      description = "Percentage of the final dosing interval before the efficacy endpoint during which the lung-homogenate concentration of total ceftiofur equivalents exceeds the MIC of the challenge strain (T%>MIC index)",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Zhang 2026 derived it from the mean single-dose lung profiles (Table 2, Figure 3B) by ",
        "nonparametric superposition at 24 h (QD) or 12 h (BID) intervals over 3 days, with ",
        "dose-normalised profiles interpolated on the log-dose scale for doses not studied. ",
        "Uses the GZJC2922 MIC of 0.5 ug/mL; 0-100 scale, not a fraction. Set to 0 for the ",
        "untreated control so the sigmoid term vanishes and the predicted change equals e0."
      ),
      source_name = "T%>MIC (Zhang 2026 'PK/PD integration and modeling'; Table 3 and Figure 6C)"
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
    e0 <- -1.41
    label("Change in lung K. pneumoniae burden from pretreatment baseline at zero exposure E0 (log10 CFU/g)") # Zhang 2026 Table 3, T%>MIC column, E0 = -1.41
    lemax <- log(3.95)
    label("Log maximal reduction in lung burden below E0 Emax (log10 CFU/g)") # Zhang 2026 Table 3, T%>MIC column, Emax = 3.95
    lec50 <- log(61.88)
    label("Log lung T%>MIC producing half of Emax EC50 (%)") # Zhang 2026 Table 3, T%>MIC column, EC50 = 61.88
    lhill <- log(2.20)
    label("Log Hill coefficient gamma of the index-effect curve (unitless)") # Zhang 2026 Table 3, T%>MIC column, gamma = 2.20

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

    # PK/PD index lung T%>MIC (percent of the final dosing interval).
    ce <- FTMIC_CEFTIOFUR_LUNG

    # Change from the pretreatment burden at the common endpoint.
    dlog10cfu <- e0 - emax * ce^hill / (ec50^hill + ce^hill)
    log_cfu <- log10_cfu0 + dlog10cfu
    log_cfu ~ add(addSd)
  })
}
