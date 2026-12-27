Zhang_2022_tilmicosin_aucmic <- function() {
  description <- paste0(
    "Preclinical (chicken, SPF White Leghorn). Sigmoid Emax PK/PD-index model for the effect of a ",
    "single oral dose of tilmicosin on the lung burden of Mycoplasma gallisepticum S6 (tilmicosin ",
    "MIC 0.0156 ug/mL) in intratracheally infected chickens. Zhang 2022 Equation 3 writes ",
    "E = E0 + Emax * Ce^N / (EC50^N + Ce^N), where E is the reduction in lung log10 CFU relative ",
    "to the time-matched untreated control (positive = fewer mycoplasmas), E0 is the reduction at ",
    "zero exposure, Emax is the maximal further reduction and Ce is the lung AUC/MIC index. ",
    "Parameters from Zhang 2022 Table 3: E0 = 0.64, Emax = 4.78, EC50 = 7174.57 h, N = 0.79. ",
    "Solving E = 1 and E = 3 returns 300.02 and 6950.15 h, the targets printed in Results. There ",
    "is NO PK component: Zhang 2022 analysed the lung-tissue profiles non-compartmentally in ",
    "WinNonlin 6.1 (Table 1), so exposure enters as the covariate AUC_TILMICOSIN_LUNG, the ",
    "cumulative lung AUC from the single dose to the efficacy readout (0-24, 0-48 or 0-72 h), ",
    "divided by the fixed strain MIC mic = 0.0156 ug/mL (1 g lung treated as 1 mL). The output Cc ",
    "is E itself, in log10 CFU per lung, as in Zhang_2017_danofloxacin_chicken (the same lung ",
    "endpoint against the same strain). No variability or residual error was reported, so there are no ",
    "etas and addSd is fixed at 0."
  )
  reference <- paste(
    "Zhang N, Zhou M, Yan X, Liu J, Yuan S, Yang H, Ding H, Zhang D, Bai Y. (2022).",
    "Pharmacokinetic and Pharmacodynamic integration of tilmicosin against",
    "Mycoplasma gallisepticum in the target infection site in chickens.",
    "Frontiers in Veterinary Science 9:952599. doi:10.3389/fvets.2022.952599.",
    "PMID: 36246335. PMCID: PMC9557078.",
    "Model equation: Materials and methods, 'Pharmacokinetics/Pharmacodynamics analysis', Equation 3.",
    "Parameter estimates: Table 3. Effect and index data: Table 2 and Figure 5.",
    "Non-compartmental lung PK: Table 1 and Supplementary Tables 1-2.",
    sep = " "
  )
  vignette <- "Zhang_2022_tilmicosin"

  units <- list(
    time = "h",
    dosing = "ug*h/g (cumulative lung AUC from the single dose to the readout, supplied as a covariate)",
    concentration = "log10 CFU per lung (reduction versus time-matched untreated control; observation)"
  )

  depends <- c("AUC_TILMICOSIN_LUNG")

  covariateData <- list(
    AUC_TILMICOSIN_LUNG = list(
      description = "Cumulative area under the lung-tissue tilmicosin concentration-time curve from a single oral dose to the efficacy readout (0-24, 0-48 or 0-72 h), numerator of the AUC/MIC index",
      units = "ug*h/g",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Zhang 2022 derived the lung AUCs non-compartmentally (WinNonlin 6.1) from terminally ",
        "sampled lung tissue (8 chickens per time point) at 1 and 30 mg/kg, and took those at 2, 4, ",
        "7.5, 10 and 15 mg/kg from the authors' earlier work (reference 16 of the paper). The ",
        "paper's Table 2 tabulates the index, not the AUC; multiplying by the MIC (0.0156 ug/mL) ",
        "recovers the AUC, and the trapezoidal AUC of the mean Supplementary Table 1-2 profiles ",
        "over the MIC reproduces the 1 and 30 mg/kg rows of Table 2. Set to 0 for untreated ",
        "controls so the sigmoid term vanishes and the prediction reduces to e0."
      ),
      source_name = "AUC (Zhang 2022 'Pharmacokinetics/Pharmacodynamics analysis'; numerator of AUC/MIC in Table 2, Table 3 and Figure 5)"
    )
  )

  population <- list(
    species = "chicken (SPF White Leghorn), infected with Mycoplasma gallisepticum",
    n_subjects = 192L,
    n_studies = 1L,
    age_range = "3 days old on arrival; infected by intratracheal injection twice daily for 3 days",
    weight_range = "not reported",
    organism = "Mycoplasma gallisepticum strain S6 (Chinese Veterinary Microorganism Culture Collection Center); tilmicosin MIC 0.0156 ug/mL",
    system = "Intratracheal lung infection model; lungs aseptically collected, homogenised in 1 mL of medium and plated; burden in log10 CFU per lung",
    disease_state = "experimentally induced Mycoplasma gallisepticum respiratory infection (chronic respiratory disease)",
    dose_range = "Single oral (gavage) dose of tilmicosin phosphate 1, 2, 4, 7.5, 10, 15 or 30 mg/kg; saline control",
    regions = "China (Foshan University, Guangdong)",
    notes = "The 192 chickens are the efficacy cohort: 168 treated (7 dose groups, 6 chickens per group at each of 0, 24, 48 and 72 h) and 24 saline controls. A separate 240-chicken cohort (1 or 30 mg/kg single oral dose, 8 chickens per dose per time point, terminal sampling) supplied the non-compartmental lung PK of Table 1."
  )

  ini({
    # Zhang 2022 Equation 3 (sigmoid Emax):
    #   E = E0 + Emax * Ce^N / (EC50^N + Ce^N)
    # E is the reduction in lung log10 CFU versus the untreated control at
    # the same time point (positive = fewer mycoplasmas). Emax is an
    # increment above E0, not the asymptote. The Table 3 footnote swaps the
    # verbal definitions of E0 and Emax; the equation as printed with the
    # Table 3 values reproduces both Results targets exactly.
    e0 <- 0.64
    label("Reduction in lung M. gallisepticum burden versus untreated control at zero exposure E0 (log10 CFU)") # Zhang 2022 Table 3, E0 = 0.64
    lemax <- log(4.78)
    label("Log maximal further reduction in lung burden above E0 Emax (log10 CFU)") # Zhang 2022 Table 3, Emax = 4.78
    lec50 <- log(7174.57)
    label("Log lung AUC/MIC producing half of Emax EC50 (h)") # Zhang 2022 Table 3, EC50 = 7,174.57
    lhill <- log(0.79)
    label("Log Hill coefficient N of the index-effect curve (unitless)") # Zhang 2022 Table 3, N = 0.79

    # Measured property of the challenge strain, not an estimate.
    mic <- fixed(0.0156)
    label("Tilmicosin MIC against M. gallisepticum S6 (ug/mL)") # Zhang 2022 Results, 'PK/PD analysis': MIC = 0.0156 ug/ml

    # Table 3 reports R^2 only.
    addSd <- fixed(0)
    label("Additive residual SD on the log10 CFU reduction; not reported in Zhang 2022 (log10 CFU)") # Zhang 2022 Table 3 reports R2 = 0.92 only
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index: cumulative lung AUC divided by the strain MIC (h).
    ce <- AUC_TILMICOSIN_LUNG / mic

    # Reduction in lung log10 CFU versus the time-matched untreated control.
    Cc <- e0 + emax * ce^hill / (ec50^hill + ce^hill)
    Cc ~ add(addSd)
  })
}
