Liu_2021_enrofloxacin_mouse_aucmic <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic female ICR; Escherichia coli thigh",
    "infection). Inhibitory sigmoid Emax PK/PD-index model of Liu 2021",
    "relating the 24 h change in thigh E. coli Heilong 15 burden to the",
    "plasma AUC0-24/MIC of enrofloxacin in a dose-fractionation study",
    "(1.25, 2.5, 5 and 10 mg/kg subcutaneously every 8, 12 or 24 h;",
    "Figure 5, R^2 = 0.9928). Liu 2021 prints the model as",
    "E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N) and names the",
    "zero-exposure (drug-free control) value Emax and the maximal-kill",
    "value E0, the reverse of the usual convention; this file maps the",
    "paper's Emax = 3.86 onto the canonical e0 and the paper's E0 = -4.95",
    "log10 CFU/thigh onto the canonical emax and writes the algebraically",
    "identical dlog10cfu = e0 + (emax - e0) * Ce^N / (Ce^N + EC50^N), with",
    "EC50 = 9.05 h and N = 1.38 (Table 4). dlog10cfu is the signed change",
    "from the start of therapy (positive = net growth) and log_cfu adds it",
    "to the 5.35 log10 CFU/thigh burden at the start of therapy. There is",
    "no PK component: Liu 2021 analysed the plasma profiles",
    "non-compartmentally in WinNonlin (Table 3) and printed no",
    "compartmental model, so exposure enters as the already-formed ratio",
    "covariate AUCMIC_ENROFLOXACIN. The parallel Cmax/MIC fit (Figure 6,",
    "R^2 = 0.9783) is not packaged because its estimates are not printed.",
    "No between-animal variability or residual error was reported."
  )
  reference <- paste(
    "Liu X, Yang Q, Fan Y, Du Y, Lei L, Wang D, Liu Y. (2021).",
    "Pharmacokinetics and pharmacodynamics of enrofloxacin treatment of",
    "Escherichia coli in a murine thigh infection modeling.",
    "BMC Veterinary Research 17:212. doi:10.1186/s12917-021-02908-8.",
    "PMID: 34107961. PMCID: PMC8191022.",
    "Model equation: Methods, 'PK-PD integration and modeling'.",
    "Parameter estimates: Table 4.",
    sep = " "
  )
  vignette <- "Liu_2021_enrofloxacin_mouse"

  units <- list(
    time = "h",
    dosing = "none (enrofloxacin AUC0-24/MIC index, in h, supplied as a covariate)",
    concentration = "log10 CFU per thigh (log_cfu, dlog10cfu)"
  )

  covariateData <- list(
    AUCMIC_ENROFLOXACIN = list(
      description = "Enrofloxacin PK/PD index: plasma area under the concentration-time curve over 0-24 h of the daily regimen divided by the MIC of E. coli Heilong 15",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Liu 2021 plots the index as 'AUC/MIC (h)' on the x axis of Figure 5",
        "(observed range about 2.4-22.8 h) and quotes its targets in Table 4",
        "as 'AUC0-24/MIC divided by 24 h'; this covariate carries the",
        "undivided index in h, so divide by 24 to compare with Table 4.",
        "Total (not free) plasma drug; the MIC was measured in mouse plasma",
        "(0.25 ug/mL for Heilong 15, Table 1). Carried as a ratio because",
        "the Table 3 single-dose AUCs divided by 0.25 ug/mL and scaled to the",
        "daily regimen do not reconstruct the Figure 5 index range (they",
        "reach 37.7 h for 10 mg/kg every 8 h, beyond the 22.8 h plotted",
        "maximum); see the vignette. Set to 0 for untreated controls so the",
        "sigmoid term vanishes and the prediction reduces to e0."
      ),
      source_name = "AUC/MIC (h) (Liu 2021 Figure 5 x axis); AUC0-24/MIC (Table 4)"
    )
  )

  population <- list(
    species = "mouse (ICR, female, neutropenic)",
    n_subjects = 70L,
    n_studies = 1L,
    age_range = "6 weeks",
    weight_range = "30-35 g",
    sex_female_pct = 100,
    organism = paste(
      "Escherichia coli Heilong 15, a clinical isolate from a dairy cow with",
      "colibacillosis (Heilongjiang Province, China); enrofloxacin MIC",
      "0.25 ug/mL in mouse plasma and 0.43 ug/mL in Mueller-Hinton broth",
      "(Table 1), chosen as nearest the MIC50 (0.25 ug/mL) of 67 isolates"
    ),
    disease_state = paste(
      "Neutropenic (cyclophosphamide 150 mg/kg IP daily for 4 days, then",
      "100 mg/kg on day 5; < 100 neutrophils/mm^3) mice with E. coli thigh",
      "infection by intramuscular injection of 0.1 mL of a 10^6 CFU/mL",
      "inoculum; treatment started 4 h after inoculation and thighs were",
      "harvested 24 h after the first dose"
    ),
    dose_range = paste(
      "Dose fractionation: 1.25, 2.5, 5 and 10 mg/kg subcutaneously every",
      "8, 12 or 24 h for 24 h (12 regimens, five mice each)"
    ),
    regions = "China (Northeast Agricultural University, Harbin)",
    notes = paste(
      "n_subjects counts the pharmacodynamic cohort: 12 treated groups of",
      "five mice plus untreated controls sacrificed at 0 h and 24 h (five",
      "each). A separate single-dose PK cohort (1.25-10 mg/kg s.c., one or",
      "two retro-orbital samples per mouse at 0.083-24 h) supplied the",
      "non-compartmental PK of Table 3 (WinNonlin 5.2.1). The sigmoid Emax",
      "fits were done in WinNonlin 5.2.1; R^2 was 0.9928 for AUC/MIC (the",
      "selected index), 0.9783 for Cmax/MIC and 0.8371 for %T>MIC."
    )
  )

  ini({
    # Methods, 'PK-PD integration and modeling' (equation image 1):
    #   E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N)
    # with Liu 2021's definitions: Emax = change in the drug-free control,
    # E0 = change at the maximal drug effect. The canonical roles are the
    # reverse, so e0 <- paper Emax and emax <- paper E0; no value changes.
    # Both are signed log10 changes and stay on the natural scale.
    e0 <- 3.86
    label("Change in thigh E. coli burden over 24 h at zero exposure (log10 CFU)") # Table 4, 'Emax (log10 CFU/thigh)' = 3.86 (paper's name for the drug-free value)
    emax <- -4.95
    label("Change in thigh E. coli burden over 24 h at saturating exposure (log10 CFU)") # Table 4, 'E0 (log10 CFU/thigh)' = -4.95 (paper's name for the maximal effect)
    lec50 <- log(9.05)
    label("AUC0-24/MIC giving half the maximal effect, EC50 (h)") # Table 4, 'EC50 (h)' = 9.05
    lhill <- log(1.38)
    label("Hill coefficient N of the AUC0-24/MIC effect curve (unitless)") # Table 4, 'N' = 1.38

    # Design input, not an estimate: the burden when treatment began.
    log10_cfu0 <- fixed(5.35)
    label("Thigh burden of E. coli Heilong 15 at the start of therapy; per thigh (log10 CFU)") # Results, 'PK-PD integration and modeling': '5.35 log10 CFU/ thigh almost 4 h post-inoculation'

    addSd <- fixed(0)
    label("Additive residual SD on log_cfu; per thigh (log10 CFU)") # not reported (Figure 5 gives R^2 only)
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    pkpd_index <- AUCMIC_ENROFLOXACIN

    # Signed change in thigh burden over the 24 h of treatment: e0 at zero
    # exposure, approaching emax at saturating exposure.
    dlog10cfu <- e0 + (emax - e0) * pkpd_index^hill / (pkpd_index^hill + ec50^hill)
    log_cfu <- log10_cfu0 + dlog10cfu
    log_cfu ~ add(addSd)
  })
}
