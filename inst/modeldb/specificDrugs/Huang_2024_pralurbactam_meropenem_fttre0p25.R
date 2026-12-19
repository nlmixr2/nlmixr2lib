Huang_2024_pralurbactam_meropenem_fttre0p25 <- function() {
  description <- paste0(
    "In vitro (carbapenemase-producing Enterobacterales, one-compartment dynamic infection model). ",
    "Sigmoid Emax PK/PD-index model for pralurbactam (FL058) combined with meropenem against ",
    "KPC-2- and OXA-48-producing Klebsiella pneumoniae and Escherichia coli: Huang 2024 Table 3 ",
    "fit of the 24 h change in log10 CFU/mL from baseline (Delta log10 CFU/mL) against ",
    "pralurbactam %fT > 0.25 mg/L (the percentage of the dosing interval with free pralurbactam ",
    "above 0.25 mg/L, during q8h 2-h infusions with meropenem 1 g or 2 g q8h). E = E0 - Emax * ",
    "X^gamma / (X^gamma + EC50^gamma) with E0 = 3.53 log10 CFU/mL, Emax = 11.04 log10 CFU/mL, ",
    "EC50 = 92.88% and gamma = 2.28 (R = 0.894; large parameter CV% because treated exposures ",
    "clustered at 70-100%). Algebraic model: dlog10cfu is the signed 24 h change and log_cfu adds ",
    "it to the nominal 1e6 CFU/mL starting density (log10_cfu0 = 6). There is no PK component: ",
    "exposure enters via the covariate FTTRE_0P25MGL_PRALURBACTAM (percent, 0-100). Neither ",
    "between-isolate variability nor a residual SD was reported (Table 3 CV% values are Phoenix ",
    "parameter estimation RSEs), so addSd is held at 0 for deterministic typical-value ",
    "simulation. One of 7 sibling fits from Huang 2024 Table 3 sharing the vignette ",
    "Huang_2024_pralurbactam_meropenem."
  )
  reference <- paste(
    "Huang Z, Bian X, Li Y, Hu J, Guo B, Yang X, Jin Y, Zheng S, Wang X, Gao C, Zhang J, Wu X.",
    "(2024). In vitro pharmacokinetics/pharmacodynamics of FL058 (a novel beta-lactamase",
    "inhibitor) combined with meropenem against carbapenemase-producing Enterobacterales.",
    "Frontiers in Pharmacology 15:1282480. doi:10.3389/fphar.2024.1282480.",
    "PMID: 38666023. PMCID: PMC11043595.",
    "Parameter estimates: Table 3, FL058 %fT > 0.25 mg/L row. Fitted curve: Figure 4A.",
    sep = " "
  )
  vignette <- "Huang_2024_pralurbactam_meropenem"
  units <- list(
    time = "h",
    dosing = "none (pralurbactam exposure index is supplied as a covariate)",
    concentration = "log10 CFU/mL (log_cfu, dlog10cfu)"
  )

  depends <- c("FTTRE_0P25MGL_PRALURBACTAM")

  covariateData <- list(
    FTTRE_0P25MGL_PRALURBACTAM = list(
      description = "Percentage of the dosing interval during which the free pralurbactam (FL058) concentration exceeds 0.25 mg/L (%fT > 0.25 mg/L)",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      notes = "Huang 2024 simulated human free plasma PK of FL058 (target Cmax 42.7 mg/L per 1 g over a 2-h infusion, biphasic half-lives 0.37 h and 1.3 h) in a 180 mL central compartment across FL058 0.125-2 g q8h combined with meropenem 1 g or 2 g q8h, measured concentrations by LC-MS/MS, and derived %fT > 0.25 mg/L in Phoenix WinNonlin 8.1. Supply on the percent scale (0-100); set to 0 for drug-free growth controls so the sigmoid term vanishes and dlog10cfu reduces to e0.",
      source_name = "%f T > 0.25 mg/L (Huang 2024 Methods, PK and PK/PD analyses; Table 3; Figure 4A)"
    )
  )

  population <- list(
    species = "in vitro (carbapenemase-producing Enterobacterales clinical and reference isolates)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "KPC-2- or OXA-48-producing Enterobacterales (Table 2, Table 4 and Supplementary Table S1): K. pneumoniae ATCC BAA-1705 (KPC-2), 17-R1-16 (KPC-2/CTX-M-14), 17-R1-38 (KPC-2/CTX-M-14), 18-W45-56 (KPC-2/CTX-M-14), 20-W2-70 (OXA-48), E. coli 20-W2-18 (KPC-2), plus isolate 18-W1-29 in Supplementary Table S1 (Table 4 states pooled analysis of seven strains for FL058). Three NDM-1-producing strains (ATCC BAA-2452, 17-R1-95, 17-R2-27) were excluded from PK/PD fitting because FL058 does not inhibit NDM-1",
    system = "One-compartment open dynamic in vitro PK/PD model (180 mL central compartment, peristaltic pump under WinLIN 3.2 segmented control) simulating human biphasic plasma PK after 2-h IV infusions; inoculated with 1.8 mL of ca. 10^8 CFU/mL (~10^6 CFU/mL) and precultured 1 h before dosing; sampled over 0-24 h for LC-MS/MS drug assay (0.05-50.0 mg/L) and viable counts (LLOQ 100 CFU/mL)",
    disease_state = "in vitro model of carbapenemase-producing Enterobacterales infection",
    dose_range = "Meropenem 1 g or 2 g q8h (2-h infusion) combined with FL058 0.125, 0.25, 0.5, 1 or 2 g q8h (2-h infusion), plus blank drug-free controls (Table 1 and Supplementary Table S1)",
    regions = "China (Huashan Hospital, Fudan University, Shanghai)",
    notes = "Huang 2024 fitted the sigmoid Emax model in the Phoenix WinNonlin 8.1 PD module by naive pooling separately against four FL058 indices (%fT > 0.25, 1 and 4 mg/L, and fAUC) and three meropenem indices (%fT > MIC, fAUC/MIC, fCmax/MIC; Table 3). All seven fits are packaged as sibling files. FL058 %fT > 1 mg/L was selected as the best FL058 index (R = 0.896, smallest EC50 CV% 12.7%). Table 3 CV% values are parameter estimation RSEs, not random-effects variances."
  )

  ini({
    # Huang 2024 Table 3, FL058 %fT > 0.25 mg/L row; R = 0.894.
    # Phoenix WinNonlin sigmoid Emax model: E = E0 - Emax * X^gamma / (X^gamma + EC50^gamma).
    # Parenthetical values in Table 3 are parameter estimation CV% (RSE%).
    le0 <- log(3.53)
    label("Change in log10 CFU/mL over 24 h at zero exposure, E0 (log10 CFU/mL)") # Huang 2024 Table 3, FL058 %fT > 0.25 mg/L, E0 = 3.53 (CV 11.6%)

    lemax <- log(11.04)
    label("Maximum drug-effect span over 24 h, Emax (log10 CFU/mL)") # Huang 2024 Table 3, FL058 %fT > 0.25 mg/L, Emax = 11.04 (CV 289.2%)

    lec50 <- log(92.88)
    label("Pralurbactam %fT > 0.25 mg/L producing half-maximal effect, EC50 (%)") # Huang 2024 Table 3, FL058 %fT > 0.25 mg/L, EC50 = 92.88 (CV 257.8%)

    lhill <- log(2.28)
    label("Hill coefficient gamma of the %fT > 0.25 mg/L effect curve (unitless)") # Huang 2024 Table 3, FL058 %fT > 0.25 mg/L, gamma = 2.28 (CV 246.5%)

    # Experimental design input: nominal starting bacterial density in the 180 mL central compartment.
    log10_cfu0 <- fixed(6)
    label("Nominal log10 starting bacterial density in the central compartment (log10 CFU/mL)") # Huang 2024 Methods, Antibacterial effects: 1.8 mL of ca. 10^8 CFU/mL injected into 180 mL (~10^6 CFU/mL)

    # Table 3 reports R and parameter CV% only, no residual SD, so addSd is held at 0.
    addSd <- fixed(0)
    label("Additive residual SD on log_cfu; not reported (log10 CFU/mL)") # Huang 2024 Table 3 reports R and parameter CV% only
  })

  model({
    e0 <- exp(le0)
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # Pralurbactam %fT > 0.25 mg/L index, supplied in percent (0-100).
    pkpd_index <- FTTRE_0P25MGL_PRALURBACTAM

    # Signed 24 h change from baseline in log10 CFU/mL: equals e0 at zero
    # exposure and approaches e0 - emax at saturating exposure.
    dlog10cfu <- e0 - emax * pkpd_index^hill / (pkpd_index^hill + ec50^hill)
    log_cfu <- log10_cfu0 + dlog10cfu
    log_cfu ~ add(addSd)
  })
}
