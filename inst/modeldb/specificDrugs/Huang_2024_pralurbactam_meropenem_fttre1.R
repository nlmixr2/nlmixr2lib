Huang_2024_pralurbactam_meropenem_fttre1 <- function() {
  description <- paste0(
    "In vitro (carbapenemase-producing Enterobacterales, one-compartment dynamic infection model). ",
    "Sigmoid Emax PK/PD-index model for pralurbactam (FL058) combined with meropenem against ",
    "KPC-2- and OXA-48-producing Klebsiella pneumoniae and Escherichia coli: Huang 2024 Table 3 ",
    "fit of the 24 h change in log10 CFU/mL from baseline (Delta log10 CFU/mL) against ",
    "pralurbactam %fT > 1 mg/L (the percentage of the dosing interval with free pralurbactam ",
    "above 1 mg/L, during q8h 2-h infusions with meropenem 1 g or 2 g q8h). This is the paper's ",
    "selected best PK/PD index for pralurbactam (R = 0.896, smallest EC50 CV% 12.7%). E = E0 - ",
    "Emax * X^gamma / (X^gamma + EC50^gamma) with E0 = 3.53 log10 CFU/mL, Emax = 6.38 log10 ",
    "CFU/mL, EC50 = 37.52% and gamma = 3.55; inverting the curve gives stasis, 1-log10 kill and ",
    "2-log10 kill targets of 39.85%, 48.29% and 63.59% against Table 4's printed 40%, 48% and ",
    "64%. Algebraic model: dlog10cfu is the signed 24 h change and log_cfu adds it to the ",
    "nominal 1e6 CFU/mL starting density (log10_cfu0 = 6). Exposure enters via the covariate ",
    "FTTRE_1MGL_PRALURBACTAM (percent, 0-100). Neither between-isolate variability nor a ",
    "residual SD was reported, so addSd is held at 0 for deterministic typical-value simulation. ",
    "One of 7 sibling fits from Huang 2024 Table 3 sharing the vignette ",
    "Huang_2024_pralurbactam_meropenem."
  )
  reference <- paste(
    "Huang Z, Bian X, Li Y, Hu J, Guo B, Yang X, Jin Y, Zheng S, Wang X, Gao C, Zhang J, Wu X.",
    "(2024). In vitro pharmacokinetics/pharmacodynamics of FL058 (a novel beta-lactamase",
    "inhibitor) combined with meropenem against carbapenemase-producing Enterobacterales.",
    "Frontiers in Pharmacology 15:1282480. doi:10.3389/fphar.2024.1282480.",
    "PMID: 38666023. PMCID: PMC11043595.",
    "Parameter estimates: Table 3, FL058 %fT > 1 mg/L row. Targets: Table 4. Fitted curve: Figure 4B.",
    sep = " "
  )
  vignette <- "Huang_2024_pralurbactam_meropenem"
  units <- list(
    time = "h",
    dosing = "none (pralurbactam exposure index is supplied as a covariate)",
    concentration = "log10 CFU/mL (log_cfu, dlog10cfu)"
  )

  depends <- c("FTTRE_1MGL_PRALURBACTAM")

  covariateData <- list(
    FTTRE_1MGL_PRALURBACTAM = list(
      description = "Percentage of the dosing interval during which the free pralurbactam (FL058) concentration exceeds 1 mg/L (%fT > 1 mg/L)",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      notes = "Selected best PK/PD index for FL058 in Huang 2024 (R = 0.896, EC50 CV 12.7%; pooled targets 40%, 48% and 64% for stasis, 1-log10 kill and 2-log10 kill in Table 4). Human free plasma PK of FL058 (target Cmax 42.7 mg/L per 1 g over a 2-h infusion, biphasic half-lives 0.37 h and 1.3 h) was simulated across FL058 0.125-2 g q8h combined with meropenem 1 g or 2 g q8h. Supply on the percent scale (0-100); set to 0 for drug-free growth controls so the sigmoid term vanishes and dlog10cfu reduces to e0.",
      source_name = "%f T > 1 mg/L (Huang 2024 Abstract; Methods, PK and PK/PD analyses; Table 3; Table 4; Figure 4B)"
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
    # Huang 2024 Table 3, FL058 %fT > 1 mg/L row; R = 0.896.
    # Phoenix WinNonlin sigmoid Emax model: E = E0 - Emax * X^gamma / (X^gamma + EC50^gamma).
    # Parenthetical values in Table 3 are parameter estimation CV% (RSE%).
    le0 <- log(3.53)
    label("Change in log10 CFU/mL over 24 h at zero exposure, E0 (log10 CFU/mL)") # Huang 2024 Table 3, FL058 %fT > 1 mg/L, E0 = 3.53 (CV 11.5%)

    lemax <- log(6.38)
    label("Maximum drug-effect span over 24 h, Emax (log10 CFU/mL)") # Huang 2024 Table 3, FL058 %fT > 1 mg/L, Emax = 6.38 (CV 12.7%)

    lec50 <- log(37.52)
    label("Pralurbactam %fT > 1 mg/L producing half-maximal effect, EC50 (%)") # Huang 2024 Table 3, FL058 %fT > 1 mg/L, EC50 = 37.52 (CV 12.7%)

    lhill <- log(3.55)
    label("Hill coefficient gamma of the %fT > 1 mg/L effect curve (unitless)") # Huang 2024 Table 3, FL058 %fT > 1 mg/L, gamma = 3.55 (CV 68.2%)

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

    # Pralurbactam %fT > 1 mg/L index, supplied in percent (0-100).
    pkpd_index <- FTTRE_1MGL_PRALURBACTAM

    # Signed 24 h change from baseline in log10 CFU/mL: equals e0 at zero
    # exposure and approaches e0 - emax at saturating exposure.
    dlog10cfu <- e0 - emax * pkpd_index^hill / (pkpd_index^hill + ec50^hill)
    log_cfu <- log10_cfu0 + dlog10cfu
    log_cfu ~ add(addSd)
  })
}
