Huang_2024_pralurbactam_meropenem_aucmic <- function() {
  description <- paste0(
    "In vitro (carbapenemase-producing Enterobacterales, one-compartment dynamic infection model). ",
    "Sigmoid Emax PK/PD-index model for meropenem combined with pralurbactam (FL058) at a 2:1 ",
    "meropenem-to-pralurbactam dose ratio against KPC-2- and OXA-48-producing Klebsiella ",
    "pneumoniae and Escherichia coli: Huang 2024 Table 3 fit of the 24 h change in log10 CFU/mL ",
    "from baseline (Delta log10 CFU/mL) against meropenem fAUC24/MIC (where MIC is the meropenem ",
    "MIC measured with 4 mg/L FL058). E = E0 - Emax * X^gamma / (X^gamma + EC50^gamma) with ",
    "E0 = 3.45 log10 CFU/mL, Emax = 7.82 log10 CFU/mL, EC50 = 1835.39 h and gamma = 0.004 ",
    "(R = 0.671; Emax and gamma CV% > 1000%). Because gamma is near zero, the fitted curve is a ",
    "near-step function separating drug-free controls (+3.45) from treated arms (flat near -0.45 ",
    "across 1-6000 h, matching Figure 5A), confirming that fAUC/MIC poorly describes meropenem ",
    "killing relative to %fT > MIC. Algebraic model: dlog10cfu is the signed 24 h change and ",
    "log_cfu adds it to the nominal 1e6 CFU/mL starting density (log10_cfu0 = 6). There is no PK ",
    "component: exposure enters via AUC_MEROPENEM (free 0-24 h AUC, mg*h/L) and MIC (mg/L), ",
    "which the model divides to form fAUC/MIC. Neither between-isolate variability nor a residual ",
    "SD was reported, so addSd is held at 0 for deterministic typical-value simulation. One of 7 ",
    "sibling fits from Huang 2024 Table 3 sharing the vignette Huang_2024_pralurbactam_meropenem."
  )
  reference <- paste(
    "Huang Z, Bian X, Li Y, Hu J, Guo B, Yang X, Jin Y, Zheng S, Wang X, Gao C, Zhang J, Wu X.",
    "(2024). In vitro pharmacokinetics/pharmacodynamics of FL058 (a novel beta-lactamase",
    "inhibitor) combined with meropenem against carbapenemase-producing Enterobacterales.",
    "Frontiers in Pharmacology 15:1282480. doi:10.3389/fphar.2024.1282480.",
    "PMID: 38666023. PMCID: PMC11043595.",
    "Parameter estimates: Table 3, Meropenem fAUC/MIC row. Fitted curve: Figure 5A.",
    sep = " "
  )
  vignette <- "Huang_2024_pralurbactam_meropenem"
  units <- list(
    time = "h",
    dosing = "none (meropenem exposure and MIC are supplied as covariates)",
    concentration = "log10 CFU/mL (log_cfu, dlog10cfu)"
  )

  depends <- c("AUC_MEROPENEM", "MIC")

  covariateData <- list(
    AUC_MEROPENEM = list(
      description = "Free (unbound) meropenem area under the concentration-time curve from 0 to 24 h (fAUC24), used as the numerator of the fAUC24/MIC index",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Huang 2024 simulated human free plasma PK of meropenem (target Cmax 23.0 mg/L per 1 g over a 2-h infusion, biphasic half-lives 0.37 h and 1.3 h) in protein-free broth in a 2:1 meropenem:FL058 dose ratio across daily meropenem doses of 3 g and 6 g (q8h, q12h and q24h; fAUC24 about 162 and 324 mg*h/L, ~54 mg*h/L per gram), and computed fAUC24 non-compartmentally in Phoenix WinNonlin 8.1. Set to 0 for drug-free growth controls so the sigmoid term vanishes and dlog10cfu reduces to e0.",
      source_name = "fAUC24 / fAUC (Huang 2024 Methods, PK and PK/PD analyses; numerator of fAUC/MIC in Table 3 and Figure 5A)"
    ),
    MIC = list(
      description = "Meropenem MIC against the challenge Enterobacterales isolate measured in the presence of 4 mg/L pralurbactam (FL058) by CLSI broth microdilution",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Huang 2024 Table 2, column 'Meropenem: 4 ug/mL FL058': <=0.06 mg/L (ATCC BAA-1705, evaluated at the 0.06 mg/L censoring bound in Figures 5A-B), 0.25 mg/L (17-R1-16, 20-W2-18), 0.5 mg/L (17-R1-38, 18-W45-56) and 1 mg/L (20-W2-70). Must be positive.",
      source_name = "MIC (Huang 2024 Table 2, column 'Meropenem: 4 ug/mL FL058'; Table 3 footnote)"
    )
  )

  population <- list(
    species = "in vitro (carbapenemase-producing Enterobacterales clinical and reference isolates)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Six KPC-2- or OXA-48-producing Enterobacterales strains (Table 2, Table 4 and Supplementary Table S1): K. pneumoniae ATCC BAA-1705 (KPC-2, MIC with 4 mg/L FL058 <=0.06 mg/L), 17-R1-16 (KPC-2/CTX-M-14, 0.25 mg/L), 17-R1-38 (KPC-2/CTX-M-14, 0.5 mg/L), 18-W45-56 (KPC-2/CTX-M-14, 0.5 mg/L), 20-W2-70 (OXA-48, 1 mg/L), and E. coli 20-W2-18 (KPC-2, 0.25 mg/L). Three NDM-1-producing strains (ATCC BAA-2452, 17-R1-95, 17-R2-27) were excluded from PK/PD fitting because FL058 does not inhibit NDM-1",
    system = "One-compartment open dynamic in vitro PK/PD model (180 mL central compartment, peristaltic pump under WinLIN 3.2 segmented control) simulating human biphasic plasma PK after 2-h IV infusions; inoculated with 1.8 mL of ca. 10^8 CFU/mL (~10^6 CFU/mL) and precultured 1 h before dosing; sampled over 0-24 h for LC-MS/MS drug assay (0.05-50.0 mg/L) and viable counts (LLOQ 100 CFU/mL)",
    disease_state = "in vitro model of carbapenemase-producing Enterobacterales infection",
    dose_range = "Meropenem/FL058 at 2:1 dose ratio by 2-h infusion: 1g/0.5g and 2g/1g q8h, 1.5g/0.75g and 3g/1.5g q12h, 3g/1.5g and 6g/3g q24h, plus blank drug-free controls (Table 1 and Supplementary Table S1)",
    regions = "China (Huashan Hospital, Fudan University, Shanghai)",
    notes = "Huang 2024 fitted the sigmoid Emax model in the Phoenix WinNonlin 8.1 PD module by naive pooling separately against four FL058 indices (%fT > 0.25, 1 and 4 mg/L, and fAUC) and three meropenem indices (%fT > MIC, fAUC/MIC, fCmax/MIC; Table 3). All seven fits are packaged as sibling files. Meropenem %fT > MIC was selected as the best meropenem index (R = 0.931); fAUC/MIC had R = 0.671 and flat treated predictions. Table 3 CV% values are parameter estimation RSEs, not random-effects variances."
  )

  ini({
    # Huang 2024 Table 3, Meropenem fAUC/MIC row; R = 0.671.
    # Phoenix WinNonlin sigmoid Emax model: E = E0 - Emax * X^gamma / (X^gamma + EC50^gamma).
    # Parenthetical values in Table 3 are parameter estimation CV% (RSE%).
    le0 <- log(3.45)
    label("Change in log10 CFU/mL over 24 h at zero exposure, E0 (log10 CFU/mL)") # Huang 2024 Table 3, Meropenem fAUC/MIC, E0 = 3.45 (CV 20.8%)

    lemax <- log(7.82)
    label("Maximum drug-effect span over 24 h, Emax (log10 CFU/mL)") # Huang 2024 Table 3, Meropenem fAUC/MIC, Emax = 7.82 (CV >1000%)

    lec50 <- log(1835.39)
    label("Meropenem fAUC24/MIC producing half-maximal effect, EC50 (h)") # Huang 2024 Table 3, Meropenem fAUC/MIC, EC50 = 1835.39 (CV 1.3%)

    lhill <- log(0.004)
    label("Hill coefficient gamma of the fAUC24/MIC effect curve (unitless)") # Huang 2024 Table 3, Meropenem fAUC/MIC, gamma = 0.004 (CV >1000%)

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

    # Meropenem free 0-24 h AUC divided by the isolate MIC (with 4 mg/L FL058).
    pkpd_index <- AUC_MEROPENEM / MIC

    # Signed 24 h change from baseline in log10 CFU/mL: equals e0 at zero
    # exposure and approaches e0 - emax at saturating exposure.
    dlog10cfu <- e0 - emax * pkpd_index^hill / (pkpd_index^hill + ec50^hill)
    log_cfu <- log10_cfu0 + dlog10cfu
    log_cfu ~ add(addSd)
  })
}
