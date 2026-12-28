Lepak_2017_omadacycline_elf_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic female ICR/Swiss; Streptococcus pneumoniae",
    "pneumonia model). Pooled 3-parameter sigmoid Emax (Hill) PK/PD-index model",
    "of Lepak 2017 relating 24-h lung S. pneumoniae burden reduction (relative to",
    "24-h untreated controls) to epithelial lining fluid (ELF) 24-h AUC/MIC across",
    "four strains (1293, ATCC 10813, 140, ATCC 49619; omadacycline MIC",
    "0.03125-0.125 mg/L; 0.1-25.6 mg/kg subcutaneously every 12 h for 24 h;",
    "Figure 5, R^2 = 0.75). Methods define E = (Emax * (AUC/MIC)^N) /",
    "(ED50^N + (AUC/MIC)^N) (correcting the printed denominator minus-sign typo),",
    "with Emax = 4.91 log10 CFU/lung, ED50 = 15.11 h and N = 0.62 (Figure 5 inset).",
    "Here `effect` is E (positive log10 CFU/lung reduction relative to 24-h",
    "untreated controls), `dlog10cfu` is e0 - effect (signed 24-h change from",
    "start of therapy using the mean four-strain untreated control growth",
    "e0 = 1.49 log10 CFU/lung from Table 2), and `log_cfu` adds `dlog10cfu` to",
    "the mean start-of-therapy burden log10_cfu0 = 6.3 log10 CFU/lung. There is",
    "no PK ODE: urea-corrected BAL/ELF PK was analysed non-compartmentally after",
    "single subcutaneous doses of 0.5, 2, 8 and 32 mg/kg (Figure 2; ELF/plasma",
    "AUC penetration 72-102%), so 24-h ELF AUC enters via `AUC_OMADACYCLINE_ELF`",
    "divided by the isolate `MIC`. Companion plasma fit from the same paper:",
    "Lepak_2017_omadacycline_plasma_mouse. No between-animal variability or",
    "residual error was reported, so addSd is held at 0 for deterministic",
    "typical-value simulation."
  )
  reference <- paste(
    "Lepak AJ, Zhao M, Marchillo K, VanHecker J, Andes DR. (2017).",
    "In Vivo Pharmacodynamic Evaluation of Omadacycline (PTK 0796) against",
    "Streptococcus pneumoniae in the Murine Pneumonia Model.",
    "Antimicrobial Agents and Chemotherapy 61(5):e02368-16.",
    "doi:10.1128/AAC.02368-16. PMID: 28193651. PMCID: PMC5404567.",
    sep = " "
  )
  vignette <- "Lepak_2017_omadacycline"
  units <- list(
    time = "h",
    dosing = "none (omadacycline 24-h ELF exposure is supplied as covariates)",
    concentration = "log10 CFU per lung (log_cfu, dlog10cfu, effect)"
  )

  covariateData <- list(
    AUC_OMADACYCLINE_ELF = list(
      description = "Epithelial lining fluid (ELF) area under the omadacycline concentration-time curve over 24 h in mice (urea-corrected BAL), used as the numerator of the ELF 24-h AUC/MIC PK/PD index",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Lepak 2017 Figure 2 reports non-compartmental single-dose subcutaneous",
        "ELF AUC0-inf of 0.47, 1.44, 5.84 and 16.76 mg*h/L at 0.5, 2, 8 and",
        "32 mg/kg (linear across doses, R^2 = 0.99; ELF/plasma AUC penetration",
        "80%, 94%, 102% and 72%). ELF concentrations were derived from BAL fluid",
        "by urea dilution correction ([drug]_ELF = [drug]_BAL * [urea]_plasma /",
        "[urea]_BAL). Distinct from AUC_OMADACYCLINE (plasma); set to 0 for",
        "untreated controls."
      ),
      source_name = "ELF 24-h AUC (Lepak 2017 Figure 2, Figure 5, Table 2)"
    ),
    MIC = list(
      description = "Omadacycline MIC against the challenge Streptococcus pneumoniae strain by CLSI broth microdilution (median of duplicate assays on three occasions)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Lepak 2017 Table 1: 0.0625 mg/L for strains 1293 and ATCC 10813,",
        "0.125 mg/L for strain 140, and 0.03125 mg/L for ATCC 49619 (rounded to",
        "0.06 and 0.03 in Table 2). Must be positive."
      ),
      source_name = "MIC (Lepak 2017 Table 1)"
    )
  )

  population <- list(
    species = "mouse (ICR/Swiss, female, neutropenic)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "6 weeks",
    weight_range = "24-27 g",
    sex_female_pct = 100,
    organism = paste(
      "Four Streptococcus pneumoniae strains (Table 1): clinical isolate 1293",
      "(penicillin-resistant, omadacycline MIC 0.0625 mg/L), ATCC 10813",
      "(penicillin-susceptible, MIC 0.0625 mg/L), clinical isolate 140",
      "(penicillin-susceptible, MIC 0.125 mg/L), and ATCC 49619",
      "(penicillin-resistant, MIC 0.03125 mg/L)"
    ),
    disease_state = paste(
      "Neutropenic (neutrophils < 100/mm^3 via cyclophosphamide 150 mg/kg IP",
      "4 days and 100 mg/kg IP 1 day pre-infection) murine pneumonia model:",
      "intranasal aspiration of 50 uL of 10^8.4 to 10^9.1 CFU/mL; therapy",
      "initiated 2 h post-infection at 6.3 +/- 0.3 log10 CFU/lung and whole-lung",
      "homogenates plated after 24 h (untreated controls 7.8 +/- 0.6 log10 CFU/lung)"
    ),
    dose_range = paste(
      "PK: single subcutaneous doses of 0.5, 2, 8 and 32 mg/kg (3 mice per time",
      "point at 1, 2, 4, 6, 8, 12 and 24 h; plasma and BAL/ELF). PD: five 4-fold",
      "escalating subcutaneous regimens of 0.1, 0.4, 1.6, 6.4 and 25.6 mg/kg",
      "every 12 h for 24 h (0.2-51.2 mg/kg/24 h; 3 mice per regimen and control)"
    ),
    regions = "USA (University of Wisconsin and William S. Middleton Memorial VA Hospital, Madison, WI)",
    notes = paste(
      "ELF PK was linear (AUC R^2 = 0.99, Cmax R^2 = 0.99; t1/2 2.4-3.9 h;",
      "Figure 2). ELF penetration by AUC ratio was 80% at 0.5 mg/kg, 94% at",
      "2 mg/kg, 102% at 8 mg/kg and 72% at 32 mg/kg. Pooled ELF 24-h AUC/MIC",
      "sigmoid Emax fit (Figure 5): R^2 = 0.75. Per-strain static, 1-log10 and",
      "2-log10 kill targets in Table 2 come from individual strain fits whose",
      "parameters are not printed."
    )
  )

  ini({
    # Lepak 2017 Materials and Methods ('Relationship between PK/PD parameter
    # AUC/MIC and efficacy') and Figure 5 inset:
    #   E = (Emax * (AUC/MIC)^N) / (ED50^N + (AUC/MIC)^N)
    # where E is the positive log10 CFU/lung reduction between treated mice and
    # 24-h untreated controls. The paper prints a minus sign in the denominator
    # ('ED50^N - AUC/MIC^N'), a typographical error for '+'.
    # Nonlinear least-squares regression in SigmaPlot v12.3 reports point
    # estimates without SEs; N is fitted on its natural scale (bare `hill`).
    lemax <- log(4.91)
    label("Maximal 24-h lung burden reduction relative to untreated control Emax (log10 CFU)") # Figure 5 inset: Emax = 4.91
    lec50 <- log(15.11)
    label("ELF 24-h AUC/MIC producing 50% of Emax, paper ED50 (h)") # Figure 5 inset: ED50 = 15.11
    hill <- 0.62
    label("Hill slope N of the ELF 24-h AUC/MIC effect curve (unitless)") # Figure 5 inset: N = 0.62

    # Mean 24-h untreated control growth across the four strains (Table 2:
    # 2.34, 1.64, 1.13 and 0.85 log10 CFU/lungs; mean = 1.49; Results prose
    # gives 7.8 - 6.3 = 1.5). Experimental summary, not estimated in the
    # 3-parameter Hill fit; does not affect `effect`.
    e0 <- fixed(1.49)
    label("Mean 24-h untreated-control lung growth across four strains (log10 CFU)") # Table 2, '24-h growth in untreated control animals': mean of 2.34, 1.64, 1.13, 0.85

    # Mean lung burden at the start of therapy (Results: 10^(6.3 +/- 0.3)
    # log10 CFU/lungs). Experimental baseline; only shifts `log_cfu`.
    log10_cfu0 <- fixed(6.3)
    label("Mean lung bacterial burden at the start of therapy; per lung (log10 CFU)") # Results, 'Relationship between PK/PD parameter AUC/MIC and efficacy': 6.3 +/- 0.3 log10 CFU/lungs

    # Only R^2 = 0.75 is reported in Figure 5 (no residual SD or parameter SEs).
    addSd <- fixed(0)
    label("Additive residual SD on log_cfu; not reported (log10 CFU)") # Figure 5 reports R^2 = 0.75 only; no residual SD
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # ELF 24-h AUC/MIC PK/PD index (h).
    pkpd_index <- AUC_OMADACYCLINE_ELF / MIC

    # Three-parameter Hill model (Methods; denominator typo '-' corrected to
    # '+'): positive log10 CFU/lung reduction relative to 24-h untreated control.
    effect <- emax * pkpd_index^hill / (ec50^hill + pkpd_index^hill)

    # Signed 24-h change from start of therapy (negative = net kill) and
    # absolute 24-h lung burden.
    dlog10cfu <- e0 - effect
    log_cfu <- log10_cfu0 + dlog10cfu
    log_cfu ~ add(addSd)
  })
}
