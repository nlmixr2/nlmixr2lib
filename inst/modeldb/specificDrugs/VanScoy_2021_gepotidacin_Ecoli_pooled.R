VanScoy_2021_gepotidacin_Ecoli_pooled <- function() {
  description <- paste0(
    "In vitro (Escherichia coli, four challenge isolates pooled, one-compartment in vitro ",
    "infection model). Inhibitory Hill-type sigmoid Emax PK/PD-index model of VanScoy 2021 ",
    "relating the 24 h change in E. coli bacterial burden (log10 CFU/mL from baseline) to ",
    "the gepotidacin free-drug AUC0-24/MIC ratio across four pooled E. coli isolates ",
    "(EC-NCTC-13441, EC-ALL, EC-25922 and EC-IR5-3257; q12h simulated human free-drug ",
    "profiles; Table 3 row 'Pooled value' and Figure 3; r^2 = 0.897). ",
    "E = E0 - Emax * X^H / (X^H + EC50^H) with E0 = 2.33 (SE 0.14) log10 CFU/mL, ",
    "Emax = 6.42 (SE 0.27) log10 CFU/mL, EC50 = 40.5 (SE 1.79) h (Results text prints ",
    "40.4) and Hill H = 3.55 (SE 0.50). Published pooled free-drug AUC/MIC targets: net ",
    "bacterial stasis 34.5, 1-log10 reduction 41.3, 2-log10 reduction 49.7 (median across ",
    "the four individual isolates: 33.9, 43.7, 60.7). dlog10cfu is the signed 24 h change ",
    "from the starting inoculum (positive = net growth, negative = net kill) and log_cfu ",
    "adds it to the nominal 1e6 CFU/mL starting burden (log10_cfu0 = 6). There is no PK ",
    "component: VanScoy 2021 printed no compartmental PK parameters, so exposure enters as ",
    "the covariates AUC_GEPOTIDACIN (0-24 h free-drug AUC in the broth medium) and MIC ",
    "(CLSI broth microdilution MIC; 1-4 mg/L across the four isolates, Table 1), which the ",
    "model divides to form the index. Fitted by inverse-variance-weighted nonlinear least ",
    "squares; no residual error SD was reported so addSd is held at 0. One of six sibling ",
    "fAUC/MIC fits from VanScoy 2021 sharing the vignette VanScoy_2021_gepotidacin."
  )
  reference <- paste(
    "VanScoy BD, Lakota EA, Conde H, Fikes S, Bhavnani SM, Elefante PB,",
    "Scangarella-Oman NE, Ambrose PG. (2021). Gepotidacin",
    "pharmacokinetics-pharmacodynamics against Escherichia coli in the",
    "one-compartment and hollow-fiber in vitro infection model systems.",
    "Antimicrob Agents Chemother 65(12):e00122-21.",
    "doi:10.1128/AAC.00122-21. PMID: 34543096. PMCID: PMC8597728.",
    "Parameter estimates: Table 3, row 'Pooled value' (see also Results",
    "'Multiple-isolate dose-ranging studies' and Figure 3). Isolate MICs: Table 1.",
    sep = " "
  )
  vignette <- "VanScoy_2021_gepotidacin"
  units <- list(
    time = "h",
    dosing = "none (gepotidacin exposure is supplied as covariates)",
    concentration = "log10 CFU/mL (log_cfu, dlog10cfu)"
  )

  covariateData <- list(
    AUC_GEPOTIDACIN = list(
      description = "Gepotidacin free-drug area under the concentration-time curve over 0-24 h in the protein-free MHII broth of the one-compartment in vitro infection model",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "The one-compartment apparatus simulates human free-drug gepotidacin profiles ",
        "administered q12h (assuming 33% plasma protein binding, fu = 0.67; Methods, ",
        "'One-compartment in vitro infection model'). To drive the model from a human total ",
        "plasma AUC0-24, multiply by fu = 0.67 first. Set to 0 for drug-free growth controls ",
        "so the sigmoid term vanishes and dlog10cfu reduces to e0."
      ),
      source_name = "free-drug AUC (numerator of free-drug AUC/MIC ratio, VanScoy 2021 Methods, Table 3, Figure 3)"
    ),
    MIC = list(
      description = "Gepotidacin MIC against the challenge Escherichia coli isolate by CLSI broth microdilution",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "VanScoy 2021 Table 1 (broth microdilution in cation-adjusted Mueller-Hinton II ",
        "broth): 1 mg/L for EC-25922, 2 mg/L for EC-NCTC-13441, and 4 mg/L for EC-ALL and ",
        "EC-IR5-3257 (agar dilution MICs 1-2 mg/L). Figures 4 and 5 confirm that the broth ",
        "microdilution MIC is the denominator of the paper's free-drug AUC/MIC ratio. Must ",
        "be positive."
      ),
      source_name = "MIC (VanScoy 2021 Table 1, Broth microdilution / Gepotidacin column)"
    )
  )

  population <- list(
    species = "in vitro (Escherichia coli, four challenge isolates pooled)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Four Escherichia coli challenge isolates pooled: EC-NCTC-13441 (CTX-M-15 ST-131, MIC 2 mg/L), EC-ALL (NDM-1/CTX-M-15/OXA-1/OXA-2, MIC 4 mg/L), EC-25922 (wild type, MIC 1 mg/L) and EC-IR5-3257 (NDM-1/CTX-M-1/15, MIC 4 mg/L); CLSI broth microdilution MIC range 1-4 mg/L (Table 1)",
    system = "24-h one-compartment in vitro infection model (central infection compartment stirred at 125 rpm at 35 C in cation-adjusted Mueller-Hinton II broth, peristaltic dilution with computer-controlled syringe infusion simulating human free-drug gepotidacin profiles administered q12h assuming 33% protein binding; studies completed in duplicate; CFU sampled at 0, 2, 4, 8, 12 and 24 h)",
    starting_inoculum = "1.0 x 10^6 CFU/mL (Methods, 'One-compartment in vitro infection model')",
    dose_range = "Range of simulated q12h human free-drug gepotidacin exposures plus no-treatment controls (Figure 3 spans free-drug AUC/MIC 0 to ~335 across the four isolates)",
    disease_state = "not applicable (in vitro)",
    regions = "United States (Institute for Clinical Pharmacodynamics, Schenectady, NY; GlaxoSmithKline, Collegeville, PA)",
    notes = paste0(
      "Multiple-isolate dose-ranging study (objective ii), pooled fit across all four ",
      "isolates (Table 3 row 'Pooled value' and Figure 3; r^2 = 0.897, printed as 0.90 in ",
      "Table 3). Note a minor rounding discrepancy between Table 3 (EC50 = 40.5) and Results ",
      "text (EC50 = 40.4); both reproduce the published pooled targets (34.5, 41.3, 49.7) ",
      "within 0.2%. Fitted by inverse-variance-weighted nonlinear least squares."
    )
  )

  ini({
    # VanScoy 2021 Table 3, row 'Pooled value', and Figure 3 (r^2 = 0.897 / 0.90).
    # Inhibitory Hill-type model: E = E0 - Emax * X^H / (X^H + EC50^H).
    e0 <- 2.33
    label("Change in log10 CFU/mL from baseline at 24 h without drug, E0 (log10 CFU/mL)") # VanScoy 2021 Table 3, row 'Pooled value': E0 = 2.33 (SE 0.14)
    lemax <- log(6.42)
    label("Maximal change in log10 CFU/mL from baseline, Emax (log10 CFU/mL)") # VanScoy 2021 Table 3, row 'Pooled value': Emax = 6.42 (SE 0.27)
    lec50 <- log(40.5)
    label("Free-drug AUC/MIC ratio associated with half-maximal effect, EC50 (h)") # VanScoy 2021 Table 3, row 'Pooled value': EC50 = 40.5 (SE 1.79); Results text prints 40.4 (SE 1.79)
    hill <- 3.55
    label("Hill coefficient H of the free-drug AUC/MIC effect curve (unitless)") # VanScoy 2021 Table 3, row 'Pooled value': H = 3.55 (SE 0.50)

    # Starting bacterial density in the central compartment (design input).
    log10_cfu0 <- fixed(6)
    label("Starting bacterial density in the one-compartment model (log10 CFU/mL)") # VanScoy 2021 Methods, 'One-compartment in vitro infection model': 1.0 x 10^6 CFU/ml

    # No residual error SD was reported; held at 0 for deterministic typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on log_cfu; not reported in VanScoy 2021 (log10 CFU/mL)") # VanScoy 2021 Table 3 reports parameter SEs and r^2 = 0.90 (0.897 in Figure 3) only, no residual SD
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # Gepotidacin free-drug AUC0-24/MIC ratio (h).
    pkpd_index <- AUC_GEPOTIDACIN / MIC

    # Signed change in log10 CFU/mL from baseline at 24 h: equals e0 at zero
    # exposure and approaches e0 - emax at saturating exposure.
    dlog10cfu <- e0 - emax * pkpd_index^hill / (pkpd_index^hill + ec50^hill)
    log_cfu <- log10_cfu0 + dlog10cfu
    log_cfu ~ add(addSd)
  })
}
