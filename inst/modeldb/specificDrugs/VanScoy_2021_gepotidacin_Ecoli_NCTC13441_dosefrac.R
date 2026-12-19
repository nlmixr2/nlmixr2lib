VanScoy_2021_gepotidacin_Ecoli_NCTC13441_dosefrac <- function() {
  description <- paste0(
    "In vitro (Escherichia coli NCTC 13441, one-compartment in vitro infection model). ",
    "Inhibitory Hill-type sigmoid Emax PK/PD-index model of VanScoy 2021 relating the 24 h ",
    "change in E. coli NCTC 13441 bacterial burden (log10 CFU/mL from baseline) to the ",
    "gepotidacin free-drug AUC0-24/MIC ratio in the dose-fractionation study (seven total ",
    "daily free-drug exposures fractionated q6h, q12h and q24h; Results 'Dose-fractionation ",
    "studies' and Figure 2A; r^2 = 0.925). E = E0 - Emax * X^H / (X^H + EC50^H) with ",
    "E0 = 2.83 (SE 0.34) log10 CFU/mL, Emax = 7.74 (SE 0.88) log10 CFU/mL, EC50 = 43.1 ",
    "(SE 3.92) h and Hill H = 2.66 (SE 0.57). dlog10cfu is the signed 24 h change from the ",
    "starting inoculum (positive = net growth, negative = net kill) and log_cfu adds it to ",
    "the nominal 1e6 CFU/mL starting burden (log10_cfu0 = 6). There is no PK component: ",
    "VanScoy 2021 printed no compartmental PK parameters, so exposure enters as the ",
    "covariates AUC_GEPOTIDACIN (0-24 h free-drug AUC in the broth medium) and MIC (CLSI ",
    "broth microdilution MIC; 2 mg/L for EC-NCTC-13441, Table 1), which the model divides ",
    "to form the index. Fitted by inverse-variance-weighted nonlinear least squares; no ",
    "residual error SD was reported so addSd is held at 0. One of six sibling fAUC/MIC fits ",
    "from VanScoy 2021 sharing the vignette VanScoy_2021_gepotidacin."
  )
  reference <- paste(
    "VanScoy BD, Lakota EA, Conde H, Fikes S, Bhavnani SM, Elefante PB,",
    "Scangarella-Oman NE, Ambrose PG. (2021). Gepotidacin",
    "pharmacokinetics-pharmacodynamics against Escherichia coli in the",
    "one-compartment and hollow-fiber in vitro infection model systems.",
    "Antimicrob Agents Chemother 65(12):e00122-21.",
    "doi:10.1128/AAC.00122-21. PMID: 34543096. PMCID: PMC8597728.",
    "Parameter estimates: Results, 'Dose-fractionation studies', and Figure 2A.",
    "Isolate MIC: Table 1.",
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
        "(assuming 33% plasma protein binding, fu = 0.67; Methods, 'One-compartment in vitro ",
        "infection model'). In the dose-fractionation study seven total daily free-drug ",
        "exposures were fractionated q6h, q12h and q24h (Figure 2A spans free-drug AUC/MIC ",
        "0 to ~106, i.e., free-drug AUC 0 to ~212 mg*h/L at MIC = 2 mg/L). To drive the model ",
        "from a human total plasma AUC0-24, multiply by fu = 0.67 first. Set to 0 for ",
        "drug-free growth controls so the sigmoid term vanishes and dlog10cfu reduces to e0."
      ),
      source_name = "free-drug AUC (numerator of free-drug AUC/MIC ratio, VanScoy 2021 Methods, Results 'Dose-fractionation studies', Figure 2A)"
    ),
    MIC = list(
      description = "Gepotidacin MIC against the challenge Escherichia coli isolate by CLSI broth microdilution",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "VanScoy 2021 Table 1 (broth microdilution in cation-adjusted Mueller-Hinton II ",
        "broth): 2 mg/L for EC-NCTC-13441 (CTX-M-15, ST-131), the strain evaluated in the ",
        "dose-fractionation study. Agar dilution MIC was 1 mg/L; Figures 4 and 5 confirm that ",
        "the broth microdilution MIC is the denominator of the paper's free-drug AUC/MIC ",
        "ratio. Must be positive."
      ),
      source_name = "MIC (VanScoy 2021 Table 1, Broth microdilution / Gepotidacin column)"
    )
  )

  population <- list(
    species = "in vitro (Escherichia coli NCTC 13441)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Escherichia coli NCTC 13441 (CTX-M-15, ST-131; National Collection of Type Cultures); CLSI broth microdilution MIC 2 mg/L (agar dilution 1 mg/L) for gepotidacin, 0.03 mg/L for meropenem, 16 mg/L for levofloxacin (Table 1)",
    system = "24-h one-compartment in vitro infection model (central infection compartment stirred at 125 rpm at 35 C in cation-adjusted Mueller-Hinton II broth, peristaltic dilution with computer-controlled syringe infusion simulating human free-drug gepotidacin profiles assuming 33% protein binding; CFU sampled at 0, 2, 4, 8, 12 and 24 h)",
    starting_inoculum = "1.0 x 10^6 CFU/mL (Methods, 'One-compartment in vitro infection model')",
    dose_range = "Seven total daily gepotidacin free-drug exposures (0-24 h AUC) fractionated into q6h, q12h and q24h regimens, plus no-treatment controls (Figure 2A spans free-drug AUC/MIC 0 to ~106)",
    disease_state = "not applicable (in vitro)",
    regions = "United States (Institute for Clinical Pharmacodynamics, Schenectady, NY; GlaxoSmithKline, Collegeville, PA)",
    notes = paste0(
      "Dose-fractionation study (objective i): free-drug AUC/MIC (r^2 = 0.925) was selected ",
      "over free-drug Cmax/MIC (r^2 = 0.874, Figure 2B) and %T>MIC (r^2 = 0.740, Figure 2C) ",
      "as the PK/PD index best describing 24 h change in log10 CFU/mL. Parameter estimates ",
      "for Cmax/MIC and %T>MIC were not printed. Fitted by inverse-variance-weighted ",
      "nonlinear least squares."
    )
  )

  ini({
    # VanScoy 2021 Results, 'Dose-fractionation studies', and Figure 2A (r^2 = 0.925).
    # Inhibitory Hill-type model: E = E0 - Emax * X^H / (X^H + EC50^H).
    # E0 stays on the natural scale (signed change in log10 CFU/mL); Emax and EC50 are
    # strictly positive and carried as logs; Hill coefficient H is carried on the natural
    # scale as estimated by NLS.
    e0 <- 2.83
    label("Change in log10 CFU/mL from baseline at 24 h without drug, E0 (log10 CFU/mL)") # VanScoy 2021 Results, 'Dose-fractionation studies': E0 = 2.83 (SE 0.34)
    lemax <- log(7.74)
    label("Maximal change in log10 CFU/mL from baseline, Emax (log10 CFU/mL)") # VanScoy 2021 Results, 'Dose-fractionation studies': Emax = 7.74 (SE 0.88)
    lec50 <- log(43.1)
    label("Free-drug AUC/MIC ratio associated with half-maximal effect, EC50 (h)") # VanScoy 2021 Results, 'Dose-fractionation studies': EC50 = 43.1 (SE 3.92)
    hill <- 2.66
    label("Hill coefficient H of the free-drug AUC/MIC effect curve (unitless)") # VanScoy 2021 Results, 'Dose-fractionation studies': Hill coefficient = 2.66 (SE 0.57)

    # Starting bacterial density in the central compartment (design input).
    log10_cfu0 <- fixed(6)
    label("Starting bacterial density in the one-compartment model (log10 CFU/mL)") # VanScoy 2021 Methods, 'One-compartment in vitro infection model': 1.0 x 10^6 CFU/ml

    # No residual error SD was reported; held at 0 for deterministic typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on log_cfu; not reported in VanScoy 2021 (log10 CFU/mL)") # VanScoy 2021 reports parameter SEs and r^2 = 0.925 only, no residual SD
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
