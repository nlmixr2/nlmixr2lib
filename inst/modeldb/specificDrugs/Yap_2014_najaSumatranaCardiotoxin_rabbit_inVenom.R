Yap_2014_najaSumatranaCardiotoxin_rabbit_inVenom <- function() {
  description <- paste(
    "Preclinical (rabbit, New Zealand white).",
    "Two-compartment linear pharmacokinetic model for Naja sumatrana",
    "(equatorial spitting cobra) cardiotoxin (CTX) measured in serum after",
    "intravenous administration of whole N. sumatrana venom (0.1 mg/kg venom",
    "bolus, equivalent to 0.04 mg/kg cardiotoxin or 80 ug in a ~2 kg rabbit",
    "based on 40% dry-mass composition; Yap 2014, Table 5).",
    "Compared with purified cardiotoxin injected alone",
    "(Yap_2014_najaSumatranaCardiotoxin_rabbit), in-venom cardiotoxin",
    "exhibits lower systemic clearance (119.8 vs 173.7 mL/h) and a longer",
    "terminal half-life (11.0 vs 8.6 h), attributed to competition with other",
    "venom constituents for elimination.",
    "Parameters are the means of individual two-compartment fits determined",
    "by the method of feathering (n = 3 rabbits): systemic clearance CL,",
    "central volume Vc, and intercompartmental transfer rate constants k12",
    "and k21. Amounts are in ug of cardiotoxin equivalent and volumes in L so",
    "central/vc lands directly in ug/L == ng/mL, the anti-CTX ELISA unit.",
    "No interindividual variability or residual-error model is reported;",
    "intramuscular whole-venom administration (0.5 mg/kg venom, equivalent to",
    "0.2 mg/kg cardiotoxin, bioavailability 39.5%) was analysed without an",
    "absorption rate constant and is not included.",
    "Companion models from the same study:",
    "Yap_2014_najaSumatranaVenom_rabbit,",
    "Yap_2014_najaSumatranaPLA2_rabbit,",
    "Yap_2014_najaSumatranaNeurotoxin_rabbit, and",
    "Yap_2014_najaSumatranaCardiotoxin_rabbit.",
    sep = " "
  )
  reference <- paste(
    "Yap MKK, Tan NH, Sim SM, Fung SY, Tan CH.",
    "Pharmacokinetics of Naja sumatrana (Equatorial Spitting Cobra) Venom",
    "and Its Major Toxins in Experimentally Envenomed Rabbits.",
    "PLoS Negl Trop Dis. 2014;8(6):e2890.",
    "doi:10.1371/journal.pntd.0002890.",
    "Correction: PLoS Negl Trop Dis. 2014;8(9):e3277.",
    "doi:10.1371/journal.pntd.0003277 (corrected Figure 2 immunoblot only;",
    "no pharmacokinetic data or parameters changed).",
    sep = " "
  )
  vignette <- "Yap_2014_najaSumatranaVenom"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  compartmentData <- list(
    central = list(
      analyte = "Naja sumatrana cardiotoxin (in whole venom)",
      units = "ug",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "Naja sumatrana cardiotoxin (in whole venom)",
      units = "ug",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "rabbit (New Zealand white)",
    n_subjects = 3L,
    n_studies = 1L,
    weight_median = "approximately 2 kg (Figure 1 and Table 5 footnotes)",
    disease_state = "Healthy (experimentally envenomed with sub-lethal whole venom dose)",
    dose_range = "Single 0.1 mg/kg IV bolus of whole venom (equivalent to 0.04 mg/kg cardiotoxin, 80 ug for a 2 kg rabbit, at 40% dry mass); separate group received 0.5 mg/kg IM whole venom (0.2 mg/kg cardiotoxin)",
    regions = "Malaysia (University of Malaya, Kuala Lumpur; pooled venom from three adult Naja sumatrana captured in Negeri Sembilan)",
    notes = paste(
      "Yap 2014 Methods and Table 5: n = 3 New Zealand white rabbits (~2 kg)",
      "per route; serial central-ear-artery blood sampling at pre-dose, 5 min,",
      "10 min, 30 min, 1, 2, 3, 6 and 24 h; serum cardiotoxin antigen measured",
      "by anti-CTX IgG double-sandwich ELISA (ng/mL; negligible cross-reactivity",
      "with PLA2 and neurotoxin, Table 3). Sex and age not reported. Supply the",
      "cardiotoxin-equivalent dose (40% of whole-venom dry mass) into central.",
      "IM whole-venom arm (0.5 mg/kg venom = 0.2 mg/kg CTX, n = 3) had F_im =",
      "39.5 +/- 1.1%, Cmax = 169.4 +/- 8.5 ng/mL at Tmax = 0.5 h,",
      "T1/2beta = 11.6 +/- 0.9 h, and AUC0-inf = 1320.1 +/- 35.6 ng*h/mL",
      "(dose-normalized to 0.1 mg/kg venom / 0.04 mg/kg CTX: 264.0 +/- 7.1 ng*h/mL);",
      "no ka was reported.",
      sep = " "
    )
  )

  ini({
    # Structural parameters -- Yap 2014 Table 5, Intravenous, 'Injection of whole venom' column.
    # Means of n = 3 individual two-compartment fits by the method of
    # feathering; no population mixed-effects IIV is reported.
    lcl  <- log(119.8 / 1000) ; label("Systemic clearance of in-venom Naja sumatrana cardiotoxin (L/h)")         # Table 5, IV whole venom: CL = 119.8 +/- 2.4 mL/h = 0.1198 L/h
    lvc  <- log(0.8)          ; label("Central volume of distribution of in-venom Naja sumatrana cardiotoxin (L)") # Table 5, IV whole venom: Vc = 0.8 +/- 0.01 L
    lk12 <- log(0.8)          ; label("Distribution rate constant central to peripheral1 k12 (1/h)")             # Table 5, IV whole venom: k12 = 0.8 +/- 0.01 1/h
    lk21 <- log(0.6)          ; label("Redistribution rate constant peripheral1 to central k21 (1/h)")           # Table 5, IV whole venom: k21 = 0.6 +/- 0.02 1/h

    # Residual error -- not reported (classical feathering analysis, n = 3).
    propSd <- fixed(0) ; label("Proportional residual error; not reported (fraction)")                           # Not reported in Yap 2014; deterministic typical-value model
  })

  model({
    cl  <- exp(lcl)
    vc  <- exp(lvc)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    kel <- cl / vc

    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # Dose in ug (cardiotoxin equivalent) and vc in L yield ug/L == ng/mL (Figure 3D and Table 5 units).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
