Yap_2014_najaSumatranaPLA2_rabbit <- function() {
  description <- paste(
    "Preclinical (rabbit, New Zealand white).",
    "Two-compartment linear pharmacokinetic model for purified Naja sumatrana",
    "(equatorial spitting cobra) venom phospholipase A2 (PLA2, neutral",
    "phospholipase A2-A, UniProt Q92084, ~16 kDa) after a single 0.05 mg/kg",
    "(100 ug in a ~2 kg rabbit) intravenous bolus into the marginal ear vein",
    "(Yap 2014, Table 4).",
    "Parameters are the means of individual two-compartment fits determined",
    "by the method of feathering (n = 3 rabbits): systemic clearance CL,",
    "central volume Vc, and intercompartmental transfer rate constants k12",
    "and k21. Amounts are in ug and volumes in L so central/vc lands directly",
    "in ug/L == ng/mL, the serum double-sandwich ELISA assay unit.",
    "No interindividual variability or residual-error model is reported;",
    "intramuscular administration (0.1 mg/kg, bioavailability 68.6%) was",
    "analysed without an absorption rate constant and is not included.",
    "Companion models from the same study:",
    "Yap_2014_najaSumatranaVenom_rabbit,",
    "Yap_2014_najaSumatranaNeurotoxin_rabbit,",
    "Yap_2014_najaSumatranaCardiotoxin_rabbit, and",
    "Yap_2014_najaSumatranaCardiotoxin_rabbit_inVenom.",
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
      analyte = "Naja sumatrana phospholipase A2",
      units = "ug",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "Naja sumatrana phospholipase A2",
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
    disease_state = "Healthy (experimentally envenomed with sub-lethal purified PLA2 dose)",
    dose_range = "Single 0.05 mg/kg IV bolus (100 ug for a 2 kg rabbit) into the marginal ear vein; separate group received 0.1 mg/kg IM into the quadriceps",
    regions = "Malaysia (University of Malaya, Kuala Lumpur; toxin purified from pooled Naja sumatrana venom)",
    notes = paste(
      "Yap 2014 Methods and Table 4: n = 3 New Zealand white rabbits (~2 kg)",
      "per route; serial central-ear-artery blood sampling at pre-dose, 5 min,",
      "10 min, 30 min, 1, 2, 3, 6 and 24 h; serum PLA2 antigen measured by",
      "anti-PLA2 IgG double-sandwich ELISA (ng/mL). Sex and age not reported.",
      "PLA2 makes up ~28% of N. sumatrana venom (Table 2: UniProt Q92084,",
      "Neutral Phospholipase A2-A). IM arm (0.1 mg/kg, n = 3) had F_im =",
      "68.6 +/- 0.8%, Cmax = 226.6 +/- 5.5 ng/mL at Tmax = 2 h,",
      "T1/2beta = 10.18 +/- 1.18 h, and AUC0-inf = 1499.9 +/- 154.0 ng*h/mL",
      "(dose-normalized to 0.05 mg/kg: 750.0 +/- 77.0 ng*h/mL); no ka was",
      "reported.",
      sep = " "
    )
  )

  ini({
    # Structural parameters -- Yap 2014 Table 4, Phospholipase A2, Intravenous column.
    # Means of n = 3 individual two-compartment fits by the method of
    # feathering; no population mixed-effects IIV is reported.
    lcl  <- log(95.8 / 1000) ; label("Systemic clearance of Naja sumatrana PLA2 (L/h)")                           # Table 4, PLA2 IV: CL = 95.8 +/- 4.8 mL/h = 0.0958 L/h
    lvc  <- log(0.5)         ; label("Central volume of distribution of Naja sumatrana PLA2 (L)")                 # Table 4, PLA2 IV: Vc = 0.5 +/- 0.02 L
    lk12 <- log(0.6)         ; label("Distribution rate constant central to peripheral1 k12 (1/h)")               # Table 4, PLA2 IV: k12 = 0.6 +/- 0.02 1/h
    lk21 <- log(0.3)         ; label("Redistribution rate constant peripheral1 to central k21 (1/h)")             # Table 4, PLA2 IV: k21 = 0.3 +/- 0.04 1/h

    # Residual error -- not reported (classical feathering analysis, n = 3).
    propSd <- fixed(0) ; label("Proportional residual error; not reported (fraction)")                            # Not reported in Yap 2014; deterministic typical-value model
  })

  model({
    cl  <- exp(lcl)
    vc  <- exp(lvc)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    kel <- cl / vc

    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # Dose in ug and vc in L yield ug/L == ng/mL (Figure 3A and Table 4 units).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
