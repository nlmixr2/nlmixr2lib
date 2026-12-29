Yap_2014_najaSumatranaVenom_rabbit <- function() {
  description <- paste(
    "Preclinical (rabbit, New Zealand white).",
    "Two-compartment linear pharmacokinetic model for whole Naja sumatrana",
    "(equatorial spitting cobra) venom antigens after a single 0.1 mg/kg",
    "(200 ug in a ~2 kg rabbit) intravenous bolus into the marginal ear vein",
    "(Yap 2014, Table 1).",
    "Parameters are the means of individual two-compartment fits determined",
    "by the method of feathering (n = 3 rabbits): systemic clearance CL,",
    "central volume Vc, and intercompartmental transfer rate constants k12",
    "and k21. Amounts are in ug and volumes in L so central/vc lands directly",
    "in ug/L == ng/mL, the serum double-sandwich ELISA assay unit.",
    "No interindividual variability or residual-error model is reported;",
    "intramuscular administration (0.5 mg/kg, bioavailability 41.9%) was",
    "analysed without an absorption rate constant and is not included.",
    "Companion models from the same study:",
    "Yap_2014_najaSumatranaPLA2_rabbit,",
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
      analyte = "Naja sumatrana whole venom antigens",
      units = "ug",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "Naja sumatrana whole venom antigens",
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
    disease_state = "Healthy (experimentally envenomed with sub-lethal venom dose)",
    dose_range = "Single 0.1 mg/kg IV bolus (200 ug for a 2 kg rabbit) into the marginal ear vein; separate group received 0.5 mg/kg IM into the quadriceps",
    regions = "Malaysia (University of Malaya, Kuala Lumpur; pooled venom from three adult Naja sumatrana captured in Negeri Sembilan)",
    notes = paste(
      "Yap 2014 Methods and Table 1: n = 3 New Zealand white rabbits (~2 kg)",
      "per route; serial central-ear-artery blood sampling at pre-dose, 5 min,",
      "10 min, 30 min, 1, 2, 3, 6 and 24 h; serum venom antigen measured by",
      "double-sandwich ELISA (ng/mL). Sex and age not reported. IV LD50 =",
      "0.5 ug/g, IM LD50 = 0.8 ug/g. IM arm (0.5 mg/kg, n = 3) had F_im =",
      "41.9 +/- 0.2%, Cmax = 391.7 +/- 48.5 ng/mL at Tmax = 1 h,",
      "T1/2beta = 12.5 +/- 0.9 h, and AUC0-inf = 4617.8 +/- 583.8 ng*h/mL",
      "(dose-normalized to 0.1 mg/kg: 923.6 +/- 116.8 ng*h/mL), with",
      "indistinguishable absorption and distribution phases and no fitted ka.",
      sep = " "
    )
  )

  ini({
    # Structural parameters -- Yap 2014 Table 1, Intravenous (i.v.) column.
    # Means of n = 3 individual two-compartment fits by the method of
    # feathering; no population mixed-effects IIV is reported.
    lcl  <- log(91.3 / 1000) ; label("Systemic clearance of whole Naja sumatrana venom (L/h)")                    # Table 1, IV: CL = 91.3 +/- 7.8 mL/h = 0.0913 L/h
    lvc  <- log(1.0)         ; label("Central volume of distribution of whole Naja sumatrana venom (L)")          # Table 1, IV: Vc = 1.0 +/- 0.1 L
    lk12 <- log(0.4)         ; label("Distribution rate constant central to peripheral1 k12 (1/h)")               # Table 1, IV: k12 = 0.4 +/- 0.2 1/h
    lk21 <- log(0.5)         ; label("Redistribution rate constant peripheral1 to central k21 (1/h)")             # Table 1, IV: k21 = 0.5 +/- 0.2 1/h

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

    # Dose in ug and vc in L yield ug/L == ng/mL (Figure 1 and Table 1 units).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
