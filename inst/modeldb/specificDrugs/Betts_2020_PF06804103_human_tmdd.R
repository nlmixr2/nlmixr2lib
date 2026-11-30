Betts_2020_PF06804103_human_tmdd <- function() {
  description <- paste(
    "Predicted (first-in-human projection) mechanistic target-mediated drug",
    "disposition (TMDD) model for the site-specific anti-HER2 antibody-drug",
    "conjugate PF-06804103 in patients with HER2-positive cancer (Betts",
    "2020). The structure is the T-DM1 TMDD model",
    "(Betts_2020_trastuzumabEmtansine_human_tmdd): a two-compartment linear",
    "PK model with per-kg parameters plus binding of the ADC to soluble shed",
    "HER2 extracellular domain (ECD), zero-order ECD shedding, first-order ECD",
    "degradation and first-order elimination of the ADC-ECD complex. The",
    "linear PK parameters were scaled from the cynomolgus monkey population",
    "PK (Betts_2020_PF06804103_cyno) with exponents of 1 on volumes and 0.9",
    "on clearances; the HER2 shedding, degradation, binding and complex",
    "elimination parameters are those of the T-DM1 model. The shedding rate",
    "is the degradation rate constant times the baseline ECD concentration",
    "from the HER2_ECD covariate (20 ng/mL reference; 2 and 750 ng/mL",
    "simulated as the low and high extremes). Cc is the free ADC",
    "concentration. Typical-value prediction with no variability."
  )
  reference <- paste(
    "Betts A, Clark T, Jasper P, Tolsma J, van der Graaf PH, Graziani EI,",
    "Rosfjord E, Sung M, Ma D, Barletta F. Use of translational modeling and",
    "simulation for quantitative comparison of PF-06804103, a new generation",
    "HER2 ADC, with Trastuzumab-DM1. J Pharmacokinet Pharmacodyn.",
    "2020;47(5):513-526. doi:10.1007/s10928-020-09702-3. Parameters from",
    "Table 4 (predicted PF-06804103 column, with the binding and HER2 ECD",
    "parameters carried from the T-DM1 column) and Methods 'Clinical PK",
    "predictions'; equations 8-11.",
    sep = " "
  )
  vignette <- "Betts_2020_her2_adc_translation"
  units <- list(time = "day", dosing = "mg/kg", concentration = "ug/mL")

  covariateData <- list(
    HER2_ECD = list(
      description = "Baseline serum concentration of shed HER2 extracellular domain",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Sets the initial HER2 ECD concentration and, through kshed = kdeg x",
        "ECD(t = 0) (Table 4 footnote b), the shedding rate. Converted to nM",
        "with the 100 kDa ECD molecular weight (Table 4 footnote c). The",
        "prediction uses 20 ng/mL (Table 4); 2 ng/mL (healthy females) and",
        "750 ng/mL (metastatic breast cancer) bracket the reported range",
        "(Figure 4c)."
      ),
      source_name = "HER2 ECD"
    )
  )

  compartmentData <- list(
    central = list(analyte = "PF-06804103 (free ADC)", units = "mg/kg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "PF-06804103 (free ADC)", units = "mg/kg", specimen = "tissue", verified = TRUE),
    target = list(analyte = "free shed HER2 extracellular domain", units = "nM", specimen = "serum", verified = TRUE),
    complex = list(
      analyte = "PF-06804103 bound to HER2 extracellular domain",
      units = "nM",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human (predicted from cynomolgus monkey)",
    n_subjects = NA_integer_,
    n_studies = 0L,
    disease_state = "HER2-positive cancer (projected; metastatic breast cancer HER2 ECD levels)",
    dose_range = "0.15-3 mg/kg 1-h IV infusion every 3 weeks for 4 doses (simulated)",
    regions = "not applicable",
    notes = paste(
      "A pre-clinical projection: no PF-06804103 human data were fitted.",
      "Linear PK scaled from cynomolgus monkey; HER2 ECD system parameters",
      "from the T-DM1 fit to phase 1 data. The predictions assume a free-drug",
      "assay; a total-drug assay would give linear PK like the 3 mg/kg",
      "profile."
    )
  )

  ini({
    # Linear PK scaled from cynomolgus monkey (Table 1) with exponents 1
    # (volumes) and 0.9 (clearances); not estimated, so held fixed.
    lvc <- fixed(log(38.1)); label("Central volume of distribution Vc (mL/kg)") # Table 4, predicted PF-06804103: Vc = 38.1 mL/kg
    lcl <- fixed(log(5.52)); label("Linear (catabolic) clearance CL (mL/day/kg)") # Table 4, predicted PF-06804103: CL = 5.52 mL/day/kg
    lvp <- fixed(log(20.2)); label("Peripheral volume of distribution Vp (mL/kg)") # Table 4, predicted PF-06804103: Vp = 20.2 mL/kg
    lq <- fixed(log(14.9)); label("Intercompartmental clearance Q (mL/day/kg)") # Table 4, predicted PF-06804103: Q = 14.9 mL/day/kg

    # Binding and HER2 ECD parameters carried from the T-DM1 fit (Table 4,
    # T-DM1 column; Results: 'all other parameters were estimated in the
    # T-DM1 model'). The PF-06804103 KD cell of Table 4 is blank; the T-DM1
    # value reproduces the clearances reported in Results (see the vignette).
    lkon <- fixed(log(61.3)); label("Association rate constant of ADC and HER2 ECD kon (1/(nM*day))") # Methods: kon = 61.3 nM-1 day-1
    lkd <- fixed(log(0.1)); label("Equilibrium dissociation constant of ADC and HER2 ECD KD (nM)") # Table 4, T-DM1 column: KD = 0.1 nM
    lkdeg <- fixed(log(33.3)); label("First-order degradation rate constant of HER2 ECD kdeg (1/day)") # Table 4, T-DM1 column: kdeg HER2-ECD = 33.3 1/day
    lkint <- fixed(log(32.6)); label("First-order elimination rate constant of the ADC-HER2 ECD complex kel,ADC-ECD (1/day)") # Table 4, T-DM1 column: kel ADC-ECD complex = 32.6 1/day

    mw <- fixed(150000); label("Molecular weight of the ADC (g/mol)") # Methods: MW of the drug 150 kDa
    mw_target <- fixed(100000); label("Molecular weight of HER2 ECD (g/mol)") # Table 4 footnote c: MW of HER2 ECD 100 kDa

    # A prediction with no fitted residual error.
    propSd <- fixed(0); label("Proportional residual error (fraction; not reported in the source)")
  })
  model({
    vc <- exp(lvc)
    cl <- exp(lcl)
    vp <- exp(lvp)
    q <- exp(lq)
    kon <- exp(lkon)
    kd <- exp(lkd)
    koff <- kon * kd # Table 4 footnote a: KD = koff/kon
    kdeg <- exp(lkdeg)
    kint <- exp(lkint)

    # HER2 ECD ng/mL -> nM with the 100 kDa ECD molecular weight.
    target0 <- HER2_ECD * 1000 / mw_target
    # Table 4 footnote b: kshed = kdeg x ECD(t = 0) (nM/day).
    ksyn <- kdeg * target0

    # Free ADC in nM: mg/kg / (mL/kg) = g/L; / (g/mol) x 1e9 = nM.
    conc_nm <- central / vc / mw * 1e9
    binding <- kon * conc_nm * target - koff * complex

    # Equations 8-9 written for amounts (mg/kg); the binding flux (nM/day)
    # is converted to mg/kg/day with Vc and the ADC molecular weight.
    d/dt(central) <- -cl / vc * central - q / vc * central + q / vp * peripheral1 - binding * vc * mw / 1e9
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    # Equations 10-11 (nM).
    d/dt(target) <- ksyn - kdeg * target - binding
    d/dt(complex) <- binding - kint * complex

    target(0) <- target0

    # Free ADC concentration (ug/mL).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
