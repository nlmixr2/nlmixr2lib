Betts_2020_trastuzumabEmtansine_human_tmdd <- function() {
  description <- paste(
    "Mechanistic target-mediated drug disposition (TMDD) model for",
    "trastuzumab emtansine (T-DM1) in patients with HER2-positive metastatic",
    "breast cancer (Betts 2020). A two-compartment linear PK model with",
    "per-kg parameters is extended with binding of the ADC to soluble shed",
    "HER2 extracellular domain (ECD) in serum: zero-order shedding and",
    "first-order degradation of HER2 ECD, reversible ADC-ECD binding (kon and",
    "KD fixed from the literature) and first-order elimination of the ADC-ECD",
    "complex. Shed ECD acts as a sink that makes T-DM1 clearance non-linear",
    "at clinical doses. The shedding rate is the degradation rate constant",
    "times the baseline ECD concentration, taken from the HER2_ECD covariate",
    "(the authors varied it between 16 and 28 ng/mL across dose levels and",
    "used 20 ng/mL as the reference). Cc is the free ADC concentration.",
    "Fitted to the mean single-dose phase 1 data of Girish 2012 (0.3-4.8",
    "mg/kg every 3 weeks); typical-value model with no reported",
    "variability."
  )
  reference <- paste(
    "Betts A, Clark T, Jasper P, Tolsma J, van der Graaf PH, Graziani EI,",
    "Rosfjord E, Sung M, Ma D, Barletta F. Use of translational modeling and",
    "simulation for quantitative comparison of PF-06804103, a new generation",
    "HER2 ADC, with Trastuzumab-DM1. J Pharmacokinet Pharmacodyn.",
    "2020;47(5):513-526. doi:10.1007/s10928-020-09702-3. Parameters from",
    "Table 4 (T-DM1 column) and Methods 'Clinical PK predictions'; equations",
    "8-11. Clinical data from Girish S, et al. Cancer Chemother Pharmacol.",
    "2012;69(5):1229-1240. doi:10.1007/s00280-011-1817-3. kon and KD from",
    "Bostrom J, et al. PLoS ONE. 2011;6(4):e17887.",
    "doi:10.1371/journal.pone.0017887.",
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
        "authors used 20 ng/mL as the reference and varied it between 16 and",
        "28 ng/mL by dose level when fitting the phase 1 data; the",
        "per-dose-level values are not reported."
      ),
      source_name = "HER2 ECD"
    )
  )

  compartmentData <- list(
    central = list(analyte = "trastuzumab emtansine (free ADC)", units = "mg/kg", specimen = "serum", verified = TRUE),
    peripheral1 = list(
      analyte = "trastuzumab emtansine (free ADC)",
      units = "mg/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    target = list(analyte = "free shed HER2 extracellular domain", units = "nM", specimen = "serum", verified = TRUE),
    complex = list(
      analyte = "trastuzumab emtansine bound to HER2 extracellular domain",
      units = "nM",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "HER2-positive metastatic breast cancer (phase 1 dose escalation of T-DM1)",
    dose_range = "0.3, 0.6, 1.2, 2.4, 3.6 and 4.8 mg/kg IV every 3 weeks (single-dose profiles fitted)",
    regions = "not reported",
    notes = paste(
      "The model was fitted to mean single-dose T-DM1 concentrations from",
      "the phase 1 study reported by Girish 2012 (Betts 2020 Figure 4a);",
      "Betts 2020 does not state the number of patients. Serum HER2 ECD",
      "was set between 16 and 28 ng/mL by dose level (above the 15 ng/mL",
      "upper normal limit in healthy females and above the median in",
      "metastatic breast cancer)."
    )
  )

  ini({
    lvc <- log(37); label("Central volume of distribution Vc (mL/kg)") # Table 4, T-DM1: Vc = 37 mL/kg
    lcl <- log(7.2); label("Linear (catabolic) clearance CL (mL/day/kg)") # Table 4, T-DM1: CL = 7.2 mL/day/kg
    lvp <- log(30); label("Peripheral volume of distribution Vp (mL/kg)") # Table 4, T-DM1: Vp = 30 mL/kg
    lq <- log(12); label("Intercompartmental clearance Q (mL/day/kg)") # Table 4, T-DM1: Q = 12 mL/day/kg

    lkon <- fixed(log(61.3)); label("Association rate constant of ADC and HER2 ECD kon (1/(nM*day))") # Methods: kon fixed at 61.3 nM-1 day-1 (Bostrom 2011)
    lkd <- fixed(log(0.1)); label("Equilibrium dissociation constant of ADC and HER2 ECD KD (nM)") # Table 4: KD = 0.1 nM; Methods: fixed (Bostrom 2011)
    lkdeg <- log(33.3); label("First-order degradation rate constant of HER2 ECD kdeg (1/day)") # Table 4: kdeg HER2-ECD = 33.3 1/day
    lkint <- log(32.6); label("First-order elimination rate constant of the ADC-HER2 ECD complex kel,ADC-ECD (1/day)") # Table 4: kel ADC-ECD complex = 32.6 1/day

    mw <- fixed(150000); label("Molecular weight of the ADC (g/mol)") # Methods: MW of the drug 150 kDa
    mw_target <- fixed(100000); label("Molecular weight of HER2 ECD (g/mol)") # Table 4 footnote c: MW of HER2 ECD 100 kDa

    # The fit was to mean data and no residual error is reported.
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
