Sturm_2020_bisphenolA_glucuronide_sheep <- function() {
  description <- paste(
    "Preclinical (sheep). Independent one-compartment toxicokinetic model for",
    "plasma bisphenol A glucuronide (BPA-GLUC) in a lactating Istrian Pramenka",
    "dairy sheep (n = 1 ewe, 59 kg) following repeated daily dietary (oral) and",
    "subcutaneous bisphenol A administration (100 ug/kg/day for 5 days each,",
    "13-day washout). Fitted separately to plasma BPA-GLUC concentrations in",
    "ADAPT II using the administered parent BPA dose (assuming complete",
    "subcutaneous reference availability; relative dietary vs subcutaneous",
    "bioavailability Fr = 115%, reflecting presystemic glucuronidation).",
    "Deterministic single-animal model (no IIV; proportional residual error",
    "magnitude not reported). Companion independent models from the same paper:",
    "Sturm_2020_bisphenolA_sheep (free BPA 2-compartment + milk transfer) and",
    "Sturm_2020_bisphenolA_total_sheep (total BPA 1-compartment).",
    sep = " "
  )
  reference <- paste(
    "Sturm S, Grabnar I, Skibin A, Pogacnik M, Cerkvenik-Flajs V.",
    "Preliminary toxicokinetic study of BPA in lactating dairy sheep after",
    "repeated dietary and subcutaneous administration. Sci Rep.",
    "2020;10:6498. doi:10.1038/s41598-020-63286-z.",
    "PMID: 32300131; PMCID: PMC7162867.",
    sep = " "
  )
  vignette <- "Sturm_2020_bisphenolA_sheep"
  units <- list(time = "h", dosing = "ug", concentration = "ug/L")
  dosing <- c("depot_oral", "depot_sc")

  compartmentData <- list(
    depot_oral = list(
      analyte = "bisphenol A",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    depot_sc = list(
      analyte = "bisphenol A",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "bisphenol A glucuronide",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales the per-kg apparent clearance (CL in L/h/kg) and central",
        "volume (Vc in L/kg) to whole-animal values so absolute parent BPA",
        "doses in ug yield plasma BPA-GLUC concentrations in ug/L (expressed as",
        "BPA equivalents from enzymatic deconjugation). The studied lactating",
        "ewe weighed 59 kg (Sturm 2020 Methods, 'Animal husbandry').",
        sep = " "
      ),
      source_name = "b. w."
    )
  )

  population <- list(
    species = "sheep (Istrian Pramenka, lactating dairy ewe)",
    n_subjects = 1L,
    n_studies = 1L,
    age_range = "6 years",
    weight_range = "59 kg",
    sex_female_pct = 100,
    disease_state = paste(
      "Healthy stabled lactating dairy ewe with one 4-week-old 12 kg female",
      "suckling lamb (clinical exam, haematology, and biochemistry normal;",
      "Supplementary Tables S1-S3)",
      sep = " "
    ),
    dose_range = paste(
      "100 ug/kg/day BPA for 5 consecutive days in Period 1 (dietary, applied",
      "onto 400 g morning pellets in ethanol), 13-day washout, then 100",
      "ug/kg/day BPA for 5 consecutive days in Period 2 (subcutaneous injection",
      "in corn oil in the shoulder area; 5900 ug/day at 59 kg)",
      sep = " "
    ),
    regions = "Slovenia (Infrastructure Centre for Sustainable Recultivation at Vremscica, University of Ljubljana)",
    n_observations = paste(
      "17 plasma samples after dietary dosing (0.08 to 164.1 h) and 16 plasma",
      "samples after subcutaneous dosing (0.17 to 167.5 h), plus baseline",
      "samples",
      sep = " "
    ),
    notes = paste(
      "Single-animal preliminary toxicokinetic study (Sturm 2020 Methods,",
      "'Animal husbandry' and 'Experimental design'). Plasma BPA-GLUC was",
      "calculated as total BPA (measured by HPLC-FLD after beta-glucuronidase",
      "/ sulfatase enzymatic conversion to free BPA) minus free BPA, so",
      "concentrations are in BPA-equivalent ug/L. Fitted in ADAPT II by",
      "maximum likelihood.",
      sep = " "
    )
  )

  ini({
    # Structural plasma TK parameters for BPA-GLUC (Sturm 2020 Table 3,
    # 'BPA-GLUC' column; simultaneous 1-compartment fit to dietary and sc data)
    lcl <- log(0.388); label("Apparent clearance per body weight (L/h/kg)") # Table 3: BPA-GLUC CL = 0.388 L/h/kg (RSE 9.9%)
    lvc <- log(2.17); label("Central volume of distribution per body weight (L/kg)") # Table 3: BPA-GLUC Vc = 2.17 L/kg (RSE 13.3%)
    lka_sc <- log(2.57); label("Subcutaneous first-order absorption/formation rate constant (1/h)") # Table 3: BPA-GLUC ka sc = 2.57 h^-1 (RSE 29.1%)
    lka_oral <- log(3.24); label("Dietary (oral) first-order absorption/formation rate constant (1/h)") # Table 3: BPA-GLUC ka po = 3.24 h^-1 (RSE 19.2%)
    lfdepot_sc <- fixed(log(1)); label("Subcutaneous reference bioavailability factor (fraction)") # Methods 'Toxicokinetic analysis': CL is apparent assuming complete bioavailability after sc administration
    lfdepot_oral <- log(1.15); label("Relative dietary vs subcutaneous bioavailability (fraction)") # Table 3: BPA-GLUC Fr = 115% (RSE 12.9%)

    # Residual error: ADAPT II proportional variance model Vi = (sigma * Yi)^2
    # (Methods 'Toxicokinetic analysis'); sigma value not reported in paper
    propSd <- fixed(0); label("Proportional residual error SD; not reported (fraction)") # Methods: proportional variance model used, magnitude unreported
  })

  model({
    # 1. Whole-animal PK parameters from per-kg Table 3 values
    cl <- exp(lcl) * WT
    vc <- exp(lvc) * WT
    ka_sc <- exp(lka_sc)
    ka_oral <- exp(lka_oral)

    # 2. Micro-constant
    kel <- cl / vc

    # 3. ODE system: route selected by dose compartment (depot_oral vs depot_sc)
    d/dt(depot_oral) <- -ka_oral * depot_oral
    d/dt(depot_sc) <- -ka_sc * depot_sc
    d/dt(central) <- ka_oral * depot_oral + ka_sc * depot_sc - kel * central

    # 4. Bioavailability
    f(depot_oral) <- exp(lfdepot_oral)
    f(depot_sc) <- exp(lfdepot_sc)

    # 5. Observation and residual error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
