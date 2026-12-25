Eales_2021_meropenem_ceftazidime_ceftriaxone_hfim <- function() {
  description <- "In vitro (hollow-fiber infection model, drug only). Mass-balance model of the parallel-design hollow-fiber setup that simulates three antibiotics with distinct half-lives concurrently: meropenem (target half-life 1 h), ceftazidime (2.5 h) and ceftriaxone (8 h) share one isovolumetric central compartment, which is emptied at the summed flow of three diluent lines. Each line passes through a drug-specific supplemental reservoir that is dosed alongside the central compartment, so every drug declines mono-exponentially in the central compartment at the rate set by its own reservoir volume. All volumes, flows and doses are the experimental design values; no parameter was estimated."
  reference <- "Eales BM, Hudson CS, Kesisoglou I, Wang W, Nikolaou M, Tam VH. Experimental Validation of a Mathematical Framework to Simulate Antibiotics with Distinct Half-Lives Concurrently in an In Vitro Model. Antibiotics (Basel). 2021;10(10):1256. doi:10.3390/antibiotics10101256. Structure and design values: Figure 4 (schematic and legend). Target pharmacokinetics: Table 1. Dosing schedule: Section 4.2. Design framework: Kesisoglou I et al. Comput Chem Eng. 2021;155:107540 (doi:10.1016/j.compchemeng.2021.107540)."
  vignette <- "Eales_2021_meropenem_ceftazidime_ceftriaxone_hfim"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c(
    "central_mer",
    "central_caz",
    "central_cro",
    "supp_mer",
    "supp_caz",
    "supp_cro"
  )

  # The three drugs are co-administered antibiotics, not metabolites of one
  # another. The supplemental reservoirs are pieces of laboratory apparatus
  # with no counterpart among the canonical compartments. Same declaration
  # style as the multi-drug hollow-fiber and combination-antibiotic models
  # Kroemer_2024_ceftazidime_avibactam_fosfomycin_hfim and
  # Zazo_2024_ceftazidime_avibactam_icu.
  paper_specific_compartments <- c(
    "central_mer",
    "central_caz",
    "central_cro",
    "supp_mer",
    "supp_caz",
    "supp_cro"
  )
  paper_specific_parameters <- c(
    "lvsupp_caz",
    "lvsupp_cro",
    "lvsupp_mer"
  )

  compartmentData <- list(
    central_mer = list(analyte = "meropenem", units = "mg", specimen = "culture medium", verified = TRUE),
    central_caz = list(analyte = "ceftazidime", units = "mg", specimen = "culture medium", verified = TRUE),
    central_cro = list(analyte = "ceftriaxone", units = "mg", specimen = "culture medium", verified = TRUE),
    supp_mer = list(analyte = "meropenem", units = "mg", specimen = "culture medium", verified = TRUE),
    supp_caz = list(analyte = "ceftazidime", units = "mg", specimen = "culture medium", verified = TRUE),
    supp_cro = list(analyte = "ceftriaxone", units = "mg", specimen = "culture medium", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (hollow-fiber infection model, drug only)",
    n_subjects = 2L,
    n_studies = 1L,
    model_system = "Hollow-fiber infection model in the parallel design (Figure 4): a 180 mL central compartment (including the connecting tubing and the hollow-fiber cartridge) and three supplemental reservoirs (meropenem 60.6 mL, ceftazidime 151.5 mL, ceftriaxone 484.7 mL). Diluent enters each reservoir at 0.7 mL/min and the same flow passes on to the central compartment, from which 2.1 mL/min of drug-containing fluid is removed so the system stays isovolumetric. No bacteria were inoculated; the experiment validates the pharmacokinetic simulation only.",
    dose_range = "Meropenem 21.6 mg (central) + 0.214 mg (reservoir) and ceftazidime 21.6 mg (central) + 32.934 mg (reservoir) every 8 h; ceftriaxone 5.4 mg (central) + 38.227 mg (reservoir) once. Every dose infused over 30 min. Designed to mimic unbound exposures after 2 g doses in humans (Table 1).",
    disease_state = "not applicable (drug-only in vitro pharmacokinetic simulation)",
    notes = paste(
      "The experiment was run once and repeated once on a different day; duplicate 500 uL samples were drawn from the circulatory loop at 1, 2, 4, 6, 8 (pre-dose), 9, 16 (pre-dose), 17, 18, 20, 22 and 24 h and assayed by LC-MS/MS.",
      "The authors fitted a one-compartment model with zero-order input to each drug in ADAPT 5 and report only the best-fit half-lives (meropenem 1.1 h, ceftazidime 2.6 h, ceftriaxone 9.4 h; Figure 3) and the AUC24 (674.8, 1125.0 and 347.2 mg*h/L); those fits are comparison targets in the vignette, not part of this model.",
      "This model is the design itself: the concentrations it predicts are the profiles the setup is built to produce."
    )
  )

  ini({
    lvc <- fixed(log(0.180)); label("Central compartment volume, shared by the three drugs (L)") # Figure 4 legend: Vcentral = 180 mL, includes connecting tubings and the hollow fiber cartridge

    lq_mer <- fixed(log(0.042)); label("Diluent flow through the meropenem reservoir into the central compartment (L/h)") # Figure 4 legend: CLMEM = 0.7 mL/min = 0.042 L/h
    lq_caz <- fixed(log(0.042)); label("Diluent flow through the ceftazidime reservoir into the central compartment (L/h)") # Figure 4 legend: CLCAZ = 0.7 mL/min = 0.042 L/h
    lq_cro <- fixed(log(0.042)); label("Diluent flow through the ceftriaxone reservoir into the central compartment (L/h)") # Figure 4 legend: CLCRO = 0.7 mL/min = 0.042 L/h

    lvsupp_mer <- fixed(log(0.0606)); label("Meropenem supplemental reservoir volume (L)") # Figure 4 legend: Vsupp MEM = 60.6 mL
    lvsupp_caz <- fixed(log(0.1515)); label("Ceftazidime supplemental reservoir volume (L)") # Figure 4 legend: Vsupp CAZ = 151.5 mL
    lvsupp_cro <- fixed(log(0.4847)); label("Ceftriaxone supplemental reservoir volume (L)") # Figure 4 legend: Vsupp CRO = 484.7 mL
  })
  model({
    vc <- exp(lvc)
    q_mer <- exp(lq_mer)
    q_caz <- exp(lq_caz)
    q_cro <- exp(lq_cro)
    vsupp_mer <- exp(lvsupp_mer)
    vsupp_caz <- exp(lvsupp_caz)
    vsupp_cro <- exp(lvsupp_cro)

    # Figure 4: the central compartment is emptied at CLMEM + CLCAZ + CLCRO,
    # and every drug in it leaves with that combined flow.
    q_total <- q_mer + q_caz + q_cro

    # Each reservoir holds one drug, receives drug-free diluent and drains
    # into the central compartment at its own line's flow.
    d/dt(supp_mer) <- -q_mer / vsupp_mer * supp_mer
    d/dt(supp_caz) <- -q_caz / vsupp_caz * supp_caz
    d/dt(supp_cro) <- -q_cro / vsupp_cro * supp_cro

    d/dt(central_mer) <- q_mer / vsupp_mer * supp_mer - q_total / vc * central_mer
    d/dt(central_caz) <- q_caz / vsupp_caz * supp_caz - q_total / vc * central_caz
    d/dt(central_cro) <- q_cro / vsupp_cro * supp_cro - q_total / vc * central_cro

    Cc_mer <- central_mer / vc
    Cc_caz <- central_caz / vc
    Cc_cro <- central_cro / vc
  })
}
