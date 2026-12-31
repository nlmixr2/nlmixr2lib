Sturm_2020_bisphenolA_sheep <- function() {
  description <- paste(
    "Preclinical (sheep). Two-compartment toxicokinetic model for free",
    "(unconjugated) bisphenol A (BPA) in a lactating Istrian Pramenka dairy",
    "sheep (n = 1 ewe, 59 kg) following repeated daily dietary (oral) and",
    "subcutaneous administration (100 ug/kg/day for 5 days each, 13-day",
    "washout), coupled to unidirectional first-order mammary transfer into milk",
    "for free BPA and locally conjugated BPA-glucuronide (BPA-GLUC). Fitted in",
    "ADAPT II with complete subcutaneous bioavailability assumed as reference",
    "and dietary relative bioavailability estimated (Fr = 4.52%). Deterministic",
    "single-animal model (no IIV; proportional residual error magnitude not",
    "reported). Companion independent plasma models from the same paper:",
    "Sturm_2020_bisphenolA_glucuronide_sheep (plasma BPA-GLUC, 1-compartment)",
    "and Sturm_2020_bisphenolA_total_sheep (plasma total BPA, 1-compartment).",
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
      analyte = "bisphenol A",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "bisphenol A",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    milk = list(
      analyte = "bisphenol A",
      units = "ug",
      specimen = "milk",
      verified = TRUE
    ),
    milk_gluc = list(
      analyte = "bisphenol A glucuronide",
      units = "ug",
      specimen = "milk",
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
        "Scales the per-kg plasma clearances (CL, Q in L/h/kg) and volumes",
        "(Vc, Vp in L/kg) to whole-animal values so absolute doses in ug yield",
        "plasma concentrations in ug/L and milk amounts in ug. The studied",
        "lactating ewe weighed 59 kg (Sturm 2020 Methods, 'Animal husbandry').",
        "The mammary transfer clearances (cl_milk, cl_milk_gluc) were reported",
        "as whole-animal values in L/h for this 59 kg ewe and are not",
        "weight-scaled.",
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
      "samples and 6-h milk collections used for mammary transfer estimation",
      sep = " "
    ),
    notes = paste(
      "Single-animal preliminary toxicokinetic study (Sturm 2020 Methods,",
      "'Animal husbandry' and 'Experimental design'). Plasma free BPA and total",
      "BPA (after beta-glucuronidase/sulfatase deconjugation) were quantified by",
      "HPLC-FLD (LOD 0.05 ug/L free, 0.4 ug/L total in plasma; 0.1 ug/L free,",
      "0.2 ug/L total in milk). Average milk yield assumed to be 1 L/day",
      "(0.25 L over 6 h). Fitted in ADAPT II by maximum likelihood.",
      sep = " "
    )
  )

  ini({
    # Structural plasma TK parameters for free BPA (Sturm 2020 Table 3,
    # 'Free BPA' column; simultaneous fit to repeated dietary and sc data)
    lcl <- log(3.12); label("Apparent clearance per body weight (L/h/kg)") # Table 3: Free BPA CL = 3.12 L/h/kg (RSE 7.2%)
    lvc <- log(2.45); label("Central volume of distribution per body weight (L/kg)") # Table 3: Free BPA Vc = 2.45 L/kg (RSE 23.4%)
    lq <- log(0.425); label("Intercompartmental clearance per body weight (L/h/kg)") # Table 3: Free BPA Q = 0.425 L/h/kg (RSE 39.4%)
    lvp <- log(5.75); label("Peripheral volume of distribution per body weight (L/kg)") # Table 3: Free BPA Vp = 5.75 L/kg (RSE 27.4%)
    lka_sc <- log(0.455); label("Subcutaneous first-order absorption rate constant (1/h)") # Table 3: Free BPA ka sc = 0.455 h^-1 (RSE 16.1%)
    lka_oral <- log(6.39); label("Dietary (oral) first-order absorption rate constant (1/h)") # Table 3: Free BPA ka po = 6.39 h^-1 (RSE 67.1%)
    lfdepot_sc <- fixed(log(1)); label("Subcutaneous bioavailability; assumed complete reference route (fraction)") # Methods 'Toxicokinetic analysis': CL is apparent assuming complete bioavailability after sc administration
    lfdepot_oral <- log(0.0452); label("Relative dietary vs subcutaneous bioavailability (fraction)") # Table 3: Free BPA Fr = 4.52% (RSE 29.9%)

    # Mammary transfer clearances driven by plasma free BPA concentration
    # (Sturm 2020 Methods 'Toxicokinetic analysis': dAm/dt = km * Cp(t);
    # Results 'Estimation of the free BPA, BPA-GLUC and total BPA elimination
    # into the milk': winning AIC hypothesis that only free BPA crosses into
    # the mammary gland and is partly conjugated to BPA-GLUC there).
    # Note: the authors also fitted total BPA in milk separately (km = 0.02669
    # L/h, RSE 2.4%); the sum cl_milk + cl_milk_gluc = 0.02671 L/h matches it
    # to 0.07%.
    lcl_milk <- log(0.00832); label("Plasma-to-milk transfer clearance for free BPA (L/h)") # Results: km for free BPA = 0.00832 L/h (RSE 0.1%)
    lcl_milk_gluc <- log(0.01839); label("Plasma free BPA to milk BPA-GLUC transfer clearance (L/h)") # Results: km for BPA-GLUC = 0.01839 L/h (RSE 3.6%), driven by plasma free BPA

    # Residual error: ADAPT II proportional variance model Vi = (sigma * Yi)^2
    # (Methods 'Toxicokinetic analysis'); sigma value not reported in paper
    propSd <- fixed(0); label("Proportional residual error SD; not reported (fraction)") # Methods: proportional variance model used, magnitude unreported
  })

  model({
    # 1. Whole-animal PK parameters from per-kg Table 3 values
    cl <- exp(lcl) * WT
    vc <- exp(lvc) * WT
    q <- exp(lq) * WT
    vp <- exp(lvp) * WT
    ka_sc <- exp(lka_sc)
    ka_oral <- exp(lka_oral)
    cl_milk <- exp(lcl_milk)
    cl_milk_gluc <- exp(lcl_milk_gluc)

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. ODE system: route selected by dose compartment (depot_oral vs depot_sc).
    # Milk compartments integrate unidirectional first-order transfer driven by
    # plasma free BPA concentration (dAm/dt = km * Cp(t)); plasma parameters
    # were held at their plasma-only estimates during milk fitting (milk
    # elimination is <0.02% of total CL and is part of apparent CL).
    d/dt(depot_oral) <- -ka_oral * depot_oral
    d/dt(depot_sc) <- -ka_sc * depot_sc
    d/dt(central) <- ka_oral * depot_oral + ka_sc * depot_sc - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    Cc <- central / vc
    d/dt(milk) <- cl_milk * Cc
    d/dt(milk_gluc) <- cl_milk_gluc * Cc

    # 4. Bioavailability
    f(depot_oral) <- exp(lfdepot_oral)
    f(depot_sc) <- exp(lfdepot_sc)

    # 5. Derived cumulative total BPA excreted in milk (ug) and observation
    Amilk_total <- milk + milk_gluc
    Cc ~ prop(propSd)
  })
}
