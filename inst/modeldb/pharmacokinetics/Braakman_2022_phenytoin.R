Braakman_2022_phenytoin <- function() {
  description <- paste(
    "Methodology reference. Typical-value one-compartment PK model with",
    "first-order oral absorption and Michaelis-Menten elimination,",
    "parameterised as phenytoin, that Braakman, Pathmanathan and Moore 2022",
    "(a CPT: Pharmacometrics & Systems Pharmacology white paper on evaluation",
    "of quantitative systems pharmacology models) use to show that local and",
    "global sensitivity analyses can rank parameters differently (Figure 2)",
    "and that the ranking depends on the quantity of interest, Cmax or AUC",
    "(Figure 3). The four constants are illustrative values the authors",
    "assembled for the demonstration with citations to Allen 1979 and the",
    "phenytoin label; they are not estimates from any fit (the volume, 0.6",
    "L/kg for 70 kg, lies outside the 0.74-0.97 L/kg range Allen 1979",
    "reports) and all are encoded with fixed(). The demonstration dose is a",
    "single 30 mg oral dose, about one tenth of a clinical daily dose, so",
    "concentrations stay below Km. RECORD OF THE PUBLISHED DEMONSTRATION, NOT",
    "A CLINICAL PHENYTOIN MODEL: for clinical work use a fitted population",
    "model such as Yukawa_1990_phenytoin or Tanaka_2012_phenytoin.",
    "Deterministic: no between-subject variability and no residual error are",
    "reported.",
    sep = " "
  )
  reference <- paste(
    "Braakman S, Pathmanathan P, Moore H. Evaluation framework for systems",
    "models. CPT Pharmacometrics Syst Pharmacol. 2022;11(3):264-289.",
    "doi:10.1002/psp4.12755. PMID 34921743. PMCID PMC8923730.",
    "Parameter values from the Figure 2 caption; structure and units from",
    "the deposited MATLAB/SimBiology script (Supplementary Material,",
    "PSP4-11-264-s001.txt, section 1). The caption cites Allen JP, Ludden TM,",
    "Burrow SR, et al. Phenytoin cumulation kinetics. Clin Pharmacol Ther.",
    "1979;26(4):445-448 (doi:10.1002/cpt1979264445) and the 2018 Dilantin",
    "prescribing information as the sources of the illustrative values.",
    sep = " "
  )
  vignette <- "Braakman_2022_phenytoin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. depot is the SimBiology species 'Dose_Central' (an
  # amount in mg) and central the species 'Drug_Central' times the 42 L
  # compartment volume. verified = TRUE because the deposited script declares
  # both species and their units.
  compartmentData <- list(
    depot = list(
      analyte = "phenytoin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "phenytoin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "None (methodology paper; illustrative typical-value parameter set, no subjects and no fit).",
    n_subjects = 0L,
    n_studies = 0L,
    disease_state = "N/A (deterministic demonstration of local and global sensitivity analysis; no patients).",
    dose_range = "Single 30 mg oral dose, simulated for 24 h (Figure 2 caption; supplement section 1 'singlePO' dose object).",
    regions = "N/A",
    scope_note = paste(
      "Filed under inst/modeldb/pharmacokinetics/ (not specificDrugs/)",
      "because the parameter set is an illustrative demonstration, not a",
      "phenytoin population estimate, in the same way as",
      "Ibrahim_2019_oral2cmt_zeroorder_mm.R and Beal_2001_iv1cmt_bql.R. The",
      "phenytoin label is kept because the authors name it and cite",
      "phenytoin sources for the values. The paper's other example (Figure",
      "4, two intersecting straight lines used to explain identifiability)",
      "is not a pharmacological model and is not encoded.",
      sep = " "
    ),
    notes = paste(
      "Figure 2 caption: 'a one-compartment pharmacokinetic model for",
      "phenytoin was used with ka = 0.8 1/h, V central = 42 L, V max = 18.75",
      "mg/h, Km = 2.5 mg/L, and the model was simulated for 24 h after a",
      "single p.o. dose of 30 mg.' The local sensitivity analyses of Figure",
      "2a and 2b move Km to 1.25 and 5 mg/L; the Sobol analysis of Figures",
      "2c and 3 samples all four parameters uniformly between 50% and 200% of",
      "the values above.",
      sep = " "
    )
  )

  ini({
    # All four values are illustrative constants printed in the Figure 2
    # caption and set identically in supplement section 1 (sbiomodel
    # 'phenytoin'). None is an estimate and none carries an uncertainty.
    lka <- fixed(log(0.8))
    label("First-order absorption rate constant ka (1/h)") # Figure 2 caption 'ka = 0.8 1/h'; supplement 'ka_Central' Value 0.8 1/hour
    lvc <- fixed(log(42))
    label("Central volume of distribution (L)") # Figure 2 caption 'V central = 42 L'; supplement compartment 'Central' Value 42 liter
    lvmax <- fixed(log(18.75))
    label("Michaelis-Menten maximum elimination rate Vmax (mg/h)") # Figure 2 caption 'V max = 18.75 mg/h'; supplement 'Vm_Central' Value 18.75 milligram/hour
    lkm <- fixed(log(2.5))
    label("Michaelis-Menten constant Km (mg/L)") # Figure 2 caption 'K m = 2.5 mg/L'; supplement 'Km_Central' Value 2.5 milligram/liter

    # The paper reports no residual error; a zero additive SD keeps the
    # observation statement valid without inventing a magnitude.
    addSd <- fixed(0)
    label("Additive residual SD; not reported by the source (mg/L)")
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    vmax <- exp(lvmax)
    km <- exp(lkm)

    Cc <- central / vc

    # Supplement section 1: reaction 'Dose_Central -> Drug_Central' with a
    # MassAction law on ka_Central, and reaction 'Drug_Central -> null' with
    # a Henri-Michaelis-Menten law on Vm_Central and Km_Central. With
    # SimBiology's dimensional analysis on, both fluxes are amounts per hour,
    # so Vmax acts on the central concentration and returns mg/h. There is no
    # linear clearance, so no cl / vc pair exists for rxode2 to auto-solve.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - vmax * Cc / (km + Cc)

    Cc ~ add(addSd)
  })
}
