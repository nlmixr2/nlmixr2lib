Mawby_2016_posaconazole_oral_cat <- function() {
  description <- paste(
    "Preclinical (cat).",
    "One-compartment pharmacokinetic model with first-order absorption for",
    "posaconazole oral suspension (40 mg/mL) in healthy adult research cats",
    "given a single 15 mg/kg dose immediately after a small meal (Mawby",
    "2016). The authors fitted each of the six cats separately in Phoenix",
    "WinNonlin (weights 1/Yhat^2) and published only the mean and SD of the",
    "individual estimates (Table 1). Parameters are apparent (relative to",
    "the absolute oral bioavailability, mean 15.9%): the absorption rate",
    "constant is the Table 1 mean k01, the elimination rate constant is",
    "taken from the mean elimination half-life, and the apparent clearance",
    "CL/F and volume V/F follow from the mean AUC. Volumes and clearances are",
    "per kg body weight, so the dose is given in mg/kg and central/vc is",
    "mg/L (ug/mL). No between-animal variability or residual-error magnitude",
    "was estimated by the two-stage analysis, so none is carried and the",
    "proportional residual SD is fixed at zero. The intravenous arm of the",
    "same study is packaged separately as Mawby_2016_posaconazole_iv_cat.",
    sep = " "
  )
  reference <- paste(
    "Mawby DI, Whittemore JC, Fowler LE, Papich MG.",
    "Posaconazole pharmacokinetics in healthy cats after oral and",
    "intravenous administration.",
    "J Vet Intern Med. 2016;30(5):1703-1707.",
    "doi:10.1111/jvim.14523.",
    sep = " "
  )
  vignette <- "Mawby_2016_posaconazole_cat"

  # Dose in mg/kg and apparent volume in L/kg give central/vc in mg/L,
  # numerically the ug/mL of the HPLC assay, of Table 1 and of Figure 1.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(
      analyte = "posaconazole",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "posaconazole",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "cat (healthy adult research cats; Felis catus)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "7-10 years",
    age_mean = "8.6 years",
    weight_range = "3.3-6.5 kg",
    weight_mean = "4.7 kg",
    sex_female_pct = 33.3,
    disease_state = "Healthy (physical examination, CBC and serum biochemistry before the study)",
    dose_range = paste(
      "Posaconazole oral suspension (40 mg/mL) 15 mg/kg single dose by",
      "syringe immediately after about 30 mL of canned food, following a",
      "12-hour fast; food reintroduced 4 h after dosing",
      sep = " "
    ),
    regions = "USA (University of Tennessee)",
    notes = paste(
      "Six cats: 4 castrated males and 2 spayed females (Methods 'Study",
      "Population'). A two-cat pilot at 6 mg/kg PO set the 15 mg/kg dose;",
      "the pilot data were not modelled. Plasma was sampled at 0, 0.5, 1, 2,",
      "4, 8, 10, 12, 16, 24, 32, 48 and 72 h; posaconazole was assayed by",
      "HPLC (LOQ 0.05 ug/mL). Jugular or femoral catheters were placed under",
      "dexmedetomidine, ketamine and butorphanol sedation 12-18 h before",
      "dosing.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Table 1, 'Oral pharmacokinetic values for posaconazole in cats (n = 6)
    # after a dose of 15 mg/kg'. Each row is the arithmetic mean of six
    # individual Phoenix fits of C = k01*F*D / (V*(k01 - k10)) * (exp(-k10 t)
    # - exp(-k01 t)) (Methods 'Pharmacokinetic Analysis'). Table 1 prints no
    # volume; for this model AUC = F*D / (V*k10) exactly, so the apparent
    # parameters follow from the mean AUC and the elimination rate constant.
    #
    # The elimination rate constant is taken from the mean 'k 10 T 1/2'
    # (38.07 h) rather than the mean 'k 10' row, which is printed to one
    # significant figure (0.02 1/h). The absorption rate constant is the mean
    # 'k 01' row (0.15 1/h) rather than ln(2) / mean 'k 01 T 1/2' (7.30 h ->
    # 0.095 1/h). Of the four combinations compared in the vignette this one
    # reproduces the Figure 1 mean oral profile best (median difference +1%,
    # against -10% to -12% for the two ka = 0.095 sets) and gives Cmax
    # 1.22 ug/mL against the printed mean 1.19 ug/mL.
    # ------------------------------------------------------------------------
    lka <- log(0.15)
    label("First-order absorption rate constant k01 (1/h)")
    # Table 1, row 'k 01' = 0.15 1/h (SD 0.13, CV 83.09%)

    lcl <- log(15 / 90.05)
    label("Apparent clearance CL/F (L/h/kg)")
    # Derived: 15 mg/kg dose / Table 1 'AUC' 90.05 h*ug/mL (SD 36.64) = 0.1666 L/h/kg

    lvc <- log(15 / (90.05 * log(2) / 38.07))
    label("Apparent volume of distribution V/F (L/kg)")
    # Derived: CL/F / (ln 2 / Table 1 'k 10 T 1/2' 38.07 h (SD 15.02)) = 9.149 L/kg

    # ------------------------------------------------------------------------
    # Residual error. Methods 'Pharmacokinetic Analysis': values were weighted
    # by 1/y^2 with y the predicted concentration, i.e. a proportional error
    # structure for each individual least-squares fit. No residual variance
    # was reported, so the proportional SD is fixed at 0.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg/kg over L/kg gives mg/L == ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
