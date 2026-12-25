Kantae_2016_paracetamol_zebrafish <- function() {
  description <- paste(
    "Preclinical (zebrafish larvae). One-compartment population PK model for",
    "paracetamol (acetaminophen) in 3 days post-fertilization (dpf) zebrafish",
    "(Danio rerio) larvae exposed to a 1 mM paracetamol bath (Kantae 2016).",
    "Uptake from the incubation medium is parameterized as a zero-order input",
    "rate into the central (whole-larva) compartment (rate(central) = 0.289 pmol/min),",
    "with linear first-order elimination (CL = 0.017 fraction of larval volume/min,",
    "volume fixed to 1 larva; measured average larval volume 0.290 uL, giving an",
    "absolute clearance of 2.96e-7 L/h). Inter-individual variability was not",
    "estimable because sampling is destructive (pooled samples of 5 lysed larvae)."
  )
  reference <- paste(
    "Kantae V, Krekels EHJ, Ordas A, Gonzalez O, van Wijk RC, Harms AC,",
    "Racz PI, van der Graaf PH, Spaink HP, Hankemeier T.",
    "Pharmacokinetic Modeling of Paracetamol Uptake and Clearance in Zebrafish",
    "Larvae: Expanding the Allometric Scale in Vertebrates with Five Orders",
    "of Magnitude. Zebrafish. 2016;13(6):504-510.",
    "doi:10.1089/zeb.2016.1313. PMID:27632065. PMCID:PMC5124745."
  )
  vignette <- "Kantae_2016_paracetamol_zebrafish"
  units <- list(time = "min", dosing = "pmol", concentration = "pmol/larva")
  dosing <- "central"

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte  = "paracetamol",
      units    = "pmol",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species        = "zebrafish (Danio rerio) larvae, 3 dpf (AB/TL wild-type)",
    n_subjects     = 210L,
    n_studies      = 2L,
    age_range      = "3 days post-fertilization (dpf)",
    weight_mean    = "0.291 mg wet weight per larva (derived volume 0.290 uL assuming 0.997 g/mL water density)",
    disease_state  = "healthy wild-type zebrafish larvae (AB/TL strain)",
    dose_range     = paste(
      "1 mM paracetamol in 2 mL embryo medium (pH 7.9, 28 degC): continuous",
      "exposure for 10-180 min (Experiment 1) or 60 min exposure followed by",
      "transfer to drug-free medium for 0-240 min (Experiment 2). To simulate",
      "an exposure of duration T_exp (min) via rate(central), pass rate = -1",
      "and amt = 0.289 * T_exp pmol into central."
    ),
    regions        = "Netherlands (Leiden University, laboratory study)",
    notes          = paste(
      "Materials and Methods (Study design, Experiment 1, Experiment 2):",
      "150 larvae in Experiment 1 (10 time points x 3 replicates x 5 larvae",
      "per pooled sample) and 60 larvae reported for Experiment 2 (4 time",
      "points x 3 replicates x 5 larvae; Experiment 2 was then repeated with",
      "three washing steps and extended to 4 h post-transfer, adding 75 larvae",
      "across 5 time points). Sex is not applicable (3 dpf zebrafish larvae",
      "are sexually undifferentiated). Each observation is the mean paracetamol",
      "amount per larva from 5 homogenized larvae assayed by UPLC-QTOF-MS",
      "(LLOQ 0.02 pmol/larva). Destructive sampling precluded estimation of",
      "inter-individual variability."
    )
  )

  ini({
    # Structural PK parameters -- Kantae 2016 Table 1 (p. 507), NONMEM 7.3 FOCE
    # Table 1 prints the zero-order uptake rate under the row label
    # 'Absorption rate constant (ka)' with units 'pmole/min'; canonical
    # nlmixr2lib naming for a zero-order input rate into central is lr_central.
    lr_central <- log(0.289); label("Zero-order paracetamol uptake rate from 1 mM medium (pmol/min)")  # Table 1, row 'Absorption rate constant (ka)' = 0.289 pmole/min (RSE 5.0%)
    lvc        <- fixed(log(1)); label("Distribution volume of one zebrafish larva (organism)")        # Table 1, row 'Distribution volume (V1)' = 1 FIX Larva; measured average volume 0.290 uL
    lcl        <- log(0.017); label("Paracetamol clearance as fraction of larval volume per minute (organism/min)")  # Table 1, row 'Clearance (CL)' = 0.017 Proportion of larva volume/min (RSE 5.0%); absolute CL = 2.96e-7 L/h

    # Inter-individual variability: none. Destructive pooled sampling (5 larvae
    # lysed per observation) precluded estimation of IIV (Materials and Methods,
    # 'Nonlinear mixed effects modeling').

    # Residual error -- Kantae 2016 Table 1 reports 'Residual error (variance)'
    # = 9.73 (RSE 19%) with a blank unit cell. Cross-checking the conditional
    # weighted residuals (CWRES) in Supplementary Fig. S1 against Fig. 2
    # observed and predicted amounts confirms proportional residual error with
    # variance 0.0973 (9.73%; SD = sqrt(0.0973) = 0.3119, CV = 31.2%).
    propSd <- sqrt(0.0973); label("Proportional residual error on per-larva paracetamol amount (fraction)")  # Table 1, row 'Residual error (variance)' = 9.73 (RSE 19%), verified as proportional variance 0.0973 (9.73%) from Supplementary Fig. S1 CWRES
  })

  model({
    # 1. Typical-value PK parameters (no covariates, no IIV)
    r_central <- exp(lr_central)
    vc        <- exp(lvc)
    cl        <- exp(lcl)

    # 2. Micro-constant (elimination rate constant, 1/min)
    kel <- cl / vc

    # 3. One-compartment ODE with zero-order uptake from bath and linear elimination
    d/dt(central) <- -kel * central
    rate(central) <- r_central

    # 4. Observation (paracetamol amount per larva, pmol/larva) and residual error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
