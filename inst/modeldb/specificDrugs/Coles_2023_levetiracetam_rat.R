Coles_2023_levetiracetam_rat <- function() {
  description <- paste(
    "Preclinical (rat). One-compartment pharmacokinetic model with first-order",
    "absorption for levetiracetam in plasma of naive male Sprague-Dawley rats",
    "after a single 200 mg/kg intraperitoneal bolus, fitted by a naive-pooled",
    "approach in Phoenix NLME (destructive sparse sampling, so no",
    "interindividual variability is estimated). Parameters are apparent (CL/F,",
    "V/F) absolute values for a typical 250 g rat, with proportional residual",
    "error. The authors used the model to predict a 200 mg/kg i.p. loading dose",
    "followed by a 7-day 200 mg/kg/day subcutaneous minipump infusion in naive",
    "and lateral fluid percussion injury (LFPI) rats, assuming the same",
    "bioavailability for both routes.",
    sep = " "
  )
  reference <- paste(
    "Coles LD, Saletti PG, Lisgaras CP, Casillas-Espinosa PM, Liu W, Li Q,",
    "Jones NC, Shultz S, Ali I, Brady R, Yamakawa G, Hudson M, Silva J,",
    "Braine E, Mishra U, Cloyd JC, O'Brien TJ, Moshe SL, Galanopoulou AS;",
    "EpiBioS4Rx Study Group. Levetiracetam Pharmacokinetics and Brain Uptake in",
    "a Lateral Fluid Percussion Injury Rat Model. J Pharmacol Exp Ther.",
    "2023;386(2):259-265. doi:10.1124/jpet.122.001377. PMCID PMC10353071.",
    "Final estimates are Table 1; the Phoenix NLME model text is Supplemental",
    "Data 'Pharmacokinetic Model Text' (1377_supp_fig_2.pdf; its fixef values",
    "are initial estimates).",
    sep = " "
  )
  vignette <- "Coles_2023_levetiracetam_rat"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "levetiracetam", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "levetiracetam", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 6,
    n_studies = 1,
    age_range = "about 11 weeks",
    weight_range = "not reported; parameters are for a typical 250 g rat (Table 1 footnote a)",
    sex_female_pct = 0,
    disease_state = paste(
      "Naive (uninjured) rats for the model fit. The model was then used to",
      "predict a loading-dose-plus-infusion study in naive rats and in rats",
      "with a lateral fluid percussion injury (LFPI) model of moderate/severe",
      "traumatic brain injury (n = 9 per group, three blood samples per group",
      "per time point).",
      sep = " "
    ),
    dose_range = paste(
      "Fit: levetiracetam 200 mg/kg single intraperitoneal bolus. Predicted:",
      "200 mg/kg i.p. bolus followed 1 h later by a 200 mg/kg/day",
      "subcutaneous ALZET minipump infusion for 7 days.",
      sep = " "
    ),
    regions = "United States (Albert Einstein College of Medicine; EpiBioS4Rx)",
    notes = paste(
      "Plasma sampled from the lateral tail vein at 0.5, 1, 2, 4 and 6 h,",
      "three samples per rat. Brain (left and right parietal cortex)",
      "concentrations were measured but not modelled. Plasma and brain",
      "levetiracetam measured by HPLC-MS/MS, linear 1-1000 ug/mL.",
      sep = " "
    )
  )

  ini({
    # Table 1 'Estimates are for typical rat (250 g)'; absolute values, not per kg.
    lka <- log(0.46); label("First-order absorption rate constant Ka (1/h)") # Table 1 Ka 0.46 1/h (%RSE 66)
    lcl <- log(28.0); label("Apparent clearance CL/F for a 250 g rat (mL/h)") # Table 1 CL/F 28.0 mL/h (%RSE 18)
    lvc <- log(73.3); label("Apparent volume of distribution V/F for a 250 g rat (mL)") # Table 1 V/F 73.3 mL (%RSE 41)

    # Phoenix 'observe(CObs = C * (1 + CEps))'; Table 1 RUV 29 %CV.
    propSd <- 0.29; label("Proportional residual error (fraction)") # Table 1 RUV 29 %CV (%RSE 29)
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg and V/F in mL give mg/mL; x 1000 converts to ug/mL.
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
