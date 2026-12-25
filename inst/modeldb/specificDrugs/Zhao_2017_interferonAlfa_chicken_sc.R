Zhao_2017_interferonAlfa_chicken_sc <- function() {
  description <- paste(
    "Preclinical (chicken, broiler). One-compartment first-order-absorption",
    "pharmacokinetic model for recombinant chicken interferon-alpha (rChIFN-alpha)",
    "in 30-day-old Arbor Acres broiler chickens after a single 1.0e6 IU/kg",
    "subcutaneous dose, with serum interferon measured as antiviral titer by a",
    "cytopathic-effect inhibition bioassay (Zhao 2017). Zhao 2017 fitted each",
    "route separately with DAS and WinNonlin and reported only the mean and SD",
    "of the individual estimates (Table 1). The absorption and elimination rate",
    "constants are back-calculated from the reported absorption and elimination",
    "half-lives and the apparent clearance from Dose/AUC; because only the",
    "extravascular route is observed in this group, clearance and volume are",
    "apparent (CL/F and V/F). The reported subcutaneous bioavailability",
    "relative to the intravenous group is 26.85 percent. Amounts are per bird",
    "(IU, 1.0e6 IU/kg x 0.8 kg mean body weight) and volumes per bird (mL). No",
    "between-subject variability or residual error was reported; every",
    "parameter is fixed at the published mean and the residual SD is fixed at",
    "zero. See modellib('Zhao_2017_interferonAlfa_chicken_iv') and",
    "modellib('Zhao_2017_interferonAlfa_chicken_im') for the other routes."
  )
  reference <- paste(
    "Zhao J, Yu HY, Zhang JL, Wang XM, Li JP, Hu T, Hu Y, Wang ML, Shen YZ,",
    "Xu JD, Han GX, Chen J (2017). Pharmacokinetic studies of the recombinant",
    "chicken interferon-alpha in broiler chickens. J Vet Med Sci 79(2):314-319.",
    "doi:10.1292/jvms.15-0681"
  )
  vignette <- "Zhao_2017_interferonAlfa_chicken"
  units <- list(time = "h", dosing = "IU", concentration = "IU/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "recombinant chicken interferon-alpha",
      units = "IU",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(analyte = "recombinant chicken interferon-alpha", units = "IU", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "chicken (Arbor Acres broiler)",
    n_subjects = 8,
    n_studies = 1,
    age_range = "30 days",
    weight_range = "756-860 g (800 +/- 100 g)",
    sex_female_pct = 50,
    disease_state = "healthy broiler chickens",
    dose_range = "rChIFN-alpha 1.0e6 IU/kg as a single subcutaneous injection",
    regions = "China",
    notes = paste(
      "Zhao 2017 Materials and Methods: 24 broiler chickens, half male and half",
      "female, 30 days old, 756-860 g, randomised to three route groups of 8",
      "(intravenous, intramuscular, subcutaneous). This file is the",
      "subcutaneous group (n = 8). Zhao 2017 computed the subcutaneous AUC with",
      "the linear-up/log-down trapezoidal method. Blood was drawn from the brachial wing vein",
      "at 0, 0.25, 0.5, 1, 2, 4, 6, 8, 12, 24, 30, 36 and 72 h; serum",
      "interferon titer was read by cytopathic-effect inhibition of vesicular",
      "stomatitis virus in chicken embryo fibroblasts. No sex difference in PK",
      "parameters was found (data not shown). No race/ethnicity data apply."
    )
  )

  ini({
    # Zhao 2017 Table 1, subcutaneous group (mean of 8 individual
    # one-compartment fits): T1/2ka 1.65 h, T1/2beta 5.03 h, AUC 1,186.71
    # (printed 'IU /l*hr'; read as IU*h/mL, the unit of the Figure 3 axis,
    # whose trapezoidal area agrees). With a per-bird dose of 8e5 IU:
    #   ka = ln(2)/1.65 = 0.420089 /h; ke = ln(2)/5.03 = 0.137803 /h
    #   CL/F = 8e5/1186.71 = 674.133 mL/h; V/F = CL/F / ke = 4892.02 mL
    # Check against independently printed outputs: analytic
    # Tmax = ln(ka/ke)/(ka - ke) = 3.95 h vs Table 1 Tmax 3.95 h, and
    # AUC_sc/AUC_iv = 1186.71/4419.60 = 26.85% vs the reported F of 26.85%.
    lka <- fixed(log(0.420089)); label("First-order absorption rate constant (1/h)")  # ln(2)/1.65 h; Table 1 T1/2ka, subcutaneous
    lcl <- fixed(log(674.133)); label("Apparent clearance CL/F (mL/h)")  # 8e5 IU / Table 1 AUC 1,186.71, subcutaneous
    lvc <- fixed(log(4892.02)); label("Apparent volume of distribution V/F (mL)")  # CL/F / (ln(2)/5.03 h); Table 1 T1/2beta, subcutaneous

    addSd <- fixed(0); label("Additive residual SD on serum interferon titer; not reported (IU/mL)")  # Zhao 2017 reports no residual-error model
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc

    Cc ~ add(addSd)
  })
}
