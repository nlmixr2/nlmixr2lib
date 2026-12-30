Zhao_2017_interferonAlfa_chicken_iv <- function() {
  description <- paste(
    "Preclinical (chicken, broiler). Two-compartment intravenous",
    "pharmacokinetic model for recombinant chicken interferon-alpha (rChIFN-alpha)",
    "in 30-day-old Arbor Acres broiler chickens after a single 1.0e6 IU/kg",
    "intravenous dose, with serum interferon measured as antiviral titer by a",
    "cytopathic-effect inhibition bioassay (Zhao 2017). Zhao 2017 fitted each",
    "route separately with DAS and WinNonlin and reported only the mean and SD",
    "of the individual estimates (Table 1); the central volume, peripheral volume",
    "and intercompartmental clearance carried here are derived from the printed",
    "clearance, elimination rate constant K10, steady-state volume Vdss and",
    "terminal half-life T1/2beta. Amounts are per bird (IU) and volumes per bird",
    "(mL); the printed clearance unit 'l/hr' is read as mL/h, the only reading",
    "under which Dose/CL agrees with the printed AUC. The printed intravenous",
    "parameters are not mutually consistent with the paper's own Figure 1 mean",
    "titer profile (this model is about 4-fold low after 1 h), so use it with",
    "the caveats in the validation vignette. No between-subject variability or",
    "residual error was reported; every parameter is fixed at the published",
    "mean and the residual SD is fixed at zero. See",
    "modellib('Zhao_2017_interferonAlfa_chicken_im') and",
    "modellib('Zhao_2017_interferonAlfa_chicken_sc') for the other routes."
  )
  reference <- paste(
    "Zhao J, Yu HY, Zhang JL, Wang XM, Li JP, Hu T, Hu Y, Wang ML, Shen YZ,",
    "Xu JD, Han GX, Chen J (2017). Pharmacokinetic studies of the recombinant",
    "chicken interferon-alpha in broiler chickens. J Vet Med Sci 79(2):314-319.",
    "doi:10.1292/jvms.15-0681"
  )
  vignette <- "Zhao_2017_interferonAlfa_chicken"
  units <- list(time = "h", dosing = "IU", concentration = "IU/mL")
  dosing <- "central"

  compartmentData <- list(
    central = list(analyte = "recombinant chicken interferon-alpha", units = "IU", specimen = "serum", verified = TRUE),
    peripheral1 = list(
      analyte = "recombinant chicken interferon-alpha",
      units = "IU",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "chicken (Arbor Acres broiler)",
    n_subjects = 8,
    n_studies = 1,
    age_range = "30 days",
    weight_range = "756-860 g (800 +/- 100 g)",
    sex_female_pct = 50,
    disease_state = "healthy broiler chickens",
    dose_range = "rChIFN-alpha 1.0e6 IU/kg as a single intravenous injection",
    regions = "China",
    notes = paste(
      "Zhao 2017 Materials and Methods: 24 broiler chickens, half male and half",
      "female, 30 days old, 756-860 g, randomised to three route groups of 8",
      "(intravenous, intramuscular, subcutaneous). This file is the intravenous",
      "group (n = 8). Blood was drawn from the brachial wing vein at 0, 0.25,",
      "0.5, 1, 2, 4, 6, 8, 12, 24, 30, 36 and 72 h; serum interferon titer was",
      "read by cytopathic-effect inhibition of vesicular stomatitis virus in",
      "chicken embryo fibroblasts. No sex difference in PK parameters was found",
      "(data not shown). No race/ethnicity data apply."
    )
  )

  ini({
    # Zhao 2017 Table 1, intravenous group (mean of 8 individual fits):
    # CL 187.61 (printed 'l/hr', read as mL/h per bird), K10 3.19 /h,
    # Vdss 0.40 l (400 mL) and T1/2beta 4.61 h. With a per-bird dose of
    # 1.0e6 IU/kg x 0.8 kg = 8e5 IU, Dose/CL = 4264 IU*h/mL against the printed
    # AUC of 4419.60 (3.5% apart), which fixes the mL/h reading.
    # Derivation (two-compartment identities):
    #   V1 = CL/K10 = 58.81 mL
    #   R = Vdss/V1 = (k12 + k21)/k21 = 6.801
    #   beta = ln(2)/4.61 = 0.15036 /h; alpha*beta = K10*k21 and
    #   alpha + beta = K10 + R*k21 give k21 = (K10 - beta)/(K10/beta - R)
    #   = 0.21087 /h, k12 = 1.22333 /h, alpha = 4.4738 /h
    #   V2 = Vdss - V1 = 341.19 mL; Q = k21*V2 = 71.946 mL/h
    lcl <- fixed(log(187.61)); label("Elimination clearance CL (mL/h)")  # Table 1, CL, intravenous group (unit read as mL/h)
    lvc <- fixed(log(58.8119)); label("Central volume V1 (mL)")  # CL/K10; Table 1 CL 187.61 and K10 3.19
    lvp <- fixed(log(341.188)); label("Peripheral volume V2 (mL)")  # Vdss - V1; Table 1 Vdss 0.40 l
    lq <- fixed(log(71.9463)); label("Intercompartmental clearance Q (mL/h)")  # k21*V2; k21 from Table 1 K10, Vdss and T1/2beta 4.61 h

    addSd <- fixed(0); label("Additive residual SD on serum interferon titer; not reported (IU/mL)")  # Zhao 2017 reports no residual-error model
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc

    Cc ~ add(addSd)
  })
}
