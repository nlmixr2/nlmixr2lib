Martinez_2017_pefloxacin_chicken_iv <- function() {
  description <- paste(
    "Preclinical (chicken, Ross broiler).",
    "Two-compartment intravenous pharmacokinetic model for pefloxacin in",
    "healthy male Ross broiler chickens given a single 10 mg/kg intravenous",
    "bolus into the brachial vein (Martinez 2017). The authors fitted each of",
    "the eight birds separately in Phoenix 7.0 (biexponential",
    "C = A1*exp(-alpha*t) + A2*exp(-beta*t)) and published only the mean and",
    "SD of the individual estimates (Table 1, IV column). The packaged typical",
    "values are derived from the Table 1 mean macro-constants A1, A2, alpha",
    "and beta with the standard two-compartment identities, which reproduce",
    "the Table 1 mean microconstants K10, K12 and K21 to their printed",
    "precision. Volumes and clearances are per kg body weight, so the dose is",
    "given in mg/kg and central/vc is mg/L (ug/mL). No between-animal",
    "variability or residual-error magnitude was estimated by the two-stage",
    "analysis, so none is carried and the proportional residual SD is fixed",
    "at zero. The oral arm, fitted separately, is",
    "Martinez_2017_pefloxacin_chicken_oral.",
    sep = " "
  )
  reference <- paste(
    "Martinez MA, Ares I, Rodriguez JL, Martinez M, Martinez-Larranaga MR,",
    "Isea G, Anadon A.",
    "Oral Bioavailability and Plasma Disposition of Pefloxacin in Healthy",
    "Broiler Chickens.",
    "Front Vet Sci. 2017;4:77.",
    "doi:10.3389/fvets.2017.00077.",
    sep = " "
  )
  vignette <- "Martinez_2017_pefloxacin_chicken"

  # Table 1 reports volumes in L/kg and clearance in L/h/kg, so the dose is
  # carried per kg in mg/kg. central/vc is then mg/L = ug/mL, the unit of the
  # HPLC-fluorescence assay and of Figure 2.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte = "pefloxacin",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "pefloxacin",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "chicken (Ross broiler)",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "40 days",
    weight_range = "2.5 kg (each bird)",
    sex_female_pct = 0,
    disease_state = "Healthy",
    dose_range = paste(
      "Pefloxacin (as mesylate dihydrate) 10 mg/kg single intravenous bolus",
      "into the right brachial vein (0.5 mL of a 50 mg/mL saline solution",
      "per 2.5 kg bird)",
      sep = " "
    ),
    regions = "Spain (Universidad Complutense de Madrid)",
    notes = paste(
      "Eighteen male Ross broilers were allotted to an intravenous group",
      "(n = 8), an oral group (n = 8) and an untreated group (n = 2) used",
      "only to validate the assay; the IV and oral groups were different",
      "birds. Plasma was sampled through a cannula in the left brachial",
      "vein at 0.16, 0.33, 0.5, 1, 2, 4, 6, 8, 12 and 24 h. Pefloxacin and",
      "N-demethyl pefloxacin (norfloxacin) were assayed by HPLC with",
      "fluorescence detection (LOQ 0.02 and 0.03 ug/mL). See Martinez 2017",
      "Methods 'Animals' and 'Experimental Design'.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Disposition. Table 1, IV column: arithmetic means of eight individual
    # Phoenix two-compartment fits, not population estimates. The Methods
    # IV equation is C = A1*exp(-alpha*t) + A2*exp(-beta*t). The four mean
    # macro-constants define the published mean curve; the micro-
    # parameters follow from the standard bolus identities:
    #   Vc  = Dose / (A1 + A2)            = 10 / 17.46        = 0.57274 L/kg
    #   K21 = (A1*beta + A2*alpha)/(A1+A2)                    = 0.17721 1/h
    #   K10 = alpha*beta / K21                                = 0.32390 1/h
    #   K12 = alpha + beta - K21 - K10                        = 0.28088 1/h
    # Table 1 prints K21 = 0.18, K10 = 0.32 and K12 = 0.28, so the derived
    # set matches the printed microconstants to their precision. Then
    #   CL = K10*Vc = 0.18551 L/h/kg   (Table 1 'CL' = 0.19)
    #   Q  = K12*Vc = 0.16087 L/h/kg
    #   Vp = Q/K21  = 0.90779 L/kg
    # which give AUC = Dose/CL = 53.90 (Table 1 53.56), MRT = (Vc+Vp)/CL =
    # 7.98 h (Table 1 7.94) and Vss = 1.48 L/kg (Table 1 1.54).
    # ------------------------------------------------------------------------
    lvc <- fixed(log(0.57274))
    label("Central volume of distribution Vc (L/kg)")
    # Derived: Dose / (Table 1 IV 'A1' 14.77 + 'A2' 2.69 ug/mL) = 10 / 17.46

    lcl <- fixed(log(0.18551))
    label("Total plasma clearance CL (L/h/kg)")
    # Derived: K10 x Vc from Table 1 IV 'A1', 'A2', 'alpha' 0.70, 'beta' 0.082; Table 1 'CL' = 0.19

    lvp <- fixed(log(0.90779))
    label("Peripheral volume of distribution Vp (L/kg)")
    # Derived: Q / K21 from Table 1 IV macro-constants; Table 1 'K21' = 0.18

    lq <- fixed(log(0.16087))
    label("Intercompartmental clearance Q (L/h/kg)")
    # Derived: K12 x Vc from Table 1 IV macro-constants; Table 1 'K12' = 0.28

    # ------------------------------------------------------------------------
    # Residual error. The weighting of the individual Phoenix fits is not
    # stated and no residual variance was reported, so the proportional SD
    # is fixed at 0.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    vc <- exp(lvc)
    cl <- exp(lcl)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment open model with an intravenous bolus into central
    # (Methods 'Data Analysis').
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg/kg over L/kg gives mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
