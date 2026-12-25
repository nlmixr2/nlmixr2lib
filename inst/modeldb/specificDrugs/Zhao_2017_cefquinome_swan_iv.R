Zhao_2017_cefquinome_swan_iv <- function() {
  description <- paste(
    "Preclinical (black swan). Two-compartment intravenous pharmacokinetic",
    "model for cefquinome in healthy black swans (Cygnus atratus) given a",
    "single 2 mg/kg bolus into the brachial vein (Zhao 2017). The authors",
    "fitted each of the six swans of the intravenous group separately in",
    "WinNonlin (Model 7, C = A*exp(-alpha*t) + B*exp(-beta*t)) and published",
    "only the mean and SD of the individual estimates (Table 1). The central",
    "volume, clearance, intercompartmental clearance and peripheral volume",
    "carried here are the standard transformation of the mean A, alpha, B",
    "and beta and reproduce that biexponential exactly. Volumes and",
    "clearances are per kg body weight, so the dose is given in mg/kg and",
    "central/vc is ug/mL. No between-animal variability or residual-error",
    "magnitude was estimated, so none is carried and the proportional",
    "residual SD is fixed at zero. The intramuscular arm, fitted separately",
    "with a one-compartment model, is",
    "modellib('Zhao_2017_cefquinome_swan_im').",
    sep = " "
  )
  reference <- paste(
    "Zhao DH, Wang XF, Wang Q, Li LD.",
    "Pharmacokinetics, bioavailability and dose assessment of Cefquinome",
    "against Escherichia coli in black swans (Cygnus atratus).",
    "BMC Vet Res. 2017;13(1):226.",
    "doi:10.1186/s12917-017-1148-7.",
    sep = " "
  )
  vignette <- "Zhao_2017_cefquinome_swan"

  # Table 1 reports volumes in L/kg and clearance in L/kg/h, so the dose is
  # carried per kg in mg/kg. central/vc is then mg/L = ug/mL, the unit of the
  # HPLC-MS/MS assay, Table 1 and Figure 1.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")
  dosing <- "central"

  compartmentData <- list(
    central = list(
      analyte = "cefquinome",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "cefquinome",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "black swan (Cygnus atratus)",
    n_subjects = 6L,
    n_studies = 1L,
    weight_range = "5.14 +/- 0.79 kg (mean +/- SD of all 12 swans)",
    sex_female_pct = 50,
    disease_state = "Healthy",
    dose_range = paste(
      "Cefquinome sulfate injection (40 mg/mL) 2 mg/kg as a single",
      "intravenous bolus into the brachial vein",
      sep = " "
    ),
    regions = "China (Lv-Yuan Rare Bird Farm, Shandong)",
    notes = paste(
      "Twelve healthy black swans were split into two groups of six (three",
      "males and three females each); one group received the intravenous",
      "dose and is modelled here, the other received the same dose",
      "intramuscularly (Zhao_2017_cefquinome_swan_im). Plasma was sampled",
      "predose and at 0.083, 0.25, 0.5, 1, 2, 3, 4, 6, 8, 12 and 24 h from",
      "the contralateral brachial vein and assayed by HPLC-MS/MS (LOQ",
      "0.01 ug/mL); no drug was detected at 24 h. See Zhao 2017 Methods",
      "'Animals and experimental design' and 'Sample collection and",
      "analysis'.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Disposition. Zhao 2017 Table 1, IV column: the mean of six individual
    # WinNonlin Model 7 fits, C = A*exp(-alpha*t) + B*exp(-beta*t), after
    # Dose = 2 mg/kg:
    #   A = 10.7 ug/mL (SD 4.97), alpha = 2.27 1/h (SD 0.23),
    #   B = 4.20 ug/mL (SD 1.91), beta = 0.42 1/h (SD 0.09).
    # The four values below are the standard transformation of that mean
    # biexponential:
    #   vc  = Dose / (A + B)                         = 0.134228 L/kg
    #   k21 = (A*beta + B*alpha) / (A + B)           = 0.941477 1/h
    #   k10 = alpha*beta / k21                       = 1.012665 1/h
    #   k12 = alpha + beta - k21 - k10               = 0.735859 1/h
    #   cl  = k10*vc; q = k12*vc; vp = q/k21
    # Solving them back to a biexponential returns Table 1's A, alpha, B and
    # beta to rounding. Against the secondary parameters Table 1 tabulates
    # independently (means of individual values): ClB 0.1359 vs 0.13 L/kg/h,
    # AUC 14.71 vs 16.5 ug*h/mL and Vss = vc + vp 0.239 vs 0.32 L/kg; see the
    # vignette.
    # ------------------------------------------------------------------------
    lvc <- fixed(log(0.134228))
    label("Central volume of distribution V1 (L/kg)") # derived: Dose/(A+B), Table 1 IV
    lcl <- fixed(log(0.135928))
    label("Total body clearance (L/h/kg)") # derived: k10*V1 from Table 1 IV mean A, alpha, B, beta
    lq <- fixed(log(0.098773))
    label("Intercompartmental clearance (L/h/kg)") # derived: k12*V1 from Table 1 IV mean A, alpha, B, beta
    lvp <- fixed(log(0.104913))
    label("Peripheral volume of distribution V2 (L/kg)") # derived: k12*V1/k21 from Table 1 IV mean A, alpha, B, beta

    # ------------------------------------------------------------------------
    # Residual error. Methods 'Pharmacokinetic analysis': each swan was fitted
    # by weighted least squares with the model chosen on the weighted residual
    # sum of squares and AIC; the weighting scheme and the residual variance
    # are not reported, so the proportional SD is fixed at 0.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    vc <- exp(lvc)
    cl <- exp(lcl)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment open model with an intravenous bolus into central
    # (Methods 'Pharmacokinetic analysis', WinNonlin Model 7).
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg/kg over L/kg gives mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
