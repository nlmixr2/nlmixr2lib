Zhao_2017_cefquinome_swan_im <- function() {
  description <- paste(
    "Preclinical (black swan). One-compartment pharmacokinetic model with",
    "first-order absorption for cefquinome in healthy black swans (Cygnus",
    "atratus) given a single 2 mg/kg intramuscular injection into the chest",
    "muscle (Zhao 2017). The authors fitted each of the six swans of the",
    "intramuscular group separately in WinNonlin (Model 3) and published",
    "only the mean and SD of the individual estimates (Table 1): Ka, Kel and",
    "the bioavailability F (74.2%, AUC(IM)/AUC(IV)) are carried as",
    "published. Table 1 does not report the volume, so the systemic volume",
    "is back-solved from the published IM AUC, Kel and F",
    "(V = F*Dose/(AUC*Kel)), which reproduces the published IM AUC exactly.",
    "Volumes are per kg body weight, so the dose is given in mg/kg and",
    "central/vc is ug/mL. No between-animal variability or residual-error",
    "magnitude was estimated, so none is carried and the proportional",
    "residual SD is fixed at zero. The intravenous arm, fitted separately",
    "with a two-compartment model, is",
    "modellib('Zhao_2017_cefquinome_swan_iv').",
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

  # Table 1 reports rate constants in 1/h; the volume is per kg (L/kg), so the
  # dose is carried per kg in mg/kg and central/vc is mg/L = ug/mL.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "cefquinome",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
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
      "intramuscular injection into the chest muscle",
      sep = " "
    ),
    regions = "China (Lv-Yuan Rare Bird Farm, Shandong)",
    notes = paste(
      "Twelve healthy black swans were split into two groups of six (three",
      "males and three females each); one group received the intramuscular",
      "dose and is modelled here, the other received the same dose",
      "intravenously (Zhao_2017_cefquinome_swan_iv). Bioavailability is",
      "therefore a between-group comparison. Plasma was sampled predose and",
      "at 0.083, 0.25, 0.5, 1, 2, 3, 4, 6, 8, 12 and 24 h from the brachial",
      "vein and assayed by HPLC-MS/MS (LOQ 0.01 ug/mL); no drug was detected",
      "at 24 h. See Zhao 2017 Methods 'Animals and experimental design' and",
      "'Sample collection and analysis'.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Absorption and elimination. Zhao 2017 Table 1, IM column: the mean of
    # six individual WinNonlin Model 3 fits,
    #   C(t) = Dose*Ka / (Vd*(Ka - Ke)) * (exp(-Ke*t) - exp(-Ka*t)).
    # ------------------------------------------------------------------------
    lka <- fixed(log(5.64))
    label("First-order IM absorption rate constant Ka (1/h)") # Table 1, IM, row 'Ka' = 5.64 (SD 3.07)
    lkel <- fixed(log(0.43))
    label("First-order elimination rate constant Kel (1/h)") # Table 1, IM, row 'Kel' = 0.43 (SD 0.03)

    # ------------------------------------------------------------------------
    # Bioavailability and volume. F is Table 1's IM bioavailability,
    # F = AUC(IM)/AUC(IV) x 100% (Methods eq.; the two routes were given to
    # different groups of six swans). The %TMIC equation in Methods 'Monte
    # Carlo analysis and dose assessment' writes the IM model as
    #   C(t) = Dose*Ka*F / (Vd*(Ka - Kel)) * (exp(-Ke*t) - exp(-Ka*t)),
    # with F and Vd separate, but no value of Vd (or V/F) is printed in the
    # paper or its supplements. Vd is back-solved from the printed IM AUC:
    #   AUC = F*Dose/(Vd*Kel)  =>  Vd = 0.742*2/(12.17*0.43) = 0.283580 L/kg
    # (V/F = 0.382183 L/kg), which reproduces Table 1's IM AUC of
    # 12.17 ug*h/mL exactly. The vignette compares this to Cmax and Tmax.
    # ------------------------------------------------------------------------
    lfdepot <- fixed(log(0.742))
    label("IM bioavailability F (fraction)") # Table 1, IM, row 'F' = 74.2% (SD 26.3)
    lvc <- fixed(log(0.283580))
    label("Volume of distribution Vd (L/kg)") # derived: F*Dose/(AUC*Kel) from Table 1 IM AUC 12.17, Kel 0.43, F 74.2%

    # ------------------------------------------------------------------------
    # Residual error. The weighting scheme and residual variance of the
    # individual fits are not reported, so the proportional SD is fixed at 0.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    ka <- exp(lka)
    kel <- exp(lkel)
    vc <- exp(lvc)
    fdepot <- exp(lfdepot)
    cl <- kel * vc

    # One-compartment open model with first-order absorption from the IM
    # injection site (Methods 'Pharmacokinetic analysis', WinNonlin Model 3).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    f(depot) <- fdepot

    # mg/kg over L/kg gives mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
