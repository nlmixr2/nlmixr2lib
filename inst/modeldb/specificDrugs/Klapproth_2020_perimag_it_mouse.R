Klapproth_2020_perimag_it_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, female C57Bl/6 with subcutaneous GL261 glioblastoma).",
    "Compartmental biodistribution model (reduced PBPK) of 130 nm",
    "superparamagnetic iron oxide dextran nanoparticles (89Zr-Perimag-COOH)",
    "after intratumoral injection: blood exchanges first order with 13 body",
    "parts (tumor, liver, spleen, kidney, heart, lung, small-intestine contents,",
    "colon, stomach, brain, muscle, bone, skin), plus an alimentary-tract chain",
    "liver -> small intestine, stomach -> small intestine, small intestine ->",
    "colon -> faeces. Deterministic: rate constants are the authors' least-squares",
    "fit to group-mean ex vivo %ID/g at 24, 48 and 72 h (Table 1); no",
    "between-animal or residual variability. States are amounts in % of the",
    "injected dose."
  )
  reference <- paste(
    "Klapproth AP, Shevtsov M, Stangl S, Li WB, Multhoff G (2020). A new",
    "pharmacokinetic model describing the biodistribution of intravenously and",
    "intratumorally administered superparamagnetic iron oxide nanoparticles",
    "(SPIONs) in a GL261 xenograft glioblastoma model. Int J Nanomedicine",
    "15:4677-4689. doi:10.2147/IJN.S254745. Corrigendum: Int J Nanomedicine",
    "2020;15:6067, doi:10.2147/IJN.S274126 (corrected author list: Klapproth AP,",
    "Shevtsov M, Carter TJ, Stangl S, Chester K, Li WB, Multhoff G; no parameter",
    "values changed)."
  )
  vignette <- "Klapproth_2020_spion"
  units <- list(time = "h", dosing = "%ID", amount = "%ID")

  # The intratumoral injection is a bolus into the tumor compartment (Methods
  # 'Model Structure': S(0h) = 0 everywhere except the tumor).
  dosing <- "tumor"

  covariateData <- list()

  paper_specific_parameters <- c("lk_intestine_colon")

  compartmentData <- list(
    central = list(
      analyte = "89Zr-Perimag-COOH iron oxide nanoparticle",
      units = "%ID",
      specimen = "whole blood",
      verified = TRUE
    ),
    tumor = list(
      analyte = "89Zr-Perimag-COOH iron oxide nanoparticle",
      units = "%ID",
      specimen = "tumor",
      verified = TRUE
    ),
    liver = list(
      analyte = "89Zr-Perimag-COOH iron oxide nanoparticle",
      units = "%ID",
      specimen = "tissue",
      verified = TRUE
    ),
    spleen = list(
      analyte = "89Zr-Perimag-COOH iron oxide nanoparticle",
      units = "%ID",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney = list(
      analyte = "89Zr-Perimag-COOH iron oxide nanoparticle",
      units = "%ID",
      specimen = "tissue",
      verified = TRUE
    ),
    heart = list(
      analyte = "89Zr-Perimag-COOH iron oxide nanoparticle",
      units = "%ID",
      specimen = "tissue",
      verified = TRUE
    ),
    lung = list(
      analyte = "89Zr-Perimag-COOH iron oxide nanoparticle",
      units = "%ID",
      specimen = "tissue",
      verified = TRUE
    ),
    intestine = list(
      analyte = "89Zr-Perimag-COOH iron oxide nanoparticle",
      units = "%ID",
      specimen = "faeces",
      verified = TRUE
    ),
    colon = list(
      analyte = "89Zr-Perimag-COOH iron oxide nanoparticle",
      units = "%ID",
      specimen = "tissue",
      verified = TRUE
    ),
    stomach = list(
      analyte = "89Zr-Perimag-COOH iron oxide nanoparticle",
      units = "%ID",
      specimen = "tissue",
      verified = TRUE
    ),
    brain = list(
      analyte = "89Zr-Perimag-COOH iron oxide nanoparticle",
      units = "%ID",
      specimen = "tissue",
      verified = TRUE
    ),
    muscle = list(
      analyte = "89Zr-Perimag-COOH iron oxide nanoparticle",
      units = "%ID",
      specimen = "tissue",
      verified = TRUE
    ),
    bone = list(
      analyte = "89Zr-Perimag-COOH iron oxide nanoparticle",
      units = "%ID",
      specimen = "tissue",
      verified = TRUE
    ),
    skin = list(
      analyte = "89Zr-Perimag-COOH iron oxide nanoparticle",
      units = "%ID",
      specimen = "tissue",
      verified = TRUE
    ),
    a_feces = list(
      analyte = "89Zr-Perimag-COOH iron oxide nanoparticle",
      units = "%ID",
      specimen = "faeces",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (female C57Bl/6, subcutaneous GL261 glioblastoma)",
    n_subjects = 9L,
    n_studies = 1L,
    age_range = "8-10 weeks",
    sex_female_pct = 100,
    disease_state = "GL261 glioblastoma implanted subcutaneously in the right flank, treated at about 50 mm3",
    dose_range = "single intratumoral injection of 89Zr-Perimag-COOH (130 nm, 20 mg Fe/mL) at 0.34 uL per mm3 of tumor, 4 uL/min",
    notes = paste(
      "Ex vivo organ counting at 24, 48 and 72 h after injection, n = 3 mice per",
      "time point (Results, 'In vivo Analysis'). Data were %ID/g of perfused",
      "tissue, multiplied by literature mean organ weights (not printed) to give",
      "amounts before fitting. The tumor initial value was set to the mean tumor",
      "weight times 100 %/g (Methods 'Model Structure'), so the model state is",
      "proportional to the injected amount; it is encoded here as a 100 %ID dose",
      "into the tumor. Fitted in MATLAB by two-step weighted least squares with a",
      "1000-start multistart."
    )
  )

  ini({
    # Table 1, upper part: uptake rate constants k(1,X) from blood into body
    # part X and emission rate constants k(X,1) back to blood, 1/h.
    lk_central_tumor <- log(327.4); label("Uptake rate constant blood -> tumor, k1,2 (1/h)") # Table 1: Tumor uptake 327.4
    lk_tumor_central <- log(40.06); label("Emission rate constant tumor -> blood, k2,1 (1/h)") # Table 1: Tumor emission 40.06
    lk_central_liver <- log(0.1159); label("Uptake rate constant blood -> liver, k1,3 (1/h)") # Table 1: Liver uptake 0.1159
    lk_liver_central <- log(5.067e-4); label("Emission rate constant liver -> blood, k3,1 (1/h)") # Table 1: Liver emission 5.067e-4
    lk_central_spleen <- log(9.780e-4); label("Uptake rate constant blood -> spleen, k1,4 (1/h)") # Table 1: Spleen uptake 9.780e-4
    lk_spleen_central <- log(1.409e-5); label("Emission rate constant spleen -> blood, k4,1 (1/h)") # Table 1: Spleen emission 1.409e-5
    lk_central_kidney <- log(3.804); label("Uptake rate constant blood -> kidney, k1,5 (1/h)") # Table 1: Kidney uptake 3.804
    lk_kidney_central <- log(15.66); label("Emission rate constant kidney -> blood, k5,1 (1/h)") # Table 1: Kidney emission 15.66
    lk_central_heart <- log(2.416); label("Uptake rate constant blood -> heart, k1,6 (1/h)") # Table 1: Heart uptake 2.416
    lk_heart_central <- log(490.5); label("Emission rate constant heart -> blood, k6,1 (1/h)") # Table 1: Heart emission 490.5
    lk_central_lung <- log(1.903); label("Uptake rate constant blood -> lung, k1,7 (1/h)") # Table 1: Lung uptake 1.903
    lk_lung_central <- log(148.5); label("Emission rate constant lung -> blood, k7,1 (1/h)") # Table 1: Lung emission 148.5
    lk_central_intestine <- log(68.93); label("Uptake rate constant blood -> small-intestine contents, k1,8 (1/h)") # Table 1: Small Intestine uptake 68.93
    lk_intestine_central <- log(59.41); label("Emission rate constant small-intestine contents -> blood, k8,1 (1/h)") # Table 1: Small Intestine emission 59.41
    lk_central_colon <- log(0.7151); label("Uptake rate constant blood -> colon, k1,9 (1/h)") # Table 1: Colon uptake 0.7151
    lk_colon_central <- log(689.6); label("Emission rate constant colon -> blood, k9,1 (1/h)") # Table 1: Colon emission 689.6
    lk_central_stomach <- log(7.411); label("Uptake rate constant blood -> stomach, k1,10 (1/h)") # Table 1: Stomach uptake 7.411
    lk_stomach_central <- log(896.0); label("Emission rate constant stomach -> blood, k10,1 (1/h)") # Table 1: Stomach emission 896.0
    lk_central_brain <- log(5.439); label("Uptake rate constant blood -> brain, k1,11 (1/h)") # Table 1: Brain uptake 5.439
    lk_brain_central <- log(795.6); label("Emission rate constant brain -> blood, k11,1 (1/h)") # Table 1: Brain emission 795.6
    lk_central_muscle <- log(194.2); label("Uptake rate constant blood -> muscle, k1,12 (1/h)") # Table 1: Muscle uptake 194.2
    lk_muscle_central <- log(62.39); label("Emission rate constant muscle -> blood, k12,1 (1/h)") # Table 1: Muscle emission 62.39
    lk_central_bone <- log(62.60); label("Uptake rate constant blood -> bone, k1,13 (1/h)") # Table 1: Bone uptake 62.60
    lk_bone_central <- log(38.58); label("Emission rate constant bone -> blood, k13,1 (1/h)") # Table 1: Bone emission 38.58
    lk_central_skin <- log(9.380); label("Uptake rate constant blood -> skin, k1,14 (1/h)") # Table 1: Skin uptake 9.380
    lk_skin_central <- log(27.58); label("Emission rate constant skin -> blood, k14,1 (1/h)") # Table 1: Skin emission 27.58

    # Table 1, lower part: alimentary-tract pathways, 1/h.
    lkbile <- log(4.947e-4); label("Transfer rate constant liver -> small-intestine contents, k3,8 (1/h)") # Table 1: Liver -> Sm. Intest. k3,8 = 4.947e-4
    lkst <- log(64.71); label("Transfer rate constant stomach -> small-intestine contents, k10,8 (1/h)") # Table 1: Stomach -> Sm. Intest. k10,8 = 64.71
    lk_intestine_colon <- log(3.447); label("Transfer rate constant small-intestine contents -> colon, k8,9 (1/h)") # Table 1: Sm. Intest. -> Colon k8,9 = 3.447
    lkfeces <- log(4.244e-3); label("Excretion rate constant colon -> faeces, kExc (1/h)") # Table 1: Colon -> Excretion kExc = 4.244e-3
  })
  model({
    k_central_tumor <- exp(lk_central_tumor)
    k_tumor_central <- exp(lk_tumor_central)
    k_central_liver <- exp(lk_central_liver)
    k_liver_central <- exp(lk_liver_central)
    k_central_spleen <- exp(lk_central_spleen)
    k_spleen_central <- exp(lk_spleen_central)
    k_central_kidney <- exp(lk_central_kidney)
    k_kidney_central <- exp(lk_kidney_central)
    k_central_heart <- exp(lk_central_heart)
    k_heart_central <- exp(lk_heart_central)
    k_central_lung <- exp(lk_central_lung)
    k_lung_central <- exp(lk_lung_central)
    k_central_intestine <- exp(lk_central_intestine)
    k_intestine_central <- exp(lk_intestine_central)
    k_central_colon <- exp(lk_central_colon)
    k_colon_central <- exp(lk_colon_central)
    k_central_stomach <- exp(lk_central_stomach)
    k_stomach_central <- exp(lk_stomach_central)
    k_central_brain <- exp(lk_central_brain)
    k_brain_central <- exp(lk_brain_central)
    k_central_muscle <- exp(lk_central_muscle)
    k_muscle_central <- exp(lk_muscle_central)
    k_central_bone <- exp(lk_central_bone)
    k_bone_central <- exp(lk_bone_central)
    k_central_skin <- exp(lk_central_skin)
    k_skin_central <- exp(lk_skin_central)
    kbile <- exp(lkbile)
    kst <- exp(lkst)
    k_intestine_colon <- exp(lk_intestine_colon)
    kfeces <- exp(lkfeces)

    # Equations 1-14 (state = amount of SPIONs, % of injected dose).
    # Eq. 1: blood receives every emission and loses every uptake.
    d/dt(central) <- k_tumor_central * tumor + k_liver_central * liver +
      k_spleen_central * spleen + k_kidney_central * kidney +
      k_heart_central * heart + k_lung_central * lung +
      k_intestine_central * intestine + k_colon_central * colon +
      k_stomach_central * stomach + k_brain_central * brain +
      k_muscle_central * muscle + k_bone_central * bone +
      k_skin_central * skin -
      (k_central_tumor + k_central_liver + k_central_spleen +
        k_central_kidney + k_central_heart + k_central_lung +
        k_central_intestine + k_central_colon + k_central_stomach +
        k_central_brain + k_central_muscle + k_central_bone +
        k_central_skin) * central
    d/dt(tumor) <- -k_tumor_central * tumor + k_central_tumor * central # Eq. 2
    d/dt(liver) <- -k_liver_central * liver + k_central_liver * central - kbile * liver # Eq. 3
    d/dt(spleen) <- -k_spleen_central * spleen + k_central_spleen * central # Eq. 4
    d/dt(kidney) <- -k_kidney_central * kidney + k_central_kidney * central # Eq. 5
    d/dt(heart) <- -k_heart_central * heart + k_central_heart * central # Eq. 6
    d/dt(lung) <- -k_lung_central * lung + k_central_lung * central # Eq. 7
    # Eq. 8: small-intestine contents
    d/dt(intestine) <- -k_intestine_central * intestine + k_central_intestine * central +
      kbile * liver - k_intestine_colon * intestine + kst * stomach
    # Eq. 9: colon
    d/dt(colon) <- -k_colon_central * colon + k_central_colon * central +
      k_intestine_colon * intestine - kfeces * colon
    d/dt(stomach) <- -k_stomach_central * stomach + k_central_stomach * central - kst * stomach # Eq. 10
    d/dt(brain) <- -k_brain_central * brain + k_central_brain * central # Eq. 11
    d/dt(muscle) <- -k_muscle_central * muscle + k_central_muscle * central # Eq. 12
    d/dt(bone) <- -k_bone_central * bone + k_central_bone * central # Eq. 13
    d/dt(skin) <- -k_skin_central * skin + k_central_skin * central # Eq. 14
    # Cumulative amount excreted by the kExc pathway; a bookkeeping sink with
    # no feedback, carried so the mass balance can be checked.
    d/dt(a_feces) <- kfeces * colon
  })
}
