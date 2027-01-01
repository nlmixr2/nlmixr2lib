Klapproth_2020_perimag_iv_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, tumor-free C57BL/6). Compartmental biodistribution",
    "model (reduced PBPK) of 130 nm superparamagnetic iron oxide dextran",
    "nanoparticles (89Zr-Perimag-COOH) after an intravenous tail-vein bolus:",
    "blood exchanges first order with 12 body parts (liver, spleen, kidney,",
    "heart, lung, small-intestine contents, colon, stomach, brain, muscle, bone,",
    "skin), plus an alimentary-tract chain liver -> small intestine, stomach ->",
    "small intestine, small intestine -> colon -> faeces. Same structure as the",
    "intratumoral model without the tumor compartment; rate constants refitted",
    "to ex vivo data at 80 min and 24 h (Supplementary Table S2), with the heart",
    "and skin constants carried from the intratumoral fit (Table 1).",
    "Deterministic; states are amounts in % of the injected dose."
  )
  reference <- paste(
    "Klapproth AP, Shevtsov M, Stangl S, Li WB, Multhoff G (2020). A new",
    "pharmacokinetic model describing the biodistribution of intravenously and",
    "intratumorally administered superparamagnetic iron oxide nanoparticles",
    "(SPIONs) in a GL261 xenograft glioblastoma model. Int J Nanomedicine",
    "15:4677-4689. doi:10.2147/IJN.S254745. Supplementary Table S2.",
    "Corrigendum: Int J Nanomedicine 2020;15:6067, doi:10.2147/IJN.S274126",
    "(corrected author list: Klapproth AP, Shevtsov M, Carter TJ, Stangl S,",
    "Chester K, Li WB, Multhoff G; the i.v. datasets are described as previously",
    "published supplementary datasets; no parameter values changed)."
  )
  vignette <- "Klapproth_2020_spion"
  units <- list(time = "h", dosing = "%ID", amount = "%ID")

  # Intravenous tail-vein bolus into blood.
  dosing <- "central"

  covariateData <- list()

  paper_specific_parameters <- c("lk_intestine_colon")

  compartmentData <- list(
    central = list(
      analyte = "89Zr-Perimag-COOH iron oxide nanoparticle",
      units = "%ID",
      specimen = "whole blood",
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
    species = "mouse (C57BL/6, tumor-free)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "healthy (tumor-free)",
    dose_range = "single intravenous tail-vein bolus of 89Zr-Perimag-COOH (130 nm)",
    notes = paste(
      "Previously published supplementary biodistribution dataset (reference 39",
      "of the paper, per the corrigendum); the number of mice is not reported.",
      "Ex vivo organ counting at 80 min and 24 h after injection (Results,",
      "'Intravenously Injected SPIONs'). No heart or skin data, so those rate",
      "constants were taken from the intratumoral fit. The PET/CT Methods give",
      "1.76 mg Fe/kg in 100 uL as the intravenous 89Zr-Perimag-COOH dose."
    )
  )

  ini({
    # Supplementary Table S2: uptake k(1,X) and emission k(X,1) rate
    # constants, 1/h. Heart and skin had no data and keep the Table 1 values.
    lk_central_liver <- log(10.43); label("Uptake rate constant blood -> liver, k1,3 (1/h)") # Table S2: Liver uptake 10.43
    lk_liver_central <- log(0.1244); label("Emission rate constant liver -> blood, k3,1 (1/h)") # Table S2: Liver emission 0.1244
    lk_central_spleen <- log(1.555); label("Uptake rate constant blood -> spleen, k1,4 (1/h)") # Table S2: Spleen uptake 1.555
    lk_spleen_central <- log(0.1833); label("Emission rate constant spleen -> blood, k4,1 (1/h)") # Table S2: Spleen emission 0.1833
    lk_central_kidney <- log(2.554); label("Uptake rate constant blood -> kidney, k1,5 (1/h)") # Table S2: Kidney uptake 2.554
    lk_kidney_central <- log(15.74); label("Emission rate constant kidney -> blood, k5,1 (1/h)") # Table S2: Kidney emission 15.74
    lk_central_heart <- fixed(log(2.416)); label("Uptake rate constant blood -> heart, k1,6 (1/h)") # Not in Table S2; taken from Table 1 Heart uptake 2.416 (Results: 'the already found parameters were again adopted from K')
    lk_heart_central <- fixed(log(490.5)); label("Emission rate constant heart -> blood, k6,1 (1/h)") # Not in Table S2; taken from Table 1 Heart emission 490.5
    lk_central_lung <- log(34.97); label("Uptake rate constant blood -> lung, k1,7 (1/h)") # Table S2: Lung uptake 34.97
    lk_lung_central <- log(96.40); label("Emission rate constant lung -> blood, k7,1 (1/h)") # Table S2: Lung emission 96.40
    lk_central_intestine <- log(4.089e-2); label("Uptake rate constant blood -> small-intestine contents, k1,8 (1/h)") # Table S2: Small Intestine uptake 4.089e-2
    lk_intestine_central <- log(24.24); label("Emission rate constant small-intestine contents -> blood, k8,1 (1/h)") # Table S2: Small Intestine emission 24.24
    lk_central_colon <- log(37.17); label("Uptake rate constant blood -> colon, k1,9 (1/h)") # Table S2: Colon uptake 37.17
    lk_colon_central <- log(294.2); label("Emission rate constant colon -> blood, k9,1 (1/h)") # Table S2: Colon emission 294.2
    lk_central_stomach <- log(17.74); label("Uptake rate constant blood -> stomach, k1,10 (1/h)") # Table S2: Stomach uptake 17.74
    lk_stomach_central <- log(206.3); label("Emission rate constant stomach -> blood, k10,1 (1/h)") # Table S2: Stomach emission 206.3
    lk_central_brain <- log(2.435); label("Uptake rate constant blood -> brain, k1,11 (1/h)") # Table S2: Brain uptake 2.435
    lk_brain_central <- log(166.5); label("Emission rate constant brain -> blood, k11,1 (1/h)") # Table S2: Brain emission 166.5
    lk_central_muscle <- log(20.20); label("Uptake rate constant blood -> muscle, k1,12 (1/h)") # Table S2: Muscle uptake 20.20
    lk_muscle_central <- log(9.050); label("Emission rate constant muscle -> blood, k12,1 (1/h)") # Table S2: Muscle emission 9.050
    lk_central_bone <- log(0.9360); label("Uptake rate constant blood -> bone, k1,13 (1/h)") # Table S2: Bone uptake 0.9360
    lk_bone_central <- log(9.164e-2); label("Emission rate constant bone -> blood, k13,1 (1/h)") # Table S2: Bone emission 9.164e-2
    lk_central_skin <- fixed(log(9.380)); label("Uptake rate constant blood -> skin, k1,14 (1/h)") # Not in Table S2; taken from Table 1 Skin uptake 9.380
    lk_skin_central <- fixed(log(27.58)); label("Emission rate constant skin -> blood, k14,1 (1/h)") # Not in Table S2; taken from Table 1 Skin emission 27.58

    # Supplementary Table S2, lower part: alimentary-tract pathways, 1/h.
    lkbile <- log(0.1347); label("Transfer rate constant liver -> small-intestine contents, k3,8 (1/h)") # Table S2: Liver -> Sm. Intest. k3,8 = 0.1347
    lkst <- log(115.5); label("Transfer rate constant stomach -> small-intestine contents, k10,8 (1/h)") # Table S2: Stomach -> Sm. Intest. k10,8 = 115.5
    lk_intestine_colon <- log(6.403); label("Transfer rate constant small-intestine contents -> colon, k8,9 (1/h)") # Table S2: Sm. Intest. -> Colon k8,9 = 6.403
    lkfeces <- log(1.029); label("Excretion rate constant colon -> faeces, kExc (1/h)") # Table S2: Colon -> Excretion kExc = 1.029
  })
  model({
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

    # Equations 1 and 3-14 of the paper (tumor-free mice, so Eq. 2 and the
    # tumor terms of Eq. 1 are absent). State = amount, % of injected dose.
    d/dt(central) <- k_liver_central * liver +
      k_spleen_central * spleen + k_kidney_central * kidney +
      k_heart_central * heart + k_lung_central * lung +
      k_intestine_central * intestine + k_colon_central * colon +
      k_stomach_central * stomach + k_brain_central * brain +
      k_muscle_central * muscle + k_bone_central * bone +
      k_skin_central * skin -
      (k_central_liver + k_central_spleen +
        k_central_kidney + k_central_heart + k_central_lung +
        k_central_intestine + k_central_colon + k_central_stomach +
        k_central_brain + k_central_muscle + k_central_bone +
        k_central_skin) * central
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
    # Cumulative amount excreted by the kExc pathway (bookkeeping sink).
    d/dt(a_feces) <- kfeces * colon
  })
}
