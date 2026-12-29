Klapproth_2020_ferucarbotran_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, C57BL/6 with subcutaneous GL261 glioblastoma).",
    "Compartmental biodistribution model (reduced PBPK) of about 60 nm",
    "superparamagnetic iron oxide nanoparticles (99mTc-ferucarbotran) after an",
    "intravenous tail-vein bolus: blood exchanges first order with 14 body parts",
    "(tumor, liver, spleen, kidney, heart, lung, small-intestine contents, colon,",
    "stomach, brain, muscle, bone, skin, tail), plus an alimentary-tract chain",
    "liver -> small intestine, stomach -> small intestine, small intestine ->",
    "colon -> faeces. Same structure as the intratumoral Perimag model with an",
    "added tail (injection-site) compartment; rate constants refitted to ex vivo",
    "data at 24 h (Supplementary Table S1), with the skin constants carried from",
    "the intratumoral fit (Table 1). Deterministic; states are amounts in % of",
    "the injected dose."
  )
  reference <- paste(
    "Klapproth AP, Shevtsov M, Stangl S, Li WB, Multhoff G (2020). A new",
    "pharmacokinetic model describing the biodistribution of intravenously and",
    "intratumorally administered superparamagnetic iron oxide nanoparticles",
    "(SPIONs) in a GL261 xenograft glioblastoma model. Int J Nanomedicine",
    "15:4677-4689. doi:10.2147/IJN.S254745. Supplementary Table S1.",
    "Corrigendum: Int J Nanomedicine 2020;15:6067, doi:10.2147/IJN.S274126",
    "(corrected author list: Klapproth AP, Shevtsov M, Carter TJ, Stangl S,",
    "Chester K, Li WB, Multhoff G; the i.v. datasets are described as previously",
    "published supplementary datasets; no parameter values changed)."
  )
  vignette <- "Klapproth_2020_spion"
  units <- list(time = "h", dosing = "%ID", amount = "%ID")

  # Intravenous tail-vein bolus into blood.
  dosing <- "central"

  # The tail appears only in Supplementary Table S1 and Figure 3 (the
  # tail-vein injection site, measured ex vivo); the paper prints no equation
  # for it and it is not a registered compartment name.
  paper_specific_compartments <- c("tail")
  paper_specific_parameters <- c("lk_intestine_colon")

  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "99mTc-ferucarbotran", units = "%ID", specimen = "whole blood", verified = TRUE),
    tumor = list(analyte = "99mTc-ferucarbotran", units = "%ID", specimen = "tumor", verified = TRUE),
    liver = list(analyte = "99mTc-ferucarbotran", units = "%ID", specimen = "tissue", verified = TRUE),
    spleen = list(analyte = "99mTc-ferucarbotran", units = "%ID", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "99mTc-ferucarbotran", units = "%ID", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "99mTc-ferucarbotran", units = "%ID", specimen = "tissue", verified = TRUE),
    lung = list(analyte = "99mTc-ferucarbotran", units = "%ID", specimen = "tissue", verified = TRUE),
    intestine = list(analyte = "99mTc-ferucarbotran", units = "%ID", specimen = "faeces", verified = TRUE),
    colon = list(analyte = "99mTc-ferucarbotran", units = "%ID", specimen = "tissue", verified = TRUE),
    stomach = list(analyte = "99mTc-ferucarbotran", units = "%ID", specimen = "tissue", verified = TRUE),
    brain = list(analyte = "99mTc-ferucarbotran", units = "%ID", specimen = "tissue", verified = TRUE),
    muscle = list(analyte = "99mTc-ferucarbotran", units = "%ID", specimen = "tissue", verified = TRUE),
    bone = list(analyte = "99mTc-ferucarbotran", units = "%ID", specimen = "tissue", verified = TRUE),
    skin = list(analyte = "99mTc-ferucarbotran", units = "%ID", specimen = "tissue", verified = TRUE),
    tail = list(analyte = "99mTc-ferucarbotran", units = "%ID", specimen = "tissue", verified = TRUE),
    a_feces = list(analyte = "99mTc-ferucarbotran", units = "%ID", specimen = "faeces", verified = TRUE)
  )

  population <- list(
    species = "mouse (C57BL/6, subcutaneous GL261 glioblastoma)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "GL261 glioblastoma implanted subcutaneously",
    dose_range = "single intravenous tail-vein bolus of 99mTc-ferucarbotran (about 60 nm)",
    notes = paste(
      "Previously published supplementary biodistribution dataset (reference 39",
      "of the paper, per the corrigendum); the number of mice and the dose are",
      "not reported. Ex vivo organ counting at 24 h after injection (Methods",
      "'Biodistribution Analysis'). No skin data, so the skin rate constants",
      "were taken from the intratumoral fit."
    )
  )

  ini({
    # Supplementary Table S1: uptake k(1,X) and emission k(X,1) rate
    # constants, 1/h. Skin had no data and keeps the Table 1 values.
    lk_central_tumor <- log(0.7620); label("Uptake rate constant blood -> tumor, k1,2 (1/h)") # Table S1: Tumor uptake 0.7620
    lk_tumor_central <- log(18.06); label("Emission rate constant tumor -> blood, k2,1 (1/h)") # Table S1: Tumor emission 18.06
    lk_central_liver <- log(571.7); label("Uptake rate constant blood -> liver, k1,3 (1/h)") # Table S1: Liver uptake 571.7
    lk_liver_central <- log(1.462); label("Emission rate constant liver -> blood, k3,1 (1/h)") # Table S1: Liver emission 1.462
    lk_central_spleen <- log(1.646); label("Uptake rate constant blood -> spleen, k1,4 (1/h)") # Table S1: Spleen uptake 1.646
    lk_spleen_central <- log(7.227e-2); label("Emission rate constant spleen -> blood, k4,1 (1/h)") # Table S1: Spleen emission 7.227e-2
    lk_central_kidney <- log(16.32); label("Uptake rate constant blood -> kidney, k1,5 (1/h)") # Table S1: Kidney uptake 16.32
    lk_kidney_central <- log(221.7); label("Emission rate constant kidney -> blood, k5,1 (1/h)") # Table S1: Kidney emission 221.7
    lk_central_heart <- log(9.866); label("Uptake rate constant blood -> heart, k1,6 (1/h)") # Table S1: Heart uptake 9.866
    lk_heart_central <- log(192.5); label("Emission rate constant heart -> blood, k6,1 (1/h)") # Table S1: Heart emission 192.5
    lk_central_lung <- log(609.8); label("Uptake rate constant blood -> lung, k1,7 (1/h)") # Table S1: Lung uptake 609.8
    lk_lung_central <- log(209.0); label("Emission rate constant lung -> blood, k7,1 (1/h)") # Table S1: Lung emission 209.0
    lk_central_intestine <- log(0.1167); label("Uptake rate constant blood -> small-intestine contents, k1,8 (1/h)") # Table S1: Small Intestine uptake 0.1167
    lk_intestine_central <- log(11.20); label("Emission rate constant small-intestine contents -> blood, k8,1 (1/h)") # Table S1: Small Intestine emission 11.20
    lk_central_colon <- log(0.8175); label("Uptake rate constant blood -> colon, k1,9 (1/h)") # Table S1: Colon uptake 0.8175
    lk_colon_central <- log(3.151e3); label("Emission rate constant colon -> blood, k9,1 (1/h)") # Table S1: Colon emission 3.151e3
    lk_central_stomach <- log(12.70); label("Uptake rate constant blood -> stomach, k1,10 (1/h)") # Table S1: Stomach uptake 12.70
    lk_stomach_central <- log(287.7); label("Emission rate constant stomach -> blood, k10,1 (1/h)") # Table S1: Stomach emission 287.7
    lk_central_brain <- log(1.437); label("Uptake rate constant blood -> brain, k1,11 (1/h)") # Table S1: Brain uptake 1.437
    lk_brain_central <- log(9.102); label("Emission rate constant brain -> blood, k11,1 (1/h)") # Table S1: Brain emission 9.102
    lk_central_muscle <- log(23.72); label("Uptake rate constant blood -> muscle, k1,12 (1/h)") # Table S1: Muscle uptake 23.72
    lk_muscle_central <- log(18.06); label("Emission rate constant muscle -> blood, k12,1 (1/h)") # Table S1: Muscle emission 18.06
    lk_central_bone <- log(3.409); label("Uptake rate constant blood -> bone, k1,13 (1/h)") # Table S1: Bone uptake 3.409
    lk_bone_central <- log(0.3710); label("Emission rate constant bone -> blood, k13,1 (1/h)") # Table S1: Bone emission 0.3710
    lk_central_skin <- fixed(log(9.380)); label("Uptake rate constant blood -> skin, k1,14 (1/h)") # Not in Table S1; taken from Table 1 Skin uptake 9.380 (Results: 'the previous uptake parameters from K for the skin could be used')
    lk_skin_central <- fixed(log(27.58)); label("Emission rate constant skin -> blood, k14,1 (1/h)") # Not in Table S1; taken from Table 1 Skin emission 27.58
    lk_central_tail <- log(3.503); label("Uptake rate constant blood -> tail (1/h)") # Table S1: Tail uptake 3.503
    lk_tail_central <- log(4.283); label("Emission rate constant tail -> blood (1/h)") # Table S1: Tail emission 4.283

    # Supplementary Table S1, lower part: alimentary-tract pathways, 1/h.
    lkbile <- log(1.722); label("Transfer rate constant liver -> small-intestine contents, k3,8 (1/h)") # Table S1: Liver -> Sm. Intest. k3,8 = 1.722
    lkst <- log(82.52); label("Transfer rate constant stomach -> small-intestine contents, k10,8 (1/h)") # Table S1: Stomach -> Sm. Intest. k10,8 = 82.52
    lk_intestine_colon <- log(748.6); label("Transfer rate constant small-intestine contents -> colon, k8,9 (1/h)") # Table S1: Sm. Intest. -> Colon k8,9 = 748.6
    lkfeces <- log(36.12); label("Excretion rate constant colon -> faeces, kExc (1/h)") # Table S1: Colon -> Excretion kExc = 36.12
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
    k_central_tail <- exp(lk_central_tail)
    k_tail_central <- exp(lk_tail_central)
    kbile <- exp(lkbile)
    kst <- exp(lkst)
    k_intestine_colon <- exp(lk_intestine_colon)
    kfeces <- exp(lkfeces)

    # Equations 1-14 (state = amount of SPIONs, % of injected dose), plus the
    # tail. Eq. 1: blood receives every emission and loses every uptake.
    d/dt(central) <- k_tumor_central * tumor + k_liver_central * liver +
      k_spleen_central * spleen + k_kidney_central * kidney +
      k_heart_central * heart + k_lung_central * lung +
      k_intestine_central * intestine + k_colon_central * colon +
      k_stomach_central * stomach + k_brain_central * brain +
      k_muscle_central * muscle + k_bone_central * bone +
      k_skin_central * skin + k_tail_central * tail -
      (k_central_tumor + k_central_liver + k_central_spleen +
        k_central_kidney + k_central_heart + k_central_lung +
        k_central_intestine + k_central_colon + k_central_stomach +
        k_central_brain + k_central_muscle + k_central_bone +
        k_central_skin + k_central_tail) * central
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
    # Tail: no printed equation; the generic blood <-> systemic-part exchange
    # of Figure 1B with the Table S1 tail constants.
    d/dt(tail) <- -k_tail_central * tail + k_central_tail * central
    # Cumulative amount excreted by the kExc pathway (bookkeeping sink).
    d/dt(a_feces) <- kfeces * colon
  })
}
