Parrot_2025_silica_cdots_human <- function() {
  description <- "Human. mPBPK. Six-compartment minimal physiologically based pharmacokinetic model (plasma, mononuclear phagocyte system [MPS; liver + spleen], lungs, kidneys, rest-of-body, plus a urine mass accumulator) for the whole-body biodistribution of Cornell dots (124I-cRGDY-PEG-C dots; ultrasmall ~6 nm non-porous Stober silica spheres functionalised with cRGDY peptide, PEG and Cy5) following a single intravenous dose, calibrated to human biodistribution data (Parrot 2025). The mouse mPBPK model was allometrically scaled to a 70 kg human and recalibrated. Distribution is perfusion-limited with an organ-specific unbound fraction governing back-transfer to plasma; the bound renal fraction is excreted into urine by a first-order rate constant. Unlike the mouse model there is no MPS-to-faeces excretion route (six compartments in humans versus seven in mice; Figure 3). Concentrations are in percent injected dose per gram (%ID/g); the model is dose-normalised (100 %ID injected into plasma)."
  reference <- "Parrot M, Cave J, Pelaez M, Ghandehari H, Dogra P, Yellepeddi V (2025). Prediction of silica nanoparticle biodistribution using a calibrated physiologically based model: Unbound fraction and elimination rate constants for the kidneys and phagocytosis identified as major determinants. Int J Clin Pharmacol Ther 63(12):584-600. doi:10.5414/CP204837."
  vignette <- "Parrot_2025_silica_nanoparticles"
  units <- list(time = "h", dosing = "%ID", concentration = "%ID/g")
  dosing <- "plasma"

  compartmentData <- list(
    plasma = list(analyte = "silica nanoparticles", units = "%ID", specimen = "plasma", verified = TRUE),
    mps = list(analyte = "silica nanoparticles", units = "%ID", specimen = "tissue", verified = TRUE),
    lung = list(analyte = "silica nanoparticles", units = "%ID", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "silica nanoparticles", units = "%ID", specimen = "tissue", verified = TRUE),
    other = list(analyte = "silica nanoparticles", units = "%ID", specimen = "tissue", verified = TRUE),
    urine = list(analyte = "silica nanoparticles", units = "%ID", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 5L,
    n_studies = 1L,
    disease_state = "metastatic melanoma / malignant brain tumour (Cornell dots first-in-human microdosing PET study)",
    dose_range = "single intravenous microdose of 185 MBq (~3.4-6.7 nmol) 124I-cRGDY-PEG-C dots (dose-normalised to 100 %ID in this model)",
    notes = paste(
      "Human C-dots biodistribution from PET imaging at 3, 24 and 72 h",
      "(Parrot 2025 ref 33); plasma, MPS, lung, kidney (%ID/g) and urine (%ID).",
      "Mouse mPBPK model allometrically scaled (rate constants by BW^-0.25,",
      "BWh = 70 kg, BWm = 0.02 kg) then recalibrated to the human data by least",
      "squares. Table 3 reports a scaled ke,mps = 0.452 /h for C dots, but the",
      "human model has six compartments with no MPS-to-faeces excretion route",
      "(Figure 3 plots plasma, MPS, lungs, kidneys, rest-of-body and urine, no",
      "feces); only this structure reproduces the retained-tissue, urine-only",
      "human profiles, so lkel_mps is not part of the human model()."
    )
  )

  ini({
    # Physiological constants held fixed from the literature (Parrot 2025
    # Table 2, human column; refs 37-41 and laboratory data).
    lvc <- fixed(log(3000))
    label("Plasma volume (mL)")
    # Table 2 (human column): Vp
    lv_mps <- fixed(log(1882))
    label("MPS (liver + spleen) volume (mL)")
    # Table 2 (human column): Vmps
    lv_lung <- fixed(log(1170))
    label("Lungs volume (mL)")
    # Table 2 (human column): Vlu
    lv_kidney <- fixed(log(280))
    label("Kidneys volume (mL)")
    # Table 2 (human column): Vk
    lv_other <- fixed(log(38453.9))
    label("Rest-of-body volume (mL)")
    # Table 2 (human column): V0
    lq_lung <- fixed(log(330000))
    label("Lungs blood flow (mL/h)")
    # Table 2 (human column): blood flow through lungs
    lq_kidney <- fixed(log(74400))
    label("Kidneys blood flow (mL/h)")
    # Table 2 (human column): blood flow through kidneys

    # Parameters fitted by nonlinear least squares (Parrot 2025 Table 3, C dots).
    # ke,mps (Table 3 C dots = 0.452 /h) is reported but not used: the human
    # six-compartment model has no MPS-to-faeces excretion route (see notes).
    lq_mps <- log(80854)
    label("MPS blood flow (mL/h)")
    # Table 3 (C dots): Q_mps
    lq_other <- log(165380)
    label("Rest-of-body blood flow (mL/h)")
    # Table 3 (C dots): Q_0
    fu_lung <- 0.889
    label("Unbound fraction in lungs (unitless)")
    # Table 3 (C dots): f_lu
    fu_mps <- 0.155
    label("Unbound fraction in MPS (unitless)")
    # Table 3 (C dots): f_mps
    fu_kidney <- 0.078
    label("Unbound fraction in kidneys (unitless)")
    # Table 3 (C dots): f_k
    fu_other <- 0.964
    label("Unbound fraction in rest of body (unitless)")
    # Table 3 (C dots): f_0
    kurine <- 2.67e-04
    label("Kidney-to-urine excretion rate constant (1/h)")
    # Table 3 (C dots): ke,k

    addSd <- fixed(0)
    label("Additive residual error; deterministic least-squares fit to mean biodistribution data, magnitude not reported (not stated)")
    # Methods: model fitted to mean data by nonlinear least squares; no residual error model reported
  })

  model({
    # Tissue concentrations (%ID/mL, ~ %ID/g at unit tissue density) from the
    # compartment amounts (%ID); Parrot 2025 Eq. 1-5.
    vc <- exp(lvc)
    v_mps <- exp(lv_mps)
    v_lung <- exp(lv_lung)
    v_kidney <- exp(lv_kidney)
    v_other <- exp(lv_other)
    q_lung <- exp(lq_lung)
    q_kidney <- exp(lq_kidney)
    q_mps <- exp(lq_mps)
    q_other <- exp(lq_other)

    cplasma <- plasma / vc
    cmps <- mps / v_mps
    clung <- lung / v_lung
    ckidney <- kidney / v_kidney
    cother <- other / v_other

    # Perfusion-limited distribution: influx Q_i * Cp and unbound-fraction
    # back-flux fu_i * Q_i * C_i for each organ. Renal elimination of the bound
    # fraction (1 - fu_kidney) * kurine * kidney accumulates in urine. The human
    # model has no MPS-to-faeces route (Parrot 2025 Figure 3; six compartments).
    d/dt(plasma) <- fu_mps * q_mps * cmps - q_mps * cplasma +
      fu_kidney * q_kidney * ckidney - q_kidney * cplasma +
      fu_lung * q_lung * clung - q_lung * cplasma +
      fu_other * q_other * cother - q_other * cplasma
    d/dt(mps) <- q_mps * cplasma - fu_mps * q_mps * cmps
    d/dt(lung) <- q_lung * cplasma - fu_lung * q_lung * clung
    d/dt(kidney) <- q_kidney * cplasma - fu_kidney * q_kidney * ckidney -
      (1 - fu_kidney) * kurine * kidney
    d/dt(other) <- q_other * cplasma - fu_other * q_other * cother
    d/dt(urine) <- (1 - fu_kidney) * kurine * kidney

    # Canonical observation is the plasma concentration. The organ
    # concentrations (cmps, clung, ckidney, cother) and cumulative urine (%ID)
    # are returned as additional rxode2 output columns.
    Cc <- cplasma
    Cc ~ add(addSd)
  })
}
