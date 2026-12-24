Parrot_2025_silica_stober_mouse <- function() {
  description <- "Preclinical (mouse). mPBPK. Seven-compartment minimal physiologically based pharmacokinetic model (plasma, mononuclear phagocyte system [MPS; liver + spleen], lungs, kidneys, rest-of-body, plus urine and faeces mass accumulators) for the whole-body biodistribution of a non-porous Stober silica nanosphere (Stober; 115 nm, highly negative zeta potential, no surface modification) following a single intravenous dose, calibrated to mouse biodistribution data (Parrot 2025). Distribution is perfusion-limited with an organ-specific unbound fraction governing back-transfer to plasma; the bound fraction is excreted from the MPS into faeces and from the kidneys into urine by first-order rate constants. Concentrations are in percent injected dose per gram (%ID/g); the model is dose-normalised (100 %ID injected into plasma)."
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
    urine = list(analyte = "silica nanoparticles", units = "%ID", specimen = "urine", verified = TRUE),
    a_feces = list(analyte = "silica nanoparticles", units = "%ID", specimen = "faeces", verified = TRUE)
  )

  population <- list(
    species = "mouse",
    n_subjects = 5L,
    n_studies = 1L,
    disease_state = "healthy",
    dose_range = "single 20 mg/kg intravenous bolus via the lateral tail vein (dose-normalised to 100 %ID in this model)",
    notes = paste(
      "Biodistribution of 125I-radiolabelled silica nanoparticles in mice;",
      "plasma, liver, spleen, lung and kidney concentrations (%ID/g) and",
      "urine/feces (%ID) sampled at 5 min, 30 min, 2 h, 24 h and 72 h.",
      "Mean of n = 5 mice (individual data not available); digitised plasma",
      "data and tabulated organ data from Parrot 2025 ref 31. The MPS",
      "compartment lumps liver and spleen."
    )
  )

  ini({
    # Physiological constants held fixed from the literature (Parrot 2025
    # Table 2, mouse column; refs 37-41 and laboratory data).
    lvc <- fixed(log(1.7))
    label("Plasma volume (mL)")
    # Table 2 (mouse column): Vp
    lv_mps <- fixed(log(1.56))
    label("MPS (liver + spleen) volume (mL)")
    # Table 2 (mouse column): Vmps
    lv_lung <- fixed(log(0.514))
    label("Lungs volume (mL)")
    # Table 2 (mouse column): Vlu
    lv_kidney <- fixed(log(0.496))
    label("Kidneys volume (mL)")
    # Table 2 (mouse column): Vk
    lv_other <- fixed(log(13.2))
    label("Rest-of-body volume (mL)")
    # Table 2 (mouse column): V0
    lq_lung <- fixed(log(667))
    label("Lungs blood flow (mL/h)")
    # Table 2 (mouse column): blood flow through lungs
    lq_kidney <- fixed(log(78))
    label("Kidneys blood flow (mL/h)")
    # Table 2 (mouse column): blood flow through kidneys

    # Parameters fitted by nonlinear least squares (Parrot 2025 Table 3, Stober).
    lq_mps <- log(35.6)
    label("MPS blood flow (mL/h)")
    # Table 3 (Stober): Q_mps
    lq_other <- log(84.858)
    label("Rest-of-body blood flow (mL/h)")
    # Table 3 (Stober): Q_0
    fu_lung <- 0.478
    label("Unbound fraction in lungs (unitless)")
    # Table 3 (Stober): f_lu
    fu_mps <- 0.002
    label("Unbound fraction in MPS (unitless)")
    # Table 3 (Stober): f_mps
    fu_kidney <- 0.541
    label("Unbound fraction in kidneys (unitless)")
    # Table 3 (Stober): f_k
    fu_other <- 0.019
    label("Unbound fraction in rest of body (unitless)")
    # Table 3 (Stober): f_0
    lkel_mps <- log(0.003)
    label("MPS-to-faeces excretion rate constant (1/h)")
    # Table 3 (Stober): ke,mps
    kurine <- 15.4
    label("Kidney-to-urine excretion rate constant (1/h)")
    # Table 3 (Stober): ke,k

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
    kel_mps <- exp(lkel_mps)

    cplasma <- plasma / vc
    cmps <- mps / v_mps
    clung <- lung / v_lung
    ckidney <- kidney / v_kidney
    cother <- other / v_other

    # Perfusion-limited distribution: influx Q_i * Cp, unbound-fraction back-flux
    # fu_i * Q_i * C_i, and first-order excretion of the bound fraction
    # (1 - fu_i) * k_i * A_i from MPS (to feces) and kidneys (to urine).
    # Parrot 2025 Eq. 1-7 and Fig. 1.
    d/dt(plasma) <- fu_mps * q_mps * cmps - q_mps * cplasma +
      fu_kidney * q_kidney * ckidney - q_kidney * cplasma +
      fu_lung * q_lung * clung - q_lung * cplasma +
      fu_other * q_other * cother - q_other * cplasma
    d/dt(mps) <- q_mps * cplasma - fu_mps * q_mps * cmps - (1 - fu_mps) * kel_mps * mps
    d/dt(lung) <- q_lung * cplasma - fu_lung * q_lung * clung
    d/dt(kidney) <- q_kidney * cplasma - fu_kidney * q_kidney * ckidney -
      (1 - fu_kidney) * kurine * kidney
    d/dt(other) <- q_other * cplasma - fu_other * q_other * cother
    d/dt(urine) <- (1 - fu_kidney) * kurine * kidney
    d/dt(a_feces) <- (1 - fu_mps) * kel_mps * mps

    # Canonical observation is the plasma concentration. The organ
    # concentrations (cmps, clung, ckidney, cother) and cumulative excreta
    # (urine, a_feces, %ID) are returned as additional rxode2 output columns.
    Cc <- cplasma
    Cc ~ add(addSd)
  })
}
