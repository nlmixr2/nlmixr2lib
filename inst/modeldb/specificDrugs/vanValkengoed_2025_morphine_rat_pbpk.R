vanValkengoed_2025_morphine_rat_pbpk <- function() {
  description <- paste(
    "PBPK (rat CNS, LeiCNS-PK3.4). Mechanistic brain-distribution model that",
    "predicts rat brain extracellular-fluid (brainECF) PK of the",
    "P-glycoprotein substrate morphine from in vitro transwell transport data.",
    "An empirical three-compartment plasma model acts as a forcing function",
    "(brain uptake does not deplete plasma, as published) and feeds a brain",
    "microvascular compartment by cerebral blood flow; drug then crosses the",
    "blood-brain barrier into brainECF by a single passive clearance",
    "(CLpassive, derived from the in vitro apparent permeability Papp) and is",
    "pumped back out by an explicit P-glycoprotein efflux clearance (CLPgp,",
    "derived from the in vitro corrected efflux ratio ERc and an",
    "in-vitro-to-in-vivo relative expression factor REF). brainECF exchanges",
    "with a phospholipid brain-cell-membrane compartment (non-specific binding,",
    "octanol-water partitioning), brain intracellular fluid and an acidic",
    "lysosomal compartment (pH trapping), and drains through four",
    "cerebrospinal-fluid compartments (lateral ventricle, third+fourth",
    "ventricle, cisterna magna, subarachnoid space) back to the microvasculature.",
    "pH-dependent ionization gates every transcellular transfer. All",
    "concentrations are unbound. Deterministic forward prediction: no",
    "between-animal variability and no residual-error model (the paper reports",
    "neither; it evaluates typical-value predictions against microdialysis",
    "data). The structural CNS PBPK is LeiCNS-PK3.0 (Saleh 2021); LeiCNS-PK3.4",
    "merges transcellular+paracellular BBB diffusion into one CLpassive and",
    "replaces the asymmetry-factor active-transport term at the BBB by the",
    "explicit CLPgp. Parameterized for morphine; other drugs reuse the",
    "structure with their own plasma PK, physicochemistry and transport inputs",
    "(see the vignette)."
  )
  reference <- paste(
    "van Valkengoed DW, Hirasawa M, Rottschafer V, de Lange ECM. Reliability of",
    "in vitro data for the mechanistic prediction of brain extracellular fluid",
    "pharmacokinetics of P-glycoprotein substrates in vivo; are we scaling",
    "correctly? J Pharmacokinet Pharmacodyn. 2025;52(1):11.",
    "doi:10.1007/s10928-025-09963-w. PMCID: PMC11807079.",
    "The brainECF differential equation is Eq. 4; CLpassive, CLPgp and REF are",
    "Eqs. 1-3; morphine plasma PK is Table 2; dosing is Table 1; in vitro",
    "transport (Papp, ERc) is Table 3; in vitro and in vivo P-gp expression are",
    "Table 4 and Supplementary Tables 2-3; drug physicochemistry and rat CNS",
    "physiology are Supplementary Table 1. The inherited LeiCNS-PK3.0 structure",
    "(brain cell membrane, lysosome, CSF compartments, pH-partition factors,",
    "octanol-water membrane clearances, Daq/P0/Qp/Qt forms) is Saleh MAA, Loo",
    "CF, Elassaiss-Schaap J, de Lange ECM. J Pharmacokinet Pharmacodyn.",
    "2021;48(5):725-741. doi:10.1007/s10928-021-09768-7 (PMCID: PMC8405486),",
    "main text and Supplementary Table 2."
  )
  vignette <- "vanValkengoed_2025_leicns_pk34_brain_pgp"

  units <- list(time = "min", dosing = "ng", concentration = "ng/mL")

  # No covariates are used in the packaged morphine prediction. (In the paper's
  # passive-diffusion validation, paliperidone is co-administered with the P-gp
  # inhibitor tariquidar; in LeiCNS-PK3.4 that is encoded by setting CLPgp to 0
  # rather than by a covariate, so none is declared here.)

  dosing <- c("central") # morphine IV infusion into plasma (Table 1)

  paper_specific_parameters <- c(
    "ratio_efflux_corrected",
    "f_sa_bcsfb_para",
    "f_sa_trans",
    "pgp_vitro",
    "pgp_vivo",
    "ph_lyso",
    "ph_mv",
    "f_phospholipid_brain",
    "width_bbb"
  )

  compartmentData <- list(
    central = list(analyte = "morphine", units = "ng", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "morphine", units = "ng", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "morphine", units = "ng", specimen = "tissue", verified = TRUE),
    brain_vascular = list(analyte = "morphine", units = "ng", specimen = "plasma", verified = TRUE),
    brain_ecf = list(analyte = "morphine", units = "ng", specimen = "brain ISF", verified = TRUE),
    brain_cell_membrane = list(analyte = "morphine", units = "ng", specimen = "tissue", verified = TRUE),
    brain_icf = list(analyte = "morphine", units = "ng", specimen = "tissue", verified = TRUE),
    brain_lysosome = list(analyte = "morphine", units = "ng", specimen = "tissue", verified = TRUE),
    brain_csf_lv = list(analyte = "morphine", units = "ng", specimen = "CSF", verified = TRUE),
    brain_csf_tfv = list(analyte = "morphine", units = "ng", specimen = "CSF", verified = TRUE),
    brain_csf_cm = list(analyte = "morphine", units = "ng", specimen = "CSF", verified = TRUE),
    brain_csf_sas = list(analyte = "morphine", units = "ng", specimen = "CSF", verified = TRUE)
  )

  population <- list(
    species = "rat",
    n_subjects = NA_integer_,
    n_studies = 1,
    weight_median = "0.25 kg",
    disease_state = "healthy",
    dose_range = "morphine 40 mg/kg IV over 10 min (Table 1)",
    regions = "Netherlands (Leiden University)",
    notes = paste(
      "LeiCNS-PK3.4 predicts a typical 0.25 kg rat (Table 1 footnote). In vivo",
      "brainECF microdialysis morphine data used for evaluation are from",
      "Yamamoto et al. 2017 (van Valkengoed reference 43). Plasma morphine data",
      "are total concentrations, corrected for plasma protein binding in the",
      "model via the unbound fraction fup (Eq. 4)."
    )
  )

  ini({
    # ===================================================================
    # Empirical plasma PK -- morphine, van Valkengoed Table 2 ('Morphine (2)',
    # from Yamamoto et al. 2017). Three-compartment, clearances in mL/min,
    # volumes in mL. Fixed: taken from the cited plasma model, not estimated.
    # ===================================================================
    lcl <- fixed(log(22.6))
    label("Plasma clearance (mL/min)") # Table 2 morphine CLcen 22.6
    lvc <- fixed(log(152))
    label("Central (plasma) volume (mL)") # Table 2 morphine Vcen 152
    lq <- fixed(log(30.8))
    label("Intercompartmental clearance to peripheral1 (mL/min)") # Table 2 morphine Qcen-per1 30.8
    lvp <- fixed(log(530))
    label("Peripheral1 volume (mL)") # Table 2 morphine Vper1 530
    lq2 <- fixed(log(7.2))
    label("Intercompartmental clearance to peripheral2 (mL/min)") # Table 2 morphine Qcen-per2 7.2
    lvp2 <- fixed(log(1200))
    label("Peripheral2 volume (mL)") # Table 2 morphine Vper2 1200

    # ===================================================================
    # Drug physicochemistry -- morphine, van Valkengoed Supplementary Table 1
    # ===================================================================
    mw <- fixed(285.3)
    label("Molecular weight (g/mol)") # Suppl. Table 1 morphine MW 285.3
    logp <- fixed(0.99)
    label("Octanol-water log partition coefficient (unitless)") # Suppl. Table 1 morphine logP 0.99
    pka <- fixed(9.63)
    label("Strongest acidic pKa (unitless)") # Suppl. Table 1 morphine pKa 9.63 (Kauffman 1975)
    pkb <- fixed(7.93)
    label("Strongest basic pKb (unitless)") # Suppl. Table 1 morphine pKb 7.93 (Kauffman 1975)
    fu <- fixed(0.83)
    label("Unbound fraction in plasma (fraction)") # Suppl. Table 1 morphine fup 0.83 (Yamamoto 2017)

    # ===================================================================
    # In vitro transport inputs -- morphine Caco-2, van Valkengoed Table 3
    # (Crowe 2002, cyclosporine-A inhibited) and P-gp expression Table 4 /
    # Suppl. Tables 2-3.
    # ===================================================================
    papp <- fixed(2.08)
    label("In vitro apparent A-to-B permeability with P-gp inhibition, x10^-6 cm/s (unitless)") # Table 3 morphine Caco-2 Papp,A:B[I] 2.08 (Crowe 2002)
    ratio_efflux_corrected <- fixed(1.6)
    label("In vitro corrected efflux ratio (unitless)") # Table 3 morphine Caco-2 ERc 1.6 (Crowe 2002)
    pgp_vitro <- fixed(4.7)
    label("In vitro Caco-2 average P-gp expression (fmol/ug)") # Table 4 Caco-2 average 4.7
    pgp_vivo <- fixed(19.4)
    label("In vivo rat brain microvascular P-gp expression (fmol/ug)") # Results: mean in vivo rat 19.4 (Suppl. Table 3)

    # ===================================================================
    # Rat CNS physiology -- van Valkengoed Supplementary Table 1 (= Saleh 2021
    # Suppl. Table 2). Volumes in mL, flows in mL/min, surface areas in cm^2,
    # width in cm, pH unitless. All fixed system constants.
    # ===================================================================
    v_brain_vascular <- fixed(0.054)
    label("Brain microvasculature volume (mL)") # Suppl. Table 1 VMV 0.054
    v_brain_ecf <- fixed(0.36)
    label("Brain extracellular-fluid volume (mL)") # Suppl. Table 1 VECF 0.36
    v_brain_icf <- fixed(1.44)
    label("Brain intracellular-fluid volume (mL)") # Saleh 2021 Suppl. Table 2 VICF 1.44
    v_brain_lysosome <- fixed(0.018)
    label("Brain lysosome volume (mL)") # Suppl. Table 1 VLYS 0.018
    v_lateral_ventricle <- fixed(0.0075)
    label("Lateral-ventricle CSF volume (mL)") # Suppl. Table 1 VLV 0.0075
    v_third_fourth_ventricle <- fixed(0.0075)
    label("Third + fourth ventricle CSF volume (mL)") # Suppl. Table 1 VTFV 0.0075
    v_cisterna_magna <- fixed(0.017)
    label("Cisterna-magna CSF volume (mL)") # Suppl. Table 1 VCM 0.017
    v_subarachnoid_space <- fixed(0.135)
    label("Subarachnoid-space CSF volume (mL)") # Suppl. Table 1 VSAS 0.135
    v_brain_total <- fixed(1.88)
    label("Total brain volume (mL)") # Suppl. Table 1 Vbrain 1.88
    f_phospholipid_brain <- fixed(0.0533)
    label("Brain phospholipid volume fraction (unitless)") # Suppl. Table 1 Vphb 0.0533

    q_brain <- fixed(2.87)
    label("Cerebral blood flow (mL/min)") # Suppl. Table 1 QCBF 2.87
    q_brain_ecf <- fixed(0.0002)
    label("Brain ECF bulk flow (mL/min)") # Suppl. Table 1 QECF 0.0002
    q_csf <- fixed(0.0022)
    label("CSF flow (mL/min)") # Suppl. Table 1 QCSF 0.0022

    sa_bbb <- fixed(155)
    label("Blood-brain-barrier surface area (cm^2)") # Suppl. Table 1 SABBB 155
    sa_bcsfb <- fixed(25)
    label("Blood-CSF-barrier surface area (cm^2)") # Suppl. Table 1 SABCSFB 25
    sa_bcm <- fixed(4250)
    label("Brain cell membrane surface area (cm^2)") # Suppl. Table 1 SABCM 4250
    sa_lyso <- fixed(2700)
    label("Lysosome membrane surface area (cm^2)") # Suppl. Table 1 SALYS 2700
    width_bbb <- fixed(0.00005)
    label("Barrier diffusion width (cm)") # Saleh 2021 Suppl. Table 2 WBBB 0.5 um = 0.5e-4 cm

    f_sa_trans <- fixed(0.998)
    label("Fraction of barrier surface area for transcellular transport (fraction)") # Suppl. Table 1 99.8%
    f_sa_bcsfb_para <- fixed(0.0005)
    label("Fraction of BCSFB surface area for paracellular transport (fraction)") # Suppl. Table 1 0.05%

    ph_mv <- fixed(7.4)
    label("Brain microvasculature (plasma) pH (unitless)") # Suppl. Table 1 pHMV 7.4
    ph_ecf <- fixed(7.3)
    label("Brain ECF pH (unitless)") # Suppl. Table 1 pHECF 7.3
    ph_icf <- fixed(7.0)
    label("Brain ICF pH (unitless)") # Suppl. Table 1 pHICF 7.0
    ph_lyso <- fixed(5.0)
    label("Lysosome pH (unitless)") # Suppl. Table 1 pHLYS 5.0
    ph_csf <- fixed(7.3)
    label("CSF pH (unitless)") # Suppl. Table 1 pHCSF 7.3
  })

  model({
    # ---- plasma PK (empirical forcing function; Table 2) ----
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    q2 <- exp(lq2)
    vp2 <- exp(lvp2)

    # ---- pH-partition factors: uncharged (neutral) fraction at each pH
    #      (Saleh 2021 supplementary equations). PHFacidic = 1/(1+10^(pH-pKa));
    #      PHFbasic = 1/(1+10^(pKb-pH)); PHF = PHFacidic * PHFbasic. A drug
    #      lacking a group sets that group's pKa/pKb out of range so its factor
    #      is 1; morphine has both an acidic phenol and a basic amine group.
    phf_mv <- (1 / (1 + 10^(ph_mv - pka))) * (1 / (1 + 10^(pkb - ph_mv)))
    phf_ecf <- (1 / (1 + 10^(ph_ecf - pka))) * (1 / (1 + 10^(pkb - ph_ecf)))
    phf_icf <- (1 / (1 + 10^(ph_icf - pka))) * (1 / (1 + 10^(pkb - ph_icf)))
    phf_lyso <- (1 / (1 + 10^(ph_lyso - pka))) * (1 / (1 + 10^(pkb - ph_lyso)))
    phf_csf <- (1 / (1 + 10^(ph_csf - pka))) * (1 / (1 + 10^(pkb - ph_csf)))

    # ---- aqueous diffusivity and transmembrane permeability (Saleh 2021);
    #      the x60 converts the per-second regressions to per-minute. ----
    daq <- 10^(-4.113 - 0.4609 * log10(mw)) * 60
    p0 <- 10^(0.939 * logp - 6.21) * 60

    # ---- BBB clearances, LeiCNS-PK3.4 (van Valkengoed Eqs. 1-3). CLpassive
    #      from the measured Papp already reflects ionization at assay pH, so no
    #      separate PHF is applied at the BBB. ----
    cl_passive <- papp * 1e-6 * sa_bbb * 60
    ref <- pgp_vivo / pgp_vitro
    cl_pgp <- (ratio_efflux_corrected - 1) * 2 * papp * 1e-6 * (f_sa_trans * sa_bbb) * ref * 60

    # ---- brain-cell-membrane and lysosome clearances (Saleh 2021). CL_wo
    #      (water->membrane) and CL_ow (membrane->water) share the octanol-water
    #      partition 10^logP, so at steady state C_BCM/C_water = 10^logP. ----
    v_bcm <- f_phospholipid_brain * v_brain_total
    cl_wo <- p0 * sa_bcm
    cl_ow <- cl_wo / 10^logp
    q_lyso <- p0 * sa_lyso

    # ---- BCSFB passive clearances, per border (SABCSFB split 50/50). The
    #      transcellular route (Qt) carries neutral drug (PHF-gated on the donor
    #      side); the paracellular route (Qp) carries unbound aqueous drug. P-gp
    #      is not considered at the BCSFB and no asymmetry factor is applied
    #      (van Valkengoed Methods). ----
    qt_bcsfb <- 0.5 * p0 * (f_sa_trans * (0.5 * sa_bcsfb))
    qp_bcsfb <- (daq / width_bbb) * (f_sa_bcsfb_para * (0.5 * sa_bcsfb))

    # ---- concentrations (each CNS state holds a total unbound amount) ----
    c_pl <- central / vc
    c_per1 <- peripheral1 / vp
    c_per2 <- peripheral2 / vp2
    # Unbound microvascular concentration drives transfer into the brain (Eq. 4)
    c_brain_vascular_unbound <- fu * (brain_vascular / v_brain_vascular)
    c_ecf <- brain_ecf / v_brain_ecf
    c_bcm <- brain_cell_membrane / v_bcm
    c_icf <- brain_icf / v_brain_icf
    c_lyso <- brain_lysosome / v_brain_lysosome
    c_lv <- brain_csf_lv / v_lateral_ventricle
    c_tfv <- brain_csf_tfv / v_third_fourth_ventricle
    c_cm <- brain_csf_cm / v_cisterna_magna
    c_sas <- brain_csf_sas / v_subarachnoid_space

    # ---- barrier fluxes ----
    # BBB: passive both directions; P-gp adds to the efflux (brainECF -> MV).
    in_bbb <- cl_passive * c_brain_vascular_unbound
    ef_bbb <- (cl_passive + cl_pgp) * c_ecf
    # BCSFB at the two ventricular borders (lateral; third+fourth).
    in_lv <- qp_bcsfb * c_brain_vascular_unbound + qt_bcsfb * phf_mv * c_brain_vascular_unbound
    ef_lv <- qp_bcsfb * c_lv + qt_bcsfb * phf_csf * c_lv
    in_tfv <- qp_bcsfb * c_brain_vascular_unbound + qt_bcsfb * phf_mv * c_brain_vascular_unbound
    ef_tfv <- qp_bcsfb * c_tfv + qt_bcsfb * phf_csf * c_tfv

    # ---- empirical plasma model (forcing function): brain uptake does NOT
    #      deplete plasma, exactly as the paper uses the plasma PK as an input
    #      function, so the central ODE carries no cerebral-blood-flow term. ----
    d/dt(central) <- -cl * c_pl -
      q * c_pl + q * c_per1 -
      q2 * c_pl + q2 * c_per2
    d/dt(peripheral1) <- q * c_pl - q * c_per1
    d/dt(peripheral2) <- q2 * c_pl - q2 * c_per2

    # ---- CNS PBPK system ----
    d/dt(brain_vascular) <- q_brain * (c_pl - brain_vascular / v_brain_vascular) -
      in_bbb + ef_bbb - in_lv + ef_lv - in_tfv + ef_tfv
    d/dt(brain_ecf) <- in_bbb - ef_bbb - q_brain_ecf * c_ecf -
      cl_wo * phf_ecf * c_ecf + cl_ow * c_bcm
    d/dt(brain_cell_membrane) <- cl_wo * phf_ecf * c_ecf + cl_wo * phf_icf * c_icf -
      2 * cl_ow * c_bcm
    d/dt(brain_icf) <- cl_ow * c_bcm - cl_wo * phf_icf * c_icf -
      q_lyso * phf_icf * c_icf + q_lyso * phf_lyso * c_lyso
    d/dt(brain_lysosome) <- q_lyso * phf_icf * c_icf - q_lyso * phf_lyso * c_lyso
    d/dt(brain_csf_lv) <- in_lv - ef_lv + q_brain_ecf * c_ecf - q_csf * c_lv
    d/dt(brain_csf_tfv) <- in_tfv - ef_tfv + q_csf * c_lv - q_csf * c_tfv
    d/dt(brain_csf_cm) <- q_csf * c_tfv - q_csf * c_cm
    d/dt(brain_csf_sas) <- q_csf * c_cm - q_csf * c_sas

    # ---- observations (unbound concentrations, ng/mL) ----
    # Cc is total plasma (the empirical model); Ccu is unbound plasma, which
    # drives CNS uptake; Cbrain_ecf is the paper's microdialysis endpoint.
    Cc <- c_pl
    Cc_unbound <- fu * c_pl
    Cbrain_ecf <- c_ecf
    Cbrain_icf <- c_icf
    Cbrain_csf_lv <- c_lv
    Cbrain_csf_cm <- c_cm
    # Deterministic forward prediction: the paper reports no between-animal
    # variability and no residual-error model, so none is encoded.
  })
}
