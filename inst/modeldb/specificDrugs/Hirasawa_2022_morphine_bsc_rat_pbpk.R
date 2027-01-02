Hirasawa_2022_morphine_bsc_rat_pbpk <- function() {
  description <- paste(
    "PBPK (LeiCNS-PK3.1 CNS physiologically-based model). Preclinical (rat).",
    "Morphine disposition after intra-CSF administration in healthy rats.",
    "LeiCNS-PK3.1 replaces the unidirectional constant CSF flow of",
    "LeiCNS-PK3.0 by bidirectional, site-dependent CSF movement (downward",
    "and upward rates between lateral ventricles, third + fourth ventricles",
    "and cisterna magna, and between cisterna magna and subarachnoid space),",
    "a drug-specific transfer clearance from the subarachnoid space to",
    "plasma, a choroid-plexus microvessel compartment that is the donor for",
    "both blood-CSF barriers, and a correction factor on paracellular",
    "permeability. The brain parenchyma (microvessels, ECF, cell membrane,",
    "ICF, lysosomes) is LeiCNS-PK3.0 with rat physiology. Asymmetry factors",
    "for active transport are back-solved from the reported Kp,uu values.",
    "The three drug-independent CSF movement parameters are fixed to the",
    "sucrose estimates; sasQCSF and CFPPA are the drug-specific estimates.",
    "Exploratory variant of Supplementary Figure S2: a brain/spinal-cord",
    "surface compartment (brain_csf_adjacent) exchanges rapidly with the",
    "subarachnoid space and clears to plasma, and the drug-independent CSF",
    "absorption clearance is fixed to the inulin value.",
    "Plasma side: the empirical 3-compartment unbound plasma PK model of",
    "Supplementary Table S1 (from ref [6], Saleh 2021), mass-balanced with the CNS."
  )
  reference <- paste(
    "Hirasawa M, de Lange ECM. Revisiting Cerebrospinal Fluid Flow",
    "Direction and Rate in Physiologically Based Pharmacokinetic Model.",
    "Pharmaceutics. 2022;14(9):1764. doi:10.3390/pharmaceutics14091764.",
    "The rat LeiCNS-PK3.0 physiology (volumes, flows, surface areas, widths,",
    "pH) and the Daq / P0 / Qp / Qt equations are from Saleh MAA, Bloemberg",
    "JM, Elassaiss-Schaap J, de Lange ECM. Drug Distribution in Brain and",
    "Cerebrospinal Fluids in Relation to IC50 Values in Aging and",
    "Alzheimer's Disease, Using the Physiologically Based LeiCNS-PK3.0",
    "Model. J Pharmacokinet Pharmacodyn. 2021;48(5):725-741.",
    "doi:10.1007/s10928-021-09768-7 (Supplementary table 2 and",
    "Supplementary equations; reference [6] of Hirasawa 2022)."
  )
  vignette <- "Hirasawa_2022_leicns_pk31_csf_flow"

  units <- list(time = "min", dosing = "ng", concentration = "ng/mL")
  dosing <- c("central", "brain_csf_lv", "brain_csf_tfv", "brain_csf_cm", "brain_csf_sas")

  # Choroid-plexus microvessels, separated from the whole-brain microvessels
  # in LeiCNS-PK3.1 as the donor for both blood-CSF barriers.
  paper_specific_compartments <- c("brain_choroid_plexus_vascular")
  paper_specific_parameters <- c(
    "cf_ppa",
    "ud_ratio"
  )

  compartmentData <- list(
    central = list(analyte = "morphine", units = "ng", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "morphine", units = "ng", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "morphine", units = "ng", specimen = "tissue", verified = TRUE),
    brain_vascular = list(analyte = "morphine", units = "ng", specimen = "plasma", verified = TRUE),
    brain_choroid_plexus_vascular = list(analyte = "morphine", units = "ng", specimen = "plasma", verified = TRUE),
    brain_ecf = list(analyte = "morphine", units = "ng", specimen = "brain ISF", verified = TRUE),
    brain_cell_membrane = list(analyte = "morphine", units = "ng", specimen = "tissue", verified = TRUE),
    brain_icf = list(analyte = "morphine", units = "ng", specimen = "tissue", verified = TRUE),
    brain_lysosome = list(analyte = "morphine", units = "ng", specimen = "tissue", verified = TRUE),
    brain_csf_lv = list(analyte = "morphine", units = "ng", specimen = "CSF", verified = TRUE),
    brain_csf_tfv = list(analyte = "morphine", units = "ng", specimen = "CSF", verified = TRUE),
    brain_csf_cm = list(analyte = "morphine", units = "ng", specimen = "CSF", verified = TRUE),
    brain_csf_sas = list(analyte = "morphine", units = "ng", specimen = "CSF", verified = TRUE),
    brain_csf_adjacent = list(analyte = "morphine", units = "ng", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rat",
    disease_state = "healthy",
    weight = "250 g assumed (Section 2.5)",
    dose_range = "50 nmol (14.3 ug) ICV in 12.5 uL",
    fraction_unbound_plasma = "0.83 (Supplementary Table S2); used only to convert reported total plasma concentrations to unbound",
    notes = paste(
      "Data: morphine ICV (Okura 2003, ref [18]; 50 nmol in 12.5 uL).",
      "Published group-mean profiles digitised by the authors (WebPlotDigitizer);",
      "subject counts are those of the cited source studies and are not",
      "restated. Rats are assumed 250 g (Section 2.5) when converting per-kg",
      "doses. Intra-CSF doses are split across the CSF compartments by the",
      "dosing-volume assumptions of Supplementary Table S3."
    )
  )

  ini({
    # ---- Empirical unbound plasma PK model: Supplementary Table S1, ref [6], Saleh 2021 ----
    lcl <- log(23.3); label("Central clearance, CLcen (mL/min)")  # Table S1 CLcen
    lvc <- log(176); label("Central volume, Vcen (mL)")  # Table S1 Vcen
    lq <- log(4.97); label("Intercompartmental clearance, CLcen-per1 (mL/min)")  # Table S1 CLcen-per1
    lvp <- log(1640); label("First peripheral volume, Vper1 (mL)")  # Table S1 Vper1
    lq2 <- log(31.7); label("Second intercompartmental clearance, CLcen-per2 (mL/min)")  # Table S1 CLcen-per2
    lvp2 <- log(476); label("Second peripheral volume, Vper2 (mL)")  # Table S1 Vper2

    # ---- Drug physicochemical properties: Supplementary Table S2 ----
    # Table S2 prints the morphine and morphine-6-glucuronide row labels
    # swapped: the MW 285.3 base row is morphine (C17H19NO3) and the
    # MW 461.5 zwitterion row is M6G (C23H27NO9). Each row's values and
    # citations are internally consistent, so whole rows are reassigned.
    mw <- fixed(285.3); label("Molecular weight (g/mol)")  # Table S2
    logp <- fixed(0.87); label("Octanol/water partition coefficient, logP (unitless)")  # Table S2
    pka <- fixed(10.26); label("Acidic ionization constant (unitless)")  # Table S2
    pkb <- fixed(9.12); label("Basic ionization constant (unitless)")  # Table S2

    # ---- Kp,uu after IV administration: Supplementary Table S2 ----
    # Kp,uu at the lateral ventricles is assumed equal to that in the
    # cisterna magna (Table S2 footnote c).
    kpuu_ecf <- fixed(0.37); label("Kp,uu brain ECF (unitless)")  # Table S2
    kpuu_lateral_ventricle <- fixed(0.2); label("Kp,uu lateral-ventricle CSF (unitless)")  # Table S2 (footnote c: = CM)
    kpuu_cisterna_magna <- fixed(0.2); label("Kp,uu cisterna-magna CSF (unitless)")  # Table S2

    # ---- Drug-independent CSF movement: Table 2, [3H]/[14C]sucrose fit ----
    # Reported in uL/min; divided by 1000 to give mL/min.
    # Table 2 footnote a: fixed to the values estimated from the sucrose data.
    q_csf_ven_d <- fixed(0.251 / 1000); label("Downward ventricular CSF movement rate, venQCSF,D (mL/min)")  # Table 2: 0.251 uL/min
    q_csf_cis_d <- fixed(1.07 / 1000); label("Downward cisternal CSF movement rate CM to SAS, cisQCSF,D (mL/min)")  # Table 2: 1.07 uL/min
    ud_ratio <- fixed(1.59); label("Ratio of upward to downward CSF movement rates (unitless)")  # Table 2: 1.59

    # ---- Drug-specific CNS parameters ----
    q_subarachnoid_space_abs <- fixed(1.22 / 1000); label("Drug-independent SAS-to-plasma absorption clearance, sasQCSF,abs (mL/min)")  # Figure S2B: 1.22 uL/min (FIX, = inulin sasQCSF)
    q_subarachnoid_brain_surface <- fixed(100); label("Exchange clearance between SAS and brain/spinal-cord surface, Qex (mL/min)")  # Figure S2B: 100 mL/min (FIX)
    v_bsc <- 5.24; label("Distribution volume of the brain/spinal-cord surface compartment (mL)")  # Figure S2B: 5.24 mL
    cl_bsc <- 36.4 / 1000; label("Clearance from the brain/spinal-cord surface to plasma (mL/min)")  # Figure S2B: 36.4 uL/min
    cf_ppa <- 0.0328; label("Correction factor on paracellular permeability, CFPPA (unitless)")  # Figure S2B: 0.0328

    # ---- Choroid-plexus microvessels: Section 2.7 ----
    # CP weight 4 mg per 250 g rat; CP blood volume 196 uL/g; CP blood flow
    # 4 mL/min/g tissue.
    v_cpmv <- fixed(0.004 * 0.196); label("Choroid-plexus microvessel volume (mL)")  # Section 2.7: 4 mg x 196 uL/g
    q_cpbf <- fixed(0.004 * 4); label("Choroid-plexus blood flow (mL/min)")  # Section 2.7: 4 mg x 4 mL/min/g

    # ---- Rat CNS physiology: Saleh 2021 Supplementary table 2 ----
    v_brain_vascular <- fixed(0.054); label("Brain microvessel volume (mL)")  # Saleh 2021 Suppl. table 2
    v_ecf <- fixed(0.36); label("Brain ECF volume (mL)")  # Saleh 2021 Suppl. table 2
    v_icf <- fixed(1.44); label("Brain ICF volume (mL)")  # Saleh 2021 Suppl. table 2
    v_lys <- fixed(0.018); label("Brain lysosome volume (mL)")  # Saleh 2021 Suppl. table 2
    # Brain phospholipid volume = 5% of total brain volume (1.8 mL).
    v_brain_cell_membrane <- fixed(0.05 * 1.8); label("Brain cell-membrane (phospholipid) volume (mL)")  # Saleh 2021 main text and Suppl. table 2
    # Both lateral ventricles (3.75 uL each, Hirasawa 2022 Section 2.5).
    v_lateral_ventricle <- fixed(0.0075); label("Lateral-ventricle CSF volume (mL)")  # Saleh 2021 Suppl. table 2
    v_third_fourth_ventricle <- fixed(0.0075); label("Third + fourth ventricle CSF volume (mL)")  # Saleh 2021 Suppl. table 2
    v_cisterna_magna <- fixed(0.017); label("Cisterna-magna CSF volume (mL)")  # Saleh 2021 Suppl. table 2
    v_subarachnoid_space <- fixed(0.135); label("Subarachnoid-space CSF volume (mL)")  # Saleh 2021 Suppl. table 2
    q_brain <- fixed(2.87); label("Cerebral blood flow (mL/min)")  # Saleh 2021 Suppl. table 2
    q_ecf <- fixed(0.0002); label("Brain ECF bulk flow (mL/min)")  # Saleh 2021 Suppl. table 2
    sa_bbb <- fixed(155); label("BBB surface area (cm^2)")  # Saleh 2021 Suppl. table 2
    # Total BCSFB area; half each at the lateral and third + fourth ventricles.
    sa_bcsfb <- fixed(25); label("BCSFB total surface area (cm^2)")  # Saleh 2021 Suppl. table 2 (footnote 13)
    sa_bcm <- fixed(4250); label("Brain cell-membrane surface area (cm^2)")  # Saleh 2021 Suppl. table 2
    sa_lyso <- fixed(2700); label("Lysosomal membrane surface area (cm^2)")  # Saleh 2021 Suppl. table 2
    # Effective surface areas are percentages in the source table.
    f_trans <- fixed(0.998); label("Transcellular effective surface-area fraction (unitless)")  # Saleh 2021 Suppl. table 2: 99.8%
    f_para_bbb <- fixed(0.006 / 100); label("Paracellular effective surface-area fraction, BBB (unitless)")  # Saleh 2021 Suppl. table 2: 0.006%
    f_para_bcsfb <- fixed(0.05 / 100); label("Paracellular effective surface-area fraction, BCSFB (unitless)")  # Saleh 2021 Suppl. table 2: 0.05%
    # Widths in um, converted to cm; the BCSFB row shares the BBB value
    # (merged table cell).
    w_bbb <- fixed(0.5 * 1e-4); label("BBB width (cm)")  # Saleh 2021 Suppl. table 2: 0.5 um
    w_bcsfb <- fixed(0.5 * 1e-4); label("BCSFB width (cm)")  # Saleh 2021 Suppl. table 2: 0.5 um
    ph_pl <- fixed(7.4); label("Plasma and microvessel pH (unitless)")  # Saleh 2021 Suppl. table 2
    ph_ecf <- fixed(7.3); label("Brain ECF pH (unitless)")  # Saleh 2021 Suppl. table 2
    ph_csf <- fixed(7.3); label("CSF pH (unitless)")  # Saleh 2021 Suppl. table 2
    ph_icf <- fixed(7.0); label("Brain ICF pH (unitless)")  # Saleh 2021 Suppl. table 2
    ph_lys <- fixed(5.0); label("Lysosomal pH (unitless)")  # Saleh 2021 Suppl. table 2

    # ---- Interindividual variability: Table S1 (exponential, %CV) ----
    # omega^2 = log(1 + CV^2).
    etalcl ~ 0.1988  # Table S1 IIV CLcen 46.9%
    etalq ~ 0.6322  # Table S1 IIV CLcen-per1 93.9%
    etalvc ~ 0.6182  # Table S1 IIV Vcen 92.5%
    etalvp2 ~ 0.2168  # Table S1 IIV Vper2 49.2%

    # ---- Residual unexplained variability on plasma: Table S1 ----
    propSd <- 0.242; label("Proportional residual error (fraction)")  # Table S1: 24.2%
  })

  model({
    # ---- 1. Empirical unbound plasma PK (Table S1) ----
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp)
    q2 <- exp(lq2)
    vp2 <- exp(lvp2 + etalvp2)

    # ---- 2. pH-dependent neutral fractions (Saleh 2021 equations) ----
    PHF_MV <- (1 / (1 + 10^(ph_pl - pka))) * (1 / (1 + 10^(pkb - ph_pl)))
    PHF_ECF <- (1 / (1 + 10^(ph_ecf - pka))) * (1 / (1 + 10^(pkb - ph_ecf)))
    PHF_CSF <- (1 / (1 + 10^(ph_csf - pka))) * (1 / (1 + 10^(pkb - ph_csf)))
    PHF_ICF <- (1 / (1 + 10^(ph_icf - pka))) * (1 / (1 + 10^(pkb - ph_icf)))
    PHF_LYS <- (1 / (1 + 10^(ph_lys - pka))) * (1 / (1 + 10^(pkb - ph_lys)))

    # ---- 3. Passive diffusion (Saleh 2021 Supplementary equations) ----
    # Both regressions are per-second; x 60 gives per-minute.
    Daq <- 10^(-4.113 - 0.4609 * log10(mw)) * 60
    P0 <- 10^(0.939 * logp - 6.21) * 60
    # CFPPA scales the paracellular clearance at the BBB and both BCSFBs.
    Qp_BBB <- cf_ppa * (Daq / w_bbb) * sa_bbb * f_para_bbb
    Qt_BBB <- 0.5 * P0 * sa_bbb * f_trans
    Qp_BCSFB <- cf_ppa * (Daq / w_bcsfb) * (sa_bcsfb / 2) * f_para_bcsfb
    Qt_BCSFB <- 0.5 * P0 * (sa_bcsfb / 2) * f_trans
    CL_wo <- P0 * sa_bcm
    CL_ow <- CL_wo / 10^logp
    Q_LYSO <- P0 * sa_lyso

    # ---- 4. Bidirectional CSF movement (Figure 1B) ----
    Q_CSF_ven_U <- ud_ratio * q_csf_ven_d
    Q_CSF_cis_U <- ud_ratio * q_csf_cis_d

    # ---- 5. Asymmetry factors back-solved from Kp,uu (Section 2.9) ----
    # Steady state of the CNS equations at unit unbound plasma concentration,
    # with brain ECF, LV and CM held at their Kp,uu. Kp,uu < 1 solves the
    # efflux factor with influx = 1, and vice versa. This sequential solution
    # is algebraically identical to the closed forms of the Supplementary
    # Equations (the vignette checks the two agree).
    # The factors use the Supplementary Equations as printed, with sasQCSF
    # replaced by sasQCSF,abs and the surface compartment ignored; this
    # reproduces the simulated curves of Supplementary Figure S2C,D, while
    # including the surface compartment in the steady state does not.
    ss_sas <- q_csf_cis_d * kpuu_cisterna_magna / (Q_CSF_cis_U + q_subarachnoid_space_abs)
    ss_tfv <- ((Q_CSF_ven_U + q_csf_cis_d) * kpuu_cisterna_magna - Q_CSF_cis_U * ss_sas) / q_csf_ven_d
    ss_mv <- 1 - q_ecf * kpuu_ecf / q_brain
    ss_cp <- 1 + (q_ecf * kpuu_ecf - q_csf_ven_d * ss_tfv + Q_CSF_ven_U * kpuu_cisterna_magna) / q_cpbf
    if (kpuu_ecf < 1) {
      AF_BBB_in <- 1
      AF_BBB_ef <- ((Qp_BBB + Qt_BBB * PHF_MV) * ss_mv - (Qp_BBB + q_ecf) * kpuu_ecf) /
        (Qt_BBB * PHF_ECF * kpuu_ecf)
    } else {
      AF_BBB_ef <- 1
      AF_BBB_in <- ((Qp_BBB + Qt_BBB * PHF_ECF + q_ecf) * kpuu_ecf - Qp_BBB * ss_mv) /
        (Qt_BBB * PHF_MV * ss_mv)
    }
    if (kpuu_cisterna_magna < 1) {
      AF_LV_in <- 1
      AF_TFV_in <- 1
      AF_LV_ef <- ((Qp_BCSFB + Qt_BCSFB * PHF_MV) * ss_cp - (Qp_BCSFB + q_csf_ven_d) * kpuu_lateral_ventricle +
        q_ecf * kpuu_ecf + Q_CSF_ven_U * ss_tfv) / (Qt_BCSFB * PHF_CSF * kpuu_lateral_ventricle)
      AF_TFV_ef <- ((Qp_BCSFB + Qt_BCSFB * PHF_MV) * ss_cp + q_csf_ven_d * kpuu_lateral_ventricle -
        (Qp_BCSFB + Q_CSF_ven_U + q_csf_ven_d) * ss_tfv + Q_CSF_ven_U * kpuu_cisterna_magna) /
        (Qt_BCSFB * PHF_CSF * ss_tfv)
    } else {
      AF_LV_ef <- 1
      AF_TFV_ef <- 1
      AF_LV_in <- ((Qp_BCSFB + Qt_BCSFB * PHF_CSF + q_csf_ven_d) * kpuu_lateral_ventricle - Qp_BCSFB * ss_cp -
        q_ecf * kpuu_ecf - Q_CSF_ven_U * ss_tfv) / (Qt_BCSFB * PHF_MV * ss_cp)
      AF_TFV_in <- ((Qp_BCSFB + Qt_BCSFB * PHF_CSF + Q_CSF_ven_U + q_csf_ven_d) * ss_tfv -
        Qp_BCSFB * ss_cp - q_csf_ven_d * kpuu_lateral_ventricle - Q_CSF_ven_U * kpuu_cisterna_magna) /
        (Qt_BCSFB * PHF_MV * ss_cp)
    }

    # ---- 6. Concentrations (all unbound) ----
    C_PL <- central / vc
    C_P1 <- peripheral1 / vp
    C_P2 <- peripheral2 / vp2
    C_MV <- brain_vascular / v_brain_vascular
    C_CP <- brain_choroid_plexus_vascular / v_cpmv
    C_ECF <- brain_ecf / v_ecf
    C_BCM <- brain_cell_membrane / v_brain_cell_membrane
    C_ICF <- brain_icf / v_icf
    C_LYS <- brain_lysosome / v_lys
    C_LV <- brain_csf_lv / v_lateral_ventricle
    C_TFV <- brain_csf_tfv / v_third_fourth_ventricle
    C_CM <- brain_csf_cm / v_cisterna_magna
    C_SAS <- brain_csf_sas / v_subarachnoid_space
    C_BSC <- brain_csf_adjacent / v_bsc

    # ---- 7. Barrier fluxes ----
    # Paracellular transport carries all unbound drug; transcellular only the
    # neutral fraction, scaled by the asymmetry factor.
    inBBB <- (Qp_BBB + AF_BBB_in * Qt_BBB * PHF_MV) * C_MV
    efBBB <- (Qp_BBB + AF_BBB_ef * Qt_BBB * PHF_ECF) * C_ECF
    inLV <- (Qp_BCSFB + AF_LV_in * Qt_BCSFB * PHF_MV) * C_CP
    efLV <- (Qp_BCSFB + AF_LV_ef * Qt_BCSFB * PHF_CSF) * C_LV
    inTFV <- (Qp_BCSFB + AF_TFV_in * Qt_BCSFB * PHF_MV) * C_CP
    efTFV <- (Qp_BCSFB + AF_TFV_ef * Qt_BCSFB * PHF_CSF) * C_TFV

    # ---- 8. Plasma, mass-balanced with the CNS (Figure 1B) ----
    d/dt(central) <- -cl * C_PL -
      q * (C_PL - C_P1) - q2 * (C_PL - C_P2) -
      q_brain * (C_PL - C_MV) - q_cpbf * (C_PL - C_CP) +
      q_subarachnoid_space_abs * C_SAS + cl_bsc * C_BSC
    d/dt(peripheral1) <- q * (C_PL - C_P1)
    d/dt(peripheral2) <- q2 * (C_PL - C_P2)

    # ---- 9. CNS (Figure 1B) ----
    d/dt(brain_vascular) <- q_brain * (C_PL - C_MV) - inBBB + efBBB
    d/dt(brain_choroid_plexus_vascular) <- q_cpbf * (C_PL - C_CP) - inLV + efLV - inTFV + efTFV
    d/dt(brain_ecf) <- inBBB - efBBB - q_ecf * C_ECF -
      CL_wo * PHF_ECF * C_ECF + CL_ow * C_BCM
    d/dt(brain_cell_membrane) <- CL_wo * PHF_ECF * C_ECF + CL_wo * PHF_ICF * C_ICF -
      2 * CL_ow * C_BCM
    d/dt(brain_icf) <- CL_ow * C_BCM - CL_wo * PHF_ICF * C_ICF -
      Q_LYSO * PHF_ICF * C_ICF + Q_LYSO * PHF_LYS * C_LYS
    d/dt(brain_lysosome) <- Q_LYSO * PHF_ICF * C_ICF - Q_LYSO * PHF_LYS * C_LYS
    d/dt(brain_csf_lv) <- inLV - efLV + q_ecf * C_ECF -
      q_csf_ven_d * C_LV + Q_CSF_ven_U * C_TFV
    d/dt(brain_csf_tfv) <- inTFV - efTFV + q_csf_ven_d * C_LV -
      (Q_CSF_ven_U + q_csf_ven_d) * C_TFV + Q_CSF_ven_U * C_CM
    d/dt(brain_csf_cm) <- q_csf_ven_d * C_TFV - (Q_CSF_ven_U + q_csf_cis_d) * C_CM +
      Q_CSF_cis_U * C_SAS
    d/dt(brain_csf_sas) <- q_csf_cis_d * C_CM - (Q_CSF_cis_U + q_subarachnoid_space_abs) * C_SAS -
      q_subarachnoid_brain_surface * (C_SAS - C_BSC)
    d/dt(brain_csf_adjacent) <- q_subarachnoid_brain_surface * (C_SAS - C_BSC) - cl_bsc * C_BSC

    # ---- 10. Observations ----
    # Cc is the unbound plasma concentration (Table S1 models are fitted to
    # unbound plasma data); the CSF outputs are unbound by assumption
    # (Section 2.1: unbound fraction in CSF = 1).
    Cc <- C_PL
    Cbrain_ecf <- C_ECF
    Cbrain_csf_lv <- C_LV
    Cbrain_csf_tfv <- C_TFV
    Cbrain_csf_cm <- C_CM
    Cbrain_csf_sas <- C_SAS
    Cc ~ prop(propSd)
  })
}
