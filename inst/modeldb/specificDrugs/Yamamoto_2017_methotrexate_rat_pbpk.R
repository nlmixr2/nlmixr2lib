Yamamoto_2017_methotrexate_rat_pbpk <- function() {
  description <- paste(
    "PBPK (LeiCNS-PK1.0 comprehensive CNS physiologically-based model).",
    "Preclinical (rat, male Wistar). Methotrexate disposition in plasma and",
    "nine CNS compartments: brain microvasculature, brain extracellular",
    "fluid, brain intracellular fluid, lysosomes, and the four",
    "cerebrospinal-fluid spaces (lateral ventricle, third + fourth ventricle,",
    "cisterna magna, subarachnoid space) draining in series back to the brain",
    "microvasculature. Transport across the blood-brain barrier and the",
    "blood-CSF barrier is the sum of a paracellular clearance (aqueous",
    "diffusivity over barrier width, on the 0.006-0.016 percent of surface",
    "area left open by tight junctions) and a transcellular clearance",
    "(transmembrane permeability on the remaining 99.8 percent), with net",
    "active transport carried by asymmetry factors and pH partitioning by",
    "pH-dependent factors. The plasma side is the empirical three-compartment",
    "model of Table 2, fitted by the authors in NONMEM 7.3; every CNS",
    "parameter is fixed to rat physiology (Table 3) or to the compound's",
    "physicochemical properties (Tables 4 and 5) and none was fitted to the",
    "CNS data, so the CNS profiles are genuine predictions. The only compound",
    "whose three asymmetry factors were derived from three DIFFERENT Kp,uu",
    "values (Table 4: Kp,uu,brainECF 0.018, Kp,uu,CSFLV 0.0066, Kp,uu,CSFCM",
    "0.0024), because methotrexate CSF concentrations differ between the",
    "lateral ventricle and the cisterna magna. No total-brain binding factor",
    "is reported (Table 4 Kp = NA; Table 5 BF = NA), so no total-brain output",
    "is produced."
  )
  reference <- paste(
    "Yamamoto Y, Valitalo PA, Huntjens DR, Proost JH, Vermeulen A,",
    "Krauwinkel W, Beukers MW, van den Berg DJ, Hartman R, Wong YC,",
    "Danhof M, van Hasselt JGC, de Lange ECM. Predicting Drug",
    "Concentration-Time Profiles in Multiple CNS Compartments Using a",
    "Comprehensive Physiologically-Based Pharmacokinetic Model. CPT",
    "Pharmacometrics Syst Pharmacol. 2017;6(11):765-777.",
    "doi:10.1002/psp4.12250.",
    "Model structure and all parameter values are from the main text",
    "(Tables 1-5) and the supplementary NONMEM control streams",
    "(Supplementary Material S3-S13); the asymmetry-factor and",
    "binding-factor closed forms are Supplementary Material S1."
  )
  vignette <- "Yamamoto_2017_cns_pbpk_rat"

  units <- list(time = "min", dosing = "ng", concentration = "ng/mL")

  compartmentData <- list(
    central = list(analyte = "methotrexate", units = "ng", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "methotrexate", units = "ng", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "methotrexate", units = "ng", specimen = "tissue", verified = TRUE),
    brain_vascular = list(analyte = "methotrexate", units = "ng", specimen = "plasma", verified = TRUE),
    brain_ecf = list(analyte = "methotrexate", units = "ng", specimen = "brain ISF", verified = TRUE),
    brain_icf = list(analyte = "methotrexate", units = "ng", specimen = "tissue", verified = TRUE),
    brain_lysosome = list(analyte = "methotrexate", units = "ng", specimen = "tissue", verified = TRUE),
    brain_csf_lv = list(analyte = "methotrexate", units = "ng", specimen = "CSF", verified = TRUE),
    brain_csf_tfv = list(analyte = "methotrexate", units = "ng", specimen = "CSF", verified = TRUE),
    brain_csf_cm = list(analyte = "methotrexate", units = "ng", specimen = "CSF", verified = TRUE),
    brain_csf_sas = list(analyte = "methotrexate", units = "ng", specimen = "CSF", verified = TRUE)
  )

  population <- list(
    species = "rat (male Wistar)",
    n_subjects = 23,
    weight_range = "225-275 g (Supplementary Material S2)",
    disease_state = "healthy",
    dose_range = "40 and 80 mg/kg (10 min infusion), intravenous",
    notes = paste(
      "Study design from Table 1: 23 animals, 40 and 80 mg/kg (10 min",
      "infusion), data from reference 23 (Westerhout 2014). Plasma and brain",
      "microdialysis (brain extracellular fluid and CSF) samples were collected",
      "after femoral-vein administration; see Supplementary Material S2 for",
      "surgery and bioanalysis. Concentrations in the CNS compartments are",
      "unbound concentrations."
    )
  )

  paper_specific_parameters <- c(
    "permeability_transmembrane",
    "diffusivity_aqueous",
    "afin1",
    "afin2",
    "afin3",
    "afout1",
    "afout2",
    "afout3",
    "sf_ph_brain_ecf_microvasculature",
    "sf_ph_csf_lateral_ventricle_microvasculature",
    "sf_ph_csf_third_fourth_ventricle_microvasculature",
    "sf_ph_brain_ecf_icf",
    "sf_ph_brain_icf_ecf",
    "sf_ph_brain_icf_lysosome",
    "sf_ph_brain_lysosome_icf",
    "sa_bcsfb1",
    "sa_bcsfb2"
  )

  ini({
    # ---- Empirical plasma pharmacokinetics (Table 2) ----
    lcl <- log(8.04); label("Plasma clearance (mL/min)")  # Table 2 CL_PL
    lvc <- log(28.0); label("Central volume of distribution (mL)")  # Table 2 V_PL
    lq <- log(28.5); label("Intercompartmental clearance to peripheral 1 (mL/min)")  # Table 2 Q_PL_PER1
    lvp <- log(111); label("Peripheral 1 volume of distribution (mL)")  # Table 2 V_PER1
    lq2 <- log(3.33); label("Intercompartmental clearance to peripheral 2 (mL/min)")  # Table 2 Q_PL_PER2
    lvp2 <- log(83.5); label("Peripheral 2 volume of distribution (mL)")  # Table 2 V_PER2

    # ---- Interindividual variability (Table 2) ----
    # Table 2 reports these as coefficients of variation; the control
    # streams carry the corresponding variances, which are the squares of
    # the tabulated values (for example 0.239^2 = 0.0571).
    etalcl ~ 0.140  # Table 2 CV 37.4 percent
    etalq2 ~ 0.181  # Table 2 CV 42.5 percent
    etalvc ~ 0.163  # Table 2 CV 40.4 percent

    # ---- Residual unexplained variability (Table 2) ----
    # Only plasma carries residual error: the control streams fix EPS(2)-EPS(4),
    # the brain-ECF and CSF residuals, to zero because the CNS model predicts
    # rather than fits those data.
    propSd <- 0.151; label("Proportional residual error (fraction)")  # Table 2 sigma_plasma proportional
    addSd <- 5400; label("Additive residual error (ng/mL)")  # Table 2 sigma_plasma additive

    # ---- Drug-specific CNS parameters (Table 4) ----
    # Transmembrane permeability and aqueous diffusivity are the in silico
    # predictions of Eqs. 2 and 1 from logP = -1.9 and molecular weight = 454;
    # the tabulated values are used directly rather than re-deriving them.
    permeability_transmembrane <- fixed(6.1e-7); label("Transmembrane permeability (cm/min)")  # Table 4 transmembrane permeability
    diffusivity_aqueous <- fixed(2.8e-4); label("Aqueous diffusivity coefficient (cm^2/min)")  # Table 4 aqueous diffusivity coefficient

    # Asymmetry factors carry the net effect of active transport. They were
    # back-solved from the measured Kp,uu values with the closed forms of
    # Supplementary Material S1: influx factors are estimated and efflux
    # factors held at 1 when Kp,uu > 1, and the other way round when Kp,uu < 1.
    afin1 <- fixed(1); label("Asymmetry factor into brain extracellular fluid (unitless)")  # Table 4 AFin1
    afin2 <- fixed(1); label("Asymmetry factor into lateral-ventricle CSF (unitless)")  # Table 4 AFin2
    afin3 <- fixed(1); label("Asymmetry factor into third + fourth ventricle CSF (unitless)")  # Table 4 AFin3
    afout1 <- fixed(46445.5); label("Asymmetry factor out of brain extracellular fluid (unitless)")  # Table 4 AFout1
    afout2 <- fixed(4.7e5); label("Asymmetry factor out of lateral-ventricle CSF (unitless)")  # Table 4 AFout2
    afout3 <- fixed(1028201); label("Asymmetry factor out of third + fourth ventricle CSF (unitless)")  # Table 4 AFout3

    # ---- pH-dependent factors (Table 5) ----
    # Each factor is the ratio of the uncharged fraction of the compound in
    # the donor compartment to the uncharged fraction in plasma (pH 7.4),
    # from the Henderson-Hasselbalch equations 10-17. Because brain ECF and
    # all CSF sites share pH 7.3, PHF1 to PHF4 are equal; brain ICF is pH 7.0
    # so PHF5 and PHF6 are equal; lysosomes are pH 5.0.
    sf_ph_brain_ecf_microvasculature <- fixed(1.3); label("pH-dependent factor, brain extracellular fluid to microvasculature (unitless)")  # Table 5 PHF1
    sf_ph_csf_lateral_ventricle_microvasculature <- fixed(1.3); label("pH-dependent factor, lateral-ventricle CSF to microvasculature (unitless)")  # Table 5 PHF2
    sf_ph_csf_third_fourth_ventricle_microvasculature <- fixed(1.3); label("pH-dependent factor, third + fourth ventricle CSF to microvasculature (unitless)")  # Table 5 PHF3
    sf_ph_brain_ecf_icf <- fixed(1.3); label("pH-dependent factor, brain extracellular to intracellular fluid (unitless)")  # Table 5 PHF4
    sf_ph_brain_icf_ecf <- fixed(2.5); label("pH-dependent factor, brain intracellular to extracellular fluid (unitless)")  # Table 5 PHF5
    sf_ph_brain_icf_lysosome <- fixed(2.5); label("pH-dependent factor, brain intracellular fluid to lysosome (unitless)")  # Table 5 PHF6
    sf_ph_brain_lysosome_icf <- fixed(250); label("pH-dependent factor, lysosome to brain intracellular fluid (unitless)")  # Table 5 PHF7

    # ---- Rat CNS physiology (Table 3); identical for all ten drugs ----
    # Table 3 reports volumes in uL; converted to mL to match the mL/min
    # flows and the ng / (ng/mL) dosing and concentration units. The total
    # brain volume V_TOT is omitted: Table 4 reports Kp = NA and Table 5
    # BF = NA for this compound, so no total-brain output is produced.
    v_ecf <- fixed(290 / 1000);  label("Brain extracellular fluid volume (mL)")  # Table 3: 290 uL
    v_icf <- fixed(1440 / 1000); label("Brain intracellular fluid volume (mL)")  # Table 3: 1440 uL
    v_lys <- fixed(18 / 1000);   label("Total lysosomal volume (mL)")  # Table 3: 18 uL (1:80 of brain ICF)
    v_lateral_ventricle  <- fixed(50 / 1000);   label("Lateral-ventricle CSF volume (mL)")  # Table 3: 50 uL
    v_third_fourth_ventricle <- fixed(50 / 1000);   label("Third + fourth ventricle CSF volume (mL)")  # Table 3: 50 uL
    v_cisterna_magna  <- fixed(17 / 1000);   label("Cisterna-magna CSF volume (mL)")  # Table 3: 17 uL
    v_subarachnoid_space <- fixed(180 / 1000);  label("Subarachnoid-space CSF volume (mL)")  # Table 3: 180 uL
    v_brain_microvascular  <- fixed(60 / 1000);   label("Brain microvascular volume (mL)")  # Table 3: 60 uL

    q_brain <- fixed(1.2);    label("Cerebral blood flow (mL/min)")  # Table 3
    q_ecf <- fixed(0.0002); label("Brain extracellular-fluid bulk flow (mL/min)")  # Table 3
    q_csf <- fixed(0.0022); label("Cerebrospinal-fluid flow (mL/min)")  # Table 3

    sa_bbb    <- fixed(263);  label("Blood-brain barrier surface area (cm^2)")  # Table 3
    sa_bcsfb1 <- fixed(12.5); label("BCSFB surface area around the lateral ventricle (cm^2)")  # Table 3 footnote d
    sa_bcsfb2 <- fixed(12.5); label("BCSFB surface area around the third + fourth ventricle (cm^2)")  # Table 3 footnote d
    sa_bcm    <- fixed(3000); label("Total brain cell-membrane surface area (cm^2)")  # Table 3
    sa_lyso   <- fixed(1440); label("Total lysosomal membrane surface area (cm^2)")  # Table 3

    # Effective surface-area fractions. Table 3 footnotes b and c give these as
    # PERCENTAGES: 99.8 percent of each barrier is available for transcellular
    # diffusion, 0.006 percent of the BBB and 0.016 percent of the BCSFB for
    # paracellular diffusion. The control streams (S3-S13) hard-code the same
    # numbers as the bare fractions 0.998, 0.00006 and 0.00016.
    f_trans      <- fixed(0.998);   label("Transcellular effective surface-area fraction (unitless)")  # Table 3 footnotes b, c
    f_para_bbb   <- fixed(0.00006); label("Paracellular effective surface-area fraction, BBB (unitless)")  # Table 3 footnote b
    f_para_bcsfb <- fixed(0.00016); label("Paracellular effective surface-area fraction, BCSFB (unitless)")  # Table 3 footnote c

    # Table 3 gives the BBB width as 0.3-0.5 um and states that 0.5 um was used.
    # The same width is applied at the BCSFB: every control stream uses one
    # THETA for the ratio Daq / width across both barriers.
    w_bbb <- fixed(0.5 * 1e-4); label("Barrier width (cm)")  # Table 3: 0.5 um used in the model
  })

  model({
    # ---- 1. Empirical plasma pharmacokinetics ----
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    q2 <- exp(lq2 + etalq2)
    vp2 <- exp(lvp2)

    # ---- 2. Passive diffusion clearances (Eqs. 4, 5, 8, 9) ----
    # Paracellular: Qp = (Daq / width) * paracellular surface area.
    # Transcellular: Qt = 1/2 * P0 * transcellular surface area, where the
    # factor 1/2 corrects for passage over two membranes rather than one.
    Qp_BBB    <- (diffusivity_aqueous / w_bbb) * sa_bbb * f_para_bbb
    Qt_BBB    <- 0.5 * permeability_transmembrane * sa_bbb * f_trans
    Qp_BCSFB1 <- (diffusivity_aqueous / w_bbb) * sa_bcsfb1 * f_para_bcsfb
    Qt_BCSFB1 <- 0.5 * permeability_transmembrane * sa_bcsfb1 * f_trans
    Qp_BCSFB2 <- (diffusivity_aqueous / w_bbb) * sa_bcsfb2 * f_para_bcsfb
    Qt_BCSFB2 <- 0.5 * permeability_transmembrane * sa_bcsfb2 * f_trans
    Q_BCM     <- permeability_transmembrane * sa_bcm
    Q_LYSO    <- permeability_transmembrane * sa_lyso

    # ---- 3. Directional clearances (Eqs. 6, 7 and 18-24; Table 5 footnote) ----
    # Active transport enters as an asymmetry factor on the transcellular
    # term only; the pH-dependent factor scales the whole efflux clearance.
    Q_BBB_in     <- Qp_BBB + Qt_BBB * afin1
    Q_BBB_out    <- (Qp_BBB + Qt_BBB * afout1) * sf_ph_brain_ecf_microvasculature
    Q_BCSFB1_in  <- Qp_BCSFB1 + Qt_BCSFB1 * afin2
    Q_BCSFB1_out <- (Qp_BCSFB1 + Qt_BCSFB1 * afout2) * sf_ph_csf_lateral_ventricle_microvasculature
    Q_BCSFB2_in  <- Qp_BCSFB2 + Qt_BCSFB2 * afin3
    Q_BCSFB2_out <- (Qp_BCSFB2 + Qt_BCSFB2 * afout3) * sf_ph_csf_third_fourth_ventricle_microvasculature

    # ---- 4. Compartment concentrations ----
    C_PL  <- central / vc
    C_MV  <- brain_vascular / v_brain_microvascular
    C_ECF <- brain_ecf / v_ecf
    C_ICF <- brain_icf / v_icf
    C_LYS <- brain_lysosome / v_lys
    C_LV  <- brain_csf_lv / v_lateral_ventricle
    C_TFV <- brain_csf_tfv / v_third_fourth_ventricle
    C_CM  <- brain_csf_cm / v_cisterna_magna
    C_SAS <- brain_csf_sas / v_subarachnoid_space

    # ---- 5. Plasma disposition (control stream $DES, DADT(1)-DADT(3)) ----
    d/dt(central) <- -(cl / vc) * central -
      (q / vc) * central + (q / vp) * peripheral1 -
      (q2 / vc) * central + (q2 / vp2) * peripheral2 -
      q_brain * C_PL + q_brain * C_MV
    d/dt(peripheral1) <- (q / vc) * central - (q / vp) * peripheral1
    d/dt(peripheral2) <- (q2 / vc) * central - (q2 / vp2) * peripheral2

    # ---- 6. CNS PBPK system (control stream $DES, DADT(4)-DADT(12)) ----
    # Brain microvasculature is the donor compartment for BOTH barriers and
    # receives the subarachnoid CSF back-flow, closing the CSF loop.
    d/dt(brain_vascular) <- q_brain * C_PL - q_brain * C_MV -
      Q_BBB_in * C_MV + Q_BBB_out * C_ECF -
      Q_BCSFB1_in * C_MV + Q_BCSFB1_out * C_LV -
      Q_BCSFB2_in * C_MV + Q_BCSFB2_out * C_TFV +
      q_csf * C_SAS
    d/dt(brain_ecf) <- Q_BBB_in * C_MV - Q_BBB_out * C_ECF -
      Q_BCM * sf_ph_brain_ecf_icf * C_ECF + Q_BCM * sf_ph_brain_icf_ecf * C_ICF -
      q_ecf * C_ECF
    d/dt(brain_icf) <- Q_BCM * sf_ph_brain_ecf_icf * C_ECF - Q_BCM * sf_ph_brain_icf_ecf * C_ICF -
      Q_LYSO * sf_ph_brain_icf_lysosome * C_ICF + Q_LYSO * sf_ph_brain_lysosome_icf * C_LYS
    d/dt(brain_lysosome) <- Q_LYSO * sf_ph_brain_icf_lysosome * C_ICF - Q_LYSO * sf_ph_brain_lysosome_icf * C_LYS
    d/dt(brain_csf_lv) <- Q_BCSFB1_in * C_MV - Q_BCSFB1_out * C_LV +
      q_ecf * C_ECF - q_csf * C_LV
    d/dt(brain_csf_tfv) <- Q_BCSFB2_in * C_MV - Q_BCSFB2_out * C_TFV +
      q_csf * C_LV - q_csf * C_TFV
    d/dt(brain_csf_cm) <- q_csf * C_TFV - q_csf * C_CM
    d/dt(brain_csf_sas) <- q_csf * C_CM - q_csf * C_SAS

    # ---- 7. Observations ----
    # Cc is total plasma concentration, the only endpoint that was fitted.
    # The CNS outputs are unbound concentrations and are predictions.
    Cc <- C_PL
    Cbrain_ecf <- C_ECF
    Cbrain_icf <- C_ICF
    Cbrain_csf_lv <- C_LV
    Cbrain_csf_cm <- C_CM
    Cc ~ prop(propSd) + add(addSd)
  })
}
