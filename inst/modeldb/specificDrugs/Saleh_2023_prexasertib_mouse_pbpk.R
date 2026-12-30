Saleh_2023_prexasertib_mouse_pbpk <- function() {
  description <- paste(
    "PBPK (LeiCNS-PK3.0 CNS physiologically-based model, mouse version).",
    "Preclinical (mouse, CD1 nude).",
    "Nine-compartment CNS PBPK model predicting unbound prexasertib",
    "concentrations in brain extracellular fluid (brain ECF) after a",
    "single 10 mg/kg subcutaneous dose. The CNS structure is the mouse",
    "re-parameterisation of LeiCNS-PK3.0: brain microvasculature",
    "(brain_vascular), brain ECF, a phospholipid brain-cell-membrane",
    "binding compartment (brain_cell_membrane), brain intracellular",
    "fluid (brain_icf), lysosomes (brain_lysosome), and the four CSF",
    "compartments (lateral ventricles, third + fourth ventricles,",
    "cisterna magna, subarachnoid space) draining in series back to",
    "plasma. Transport across the BBB and BCSFB is the sum of a",
    "paracellular clearance (Qp, charged + neutral drug) and a",
    "transcellular clearance (Qt, neutral drug only, scaled by",
    "pH-dependent neutral fractions PHF and by asymmetry factors AF",
    "that encode active transport). Every CNS parameter is fixed to",
    "mouse physiology (Table III) or derived from the drug's",
    "physicochemical properties (Table I); none was fitted here. The",
    "BBB asymmetry factors are back-calculated from Kp,uu,BBB =",
    "0.09 (estimated by the authors; Table V). The plasma PK model is the",
    "empirical two-compartment model of Table IV (ref [22]) and acts",
    "purely as a forcing function: brain uptake does not deplete",
    "plasma, exactly as published."
  )
  reference <- paste(
    "Saleh MAA, Gulave B, Campagne O, Stewart CF, Elassaiss-Schaap J,",
    "de Lange ECM. Using the LeiCNS-PK3.0 Physiologically-Based",
    "Pharmacokinetic Model to Predict Brain Extracellular Fluid",
    "Pharmacokinetics in Mice. Pharm Res. 2023;40(11):2555-2566.",
    "doi:10.1007/s11095-023-03554-5.",
    "CNS model structure, the supplementary equations for Daq / P0 /",
    "Qp / Qt and the asymmetry-factor closed forms are defined in",
    "Saleh MAA et al. J Pharmacokinet Pharmacodyn. 2021;48(5):725-741.",
    "doi:10.1007/s10928-021-09768-7 (reference [13] of the 2023 paper)."
  )
  vignette <- "Saleh_2023_leicns_pk30_mouse_brain"

  units <- list(time = "min", dosing = "ng", concentration = "ng/mL")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "prexasertib", units = "ng", specimen = "administration site", verified = TRUE),
    central = list(analyte = "prexasertib", units = "ng", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "prexasertib", units = "ng", specimen = "plasma", verified = TRUE),
    brain_vascular = list(analyte = "prexasertib", units = "ng", specimen = "plasma", verified = TRUE),
    brain_ecf = list(analyte = "prexasertib", units = "ng", specimen = "brain ISF", verified = TRUE),
    brain_cell_membrane = list(analyte = "prexasertib", units = "ng", specimen = "tissue", verified = TRUE),
    brain_icf = list(analyte = "prexasertib", units = "ng", specimen = "tissue", verified = TRUE),
    brain_lysosome = list(analyte = "prexasertib", units = "ng", specimen = "tissue", verified = TRUE),
    brain_csf_lv = list(analyte = "prexasertib", units = "ng", specimen = "CSF", verified = TRUE),
    brain_csf_tfv = list(analyte = "prexasertib", units = "ng", specimen = "CSF", verified = TRUE),
    brain_csf_cm = list(analyte = "prexasertib", units = "ng", specimen = "CSF", verified = TRUE),
    brain_csf_sas = list(analyte = "prexasertib", units = "ng", specimen = "CSF", verified = TRUE)
  )

  population <- list(
    species = "mouse (CD1 nude)",
    disease_state = "healthy / tumour-bearing laboratory mice; CNS physiology parameterised for the healthy mouse",
    dose_range = "10 mg/kg SC (single dose; Table IV)",
    notes = paste(
      "Unbound plasma and microdialysis brain-ECF concentration-time",
      "data for prexasertib came from ref [22]",
      "(Table II). Subject counts per drug are not reported. Doses in",
      "Table IV are mg/kg while all volumes in Table III / IV are",
      "absolute (mL); converting a mg/kg dose to the ng amount this",
      "model expects therefore needs a body weight, which the paper",
      "never states. The validation vignette uses 0.025 kg (standard",
      "adult laboratory mouse)."
    )
  )

  paper_specific_parameters <- c("af_in")

  ini({
    # ---- Empirical plasma PK model (forcing function): Table IV ----
    lcl <- log(2.68); label("Central clearance (mL/min)")  # Table IV
    lvc <- log(51.59); label("Central compartment volume (mL)")  # Table IV
    lq  <- log(0.276); label("Intercompartmental clearance (mL/min)")  # Table IV
    lvp <- log(97.47); label("Peripheral compartment volume (mL)")  # Table IV
    lka <- log(0.018); label("First-order absorption rate constant (1/min)")  # Table IV

    # ---- Drug physicochemical properties: Table I ----
    mw  <- fixed(365); label("Molecular weight (g/mol)")  # Table I
    logp <- fixed(1.77); label("Lipophilicity, logP (unitless)")  # Table I (ALOGPS)
    pka  <- fixed(10.02); label("Acidic ionization constant (unitless)")  # Table I (Chemaxon)
    pkb  <- fixed(9.85); label("Basic ionization constant (unitless)")  # Table I (Chemaxon)

    # ---- Drug biological properties: Tables II and V ----
    fu_plasma <- fixed(0.11); label("Unbound fraction in plasma (unitless)")  # Table II
    kpuu_ecf  <- fixed(0.09); label("Kp,uu,BBB: unbound brain-ECF-to-plasma ratio (unitless)")  # Table V (estimated)
    # Kp,uu at the two BCSFB barriers is not reported for mouse. Set equal to
    # Kp,uu,BBB following the authors' own LeiCNS-Source drug_pk.csv default.
    # The CSF chain is strictly downstream of brain ECF, so these do not
    # affect the brain-ECF prediction (see vignette Assumptions).
    kpuu_lateral_ventricle <- fixed(0.09); label("Kp,uu at the BCSFB, lateral ventricles (unitless)")  # assumed = Kp,uu,BBB
    kpuu_cisterna_magna <- fixed(0.09); label("Kp,uu at the BCSFB, cisterna magna (unitless)")  # assumed = Kp,uu,BBB
    # All 10 drugs have Kp,uu,BBB < 1, so the influx asymmetry factor is 1 and
    # the efflux asymmetry factors are back-solved in model() (Saleh 2021).
    af_in <- fixed(1); label("Influx asymmetry factor (unitless)")  # Saleh 2021 AF selection rule

    # ---- Mouse CNS physiology: Table III ----
    # Volumes are reported in uL; converted to mL for consistency with the
    # mL/min flows and the ng / (ng/mL) dosing and concentration units.
    v_brain_microvascular  <- fixed(5 / 1000);      label("Brain microvasculature volume (mL)")  # Table III: 5 uL
    v_ecf <- fixed(67 / 1000);     label("Brain ECF volume (mL)")  # Table III: 67 uL
    v_icf <- fixed(288 / 1000);    label("Brain ICF volume (mL)")  # Table III: 288 uL (80% of total brain)
    v_lys <- fixed(3.6 / 1000);    label("Total lysosome volume (mL)")  # Table III: 3.6 uL (1.25% of brain ICF)
    v_lateral_ventricle  <- fixed(1.0275 / 1000); label("Lateral ventricle CSF volume (mL)")  # Table III: 1.0275 uL
    v_third_fourth_ventricle <- fixed(2.5 / 1000);    label("Third + fourth ventricle CSF volume (mL)")  # Table III: 2.5 uL
    v_cisterna_magna  <- fixed(2.13 / 1000);   label("Cisterna magna CSF volume (mL)")  # Table III: 2.13 uL
    v_subarachnoid_space <- fixed(16.88 / 1000);  label("Subarachnoid space CSF volume (mL)")  # Table III: 16.88 uL
    # Brain phospholipid (cell membrane) volume = 0.05 x total brain volume
    v_brain_phospholipid <- fixed(0.05 * 360 / 1000); label("Brain phospholipid volume (mL)")  # Table III: 0.05 volume fraction x 360 uL total brain

    q_brain <- fixed(0.46134);   label("Cerebral blood flow (mL/min)")  # Table III
    q_ecf <- fixed(0.0003744); label("Brain ECF bulk flow (mL/min)")  # Table III
    q_csf <- fixed(0.000343);  label("CSF flow (mL/min)")  # Table III

    sa_bbb   <- fixed(19.76);  label("BBB surface area (cm^2)")  # Table III
    sa_bcsfb <- fixed(9.88);   label("BCSFB total surface area (cm^2)")  # Table III (50% of BBB)
    sa_bcm   <- fixed(1006.5); label("Brain cell membrane surface area (cm^2)")  # Table III
    sa_lyso  <- fixed(540);    label("Lysosomal surface area (cm^2)")  # Table III

    # Table III lists the effective surface areas under a '(unitless)' header,
    # but they are PERCENTAGES: Yamamoto 2017 (LeiCNS-PK1.0, reference [43] of
    # this table) states verbatim that '99.8% of total SA_BBB ... is used for
    # transcellular diffusion, whereas 0.006% of total SA_BBB ... [is] used for
    # paracellular diffusion'. Reading 0.006 as a fraction would inflate
    # paracellular clearance 100-fold.
    f_trans       <- fixed(0.998 / 100); label("Effective transcellular surface-area fraction (unitless)")  # Table III: 0.998%
    f_para_bbb    <- fixed(0.006 / 100); label("Effective paracellular surface-area fraction, BBB (unitless)")  # Table III: 0.006%
    f_para_bcsfb  <- fixed(0.05 / 100);  label("Effective paracellular surface-area fraction, BCSFB (unitless)")  # Table III: 0.05%

    # Barrier widths reported in um; converted to cm.
    w_bbb   <- fixed(0.7 * 1e-4); label("BBB width (cm)")  # Table III: 0.7 um
    w_bcsfb <- fixed(1.7 * 1e-4); label("BCSFB width (cm)")  # Table III: 1.7 um

    ph_pl  <- fixed(7.4); label("Plasma pH (unitless)")  # Table III
    ph_ecf <- fixed(7.4); label("Brain ECF pH (unitless)")  # Table III
    ph_icf <- fixed(7.2); label("Brain ICF pH (unitless)")  # Table III
    ph_lys <- fixed(5.5); label("Lysosomal pH (unitless)")  # Table III
    ph_csf <- fixed(7.2); label("CSF pH (unitless)")  # Table III

    # ---- Between-subject variability: Table IV (reported as VARIANCES) ----
    etalcl ~ 0.046  # Table IV IIV on central clearance (variance)
    etalq ~ 0.027  # Table IV IIV on intercompartmental clearance (variance)
    etalka ~ 0.04  # Table IV IIV on first-order absorption (variance)

    # ---- Residual unexplained variability: Table IV (reported as VARIANCES) ----
    propSd <- sqrt(0.003); label("Proportional residual error (fraction)")  # Table IV: 0.003 as variance
  })

  model({
    # ---- 1. Empirical plasma PK parameters (Table IV) ----
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    q  <- exp(lq + etalq)
    vp <- exp(lvp)
    ka <- exp(lka + etalka)

    # ---- 2. pH-dependent neutral (uncharged) fractions ----
    # PHF = fraction of unbound drug that is uncharged at the local pH.
    # Acidic term 1/(1 + 10^(pH - pKa)); basic term 1/(1 + 10^(pKb - pH)).
    # Saleh 2021 supplementary equations.
    PHF_MV  <- (1 / (1 + 10^(ph_pl - pka))) * (1 / (1 + 10^(pkb - ph_pl)))
    PHF_ECF <- (1 / (1 + 10^(ph_ecf - pka))) * (1 / (1 + 10^(pkb - ph_ecf)))
    PHF_ICF <- (1 / (1 + 10^(ph_icf - pka))) * (1 / (1 + 10^(pkb - ph_icf)))
    PHF_LYS <- (1 / (1 + 10^(ph_lys - pka))) * (1 / (1 + 10^(pkb - ph_lys)))
    PHF_CSF <- (1 / (1 + 10^(ph_csf - pka))) * (1 / (1 + 10^(pkb - ph_csf)))

    # ---- 3. Passive diffusivity and permeability ----
    # Both regressions return per-second units; x 60 converts to per-minute,
    # pinned numerically against the published rat values in Yamamoto 2017
    # Tables 4-5. Saleh 2021 supplementary equations.
    Daq <- 10^(-4.113 - 0.4609 * log10(mw)) * 60
    P0  <- 10^(0.939 * logp - 6.21) * 60

    # ---- 4. Barrier and intracellular clearances ----
    # The total BCSFB surface area is split 50/50 between the lateral-
    # ventricle and third+fourth-ventricle barriers.
    Qp_BBB   <- (Daq / w_bbb) * (sa_bbb * f_para_bbb)
    Qt_BBB   <- 0.5 * P0 * (sa_bbb * f_trans)
    Qp_BCSFB <- (Daq / w_bcsfb) * ((sa_bcsfb / 2) * f_para_bcsfb)
    Qt_BCSFB <- 0.5 * P0 * ((sa_bcsfb / 2) * f_trans)
    # Non-specific phospholipid binding: water-to-oil and oil-to-water
    # clearances share the octanol/water partition ratio 10^logP.
    CL_wo  <- P0 * sa_bcm
    CL_ow  <- CL_wo / (10^logp)
    Q_LYSO <- P0 * sa_lyso

    # ---- 5. Asymmetry factors (back-solved from Kp,uu) ----
    # Closed forms from the Saleh 2021 supplementary equations, solved for the
    # efflux factor with the influx factor fixed at 1 (valid when Kp,uu < 1).
    AF_BBB_ef <- -(kpuu_ecf * q_brain * q_ecf +
                   kpuu_cisterna_magna * q_csf * (af_in * PHF_MV * Qt_BBB + Qp_BBB) +
                   q_brain * (kpuu_ecf * Qp_BBB - af_in * PHF_MV * Qt_BBB - Qp_BBB)) /
                 (kpuu_ecf * PHF_ECF * Qt_BBB * q_brain)
    AF_LV_ef <- (kpuu_ecf * q_brain * q_ecf -
                 q_csf * (kpuu_cisterna_magna * (af_in * PHF_MV * Qt_BCSFB + Qp_BCSFB) + kpuu_lateral_ventricle * q_brain) +
                 q_brain * (-kpuu_lateral_ventricle * Qp_BCSFB + af_in * PHF_MV * Qt_BCSFB + Qp_BCSFB)) /
               (kpuu_lateral_ventricle * PHF_CSF * Qt_BCSFB * q_brain)
    AF_TFV_ef <- (q_csf * (q_brain * (kpuu_lateral_ventricle - kpuu_cisterna_magna) -
                           kpuu_cisterna_magna * (af_in * PHF_MV * Qt_BCSFB + Qp_BCSFB)) +
                  q_brain * (-kpuu_cisterna_magna * Qp_BCSFB + af_in * PHF_MV * Qt_BCSFB + Qp_BCSFB)) /
                (kpuu_cisterna_magna * PHF_CSF * Qt_BCSFB * q_brain)

    # ---- 6. CNS compartment concentrations ----
    # Every CNS state holds an amount; each compartment carries the TOTAL
    # unbound concentration, of which the fraction PHF is uncharged.
    C_MV_unbound <- fu_plasma * (brain_vascular / v_brain_microvascular)
    C_ECF <- brain_ecf / v_ecf
    C_BCM <- brain_cell_membrane / v_brain_phospholipid
    C_ICF <- brain_icf / v_icf
    C_LYS <- brain_lysosome / v_lys
    C_LV  <- brain_csf_lv / v_lateral_ventricle
    C_TFV <- brain_csf_tfv / v_third_fourth_ventricle
    C_CM  <- brain_csf_cm / v_cisterna_magna
    C_SAS <- brain_csf_sas / v_subarachnoid_space

    # ---- 7. Barrier fluxes ----
    # Neutral drug crosses by both paracellular and transcellular routes;
    # charged drug is restricted to the paracellular route.
    inBBB <- Qp_BBB * C_MV_unbound + Qt_BBB * af_in * PHF_MV * C_MV_unbound
    efBBB <- Qp_BBB * C_ECF + Qt_BBB * AF_BBB_ef * PHF_ECF * C_ECF
    inLV  <- Qp_BCSFB * C_MV_unbound + Qt_BCSFB * af_in * PHF_MV * C_MV_unbound
    efLV  <- Qp_BCSFB * C_LV + Qt_BCSFB * AF_LV_ef * PHF_CSF * C_LV
    inTFV <- Qp_BCSFB * C_MV_unbound + Qt_BCSFB * af_in * PHF_MV * C_MV_unbound
    efTFV <- Qp_BCSFB * C_TFV + Qt_BCSFB * AF_TFV_ef * PHF_CSF * C_TFV

    # ---- 8. Empirical plasma model (forcing function) ----
    # Published as a forcing function: CNS uptake does NOT deplete plasma,
    # so the plasma compartment is deliberately not mass-balanced with brain.
    d/dt(depot)   <- -ka * depot
    d/dt(central) <- ka * depot - (cl / vc) * central - (q / vc) * central + (q / vp) * peripheral1
    d/dt(peripheral1) <- (q / vc) * central - (q / vp) * peripheral1

    # ---- 9. CNS PBPK system ----
    d/dt(brain_vascular)      <- q_brain * (central / vc - brain_vascular / v_brain_microvascular) -
                                 inBBB + efBBB - inLV + efLV - inTFV + efTFV
    d/dt(brain_ecf)           <- inBBB - efBBB - q_ecf * C_ECF -
                                 CL_wo * PHF_ECF * C_ECF + CL_ow * C_BCM
    d/dt(brain_cell_membrane) <- CL_wo * PHF_ECF * C_ECF + CL_wo * PHF_ICF * C_ICF -
                                 2 * CL_ow * C_BCM
    d/dt(brain_icf)           <- CL_ow * C_BCM - CL_wo * PHF_ICF * C_ICF -
                                 Q_LYSO * PHF_ICF * C_ICF + Q_LYSO * PHF_LYS * C_LYS
    d/dt(brain_lysosome)      <- Q_LYSO * PHF_ICF * C_ICF - Q_LYSO * PHF_LYS * C_LYS
    d/dt(brain_csf_lv)        <- inLV - efLV + q_ecf * C_ECF - q_csf * C_LV
    d/dt(brain_csf_tfv)       <- inTFV - efTFV + q_csf * C_LV - q_csf * C_TFV
    d/dt(brain_csf_cm)        <- q_csf * C_TFV - q_csf * C_CM
    d/dt(brain_csf_sas)       <- q_csf * C_CM - q_csf * C_SAS

    # ---- 10. Observations ----
    # Cc is the TOTAL plasma concentration described by the empirical model;
    # Ccu is the unbound plasma concentration that drives CNS uptake.
    # Cbrain_ecf is the unbound brain-ECF concentration, the paper's endpoint.
    Cc          <- central / vc
    Cc_unbound         <- fu_plasma * (central / vc)
    Cbrain_ecf  <- C_ECF
    Cbrain_icf  <- C_ICF
    Cbrain_csf_lv <- C_LV
    Cbrain_csf_cm <- C_CM
    Cc ~ prop(propSd)
  })
}
