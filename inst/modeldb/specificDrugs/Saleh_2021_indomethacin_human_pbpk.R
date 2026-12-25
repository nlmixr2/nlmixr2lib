Saleh_2021_indomethacin_human_pbpk <- function() {
  description <- paste(
    "PBPK (LeiCNS-PK3.0 CNS physiologically-based model, human version).",
    "Unbound indomethacin distribution into the brain and the cerebrospinal",
    "fluid (CSF). Nine CNS compartments: brain microvasculature, brain",
    "extracellular fluid (ECF), a phospholipid brain-cell-membrane binding",
    "compartment, brain intracellular fluid (ICF), lysosomes, and four CSF",
    "compartments in series (lateral ventricles, third + fourth ventricles,",
    "cisterna magna, subarachnoid space). Passive transport across the",
    "blood-brain barrier (BBB) and blood-CSF barrier (BCSFB) is",
    "paracellular (charged and neutral drug) plus transcellular (neutral",
    "drug only, set by compartment-specific pH factors); asymmetry",
    "factors back-calculated from the unbound tissue-to-plasma ratios",
    "(Kp,uu) stand in for active transport. All CNS parameters are fixed",
    "to human physiology or derived from the drug physicochemical",
    "properties. The plasma input is the empirical two-compartment",
    "unbound plasma PK model of Table 4 with first-order intramuscular absorption, acting as",
    "a forcing function (brain uptake does not deplete plasma)."
  )
  reference <- paste(
    "Saleh MAA, Loo CF, Elassaiss-Schaap J, De Lange ECM. Lumbar",
    "cerebrospinal fluid-to-brain extracellular fluid surrogacy is",
    "context-specific: insights from LeiCNS-PK3.0 simulations.",
    "J Pharmacokinet Pharmacodyn. 2021;48(5):725-741.",
    "doi:10.1007/s10928-021-09768-7."
  )
  vignette <- "Saleh_2021_leicns_pk30_csf_surrogacy"

  units <- list(time = "min", dosing = "ng", concentration = "ng/mL")
  dosing <- c("depot", "central")

  paper_specific_parameters <- c("f_trans")

  compartmentData <- list(
    depot = list(analyte = "indomethacin", units = "ng", specimen = "tissue", verified = TRUE),
    central = list(analyte = "indomethacin", units = "ng", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "indomethacin", units = "ng", specimen = "tissue", verified = TRUE),
    brain_vascular = list(analyte = "indomethacin", units = "ng", specimen = "plasma", verified = TRUE),
    brain_ecf = list(analyte = "indomethacin", units = "ng", specimen = "brain ISF", verified = TRUE),
    brain_cell_membrane = list(analyte = "indomethacin", units = "ng", specimen = "tissue", verified = TRUE),
    brain_icf = list(analyte = "indomethacin", units = "ng", specimen = "tissue", verified = TRUE),
    brain_lysosome = list(analyte = "indomethacin", units = "ng", specimen = "tissue", verified = TRUE),
    brain_csf_lv = list(analyte = "indomethacin", units = "ng", specimen = "CSF", verified = TRUE),
    brain_csf_tfv = list(analyte = "indomethacin", units = "ng", specimen = "CSF", verified = TRUE),
    brain_csf_cm = list(analyte = "indomethacin", units = "ng", specimen = "CSF", verified = TRUE),
    brain_csf_sas = list(analyte = "indomethacin", units = "ng", specimen = "CSF", verified = TRUE)
  )

  population <- list(
    species = "human",
    disease_state = "Patients with nerve root compression (Bannwarth 1990); plasma and lumbar CSF (SAS) data; CSF unbound fraction 0.47 (Friden 2009)",
    dose_range = "50 mg intramuscular (Figure 3)",
    notes = paste(
      "The CNS model was not fitted; it was evaluated against literature",
      "unbound brain ECF or lumbar CSF profiles from patients whose CNS",
      "physiology was not affected by their condition (Supplementary table 1).",
      "Subject numbers are those of the cited source studies and are not",
      "restated."
    )
  )

  ini({
    # ---- Empirical unbound plasma PK model: Table 4, human ----
    lcl <- log(14200); label("Central (elimination) clearance, Clcen (mL/min)")  # Table 4 Clcen 14200
    lvc <- log(1320000); label("Central volume, Vcen (mL)")  # Table 4 Vcen 1320000
    lq <- log(54600); label("Intercompartmental clearance to peripheral 1, Qcen-per1 (mL/min)")  # Table 4 Qcen-per1 54600
    lvp <- log(10300000); label("Peripheral 1 volume, Vper1 (mL)")  # Table 4 Vper1 10300000
    lka <- log(2850000); label("Intramuscular absorption rate constant (1/min)")  # Table 4 footnote a: estimated 2,850,000 1/min
    # Bioavailability 100% (Table 4 footnote a), so no bioavailability term.

    # ---- Drug physicochemical properties: Table 2 ----
    mw <- fixed(357.8); label("Molecular weight (g/mol)")  # Table 2
    logp <- fixed(4.27); label("Octanol/water partition coefficient, logP (unitless)")  # Table 2
    pka <- fixed(3.79); label("Ionization constant of the strongest acidic group, pKa (unitless)")  # Table 2
    pkb <- fixed(-2.9); label("Ionization constant of the strongest basic group, pKb (unitless)")  # Table 2

    # ---- Unbound tissue-to-plasma ratios: Table 2, footnote c (Kp,uu,ECF measured in rats, AF corrected for human translation) and g (Kp,uu,LV and Kp,uu,CM measured in humans) ----
    kpuu_ecf <- fixed(0.1); label("Kp,uu brain ECF-to-plasma (unitless)")  # Table 2 Kpuu,ECF
    kpuu_lateral_ventricle <- fixed(0.272); label("Kp,uu lateral ventricle CSF-to-plasma (unitless)")  # Table 2 Kpuu,LV
    kpuu_cisterna_magna <- fixed(0.272); label("Kp,uu cisterna magna CSF-to-plasma (unitless)")  # Table 2 Kpuu,CM
    # Table 2 footnote c: BBB transporter expression is at least eightfold
    # lower in humans than in rats, so the BBB asymmetry factor calculated
    # from the rat Kp,uu,ECF is divided by 8 (printed AFout,ECF 5.7). The
    # BCSFB Kp,uu values were measured in humans and are not scaled.
    faf_bbb <- fixed(1 / 8); label("Human translation factor on the BBB asymmetry factor (unitless)")  # Table 2 footnote c: divided by scaling factor = 8

    # ---- Human CNS physiology: Supplementary table 2 ----
    v_brain_microvascular <- fixed(45); label("Brain microvasculature volume (mL)")  # Suppl. table 2
    v_ecf <- fixed(253); label("Brain ECF volume (mL)")  # Suppl. table 2
    v_icf <- fixed(1000); label("Brain ICF volume (mL)")  # Suppl. table 2
    v_lys <- fixed(12.5); label("Brain cell lysosome volume (mL)")  # Suppl. table 2
    v_lateral_ventricle <- fixed(20); label("Lateral ventricle CSF volume (mL)")  # Suppl. table 2
    v_third_fourth_ventricle <- fixed(3); label("Third + fourth ventricle CSF volume (mL)")  # Suppl. table 2
    v_cisterna_magna <- fixed(1); label("Cisterna magna CSF volume (mL)")  # Suppl. table 2
    v_subarachnoid_space <- fixed(116); label("Subarachnoid space CSF volume (mL)")  # Suppl. table 2
    # Brain cell membrane (phospholipid) volume is 5% of total brain volume
    # (main text, Brain tissue non-specific binding); total brain 1250 mL.
    v_brain_cell_membrane <- fixed(0.05 * 1250); label("Brain cell membrane (phospholipid) volume (mL)")  # Main text 5% x Suppl. table 2 V_tot 1250 mL
    q_brain <- fixed(689); label("Cerebral blood flow (mL/min)")  # Suppl. table 2
    q_ecf <- fixed(0.2); label("Brain ECF bulk flow (mL/min)")  # Suppl. table 2
    q_csf <- fixed(0.42); label("CSF flow (mL/min)")  # Suppl. table 2
    sa_bbb <- fixed(150000); label("BBB surface area (cm^2)")  # Suppl. table 2
    # Total BCSFB area; Suppl. table 2 footnote: half each at the lateral and
    # the third + fourth ventricles.
    sa_bcsfb <- fixed(15000); label("BCSFB total surface area (cm^2)")  # Suppl. table 2
    sa_bcm <- fixed(2666520); label("Brain cell membrane surface area (cm^2)")  # Suppl. table 2
    sa_lyso <- fixed(1980260); label("Lysosome membrane surface area (cm^2)")  # Suppl. table 2
    # Effective surface areas are printed as percentages.
    f_trans <- fixed(99.8 / 100); label("Transcellular effective surface-area fraction, BBB and BCSFB (unitless)")  # Suppl. table 2: 99.8%
    f_para_bbb <- fixed(0.004 / 100); label("Paracellular effective surface-area fraction, BBB (unitless)")  # Suppl. table 2: 0.004%
    f_para_bcsfb <- fixed(0.016 / 100); label("Paracellular effective surface-area fraction, BCSFB (unitless)")  # Suppl. table 2: 0.016%
    # Widths in um converted to cm; the BCSFB width shares the BBB cell
    # (merged cell in the source table).
    w_bbb <- fixed(0.5 * 1e-4); label("BBB width (cm)")  # Suppl. table 2: 0.5 um
    w_bcsfb <- fixed(0.5 * 1e-4); label("BCSFB width (cm)")  # Suppl. table 2: 0.5 um (merged cell)
    # The microvasculature pH cell is merged with the plasma row (7.4).
    ph_pl <- fixed(7.4); label("Plasma and brain microvasculature pH (unitless)")  # Suppl. table 2
    ph_ecf <- fixed(7.3); label("Brain ECF pH (unitless)")  # Suppl. table 2
    ph_csf <- fixed(7.3); label("CSF pH (unitless)")  # Suppl. table 2
    ph_icf <- fixed(7); label("Brain ICF pH (unitless)")  # Suppl. table 2
    ph_lys <- fixed(5); label("Brain cell lysosome pH (unitless)")  # Suppl. table 2

    # ---- Interindividual variability: Table 4, reported as %CV;
    # variance = (CV / 100)^2 ----
    etalq ~ 2.12868  # Table 4 IIV Qcen-per1 145.9%

    # ---- Residual variability on plasma: Table 4 ----
    propSd <- 0.223; label("Proportional residual error on unbound plasma concentration (fraction)")  # Table 4 Proportional 22.3%
  })

  model({
    # ---- 1. Empirical unbound plasma PK (Table 4) ----
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp)
    ka <- exp(lka)

    # ---- 2. pH factors: neutral fraction of the drug in each compartment ----
    # PHF_acidic = 1 / (1 + 10^(pH - pKa)); PHF_basic = 1 / (1 + 10^(pKb - pH));
    # PHF = PHF_acidic x PHF_basic (main text, pH effect on drug ionization).
    PHF_MV <- (1 / (1 + 10^(ph_pl - pka))) * (1 / (1 + 10^(pkb - ph_pl)))
    PHF_ECF <- (1 / (1 + 10^(ph_ecf - pka))) * (1 / (1 + 10^(pkb - ph_ecf)))
    PHF_CSF <- (1 / (1 + 10^(ph_csf - pka))) * (1 / (1 + 10^(pkb - ph_csf)))
    PHF_ICF <- (1 / (1 + 10^(ph_icf - pka))) * (1 / (1 + 10^(pkb - ph_icf)))
    PHF_LYS <- (1 / (1 + 10^(ph_lys - pka))) * (1 / (1 + 10^(pkb - ph_lys)))

    # ---- 3. Passive transport (Supplementary equations) ----
    # log10 Daq (cm^2/s) = -4.113 - 0.4609 log10 MW; log10 P0 (cm/s) =
    # 0.939 logP - 6.21. Both are per second; x 60 gives per minute.
    Daq <- 10^(-4.113 - 0.4609 * log10(mw)) * 60
    P0 <- 10^(0.939 * logp - 6.21) * 60
    # Each BCSFB (lateral ventricles; third + fourth ventricles) has half the
    # total BCSFB surface area (Suppl. table 2 footnote).
    Qp_BBB <- (Daq / w_bbb) * sa_bbb * f_para_bbb
    Qt_BBB <- 0.5 * P0 * sa_bbb * f_trans
    Qp_BCSFB <- (Daq / w_bcsfb) * (sa_bcsfb / 2) * f_para_bcsfb
    Qt_BCSFB <- 0.5 * P0 * (sa_bcsfb / 2) * f_trans
    # Non-specific binding to brain cell membrane phospholipids: the
    # membrane-to-water concentration ratio at steady state is P_oct/water
    # (main text), so CL_ow = CL_wo / 10^logP.
    CL_wo <- P0 * sa_bcm
    CL_ow <- CL_wo / 10^logp
    Q_LYSO <- P0 * sa_lyso

    # ---- 4. Kp,uu (Table 2) ----
    kp_ecf <- kpuu_ecf
    kp_lv <- kpuu_lateral_ventricle
    kp_cm <- kpuu_cisterna_magna

    # ---- 5. Asymmetry factors (Supplementary equations, closed forms) ----
    # Kp,uu < 1: influx AF = 1 and the efflux AF is back-calculated;
    # Kp,uu > 1: efflux AF = 1 and the influx AF is back-calculated;
    # Kp,uu = 1: both are 1 (main text, Asymmetry factors).
    # The human translation factors scale the back-calculated factor (Table 2).
    if (kp_ecf < 1) {
      AF_BBB_in <- 1
      AF_BBB_ef <- faf_bbb * (-(kp_ecf * q_brain * q_ecf + kp_cm * q_csf * (PHF_MV * Qt_BBB + Qp_BBB) +
        q_brain * (kp_ecf * Qp_BBB - PHF_MV * Qt_BBB - Qp_BBB)) /
        (kp_ecf * PHF_ECF * Qt_BBB * q_brain))
    } else if (kp_ecf > 1) {
      AF_BBB_ef <- 1
      AF_BBB_in <- faf_bbb * (-(kp_ecf * q_brain * q_ecf + kp_cm * Qp_BBB * q_csf +
        q_brain * (kp_ecf * (PHF_ECF * Qt_BBB + Qp_BBB) - Qp_BBB)) /
        (PHF_MV * Qt_BBB * (kp_cm * q_csf - q_brain)))
    } else {
      AF_BBB_in <- 1
      AF_BBB_ef <- 1
    }
    if (kp_lv < 1) {
      AF_LV_in <- 1
      AF_LV_ef <- ((kp_ecf * q_brain * q_ecf - q_csf * (kp_cm * (PHF_MV * Qt_BCSFB + Qp_BCSFB) + kp_lv * q_brain) +
        q_brain * (-kp_lv * Qp_BCSFB + PHF_MV * Qt_BCSFB + Qp_BCSFB)) /
        (kp_lv * PHF_CSF * Qt_BCSFB * q_brain))
    } else if (kp_lv > 1) {
      AF_LV_ef <- 1
      AF_LV_in <- ((kp_ecf * q_brain * q_ecf - q_csf * (kp_lv * q_brain + kp_cm * Qp_BCSFB) -
        q_brain * (kp_lv * (PHF_CSF * Qt_BCSFB + Qp_BCSFB) - Qp_BCSFB)) /
        (PHF_MV * Qt_BCSFB * (kp_cm * q_csf - q_brain)))
    } else {
      AF_LV_in <- 1
      AF_LV_ef <- 1
    }
    if (kp_cm < 1) {
      AF_TFV_in <- 1
      AF_TFV_ef <- ((q_csf * (q_brain * (kp_lv - kp_cm) - kp_cm * (PHF_MV * Qt_BCSFB + Qp_BCSFB)) +
        q_brain * (-kp_cm * Qp_BCSFB + PHF_MV * Qt_BCSFB + Qp_BCSFB)) /
        (kp_cm * PHF_CSF * Qt_BCSFB * q_brain))
    } else if (kp_cm > 1) {
      AF_TFV_ef <- 1
      AF_TFV_in <- ((q_csf * (q_brain * (kp_lv - kp_cm) - kp_cm * Qp_BCSFB) +
        q_brain * (-kp_cm * (PHF_CSF * Qt_BCSFB + Qp_BCSFB) + Qp_BCSFB)) /
        (PHF_MV * Qt_BCSFB * (kp_cm * q_csf - q_brain)))
    } else {
      AF_TFV_in <- 1
      AF_TFV_ef <- 1
    }

    # ---- 6. Unbound concentrations ----
    # The plasma model describes unbound concentrations, so the
    # microvasculature carries unbound drug as well.
    C_PL <- central / vc
    C_MV <- brain_vascular / v_brain_microvascular
    C_ECF <- brain_ecf / v_ecf
    C_BCM <- brain_cell_membrane / v_brain_cell_membrane
    C_ICF <- brain_icf / v_icf
    C_LYS <- brain_lysosome / v_lys
    C_LV <- brain_csf_lv / v_lateral_ventricle
    C_TFV <- brain_csf_tfv / v_third_fourth_ventricle
    C_CM <- brain_csf_cm / v_cisterna_magna
    C_SAS <- brain_csf_sas / v_subarachnoid_space

    # ---- 7. Barrier fluxes (Supplementary fig. 1) ----
    # Paracellular transport carries charged and neutral drug; transcellular
    # transport carries the neutral fraction only.
    inBBB <- (Qp_BBB + Qt_BBB * AF_BBB_in * PHF_MV) * C_MV
    efBBB <- (Qp_BBB + Qt_BBB * AF_BBB_ef * PHF_ECF) * C_ECF
    inLV <- (Qp_BCSFB + Qt_BCSFB * AF_LV_in * PHF_MV) * C_MV
    efLV <- (Qp_BCSFB + Qt_BCSFB * AF_LV_ef * PHF_CSF) * C_LV
    inTFV <- (Qp_BCSFB + Qt_BCSFB * AF_TFV_in * PHF_MV) * C_MV
    efTFV <- (Qp_BCSFB + Qt_BCSFB * AF_TFV_ef * PHF_CSF) * C_TFV

    # ---- 8. Empirical plasma model (forcing function) ----
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (cl / vc) * central - (q / vc) * central + (q / vp) * peripheral1
    d/dt(peripheral1) <- (q / vc) * central - (q / vp) * peripheral1

    # ---- 9. CNS model (Supplementary fig. 1) ----
    # Cerebral blood flow links plasma and the microvasculature; ECF bulk
    # flow drains brain ECF into the lateral ventricles; CSF flows from the
    # lateral ventricles through the third + fourth ventricles and cisterna
    # magna to the subarachnoid space and is absorbed there.
    d/dt(brain_vascular) <- q_brain * (C_PL - C_MV) - inBBB + efBBB - inLV + efLV - inTFV + efTFV
    d/dt(brain_ecf) <- inBBB - efBBB - q_ecf * C_ECF - CL_wo * PHF_ECF * C_ECF + CL_ow * C_BCM
    d/dt(brain_cell_membrane) <- CL_wo * PHF_ECF * C_ECF + CL_wo * PHF_ICF * C_ICF - 2 * CL_ow * C_BCM
    d/dt(brain_icf) <- CL_ow * C_BCM - CL_wo * PHF_ICF * C_ICF - Q_LYSO * PHF_ICF * C_ICF + Q_LYSO * PHF_LYS * C_LYS
    d/dt(brain_lysosome) <- Q_LYSO * PHF_ICF * C_ICF - Q_LYSO * PHF_LYS * C_LYS
    d/dt(brain_csf_lv) <- inLV - efLV + q_ecf * C_ECF - q_csf * C_LV
    d/dt(brain_csf_tfv) <- inTFV - efTFV + q_csf * C_LV - q_csf * C_TFV
    d/dt(brain_csf_cm) <- q_csf * C_TFV - q_csf * C_CM
    d/dt(brain_csf_sas) <- q_csf * C_CM - q_csf * C_SAS

    # ---- 10. Observations (all unbound, ng/mL) ----
    Cc <- C_PL
    Cbrain_ecf <- C_ECF
    Cbrain_icf <- C_ICF
    Cbrain_csf_lv <- C_LV
    Cbrain_csf_cm <- C_CM
    Cbrain_csf_sas <- C_SAS
    Cc ~ prop(propSd)
  })
}
