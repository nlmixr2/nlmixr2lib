Kim_2022_fexuprazan_pbpk <- function() {
  description <- paste0(
    "PBPK-driven gastric-pH PK-PD model for oral fexuprazan (DWP14012, a ",
    "potassium-competitive acid blocker) in healthy adults (Kim et al. 2022, ",
    "Scenarios B, C and D). The PK layer is the 13-compartment whole-body ",
    "perfusion-limited PBPK model of Jeong 2021 (reproduced here so the model ",
    "is self-contained); it supplies both the plasma and the stomach-tissue ",
    "fexuprazan concentration. Three pharmacodynamic readouts share this one ",
    "PK layer: an indirect-response pOH model driven by the unbound PLASMA ",
    "concentration (Scenario B, output 'ph_b'); an indirect-response pOH ",
    "model driven by the unbound STOMACH concentration (Scenario C, output ",
    "'ph_c'); and a direct sigmoid-Emax model driven by the unbound stomach ",
    "concentration (Scenario D, the canonical 'gastric_ph' output, which the ",
    "paper found to be the best of the four scenarios). Intragastric pH is ",
    "14 - pOH for the indirect models (pH + pOH = 14). Deterministic: the ",
    "paper reports no inter-individual variance and no residual-error model."
  )
  reference <- paste0(
    "Kim MS, Lee N, Lee A, Chae YJ, Chung SJ, Lee KR. Model-Based Prediction ",
    "of Acid Suppression and Proposal of a New Dosing Regimen of Fexuprazan ",
    "in Humans. Pharmaceuticals (Basel). 2022;15(6):709. doi:10.3390/ph15060709. ",
    "The PK layer is the PBPK model of Jeong YS, Kim MS, Lee N, Lee A, Chae YJ, ",
    "Chung SJ, Lee KR. Development of Physiologically Based Pharmacokinetic ",
    "Model for Orally Administered Fexuprazan in Humans. Pharmaceutics. ",
    "2021;13(6):813. doi:10.3390/pharmaceutics13060813"
  )
  vignette <- "Kim_2022_fexuprazan"
  paper_specific_parameters <- c(
    "lphbaseline_b",
    "lphbaseline_c",
    "lphbaseline_d"
  )

  units <- list(
    time = "min",
    dosing = "mg",
    concentration = "ng/mL"
  )
  dosing <- c("depot")

  # The two intestinal segments are perfused tissue compartments (Jeong 2021);
  # pOH_b and pOH_c are the two indirect-response gastric-pOH turnover pools
  # (Scenarios B and C), not drug-amount compartments.
  paper_specific_compartments <- c(
    "small_intestine",
    "large_intestine",
    "pOH_b",
    "pOH_c"
  )

  compartmentData <- list(
    depot = list(analyte = "fexuprazan", units = "mg", specimen = "administration site", verified = TRUE),
    venous = list(analyte = "fexuprazan", units = "mg", specimen = "whole blood", verified = TRUE),
    lung = list(analyte = "fexuprazan", units = "mg", specimen = "tissue", verified = TRUE),
    arterial = list(analyte = "fexuprazan", units = "mg", specimen = "whole blood", verified = TRUE),
    adipose = list(analyte = "fexuprazan", units = "mg", specimen = "tissue", verified = TRUE),
    adrenal = list(analyte = "fexuprazan", units = "mg", specimen = "tissue", verified = TRUE),
    brain = list(analyte = "fexuprazan", units = "mg", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "fexuprazan", units = "mg", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "fexuprazan", units = "mg", specimen = "tissue", verified = TRUE),
    stomach = list(analyte = "fexuprazan", units = "mg", specimen = "tissue", verified = TRUE),
    spleen = list(analyte = "fexuprazan", units = "mg", specimen = "tissue", verified = TRUE),
    small_intestine = list(analyte = "fexuprazan", units = "mg", specimen = "tissue", verified = TRUE),
    large_intestine = list(analyte = "fexuprazan", units = "mg", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "fexuprazan", units = "mg", specimen = "tissue", verified = TRUE),
    pOH_b = list(
      analyte = "hydroxide ion level pOH (Scenario B, plasma-driven)",
      units = "pOH units",
      specimen = "not applicable",
      verified = TRUE
    ),
    pOH_c = list(
      analyte = "hydroxide ion level pOH (Scenario C, stomach-driven)",
      units = "pOH units",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 2L,
    age_range = NULL,
    weight_range = "70 kg reference adult (Jeong 2021 Table 1 physiology)",
    sex_female_pct = NA_real_,
    race_ethnicity = "Training set Korean healthy male volunteers (Sunwoo 2018); validation set Korean, Caucasian and Japanese healthy volunteers (Hwang 2020).",
    disease_state = "Healthy volunteers",
    dose_range = "10-320 mg once daily orally for 7 days (pH data).",
    regions = "Republic of Korea (training); multinational (validation)",
    notes = paste0(
      "The PBPK PK layer is fixed from Jeong 2021 (Fa and CLu,add optimized ",
      "there; all other PK values are physiological or in-silico constants). ",
      "The three PD scenarios were each fitted to the intragastric-pH ",
      "profiles after 10-320 mg once daily (Table 3, Scenarios B, C, D). The ",
      "paper tabulates no subject-level demographics."
    )
  )

  ini({
    # ================================================================
    # PK LAYER -- Jeong 2021 whole-body PBPK (reproduced; all fixed).
    # ================================================================
    # Organ volumes (mL) -- Jeong 2021 Table 1 'Volume (mL)'.
    v_adipose <- fixed(15000)
    label("Volume of adipose tissue (mL)") # Jeong 2021 Table 1 'Adipose'
    v_adrenal <- fixed(14)
    label("Volume of adrenal gland (mL)") # Jeong 2021 Table 1 'Adrenal gland'
    v_brain <- fixed(1400)
    label("Volume of brain (mL)") # Jeong 2021 Table 1 'Brain'
    v_heart <- fixed(329)
    label("Volume of heart (mL)") # Jeong 2021 Table 1 'Heart'
    v_kidney <- fixed(308)
    label("Volume of kidney (mL)") # Jeong 2021 Table 1 'Kidney'
    v_large_intestine <- fixed(371)
    label("Volume of large intestine (mL)") # Jeong 2021 Table 1 'Large Intestine'
    v_liver <- fixed(1800)
    label("Volume of liver (mL)") # Jeong 2021 Table 1 'Liver'
    v_lung <- fixed(532)
    label("Volume of lung (mL)") # Jeong 2021 Table 1 'Lung'
    v_small_intestine <- fixed(520)
    label("Volume of small intestine (mL)") # Jeong 2021 Table 1 'Small Intestine'
    v_spleen <- fixed(182)
    label("Volume of spleen (mL)") # Jeong 2021 Table 1 'Spleen'
    v_stomach <- fixed(147)
    label("Volume of stomach (mL)") # Jeong 2021 Table 1 'Stomach'
    v_venous <- fixed(3470)
    label("Volume of venous blood (mL)") # Jeong 2021 Table 1 'Venous blood'
    v_arterial <- fixed(1730)
    label("Volume of arterial blood (mL)") # Jeong 2021 Table 1 'Arterial blood'

    # Organ blood flows (mL/min) -- Jeong 2021 Table 1 'Blood Flow (mL/min)'.
    q_adipose <- fixed(270)
    label("Blood flow to adipose tissue (mL/min)") # Jeong 2021 Table 1 'Adipose'
    q_adrenal <- fixed(15.6)
    label("Blood flow to adrenal gland (mL/min)") # Jeong 2021 Table 1 'Adrenal gland'
    q_brain <- fixed(593)
    label("Blood flow to brain (mL/min)") # Jeong 2021 Table 1 'Brain'
    q_heart <- fixed(208)
    label("Blood flow to heart (mL/min)") # Jeong 2021 Table 1 'Heart'
    q_kidney <- fixed(910)
    label("Blood flow to kidney (mL/min)") # Jeong 2021 Table 1 'Kidney'
    q_large_intestine <- fixed(208)
    label("Blood flow to large intestine (mL/min)") # Jeong 2021 Table 1 'Large Intestine'
    q_liver <- fixed(1326)
    label("Total blood flow to liver (mL/min)") # Jeong 2021 Table 1 'Liver'
    q_lung <- fixed(5200)
    label("Blood flow to lung = cardiac output (mL/min)") # Jeong 2021 Table 1 'Lung' and caption
    q_small_intestine <- fixed(520)
    label("Blood flow to small intestine (mL/min)") # Jeong 2021 Table 1 'Small Intestine'
    q_spleen <- fixed(104)
    label("Blood flow to spleen (mL/min)") # Jeong 2021 Table 1 'Spleen'
    q_stomach <- fixed(52)
    label("Blood flow to stomach (mL/min)") # Jeong 2021 Table 1 'Stomach'

    # Human tissue-to-plasma partition coefficients -- Jeong 2021 Table 3.
    lkp_adrenal <- fixed(log(20.8))
    label("Log adrenal gland-to-plasma partition coefficient (unitless)") # Jeong 2021 Table 3 Kp 'Adrenal gland' = 20.8
    lkp_adipose <- fixed(log(4.32))
    label("Log adipose-to-plasma partition coefficient (unitless)") # Jeong 2021 Table 3 Kp 'Adipose' = 4.32
    lkp_brain <- fixed(log(1.32))
    label("Log brain-to-plasma partition coefficient (unitless)") # Jeong 2021 Table 3 Kp 'Brain' = 1.32
    lkp_heart <- fixed(log(4.60))
    label("Log heart-to-plasma partition coefficient (unitless)") # Jeong 2021 Table 3 Kp 'Heart' = 4.60
    lkp_kidney <- fixed(log(16.4))
    label("Log kidney-to-plasma partition coefficient (unitless)") # Jeong 2021 Table 3 Kp 'Kidney' = 16.4
    lkp_liver <- fixed(log(303))
    label("Log liver-to-plasma partition coefficient (unitless)") # Jeong 2021 Table 3 Kp 'Liver' = 303
    lkp_lung <- fixed(log(87.6))
    label("Log lung-to-plasma partition coefficient (unitless)") # Jeong 2021 Table 3 Kp 'Lung' = 87.6
    lkp_large_intestine <- fixed(log(40.8))
    label("Log large intestine-to-plasma partition coefficient (unitless)") # Jeong 2021 Table 3 Kp 'Large Intestine' = 40.8
    lkp_small_intestine <- fixed(log(124))
    label("Log small intestine-to-plasma partition coefficient (unitless)") # Jeong 2021 Table 3 Kp 'Small Intestine' = 124
    lkp_spleen <- fixed(log(17.8))
    label("Log spleen-to-plasma partition coefficient (unitless)") # Jeong 2021 Table 3 Kp 'Spleen' = 17.8
    lkp_stomach <- fixed(log(193))
    label("Log stomach-to-plasma partition coefficient (unitless)") # Jeong 2021 Table 3 Kp 'Stomach' = 193

    # Drug-specific PK constants -- Jeong 2021 Table 3.
    fu <- fixed(0.0645)
    label("Fraction of fexuprazan unbound in plasma, fu,p (unitless)") # Jeong 2021 Table 3 'fup' = 0.0645
    bpr <- fixed(0.8)
    label("Blood-to-plasma concentration ratio R (unitless)") # Jeong 2021 Table 3 'B/P ratio (R)' = 0.8
    fu_microsomes <- fixed(0.904)
    label("Fraction unbound in human liver microsomes, fu,mic (unitless)") # Jeong 2021 Table 3 'fu,mic' = 0.904
    mw <- fixed(410.4)
    label("Fexuprazan molecular weight (g/mol)")
    # Chemical constant for C19H17F3N2O3S; unit bridge from mg/mL to uM for the Km terms (see Jeong_2021_fexuprazan_pbpk).

    # Absorption -- Jeong 2021 Table 3.
    lka <- fixed(log(0.0606))
    label("Log first-order absorption rate constant Ka (1/min)") # Jeong 2021 Table 3 'Ka (min-1)' = 0.0606
    lfdepot <- fixed(log(0.761))
    label("Log fraction absorbed Fa (unitless)") # Jeong 2021 Table 3 'Fa' = 0.761 (optimized)

    # Hepatic elimination -- Jeong 2021 Table 3.
    lclint_add <- fixed(log(12900))
    label("Log additional unbound intrinsic clearance CLu,add (mL/min)") # Jeong 2021 Table 3 'CLu,add (L/min)' = 12.9 (optimized), stored as mL/min
    lvmax_m14 <- fixed(log(248))
    label("Log whole-liver Vmax of CYP3A4 M14 formation (nmol/min)") # Jeong 2021 Table 3 'M14 Formation by CYP3A4' Vmax = 248
    lkm_m14 <- fixed(log(0.093))
    label("Log Km of CYP3A4 M14 formation (uM)") # Jeong 2021 Table 3 'M14 Formation by CYP3A4' Km = 0.093
    lvmax_m11 <- fixed(log(800))
    label("Log whole-liver Vmax of CYP3A4 M11 formation (nmol/min)") # Jeong 2021 Table 3 'M11 Formation by CYP3A4' Vmax = 800
    lkm_m11 <- fixed(log(15.95))
    label("Log Km of CYP3A4 M11 formation (uM)") # Jeong 2021 Table 3 'M11 Formation by CYP3A4' Km = 15.95

    # ================================================================
    # PD LAYER -- Kim 2022 Table 3 (estimated; not fixed).
    # ================================================================
    # Unbound fexuprazan fraction in stomach tissue, fu,stomach =
    # fu,p / Kp,stomach (Methods 2.3). A measured-derived constant.
    fu_stomach <- fixed(0.000335)
    label("Fraction of fexuprazan unbound in stomach, fu,stomach (unitless)") # Methods 2.3 'fu,stomach = fu,p / Kp,stomach; 0.000335 in humans'

    # Scenario B -- indirect response on unbound PLASMA concentration.
    lphbaseline_b <- log(1.22)
    label("Log baseline intragastric pH, Scenario B (unitless)") # Table 3 Scenario B 'pHbaseline' = 1.22 (pH units)
    lkin_b <- log(0.139)
    label("Log zero-order pOH production rate kin, Scenario B (1/min)") # Table 3 Scenario B 'kin (pOH/min)' = 0.139
    imax_b <- 0.401
    label("Maximum fractional inhibition of kin, Scenario B (unitless)") # Table 3 Scenario B 'Imax (ratio)' = 0.401
    lic50_b <- log(1.16)
    label("Log unbound plasma IC50, Scenario B (ng/mL)") # Table 3 Scenario B 'IC50 (ng/mL)' = 1.16 (unbound)
    lhill_b <- log(2.14)
    label("Log Hill exponent gamma, Scenario B (unitless)") # Table 3 Scenario B 'gamma' = 2.14

    # Scenario C -- indirect response on unbound STOMACH concentration.
    lphbaseline_c <- log(1.29)
    label("Log baseline intragastric pH, Scenario C (unitless)") # Table 3 Scenario C 'pHbaseline' = 1.29 (pH units)
    lkin_c <- log(1760)
    label("Log zero-order pOH production rate kin, Scenario C (1/min)") # Table 3 Scenario C 'kin (pOH/min)' = 1760
    imax_c <- 0.378
    label("Maximum fractional inhibition of kin, Scenario C (unitless)") # Table 3 Scenario C 'Imax (ratio)' = 0.378
    lic50_c <- log(0.919)
    label("Log unbound stomach IC50, Scenario C (ng/g)") # Table 3 Scenario C 'IC50 (ng/g tissue)' = 0.919 (unbound)
    lhill_c <- log(2.16)
    label("Log Hill exponent gamma, Scenario C (unitless)") # Table 3 Scenario C 'gamma' = 2.16

    # Scenario D -- direct sigmoid Emax on unbound STOMACH concentration.
    lphbaseline_d <- log(1.04)
    label("Log baseline intragastric pH, Scenario D (unitless)") # Table 3 Scenario D 'pHbaseline' = 1.04 (pH units)
    lemax_d <- log(5.50)
    label("Log maximum attainable pH increment Emax, Scenario D (unitless)") # Table 3 Scenario D 'Emax (pH)' = 5.50
    lhill_d <- log(1.58)
    label("Log Hill exponent gamma, Scenario D (unitless)") # Table 3 Scenario D 'gamma' = 1.58
    lec50_d <- log(0.992)
    label("Log unbound stomach EC50, Scenario D (ng/g)") # Table 3 Scenario D 'EC50 (ng/g tissue)' = 0.992 (unbound)

    # Residual error -- none reported; encoded as zero (see vignette).
    propSd <- fixed(0)
    label("Proportional residual error on plasma concentration; ZERO - not reported (fraction)")
  })

  model({
    # ---- PK: Jeong 2021 PBPK -------------------------------------------
    ka <- exp(lka)
    fdepot <- exp(lfdepot)
    clint_add <- exp(lclint_add)
    vmax_m14 <- exp(lvmax_m14)
    km_m14 <- exp(lkm_m14)
    vmax_m11 <- exp(lvmax_m11)
    km_m11 <- exp(lkm_m11)

    kp_adrenal <- exp(lkp_adrenal)
    kp_adipose <- exp(lkp_adipose)
    kp_brain <- exp(lkp_brain)
    kp_heart <- exp(lkp_heart)
    kp_kidney <- exp(lkp_kidney)
    kp_liver <- exp(lkp_liver)
    kp_lung <- exp(lkp_lung)
    kp_large_intestine <- exp(lkp_large_intestine)
    kp_small_intestine <- exp(lkp_small_intestine)
    kp_spleen <- exp(lkp_spleen)
    kp_stomach <- exp(lkp_stomach)

    qco <- q_lung
    q_hepatic_artery <- q_liver - q_stomach - q_spleen - q_small_intestine -
      q_large_intestine
    q_residual <- qco - q_adrenal - q_adipose - q_brain - q_heart - q_kidney -
      q_liver

    c_venous <- venous / v_venous
    c_arterial <- arterial / v_arterial
    c_lung <- lung / v_lung
    c_adipose <- adipose / v_adipose
    c_adrenal <- adrenal / v_adrenal
    c_brain <- brain / v_brain
    c_heart <- heart / v_heart
    c_kidney <- kidney / v_kidney
    c_stomach <- stomach / v_stomach
    c_spleen <- spleen / v_spleen
    c_small_intestine <- small_intestine / v_small_intestine
    c_large_intestine <- large_intestine / v_large_intestine
    c_liver <- liver / v_liver

    c_liver_unbound <- c_liver * fu / kp_liver
    c_liver_unbound_um <- c_liver_unbound * 1e6 / mw
    clint_unbound <- vmax_m14 / (km_m14 * fu_microsomes + c_liver_unbound_um) +
      vmax_m11 / (km_m11 * fu_microsomes + c_liver_unbound_um) +
      clint_add

    d/dt(depot) <- -ka * depot
    f(depot) <- fdepot

    d/dt(adipose) <- q_adipose * (c_arterial - c_adipose * bpr / kp_adipose)
    d/dt(adrenal) <- q_adrenal * (c_arterial - c_adrenal * bpr / kp_adrenal)
    d/dt(brain) <- q_brain * (c_arterial - c_brain * bpr / kp_brain)
    d/dt(heart) <- q_heart * (c_arterial - c_heart * bpr / kp_heart)
    d/dt(kidney) <- q_kidney * (c_arterial - c_kidney * bpr / kp_kidney)
    d/dt(stomach) <- q_stomach * (c_arterial - c_stomach * bpr / kp_stomach)
    d/dt(spleen) <- q_spleen * (c_arterial - c_spleen * bpr / kp_spleen)
    d/dt(small_intestine) <- q_small_intestine *
      (c_arterial - c_small_intestine * bpr / kp_small_intestine)
    d/dt(large_intestine) <- q_large_intestine *
      (c_arterial - c_large_intestine * bpr / kp_large_intestine)

    d/dt(liver) <- ka * depot +
      q_hepatic_artery * c_arterial +
      q_stomach * c_stomach * bpr / kp_stomach +
      q_spleen * c_spleen * bpr / kp_spleen +
      q_small_intestine * c_small_intestine * bpr / kp_small_intestine +
      q_large_intestine * c_large_intestine * bpr / kp_large_intestine -
      q_liver * c_liver * bpr / kp_liver -
      clint_unbound * c_liver_unbound

    d/dt(venous) <- q_adrenal * c_adrenal * bpr / kp_adrenal +
      q_adipose * c_adipose * bpr / kp_adipose +
      q_brain * c_brain * bpr / kp_brain +
      q_heart * c_heart * bpr / kp_heart +
      q_kidney * c_kidney * bpr / kp_kidney +
      q_liver * c_liver * bpr / kp_liver +
      q_residual * c_arterial -
      qco * c_venous

    d/dt(lung) <- qco * (c_venous - c_lung * bpr / kp_lung)
    d/dt(arterial) <- qco * (c_lung * bpr / kp_lung - c_arterial)

    # ---- Drug drivers for the PD layer ---------------------------------
    # Plasma concentration (ng/mL) = venous blood / R; unbound = * fu,p.
    Cc <- c_venous / bpr * 1e6
    Cc_unbound <- max(Cc, 0) * fu
    # Stomach-tissue concentration (ng/g; density 1 g/mL, Methods 2.1.3);
    # unbound stomach = total stomach * fu,stomach (Methods 2.3).
    c_stomach_ngg <- max(c_stomach, 0) * 1e6
    c_stomach_unbound <- c_stomach_ngg * fu_stomach

    # ---- Scenario B: indirect response on unbound plasma (Eq. 3) --------
    phbaseline_b <- exp(lphbaseline_b)
    kin_b <- exp(lkin_b)
    ic50_b <- exp(lic50_b)
    hill_b <- exp(lhill_b)
    poh0_b <- 14 - phbaseline_b
    kout_b <- kin_b / poh0_b
    d/dt(pOH_b) <- kin_b *
      (1 - imax_b * Cc_unbound^hill_b / (ic50_b^hill_b + Cc_unbound^hill_b)) -
      kout_b * pOH_b
    pOH_b(0) <- poh0_b
    ph_b <- 14 - pOH_b

    # ---- Scenario C: indirect response on unbound stomach (Eq. 3) -------
    phbaseline_c <- exp(lphbaseline_c)
    kin_c <- exp(lkin_c)
    ic50_c <- exp(lic50_c)
    hill_c <- exp(lhill_c)
    poh0_c <- 14 - phbaseline_c
    kout_c <- kin_c / poh0_c
    d/dt(pOH_c) <- kin_c *
      (1 - imax_c * c_stomach_unbound^hill_c / (ic50_c^hill_c + c_stomach_unbound^hill_c)) -
      kout_c * pOH_c
    pOH_c(0) <- poh0_c
    ph_c <- 14 - pOH_c

    # ---- Scenario D: direct sigmoid Emax on unbound stomach (Eq. 4) -----
    # Canonical gastric_ph output (the paper's best-fitting scenario).
    phbaseline_d <- exp(lphbaseline_d)
    emax_d <- exp(lemax_d)
    hill_d <- exp(lhill_d)
    ec50_d <- exp(lec50_d)
    gastric_ph <- emax_d * c_stomach_unbound^hill_d /
      (ec50_d^hill_d + c_stomach_unbound^hill_d) + phbaseline_d

    Cc ~ prop(propSd)
  })
}
