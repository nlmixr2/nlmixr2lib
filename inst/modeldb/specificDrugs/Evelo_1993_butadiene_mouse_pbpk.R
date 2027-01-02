Evelo_1993_butadiene_mouse_pbpk <- function() {
  description <- paste(
    "Preclinical (mouse). PBPK (whole-body, flow-limited, closed-chamber",
    "inhalation gas-uptake) toxicokinetic model for 1,3-butadiene in the",
    "mouse, adapted from the Ramsey and Andersen (1984) styrene model. Gas",
    "exchange occurs in the alveoli: an algebraic steady-state lung equation",
    "couples alveolar ventilation to pulmonary blood flow through the blood:air",
    "partition coefficient, so the inhaled (chamber) air concentration enters",
    "as an initial condition / time-constant exposure rather than as a dose",
    "record. The lung is split into a pulmonary (alveolar) and a bronchial",
    "compartment perfused in parallel (the bronchial area receives arterial",
    "blood from the left heart; the alveolar area receives mixed venous blood",
    "for gas exchange), and butadiene distributes over liver, fat, muscle and a",
    "vessel-rich group as flow-limited well-stirred compartments. Saturable",
    "Michaelis-Menten oxidation (butadiene monooxidase, to the reactive",
    "epoxide butadiene monoxide) occurs in the liver and in both lung areas,",
    "all sharing one affinity constant Km; the lung Vmax is split between the",
    "alveolar and bronchial areas in proportion to their relative volumes. A",
    "closed-chamber equation lets the shared air concentration fall as n",
    "animals metabolise the vapour (validation against gas-uptake studies).",
    "Because the small, highly perfused alveolar area sees a strong first-pass",
    "of inhaled butadiene, the ratio of lung to liver metabolite formation",
    "rises as the exposure falls below the saturation level of alveolar",
    "metabolism -- the paper's central finding. Deterministic typical-value",
    "model (no IIV, no residual error): the metabolic parameters were fitted",
    "to a published closed-chamber study and the model validated against",
    "independent literature data, not fitted to individual subjects."
  )
  reference <- paste(
    "Evelo CTA, Oostendorp JGM, ten Berge WF, Borm PJA. (1993).",
    "Physiologically based toxicokinetic modeling of 1,3-butadiene lung",
    "metabolism in mice becomes more important at low doses.",
    "Environ Health Perspect 101(6):496-502. doi:10.1289/ehp.93101496.",
    "PMID 8137778. PMCID PMC1519919. Model structure adapted from Ramsey and",
    "Andersen 1984 (styrene); physiology from Travis 1988 and",
    "Fiserova-Bergerova 1983 with lung subdivision from Greep and Weis 1977;",
    "partition coefficients regressed from Fiserova-Bergerova and Diaz 1986,",
    "Gargas et al. 1989 and Paterson and Mackay 1989 (Table 3); metabolic",
    "parameters optimised to the Kreiling et al. 1986 closed-chamber study",
    "(Tables 2 and 4).",
    sep = " "
  )
  vignette <- "Evelo_1993_butadiene"

  units <- list(
    time = "h",
    dosing = "umol",
    concentration = "umol/L",
    amount = "umol",
    weight = "kg"
  )

  # Parent-butadiene tissue amounts (umol), the chamber air concentration
  # (umol/L), and cumulative metabolite / inhaled / exhaled integrators. None
  # map to the canonical PK compartment set, so declare them.
  compartmentData <- list(
    a_alveolar = list(analyte = "1,3-butadiene", units = "umol", specimen = "tissue", verified = TRUE),
    a_bronchial = list(
      analyte = "1,3-butadiene",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_liver = list(analyte = "1,3-butadiene", units = "umol", specimen = "tissue", verified = TRUE),
    a_fat = list(analyte = "1,3-butadiene", units = "umol", specimen = "tissue", verified = TRUE),
    a_muscle = list(analyte = "1,3-butadiene", units = "umol", specimen = "tissue", verified = TRUE),
    a_vesselrich = list(
      analyte = "1,3-butadiene",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    c_air = list(analyte = "1,3-butadiene", units = "umol/L", specimen = "not applicable", verified = TRUE),
    a_met_alveolar = list(
      analyte = "butadiene monoxide (metabolite)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_met_bronchial = list(
      analyte = "butadiene monoxide (metabolite)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_met_liver = list(
      analyte = "butadiene monoxide (metabolite)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_inhaled = list(analyte = "1,3-butadiene", units = "umol", specimen = "not applicable", verified = TRUE),
    a_exhaled = list(analyte = "1,3-butadiene", units = "umol", specimen = "not applicable", verified = TRUE)
  )

  paper_specific_compartments <- c(
    "a_alveolar",
    "a_bronchial",
    "a_liver",
    "a_fat",
    "a_muscle",
    "a_vesselrich",
    "c_air",
    "a_met_alveolar",
    "a_met_bronchial",
    "a_met_liver",
    "a_inhaled",
    "a_exhaled"
  )
  paper_specific_parameters <- c(
    "cair0_ppm",
    "closed_chamber",
    "n_animals",
    "vmaxbr_perkg",
    "vmaxli_perkg",
    "vmaxpu_perkg"
  )

  population <- list(
    species = "mouse (B6C3F1)",
    n_subjects = 0L,
    n_studies = 0L,
    age_range = "adult (single reference mouse; no age term in the model)",
    weight_range = "0.0275 kg (mean body mass of the Kreiling et al. 1986 closed-chamber mice, Table 2)",
    sex_female_pct = NA_real_,
    race_ethnicity = NA_character_,
    disease_state = "healthy reference animal (inhalation toxicology model)",
    dose_range = paste(
      "Inhalation of 1,3-butadiene vapour. Closed-chamber gas-uptake",
      "simulations started at 4800, 2000, 1000, 500, 200 and 100 ppm (Figure 3,",
      "n = 8 mice, 6.4 L chamber); constant-exposure lung/liver metabolite",
      "analyses at 1, 50, 100, 200, 600 and 1000 ppm (Figures 5, 6).",
      sep = " "
    ),
    regions = "the Netherlands (model developed at the University of Limburg)",
    notes = paste(
      "This is a forward toxicokinetic PBPK simulation, not a fit, so",
      "n_subjects = 0. Physiological values (alveolar ventilation, blood flows,",
      "organ volumes) are the reference-mouse values of Table 2 (Travis 1988;",
      "Fiserova-Bergerova 1983; lung subdivision Greep and Weis 1977); partition",
      "coefficients are Table 3 (regressed from Fiserova-Bergerova and Diaz",
      "1986, Gargas et al. 1989, Paterson and Mackay 1989); metabolic Vmax and",
      "Km are Table 4, fitted to the Kreiling et al. 1986 closed-chamber study",
      "and validated against Dahl et al. 1990. The companion rat",
      "parameterisation is shipped as Evelo_1993_butadiene_rat_pbpk. The paper's",
      "rat- and human-metabolism species comparison (Figures 7, 8) reuses the",
      "mouse physiology with only the lung/liver Vmax split and total Vmax",
      "changed; those are parameter overrides on this model, not separate files.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Deterministic recoded-literature PBPK model: every value is a fixed
    # physiological, partition or metabolic constant. Nothing was estimated
    # from individual data in this paper (the metabolic parameters were
    # optimised to a single published closed-chamber uptake curve).
    #
    # The physiological values of Table 2 are reported for the reference
    # 0.0275 kg mouse (already allometrically adjusted to that weight), so
    # they are carried as absolute per-animal quantities rather than as
    # body-weight-scaled coefficients. Blood flows and alveolar ventilation
    # are entered in mL/min and organ volumes in mL exactly as printed, and
    # converted to L/h and L in model(). Only the metabolic Vmax values are
    # reported per kg, so they are multiplied by the reference body mass.
    # =====================================================================

    # --- Reference body mass (Table 2) --------------------------------------
    bw <- fixed(0.0275)
    label("Reference body mass (kg)") # Table 2, mouse body mass 0.0275 kg (Kreiling et al. 1986)

    # --- Alveolar ventilation and blood flows, mL/min (Table 2, mouse) ------
    q_alveolar_ventilation <- fixed(24.5)
    label("Alveolar ventilation (mL/min)") # Table 2, 'Alveolar ventilation' 24.5
    q_liver <- fixed(6.14)
    label("Blood flow to liver (mL/min)") # Table 2, 'Liver' blood flow 6.14
    q_fat <- fixed(2.34)
    label("Blood flow to fat (mL/min)") # Table 2, 'Fat' blood flow 2.34
    q_muscle <- fixed(3.81)
    label("Blood flow to muscle (mL/min)") # Table 2, 'Muscle' blood flow 3.81
    q_vessel_rich_group <- fixed(10.75)
    label("Blood flow to vessel-rich group (mL/min)") # Table 2, 'Vessel-rich tissue' blood flow 10.75
    q_bronchial <- fixed(1.79)
    label("Blood flow to bronchial lung area (mL/min)") # Table 2, 'Bronchial lung area' blood flow 1.79
    # Alveolar lung-area flow (23.04) and cardiac output (24.83) are 'Calculated
    # from the above' in Table 2 as the sum of the body flows and of all flows,
    # and are recomputed in model() so they stay consistent with the inputs.

    # --- Organ volumes, mL (Table 2, mouse) ---------------------------------
    v_liver_ml <- fixed(1.65)
    label("Liver volume (mL)") # Table 2, 'Liver' volume 1.65
    v_fat_ml <- fixed(2.94)
    label("Fat volume (mL)") # Table 2, 'Fat' volume 2.94
    v_muscle_ml <- fixed(19.09)
    label("Muscle volume (mL)") # Table 2, 'Muscle' volume 19.09
    v_rapidly_perfused_ml <- fixed(1.17)
    label("Vessel-rich group volume (mL)") # Table 2, 'Vessel-rich tissue' volume 1.17
    v_bronchial <- fixed(0.2)
    label("Bronchial lung-area volume (mL)") # Table 2, 'Bronchial lung area' volume 0.2
    v_alveolar <- fixed(0.18)
    label("Alveolar (pulmonary) lung-area volume (mL)") # Table 2, 'Alveolar lung area' volume 0.18

    # --- Partition coefficients, unitless (Table 3; for both species) -------
    # The blood:air coefficient is the 'mean value used' of the two reported
    # regression estimates 1.184 and 0.603; both are carried so the mean is
    # traceable, and averaged in model().
    pc_blood_air_a <- fixed(1.184)
    label("Blood:air partition coefficient, estimate 1 (unitless)") # Table 3, 'Blood/air' 1.184 (mean value used)
    pc_blood_air_b <- fixed(0.603)
    label("Blood:air partition coefficient, estimate 2 (unitless)") # Table 3, 'Blood/air' 0.603 (mean value used)
    pc_fat <- fixed(32.362)
    label("Fat:blood partition coefficient (unitless)") # Table 3, 'Fat-blood' 32.362
    pc_liver <- fixed(2.675)
    label("Liver:blood partition coefficient (unitless)") # Table 3, 'Liver-blood' 2.675
    pc_muscle <- fixed(1.871)
    label("Muscle:blood partition coefficient (unitless)") # Table 3, 'Muscle-blood' 1.871
    pc_lung <- fixed(1.272)
    label("Lung:blood partition coefficient, both lung areas (unitless)") # Table 3, 'Lung-blood' 1.272
    pc_rapidly_perfused <- fixed(2.02)
    label("Vessel-rich:blood partition coefficient (unitless)") # Table 3, 'Vessel rich-blood' 2.02 (mean of kidney- and brain-blood)

    # --- Metabolic parameters, mouse (Table 4) ------------------------------
    # Vmax reported per kg body weight (the printed unit 'pmol/hr/kg' is a
    # typographic slip for umol/hr/kg: the values match the umol/hr/kg
    # butadiene Vmax reported for rats by Bolt et al. and Laib et al. in the
    # same paper; see vignette Errata). Multiplied by bw in model().
    vmaxli_perkg <- fixed(318)
    label("Liver oxidation Vmax (umol/h/kg)") # Table 4, mouse 'Vmaxli' 318
    vmaxbr_perkg <- fixed(77)
    label("Bronchial-area oxidation Vmax (umol/h/kg)") # Table 4, mouse 'Vmaxbr' 77
    vmaxpu_perkg <- fixed(70)
    label("Alveolar-area oxidation Vmax (umol/h/kg)") # Table 4, mouse 'Vmaxpu' 70
    km <- fixed(8)
    label("Michaelis constant for butadiene oxidation, all sites (umol/L)") # Table 4, mouse 'Km' 8 uM

    # --- Exposure / chamber settings (override per scenario via params=) -----
    cair0_ppm <- fixed(1000)
    label("Initial chamber / exposure air concentration (ppm)") # Figure 3 closed-chamber start concentrations
    n_animals <- fixed(8)
    label("Number of animals sharing the closed chamber (count)") # Figure 3, n = 8 mice (Kreiling et al. 1986)
    v_chamber_l <- fixed(6.4)
    label("Closed-chamber volume (L)") # Figure 3, chamber volume 6.4 L
    closed_chamber <- fixed(1)
    label("Closed-chamber flag: 1 = air decays (Eq 12); 0 = constant exposure (unitless)") # Methods Eq 12 vs constant-exposure runs (Figures 5-8)
    molar_vol <- fixed(24.45)
    label("Ideal-gas molar volume for ppm<->umol/L conversion (L/mol)") # standard constant (25 C, 1 atm); not a fitted parameter, see Errata
  })

  model({
    # -------------------------------------------------------------------
    # 1. Unit conversions and 'calculated from the above' flows (Table 2).
    #    mL/min -> L/h is x0.06; mL -> L is x0.001. Alveolar-area flow qpu
    #    is the sum of the body flows and cardiac output qtot = qpu + qbr
    #    (Eq 7), exactly as Table 2 derives them.
    # -------------------------------------------------------------------
    qalv <- q_alveolar_ventilation * 0.06
    qli <- q_liver * 0.06
    qf <- q_fat * 0.06
    qm <- q_muscle * 0.06
    qvr <- q_vessel_rich_group * 0.06
    qbr <- q_bronchial * 0.06
    qpu <- qli + qf + qm + qvr
    q_total <- qpu + qbr

    vli <- v_liver_ml * 0.001
    vf <- v_fat_ml * 0.001
    vm <- v_muscle_ml * 0.001
    vvr <- v_rapidly_perfused_ml * 0.001
    vbr <- v_bronchial * 0.001
    vpu <- v_alveolar * 0.001

    pbl_air <- (pc_blood_air_a + pc_blood_air_b) / 2

    vmax_li <- vmaxli_perkg * bw
    vmax_br <- vmaxbr_perkg * bw
    vmax_pu <- vmaxpu_perkg * bw

    # -------------------------------------------------------------------
    # 2. Venous-effluent concentrations (Eq 10, well-stirred): Cv,x = Cx/Px
    #    with Cx = Ax/Vx. The two lung areas share the lung:blood coefficient.
    # -------------------------------------------------------------------
    cv_li <- a_liver / (vli * pc_liver)
    cv_f <- a_fat / (vf * pc_fat)
    cv_m <- a_muscle / (vm * pc_muscle)
    cv_vr <- a_vesselrich / (vvr * pc_rapidly_perfused)
    cv_pu <- a_alveolar / (vpu * pc_lung)
    cv_br <- a_bronchial / (vbr * pc_lung)

    # -------------------------------------------------------------------
    # 3. Mixed venous blood returning to the lung (Eq 11), the algebraic
    #    gas-exchange intermediate pulmonary concentration (Eq 3), the
    #    exhaled-air concentration (Eq 2) and the arterial mixture of the
    #    post-gas-exchange and bronchial outflows (Eq 6).
    # -------------------------------------------------------------------
    cv_total <- (qli * cv_li + qf * cv_f + qvr * cv_vr + qm * cv_m) / qpu
    cvi_pu <- (qalv * c_air + qpu * cv_total) / (qalv / pbl_air + qpu)
    cexh <- cvi_pu / pbl_air
    cart <- (qpu * cv_pu + qbr * cv_br) / q_total

    # Saturable Michaelis-Menten oxidation (umol/h) in the three metabolic
    # sites, all sharing Km (Eqs 4, 5, 8 metabolic terms).
    rmet_pu <- vmax_pu * cv_pu / (km + cv_pu)
    rmet_br <- vmax_br * cv_br / (km + cv_br)
    rmet_li <- vmax_li * cv_li / (km + cv_li)

    # -------------------------------------------------------------------
    # 4. Butadiene mass balance (amounts, umol). Alveolar area is perfused
    #    by qpu with inflow cvi_pu (Eq 4); bronchial area and liver are
    #    perfused by arterial blood (Eqs 5, 8); fat/muscle/vessel-rich are
    #    non-metabolising flow-limited compartments (Eq 9).
    # -------------------------------------------------------------------
    d/dt(a_alveolar) <- qpu * (cvi_pu - cv_pu) - rmet_pu
    d/dt(a_bronchial) <- qbr * (cart - cv_br) - rmet_br
    d/dt(a_liver) <- qli * (cart - cv_li) - rmet_li
    d/dt(a_fat) <- qf * (cart - cv_f)
    d/dt(a_muscle) <- qm * (cart - cv_m)
    d/dt(a_vesselrich) <- qvr * (cart - cv_vr)

    # -------------------------------------------------------------------
    # 5. Shared chamber air (Eq 12). With closed_chamber = 1 the air falls as
    #    n animals exhale metabolised-poor air; with closed_chamber = 0 the
    #    derivative is zero so c_air holds at its initial value (a constant
    #    exposure, as used for the lung/liver metabolite analyses). c_air is a
    #    concentration (umol/L); its initial value is the ppm exposure / molar
    #    volume.
    # -------------------------------------------------------------------
    d/dt(c_air) <- closed_chamber * n_animals * qalv / v_chamber_l * (cexh - c_air)
    c_air(0) <- cair0_ppm / molar_vol

    # -------------------------------------------------------------------
    # 6. Cumulative metabolite formation (umol) per site, and cumulative
    #    inhaled / exhaled butadiene for the whole-body extraction ratio.
    # -------------------------------------------------------------------
    d/dt(a_met_alveolar) <- rmet_pu
    d/dt(a_met_bronchial) <- rmet_br
    d/dt(a_met_liver) <- rmet_li
    d/dt(a_inhaled) <- qalv * c_air
    d/dt(a_exhaled) <- qalv * cexh

    # -------------------------------------------------------------------
    # 7. Outputs. Cc is the mixed venous blood concentration; Cair_ppm is the
    #    chamber concentration in ppm (the Figure 3 / 4 observable). The lung
    #    and liver tissue concentrations drive the paper's first-pass argument
    #    (alveolar tissue is several-fold above liver at low exposure).
    # -------------------------------------------------------------------
    Cc <- cv_total
    Cair_ppm <- c_air * molar_vol
    Cexhaled_ppm <- cexh * molar_vol
    Cart <- cart
    Calveolar_tissue <- a_alveolar / vpu
    Cliver_tissue <- a_liver / vli
  })
}
