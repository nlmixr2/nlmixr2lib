Evelo_1993_butadiene_rat_pbpk <- function() {
  description <- paste(
    "Preclinical (rat). PBPK (whole-body, flow-limited, closed-chamber",
    "inhalation gas-uptake) toxicokinetic model for 1,3-butadiene in the rat,",
    "the companion species of the Evelo et al. 1993 mouse model and adapted",
    "from the Ramsey and Andersen (1984) styrene model. Gas exchange occurs in",
    "the alveoli: an algebraic steady-state lung equation couples alveolar",
    "ventilation to pulmonary blood flow through the blood:air partition",
    "coefficient, so the inhaled (chamber) air concentration enters as an",
    "initial condition / time-constant exposure rather than as a dose record.",
    "The lung is split into a pulmonary (alveolar) and a bronchial compartment",
    "perfused in parallel (the bronchial area receives arterial blood from the",
    "left heart; the alveolar area receives mixed venous blood for gas",
    "exchange), and butadiene distributes over liver, fat, muscle and a",
    "vessel-rich group as flow-limited well-stirred compartments. Saturable",
    "Michaelis-Menten oxidation (butadiene monooxidase) occurs in the liver and",
    "in both lung areas, all sharing one affinity constant Km; the lung Vmax is",
    "split between the alveolar and bronchial areas in proportion to their",
    "relative volumes. A closed-chamber equation lets the shared air",
    "concentration fall as n animals metabolise the vapour. Unlike the mouse,",
    "hepatic metabolism exceeds lung metabolism at every exposure (lung/liver",
    "metabolite ratio < 1 throughout), so the low-dose shift toward lung",
    "metabolism does not make the lung the dominant metabolic organ in the rat.",
    "Deterministic typical-value model (no IIV, no residual error): the",
    "metabolic parameters were fitted to a published closed-chamber study and",
    "validated against independent literature data, not fitted to individuals."
  )
  reference <- paste(
    "Evelo CTA, Oostendorp JGM, ten Berge WF, Borm PJA. (1993).",
    "Physiologically based toxicokinetic modeling of 1,3-butadiene lung",
    "metabolism in mice becomes more important at low doses.",
    "Environ Health Perspect 101(6):496-502. doi:10.1289/ehp.93101496.",
    "PMID 8137778. PMCID PMC1519919. Model structure adapted from Ramsey and",
    "Andersen 1984 (styrene); rat physiology from Travis 1988 and",
    "Fiserova-Bergerova 1983 with lung subdivision from Greep and Weis 1977",
    "(Table 2); partition coefficients (shared with the mouse) regressed from",
    "Fiserova-Bergerova and Diaz 1986, Gargas et al. 1989 and Paterson and",
    "Mackay 1989 (Table 3); rat metabolic parameters optimised to the Bolt et",
    "al. 1984 closed-chamber study and validated against Dahl et al. 1990",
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
    species = "rat (Sprague-Dawley)",
    n_subjects = 0L,
    n_studies = 0L,
    age_range = "adult (single reference rat; no age term in the model)",
    weight_range = "0.215 kg (mean body mass of the Bolt et al. 1984 closed-chamber rats, Table 2)",
    sex_female_pct = 0,
    race_ethnicity = NA_character_,
    disease_state = "healthy reference animal (inhalation toxicology model)",
    dose_range = paste(
      "Inhalation of 1,3-butadiene vapour. Closed-chamber gas-uptake",
      "simulations started at 4500, 2500, 1200, 450, 200 and 100 ppm (Figure 4,",
      "n = 2 male Sprague-Dawley rats, 6.4 L chamber).",
      sep = " "
    ),
    regions = "the Netherlands (model developed at the University of Limburg)",
    notes = paste(
      "This is a forward toxicokinetic PBPK simulation, not a fit, so",
      "n_subjects = 0. Physiological values are the reference-rat values of",
      "Table 2 (Travis 1988; Fiserova-Bergerova 1983; lung subdivision Greep and",
      "Weis 1977); partition coefficients are the shared Table 3 values; rat",
      "metabolic Vmax and Km are Table 4, with the whole-body Vmax best fit to",
      "the Bolt et al. 1984 closed-chamber study (the paper notes the Bolt rat",
      "weight was reported only as a 150-280 g range, so a rigid parameter test",
      "was not possible). The companion mouse parameterisation is shipped as",
      "Evelo_1993_butadiene_mouse_pbpk.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Deterministic recoded-literature PBPK model: every value is a fixed
    # physiological, partition or metabolic constant (see the mouse file for
    # the full rationale). Table 2 physiology is the reference 0.215 kg rat,
    # entered in mL/min (flows) and mL (volumes) as printed; metabolic Vmax is
    # reported per kg and multiplied by bw in model().
    # =====================================================================

    # --- Reference body mass (Table 2) --------------------------------------
    bw <- fixed(0.215)
    label("Reference body mass (kg)") # Table 2, rat body mass 0.215 kg (Bolt et al. 1984)

    # --- Alveolar ventilation and blood flows, mL/min (Table 2, rat) --------
    q_alveolar_ventilation <- fixed(118.7)
    label("Alveolar ventilation (mL/min)") # Table 2, 'Alveolar ventilation' 118.7
    q_liver <- fixed(19.17)
    label("Blood flow to liver (mL/min)") # Table 2, 'Liver' blood flow 19.17
    q_fat <- fixed(6.52)
    label("Blood flow to fat (mL/min)") # Table 2, 'Fat' blood flow 6.52
    q_muscle <- fixed(11.13)
    label("Blood flow to muscle (mL/min)") # Table 2, 'Muscle' blood flow 11.13
    q_vessel_rich_group <- fixed(33.60)
    label("Blood flow to vessel-rich group (mL/min)") # Table 2, 'Vessel-rich tissue' blood flow 33.60
    q_bronchial <- fixed(5.514)
    label("Blood flow to bronchial lung area (mL/min)") # Table 2, 'Bronchial lung area' blood flow 5.514
    # Alveolar lung-area flow (70.42) and cardiac output (75.93) are 'Calculated
    # from the above' in Table 2 and recomputed in model().

    # --- Organ volumes, mL (Table 2, rat) -----------------------------------
    v_liver_ml <- fixed(8.63)
    label("Liver volume (mL)") # Table 2, 'Liver' volume 8.63
    v_fat_ml <- fixed(14.0)
    label("Fat volume (mL)") # Table 2, 'Fat' volume 14.0
    v_muscle_ml <- fixed(162.7)
    label("Muscle volume (mL)") # Table 2, 'Muscle' volume 162.7
    v_rapidly_perfused_ml <- fixed(9.49)
    label("Vessel-rich group volume (mL)") # Table 2, 'Vessel-rich tissue' volume 9.49
    v_bronchial <- fixed(1.29)
    label("Bronchial lung-area volume (mL)") # Table 2, 'Bronchial lung area' volume 1.29
    v_alveolar <- fixed(1.63)
    label("Alveolar (pulmonary) lung-area volume (mL)") # Table 2, 'Alveolar lung area' volume 1.63

    # --- Partition coefficients, unitless (Table 3; for both species) -------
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

    # --- Metabolic parameters, rat (Table 4) --------------------------------
    # Vmax per kg; printed 'pmol/hr/kg' is a slip for umol/hr/kg (matches the
    # 200-230 umol/hr/kg rat Vmax that Bolt et al. and Laib et al. report in the
    # same paper). Multiplied by bw in model().
    vmaxli_perkg <- fixed(171)
    label("Liver oxidation Vmax (umol/h/kg)") # Table 4, rat 'Vmaxli' 171
    vmaxbr_perkg <- fixed(13)
    label("Bronchial-area oxidation Vmax (umol/h/kg)") # Table 4, rat 'Vmaxbr' 13
    vmaxpu_perkg <- fixed(16)
    label("Alveolar-area oxidation Vmax (umol/h/kg)") # Table 4, rat 'Vmaxpu' 16
    km <- fixed(5)
    label("Michaelis constant for butadiene oxidation, all sites (umol/L)") # Table 4, rat 'Km' 5 uM

    # --- Exposure / chamber settings (override per scenario via params=) -----
    cair0_ppm <- fixed(1000)
    label("Initial chamber / exposure air concentration (ppm)") # Figure 4 closed-chamber start concentrations
    n_animals <- fixed(2)
    label("Number of animals sharing the closed chamber (count)") # Figure 4, n = 2 rats (Bolt et al. 1984)
    v_chamber_l <- fixed(6.4)
    label("Closed-chamber volume (L)") # Figure 4, chamber volume 6.4 L
    closed_chamber <- fixed(1)
    label("Closed-chamber flag: 1 = air decays (Eq 12); 0 = constant exposure (unitless)") # Methods Eq 12 vs constant-exposure runs
    molar_vol <- fixed(24.45)
    label("Ideal-gas molar volume for ppm<->umol/L conversion (L/mol)") # standard constant (25 C, 1 atm); not a fitted parameter, see Errata
  })

  model({
    # -------------------------------------------------------------------
    # 1. Unit conversions and 'calculated from the above' flows (Table 2).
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
    # 2. Venous-effluent concentrations (Eq 10, well-stirred).
    # -------------------------------------------------------------------
    cv_li <- a_liver / (vli * pc_liver)
    cv_f <- a_fat / (vf * pc_fat)
    cv_m <- a_muscle / (vm * pc_muscle)
    cv_vr <- a_vesselrich / (vvr * pc_rapidly_perfused)
    cv_pu <- a_alveolar / (vpu * pc_lung)
    cv_br <- a_bronchial / (vbr * pc_lung)

    # -------------------------------------------------------------------
    # 3. Mixed venous (Eq 11), gas-exchange intermediate (Eq 3), exhaled
    #    (Eq 2) and arterial (Eq 6) concentrations.
    # -------------------------------------------------------------------
    cv_total <- (qli * cv_li + qf * cv_f + qvr * cv_vr + qm * cv_m) / qpu
    cvi_pu <- (qalv * c_air + qpu * cv_total) / (qalv / pbl_air + qpu)
    cexh <- cvi_pu / pbl_air
    cart <- (qpu * cv_pu + qbr * cv_br) / q_total

    rmet_pu <- vmax_pu * cv_pu / (km + cv_pu)
    rmet_br <- vmax_br * cv_br / (km + cv_br)
    rmet_li <- vmax_li * cv_li / (km + cv_li)

    # -------------------------------------------------------------------
    # 4. Butadiene mass balance (amounts, umol) (Eqs 4, 5, 8, 9).
    # -------------------------------------------------------------------
    d/dt(a_alveolar) <- qpu * (cvi_pu - cv_pu) - rmet_pu
    d/dt(a_bronchial) <- qbr * (cart - cv_br) - rmet_br
    d/dt(a_liver) <- qli * (cart - cv_li) - rmet_li
    d/dt(a_fat) <- qf * (cart - cv_f)
    d/dt(a_muscle) <- qm * (cart - cv_m)
    d/dt(a_vesselrich) <- qvr * (cart - cv_vr)

    # -------------------------------------------------------------------
    # 5. Shared chamber air (Eq 12); closed_chamber = 0 holds c_air constant.
    # -------------------------------------------------------------------
    d/dt(c_air) <- closed_chamber * n_animals * qalv / v_chamber_l * (cexh - c_air)
    c_air(0) <- cair0_ppm / molar_vol

    # -------------------------------------------------------------------
    # 6. Cumulative metabolite formation and inhaled / exhaled butadiene.
    # -------------------------------------------------------------------
    d/dt(a_met_alveolar) <- rmet_pu
    d/dt(a_met_bronchial) <- rmet_br
    d/dt(a_met_liver) <- rmet_li
    d/dt(a_inhaled) <- qalv * c_air
    d/dt(a_exhaled) <- qalv * cexh

    # -------------------------------------------------------------------
    # 7. Outputs.
    # -------------------------------------------------------------------
    Cc <- cv_total
    Cair_ppm <- c_air * molar_vol
    Cexhaled_ppm <- cexh * molar_vol
    Cart <- cart
    Calveolar_tissue <- a_alveolar / vpu
    Cliver_tissue <- a_liver / vli
  })
}
