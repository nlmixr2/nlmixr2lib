Kim_2007_naphthalene_pbpk <- function() {
  description <- paste(
    "PBTK (physiologically based toxicokinetic; dermal + inhalation",
    "exposure). Human naphthalene model used by Kim et al. 2007 to",
    "partition the end-exhaled breath concentration of naphthalene (a",
    "surrogate for JP-8 jet-fuel exposure) between the dermal and",
    "inhalation routes in U.S. Air Force fuel-cell maintenance workers.",
    "Five perfusion-limited compartments represent the stratum corneum,",
    "viable epidermis, a single blood pool (arterial + venous combined),",
    "fat, and all other tissues. Inhalation enters the blood as pulmonary",
    "uptake QP * CPBZ from a constant breathing-zone air concentration;",
    "dermal exposure enters the stratum corneum as a constant input rate",
    "Kuptake * DERMDOSE during the exposure window and diffuses to the",
    "viable epidermis by Fick's first law. Elimination is by exhalation",
    "(pulmonary clearance QP / Pb:a) and first-order hepatic metabolism",
    "(extraction ratio EL from the intrinsic clearance Vmax/Km and liver",
    "blood flow). Exposure is a square-wave forcing function set by the",
    "conc_air, dermdose, exp_start and exp_dur parameters (overridden per",
    "scenario via rxSolve(params=)), not a dose record. Deterministic",
    "typical-value model: the partition and permeability parameters are",
    "the means of the 10 dermally exposed volunteers (Table 2) and the",
    "physiology is literature-based (Table 1); the paper reports no",
    "between-subject model and no residual error. Outputs are the blood",
    "concentration (Cc, ng/mL), the end-exhaled breath concentration",
    "(Cexhaled, ug/m3), tissue concentrations and cumulative inhaled /",
    "exhaled / metabolised amounts.",
    sep = " "
  )
  reference <- paste(
    "Kim D, Andersen ME, Nylander-French LA. (2007). Logistic regression",
    "and PBTK modeling of naphthalene: PBTK modeling demonstrates",
    "contribution of dermal and inhalation exposure components to",
    "end-exhaled breath concentrations of naphthalene. Environ Health",
    "Perspect 115(6):894-901. doi:10.1289/ehp.9778. PMCID: PMC1892111.",
    "Model structure: Figure 1 and Equations 1-5; parameters: Table 1",
    "(physiology, measured Pb:a) and Table 2 (optimized skin permeability",
    "and fat/other partition coefficients, 10-volunteer means). The",
    "dermatotoxicokinetic skin submodel is adapted from Kim et al. 2006b.",
    sep = " "
  )
  vignette <- "Kim_2007_naphthalene_pbpk"

  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ng/mL",
    amount = "ug",
    weight = "kg"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Table 1 reference subject is 61 kg (the 10 dermally exposed",
        "volunteers; height 174 cm). Blood volume scales as",
        "0.072447 * WT^1.007 (Davies and Morris 1993); cardiac output and",
        "pulmonary ventilation as 15 * WT^0.75 (Brown et al. 1997); body",
        "surface area as 71.84 * WT^0.45 * HT^0.725; fat volume as a fixed",
        "fraction (5.5/61) of body weight; the other-tissue volume closes",
        "the mass balance. The three Air Force personnel of Table 3 are",
        "81, 109 and 73 kg.",
        sep = " "
      ),
      source_name = "BW"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      notes = paste(
        "Table 1 reference height 174 cm; enters the body-surface-area",
        "(and hence skin-blood-flow) scaling only. Table 3 Air Force",
        "personnel are 175, 188 and 168 cm.",
        sep = " "
      ),
      source_name = "HT"
    )
  )

  compartmentData <- list(
    a_sc = list(
      analyte = "naphthalene",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_ve = list(
      analyte = "naphthalene",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_blood = list(
      analyte = "naphthalene",
      units = "ug",
      specimen = "whole blood",
      verified = TRUE
    ),
    a_fat = list(
      analyte = "naphthalene",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_other = list(
      analyte = "naphthalene",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_inhaled = list(
      analyte = "naphthalene",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_exhaled = list(
      analyte = "naphthalene",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_metab = list(
      analyte = "naphthalene",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  # Stratum corneum, viable epidermis, the combined blood pool, fat, the
  # lumped other-tissue compartment and the cumulative inhaled / exhaled /
  # metabolised integrators are all paper-mechanistic PBTK states; none is a
  # canonical PK compartment (same mechanism as McNally_2011_mxylene_pbpk).
  paper_specific_compartments <- c(
    "a_sc",
    "a_ve",
    "a_blood",
    "a_fat",
    "a_other",
    "a_inhaled",
    "a_exhaled",
    "a_metab"
  )
  paper_specific_parameters <- c(
    "area_exp",
    "conc_air",
    "dermdose",
    "exp_dur",
    "exp_start",
    "kuptake",
    "perm_ve",
    "surfa_coef",
    "td_ve",
    "thickness_stratum_corneum"
  )

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 2L,
    age_range = "adult (young-adult volunteers; the dermal study subject no. 1 example was 23-24 years)",
    weight_range = "61 kg mean dermal-study reference (Air Force personnel 52-116 kg)",
    weight_median = "61 kg (dermal study); 77 kg (Air Force breath-prediction cohort)",
    sex_female_pct = 50,
    disease_state = "healthy occupationally exposed adults (U.S. Air Force fuel-cell maintenance / JP-8 exposure)",
    dose_range = paste(
      "Controlled 0.5 h dermal JP-8 exposure to a 20 cm2 volar-forearm",
      "patch (parameter-optimization study, 10 volunteers); field",
      "breathing-zone air concentrations of naphthalene with a median of",
      "2.4 ug/m3 over a median 237 min work shift (53 Air Force personnel",
      "for the breath prediction).",
      sep = " "
    ),
    regions = "United States (six U.S. Air Force bases; University of North Carolina dermal study)",
    notes = paste(
      "Forward toxicokinetic PBTK simulation, not a population fit. The",
      "skin permeability (Kps, Kpv), the dermal input-rate constant",
      "(Kuptake) and the fat:blood and other-tissue:blood partition",
      "coefficients (Pf:b, Po:b) were optimized per volunteer by",
      "Nelder-Mead against each subject's blood time course (Table 2); the",
      "packaged values are the 10-volunteer means. All physiology (cardiac",
      "output, ventilation, blood flows, tissue volumes) is literature",
      "reference (Brown et al. 1997; Davies and Morris 1993). The",
      "blood:air partition coefficient Pb:a = 10.3 was measured by vial",
      "equilibration; Vmax/Km was taken from Willems et al. 2001.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Every value is a literature reference constant or a Table 1 / Table 2
    # point value, so every parameter is fixed(); naphthalene disposition
    # here is a forward deterministic simulation, not a mixed-effects fit.
    # =====================================================================

    # --- Physiological scaling constants (Table 1; Brown et al. 1997; ----
    #     Davies and Morris 1993). Reference subject BW = 61 kg, HT = 174 cm.
    v_blood_coef <- fixed(0.072447)
    label("Blood-volume coefficient; Vb = v_blood_coef * WT^cov_bw_blood (L/kg^1.007)") # Table 1 footnote a, 'VB = (72.447/1000) * BW^1.007' (Davies and Morris 1993)
    cov_bw_blood <- fixed(1.007)
    label("Allometric exponent for blood volume on body weight (unitless)") # Table 1 footnote a exponent
    qc_coef <- fixed(15)
    label("Cardiac-output / ventilation coefficient; Q = qc_coef * WT^0.75 (L/h/kg^0.75)") # Table 1, QP and QC = 15 'L/hr/BW0.75' (Brown et al. 1997)
    cov_bw_flow <- fixed(0.75)
    label("Allometric exponent for cardiac output and ventilation (unitless)") # Table 1, QP/QC unit 'L/hr/BW0.75'
    fq_fat <- fixed(0.05)
    label("Fraction of cardiac output to fat (unitless)") # Table 1, QF = QFC * QC = 16.4 L/h at QC=327 L/h (Brown et al. 1997)
    fq_liver <- fixed(0.23)
    label("Fraction of cardiac output to liver (unitless)") # Table 1, QL = QLC * QC = 75.3 L/h at QC=327 L/h (Brown et al. 1997)
    fq_skin <- fixed(0.05)
    label("Whole-body skin fraction of cardiac output; QE = fq_skin * QC * Aexp/SURFA (unitless)") # Table 1 footnote d, QE = QEC * (Aexp/SURFA) = 1.7e-2 L/h (Brown et al. 1997)
    fvol_fat <- fixed(0.0902)
    label("Fat volume as a fraction of body weight (unitless)") # Table 1, VF = 5.5 L / BW 61 kg; printed ln(BMI) formula not reconstructable, see vignette Errata
    surfa_coef <- fixed(71.84)
    label("Body-surface-area coefficient; SURFA = surfa_coef * WT^0.45 * HT^0.725 (cm^2/kg^0.45/cm^0.725)") # Table 1 footnote g, '(BW^0.45)*(HT^0.725)*71.84' = 19238 cm2
    cov_bw_surfa <- fixed(0.45)
    label("Body-weight exponent in the body-surface-area formula (unitless)") # Table 1 footnote g exponent as printed
    cov_ht_surfa <- fixed(0.725)
    label("Height exponent in the body-surface-area formula (unitless)") # Table 1 footnote g exponent
    td_ve <- fixed(950)
    label("Exposed-skin depth below the stratum corneum (viable epidermis + dermis), Td_ve (um)") # derived so v_ve = Aexp*Td_ve = 1.9e-3 L at the 20 cm2 reference patch (Table 1 Vve; footnote b 'exposed skin minus SC'); see vignette Errata

    # --- Skin geometry (tape-strip dimensions; McCarley and Bunge 2001) --
    area_exp <- fixed(20)
    label("Exposed skin surface area, Aexp (cm^2)") # Table 1, Aexp = 20 cm2 (tape-strip dimensions)
    thickness_stratum_corneum <- fixed(10)
    label("Stratum-corneum thickness, Td (um)") # Table 1, Td = 10 um (McCarley and Bunge 2001)

    # --- Partition coefficients (Table 1; Table 2 means) ------------------
    pc_blood_air <- fixed(10.3)
    label("Blood:air partition coefficient, Pb:a (unitless)") # Table 1, measured by vial equilibration (Eq. 6); Pb:a = 10.3
    pc_stratum_corneum_viable_epidermis <- fixed(1.8)
    label("Stratum-corneum:viable-epidermis partition coefficient, Psc:ve (unitless)") # Table 1, Psc:ve = 1.8 (McCarley and Bunge 2001)
    pc_viable_epidermis <- fixed(2.8)
    label("Viable-epidermis:blood partition coefficient, Pve:b (unitless)") # Table 1, Pve:b = 2.8 (McCarley and Bunge 2001)
    pc_fat <- fixed(25.6)
    label("Fat:blood partition coefficient, Pf:b (unitless)") # Table 2 10-volunteer mean, Pf:b = 25.6 (estimated)
    pc_other <- fixed(5.2)
    label("Other-tissue:blood partition coefficient, Po:b (unitless)") # Table 2 10-volunteer mean, Po:b = 5.2 (estimated)

    # --- Skin permeability and dermal input (Table 2 means) --------------
    perm_ve <- fixed(3.0e-3)
    label("Permeability coefficient of the viable epidermis, Kpv (cm/h)") # Table 2 10-volunteer mean, Kpv = 3.0e-3 cm/h (estimated)
    kuptake <- fixed(0.0313)
    label("Dermal input-rate constant, Kuptake (1/h)") # Table 2 10-volunteer mean, Kuptake = 31.3e-3 /h (estimated); text '0.031 +/- 0.056 /h'

    # --- Hepatic metabolism (Willems et al. 2001) ------------------------
    clint_liver <- fixed(698)
    label("Hepatic intrinsic clearance, Vmax/Km (L/h)") # Table 1, Vmax/Km ratio = 698 L/h (Willems et al. 2001); Eq. 4-5

    # --- Exposure forcing function (override per scenario) ----------------
    # Defaults reproduce the 53-personnel breath-prediction median: a
    # 2.4 ug/m3 breathing-zone air concentration held for a 237 min shift,
    # no dermal contact.
    conc_air <- fixed(2.4)
    label("Breathing-zone air concentration of naphthalene during exposure, CPBZ (ug/m^3)") # Results, median air concentration 2.4 ug/m3 (53 Air Force personnel)
    dermdose <- fixed(0)
    label("Dermal dose to the skin per unit exposed area, DERMDOSE (ug/cm^2)") # Table 3 gives per-subject DERMDOSE; default 0 = no dermal contact
    exp_start <- fixed(0)
    label("Start time of the exposure window (h)") # exposure begins at t = 0
    exp_dur <- fixed(3.95)
    label("Duration of the exposure window (h)") # Results, median exposure duration 237 min = 3.95 h

    # No IIV and no residual error: deterministic literature PBTK model
    # evaluated with Table 1 physiology and Table 2 mean skin parameters.
  })

  model({
    # -------------------------------------------------------------------
    # 1. Body-size scaling of physiology (Table 1 relationships).
    # -------------------------------------------------------------------
    qc <- qc_coef * WT^cov_bw_flow # cardiac output (L/h); Table 1 QC
    qp <- qc_coef * WT^cov_bw_flow # pulmonary ventilation (L/h); Table 1 QP (= QC)
    surfa <- surfa_coef * WT^cov_bw_surfa * HT^cov_ht_surfa # total body surface area (cm2); Table 1 footnote g

    v_blood <- v_blood_coef * WT^cov_bw_blood # blood volume (L); Table 1 footnote a
    v_sc <- area_exp * thickness_stratum_corneum * 1e-4 * 1e-3 # stratum-corneum volume (L): cm^2 * um * (1e-4 cm/um) * (1e-3 L/cm^3); Table 1 Vsc = Aexp*Td = 2e-5 L
    v_ve <- area_exp * td_ve * 1e-4 * 1e-3 # viable-epidermis volume (L): exposed skin below the SC; Table 1 Vve = 1.9e-3 L at Aexp = 20 cm^2
    v_fat <- fvol_fat * WT # fat volume (L); Table 1 Vf
    v_other <- WT - v_blood - v_sc - v_ve - v_fat # other-tissue volume (L); Table 1 'VO = BW - (VB + VD + VE + VF)'

    q_fat <- fq_fat * qc # blood flow to fat (L/h); Table 1 QF
    q_liver <- fq_liver * qc # blood flow to liver (L/h), for the extraction ratio; Table 1 QL
    q_skin <- fq_skin * qc * (area_exp / surfa) # blood flow to the exposed skin (L/h); Table 1 footnote d QE
    q_other <- qc - q_skin - q_fat # blood flow to other tissue (L/h); Table 1 'QO = QC - (QE + QF)'

    # Hepatic extraction ratio EL and metabolic (blood) clearance QL*EL.
    el <- clint_liver / (clint_liver + q_liver) # Eq. 5
    cl_metab <- q_liver * el # Eq. 4; hepatic clearance from blood (L/h)

    # Skin-permeability volumetric clearance (L/h): Kpv/Psc:ve * Aexp is a
    # cm3/h flow, converted to L/h (1 cm3 = 1e-3 L). Appears in the stratum
    # corneum -> viable epidermis flux of Equations 2 and 3.
    cl_sc_ve <- perm_ve / pc_stratum_corneum_viable_epidermis * area_exp * 1e-3

    # -------------------------------------------------------------------
    # 2. Concentrations (ug/L = ng/mL). cex is the end-exhaled breath
    #    concentration (blood / Pb:a); reported in ug/m3 as cex_ugm3.
    # -------------------------------------------------------------------
    cd <- a_sc / v_sc # stratum-corneum concentration, CD
    ce <- a_ve / v_ve # viable-epidermis concentration, CE
    cb <- a_blood / v_blood # blood concentration, CB
    cf <- a_fat / v_fat # fat concentration
    co <- a_other / v_other # other-tissue concentration
    cex <- cb / pc_blood_air # end-exhaled breath concentration (ug/L air)
    cex_ugm3 <- cex * 1000 # end-exhaled breath concentration (ug/m3)

    # -------------------------------------------------------------------
    # 3. Exposure square wave. Inhalation air (ug/m3) is converted to ug/L
    #    air for the pulmonary-uptake flux QP * CPBZ (Eq. 1). Dermal input
    #    to the stratum corneum is Kuptake * DERMDOSE; with DERMDOSE per
    #    unit area (Table 3, ug/cm2) the mass rate is Kuptake*DERMDOSE*Aexp,
    #    matching Eq. 9's Kps*Aexp*CJP-8 (see vignette Errata).
    # -------------------------------------------------------------------
    exposed <- (time >= exp_start) * (time < exp_start + exp_dur)
    cpbz_L <- conc_air / 1000 * exposed # breathing-zone air concentration (ug/L)
    uptake_inh <- qp * cpbz_L # pulmonary uptake into blood (ug/h); Eq. 1
    input_derm <- kuptake * dermdose * area_exp * exposed # dermal input to SC (ug/h); Eq. 2/9

    # -------------------------------------------------------------------
    # 4. Mass-balance ODEs (amounts, ug). Perfusion-limited tissues
    #    exchange with blood at Q*(CB - Ctissue/Ptissue:blood).
    # -------------------------------------------------------------------
    d/dt(a_sc) <- input_derm - cl_sc_ve * cd # Eq. 2
    d/dt(a_ve) <- cl_sc_ve * cd + q_skin * (cb - ce / pc_viable_epidermis) # Eq. 3
    d/dt(a_blood) <- uptake_inh +
      q_skin * (ce / pc_viable_epidermis - cb) +
      q_fat * (cf / pc_fat - cb) +
      q_other * (co / pc_other - cb) -
      qp / pc_blood_air * cb -
      cl_metab * cb # blood pool: inhalation + tissue return - exhalation - metabolism
    d/dt(a_fat) <- q_fat * (cb - cf / pc_fat) # fat (perfusion-limited)
    d/dt(a_other) <- q_other * (cb - co / pc_other) # other tissue (perfusion-limited)

    # Cumulative integrators for the mass-balance check.
    d/dt(a_inhaled) <- uptake_inh # cumulative inhaled uptake
    d/dt(a_exhaled) <- qp / pc_blood_air * cb # cumulative exhaled
    d/dt(a_metab) <- cl_metab * cb # cumulative metabolised

    # -------------------------------------------------------------------
    # 5. Outputs. Cc is the blood concentration (ng/mL, as measured in the
    #    dermal study); Cexhaled is the end-exhaled breath concentration
    #    (ug/m3, as measured in the field study).
    # -------------------------------------------------------------------
    Cc <- cb
    Cexhaled <- cex_ugm3
    Cfat <- cf
    Cother <- co
    Csc <- cd
    Cve <- ce
  })
}
