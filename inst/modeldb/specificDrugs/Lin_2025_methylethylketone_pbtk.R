Lin_2025_methylethylketone_pbtk <- function() {
  description <- "PBTK (whole-body, flow-limited, five tissue compartments) for dermal and inhalation exposure to the volatile organic compound methyl ethyl ketone (CAS 78-93-3, log Kow 0.29) from feminine hygiene products, from Lin et al. 2025 (Environ Health Perspect). Blood, adipose, liver (saturable Michaelis-Menten metabolism), kidney (perfusion plus renal excretion) and a lumped rest-of-body are flow-limited well-mixed compartments; the lung is handled as an algebraic blood:air exchange so inhalation enters as an air concentration rather than as a dose record. Five first-order product-reservoir depots (menstrual pad, tampon with 10-fold vaginal-mucosal permeability, feminine wash, wipe and moisturizer) release chemical across the skin at a rate Kp/l; each product use replaces its depot with a fresh amount. Deterministic typical-value model (no between-subject variability, no residual error) parameterised entirely from literature physicochemical and physiological constants for a 74.9 kg reference US female; the authors validated predicted urinary concentrations against 99 urine samples from 25 US females. Outputs are blood, adipose, liver, kidney and rest-of-body concentrations plus urinary concentration and cumulative metabolised, exhaled, excreted (urine), inhaled and dermally absorbed amounts for mass-balance checking."
  reference <- paste(
    "Lin N, Li Z, Ding N, Park SK, Batterman S, Du W, Dai J, Zhu Y. (2025).",
    "Estimation of Dermal Exposure to Volatile Organic Compounds (VOCs) from Feminine",
    "Hygiene Products: Integrating Measurement Data and Physiologically Based Toxicokinetic",
    "(PBTK) Model.",
    "Environ Health Perspect 133(6):067020.",
    "doi:10.1289/EHP15418. PMCID PMC12180445.",
    "Model code: Supplemental Material, 'Model code in R software'.",
    sep = " "
  )
  vignette <- "Lin_2025_voc_feminine_hygiene_products"

  units <- list(
    time = "h",
    dosing = "ng",
    concentration = "ng/mL",
    amount = "ng",
    weight = "kg"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Lin et al. hard-code BW = 74.9 kg, the mean body weight of US females 20-29 y of age",
        "(Fryar et al. 2021), for the best-guess scenario. Carried here as a covariate so the",
        "model can be re-scaled: the five tissue volumes are linear in body weight; cardiac",
        "output and alveolar ventilation scale allometrically at exponent 0.75; urine production",
        "scales linearly. The uncertainty analysis (Table S5) uses the 95th-percentile (118.4 kg,",
        "lowest-exposure) and 5th-percentile (48.5 kg, highest-exposure) body weights with the",
        "same scaling, together with a 1/4x or 2x product-dose multiplier applied in the event",
        "table. Skin thickness and the chemical-specific permeability are NOT body-weight scaled.",
        sep = " "
      ),
      source_name = "BW"
    )
  )

  paper_specific_parameters <- c(
    "c_air",
    "cov_flow",
    "k_renal",
    "l_skin",
    "vurine_ref"
  )

  compartmentData <- list(
    a_blood = list(analyte = "methyl ethyl ketone", units = "ng", specimen = "whole blood", verified = TRUE),
    a_fat = list(analyte = "methyl ethyl ketone", units = "ng", specimen = "tissue", verified = TRUE),
    a_remainder = list(analyte = "methyl ethyl ketone", units = "ng", specimen = "tissue", verified = TRUE),
    a_liver = list(analyte = "methyl ethyl ketone", units = "ng", specimen = "tissue", verified = TRUE),
    a_kidney = list(analyte = "methyl ethyl ketone", units = "ng", specimen = "tissue", verified = TRUE),
    depot_td_pad = list(
      analyte = "methyl ethyl ketone",
      units = "ng",
      specimen = "administration site",
      verified = TRUE
    ),
    depot_vaginal = list(
      analyte = "methyl ethyl ketone",
      units = "ng",
      specimen = "administration site",
      verified = TRUE
    ),
    depot_td_wash = list(
      analyte = "methyl ethyl ketone",
      units = "ng",
      specimen = "administration site",
      verified = TRUE
    ),
    depot_td_wipe = list(
      analyte = "methyl ethyl ketone",
      units = "ng",
      specimen = "administration site",
      verified = TRUE
    ),
    depot_td_moisturizer = list(
      analyte = "methyl ethyl ketone",
      units = "ng",
      specimen = "administration site",
      verified = TRUE
    ),
    a_urine = list(analyte = "methyl ethyl ketone", units = "ng", specimen = "not applicable", verified = TRUE),
    a_exhaled = list(analyte = "methyl ethyl ketone", units = "ng", specimen = "not applicable", verified = TRUE),
    a_metabolized = list(analyte = "methyl ethyl ketone", units = "ng", specimen = "not applicable", verified = TRUE),
    a_inhaled = list(analyte = "methyl ethyl ketone", units = "ng", specimen = "not applicable", verified = TRUE),
    a_dermal_absorbed = list(
      analyte = "methyl ethyl ketone",
      units = "ng",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  dosing <- c(
    "depot_td_pad",
    "depot_vaginal",
    "depot_td_wash",
    "depot_td_wipe",
    "depot_td_moisturizer"
  )

  population <- list(
    species = "human",
    n_subjects = 0L,
    n_studies = 0L,
    age_range = "adults 20-29 y (reference female); urinary validation cohort 22-25 y (IQR)",
    weight_range = "74.9 kg reference (best guess); 48.5-118.4 kg across the uncertainty scenarios",
    sex_female_pct = 100,
    race_ethnicity = "validation cohort: 11 White, 6 Black, 8 Asian (n = 25)",
    disease_state = "healthy; regular menstrual cycle",
    dose_range = paste(
      "Dermal exposure from a 28-d menstrual cycle of feminine-hygiene-product use (best guess):",
      "pads 6x/day for 7 menstrual days, feminine wash once/day for 28 d, wipes 6x/day for 28 d,",
      "and moisturizer once/day for 28 d; tampons (10x vaginal-mucosal permeability) are modelled",
      "only in a single-product scenario. Per-use amounts are the maximum measured VOC content of",
      "each product (Table S1/S3). Inhalation of measured indoor-air concentrations is added only",
      "for the urinary-concentration validation.",
      sep = " "
    ),
    regions = "United States (Ann Arbor and Detroit, Michigan)",
    notes = paste(
      "Forward deterministic PBTK simulation, not a fit, so n_subjects = 0. All physiological",
      "parameters are literature constants for a 74.9 kg reference female (ICRP 2002, Brown et al.",
      "1997, Smith et al. 2020); all chemical-specific partition coefficients, permeabilities and",
      "metabolic constants are literature values tabulated in Table 1. The model carries no",
      "between-subject variability; population uncertainty is explored with a probability-bounds",
      "(two-extreme-scenario) analysis outside the model (Table S5). Validation used 99 urinary VOC",
      "measurements from 25 nonsmoking US females collected at four time points across a cycle.",
      sep = " "
    )
  )

  paper_specific_compartments <- c("depot_td_pad", "depot_td_wash", "depot_td_wipe", "depot_td_moisturizer")

  ini({
    # =====================================================================
    # Physiological parameters for a reference US female (shared across all
    # eight VOC parameterisations). Every value is a literature constant, so
    # every parameter is fixed(); nothing was estimated from data.
    # =====================================================================
    qc_coef      <- fixed(16400)  ; label("Cardiac-output coefficient (mL/h/kg^0.75)")                 # text, QC = 16.4 L/h/kg^0.75 x BW^0.75 (Smith et al. 2020; Brown et al. 1997)
    q_alveolar_ventilation_ref       <- fixed(390000) ; label("Alveolar ventilation at the 60 kg reference (mL/h)")        # text, QP adjusted from 390,000 mL/h for a 60 kg female (ICRP 2002)
    bw_ref_vent  <- fixed(60)     ; label("Reference body weight for ventilation and urine scaling (kg)")  # text, 390,000 mL/h and 50 mL/h are quoted for a 60 kg female
    vurine_ref   <- fixed(50)     ; label("Urine production at the 60 kg reference (mL/h)")             # Table S2, Vurine = 62.4 mL/h adjusted from 50 mL/h of 60 kg
    cov_flow       <- fixed(0.75)   ; label("Allometric exponent on cardiac output and ventilation (unitless)")  # text, QC and QP scale with BW^0.75 (Brown et al. 1997)
    fq_fat       <- fixed(0.085)  ; label("Adipose blood flow, fraction of cardiac output (fraction)")  # text/Table S2, QAT = 8.5% of QC (ICRP 2002)
    fq_kidney    <- fixed(0.17)   ; label("Kidney blood flow, fraction of cardiac output (fraction)")   # text/Table S2, QK = 17% of QC (ICRP 2002)
    fq_liver     <- fixed(0.27)   ; label("Liver blood flow, fraction of cardiac output (fraction)")    # text/Table S2, QL = 27% of QC (ICRP 2002)
    fvol_fat       <- fixed(0.30)   ; label("Adipose volume, fraction of body weight (fraction)")         # text/Table S2, VAT = 30% of BW (ICRP 2002)
    fvol_blood     <- fixed(0.068)  ; label("Blood volume, fraction of body weight (fraction)")           # text/Table S2, VB = 6.8% of BW (ICRP 2002)
    fvol_kidney    <- fixed(0.00458); label("Kidney volume, fraction of body weight (fraction)")          # text/Table S2, VK = 0.458% of BW (ICRP 2002)
    fvol_liver     <- fixed(0.0233) ; label("Liver volume, fraction of body weight (fraction)")           # text/Table S2, VL = 2.33% of BW (ICRP 2002)
    fvol_body      <- fixed(0.91)   ; label("Total tissue volume, fraction of body weight (fraction)")    # Table S2, VRB = 0.91 x BW - sum(organs) (Smith et al. 2020)
    l_skin       <- fixed(0.2)    ; label("Skin thickness (cm)")                                        # text, l = 0.2 cm

    # =====================================================================
    # Chemical-specific parameters for methyl ethyl ketone -- Table 1.
    # log Kow = 0.29; MW = 72.11 g/mol. Kp was computed by the authors from
    # log Kp = 0.71 x log Kow - 0.0061 x MW - 2.72 (US EPA 2007; Guy & Potts 1993).
    # =====================================================================
    perm_skin    <- fixed(0.0011)   ; label("Skin permeability coefficient Kp of methyl ethyl ketone (cm/h)")          # Table 1, Kp = 0.0011 cm/h
    pc_fat       <- fixed(0.88); label("Adipose:blood partition coefficient of methyl ethyl ketone (unitless)")   # Table 1, Padipose/blood = 0.88
    pc_kidney    <- fixed(1.08); label("Kidney:blood partition coefficient of methyl ethyl ketone (unitless)")    # Table 1, Pkidney/blood = 1.08
    pc_liver     <- fixed(0.98); label("Liver:blood partition coefficient of methyl ethyl ketone (unitless)")     # Table 1, Pliver/blood = 0.98
    pc_remainder <- fixed(1.16); label("Rest-of-body:blood partition coefficient of methyl ethyl ketone (unitless)")  # Table 1, Prest of body/blood = 1.16 (muscle:blood)
    pc_blood_air <- fixed(183); label("Blood:air partition coefficient of methyl ethyl ketone (unitless)")       # Table 1, Pblood/air = 183
    lvmax        <- fixed(log(8.65e4)) ; label("Maximum hepatic biotransformation rate of methyl ethyl ketone per mL liver tissue (ng/mL/h)")  # Table 1, vmax = 8.65e4 ng/mL tissue/h
    km           <- fixed(144)   ; label("Michaelis constant for hepatic metabolism of methyl ethyl ketone (ng/mL)")  # Table 1, Km = 144 ng/mL
    k_renal      <- fixed(1.18e-2); label("Renal excretion coefficient of methyl ethyl ketone (unitless)")          # Table 1, Krenal = 1.18e-2

    # =====================================================================
    # Exposure input. Inhalation is used only in the urinary-concentration
    # validation; the dermal route is driven by dose events into the five
    # product-reservoir depots. c_air defaults to 0 and is overridden per
    # scenario through rxSolve(params = ...).
    # =====================================================================
    c_air        <- fixed(0)      ; label("Inhaled methyl ethyl ketone indoor-air concentration (ng/mL)")            # Table S3 air column divided by QP; 0 switches inhalation off

    # No between-subject variability and no residual error: the authors ran a
    # deterministic literature-parameterised PBTK model and validated it
    # against measured urine, handling population spread with an external
    # probability-bounds analysis (Table S5).
  })

  model({
    # -------------------------------------------------------------------
    # 1. Physiology scaled to body weight (mL, mL/h). Volumes are linear in
    #    body weight; cardiac output and ventilation are allometric; the
    #    rest-of-body volume is the total tissue volume minus the named
    #    organs (Table S2 carve-out), and its blood flow is the cardiac
    #    output minus the named-organ flows.
    # -------------------------------------------------------------------
    qc          <- qc_coef * WT^cov_flow
    qp          <- q_alveolar_ventilation_ref * (WT / bw_ref_vent)^cov_flow
    vurine      <- vurine_ref * WT / bw_ref_vent

    q_fat       <- fq_fat    * qc
    q_kidney    <- fq_kidney * qc
    q_liver     <- fq_liver  * qc
    q_remainder <- qc - q_fat - q_kidney - q_liver

    v_fat       <- fvol_fat    * WT * 1000
    v_blood     <- fvol_blood  * WT * 1000
    v_kidney    <- fvol_kidney * WT * 1000
    v_liver     <- fvol_liver  * WT * 1000
    v_remainder <- fvol_body   * WT * 1000 - (v_fat + v_blood + v_kidney + v_liver)

    ka          <- perm_skin / l_skin
    vmax        <- exp(lvmax)

    # -------------------------------------------------------------------
    # 2. Tissue concentrations (ng/mL) from the amount states.
    # -------------------------------------------------------------------
    c_blood     <- a_blood     / v_blood
    c_fat       <- a_fat       / v_fat
    c_remainder <- a_remainder / v_remainder
    c_liver     <- a_liver     / v_liver
    c_kidney    <- a_kidney    / v_kidney

    # -------------------------------------------------------------------
    # 3. Process rates (ng/h). Metabolism is saturable on the liver
    #    capillary concentration c_liver / pc_liver (Eq. 8); dermal uptake
    #    is Kp/l times the product-reservoir amount, with a 10-fold rate for
    #    the vaginal-mucosal (tampon) depot (R code, PBTK_model); exhalation
    #    and renal excretion follow Eq. 10 and Eq. 11.
    # -------------------------------------------------------------------
    r_metab     <- vmax * v_liver * (c_liver / pc_liver) / (km + c_liver / pc_liver)
    r_dermal    <- ka * (depot_td_pad + depot_td_wash + depot_td_wipe + depot_td_moisturizer) +
                   10 * ka * depot_vaginal
    r_inhaled   <- qp * c_air
    r_exhaled   <- qp * c_blood / pc_blood_air
    r_renal     <- q_kidney * c_blood * k_renal

    # -------------------------------------------------------------------
    # 4. Mass-balance ODE system (Eq. 5-11, confirmed against the authors'
    #    published R code). Written on tissue amounts; the code's
    #    concentration equations are multiplied through by each tissue
    #    volume, which is algebraically identical and keeps every state on
    #    the canonical a_<tissue> amount namespace.
    # -------------------------------------------------------------------
    d/dt(a_blood)     <- (q_fat * c_fat / pc_fat + q_remainder * c_remainder / pc_remainder +
                          q_liver * c_liver / pc_liver + q_kidney * c_kidney / pc_kidney -
                          c_blood * qc) + r_dermal + r_inhaled - r_exhaled
    d/dt(a_fat)       <- q_fat    * (c_blood - c_fat / pc_fat)
    d/dt(a_remainder) <- q_remainder * (c_blood - c_remainder / pc_remainder)
    d/dt(a_liver)     <- q_liver  * (c_blood - c_liver / pc_liver) - r_metab
    d/dt(a_kidney)    <- q_kidney * (c_blood - c_kidney / pc_kidney) - r_renal

    # Product-reservoir depots: first-order release across the skin. Each
    # product use replaces the depot amount (dose events, evid = 5). The
    # tampon depot empties 10-fold faster to simulate vaginal-mucosal
    # permeability.
    d/dt(depot_td_pad)         <- -ka * depot_td_pad
    d/dt(depot_vaginal)        <- -10 * ka * depot_vaginal
    d/dt(depot_td_wash)        <- -ka * depot_td_wash
    d/dt(depot_td_wipe)        <- -ka * depot_td_wipe
    d/dt(depot_td_moisturizer) <- -ka * depot_td_moisturizer

    # Cumulative-amount accumulators for mass-balance checking.
    d/dt(a_urine)           <- r_renal
    d/dt(a_exhaled)         <- r_exhaled
    d/dt(a_metabolized)     <- r_metab
    d/dt(a_inhaled)         <- r_inhaled
    d/dt(a_dermal_absorbed) <- r_dermal

    # -------------------------------------------------------------------
    # 5. Outputs. Cc is the blood concentration; Curine is the modelled
    #    urinary concentration (Eq. 11), the quantity compared against the
    #    measured first-morning-void urine in the validation.
    # -------------------------------------------------------------------
    Cc          <- c_blood
    Cadipose    <- c_fat
    Cremainder  <- c_remainder
    Cliver      <- c_liver
    Ckidney     <- c_kidney
    Curine      <- q_kidney * c_blood * k_renal / vurine
  })
}
