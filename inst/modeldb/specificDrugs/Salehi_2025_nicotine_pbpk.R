Salehi_2025_nicotine_pbpk <- function() {
  description <- "PBPK (whole-body, MCSim/deSolve). Nicotine, cotinine and nicotine glucuronide disposition in adults who use tobacco-free nicotine pouches, moist smokeless tobacco (MST) or intravenous nicotine (Salehi 2025). A buccal-cavity tissue permeation front-end solves Fick's second law across the buccal epithelium as a 20-slab method-of-lines diffusion chain (buccal_slab1..buccal_slab20) with a released-nicotine flux boundary at the saliva interface and a perfect-sink boundary at the effective tissue depth; the sink-face flux is the blood uptake rate feeding the perfused buccal submucosa, and the balance of released nicotine that is swallowed enters the gut. The whole-body disposition model is inherited from Rostami 2022 with hepatic and urinary clearances reduced by 50 percent per Salehi 2025, and carries eleven flow-limited nicotine tissues plus a nicotine-driven heart-rate feedback on cardiac output, a five-tissue cotinine sub-model and a one-compartment nicotine-glucuronide sub-model. Deterministic typical-value model: the sources report no between-subject variability and no residual-error model. The inhalation (cigarette) route of the parent Rostami model is NOT implemented because its CFD-derived deposition fractions are unreported in every available source; see the vignette Errata."
  reference <- paste(
    "Salehi A, Sarkar MA, Smith JH, Rostami AA. (2025).",
    "Physiologically Based Pharmacokinetic Modeling to Predict Nicotine Pharmacokinetics of Nicotine Pouches Under Naturalistic Use Conditions.",
    "J Clin Pharmacol 65(10):1297-1309. doi:10.1002/jcph.70038. PMCID PMC12484417.",
    "Correction added 2025-06-27 (final sentence of Methods; prose only, no parameter impact).",
    "Whole-body disposition structure and physiological / chemical parameters inherited from",
    "Rostami AA, Campbell JL, Pithawalla YB, et al. (2022) Sci Rep 12:1091, doi:10.1038/s41598-022-05108-y",
    "(with Author Correction, Sci Rep 12:2436, doi:10.1038/s41598-022-06693-8 -- bibliography fix only).",
    sep = " "
  )
  vignette <- "Salehi_2025_nicotine_pbpk"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL",
    amount = "mg",
    weight = "kg"
  )

  # Nicotine is released from the product into the mouth (`depot`) and is
  # dosed there; the intravenous validation arm doses arterial blood
  # directly. Both sit outside the depot/central default, so the dosing
  # targets are declared explicitly.
  dosing <- c("depot", "a_arterial")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales every tissue volume, blood flow and clearance.",
        "Rostami 2022 Table 1 uses a 73.0 kg reference adult;",
        "Salehi 2025 Figure 2 reports study-matched mean body weights of",
        "~92 kg (TP1 / on! cohort, which also supplied the 2 g MST data) and",
        "~97 kg (TP2 / on! PLUS cohort, which also supplied the 4 g MST data)."
      ),
      source_name = "BW"
    )
  )

  # Every ODE state. `analyte` / `specimen` checked against the Salehi 2025
  # supplementary MCSim listing and Rostami 2022 Tables 1-2.
  paper_specific_parameters <- c(
    "clkmc",
    "f_metabolized_cot",
    "f_metabolized_gluc",
    "mwcot",
    "mwglu",
    "diffusivity_buccal",
    "thickness_buccal_diffusion",
    "dur_product_use",
    "ftism",
    "ftise",
    "fswal",
    "bmlurc",
    "bmhrc",
    "sa_buccal",
    "sa_conducting_airway",
    "sa_transitional_airway",
    "thickness_epithelium_buccal",
    "thickness_epithelium_conducting_airway",
    "thickness_epithelium_transitional_airway",
    "k_tolerance_development"
  )

  compartmentData <- list(
    depot = list(analyte = "nicotine", units = "mg", specimen = "administration site", verified = TRUE),
    buccal_slab1 = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    buccal_slab2 = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    buccal_slab3 = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    buccal_slab4 = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    buccal_slab5 = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    buccal_slab6 = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    buccal_slab7 = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    buccal_slab8 = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    buccal_slab9 = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    buccal_slab10 = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    buccal_slab11 = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    buccal_slab12 = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    buccal_slab13 = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    buccal_slab14 = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    buccal_slab15 = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    buccal_slab16 = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    buccal_slab17 = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    buccal_slab18 = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    buccal_slab19 = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    buccal_slab20 = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_buccal = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_conducting_airway = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_transitional_airway = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_pulmonary = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_venous = list(analyte = "nicotine", units = "mg", specimen = "whole blood", verified = TRUE),
    a_arterial = list(analyte = "nicotine", units = "mg", specimen = "whole blood", verified = TRUE),
    a_heart = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_brain = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_liver = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_skin = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_muscle = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_fat = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_rapidly_perfused = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_slowly_perfused = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_gut = list(analyte = "nicotine", units = "mg", specimen = "administration site", verified = TRUE),
    gut_lumen = list(analyte = "nicotine", units = "mg", specimen = "faeces", verified = TRUE),
    a_hepatic = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_urine = list(analyte = "nicotine", units = "mg", specimen = "urine", verified = TRUE),
    effect = list(analyte = "nicotine", units = "mg/L", specimen = "not applicable", verified = TRUE),
    a_venous_cot = list(analyte = "cotinine", units = "mg", specimen = "whole blood", verified = TRUE),
    a_arterial_cot = list(analyte = "cotinine", units = "mg", specimen = "whole blood", verified = TRUE),
    a_liver_cot = list(analyte = "cotinine", units = "mg", specimen = "tissue", verified = TRUE),
    a_muscle_cot = list(analyte = "cotinine", units = "mg", specimen = "tissue", verified = TRUE),
    a_fat_cot = list(analyte = "cotinine", units = "mg", specimen = "tissue", verified = TRUE),
    a_rapidly_perfused_cot = list(analyte = "cotinine", units = "mg", specimen = "tissue", verified = TRUE),
    a_slowly_perfused_cot = list(analyte = "cotinine", units = "mg", specimen = "tissue", verified = TRUE),
    a_hepatic_cot = list(analyte = "cotinine", units = "mg", specimen = "tissue", verified = TRUE),
    a_urine_cot = list(analyte = "cotinine", units = "mg", specimen = "urine", verified = TRUE),
    central_gluc = list(analyte = "nicotine glucuronide", units = "mg", specimen = "plasma", verified = TRUE),
    a_urine_gluc = list(analyte = "nicotine glucuronide", units = "mg", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "human",
    age_range = "adults who use tobacco products (21+ years)",
    weight_median = "92 kg (on! / TP1 cohort) and 97 kg (on! PLUS / TP2 cohort); Rostami 2022 reference adult 73.0 kg",
    disease_state = "healthy adults who smoke cigarettes or use moist smokeless tobacco",
    dose_range = paste(
      "on! nicotine pouches 2 / 4 / 8 mg (30 min controlled use);",
      "on! PLUS nicotine pouches 6 / 9 / 12 mg (45 min controlled use);",
      "own-brand MST 2 g (30 min) and 4 g (45 min) at ~10 mg nicotine/g;",
      "intravenous nicotine 2 ug/kg/min over 30 min (Figure S3 validation arm)"
    ),
    regions = "United States",
    notes = paste(
      "The PBPK model is not fitted to individual-level data. Clinical PK profiles used",
      "for the base-use-case regressions are cohort means adapted from Liu 2022, Rensch 2021",
      "and associated conference presentations (Salehi 2025 'Clinical Data');",
      "naturalistic use patterns are from the Becker 2024 actual-use study",
      "(median ~6 pouches/day, ~12-13 min in mouth) and the PATH study (~15 cigarettes/day).",
      "Mean nicotine extraction was ~61% (SD ~21%) for on! 8 mg over 30 min and",
      "67-72% (SD 28-32%) for on! PLUS over 45 min."
    )
  )

  ini({
    # =====================================================================
    # BUCCAL-CAVITY TISSUE PERMEATION MODEL (Salehi 2025 Equations 1, 2, 5)
    # The (D, l) pair is treated by the authors as a property of buccal
    # tissue itself -- independent of product and formulation -- and is
    # fixed once optimized. Both were obtained by regression against 2 g
    # MST clinical PK plus the Rostami 2022 tissue-uptake measurement, so
    # they are estimated quantities, not literature constants.
    # =====================================================================
    diffusivity_buccal   <- 1.2e-5   ; label("Nicotine diffusivity in buccal tissue (cm^2/s)")                    # Salehi 2025 Results 'Tissue Permeation Model Parameters': Dopt = 1.2e-5 cm^2/s
    thickness_buccal_diffusion   <- 0.175    ; label("Effective buccal tissue thickness, perfect-sink depth (cm)")        # Salehi 2025 Results: l_opt = 1.75 mm

    # =====================================================================
    # PRODUCT-SPECIFIC RELEASE AND UPTAKE (Salehi 2025 Equations 2, 6;
    # Table 2 'Adjusted parameter'). Defaults below are the on! (TP1) 8 mg
    # 30-minute base use case. Change these five for another product /
    # nicotine level / use scenario -- see the model vignette.
    # =====================================================================
    krel   <- 1.8832   ; label("First-order nicotine release rate constant from the product (1/h)") # Salehi 2025 Methods 'Clinical Data': ~61% of on! 8 mg extracted over 30 min, exponential interpolation A0*(1-exp(-k*t)) => k = -log(1-0.61)/0.5 h = 1.8832
    dur_product_use   <- 0.5      ; label("Product use duration, time held in the mouth (h)")                  # Salehi 2025 Table 2 / Figure 2: on! base use case is 30 min
    ftism  <- 0.46     ; label("Mean buccal tissue uptake fraction of released nicotine (unitless)")# Salehi 2025 Table 2, on! 8 mg row: f_tissue-bar = 0.46
    ftise  <- 0.46     ; label("Buccal tissue uptake fraction at end of use (unitless)")            # Salehi 2025 Table 2: f_e reported only for on! PLUS; constant-uptake products set f_e = f_tissue-bar so Equation 6 collapses to the constant model
    fswal  <- fixed(1) ; label("Fraction of non-absorbed released nicotine that is swallowed (unitless)") # Salehi 2025 Methods: pouches are not expectorated so the balance transfers to the GI tract; set to 0 for MST, where 'transfer to the GI tract during MST use is negligible due to expectoration'

    # =====================================================================
    # GASTROINTESTINAL UPTAKE
    # =====================================================================
    ka    <- 0.8      ; label("Gastrointestinal uptake rate constant (1/h)")                       # Salehi 2025 Results 'GI Tract Uptake Rate Constant (KA1)': optimized to 0.8 /h (Teeguarden 2013 reported 1.34 /h for a combined BC+GI pseudo-compartment)
    fa     <- fixed(0.67); label("Oral bioavailability of swallowed nicotine (unitless)")           # Rostami 2022 Table 2: FA = 0.67 (Teeguarden et al.)

    # =====================================================================
    # METABOLISM AND EXCRETION
    # Salehi 2025 Methods 'Nicotine PBPK Model': "the hepatic and urinary
    # clearance and metabolic parameters adjusted (reduced by 50%) to
    # improve the predictions of the terminal phase". Each value below is
    # therefore half of the Rostami 2022 Table 2 entry.
    # =====================================================================
    cl_hepatic   <- fixed(1.35)  ; label("Hepatic nicotine metabolic clearance constant (L/h/kg)")                 # Rostami 2022 Table 2 CLMC = 2.70 L/h/kg^0.75, halved per Salehi 2025. NOTE: applied linearly in body weight, not BW^0.75 -- see model() and vignette Errata
    cl_urine_nicotine   <- fixed(0.21)  ; label("Urinary nicotine clearance constant (L/h/kg^0.75)")                      # Rostami 2022 Table 2 CLKC = 0.42, halved per Salehi 2025
    cl_hepatic_cot  <- fixed(0.07)  ; label("Hepatic cotinine metabolic clearance constant (L/h/kg^0.75)")            # Rostami 2022 Table 2 CLLMC = 0.14, halved per Salehi 2025
    clkmc  <- fixed(0.0125); label("Urinary cotinine clearance constant (L/h/kg^0.75)")                      # Rostami 2022 Table 2 CLKMC = 0.025, halved per Salehi 2025
    f_metabolized_cot    <- fixed(0.80)  ; label("Fraction of metabolized nicotine converted to cotinine (unitless)")      # Rostami 2022 Table 2 FNC = 0.80 (the supplementary MCSim listings of both papers instead carry FNC = 0.72; the published table value is adopted -- see vignette Errata)
    f_metabolized_gluc    <- fixed(0.10)  ; label("Fraction of metabolized nicotine converted to nicotine glucuronide (unitless)") # Salehi 2025 supplementary MCSim listing: FNG = 0.10
    v_gluc   <- fixed(1.0)   ; label("Nicotine glucuronide distribution volume constant (L/kg)")               # Salehi 2025 supplementary MCSim listing: VGDC = 1.0
    cl_urine_gluc   <- fixed(0.1)   ; label("Urinary nicotine glucuronide clearance constant (L/h/kg^0.75)")          # Salehi 2025 supplementary MCSim listing: GCLC = 0.1

    # =====================================================================
    # PHYSIOLOGY -- Rostami 2022 Table 1
    # =====================================================================
    qcc    <- fixed(16)      ; label("Cardiac output constant (L/h/kg^0.75)")                # Rostami 2022 Table 1 QCC = 16 (ICRP)
    rbase_heart_rate    <- fixed(61.1)    ; label("Basal heart rate (beats/min)")                         # Rostami 2022 Table 1 HRO = 61.1

    fvol_heart    <- fixed(0.0044)  ; label("Heart volume; fraction of body weight (fraction)")               # Rostami 2022 Table 1 VHC
    fvol_brain    <- fixed(0.02)    ; label("Brain volume; fraction of body weight (fraction)")               # Rostami 2022 Table 1 VBC
    fvol_fat    <- fixed(0.258)   ; label("Fat volume; fraction of body weight (fraction)")                 # Rostami 2022 Table 1 VFC
    fvol_liver    <- fixed(0.024)   ; label("Liver volume; fraction of body weight (fraction)")               # Rostami 2022 Table 1 VLC
    fvol_skin   <- fixed(0.042)   ; label("Skin volume; fraction of body weight (fraction)")                # Rostami 2022 Table 1 VSKC
    fvol_muscle    <- fixed(0.34)    ; label("Muscle volume; fraction of body weight (fraction)")              # Rostami 2022 Table 1 VMC
    fvol_arterial   <- fixed(0.02)    ; label("Arterial blood volume; fraction of body weight (fraction)")      # Rostami 2022 Table 1 VABC
    fvol_venous   <- fixed(0.05)    ; label("Venous blood volume; fraction of body weight (fraction)")        # Rostami 2022 Table 1 VVBC
    fvol_rapidly_perfused    <- fixed(0.03)    ; label("Rapidly perfused volume; fraction of body weight (fraction)")    # Rostami 2022 Table 1 VRC
    fvol_slowly_perfused <- fixed(0.08)    ; label("Slowly perfused volume; fraction of body weight (fraction)")     # Rostami 2022 Table 1 VSLOWC

    fq_fat    <- fixed(0.068)   ; label("Fat blood flow; fraction of cardiac output (fraction)")          # Rostami 2022 Table 1 QFC
    fq_brain    <- fixed(0.12)    ; label("Brain blood flow; fraction of cardiac output (fraction)")        # Rostami 2022 Table 1 QBC
    fq_heart    <- fixed(0.04)    ; label("Heart blood flow; fraction of cardiac output (fraction)")        # Rostami 2022 Table 1 QHC
    fq_skin   <- fixed(0.05)    ; label("Skin blood flow; fraction of cardiac output (fraction)")         # Rostami 2022 Table 1 QSKC
    fq_muscle    <- fixed(0.14)    ; label("Muscle blood flow; fraction of cardiac output (fraction)")       # Rostami 2022 Table 1 QMC
    fq_liver    <- fixed(0.26)    ; label("Liver blood flow; fraction of cardiac output (fraction)")        # Rostami 2022 Table 1 QLC
    fq_rapidly_perfused    <- fixed(0.19)    ; label("Rapidly perfused blood flow; fraction of cardiac output (fraction)")  # Rostami 2022 Table 1 QRC
    fq_slowly_perfused    <- fixed(0.08)    ; label("Slowly perfused blood flow; fraction of cardiac output (fraction)")   # Rostami 2022 Table 1 QSC
    fq_buccal   <- fixed(0.0215)  ; label("Buccal cavity blood flow; fraction of cardiac output (fraction)")     # Rostami 2022 Table 1 QBUC (Corley et al.)
    fq_conducting_airway   <- fixed(0.025)   ; label("Conducting airway blood flow; fraction of cardiac output (fraction)") # Rostami 2022 Table 1 QCAC (Corley et al.)
    fq_transitional_airway   <- fixed(0.007)   ; label("Transitional airway blood flow; fraction of cardiac output (fraction)")# Rostami 2022 Table 1 QTAC (Corley et al.)

    sa_buccal   <- fixed(103.10)  ; label("Buccal cavity surface area (cm^2)")                    # Rostami 2022 Table 1 SABU
    sa_conducting_airway   <- fixed(199.50)  ; label("Conducting airway surface area (cm^2)")                # Rostami 2022 Table 1 SACA
    sa_transitional_airway   <- fixed(163.60)  ; label("Transitional airway surface area (cm^2)")              # Rostami 2022 Table 1 SATA
    sapul  <- fixed(540000)  ; label("Pulmonary surface area (cm^2)")                        # Rostami 2022 Table 1 SAPUL
    thickness_epithelium_buccal   <- fixed(0.0065)  ; label("Buccal cavity epithelium width (cm)")                  # Rostami 2022 Table 1 WTBU
    thickness_epithelium_conducting_airway   <- fixed(0.0065)  ; label("Conducting airway epithelium width (cm)")              # Rostami 2022 Table 1 WTCA
    thickness_epithelium_transitional_airway   <- fixed(0.0065)  ; label("Transitional airway epithelium width (cm)")            # Rostami 2022 Table 1 WTTA
    wtpul  <- fixed(0.000036); label("Pulmonary epithelium width (cm)")                      # Rostami 2022 Table 1 WTPUL

    # =====================================================================
    # PARTITION COEFFICIENTS -- Rostami 2022 Table 2
    # =====================================================================
    pc_lung    <- fixed(0.90)  ; label("Nicotine lung:blood partition coefficient (unitless)")            # Rostami 2022 Table 2 PLU
    pc_fat     <- fixed(0.80)  ; label("Nicotine fat:blood partition coefficient (unitless)")             # Rostami 2022 Table 2 PF
    pc_brain    <- fixed(3.00)  ; label("Nicotine brain:blood partition coefficient (unitless)")           # Rostami 2022 Table 2 PBR
    pc_liver     <- fixed(7.50)  ; label("Nicotine liver:blood partition coefficient (unitless)")           # Rostami 2022 Table 2 PL
    pc_heart     <- fixed(1.60)  ; label("Nicotine heart:blood partition coefficient (unitless)")           # Rostami 2022 Table 2 PH
    pc_skin    <- fixed(1.50)  ; label("Nicotine skin:blood partition coefficient (unitless)")            # Rostami 2022 Table 2 PSK
    pc_muscle     <- fixed(1.50)  ; label("Nicotine muscle:blood partition coefficient (unitless)")          # Rostami 2022 Table 2 PM
    pc_rapidly_perfused     <- fixed(7.50)  ; label("Nicotine rapidly-perfused:blood partition coefficient (unitless)")# Rostami 2022 Table 2 PR (set to liver)
    pc_slowly_perfused     <- fixed(1.50)  ; label("Nicotine slowly-perfused:blood partition coefficient (unitless)") # Rostami 2022 Table 2 PS (set to muscle)
    pc_liver_cot    <- fixed(2.00)  ; label("Cotinine liver:blood partition coefficient (unitless)")           # Rostami 2022 Table 2 PML
    pc_muscle_cot    <- fixed(1.50)  ; label("Cotinine muscle:blood partition coefficient (unitless)")          # Rostami 2022 Table 2 PMM
    pc_rapidly_perfused_cot    <- fixed(1.50)  ; label("Cotinine rapidly-perfused:blood partition coefficient (unitless)")# Rostami 2022 Table 2 PMR
    pc_slowly_perfused_cot    <- fixed(1.00)  ; label("Cotinine slowly-perfused:blood partition coefficient (unitless)") # Rostami 2022 Table 2 PMS
    pc_fat_cot    <- fixed(0.50)  ; label("Cotinine fat:blood partition coefficient (unitless)")             # Rostami 2022 Table 2 PMF

    # =====================================================================
    # SATURABLE TISSUE BINDING -- Salehi 2025 supplementary MCSim listing.
    # Both affinities are zero in the published code, which degenerates the
    # Langmuir isotherm to a hard-threshold sink of capacity BM*V. The
    # capacities are ~1.6e-3 mg (heart) and ~5e-5 mg (lung), i.e. well
    # under 0.1% of a 2-12 mg product dose. Implemented as coded.
    # =====================================================================
    bmlurc <- fixed(0.00235); label("Lung nicotine binding capacity per unit tissue volume (mg/L)")   # Salehi 2025 supplementary MCSim listing: BMLURC = 0.00235
    bmhrc  <- fixed(0.00427); label("Heart nicotine binding capacity per unit tissue volume (mg/L)")  # Salehi 2025 supplementary MCSim listing: BMHRC = 0.00427
    kd_binding_lung   <- fixed(0)      ; label("Lung nicotine binding affinity (mg/L)")                          # Salehi 2025 supplementary MCSim listing: KBLU = 0
    kd_binding_heart    <- fixed(0)      ; label("Heart nicotine binding affinity (mg/L)")                         # Salehi 2025 supplementary MCSim listing: KBH = 0

    # =====================================================================
    # HEART-RATE / CARDIAC-OUTPUT FEEDBACK -- Rostami 2022 Table 2
    # =====================================================================
    slope_heart_rate    <- fixed(933.66); label("Nicotine concentration-heart rate slope (beats/min/(mg/L))")   # Rostami 2022 Table 2 S = 933.66 (Teeguarden et al.)
    k_tolerance_development   <- fixed(1.6617); label("First-order rate of loss of nicotine tolerance (1/h)")           # Rostami 2022 Table 2 KANT = 1.6617
    cant50 <- fixed(0.0152); label("Nicotine tolerance half-maximal concentration (mg/L)")           # Rostami 2022 Table 2 CANT50 = 0.0152

    # =====================================================================
    # MOLECULAR WEIGHTS (physical constants; declared as 0 placeholders in
    # the published MCSim listing, whose .in input files were not published)
    # =====================================================================
    mw     <- fixed(162.23); label("Nicotine molecular weight (g/mol)")               # physical constant; PubChem CID 89594. Declared MW = 0 in the published MCSim listing
    mwcot  <- fixed(178)   ; label("Cotinine molecular weight (g/mol)")               # Salehi 2025 supplementary MCSim listing: hard-coded literal 178 in the cotinine formation term
    mwglu  <- fixed(338)   ; label("Nicotine glucuronide molecular weight (g/mol)")   # Salehi 2025 supplementary MCSim listing: hard-coded literal 338 in the glucuronide formation term (the MWG = 338.4 declaration is not the value used)
  })

  model({
    # =====================================================================
    # 1. TISSUE VOLUMES (L)
    #    Epithelial volumes are surface area x width, converted cm^3 -> L.
    #    Rostami 2022 renormalizes every body-weight fraction by VTOTALC so
    #    the explicit epithelial volumes do not double-count body mass.
    #    The nasal and perfused-lung compartments of the parent model are
    #    omitted: their blood flows QNC and QLNGC are absent from Rostami
    #    2022 Table 1 (whose flow fractions already sum to ~1.0) and are 0
    #    in the published code, so both compartments are inert.
    # =====================================================================
    vca     <- sa_conducting_airway * thickness_epithelium_conducting_airway / 1000
    vta     <- sa_transitional_airway * thickness_epithelium_transitional_airway / 1000
    vpul    <- sapul * wtpul / 1000
    vbu     <- sa_buccal * thickness_epithelium_buccal / 1000
    vlu     <- vca + vta + vpul
    fvol_total <- (vlu + vbu) / WT + fvol_heart + fvol_brain + fvol_fat + fvol_skin + fvol_muscle + fvol_arterial + fvol_venous + fvol_slowly_perfused + fvol_rapidly_perfused + fvol_liver
    vf      <- fvol_fat * WT / fvol_total
    vb      <- fvol_brain * WT / fvol_total
    vh      <- fvol_heart * WT / fvol_total
    vr      <- fvol_rapidly_perfused * WT / fvol_total
    vl      <- fvol_liver * WT / fvol_total
    vsk     <- fvol_skin * WT / fvol_total
    vm      <- fvol_muscle * WT / fvol_total
    vs      <- fvol_slowly_perfused * WT / fvol_total
    vab     <- fvol_arterial * WT / fvol_total
    vvb     <- fvol_venous * WT / fvol_total
    vgd     <- v_gluc * WT
    bmh     <- bmhrc * vh
    bmlu    <- bmlurc * vlu

    # =====================================================================
    # 2. SCALED CLEARANCES (L/h)
    #    CLM is assigned twice in the published MCSim listing -- first as
    #    CLMC*BW^0.75, then four lines later as CLMC*BW. MCSim's generated
    #    C keeps the LAST assignment, so hepatic metabolic clearance is
    #    linear in body weight while every other clearance is allometric.
    #    Reproduced as coded; see vignette Errata.
    # =====================================================================
    clk  <- cl_urine_nicotine * WT^0.75
    clm  <- cl_hepatic * WT
    clkm <- clkmc * WT^0.75
    cllm <- cl_hepatic_cot * WT^0.75
    gcl  <- cl_urine_gluc * WT^0.75

    # =====================================================================
    # 3. CARDIAC OUTPUT WITH NICOTINE HEART-RATE FEEDBACK
    #    Rostami 2022: heart rate rises with venous nicotine and is damped
    #    by an acquired-tolerance state; cardiac output is heart rate x
    #    stroke volume, and every tissue flow is a fixed fraction of it.
    # =====================================================================
    qci     <- qcc * WT^0.75
    sv      <- qci / (rbase_heart_rate * 60)
    cvvb    <- a_venous / vvb
    eout    <- rbase_heart_rate + slope_heart_rate * cvvb / (1 + effect / cant50)
    qc      <- eout * 60 * sv
    fq_total <- fq_fat + fq_brain + fq_rapidly_perfused + fq_liver + fq_heart + fq_skin + fq_muscle + fq_slowly_perfused + fq_buccal + fq_transitional_airway + fq_conducting_airway
    qf   <- fq_fat * qc / fq_total
    qb   <- fq_brain * qc / fq_total
    qr   <- fq_rapidly_perfused * qc / fq_total
    ql   <- fq_liver * qc / fq_total
    qh   <- fq_heart * qc / fq_total
    qsk  <- fq_skin * qc / fq_total
    qm   <- fq_muscle * qc / fq_total
    qs   <- fq_slowly_perfused * qc / fq_total
    qbu  <- fq_buccal * qc / fq_total
    qca  <- fq_conducting_airway * qc / fq_total
    qta  <- fq_transitional_airway * qc / fq_total

    # Tolerance state: rises toward the current venous concentration and is
    # rectified so tolerance is never lost faster than it is gained
    # (published code: DCANT = (KANT*(CVVB-CANT) < 0) ? 0 : KANT*(CVVB-CANT)).
    d/dt(effect) <- max(k_tolerance_development * (cvvb - effect), 0)

    # =====================================================================
    # 4. PRODUCT RELEASE AND BUCCAL UPTAKE PARTITION
    #    Salehi 2025 approximates release by differentiating the exponential
    #    interpolation A0*(1 - exp(-k*t)) of pre- and post-use product
    #    nicotine content, which is exactly first-order loss from `depot`.
    #    The product is removed from the mouth at the end of the use period
    #    by zeroing `depot` with a replacement event (evid = 5) in the event
    #    table, so any nicotine still unreleased leaves with the product.
    #
    #    Equation 6 (linear tissue uptake) is written exactly as printed.
    #    It requires the time elapsed since the product entered the mouth,
    #    so the event table MUST carry a `depot` record; for a pure
    #    intravenous simulation include a placeholder `amt = 0` depot dose
    #    at time 0, otherwise tad(depot) is NA and every state becomes NA.
    #    For constant-uptake products FTISE == FTISM and the ramp term is
    #    algebraically zero.
    # =====================================================================
    rrel <- krel * depot
    ftis <- ((ftise - ftism) / 2) * (tad(depot) / dur_product_use) + (ftise + ftism) / 2
    jin  <- ftis * rrel
    gitr <- fswal * (1 - ftis) * rrel
    d/dt(depot) <- -rrel

    # =====================================================================
    # 5. BUCCAL TISSUE DIFFUSION (Salehi 2025 Equations 1, 2, 5)
    #    Fick's second law dC/dt = D d2C/dx2 across the epithelium, solved
    #    as a mass-conserving finite-volume method of lines over 20 equal
    #    slabs. Slab 1 receives the tissue-uptake flux at the saliva
    #    interface (Equation 2); the perfect-sink boundary C(t, l) = 0 at
    #    the far face gives the outflow `jout` over a half-cell distance,
    #    and that flux is the blood uptake rate R_blood of Equation 5.
    #    AUC is converged to four decimal places from 10 slabs upward;
    #    20 slabs puts Cmax within 0.03% of an 80-slab solution.
    #    Slab volumes are cm^3 = mL and slab concentrations mg/mL, so the
    #    conductance `dcond` (cm^2/h x cm^2 / cm = mL/h) yields mg/h fluxes.
    # =====================================================================
    hstep <- thickness_buccal_diffusion / 20
    vslab <- sa_buccal * hstep
    dcond <- (diffusivity_buccal * 3600) * sa_buccal / hstep

    cbu1  <- buccal_slab1 / vslab
    cbu2  <- buccal_slab2 / vslab
    cbu3  <- buccal_slab3 / vslab
    cbu4  <- buccal_slab4 / vslab
    cbu5  <- buccal_slab5 / vslab
    cbu6  <- buccal_slab6 / vslab
    cbu7  <- buccal_slab7 / vslab
    cbu8  <- buccal_slab8 / vslab
    cbu9  <- buccal_slab9 / vslab
    cbu10 <- buccal_slab10 / vslab
    cbu11 <- buccal_slab11 / vslab
    cbu12 <- buccal_slab12 / vslab
    cbu13 <- buccal_slab13 / vslab
    cbu14 <- buccal_slab14 / vslab
    cbu15 <- buccal_slab15 / vslab
    cbu16 <- buccal_slab16 / vslab
    cbu17 <- buccal_slab17 / vslab
    cbu18 <- buccal_slab18 / vslab
    cbu19 <- buccal_slab19 / vslab
    cbu20 <- buccal_slab20 / vslab

    jf1  <- dcond * (cbu1 - cbu2)
    jf2  <- dcond * (cbu2 - cbu3)
    jf3  <- dcond * (cbu3 - cbu4)
    jf4  <- dcond * (cbu4 - cbu5)
    jf5  <- dcond * (cbu5 - cbu6)
    jf6  <- dcond * (cbu6 - cbu7)
    jf7  <- dcond * (cbu7 - cbu8)
    jf8  <- dcond * (cbu8 - cbu9)
    jf9  <- dcond * (cbu9 - cbu10)
    jf10 <- dcond * (cbu10 - cbu11)
    jf11 <- dcond * (cbu11 - cbu12)
    jf12 <- dcond * (cbu12 - cbu13)
    jf13 <- dcond * (cbu13 - cbu14)
    jf14 <- dcond * (cbu14 - cbu15)
    jf15 <- dcond * (cbu15 - cbu16)
    jf16 <- dcond * (cbu16 - cbu17)
    jf17 <- dcond * (cbu17 - cbu18)
    jf18 <- dcond * (cbu18 - cbu19)
    jf19 <- dcond * (cbu19 - cbu20)
    jout <- 2 * dcond * cbu20

    d/dt(buccal_slab1)  <- jin - jf1
    d/dt(buccal_slab2)  <- jf1 - jf2
    d/dt(buccal_slab3)  <- jf2 - jf3
    d/dt(buccal_slab4)  <- jf3 - jf4
    d/dt(buccal_slab5)  <- jf4 - jf5
    d/dt(buccal_slab6)  <- jf5 - jf6
    d/dt(buccal_slab7)  <- jf6 - jf7
    d/dt(buccal_slab8)  <- jf7 - jf8
    d/dt(buccal_slab9)  <- jf8 - jf9
    d/dt(buccal_slab10) <- jf9 - jf10
    d/dt(buccal_slab11) <- jf10 - jf11
    d/dt(buccal_slab12) <- jf11 - jf12
    d/dt(buccal_slab13) <- jf12 - jf13
    d/dt(buccal_slab14) <- jf13 - jf14
    d/dt(buccal_slab15) <- jf14 - jf15
    d/dt(buccal_slab16) <- jf15 - jf16
    d/dt(buccal_slab17) <- jf16 - jf17
    d/dt(buccal_slab18) <- jf17 - jf18
    d/dt(buccal_slab19) <- jf18 - jf19
    d/dt(buccal_slab20) <- jf19 - jout

    rblood <- jout

    # =====================================================================
    # 6. NICOTINE TISSUE CONCENTRATIONS (mg/L)
    #    The lung and heart venous-outflow concentrations invert a Langmuir
    #    binding isotherm; the remaining tissues are flow-limited. Fat uses
    #    a MULTIPLICATION by its partition coefficient where every other
    #    tissue divides -- reproduced as coded; see vignette Errata.
    # =====================================================================
    ca    <- a_arterial / vab
    ch    <- a_heart / vh
    cbr   <- a_brain / vb
    cr    <- a_rapidly_perfused / vr
    cliv  <- a_liver / vl
    csk   <- a_skin / vsk
    cmu   <- a_muscle / vm
    cslow <- a_slowly_perfused / vs
    cfa   <- a_fat / vf

    cvh   <- 0.5 * (sqrt(((bmh + vh * pc_heart * kd_binding_heart - a_heart) / (vh * pc_heart))^2 +
                           4 * a_heart * kd_binding_heart / (vh * pc_heart)) -
                      (bmh + vh * pc_heart * kd_binding_heart - a_heart) / (vh * pc_heart))
    cvpul <- 0.5 * (sqrt(((bmlu + vpul * pc_lung * kd_binding_lung - a_pulmonary) / (vpul * pc_lung))^2 +
                           4 * a_pulmonary * kd_binding_lung / (vpul * pc_lung)) -
                      (bmlu + vpul * pc_lung * kd_binding_lung - a_pulmonary) / (vpul * pc_lung))
    cvbr  <- cbr / pc_brain
    cvr   <- cr / pc_rapidly_perfused
    cvl   <- cliv / pc_liver
    cvsk  <- csk / pc_skin
    cvm   <- cmu / pc_muscle
    cvfa  <- cfa * pc_fat
    cvs   <- cslow / pc_slowly_perfused
    cvbus <- (a_buccal / vbu) / pc_lung
    cvcas <- (a_conducting_airway / vca) / pc_lung
    cvtas <- (a_transitional_airway / vta) / pc_lung

    # =====================================================================
    # 7. NICOTINE MASS BALANCE
    # =====================================================================
    rametl <- clm * cvl

    d/dt(a_venous) <- qm * cvm + qh * cvh + qf * cvfa + qb * cvbr + qs * cvs +
      qsk * cvsk + qr * cvr + ql * cvl + qta * cvtas + qbu * cvbus +
      qca * cvcas - qc * cvvb
    d/dt(a_arterial)            <- qc * (cvpul - ca) - clk * ca
    d/dt(a_urine)               <- clk * ca
    d/dt(a_pulmonary)           <- qc * (cvvb - cvpul)
    d/dt(a_buccal)              <- qbu * (ca - cvbus) + rblood
    d/dt(a_conducting_airway)   <- qca * (ca - cvcas)
    d/dt(a_transitional_airway) <- qta * (ca - cvtas)
    d/dt(a_gut)                 <- fa * gitr - ka * a_gut
    d/dt(gut_lumen)             <- (1 - fa) * gitr
    d/dt(a_liver)               <- ql * (ca - cvl) - rametl + ka * a_gut
    d/dt(a_hepatic)             <- rametl
    d/dt(a_heart)               <- qh * (ca - cvh)
    d/dt(a_brain)               <- qb * (ca - cvbr)
    d/dt(a_rapidly_perfused)    <- qr * (ca - cvr)
    d/dt(a_skin)                <- qsk * (ca - cvsk)
    d/dt(a_muscle)              <- qm * (ca - cvm)
    d/dt(a_fat)                 <- qf * (ca - cvfa)
    d/dt(a_slowly_perfused)     <- qs * (ca - cvs)

    # =====================================================================
    # 8. COTININE SUB-MODEL
    #    Rostami 2022 lumps cotinine into five tissue groups: rapidly
    #    perfused + brain, liver, muscle + heart, fat, and slowly perfused
    #    + skin + buccal + airways. Cotinine is formed in the liver from
    #    the metabolized-nicotine flux, mass-corrected by the cotinine /
    #    nicotine molecular-weight ratio.
    # =====================================================================
    cmr  <- a_rapidly_perfused_cot / (vr + vb)
    cml  <- a_liver_cot / vl
    cmm  <- a_muscle_cot / (vm + vh)
    cmf  <- a_fat_cot / vf
    cms  <- a_slowly_perfused_cot / (vs + vsk + vbu + vca + vta)
    cvmr <- cmr / pc_rapidly_perfused_cot
    cvml <- cml / pc_liver_cot
    cvmm <- cmm / pc_muscle_cot
    cvmf <- cmf / pc_fat_cot
    cvms <- cms / pc_slowly_perfused_cot
    cvbm <- a_venous_cot / vvb
    cam  <- a_arterial_cot / vab

    d/dt(a_venous_cot) <- (qr + qb) * cvmr + ql * cvml + (qm + qh) * cvmm +
      qf * cvmf + (qs + qsk + qbu + qca + qta) * cvms - qc * cvbm
    d/dt(a_arterial_cot)         <- qc * (cvbm - cam) - clkm * cam
    d/dt(a_urine_cot)            <- clkm * cam
    d/dt(a_rapidly_perfused_cot) <- (qr + qb) * (cam - cvmr)
    d/dt(a_liver_cot)            <- ql * (cam - cvml) + f_metabolized_cot * rametl * (mwcot / mw) - cllm * cvml
    d/dt(a_hepatic_cot)          <- cllm * cvml
    d/dt(a_muscle_cot)           <- (qm + qh) * (cam - cvmm)
    d/dt(a_fat_cot)              <- qf * (cam - cvmf)
    d/dt(a_slowly_perfused_cot)  <- (qs + qsk + qbu + qca + qta) * (cam - cvms)

    # =====================================================================
    # 9. NICOTINE GLUCURONIDE SUB-MODEL (one compartment, renal clearance)
    # =====================================================================
    cgb <- central_gluc / vgd
    d/dt(central_gluc) <- f_metabolized_gluc * rametl * (mwglu / mw) - gcl * cgb
    d/dt(a_urine_gluc) <- gcl * cgb

    # =====================================================================
    # 10. OUTPUTS -- mg/L converted to ng/mL. Salehi 2025 reports venous
    #     plasma nicotine; the arterial output reproduces the arterial /
    #     venous separation of Figure S3. No residual-error model is
    #     reported in any available source, so none is declared.
    # =====================================================================
    Cc      <- cvvb * 1000
    Cart    <- ca * 1000
    Cc_cot  <- cvbm * 1000
    Cc_gluc <- cgb * 1000
    HR      <- eout
  })
}
