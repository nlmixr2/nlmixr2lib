Rostami_2022_nicotine_pbpk <- function() {
  description <- "PBPK (whole-body, MCSim/deSolve). Nicotine, cotinine and nicotine glucuronide disposition in humans, the parent nicotine PBPK model of Rostami 2022 in its originally published parameterization (Robinson / Teeguarden lineage). Carries eleven flow-limited nicotine tissues plus a nicotine-driven heart-rate feedback on cardiac output, a five-tissue cotinine sub-model and a one-compartment nicotine-glucuronide sub-model. Two administration routes are reproducible from the published sources and are implemented: an intravenous infusion directly into arterial blood (the paper's own primary validation, Figure 11) and a first-order oral / gastrointestinal input with bioavailability. Deterministic typical-value model: the sources report no between-subject variability and no residual-error model. The four product-specific routes of the paper (conventional cigarette, ENDS, vapor inhaler and smokeless tobacco) are NOT implemented because their respiratory-tract deposition fractions and buccal / airway permeation coefficients are unreported zero placeholders in the published MCSim listing and are tabulated in no available source; see the vignette Errata. This is the un-adjusted parent of the Salehi 2025 nicotine-pouch model, which halved the hepatic and urinary clearances and rebuilt the buccal front-end."
  reference <- paste(
    "Rostami AA, Campbell JL, Pithawalla YB, Pourhashem H, Muhammad-Kah RS,",
    "Sarkar MA, Liu J, McKinney WJ, Gentry R, Gogova M. (2022).",
    "A comprehensive physiologically based pharmacokinetic (PBPK) model for nicotine in humans",
    "from using nicotine-containing products with different routes of exposure.",
    "Sci Rep 12:1091. doi:10.1038/s41598-022-05108-y. PMCID PMC8776883.",
    "Author Correction Sci Rep 12:2436, doi:10.1038/s41598-022-06693-8 (bibliography fix only, no parameter impact).",
    "Whole-body disposition structure and chemical parameters trace to",
    "Robinson DE, Balter NJ, Schwartz SL (1992) J Pharmacokinet Biopharm 20:591-609 and",
    "Teeguarden JG et al. (2013) Regul Toxicol Pharmacol 65:12-28.",
    sep = " "
  )
  vignette <- "Rostami_2022_nicotine_pbpk"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL",
    amount = "mg",
    weight = "kg"
  )

  # The intravenous validation arm doses arterial blood directly; the oral arm
  # doses the gastrointestinal compartment. Both sit outside the depot/central
  # default, so the dosing targets are declared explicitly.
  dosing <- c("a_gut", "a_arterial")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales every tissue volume, blood flow and clearance.",
        "Rostami 2022 Table 1 uses a 73.0 kg reference adult;",
        "the intravenous validation study (Gourlay and Benowitz, cited by Rostami as reference 26)",
        "dosed 2 ug/kg/min, so the delivered milligram amount is body-weight dependent."
      ),
      source_name = "BW"
    )
  )

  # Every ODE state. `analyte` / `specimen` checked against the Rostami 2022
  # supplementary MCSim listing and Rostami 2022 Tables 1-2.
  paper_specific_parameters <- c(
    "clkmc",
    "f_metabolized_cot",
    "f_metabolized_gluc",
    "mwcot",
    "mwglu",
    "sa_buccal",
    "sa_conducting_airway",
    "sa_transitional_airway",
    "thickness_epithelium_buccal",
    "thickness_epithelium_conducting_airway",
    "thickness_epithelium_transitional_airway",
    "k_tolerance_development"
  )

  compartmentData <- list(
    a_gut = list(analyte = "nicotine", units = "mg", specimen = "administration site", verified = TRUE),
    a_arterial = list(analyte = "nicotine", units = "mg", specimen = "whole blood", verified = TRUE),
    a_venous = list(analyte = "nicotine", units = "mg", specimen = "whole blood", verified = TRUE),
    a_pulmonary = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_buccal = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_conducting_airway = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_transitional_airway = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_heart = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_brain = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_liver = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_skin = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_muscle = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_fat = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_rapidly_perfused = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
    a_slowly_perfused = list(analyte = "nicotine", units = "mg", specimen = "tissue", verified = TRUE),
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
    age_range = "adults",
    weight_median = "73.0 kg (Rostami 2022 Table 1 reference adult)",
    disease_state = "healthy adults; validation cohorts are habitual tobacco users",
    dose_range = paste(
      "intravenous nicotine 2 ug/kg/min over 30 min (Figure 11 validation arm);",
      "oral nicotine (first-order gastrointestinal uptake, FA = 0.67, KA = 1.34 /h)"
    ),
    regions = "United States",
    notes = paste(
      "The PBPK model is not fitted to individual-level data; it is a mechanistic",
      "structural model with parameters adopted from Robinson 1992, Teeguarden 2013,",
      "ICRP and Corley et al. The intravenous arm (Figure 11) is the paper's own",
      "self-contained validation and needs no dosimetry or permeation front-end.",
      "The four product-specific inhalation / oral-tobacco routes require CFD-derived",
      "deposition fractions and permeation coefficients that are unreported in every",
      "available source and are therefore not implemented; see the vignette Errata."
    )
  )

  ini({
    # =====================================================================
    # GASTROINTESTINAL / ORAL UPTAKE -- Rostami 2022 Table 2
    # A pseudo-physiological gut compartment with first-order uptake of the
    # bioavailable fraction directly into the liver.
    # =====================================================================
    ka <- fixed(1.34); label("Oral / gastrointestinal absorption rate constant (1/h)") # Rostami 2022 Table 2 KA = 1.34 (Teeguarden et al.)
    fa <- fixed(0.67); label("Oral bioavailability of swallowed nicotine (unitless)") # Rostami 2022 Table 2 FA = 0.67 (Teeguarden et al.)

    # =====================================================================
    # METABOLISM AND EXCRETION -- Rostami 2022 Table 2 (original,
    # un-adjusted values; Salehi 2025 later halved the four clearances).
    # =====================================================================
    cl_hepatic <- fixed(2.70); label("Hepatic nicotine metabolic clearance constant (L/h/kg)") # Rostami 2022 Table 2 CLMC = 2.70 L/h/kg^0.75. NOTE: applied linearly in body weight, not BW^0.75 -- see model() and vignette Errata
    cl_urine_nicotine <- fixed(0.42); label("Urinary nicotine clearance constant (L/h/kg^0.75)") # Rostami 2022 Table 2 CLKC = 0.42
    cl_hepatic_cot <- fixed(0.14); label("Hepatic cotinine metabolic clearance constant (L/h/kg^0.75)") # Rostami 2022 Table 2 CLLMC = 0.14
    clkmc <- fixed(0.025); label("Urinary cotinine clearance constant (L/h/kg^0.75)") # Rostami 2022 Table 2 CLKMC = 0.025
    f_metabolized_cot <- fixed(0.80); label("Fraction of metabolized nicotine converted to cotinine (unitless)") # Rostami 2022 Table 2 FNC = 0.80 (the supplementary MCSim listing instead carries FNC = 0.72; the published table value is adopted -- see vignette Errata)
    f_metabolized_gluc <- fixed(0.10); label("Fraction of metabolized nicotine converted to nicotine glucuronide (unitless)") # Rostami 2022 supplementary MCSim listing: FNG = 0.10
    v_gluc <- fixed(1.0); label("Nicotine glucuronide distribution volume constant (L/kg)") # Rostami 2022 supplementary MCSim listing: VGDC = 1.0
    cl_urine_gluc <- fixed(0.1); label("Urinary nicotine glucuronide clearance constant (L/h/kg^0.75)") # Rostami 2022 supplementary MCSim listing: GCLC = 0.1

    # =====================================================================
    # PHYSIOLOGY -- Rostami 2022 Table 1
    # =====================================================================
    qcc <- fixed(16); label("Cardiac output constant (L/h/kg^0.75)") # Rostami 2022 Table 1 QCC = 16 (ICRP)
    rbase_heart_rate <- fixed(61.1); label("Basal heart rate (beats/min)") # Rostami 2022 Table 1 HRO = 61.1 (Teeguarden et al.)

    fvol_heart <- fixed(0.0044); label("Heart volume; fraction of body weight (fraction)") # Rostami 2022 Table 1 VHC
    fvol_brain <- fixed(0.02); label("Brain volume; fraction of body weight (fraction)") # Rostami 2022 Table 1 VBC
    fvol_fat <- fixed(0.258); label("Fat volume; fraction of body weight (fraction)") # Rostami 2022 Table 1 VFC
    fvol_liver <- fixed(0.024); label("Liver volume; fraction of body weight (fraction)") # Rostami 2022 Table 1 VLC
    fvol_skin <- fixed(0.042); label("Skin volume; fraction of body weight (fraction)") # Rostami 2022 Table 1 VSKC
    fvol_muscle <- fixed(0.34); label("Muscle volume; fraction of body weight (fraction)") # Rostami 2022 Table 1 VMC
    fvol_arterial <- fixed(0.02); label("Arterial blood volume; fraction of body weight (fraction)") # Rostami 2022 Table 1 VABC
    fvol_venous <- fixed(0.05); label("Venous blood volume; fraction of body weight (fraction)") # Rostami 2022 Table 1 VVBC
    fvol_rapidly_perfused <- fixed(0.03); label("Rapidly perfused volume; fraction of body weight (fraction)") # Rostami 2022 Table 1 VRC
    fvol_slowly_perfused <- fixed(0.08); label("Slowly perfused volume; fraction of body weight (fraction)") # Rostami 2022 Table 1 VSLOWC

    fq_fat <- fixed(0.068); label("Fat blood flow; fraction of cardiac output (fraction)") # Rostami 2022 Table 1 QFC
    fq_brain <- fixed(0.12); label("Brain blood flow; fraction of cardiac output (fraction)") # Rostami 2022 Table 1 QBC
    fq_heart <- fixed(0.04); label("Heart blood flow; fraction of cardiac output (fraction)") # Rostami 2022 Table 1 QHC
    fq_skin <- fixed(0.05); label("Skin blood flow; fraction of cardiac output (fraction)") # Rostami 2022 Table 1 QSKC
    fq_muscle <- fixed(0.14); label("Muscle blood flow; fraction of cardiac output (fraction)") # Rostami 2022 Table 1 QMC
    fq_liver <- fixed(0.26); label("Liver blood flow; fraction of cardiac output (fraction)") # Rostami 2022 Table 1 QLC
    fq_rapidly_perfused <- fixed(0.19); label("Rapidly perfused blood flow; fraction of cardiac output (fraction)") # Rostami 2022 Table 1 QRC
    fq_slowly_perfused <- fixed(0.08); label("Slowly perfused blood flow; fraction of cardiac output (fraction)") # Rostami 2022 Table 1 QSC
    fq_buccal <- fixed(0.0215); label("Buccal cavity blood flow; fraction of cardiac output (fraction)") # Rostami 2022 Table 1 QBUC (Corley et al.)
    fq_conducting_airway <- fixed(0.025); label("Conducting airway blood flow; fraction of cardiac output (fraction)") # Rostami 2022 Table 1 QCAC (Corley et al.)
    fq_transitional_airway <- fixed(0.007); label("Transitional airway blood flow; fraction of cardiac output (fraction)") # Rostami 2022 Table 1 QTAC (Corley et al.)

    sa_buccal <- fixed(103.10); label("Buccal cavity surface area (cm^2)") # Rostami 2022 Table 1 SABU
    sa_conducting_airway <- fixed(199.50); label("Conducting airway surface area (cm^2)") # Rostami 2022 Table 1 SACA
    sa_transitional_airway <- fixed(163.60); label("Transitional airway surface area (cm^2)") # Rostami 2022 Table 1 SATA
    sapul <- fixed(540000); label("Pulmonary surface area (cm^2)") # Rostami 2022 Table 1 SAPUL
    thickness_epithelium_buccal <- fixed(0.0065); label("Buccal cavity epithelium width (cm)") # Rostami 2022 Table 1 WTBU
    thickness_epithelium_conducting_airway <- fixed(0.0065); label("Conducting airway epithelium width (cm)") # Rostami 2022 Table 1 WTCA
    thickness_epithelium_transitional_airway <- fixed(0.0065); label("Transitional airway epithelium width (cm)") # Rostami 2022 Table 1 WTTA
    wtpul <- fixed(0.000036); label("Pulmonary epithelium width (cm)") # Rostami 2022 Table 1 WTPUL

    # =====================================================================
    # PARTITION COEFFICIENTS -- Rostami 2022 Table 2
    # =====================================================================
    pc_lung <- fixed(0.90); label("Nicotine lung:blood partition coefficient (unitless)") # Rostami 2022 Table 2 PLU
    pc_fat <- fixed(0.80); label("Nicotine fat:blood partition coefficient (unitless)") # Rostami 2022 Table 2 PF
    pc_brain <- fixed(3.00); label("Nicotine brain:blood partition coefficient (unitless)") # Rostami 2022 Table 2 PBR
    pc_liver <- fixed(7.50); label("Nicotine liver:blood partition coefficient (unitless)") # Rostami 2022 Table 2 PL
    pc_heart <- fixed(1.60); label("Nicotine heart:blood partition coefficient (unitless)") # Rostami 2022 Table 2 PH
    pc_skin <- fixed(1.50); label("Nicotine skin:blood partition coefficient (unitless)") # Rostami 2022 Table 2 PSK
    pc_muscle <- fixed(1.50); label("Nicotine muscle:blood partition coefficient (unitless)") # Rostami 2022 Table 2 PM
    pc_rapidly_perfused <- fixed(7.50); label("Nicotine rapidly-perfused:blood partition coefficient (unitless)") # Rostami 2022 Table 2 PR (set to liver)
    pc_slowly_perfused <- fixed(1.50); label("Nicotine slowly-perfused:blood partition coefficient (unitless)") # Rostami 2022 Table 2 PS (set to muscle)
    pc_liver_cot <- fixed(2.00); label("Cotinine liver:blood partition coefficient (unitless)") # Rostami 2022 Table 2 PML
    pc_muscle_cot <- fixed(1.50); label("Cotinine muscle:blood partition coefficient (unitless)") # Rostami 2022 Table 2 PMM
    pc_rapidly_perfused_cot <- fixed(1.50); label("Cotinine rapidly-perfused:blood partition coefficient (unitless)") # Rostami 2022 Table 2 PMR
    pc_slowly_perfused_cot <- fixed(1.00); label("Cotinine slowly-perfused:blood partition coefficient (unitless)") # Rostami 2022 Table 2 PMS
    pc_fat_cot <- fixed(0.50); label("Cotinine fat:blood partition coefficient (unitless)") # Rostami 2022 Table 2 PMF

    # =====================================================================
    # SATURABLE TISSUE BINDING -- Rostami 2022 supplementary MCSim listing.
    # Both affinities are zero in the published code, which degenerates the
    # Langmuir isotherm to a hard-threshold sink of capacity BM*V. The
    # capacities are ~1.6e-3 mg (heart) and ~5e-5 mg (lung), i.e. well under
    # 0.1% of a typical nicotine dose. Implemented as coded.
    # =====================================================================
    bmax_lung <- fixed(0.00235); label("Lung nicotine binding capacity per unit tissue volume (mg/L)") # Rostami 2022 supplementary MCSim listing: BMLURC = 0.00235
    bmax_heart <- fixed(0.00427); label("Heart nicotine binding capacity per unit tissue volume (mg/L)") # Rostami 2022 supplementary MCSim listing: BMHRC = 0.00427
    kd_binding_lung <- fixed(0); label("Lung nicotine binding affinity (mg/L)") # Rostami 2022 supplementary MCSim listing: KBLU = 0
    kd_binding_heart <- fixed(0); label("Heart nicotine binding affinity (mg/L)") # Rostami 2022 supplementary MCSim listing: KBH = 0

    # =====================================================================
    # HEART-RATE / CARDIAC-OUTPUT FEEDBACK -- Rostami 2022 Table 2
    # =====================================================================
    slope_heart_rate <- fixed(933.66); label("Nicotine concentration-heart rate slope (beats/min/(mg/L))") # Rostami 2022 Table 2 S = 933.66 (Teeguarden et al.)
    k_tolerance_development <- fixed(1.6617); label("First-order rate of loss of nicotine tolerance (1/h)") # Rostami 2022 Table 2 KANT = 1.6617 (Teeguarden et al.)
    cant50 <- fixed(0.0152); label("Nicotine tolerance half-maximal concentration (mg/L)") # Rostami 2022 Table 2 CANT50 = 0.0152 (Teeguarden et al.)

    # =====================================================================
    # MOLECULAR WEIGHTS (physical constants; declared as 0 placeholders in
    # the published MCSim listing, whose .in input files were not published)
    # =====================================================================
    mw <- fixed(162.23); label("Nicotine molecular weight (g/mol)") # physical constant; PubChem CID 89594. Declared MW = 0 in the published MCSim listing
    mwcot <- fixed(178); label("Cotinine molecular weight (g/mol)") # Rostami 2022 supplementary MCSim listing: hard-coded literal 178 in the cotinine formation term
    mwglu <- fixed(338); label("Nicotine glucuronide molecular weight (g/mol)") # Rostami 2022 supplementary MCSim listing: hard-coded literal 338 in the glucuronide formation term (the MWG = 338.4 declaration is not the value used)
  })

  model({
    # =====================================================================
    # 1. TISSUE VOLUMES (L)
    #    Epithelial volumes are surface area x width, converted cm^3 -> L.
    #    Rostami 2022 renormalizes every body-weight fraction by VTOTALC so
    #    the explicit epithelial volumes do not double-count body mass.
    #    The nasal and parallel perfused-lung compartments of the parent
    #    model are omitted: their blood flows QNC and QLNGC are absent from
    #    Rostami 2022 Table 1 (whose flow fractions already sum to ~1.0) and
    #    are 0 in the published code, so both compartments are inert.
    # =====================================================================
    vca <- sa_conducting_airway * thickness_epithelium_conducting_airway / 1000
    vta <- sa_transitional_airway * thickness_epithelium_transitional_airway / 1000
    vpul <- sapul * wtpul / 1000
    vbu <- sa_buccal * thickness_epithelium_buccal / 1000
    vlu <- vca + vta + vpul
    fvol_total <- (vlu + vbu) / WT + fvol_heart + fvol_brain + fvol_fat + fvol_skin + fvol_muscle + fvol_arterial + fvol_venous + fvol_slowly_perfused + fvol_rapidly_perfused + fvol_liver
    vf <- fvol_fat * WT / fvol_total
    vb <- fvol_brain * WT / fvol_total
    vh <- fvol_heart * WT / fvol_total
    vr <- fvol_rapidly_perfused * WT / fvol_total
    vl <- fvol_liver * WT / fvol_total
    vsk <- fvol_skin * WT / fvol_total
    vm <- fvol_muscle * WT / fvol_total
    vs <- fvol_slowly_perfused * WT / fvol_total
    vab <- fvol_arterial * WT / fvol_total
    vvb <- fvol_venous * WT / fvol_total
    vgd <- v_gluc * WT
    bmh <- bmax_heart * vh
    bmlu <- bmax_lung * vlu

    # =====================================================================
    # 2. SCALED CLEARANCES (L/h)
    #    CLM is assigned twice in the published MCSim listing -- first as
    #    CLMC*BW^0.75, then four lines later as CLMC*BW. MCSim's generated
    #    C keeps the LAST assignment, so hepatic metabolic clearance is
    #    linear in body weight while every other clearance is allometric.
    #    Reproduced as coded; see vignette Errata.
    # =====================================================================
    clk <- cl_urine_nicotine * WT^0.75
    clm <- cl_hepatic * WT
    clkm <- clkmc * WT^0.75
    cllm <- cl_hepatic_cot * WT^0.75
    gcl <- cl_urine_gluc * WT^0.75

    # =====================================================================
    # 3. CARDIAC OUTPUT WITH NICOTINE HEART-RATE FEEDBACK
    #    Rostami 2022: heart rate rises with venous nicotine and is damped
    #    by an acquired-tolerance state; cardiac output is heart rate x
    #    stroke volume, and every tissue flow is a fixed fraction of it.
    # =====================================================================
    qci <- qcc * WT^0.75
    sv <- qci / (rbase_heart_rate * 60)
    cvvb <- a_venous / vvb
    eout <- rbase_heart_rate + slope_heart_rate * cvvb / (1 + effect / cant50)
    qc <- eout * 60 * sv
    fq_total <- fq_fat + fq_brain + fq_rapidly_perfused + fq_liver + fq_heart + fq_skin + fq_muscle + fq_slowly_perfused + fq_buccal + fq_transitional_airway + fq_conducting_airway
    qf <- fq_fat * qc / fq_total
    qb <- fq_brain * qc / fq_total
    qr <- fq_rapidly_perfused * qc / fq_total
    ql <- fq_liver * qc / fq_total
    qh <- fq_heart * qc / fq_total
    qsk <- fq_skin * qc / fq_total
    qm <- fq_muscle * qc / fq_total
    qs <- fq_slowly_perfused * qc / fq_total
    qbu <- fq_buccal * qc / fq_total
    qca <- fq_conducting_airway * qc / fq_total
    qta <- fq_transitional_airway * qc / fq_total

    # Tolerance state: rises toward the current venous concentration and is
    # rectified so tolerance is never lost faster than it is gained
    # (published code: DCANT = (KANT*(CVVB-CANT) < 0) ? 0 : KANT*(CVVB-CANT)).
    d/dt(effect) <- max(k_tolerance_development * (cvvb - effect), 0)

    # =====================================================================
    # 4. NICOTINE TISSUE CONCENTRATIONS (mg/L)
    #    The lung and heart venous-outflow concentrations invert a Langmuir
    #    binding isotherm; the remaining tissues are flow-limited. Fat uses
    #    a MULTIPLICATION by its partition coefficient where every other
    #    tissue divides -- reproduced as coded; see vignette Errata.
    #    The buccal / conducting-airway / transitional-airway compartments
    #    are perfused tissues carried for flow-balance fidelity; with no
    #    product dosimetry input they simply equilibrate with arterial blood.
    # =====================================================================
    ca <- a_arterial / vab
    ch <- a_heart / vh
    cbr <- a_brain / vb
    cr <- a_rapidly_perfused / vr
    cliv <- a_liver / vl
    csk <- a_skin / vsk
    cmu <- a_muscle / vm
    cslow <- a_slowly_perfused / vs
    cfa <- a_fat / vf

    cvh <- 0.5 * (sqrt(((bmh + vh * pc_heart * kd_binding_heart - a_heart) / (vh * pc_heart))^2 +
      4 * a_heart * kd_binding_heart / (vh * pc_heart)) -
      (bmh + vh * pc_heart * kd_binding_heart - a_heart) / (vh * pc_heart))
    cvpul <- 0.5 * (sqrt(((bmlu + vpul * pc_lung * kd_binding_lung - a_pulmonary) / (vpul * pc_lung))^2 +
      4 * a_pulmonary * kd_binding_lung / (vpul * pc_lung)) -
      (bmlu + vpul * pc_lung * kd_binding_lung - a_pulmonary) / (vpul * pc_lung))
    cvbr <- cbr / pc_brain
    cvr <- cr / pc_rapidly_perfused
    cvl <- cliv / pc_liver
    cvsk <- csk / pc_skin
    cvm <- cmu / pc_muscle
    cvfa <- cfa * pc_fat
    cvs <- cslow / pc_slowly_perfused
    cvbus <- (a_buccal / vbu) / pc_lung
    cvcas <- (a_conducting_airway / vca) / pc_lung
    cvtas <- (a_transitional_airway / vta) / pc_lung

    # =====================================================================
    # 5. ORAL / GASTROINTESTINAL INPUT
    #    First-order uptake of the bioavailable fraction into the liver.
    #    Oral doses target `a_gut`; bioavailability FA is applied at the
    #    dose so only the absorbed fraction enters, matching the parent
    #    model's ODOSE handling (FA*ODOSE into the gut, all absorbed).
    # =====================================================================
    goral <- ka * a_gut
    f(a_gut) <- fa
    d/dt(a_gut) <- -goral

    # =====================================================================
    # 6. NICOTINE MASS BALANCE
    #    Intravenous doses target `a_arterial` directly (Figure 11).
    # =====================================================================
    rametl <- clm * cvl

    d/dt(a_venous) <- qm * cvm + qh * cvh + qf * cvfa + qb * cvbr + qs * cvs +
      qsk * cvsk + qr * cvr + ql * cvl + qta * cvtas + qbu * cvbus +
      qca * cvcas - qc * cvvb
    d/dt(a_arterial) <- qc * (cvpul - ca) - clk * ca
    d/dt(a_urine) <- clk * ca
    d/dt(a_pulmonary) <- qc * (cvvb - cvpul)
    d/dt(a_buccal) <- qbu * (ca - cvbus)
    d/dt(a_conducting_airway) <- qca * (ca - cvcas)
    d/dt(a_transitional_airway) <- qta * (ca - cvtas)
    d/dt(a_liver) <- ql * (ca - cvl) - rametl + goral
    d/dt(a_hepatic) <- rametl
    d/dt(a_heart) <- qh * (ca - cvh)
    d/dt(a_brain) <- qb * (ca - cvbr)
    d/dt(a_rapidly_perfused) <- qr * (ca - cvr)
    d/dt(a_skin) <- qsk * (ca - cvsk)
    d/dt(a_muscle) <- qm * (ca - cvm)
    d/dt(a_fat) <- qf * (ca - cvfa)
    d/dt(a_slowly_perfused) <- qs * (ca - cvs)

    # =====================================================================
    # 7. COTININE SUB-MODEL
    #    Rostami 2022 lumps cotinine into five tissue groups: rapidly
    #    perfused + brain, liver, muscle + heart, fat, and slowly perfused
    #    + skin + buccal + airways. Cotinine is formed in the liver from
    #    the metabolized-nicotine flux, mass-corrected by the cotinine /
    #    nicotine molecular-weight ratio.
    # =====================================================================
    cmr <- a_rapidly_perfused_cot / (vr + vb)
    cml <- a_liver_cot / vl
    cmm <- a_muscle_cot / (vm + vh)
    cmf <- a_fat_cot / vf
    cms <- a_slowly_perfused_cot / (vs + vsk + vbu + vca + vta)
    cvmr <- cmr / pc_rapidly_perfused_cot
    cvml <- cml / pc_liver_cot
    cvmm <- cmm / pc_muscle_cot
    cvmf <- cmf / pc_fat_cot
    cvms <- cms / pc_slowly_perfused_cot
    cvbm <- a_venous_cot / vvb
    cam <- a_arterial_cot / vab

    d/dt(a_venous_cot) <- (qr + qb) * cvmr + ql * cvml + (qm + qh) * cvmm +
      qf * cvmf + (qs + qsk + qbu + qca + qta) * cvms - qc * cvbm
    d/dt(a_arterial_cot) <- qc * (cvbm - cam) - clkm * cam
    d/dt(a_urine_cot) <- clkm * cam
    d/dt(a_rapidly_perfused_cot) <- (qr + qb) * (cam - cvmr)
    d/dt(a_liver_cot) <- ql * (cam - cvml) + f_metabolized_cot * rametl * (mwcot / mw) - cllm * cvml
    d/dt(a_hepatic_cot) <- cllm * cvml
    d/dt(a_muscle_cot) <- (qm + qh) * (cam - cvmm)
    d/dt(a_fat_cot) <- qf * (cam - cvmf)
    d/dt(a_slowly_perfused_cot) <- (qs + qsk + qbu + qca + qta) * (cam - cvms)

    # =====================================================================
    # 8. NICOTINE GLUCURONIDE SUB-MODEL (one compartment, renal clearance)
    # =====================================================================
    cgb <- central_gluc / vgd
    d/dt(central_gluc) <- f_metabolized_gluc * rametl * (mwglu / mw) - gcl * cgb
    d/dt(a_urine_gluc) <- gcl * cgb

    # =====================================================================
    # 9. OUTPUTS -- mg/L converted to ng/mL. Rostami 2022 reports venous
    #    plasma nicotine; the arterial output reproduces the arterial /
    #    venous separation of Figure 11. No residual-error model is
    #    reported in any available source, so none is declared.
    # =====================================================================
    Cc <- cvvb * 1000
    Cart <- ca * 1000
    Cc_cot <- cvbm * 1000
    Cc_gluc <- cgb * 1000
    HR <- eout
  })
}
