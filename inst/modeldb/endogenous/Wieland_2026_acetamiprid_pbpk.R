Wieland_2026_acetamiprid_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, flow-limited/perfusion-limited) human toxicokinetic",
    "model for the neonicotinoid insecticide acetamiprid (ACE) and its primary",
    "CYP450 N-desmethyl metabolite acetamiprid-N-desmethyl (ACE-DEM), developed",
    "for reverse dosimetry from urinary biomonitoring. Fourteen flow-limited",
    "tissue compartments (adipose, bone, brain, gut, heart, kidney, liver,",
    "lung, muscle, spleen, skin, arterial and venous blood, and a lumped",
    "'other' residual) are mirrored for parent and metabolite, with a gut",
    "lumen (oral) and a transdermal depot (dermal) absorption input. ACE is",
    "metabolized to ACE-DEM in the liver; both species are renally cleared to",
    "urine and ACE-DEM is further metabolized. Tissue:plasma partition",
    "coefficients are Rodgers-Rowland in-silico predictions; physiological",
    "volumes and flows are human reference values (ICRP 2002; Brown et al.",
    "1997). Deterministic (typical adult male, 70 kg): the publication reports",
    "no between-subject variability and no residual-error model. Structure,",
    "physiological constants and calibrated kinetics are taken from the",
    "authors' deposited mrgsolve model code.",
    sep = " "
  )
  reference <- paste(
    "Wieland J, et al. Integrated human toxicokinetics of acetamiprid using",
    "urine, blood, and feces data in physiologically-based kinetic modelling",
    "for reverse dosimetry. Arch Toxicol. 2026;100(9):3961-3976.",
    "doi:10.1007/s00204-026-04459-z. PMID 42185666; PMCID PMC13453981.",
    "Model structure, physiological constants and calibrated parameters are",
    "from the authors' deposited mrgsolve code ('Acetamiprid model code.txt',",
    "Zenodo v2, doi:10.5281/zenodo.23099771), which supersedes the",
    "pre-calibration v1 deposit (doi:10.5281/zenodo.18631991). Kinetic",
    "parameters cross-checked against Table 2 and Supplementary Table S4;",
    "unbound fractions from Taira et al. 2025.",
    sep = " "
  )
  vignette <- "Wieland_2026_acetamiprid"
  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ug/L"
  )

  # Acetamiprid enters orally into the gut lumen and dermally into the
  # transdermal (stratum-corneum) depot. No metabolite dosing.
  dosing <- c("gut_lumen", "depot_td")

  # Two covariates vary across the simulated individuals the paper studies:
  # body weight scales every tissue volume (reverse dosimetry adjusts it to
  # each biomonitoring subject), and urinary flow sets the urine
  # concentration (Qurine = URINE_FLOW / 1000, mL/h -> L/h).
  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Scales all fractional tissue volumes (V = fvol * WT). Reference 70 kg (ICRP 2002).",
      source_name = "WEIGHT"
    ),
    URINE_FLOW = list(
      description = "Urinary flow rate",
      units = "mL/h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Urine production rate; the model converts to L/h (Qurine =",
        "URINE_FLOW / 1000). Reference 60 mL/h (1.5 L/day; Van Haarst 2004).",
        "Supplementary Table S4 prints '0.70 L/hr' which is a decimal typo for",
        "0.06-0.07 L/hr; the deposited code and eFAST use 0.06 L/hr."
      ),
      source_name = "Qurine"
    )
  )

  # Every ODE state is in amount units (ug). Parent states hold ACE; the
  # `_ndmace` states hold the metabolite ACE-DEM. `urine` / `urine_ndmace`
  # are bladder-holding states whose concentration is the observed urine
  # concentration; `a_urine*` are cumulative renally-cleared amounts;
  # `urine_voided*` are cumulative voided amounts; `a_metabolized` is
  # cumulative ACE-DEM removed by further metabolism. gut_lumen and depot_td
  # are the oral and dermal administration sites.
  compartmentData <- list(
    gut_lumen = list(analyte = "acetamiprid", units = "ug", specimen = "administration site", verified = TRUE),
    depot_td = list(analyte = "acetamiprid", units = "ug", specimen = "administration site", verified = TRUE),
    gut = list(analyte = "acetamiprid", units = "ug", specimen = "tissue", verified = TRUE),
    adipose = list(analyte = "acetamiprid", units = "ug", specimen = "tissue", verified = TRUE),
    brain = list(analyte = "acetamiprid", units = "ug", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "acetamiprid", units = "ug", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "acetamiprid", units = "ug", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "acetamiprid", units = "ug", specimen = "tissue", verified = TRUE),
    lung = list(analyte = "acetamiprid", units = "ug", specimen = "tissue", verified = TRUE),
    muscle = list(analyte = "acetamiprid", units = "ug", specimen = "tissue", verified = TRUE),
    spleen = list(analyte = "acetamiprid", units = "ug", specimen = "tissue", verified = TRUE),
    bone = list(analyte = "acetamiprid", units = "ug", specimen = "tissue", verified = TRUE),
    other = list(analyte = "acetamiprid", units = "ug", specimen = "tissue", verified = TRUE),
    skin = list(analyte = "acetamiprid", units = "ug", specimen = "tissue", verified = TRUE),
    arterial = list(analyte = "acetamiprid", units = "ug", specimen = "whole blood", verified = TRUE),
    venous = list(analyte = "acetamiprid", units = "ug", specimen = "whole blood", verified = TRUE),
    urine = list(analyte = "acetamiprid", units = "ug", specimen = "urine", verified = TRUE),
    urine_voided = list(analyte = "acetamiprid", units = "ug", specimen = "not applicable", verified = TRUE),
    a_urine = list(analyte = "acetamiprid", units = "ug", specimen = "not applicable", verified = TRUE),
    gut_ndmace = list(analyte = "acetamiprid-N-desmethyl", units = "ug", specimen = "tissue", verified = TRUE),
    adipose_ndmace = list(analyte = "acetamiprid-N-desmethyl", units = "ug", specimen = "tissue", verified = TRUE),
    brain_ndmace = list(analyte = "acetamiprid-N-desmethyl", units = "ug", specimen = "tissue", verified = TRUE),
    heart_ndmace = list(analyte = "acetamiprid-N-desmethyl", units = "ug", specimen = "tissue", verified = TRUE),
    kidney_ndmace = list(analyte = "acetamiprid-N-desmethyl", units = "ug", specimen = "tissue", verified = TRUE),
    liver_ndmace = list(analyte = "acetamiprid-N-desmethyl", units = "ug", specimen = "tissue", verified = TRUE),
    lung_ndmace = list(analyte = "acetamiprid-N-desmethyl", units = "ug", specimen = "tissue", verified = TRUE),
    muscle_ndmace = list(analyte = "acetamiprid-N-desmethyl", units = "ug", specimen = "tissue", verified = TRUE),
    spleen_ndmace = list(analyte = "acetamiprid-N-desmethyl", units = "ug", specimen = "tissue", verified = TRUE),
    bone_ndmace = list(analyte = "acetamiprid-N-desmethyl", units = "ug", specimen = "tissue", verified = TRUE),
    other_ndmace = list(analyte = "acetamiprid-N-desmethyl", units = "ug", specimen = "tissue", verified = TRUE),
    skin_ndmace = list(analyte = "acetamiprid-N-desmethyl", units = "ug", specimen = "tissue", verified = TRUE),
    arterial_ndmace = list(
      analyte = "acetamiprid-N-desmethyl",
      units = "ug",
      specimen = "whole blood",
      verified = TRUE
    ),
    venous_ndmace = list(analyte = "acetamiprid-N-desmethyl", units = "ug", specimen = "whole blood", verified = TRUE),
    urine_ndmace = list(analyte = "acetamiprid-N-desmethyl", units = "ug", specimen = "urine", verified = TRUE),
    urine_voided_ndmace = list(
      analyte = "acetamiprid-N-desmethyl",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_urine_ndmace = list(
      analyte = "acetamiprid-N-desmethyl",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_metabolized = list(
      analyte = "acetamiprid-N-desmethyl",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  # Voided-urine mass-balance sink states are paper-mechanistic bookkeeping
  # integrators, not canonical compartments.
  paper_specific_compartments <- c(
    "urine_voided",
    "urine_voided_ndmace"
  )

  population <- list(
    species = "human",
    n_subjects = 4L,
    n_studies = 1L,
    age_range = "19-57 years",
    weight_range = "59-98 kg",
    weight_median = "70 kg (reference adult male used in the model)",
    sex_female_pct = 25,
    disease_state = "healthy volunteers",
    dose_range = paste(
      "Oral 90% of the acceptable daily intake (0.025 mg/kg bw/day) corrected",
      "for body weight (1.3-2.2 mg); single dermal 0.1 mg. Model profiles",
      "simulated at an oral 1.575 mg dose (90% ADI for 70 kg)."
    ),
    regions = "Netherlands",
    notes = paste(
      "NOT a population fit -- a deterministic whole-body PBPK calibrated to a",
      "4-volunteer controlled oral/dermal exposure study (Table 1; one female,",
      "three males, aged 19-57 years, 59-98 kg). External validation against",
      "Wrobel et al. 2022/2023 (3 males). Physiological volumes/flows are human",
      "reference values (ICRP 2002; Brown et al. 1997); tissue:plasma partition",
      "coefficients are Rodgers-Rowland in-silico predictions (Supplementary",
      "Table S4). Calibrated parameters (Ka, CLmet,ACE, CLrenal,ACE-DEM,",
      "CLmet,ACE-DEM) from the human volunteer study."
    )
  )

  ini({
    # =====================================================================
    # Cardiac output and fractional blood flows (Zenodo v2 code; Brown 1997)
    # Flows (L/h) = fraction * QC. Hepatic artery enters as fq_liver; total
    # hepatic flow q_liver = q_gut + q_spleen + q_hepatic-artery is derived in
    # model(); the 'other' flow is derived as the balance of cardiac output.
    # =====================================================================
    lqc <- fixed(log(390))
    label("Cardiac output (L/h)") # Zenodo v2 QC = 390 (= 6.5 L/min * 60)
    fq_adipose <- fixed(0.052)
    label("Fraction of cardiac output to adipose (unitless)") # Zenodo v2 Qad
    fq_bone <- fixed(0.049)
    label("Fraction of cardiac output to bone (unitless)") # Zenodo v2 Qbo
    fq_brain <- fixed(0.12)
    label("Fraction of cardiac output to brain (unitless)") # Zenodo v2 Qbr
    fq_gut <- fixed(0.14)
    label("Fraction of cardiac output to gut (portal) (unitless)") # Zenodo v2 Qgu
    fq_heart <- fixed(0.04)
    label("Fraction of cardiac output to heart (unitless)") # Zenodo v2 Qhe
    fq_kidney <- fixed(0.175)
    label("Fraction of cardiac output to kidney (unitless)") # Zenodo v2 Qki
    fq_liver <- fixed(0.092)
    label("Fraction of cardiac output to liver via the hepatic artery (unitless)") # Zenodo v2 Qha
    fq_muscle <- fixed(0.17)
    label("Fraction of cardiac output to muscle (unitless)") # Zenodo v2 Qmu
    fq_spleen <- fixed(0.008)
    label("Fraction of cardiac output to spleen (unitless)") # Zenodo v2 Qsp
    fq_skin <- fixed(0.003)
    label("Fraction of cardiac output to skin (unitless)") # Zenodo v2 Qskin

    # =====================================================================
    # Fractional tissue volumes (fraction of body weight; Zenodo v2 code;
    # ICRP 2002). V = fvol * WT. venous = 0.705 and arterial = 0.295 of the
    # 0.8 L/kg total blood volume. NOTE fvol_spleen = 0.26 and the implied
    # 0.8 L/kg blood are the authors' deposited values (reproduced as-is; see
    # the vignette Errata -- they are larger than standard ICRP fractions).
    # =====================================================================
    fvol_adipose <- fixed(0.2142)
    label("Adipose volume as fraction of body weight (unitless)") # Zenodo v2 Vad
    fvol_bone <- fixed(0.1429)
    label("Bone volume as fraction of body weight (unitless)") # Zenodo v2 Vbo
    fvol_brain <- fixed(0.020)
    label("Brain volume as fraction of body weight (unitless)") # Zenodo v2 Vbr
    fvol_gut <- fixed(0.017)
    label("Gut-wall volume as fraction of body weight (unitless)") # Zenodo v2 VguWall
    fvol_heart <- fixed(0.0047)
    label("Heart volume as fraction of body weight (unitless)") # Zenodo v2 Vhe
    fvol_kidney <- fixed(0.004)
    label("Kidney volume as fraction of body weight (unitless)") # Zenodo v2 Vki
    fvol_liver <- fixed(0.026)
    label("Liver volume as fraction of body weight (unitless)") # Zenodo v2 Vli
    fvol_lung <- fixed(0.007)
    label("Lung volume as fraction of body weight (unitless)") # Zenodo v2 Vlu
    fvol_muscle <- fixed(0.400)
    label("Muscle volume as fraction of body weight (unitless)") # Zenodo v2 Vmu
    fvol_spleen <- fixed(0.26)
    label("Spleen volume as fraction of body weight (unitless)") # Zenodo v2 Vsp (authors' value; see Errata)
    fvol_skin <- fixed(0.003)
    label("Skin volume as fraction of body weight (unitless)") # Zenodo v2 Vskin
    fvol_other <- fixed(0.0952)
    label("'Other' residual-tissue volume as fraction of body weight (unitless)") # Zenodo v2 Vre
    fvol_venous <- fixed(0.564)
    label("Venous blood volume as fraction of body weight (unitless)") # Zenodo v2 Vve = 0.705 * 0.8 L/kg
    fvol_arterial <- fixed(0.236)
    label("Arterial blood volume as fraction of body weight (unitless)") # Zenodo v2 Var = 0.295 * 0.8 L/kg

    # =====================================================================
    # Absorption (Zenodo v2 code; Ka calibrated to the volunteer study)
    # =====================================================================
    lka <- fixed(log(15))
    label("Oral absorption rate constant, gut lumen (1/h)") # Table S4 / calibration; Zenodo v2 ka = 15
    ltlag <- fixed(log(0.25))
    label("Oral absorption lag time (h)") # Zenodo v2 ALAG_GUTLUMEN = 0.25 (code only; not reported in the paper)
    lka_td <- fixed(log(2))
    label("Dermal absorption rate constant, transdermal depot to skin (1/h)") # Zenodo v2 ka_skin = 2 (code only; not reported in the paper)
    lfdepot <- fixed(log(0.80))
    label("Oral absorbed fraction (bioavailability) (fraction)") # Table S4 'Fraction absorbed (gut)' = 0.80, fitted; Zenodo v2 Fabs

    # =====================================================================
    # Protein binding and blood:plasma ratio
    # =====================================================================
    fu <- fixed(0.579)
    label("Fraction unbound in plasma, acetamiprid (fraction)") # Zenodo v2 fup = 0.579 (Taira 2025; Table S4 rounds to 0.58)
    fu_ndmace <- fixed(0.623)
    label("Fraction unbound in plasma, ACE-DEM (fraction)") # Zenodo v2 fupm = 0.623 (Taira 2025; Table S4 rounds to 0.62)
    bpr <- fixed(1.0)
    label("Blood:plasma concentration ratio, acetamiprid (unitless)") # Table S4 'Blood:plasma partitioning' = 1.0 (assumption); Zenodo v2 BP
    bpr_ndmace <- fixed(1.0)
    label("Blood:plasma concentration ratio, ACE-DEM (unitless)") # Table S4 = 1.0 (assumption); Zenodo v2 mBP

    # =====================================================================
    # Clearances (L/h; fitted to the human volunteer study / calibration)
    # =====================================================================
    lcl_renal <- fixed(log(0.30))
    label("Renal clearance, acetamiprid (L/h)") # Table S4 / Zenodo v2 CL_Ki = 0.30
    lcl_met <- fixed(log(43.0))
    label("Metabolic clearance (ACE-DEM formation), acetamiprid (L/h)") # Table S4 / calibration; Zenodo v2 CL_Me = 43
    lcl_renal_ndmace <- fixed(log(1.20))
    label("Renal clearance, ACE-DEM (L/h)") # Table S4 / calibration; Zenodo v2 CL_Ki_M = 1.2
    lcl_met_ndmace <- fixed(log(1.00))
    label("Further-metabolism clearance, ACE-DEM (L/h)") # Table S4 / calibration; Zenodo v2 CL_Me_M = 1

    # =====================================================================
    # Tissue:plasma partition coefficients -- parent (Rodgers-Rowland;
    # Zenodo v2 code). These are the authors' calibrated/computed values and
    # differ from Supplementary Table S4 (see the vignette Errata).
    # 'other' Kp = average of the non-adipose Kps (Zenodo v2 Kpre = 0.67).
    # =====================================================================
    lkp_adipose <- fixed(log(0.27))
    label("Adipose:plasma partition coefficient, acetamiprid (unitless)") # Zenodo v2 Kpad
    lkp_bone <- fixed(log(0.53))
    label("Bone:plasma partition coefficient, acetamiprid (unitless)") # Zenodo v2 Kpbo
    lkp_brain <- fixed(log(0.70))
    label("Brain:plasma partition coefficient, acetamiprid (unitless)") # Zenodo v2 Kpbr
    lkp_gut <- fixed(log(0.63))
    label("Gut:plasma partition coefficient, acetamiprid (unitless)") # Zenodo v2 Kpgu
    lkp_heart <- fixed(log(0.79))
    label("Heart:plasma partition coefficient, acetamiprid (unitless)") # Zenodo v2 Kphe
    lkp_kidney <- fixed(log(0.59))
    label("Kidney:plasma partition coefficient, acetamiprid (unitless)") # Zenodo v2 Kpki
    lkp_liver <- fixed(log(0.58))
    label("Liver:plasma partition coefficient, acetamiprid (unitless)") # Zenodo v2 Kpli
    lkp_lung <- fixed(log(0.47))
    label("Lung:plasma partition coefficient, acetamiprid (unitless)") # Zenodo v2 Kplu
    lkp_muscle <- fixed(log(0.50))
    label("Muscle:plasma partition coefficient, acetamiprid (unitless)") # Zenodo v2 Kpmu
    lkp_spleen <- fixed(log(0.52))
    label("Spleen:plasma partition coefficient, acetamiprid (unitless)") # Zenodo v2 Kpsp
    lkp_skin <- fixed(log(1.38))
    label("Skin:plasma partition coefficient, acetamiprid (unitless)") # Zenodo v2 Kpskin
    lkp_other <- fixed(log(0.67))
    label("'Other':plasma partition coefficient, acetamiprid (unitless)") # Zenodo v2 Kpre (mean of non-adipose Kps)

    # =====================================================================
    # Tissue:plasma partition coefficients -- metabolite ACE-DEM
    # (Rodgers-Rowland; Zenodo v2 code)
    # =====================================================================
    lkp_adipose_ndmace <- fixed(log(0.75))
    label("Adipose:plasma partition coefficient, ACE-DEM (unitless)") # Zenodo v2 mKpad
    lkp_bone_ndmace <- fixed(log(1.20))
    label("Bone:plasma partition coefficient, ACE-DEM (unitless)") # Zenodo v2 mKpbo
    lkp_brain_ndmace <- fixed(log(1.27))
    label("Brain:plasma partition coefficient, ACE-DEM (unitless)") # Zenodo v2 mKpbr
    lkp_gut_ndmace <- fixed(log(1.12))
    label("Gut:plasma partition coefficient, ACE-DEM (unitless)") # Zenodo v2 mKpgu
    lkp_heart_ndmace <- fixed(log(1.61))
    label("Heart:plasma partition coefficient, ACE-DEM (unitless)") # Zenodo v2 mKphe
    lkp_kidney_ndmace <- fixed(log(0.98))
    label("Kidney:plasma partition coefficient, ACE-DEM (unitless)") # Zenodo v2 mKpki
    lkp_liver_ndmace <- fixed(log(0.96))
    label("Liver:plasma partition coefficient, ACE-DEM (unitless)") # Zenodo v2 mKpli
    lkp_lung_ndmace <- fixed(log(0.55))
    label("Lung:plasma partition coefficient, ACE-DEM (unitless)") # Zenodo v2 mKplu
    lkp_muscle_ndmace <- fixed(log(0.66))
    label("Muscle:plasma partition coefficient, ACE-DEM (unitless)") # Zenodo v2 mKpmu
    lkp_spleen_ndmace <- fixed(log(0.70))
    label("Spleen:plasma partition coefficient, ACE-DEM (unitless)") # Zenodo v2 mKpsp
    lkp_skin_ndmace <- fixed(log(1.07))
    label("Skin:plasma partition coefficient, ACE-DEM (unitless)") # Zenodo v2 mKpskin
    lkp_other_ndmace <- fixed(log(0.72))
    label("'Other':plasma partition coefficient, ACE-DEM (unitless)") # Zenodo v2 mKpre
  })

  model({
    # ---- cardiac output, absorption, clearances, partition coefficients --
    qc <- exp(lqc)
    ka <- exp(lka)
    ka_td <- exp(lka_td)
    cl_renal <- exp(lcl_renal)
    cl_met <- exp(lcl_met)
    cl_renal_ndmace <- exp(lcl_renal_ndmace)
    cl_met_ndmace <- exp(lcl_met_ndmace)
    kp_adipose <- exp(lkp_adipose)
    kp_bone <- exp(lkp_bone)
    kp_brain <- exp(lkp_brain)
    kp_gut <- exp(lkp_gut)
    kp_heart <- exp(lkp_heart)
    kp_kidney <- exp(lkp_kidney)
    kp_liver <- exp(lkp_liver)
    kp_lung <- exp(lkp_lung)
    kp_muscle <- exp(lkp_muscle)
    kp_spleen <- exp(lkp_spleen)
    kp_skin <- exp(lkp_skin)
    kp_other <- exp(lkp_other)
    kp_adipose_ndmace <- exp(lkp_adipose_ndmace)
    kp_bone_ndmace <- exp(lkp_bone_ndmace)
    kp_brain_ndmace <- exp(lkp_brain_ndmace)
    kp_gut_ndmace <- exp(lkp_gut_ndmace)
    kp_heart_ndmace <- exp(lkp_heart_ndmace)
    kp_kidney_ndmace <- exp(lkp_kidney_ndmace)
    kp_liver_ndmace <- exp(lkp_liver_ndmace)
    kp_lung_ndmace <- exp(lkp_lung_ndmace)
    kp_muscle_ndmace <- exp(lkp_muscle_ndmace)
    kp_spleen_ndmace <- exp(lkp_spleen_ndmace)
    kp_skin_ndmace <- exp(lkp_skin_ndmace)
    kp_other_ndmace <- exp(lkp_other_ndmace)

    # ---- tissue blood flows (L/h) ----------------------------------------
    q_adipose <- fq_adipose * qc
    q_bone <- fq_bone * qc
    q_brain <- fq_brain * qc
    q_gut <- fq_gut * qc
    q_heart <- fq_heart * qc
    q_kidney <- fq_kidney * qc
    q_hepatic_artery <- fq_liver * qc
    q_muscle <- fq_muscle * qc
    q_spleen <- fq_spleen * qc
    q_skin <- fq_skin * qc
    q_lung <- qc # lung receives the full cardiac output
    q_liver <- q_gut + q_spleen + q_hepatic_artery # total hepatic inflow (portal + arterial)
    q_other <- q_lung - (q_liver + q_kidney + q_bone + q_heart + q_muscle + q_adipose + q_brain)

    # ---- tissue volumes (L) ----------------------------------------------
    v_adipose <- fvol_adipose * WT
    v_bone <- fvol_bone * WT
    v_brain <- fvol_brain * WT
    v_gut <- fvol_gut * WT
    v_heart <- fvol_heart * WT
    v_kidney <- fvol_kidney * WT
    v_liver <- fvol_liver * WT
    v_lung <- fvol_lung * WT
    v_muscle <- fvol_muscle * WT
    v_spleen <- fvol_spleen * WT
    v_skin <- fvol_skin * WT
    v_other <- fvol_other * WT
    v_venous <- fvol_venous * WT
    v_arterial <- fvol_arterial * WT
    # Urine "concentration" volume: the deposited code divides the bladder
    # amount by the urine produced in a short averaging window (time_frame =
    # 0.2 h), giving urine concentration = excretion rate / urine flow.
    qurine <- URINE_FLOW / 1000 # mL/h -> L/h
    v_urine <- qurine * 0.2

    # ---- parent tissue concentrations (ug/L) -----------------------------
    c_adipose <- adipose / v_adipose
    c_bone <- bone / v_bone
    c_brain <- brain / v_brain
    c_heart <- heart / v_heart
    c_kidney <- kidney / v_kidney
    c_liver <- liver / v_liver
    c_lung <- lung / v_lung
    c_muscle <- muscle / v_muscle
    c_spleen <- spleen / v_spleen
    c_other <- other / v_other
    c_arterial <- arterial / v_arterial
    c_venous <- venous / v_venous
    c_gut <- gut / v_gut
    c_skin <- skin / v_skin
    c_urine <- urine / v_urine

    # ---- metabolite tissue concentrations (ug/L) -------------------------
    c_adipose_ndmace <- adipose_ndmace / v_adipose
    c_bone_ndmace <- bone_ndmace / v_bone
    c_brain_ndmace <- brain_ndmace / v_brain
    c_heart_ndmace <- heart_ndmace / v_heart
    c_kidney_ndmace <- kidney_ndmace / v_kidney
    c_liver_ndmace <- liver_ndmace / v_liver
    c_lung_ndmace <- lung_ndmace / v_lung
    c_muscle_ndmace <- muscle_ndmace / v_muscle
    c_spleen_ndmace <- spleen_ndmace / v_spleen
    c_other_ndmace <- other_ndmace / v_other
    c_arterial_ndmace <- arterial_ndmace / v_arterial
    c_venous_ndmace <- venous_ndmace / v_venous
    c_gut_ndmace <- gut_ndmace / v_gut
    c_skin_ndmace <- skin_ndmace / v_skin
    c_urine_ndmace <- urine_ndmace / v_urine

    # ---- urinary excretion rates (ug/h) ----------------------------------
    ur_ex <- c_urine * qurine
    ur_ex_ndmace <- c_urine_ndmace * qurine

    # ================= ODEs: acetamiprid (parent) =========================
    d/dt(gut_lumen) <- -ka * gut_lumen
    d/dt(gut) <- ka * gut_lumen + q_gut * (c_arterial - c_gut / (kp_gut / bpr))
    d/dt(adipose) <- q_adipose * (c_arterial - c_adipose / (kp_adipose / bpr))
    d/dt(brain) <- q_brain * (c_arterial - c_brain / (kp_brain / bpr))
    d/dt(heart) <- q_heart * (c_arterial - c_heart / (kp_heart / bpr))
    # Renal-clearance removal reproduces the deposited code's use of the
    # METABOLITE kidney Kp (mKpki) in the parent term; the matching urine
    # input below uses the parent kidney Kp. The mismatch affects < 1% of
    # dose (parent renal fraction) and is kept for faithful reproduction.
    d/dt(kidney) <- q_kidney * (c_arterial - c_kidney / (kp_kidney / bpr)) -
      cl_renal * (fu * c_arterial / (kp_kidney_ndmace / bpr))
    d/dt(liver) <- q_gut * (c_gut / (kp_gut / bpr)) + q_spleen * (c_spleen / (kp_spleen / bpr)) +
      q_hepatic_artery * c_arterial - q_liver * (c_liver / (kp_liver / bpr)) -
      cl_met * (fu * c_liver / (kp_liver / bpr))
    d/dt(lung) <- q_lung * (c_venous - c_lung / (kp_lung / bpr))
    d/dt(muscle) <- q_muscle * (c_arterial - c_muscle / (kp_muscle / bpr))
    d/dt(spleen) <- q_spleen * (c_arterial - c_spleen / (kp_spleen / bpr))
    d/dt(bone) <- q_bone * (c_arterial - c_bone / (kp_bone / bpr))
    d/dt(other) <- q_other * (c_arterial - c_other / (kp_other / bpr))
    d/dt(venous) <- q_adipose * (c_adipose / (kp_adipose / bpr)) + q_brain * (c_brain / (kp_brain / bpr)) +
      q_heart * (c_heart / (kp_heart / bpr)) + q_kidney * (c_kidney / (kp_kidney / bpr)) +
      q_liver * (c_liver / (kp_liver / bpr)) + q_muscle * (c_muscle / (kp_muscle / bpr)) +
      q_bone * (c_bone / (kp_bone / bpr)) + q_other * (c_other / (kp_other / bpr)) -
      q_lung * c_venous
    d/dt(arterial) <- q_lung * (c_lung / (kp_lung / bpr) - c_arterial)
    d/dt(skin) <- ka_td * depot_td + q_skin * (c_arterial - c_skin / (kp_skin / bpr))
    d/dt(depot_td) <- -ka_td * depot_td
    d/dt(urine) <- cl_renal * (fu * c_arterial / (kp_kidney / bpr)) - ur_ex
    d/dt(urine_voided) <- ur_ex
    d/dt(a_urine) <- cl_renal * (fu * c_arterial / (kp_kidney / bpr))

    # ================= ODEs: ACE-DEM (metabolite) =========================
    d/dt(gut_ndmace) <- q_gut * (c_arterial_ndmace - c_gut_ndmace / (kp_gut_ndmace / bpr_ndmace))
    d/dt(adipose_ndmace) <- q_adipose * (c_arterial_ndmace - c_adipose_ndmace / (kp_adipose_ndmace / bpr_ndmace))
    d/dt(brain_ndmace) <- q_brain * (c_arterial_ndmace - c_brain_ndmace / (kp_brain_ndmace / bpr_ndmace))
    d/dt(heart_ndmace) <- q_heart * (c_arterial_ndmace - c_heart_ndmace / (kp_heart_ndmace / bpr_ndmace))
    d/dt(kidney_ndmace) <- q_kidney * (c_arterial_ndmace - c_kidney_ndmace / (kp_kidney_ndmace / bpr_ndmace)) -
      cl_renal_ndmace * (fu_ndmace * c_arterial_ndmace / (kp_kidney_ndmace / bpr_ndmace))
    d/dt(liver_ndmace) <- q_gut * (c_gut_ndmace / (kp_gut_ndmace / bpr_ndmace)) +
      q_spleen * (c_spleen_ndmace / (kp_spleen_ndmace / bpr_ndmace)) +
      q_hepatic_artery * c_arterial_ndmace - q_liver * (c_liver_ndmace / (kp_liver_ndmace / bpr_ndmace)) -
      cl_met_ndmace * (fu_ndmace * c_liver_ndmace / (kp_liver_ndmace / bpr_ndmace))
    d/dt(a_metabolized) <- cl_met_ndmace * (fu_ndmace * c_liver_ndmace / (kp_liver_ndmace / bpr_ndmace))
    d/dt(lung_ndmace) <- q_lung * (c_venous_ndmace - c_lung_ndmace / (kp_lung_ndmace / bpr_ndmace))
    d/dt(muscle_ndmace) <- q_muscle * (c_arterial_ndmace - c_muscle_ndmace / (kp_muscle_ndmace / bpr_ndmace))
    d/dt(spleen_ndmace) <- q_spleen * (c_arterial_ndmace - c_spleen_ndmace / (kp_spleen_ndmace / bpr_ndmace))
    d/dt(bone_ndmace) <- q_bone * (c_arterial_ndmace - c_bone_ndmace / (kp_bone_ndmace / bpr_ndmace))
    d/dt(other_ndmace) <- q_other * (c_arterial_ndmace - c_other_ndmace / (kp_other_ndmace / bpr_ndmace))
    # ACE-DEM is formed in the liver from parent metabolic clearance and
    # enters the metabolite venous blood (deposited code: the q_liver and
    # q_other return terms divide by the parent bpr, the rest by bpr_ndmace;
    # reproduced as-is -- no numeric effect as both ratios equal 1).
    d/dt(venous_ndmace) <- cl_met * (fu * c_liver / (kp_liver / bpr)) +
      q_adipose * (c_adipose_ndmace / (kp_adipose_ndmace / bpr_ndmace)) +
      q_brain * (c_brain_ndmace / (kp_brain_ndmace / bpr_ndmace)) +
      q_heart * (c_heart_ndmace / (kp_heart_ndmace / bpr_ndmace)) +
      q_kidney * (c_kidney_ndmace / (kp_kidney_ndmace / bpr_ndmace)) +
      q_liver * (c_liver_ndmace / (kp_liver_ndmace / bpr)) +
      q_muscle * (c_muscle_ndmace / (kp_muscle_ndmace / bpr_ndmace)) +
      q_bone * (c_bone_ndmace / (kp_bone_ndmace / bpr_ndmace)) +
      q_other * (c_other_ndmace / (kp_other_ndmace / bpr)) -
      q_lung * c_venous_ndmace
    d/dt(arterial_ndmace) <- q_lung * (c_lung_ndmace / (kp_lung_ndmace / bpr_ndmace) - c_arterial_ndmace)
    d/dt(skin_ndmace) <- q_skin * (c_arterial_ndmace - c_skin_ndmace / (kp_skin_ndmace / bpr_ndmace))
    d/dt(urine_ndmace) <- cl_renal_ndmace * (fu_ndmace * c_arterial_ndmace / (kp_kidney_ndmace / bpr_ndmace)) - ur_ex_ndmace
    d/dt(urine_voided_ndmace) <- ur_ex_ndmace
    d/dt(a_urine_ndmace) <- cl_renal_ndmace * (fu_ndmace * c_arterial_ndmace / (kp_kidney_ndmace / bpr_ndmace))

    # ---- oral bioavailability and absorption lag -------------------------
    f(gut_lumen) <- exp(lfdepot)
    alag(gut_lumen) <- exp(ltlag)

    # ---- observations (ug/L); blood:plasma = 1 so venous blood == plasma --
    Cc <- c_venous
    Cc_ndmace <- c_venous_ndmace
    Curine <- c_urine
    Curine_ndmace <- c_urine_ndmace
  })
}
