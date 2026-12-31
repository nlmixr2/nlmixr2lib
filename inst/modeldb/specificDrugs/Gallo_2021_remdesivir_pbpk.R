Gallo_2021_remdesivir_pbpk <- function() {
  description <- paste(
    "PBPK (hybrid whole-body, Magnolia/ACSL). Remdesivir (RDV) and its",
    "alanine metabolite GS-704277, nucleoside monophosphate, nucleoside",
    "GS-441524 and active nucleoside triphosphate GS-443902 in healthy adults",
    "after intravenous infusion (Gallo 2021). Venous plasma RDV, GS-704277 and",
    "GS-441524 are a fitted forcing function: a linear two-compartment RDV",
    "model with first-order conversion RDV -> GS-704277 -> GS-441524 and",
    "first-order elimination of each metabolite. Venous plasma feeds a lung",
    "extracellular space that drains to arterial plasma, which perfuses eleven",
    "further tissues (adipose, bone, brain, gut, heart, kidney, liver, muscle,",
    "rest of body, skin, spleen; gut and spleen drain through the liver).",
    "Every tissue has an extracellular and an intracellular space; only RDV",
    "and GS-441524 cross the cell membrane (unbound-concentration flux with an",
    "intracellular:plasma partition coefficient), and each intracellular space",
    "carries the metabolic scheme RDV -> GS-704277 -> monophosphate <->",
    "GS-441524, monophosphate -> GS-443902 -> elimination. A separate",
    "peripheral blood mononuclear cell (PBMC) module, driven by venous plasma",
    "and written in first-order rate constants, was calibrated to reported",
    "PBMC GS-443902 data; the tissue clearances are those rate constants",
    "scaled by each tissue's intracellular volume. Tissue outflows leave the",
    "system (venous plasma is prescribed, not a mass balance). Species masses",
    "are carried without molecular-weight conversion, as in the authors' code;",
    "the micromolar outputs use the code's conversion factors. The 20 percent",
    "CV Monte-Carlo variability the paper applies is encoded as fixed",
    "log-normal etas; no residual error was reported."
  )
  reference <- paste(
    "Gallo JM. Hybrid physiologically-based pharmacokinetic model for",
    "remdesivir: Application to SARS-CoV-2.",
    "Clin Transl Sci. 2021;14:1082-1091. doi:10.1111/cts.12975.",
    "Parameter values are Supplementary Tables S1-S3 (CTS-14-1082-s001.pdf);",
    "the ODE system is transcribed from the author's deposited Magnolia code",
    "ffRDV_v50.csl and ffRDV_v50_multipleDose.csl at",
    "https://github.com/jmgallo/PBPK-Model-for-Remdesivir (commit ed83bc3,",
    "2020-10-26), which the supplement cites.",
    sep = " "
  )
  vignette <- "Gallo_2021_remdesivir_pbpk"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list()

  # Species masses are carried without molecular-weight conversion (as in the
  # deposited code), so 'mg' of a metabolite is mg of the species formed
  # 1:1 by mass from its precursor.
  compartmentData <- list(
    central = list(analyte = "remdesivir", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "remdesivir", units = "mg", specimen = "plasma", verified = TRUE),
    central_gs704277 = list(analyte = "GS-704277", units = "mg/L", specimen = "plasma", verified = TRUE),
    central_gs441524 = list(analyte = "GS-441524", units = "mg/L", specimen = "plasma", verified = TRUE),
    arterial = list(analyte = "remdesivir", units = "mg", specimen = "plasma", verified = TRUE),
    arterial_gs704277 = list(analyte = "GS-704277", units = "mg", specimen = "plasma", verified = TRUE),
    arterial_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "plasma", verified = TRUE),
    pbmc = list(analyte = "remdesivir", units = "mg/L", specimen = "blood cell", verified = TRUE),
    pbmc_gs704277 = list(analyte = "GS-704277", units = "mg/L", specimen = "blood cell", verified = TRUE),
    pbmc_gs441524mp = list(
      analyte = "GS-441524 monophosphate",
      units = "mg/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    pbmc_gs441524 = list(analyte = "GS-441524", units = "mg/L", specimen = "blood cell", verified = TRUE),
    pbmc_gs443902 = list(analyte = "GS-443902", units = "mg/L", specimen = "blood cell", verified = TRUE),
    is_adipose = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_adipose = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_adipose_gs704277 = list(analyte = "GS-704277", units = "mg", specimen = "tissue", verified = TRUE),
    int_adipose_gs441524mp = list(
      analyte = "GS-441524 monophosphate",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    is_adipose_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_adipose_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_adipose_gs443902 = list(analyte = "GS-443902", units = "mg", specimen = "tissue", verified = TRUE),
    is_bone = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_bone = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_bone_gs704277 = list(analyte = "GS-704277", units = "mg", specimen = "tissue", verified = TRUE),
    int_bone_gs441524mp = list(analyte = "GS-441524 monophosphate", units = "mg", specimen = "tissue", verified = TRUE),
    is_bone_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_bone_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_bone_gs443902 = list(analyte = "GS-443902", units = "mg", specimen = "tissue", verified = TRUE),
    is_brain = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_brain = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_brain_gs704277 = list(analyte = "GS-704277", units = "mg", specimen = "tissue", verified = TRUE),
    int_brain_gs441524mp = list(
      analyte = "GS-441524 monophosphate",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    is_brain_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_brain_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_brain_gs443902 = list(analyte = "GS-443902", units = "mg", specimen = "tissue", verified = TRUE),
    is_gut = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_gut = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_gut_gs704277 = list(analyte = "GS-704277", units = "mg", specimen = "tissue", verified = TRUE),
    int_gut_gs441524mp = list(analyte = "GS-441524 monophosphate", units = "mg", specimen = "tissue", verified = TRUE),
    is_gut_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_gut_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_gut_gs443902 = list(analyte = "GS-443902", units = "mg", specimen = "tissue", verified = TRUE),
    is_heart = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_heart = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_heart_gs704277 = list(analyte = "GS-704277", units = "mg", specimen = "tissue", verified = TRUE),
    int_heart_gs441524mp = list(
      analyte = "GS-441524 monophosphate",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    is_heart_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_heart_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_heart_gs443902 = list(analyte = "GS-443902", units = "mg", specimen = "tissue", verified = TRUE),
    is_kidney = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_kidney = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_kidney_gs704277 = list(analyte = "GS-704277", units = "mg", specimen = "tissue", verified = TRUE),
    int_kidney_gs441524mp = list(
      analyte = "GS-441524 monophosphate",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    is_kidney_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_kidney_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_kidney_gs443902 = list(analyte = "GS-443902", units = "mg", specimen = "tissue", verified = TRUE),
    is_liver = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_liver = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_liver_gs704277 = list(analyte = "GS-704277", units = "mg", specimen = "tissue", verified = TRUE),
    int_liver_gs441524mp = list(
      analyte = "GS-441524 monophosphate",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    is_liver_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_liver_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_liver_gs443902 = list(analyte = "GS-443902", units = "mg", specimen = "tissue", verified = TRUE),
    is_lung = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_lung = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_lung_gs704277 = list(analyte = "GS-704277", units = "mg", specimen = "tissue", verified = TRUE),
    int_lung_gs441524mp = list(analyte = "GS-441524 monophosphate", units = "mg", specimen = "tissue", verified = TRUE),
    is_lung_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_lung_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_lung_gs443902 = list(analyte = "GS-443902", units = "mg", specimen = "tissue", verified = TRUE),
    is_lung_gs704277 = list(analyte = "GS-704277", units = "mg", specimen = "tissue", verified = TRUE),
    is_muscle = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_muscle = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_muscle_gs704277 = list(analyte = "GS-704277", units = "mg", specimen = "tissue", verified = TRUE),
    int_muscle_gs441524mp = list(
      analyte = "GS-441524 monophosphate",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    is_muscle_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_muscle_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_muscle_gs443902 = list(analyte = "GS-443902", units = "mg", specimen = "tissue", verified = TRUE),
    is_remainder = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_remainder = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_remainder_gs704277 = list(analyte = "GS-704277", units = "mg", specimen = "tissue", verified = TRUE),
    int_remainder_gs441524mp = list(
      analyte = "GS-441524 monophosphate",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    is_remainder_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_remainder_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_remainder_gs443902 = list(analyte = "GS-443902", units = "mg", specimen = "tissue", verified = TRUE),
    is_skin = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_skin = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_skin_gs704277 = list(analyte = "GS-704277", units = "mg", specimen = "tissue", verified = TRUE),
    int_skin_gs441524mp = list(analyte = "GS-441524 monophosphate", units = "mg", specimen = "tissue", verified = TRUE),
    is_skin_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_skin_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_skin_gs443902 = list(analyte = "GS-443902", units = "mg", specimen = "tissue", verified = TRUE),
    is_spleen = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_spleen = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    int_spleen_gs704277 = list(analyte = "GS-704277", units = "mg", specimen = "tissue", verified = TRUE),
    int_spleen_gs441524mp = list(
      analyte = "GS-441524 monophosphate",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    is_spleen_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_spleen_gs441524 = list(analyte = "GS-441524", units = "mg", specimen = "tissue", verified = TRUE),
    int_spleen_gs443902 = list(analyte = "GS-443902", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "healthy adults (phase 1)",
    dose_range = paste(
      "single IV infusions of 3-225 mg over 0.5 or 2 h and a 150 mg daily",
      "1-h infusion multiple-dose cohort; simulated clinical regimen 200 mg",
      "loading dose then 100 mg daily for 4 days (1- or 2-h infusions)"
    ),
    weight_range = "physiology fixed to one 80 kg White adult male (PK-Sim, NHANES 1997)",
    notes = paste(
      "The model was built from digitized mean plasma RDV, GS-704277 and",
      "GS-441524 concentration-time data and reported Cmax/AUC for the",
      "healthy-volunteer phase 1 cohorts of Humeniuk et al. 2020 (single",
      "doses 3-225 mg as 0.5- or 2-h infusions, plus a 150 mg multiple-dose",
      "cohort), and on reported PBMC GS-443902 Cmax, C24 and AUC from those",
      "cohorts and from the EU compassionate-use assessment. Individual data",
      "were not used; subject counts and demographics are not reported by",
      "Gallo 2021. Organ volumes and plasma flows describe a single typical",
      "80 kg White male (PK-Sim, NHANES 1997) with hematocrit 0.45."
    )
  )

  paper_specific_parameters <- c(
    "lk_gs704277_form",
    "lk_gs441524_form",
    "lk_rdva_pbmc",
    "lk_amp_pbmc",
    "lk_mpn_pbmc",
    "lk_nmp_pbmc",
    "lk_mptn_pbmc",
    "lk_tn_pbmc"
  )

  ini({
    # =================================================================
    # FORCING FUNCTION -- Table S1. Fitted by maximum likelihood with an
    # additive error model to the digitized mean plasma data (Methods,
    # 'Basic characteristics of the hybrid PBPK model'); the paper
    # reports no standard errors and no residual-error magnitudes.
    # Venous plasma RDV is a linear two-compartment model; GS-704277 and
    # GS-441524 are first-order conversion / elimination chains written
    # directly in concentration (deposited code: dApv = frdva*RDVpv -
    # kela*Apv; dNpv = fan*Apv - keln*Npv).
    # =================================================================
    lcl <- log(44.6)
    label("Total systemic clearance of remdesivir (L/h)") # Table S1 CL = 44.6
    lvc <- log(4.6)
    label("Central (venous plasma) volume of remdesivir (L)") # Table S1 Vc = 4.6
    lk12 <- log(2.1)
    label("Central-to-peripheral transfer rate constant of remdesivir (1/h)") # Table S1 k12 = 2.1
    lk21 <- log(1.86)
    label("Peripheral-to-central transfer rate constant of remdesivir (1/h)") # Table S1 k21 = 1.86
    lk_gs704277_form <- log(0.17)
    label("Conversion rate constant, plasma remdesivir to GS-704277 (1/h)") # Table S1 krdva = 0.17
    lkel_gs704277 <- log(1.1)
    label("Elimination rate constant of plasma GS-704277 (1/h)") # Table S1 kela = 1.1
    lk_gs441524_form <- log(0.32)
    label("Conversion rate constant, plasma GS-704277 to GS-441524 (1/h)") # Table S1 kan = 0.32
    lkel_gs441524 <- log(0.04)
    label("Elimination rate constant of plasma GS-441524 (1/h)") # Table S1 keln = 0.04 (row printed 'Elimination rate constant for A'; symbol keln)

    # Plasma unbound fractions (Table S2 footnote '^'; Methods 'The unbound
    # fraction of RDV in human plasma has been reported as 0.12 and N within
    # the range of 1'). The paper assumes the extracellular unbound fraction
    # equals the plasma unbound fraction.
    fu_plasma <- fixed(0.12)
    label("Unbound fraction of remdesivir in plasma and extracellular fluid (unitless)") # Table S2 footnote: fu RDV = 0.12
    fu_plasma_gs441524 <- fixed(1)
    label("Unbound fraction of GS-441524 in plasma and extracellular fluid (unitless)") # Table S2 footnote: fu N = 1

    # =================================================================
    # PBMC MODULE -- Table S2 'PBMC' row (partition coefficients and the
    # '*' first-order transport rate constants) and the Table S3 footnote
    # (first-order metabolic / elimination rate constants). The PBMC
    # states are concentrations; the rate constants were 'arrived at
    # iteratively' against reported PBMC GS-443902 Cmax, C24 and AUC
    # (Results), so they are calibrated, not fixed from the literature.
    # =================================================================
    lkin_pbmc <- log(9)
    label("Plasma-PBMC transport rate constant of remdesivir (1/h)") # Table S2 PBMC Transport RDV = 9.0 (footnote '*': 1/h)
    lkin_pbmc_gs441524 <- log(1)
    label("Plasma-PBMC transport rate constant of GS-441524 (1/h)") # Table S2 PBMC Transport N = 1.0 (footnote '*': 1/h)
    lkp_pbmc <- fixed(log(1))
    label("PBMC:plasma partition coefficient of remdesivir (unitless)") # Table S2 PBMC Partition Coefficient RDV = 1.0
    lkp_pbmc_gs441524 <- fixed(log(1))
    label("PBMC:plasma partition coefficient of GS-441524 (unitless)") # Table S2 PBMC Partition Coefficient N = 1.0
    lk_rdva_pbmc <- log(10)
    label("PBMC metabolic rate constant, remdesivir to GS-704277 (1/h)") # Table S3 footnote mKrdva = 10.
    lk_amp_pbmc <- log(1)
    label("PBMC metabolic rate constant, GS-704277 to nucleoside monophosphate (1/h)") # Table S3 footnote mKamp = 1.
    lk_mpn_pbmc <- log(2)
    label("PBMC metabolic rate constant, nucleoside monophosphate to GS-441524 (1/h)") # Table S3 footnote mKmpn = 2.
    lk_nmp_pbmc <- log(0.5)
    label("PBMC metabolic rate constant, GS-441524 to nucleoside monophosphate (1/h)") # Table S3 footnote mKnmp = 0.5
    lk_mptn_pbmc <- log(10)
    label("PBMC metabolic rate constant, nucleoside monophosphate to GS-443902 (1/h)") # Table S3 footnote mKmptn = 10.
    lk_tn_pbmc <- log(0.03)
    label("PBMC elimination rate constant of GS-443902 (1/h)") # Table S3 footnote eKtn = 0.03

    # =================================================================
    # TISSUES -- Table S2 (partition coefficients, transport clearances)
    # and Table S3 (intracellular metabolic and elimination clearances).
    # Each clearance is the corresponding PBMC rate constant times the
    # tissue intracellular volume (Table S3 footnote), rounded as printed;
    # the printed values are used. Partition coefficients are PK-Sim
    # in silico predictions (Methods 'Parameters for the PBPK model').
    # =================================================================

    # ---- Adipose (Table S2 and Table S3 row 'Adipose') ----
    lkp_adipose <- fixed(log(12.2))
    label("Adipose intracellular:plasma partition coefficient of remdesivir (unitless)") # Table S2 Partition Coefficient RDV = 12.2
    lkp_adipose_gs441524 <- fixed(log(0.17))
    label("Adipose intracellular:plasma partition coefficient of GS-441524 (unitless)") # Table S2 Partition Coefficient N = 0.17
    lps_adipose_ew_iw <- fixed(log(156.4))
    label("Adipose extracellular-intracellular transport clearance of remdesivir (L/h)") # Table S2 Transport Clearance RDV = 156.4
    lps_adipose_ew_iw_gs441524 <- fixed(log(17.38))
    label("Adipose extracellular-intracellular transport clearance of GS-441524 (L/h)") # Table S2 Transport Clearance N = 17.38
    lcl_adipose_rdva <- fixed(log(173.8))
    label("Adipose metabolic clearance, remdesivir to GS-704277 (L/h)") # Table S3 mCLrdva = 173.8
    lcl_adipose_amp <- fixed(log(17.38))
    label("Adipose metabolic clearance, GS-704277 to nucleoside monophosphate (L/h)") # Table S3 mCLamp = 17.38
    lcl_adipose_mpn <- fixed(log(34.76))
    label("Adipose metabolic clearance, nucleoside monophosphate to GS-441524 (L/h)") # Table S3 mCLmpn = 34.76
    lcl_adipose_nmp <- fixed(log(8.68))
    label("Adipose metabolic clearance, GS-441524 to nucleoside monophosphate (L/h)") # Table S3 mCLnmp = 8.68
    lcl_adipose_mptn <- fixed(log(173.8))
    label("Adipose metabolic clearance, nucleoside monophosphate to GS-443902 (L/h)") # Table S3 mCLmptn = 173.8
    lcl_adipose_tn <- fixed(log(0.521))
    label("Adipose elimination clearance of GS-443902 (L/h)") # Table S3 eCLtn = 0.521

    # ---- Bone (Table S2 and Table S3 row 'Bone') ----
    lkp_bone <- fixed(log(4.23))
    label("Bone intracellular:plasma partition coefficient of remdesivir (unitless)") # Table S2 Partition Coefficient RDV = 4.23
    lkp_bone_gs441524 <- fixed(log(0.51))
    label("Bone intracellular:plasma partition coefficient of GS-441524 (unitless)") # Table S2 Partition Coefficient N = 0.51
    lps_bone_ew_iw <- fixed(log(93.1))
    label("Bone extracellular-intracellular transport clearance of remdesivir (L/h)") # Table S2 Transport Clearance RDV = 93.1
    lps_bone_ew_iw_gs441524 <- fixed(log(10.3))
    label("Bone extracellular-intracellular transport clearance of GS-441524 (L/h)") # Table S2 Transport Clearance N = 10.3
    lcl_bone_rdva <- fixed(log(100.3))
    label("Bone metabolic clearance, remdesivir to GS-704277 (L/h)") # Table S3 mCLrdva = 100.3
    lcl_bone_amp <- fixed(log(10.3))
    label("Bone metabolic clearance, GS-704277 to nucleoside monophosphate (L/h)") # Table S3 mCLamp = 10.3
    lcl_bone_mpn <- fixed(log(20.6))
    label("Bone metabolic clearance, nucleoside monophosphate to GS-441524 (L/h)") # Table S3 mCLmpn = 20.6
    lcl_bone_nmp <- fixed(log(5.2))
    label("Bone metabolic clearance, GS-441524 to nucleoside monophosphate (L/h)") # Table S3 mCLnmp = 5.2
    lcl_bone_mptn <- fixed(log(100.3))
    label("Bone metabolic clearance, nucleoside monophosphate to GS-443902 (L/h)") # Table S3 mCLmptn = 100.3
    lcl_bone_tn <- fixed(log(0.31))
    label("Bone elimination clearance of GS-443902 (L/h)") # Table S3 eCLtn = 0.31

    # ---- Brain (Table S2 and Table S3 row 'Brain') ----
    lkp_brain <- fixed(log(1.8))
    label("Brain intracellular:plasma partition coefficient of remdesivir (unitless)") # Table S2 Partition Coefficient RDV = 1.8
    lkp_brain_gs441524 <- fixed(log(0.82))
    label("Brain intracellular:plasma partition coefficient of GS-441524 (unitless)") # Table S2 Partition Coefficient N = 0.82
    lps_brain_ew_iw <- fixed(log(13.1))
    label("Brain extracellular-intracellular transport clearance of remdesivir (L/h)") # Table S2 Transport Clearance RDV = 13.1
    lps_brain_ew_iw_gs441524 <- fixed(log(1.45))
    label("Brain extracellular-intracellular transport clearance of GS-441524 (L/h)") # Table S2 Transport Clearance N = 1.45
    lcl_brain_rdva <- fixed(log(14.5))
    label("Brain metabolic clearance, remdesivir to GS-704277 (L/h)") # Table S3 mCLrdva = 14.5
    lcl_brain_amp <- fixed(log(1.45))
    label("Brain metabolic clearance, GS-704277 to nucleoside monophosphate (L/h)") # Table S3 mCLamp = 1.45
    lcl_brain_mpn <- fixed(log(2.9))
    label("Brain metabolic clearance, nucleoside monophosphate to GS-441524 (L/h)") # Table S3 mCLmpn = 2.9
    lcl_brain_nmp <- fixed(log(0.725))
    label("Brain metabolic clearance, GS-441524 to nucleoside monophosphate (L/h)") # Table S3 mCLnmp = 0.725
    lcl_brain_mptn <- fixed(log(14.5))
    label("Brain metabolic clearance, nucleoside monophosphate to GS-443902 (L/h)") # Table S3 mCLmptn = 14.5
    lcl_brain_tn <- fixed(log(0.044))
    label("Brain elimination clearance of GS-443902 (L/h)") # Table S3 eCLtn = 0.044

    # ---- GI (Table S2 and Table S3 row 'GI') ----
    lkp_gut <- fixed(log(1.09))
    label("GI intracellular:plasma partition coefficient of remdesivir (unitless)") # Table S2 Partition Coefficient RDV = 1.09
    lkp_gut_gs441524 <- fixed(log(0.81))
    label("GI intracellular:plasma partition coefficient of GS-441524 (unitless)") # Table S2 Partition Coefficient N = 0.81
    lps_gut_ew_iw <- fixed(log(10.3))
    label("GI extracellular-intracellular transport clearance of remdesivir (L/h)") # Table S2 Transport Clearance RDV = 10.3
    lps_gut_ew_iw_gs441524 <- fixed(log(1.14))
    label("GI extracellular-intracellular transport clearance of GS-441524 (L/h)") # Table S2 Transport Clearance N = 1.14
    lcl_gut_rdva <- fixed(log(11.4))
    label("GI metabolic clearance, remdesivir to GS-704277 (L/h)") # Table S3 mCLrdva = 11.4
    lcl_gut_amp <- fixed(log(1.14))
    label("GI metabolic clearance, GS-704277 to nucleoside monophosphate (L/h)") # Table S3 mCLamp = 1.14
    lcl_gut_mpn <- fixed(log(2.28))
    label("GI metabolic clearance, nucleoside monophosphate to GS-441524 (L/h)") # Table S3 mCLmpn = 2.28
    lcl_gut_nmp <- fixed(log(0.57))
    label("GI metabolic clearance, GS-441524 to nucleoside monophosphate (L/h)") # Table S3 mCLnmp = 0.57
    lcl_gut_mptn <- fixed(log(11.4))
    label("GI metabolic clearance, nucleoside monophosphate to GS-443902 (L/h)") # Table S3 mCLmptn = 11.4
    lcl_gut_tn <- fixed(log(0.034))
    label("GI elimination clearance of GS-443902 (L/h)") # Table S3 eCLtn = 0.034

    # ---- Heart (Table S2 and Table S3 row 'Heart') ----
    lkp_heart <- fixed(log(2.88))
    label("Heart intracellular:plasma partition coefficient of remdesivir (unitless)") # Table S2 Partition Coefficient RDV = 2.88
    lkp_heart_gs441524 <- fixed(log(0.76))
    label("Heart intracellular:plasma partition coefficient of GS-441524 (unitless)") # Table S2 Partition Coefficient N = 0.76
    lps_heart_ew_iw <- fixed(log(2.56))
    label("Heart extracellular-intracellular transport clearance of remdesivir (L/h)") # Table S2 Transport Clearance RDV = 2.56
    lps_heart_ew_iw_gs441524 <- fixed(log(0.32))
    label("Heart extracellular-intracellular transport clearance of GS-441524 (L/h)") # Table S2 Transport Clearance N = 0.32
    lcl_heart_rdva <- fixed(log(3.2))
    label("Heart metabolic clearance, remdesivir to GS-704277 (L/h)") # Table S3 mCLrdva = 3.2
    lcl_heart_amp <- fixed(log(0.32))
    label("Heart metabolic clearance, GS-704277 to nucleoside monophosphate (L/h)") # Table S3 mCLamp = 0.32
    lcl_heart_mpn <- fixed(log(0.64))
    label("Heart metabolic clearance, nucleoside monophosphate to GS-441524 (L/h)") # Table S3 mCLmpn = 0.64
    lcl_heart_nmp <- fixed(log(0.16))
    label("Heart metabolic clearance, GS-441524 to nucleoside monophosphate (L/h)") # Table S3 mCLnmp = 0.16
    lcl_heart_mptn <- fixed(log(3.2))
    label("Heart metabolic clearance, nucleoside monophosphate to GS-443902 (L/h)") # Table S3 mCLmptn = 3.2
    lcl_heart_tn <- fixed(log(0.0096))
    label("Heart elimination clearance of GS-443902 (L/h)") # Table S3 eCLtn = 0.0096

    # ---- Kidney (Table S2 and Table S3 row 'Kidney') ----
    lkp_kidney <- fixed(log(0.95))
    label("Kidney intracellular:plasma partition coefficient of remdesivir (unitless)") # Table S2 Partition Coefficient RDV = 0.95
    lkp_kidney_gs441524 <- fixed(log(0.8))
    label("Kidney intracellular:plasma partition coefficient of GS-441524 (unitless)") # Table S2 Partition Coefficient N = 0.8
    lps_kidney_ew_iw <- fixed(log(2.3))
    label("Kidney extracellular-intracellular transport clearance of remdesivir (L/h)") # Table S2 Transport Clearance RDV = 2.3
    lps_kidney_ew_iw_gs441524 <- fixed(log(0.25))
    label("Kidney extracellular-intracellular transport clearance of GS-441524 (L/h)") # Table S2 Transport Clearance N = 0.25
    lcl_kidney_rdva <- fixed(log(2.5))
    label("Kidney metabolic clearance, remdesivir to GS-704277 (L/h)") # Table S3 mCLrdva = 2.5
    lcl_kidney_amp <- fixed(log(0.25))
    label("Kidney metabolic clearance, GS-704277 to nucleoside monophosphate (L/h)") # Table S3 mCLamp = 0.25
    lcl_kidney_mpn <- fixed(log(0.5))
    label("Kidney metabolic clearance, nucleoside monophosphate to GS-441524 (L/h)") # Table S3 mCLmpn = 0.5
    lcl_kidney_nmp <- fixed(log(0.125))
    label("Kidney metabolic clearance, GS-441524 to nucleoside monophosphate (L/h)") # Table S3 mCLnmp = 0.125
    lcl_kidney_mptn <- fixed(log(2.5))
    label("Kidney metabolic clearance, nucleoside monophosphate to GS-443902 (L/h)") # Table S3 mCLmptn = 2.5
    lcl_kidney_tn <- fixed(log(0.0075))
    label("Kidney elimination clearance of GS-443902 (L/h)") # Table S3 eCLtn = 0.0075

    # ---- Liver (Table S2 and Table S3 row 'Liver') ----
    lkp_liver <- fixed(log(1.21))
    label("Liver intracellular:plasma partition coefficient of remdesivir (unitless)") # Table S2 Partition Coefficient RDV = 1.21
    lkp_liver_gs441524 <- fixed(log(0.78))
    label("Liver intracellular:plasma partition coefficient of GS-441524 (unitless)") # Table S2 Partition Coefficient N = 0.78
    lps_liver_ew_iw <- fixed(log(14.3))
    label("Liver extracellular-intracellular transport clearance of remdesivir (L/h)") # Table S2 Transport Clearance RDV = 14.3
    lps_liver_ew_iw_gs441524 <- fixed(log(1.59))
    label("Liver extracellular-intracellular transport clearance of GS-441524 (L/h)") # Table S2 Transport Clearance N = 1.59
    lcl_liver_rdva <- fixed(log(15.9))
    label("Liver metabolic clearance, remdesivir to GS-704277 (L/h)") # Table S3 mCLrdva = 15.9
    lcl_liver_amp <- fixed(log(1.59))
    label("Liver metabolic clearance, GS-704277 to nucleoside monophosphate (L/h)") # Table S3 mCLamp = 1.59
    lcl_liver_mpn <- fixed(log(3.18))
    label("Liver metabolic clearance, nucleoside monophosphate to GS-441524 (L/h)") # Table S3 mCLmpn = 3.18
    lcl_liver_nmp <- fixed(log(0.795))
    label("Liver metabolic clearance, GS-441524 to nucleoside monophosphate (L/h)") # Table S3 mCLnmp = 0.795
    lcl_liver_mptn <- fixed(log(15.9))
    label("Liver metabolic clearance, nucleoside monophosphate to GS-443902 (L/h)") # Table S3 mCLmptn = 15.9
    lcl_liver_tn <- fixed(log(0.048))
    label("Liver elimination clearance of GS-443902 (L/h)") # Table S3 eCLtn = 0.048

    # ---- Lung (Table S2 and Table S3 row 'Lung') ----
    lkp_lung <- fixed(log(0.32))
    label("Lung intracellular:plasma partition coefficient of remdesivir (unitless)") # Table S2 Partition Coefficient RDV = 0.32
    lkp_lung_gs441524 <- fixed(log(0.84))
    label("Lung intracellular:plasma partition coefficient of GS-441524 (unitless)") # Table S2 Partition Coefficient N = 0.84
    lps_lung_ew_iw <- fixed(log(2.5))
    label("Lung extracellular-intracellular transport clearance of remdesivir (L/h)") # Table S2 Transport Clearance RDV = 2.5
    lps_lung_ew_iw_gs441524 <- fixed(log(0.28))
    label("Lung extracellular-intracellular transport clearance of GS-441524 (L/h)") # Table S2 Transport Clearance N = 0.28
    lcl_lung_rdva <- fixed(log(2.8))
    label("Lung metabolic clearance, remdesivir to GS-704277 (L/h)") # Table S3 mCLrdva = 2.8
    lcl_lung_amp <- fixed(log(0.28))
    label("Lung metabolic clearance, GS-704277 to nucleoside monophosphate (L/h)") # Table S3 mCLamp = 0.28
    lcl_lung_mpn <- fixed(log(0.56))
    label("Lung metabolic clearance, nucleoside monophosphate to GS-441524 (L/h)") # Table S3 mCLmpn = 0.56
    lcl_lung_nmp <- fixed(log(0.14))
    label("Lung metabolic clearance, GS-441524 to nucleoside monophosphate (L/h)") # Table S3 mCLnmp = 0.14
    lcl_lung_mptn <- fixed(log(2.8))
    label("Lung metabolic clearance, nucleoside monophosphate to GS-443902 (L/h)") # Table S3 mCLmptn = 2.8
    lcl_lung_tn <- fixed(log(0.0084))
    label("Lung elimination clearance of GS-443902 (L/h)") # Table S3 eCLtn = 0.0084

    # ---- Muscle (Table S2 and Table S3 row 'Muscle') ----
    lkp_muscle <- fixed(log(1.35))
    label("Muscle intracellular:plasma partition coefficient of remdesivir (unitless)") # Table S2 Partition Coefficient RDV = 1.35
    lkp_muscle_gs441524 <- fixed(log(0.84))
    label("Muscle intracellular:plasma partition coefficient of GS-441524 (unitless)") # Table S2 Partition Coefficient N = 0.84
    lps_muscle_ew_iw <- fixed(log(246.2))
    label("Muscle extracellular-intracellular transport clearance of remdesivir (L/h)") # Table S2 Transport Clearance RDV = 246.2
    lps_muscle_ew_iw_gs441524 <- fixed(log(27.36))
    label("Muscle extracellular-intracellular transport clearance of GS-441524 (L/h)") # Table S2 Transport Clearance N = 27.36
    lcl_muscle_rdva <- fixed(log(273.6))
    label("Muscle metabolic clearance, remdesivir to GS-704277 (L/h)") # Table S3 mCLrdva = 273.6
    lcl_muscle_amp <- fixed(log(27.36))
    label("Muscle metabolic clearance, GS-704277 to nucleoside monophosphate (L/h)") # Table S3 mCLamp = 27.36
    lcl_muscle_mpn <- fixed(log(54.72))
    label("Muscle metabolic clearance, nucleoside monophosphate to GS-441524 (L/h)") # Table S3 mCLmpn = 54.72
    lcl_muscle_nmp <- fixed(log(13.68))
    label("Muscle metabolic clearance, GS-441524 to nucleoside monophosphate (L/h)") # Table S3 mCLnmp = 13.68
    lcl_muscle_mptn <- fixed(log(273.6))
    label("Muscle metabolic clearance, nucleoside monophosphate to GS-443902 (L/h)") # Table S3 mCLmptn = 273.6
    lcl_muscle_tn <- fixed(log(0.82))
    label("Muscle elimination clearance of GS-443902 (L/h)") # Table S3 eCLtn = 0.82

    # ---- Rest of Body (Table S2 and Table S3 row 'Rest of Body') ----
    lkp_remainder <- fixed(log(1.9))
    label("Rest of Body intracellular:plasma partition coefficient of remdesivir (unitless)") # Table S2 Partition Coefficient RDV = 1.9
    lkp_remainder_gs441524 <- fixed(log(0.74))
    label("Rest of Body intracellular:plasma partition coefficient of GS-441524 (unitless)") # Table S2 Partition Coefficient N = 0.74
    lps_remainder_ew_iw <- fixed(log(9))
    label("Rest of Body extracellular-intracellular transport clearance of remdesivir (L/h)") # Table S2 Transport Clearance RDV = 9
    lps_remainder_ew_iw_gs441524 <- fixed(log(1))
    label("Rest of Body extracellular-intracellular transport clearance of GS-441524 (L/h)") # Table S2 Transport Clearance N = 1
    lcl_remainder_rdva <- fixed(log(10))
    label("Rest of Body metabolic clearance, remdesivir to GS-704277 (L/h)") # Table S3 mCLrdva = 10
    lcl_remainder_amp <- fixed(log(1))
    label("Rest of Body metabolic clearance, GS-704277 to nucleoside monophosphate (L/h)") # Table S3 mCLamp = 1
    lcl_remainder_mpn <- fixed(log(2))
    label("Rest of Body metabolic clearance, nucleoside monophosphate to GS-441524 (L/h)") # Table S3 mCLmpn = 2
    lcl_remainder_nmp <- fixed(log(0.5))
    label("Rest of Body metabolic clearance, GS-441524 to nucleoside monophosphate (L/h)") # Table S3 mCLnmp = 0.5
    lcl_remainder_mptn <- fixed(log(10))
    label("Rest of Body metabolic clearance, nucleoside monophosphate to GS-443902 (L/h)") # Table S3 mCLmptn = 10
    lcl_remainder_tn <- fixed(log(0.03))
    label("Rest of Body elimination clearance of GS-443902 (L/h)") # Table S3 eCLtn = 0.03

    # ---- Skin (Table S2 and Table S3 row 'Skin') ----
    lkp_skin <- fixed(log(1.7))
    label("Skin intracellular:plasma partition coefficient of remdesivir (unitless)") # Table S2 Partition Coefficient RDV = 1.7
    lkp_skin_gs441524 <- fixed(log(0.81))
    label("Skin intracellular:plasma partition coefficient of GS-441524 (unitless)") # Table S2 Partition Coefficient N = 0.81
    lps_skin_ew_iw <- fixed(log(22.2))
    label("Skin extracellular-intracellular transport clearance of remdesivir (L/h)") # Table S2 Transport Clearance RDV = 22.2
    lps_skin_ew_iw_gs441524 <- fixed(log(2.47))
    label("Skin extracellular-intracellular transport clearance of GS-441524 (L/h)") # Table S2 Transport Clearance N = 2.47
    lcl_skin_rdva <- fixed(log(24.7))
    label("Skin metabolic clearance, remdesivir to GS-704277 (L/h)") # Table S3 mCLrdva = 24.7
    lcl_skin_amp <- fixed(log(2.47))
    label("Skin metabolic clearance, GS-704277 to nucleoside monophosphate (L/h)") # Table S3 mCLamp = 2.47
    lcl_skin_mpn <- fixed(log(4.94))
    label("Skin metabolic clearance, nucleoside monophosphate to GS-441524 (L/h)") # Table S3 mCLmpn = 4.94
    lcl_skin_nmp <- fixed(log(1.24))
    label("Skin metabolic clearance, GS-441524 to nucleoside monophosphate (L/h)") # Table S3 mCLnmp = 1.24
    lcl_skin_mptn <- fixed(log(24.7))
    label("Skin metabolic clearance, nucleoside monophosphate to GS-443902 (L/h)") # Table S3 mCLmptn = 24.7
    lcl_skin_tn <- fixed(log(0.074))
    label("Skin elimination clearance of GS-443902 (L/h)") # Table S3 eCLtn = 0.074

    # ---- Spleen (Table S2 and Table S3 row 'Spleen') ----
    lkp_spleen <- fixed(log(0.41))
    label("Spleen intracellular:plasma partition coefficient of remdesivir (unitless)") # Table S2 Partition Coefficient RDV = 0.41
    lkp_spleen_gs441524 <- fixed(log(0.81))
    label("Spleen intracellular:plasma partition coefficient of GS-441524 (unitless)") # Table S2 Partition Coefficient N = 0.81
    lps_spleen_ew_iw <- fixed(log(1))
    label("Spleen extracellular-intracellular transport clearance of remdesivir (L/h)") # Table S2 Transport Clearance RDV = 1
    lps_spleen_ew_iw_gs441524 <- fixed(log(0.11))
    label("Spleen extracellular-intracellular transport clearance of GS-441524 (L/h)") # Table S2 Transport Clearance N = 0.11
    lcl_spleen_rdva <- fixed(log(1.1))
    label("Spleen metabolic clearance, remdesivir to GS-704277 (L/h)") # Table S3 mCLrdva = 1.1
    lcl_spleen_amp <- fixed(log(0.11))
    label("Spleen metabolic clearance, GS-704277 to nucleoside monophosphate (L/h)") # Table S3 mCLamp = 0.11
    lcl_spleen_mpn <- fixed(log(0.22))
    label("Spleen metabolic clearance, nucleoside monophosphate to GS-441524 (L/h)") # Table S3 mCLmpn = 0.22
    lcl_spleen_nmp <- fixed(log(0.055))
    label("Spleen metabolic clearance, GS-441524 to nucleoside monophosphate (L/h)") # Table S3 mCLnmp = 0.055
    lcl_spleen_mptn <- fixed(log(1.1))
    label("Spleen metabolic clearance, nucleoside monophosphate to GS-443902 (L/h)") # Table S3 mCLmptn = 1.1
    lcl_spleen_tn <- fixed(log(0.0033))
    label("Spleen elimination clearance of GS-443902 (L/h)") # Table S3 eCLtn = 0.0033

    # =================================================================
    # MONTE-CARLO VARIABILITY -- the paper does not estimate
    # between-subject variability; every figure is a 500-replicate
    # Monte-Carlo simulation with a 20% CV on a named parameter subset
    # (Methods 'Model performance'; Results; Figure 3-5 captions):
    #   Figure 3, S1, S2 (plasma): all eight forcing-function parameters;
    #   Figure 4 (PBMC): tKrdvpbmc and eKtnpbmc;
    #   Figure 5, S5 (lung): tCLrdvlu and eCLtnluic.
    # The distribution is not stated; it is encoded here as log-normal,
    # omega^2 = log(1 + 0.2^2) = 0.0392207. The subsets were applied one
    # figure at a time, so simulating all twelve etas together is broader
    # than any single published figure (see the vignette).
    # =================================================================
    etalcl ~ fixed(0.0392207)
    etalvc ~ fixed(0.0392207)
    etalk12 ~ fixed(0.0392207)
    etalk21 ~ fixed(0.0392207)
    etalk_gs704277_form ~ fixed(0.0392207)
    etalkel_gs704277 ~ fixed(0.0392207)
    etalk_gs441524_form ~ fixed(0.0392207)
    etalkel_gs441524 ~ fixed(0.0392207)
    etalkin_pbmc ~ fixed(0.0392207)
    etalk_tn_pbmc ~ fixed(0.0392207)
    etalps_lung_ew_iw ~ fixed(0.0392207)
    etalcl_lung_tn ~ fixed(0.0392207)

    # Residual error: the forcing function was fitted with an additive
    # error model (Methods) but no magnitude is reported, so the additive
    # SDs are fixed to zero.
    addSd <- fixed(0)
    label("Additive residual error, plasma remdesivir; not reported (mg/L)")
    addSd_gs704277 <- fixed(0)
    label("Additive residual error, plasma GS-704277; not reported (mg/L)")
    addSd_gs441524 <- fixed(0)
    label("Additive residual error, plasma GS-441524; not reported (mg/L)")
  })
  model({
    # ---------------- Forcing function (Table S1) ----------------
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    kel <- cl / vc
    k_gs704277_form <- exp(lk_gs704277_form + etalk_gs704277_form)
    kel_gs704277 <- exp(lkel_gs704277 + etalkel_gs704277)
    k_gs441524_form <- exp(lk_gs441524_form + etalk_gs441524_form)
    kel_gs441524 <- exp(lkel_gs441524 + etalkel_gs441524)

    # ---------------- PBMC module (Tables S2, S3) ----------------
    kin_pbmc <- exp(lkin_pbmc + etalkin_pbmc)
    kin_pbmc_gs441524 <- exp(lkin_pbmc_gs441524)
    kp_pbmc <- exp(lkp_pbmc)
    kp_pbmc_gs441524 <- exp(lkp_pbmc_gs441524)
    k_rdva_pbmc <- exp(lk_rdva_pbmc)
    k_amp_pbmc <- exp(lk_amp_pbmc)
    k_mpn_pbmc <- exp(lk_mpn_pbmc)
    k_nmp_pbmc <- exp(lk_nmp_pbmc)
    k_mptn_pbmc <- exp(lk_mptn_pbmc)
    k_tn_pbmc <- exp(lk_tn_pbmc + etalk_tn_pbmc)

    # ---------------- Physiology and tissue parameters ----------------
    # Plasma flows (L/h), Table S2 'Plasma flow rate' column (PK-Sim, 80 kg
    # White male, blood flows converted to plasma with hematocrit 0.45). The
    # lung receives the whole cardiac output (Table S2 footnote '#').
    q_adipose <- 12.42 # Table S2 Adipose
    q_bone <- 8.91 # Table S2 Bone
    q_brain <- 21.06 # Table S2 Brain
    q_gut <- 26.19 # Table S2 GI
    q_heart <- 7.02 # Table S2 Heart
    q_kidney <- 35.64 # Table S2 Kidney
    q_liver <- 11.34 # Table S2 Liver
    q_muscle <- 30.78 # Table S2 Muscle
    q_remainder <- 1.89 # Table S2 Rest of Body
    q_skin <- 8.91 # Table S2 Skin
    q_spleen <- 4.59 # Table S2 Spleen
    qc <- 168.75 # Table S2 Lung / Arterial Plasma / Venous Plasma 168.75 (cardiac output)

    # Extracellular (is_) and intracellular (int_) volumes (L), Table S2.
    v_is_adipose <- 3.62 # Table S2 Adipose Extracellular
    v_int_adipose <- 17.38 # Table S2 Adipose Intracellular
    v_is_bone <- 1.38 # Table S2 Bone Extracellular
    v_int_bone <- 10.34 # Table S2 Bone Intracellular
    v_is_brain <- 0.039 # Table S2 Brain Extracellular
    v_int_brain <- 1.45 # Table S2 Brain Intracellular
    v_is_gut <- 0.144 # Table S2 GI Extracellular
    v_int_gut <- 1.14 # Table S2 GI Intracellular
    v_is_heart <- 0.075 # Table S2 Heart Extracellular
    v_int_heart <- 0.32 # Table S2 Heart Intracellular
    v_is_kidney <- 0.143 # Table S2 Kidney Extracellular
    v_int_kidney <- 0.25 # Table S2 Kidney Intracellular
    v_is_liver <- 0.6 # Table S2 Liver Extracellular
    v_int_liver <- 1.59 # Table S2 Liver Intracellular
    v_is_lung <- 0.615 # Table S2 Lung Extracellular
    v_int_lung <- 0.28 # Table S2 Lung Intracellular
    v_is_muscle <- 5.89 # Table S2 Muscle Extracellular
    v_int_muscle <- 27.36 # Table S2 Muscle Intracellular
    v_is_remainder <- 0.22 # Table S2 Rest of Body Extracellular
    v_int_remainder <- 1 # Table S2 Rest of Body Intracellular
    v_is_skin <- 1.24 # Table S2 Skin Extracellular
    v_int_skin <- 2.47 # Table S2 Skin Intracellular
    v_is_spleen <- 0.042 # Table S2 Spleen Extracellular 0.042 (deposited code: 0.07; see vignette)
    v_int_spleen <- 0.11 # Table S2 Spleen Intracellular
    v_arterial <- 0.23 # Table S2 Arterial Plasma volume (footnote '^')

    # Back-transformed tissue parameters
    kp_adipose <- exp(lkp_adipose)
    kp_adipose_gs441524 <- exp(lkp_adipose_gs441524)
    ps_adipose_ew_iw <- exp(lps_adipose_ew_iw)
    ps_adipose_ew_iw_gs441524 <- exp(lps_adipose_ew_iw_gs441524)
    cl_adipose_rdva <- exp(lcl_adipose_rdva)
    cl_adipose_amp <- exp(lcl_adipose_amp)
    cl_adipose_mpn <- exp(lcl_adipose_mpn)
    cl_adipose_nmp <- exp(lcl_adipose_nmp)
    cl_adipose_mptn <- exp(lcl_adipose_mptn)
    cl_adipose_tn <- exp(lcl_adipose_tn)
    kp_bone <- exp(lkp_bone)
    kp_bone_gs441524 <- exp(lkp_bone_gs441524)
    ps_bone_ew_iw <- exp(lps_bone_ew_iw)
    ps_bone_ew_iw_gs441524 <- exp(lps_bone_ew_iw_gs441524)
    cl_bone_rdva <- exp(lcl_bone_rdva)
    cl_bone_amp <- exp(lcl_bone_amp)
    cl_bone_mpn <- exp(lcl_bone_mpn)
    cl_bone_nmp <- exp(lcl_bone_nmp)
    cl_bone_mptn <- exp(lcl_bone_mptn)
    cl_bone_tn <- exp(lcl_bone_tn)
    kp_brain <- exp(lkp_brain)
    kp_brain_gs441524 <- exp(lkp_brain_gs441524)
    ps_brain_ew_iw <- exp(lps_brain_ew_iw)
    ps_brain_ew_iw_gs441524 <- exp(lps_brain_ew_iw_gs441524)
    cl_brain_rdva <- exp(lcl_brain_rdva)
    cl_brain_amp <- exp(lcl_brain_amp)
    cl_brain_mpn <- exp(lcl_brain_mpn)
    cl_brain_nmp <- exp(lcl_brain_nmp)
    cl_brain_mptn <- exp(lcl_brain_mptn)
    cl_brain_tn <- exp(lcl_brain_tn)
    kp_gut <- exp(lkp_gut)
    kp_gut_gs441524 <- exp(lkp_gut_gs441524)
    ps_gut_ew_iw <- exp(lps_gut_ew_iw)
    ps_gut_ew_iw_gs441524 <- exp(lps_gut_ew_iw_gs441524)
    cl_gut_rdva <- exp(lcl_gut_rdva)
    cl_gut_amp <- exp(lcl_gut_amp)
    cl_gut_mpn <- exp(lcl_gut_mpn)
    cl_gut_nmp <- exp(lcl_gut_nmp)
    cl_gut_mptn <- exp(lcl_gut_mptn)
    cl_gut_tn <- exp(lcl_gut_tn)
    kp_heart <- exp(lkp_heart)
    kp_heart_gs441524 <- exp(lkp_heart_gs441524)
    ps_heart_ew_iw <- exp(lps_heart_ew_iw)
    ps_heart_ew_iw_gs441524 <- exp(lps_heart_ew_iw_gs441524)
    cl_heart_rdva <- exp(lcl_heart_rdva)
    cl_heart_amp <- exp(lcl_heart_amp)
    cl_heart_mpn <- exp(lcl_heart_mpn)
    cl_heart_nmp <- exp(lcl_heart_nmp)
    cl_heart_mptn <- exp(lcl_heart_mptn)
    cl_heart_tn <- exp(lcl_heart_tn)
    kp_kidney <- exp(lkp_kidney)
    kp_kidney_gs441524 <- exp(lkp_kidney_gs441524)
    ps_kidney_ew_iw <- exp(lps_kidney_ew_iw)
    ps_kidney_ew_iw_gs441524 <- exp(lps_kidney_ew_iw_gs441524)
    cl_kidney_rdva <- exp(lcl_kidney_rdva)
    cl_kidney_amp <- exp(lcl_kidney_amp)
    cl_kidney_mpn <- exp(lcl_kidney_mpn)
    cl_kidney_nmp <- exp(lcl_kidney_nmp)
    cl_kidney_mptn <- exp(lcl_kidney_mptn)
    cl_kidney_tn <- exp(lcl_kidney_tn)
    kp_liver <- exp(lkp_liver)
    kp_liver_gs441524 <- exp(lkp_liver_gs441524)
    ps_liver_ew_iw <- exp(lps_liver_ew_iw)
    ps_liver_ew_iw_gs441524 <- exp(lps_liver_ew_iw_gs441524)
    cl_liver_rdva <- exp(lcl_liver_rdva)
    cl_liver_amp <- exp(lcl_liver_amp)
    cl_liver_mpn <- exp(lcl_liver_mpn)
    cl_liver_nmp <- exp(lcl_liver_nmp)
    cl_liver_mptn <- exp(lcl_liver_mptn)
    cl_liver_tn <- exp(lcl_liver_tn)
    kp_lung <- exp(lkp_lung)
    kp_lung_gs441524 <- exp(lkp_lung_gs441524)
    ps_lung_ew_iw <- exp(lps_lung_ew_iw + etalps_lung_ew_iw)
    ps_lung_ew_iw_gs441524 <- exp(lps_lung_ew_iw_gs441524)
    cl_lung_rdva <- exp(lcl_lung_rdva)
    cl_lung_amp <- exp(lcl_lung_amp)
    cl_lung_mpn <- exp(lcl_lung_mpn)
    cl_lung_nmp <- exp(lcl_lung_nmp)
    cl_lung_mptn <- exp(lcl_lung_mptn)
    cl_lung_tn <- exp(lcl_lung_tn + etalcl_lung_tn)
    kp_muscle <- exp(lkp_muscle)
    kp_muscle_gs441524 <- exp(lkp_muscle_gs441524)
    ps_muscle_ew_iw <- exp(lps_muscle_ew_iw)
    ps_muscle_ew_iw_gs441524 <- exp(lps_muscle_ew_iw_gs441524)
    cl_muscle_rdva <- exp(lcl_muscle_rdva)
    cl_muscle_amp <- exp(lcl_muscle_amp)
    cl_muscle_mpn <- exp(lcl_muscle_mpn)
    cl_muscle_nmp <- exp(lcl_muscle_nmp)
    cl_muscle_mptn <- exp(lcl_muscle_mptn)
    cl_muscle_tn <- exp(lcl_muscle_tn)
    kp_remainder <- exp(lkp_remainder)
    kp_remainder_gs441524 <- exp(lkp_remainder_gs441524)
    ps_remainder_ew_iw <- exp(lps_remainder_ew_iw)
    ps_remainder_ew_iw_gs441524 <- exp(lps_remainder_ew_iw_gs441524)
    cl_remainder_rdva <- exp(lcl_remainder_rdva)
    cl_remainder_amp <- exp(lcl_remainder_amp)
    cl_remainder_mpn <- exp(lcl_remainder_mpn)
    cl_remainder_nmp <- exp(lcl_remainder_nmp)
    cl_remainder_mptn <- exp(lcl_remainder_mptn)
    cl_remainder_tn <- exp(lcl_remainder_tn)
    kp_skin <- exp(lkp_skin)
    kp_skin_gs441524 <- exp(lkp_skin_gs441524)
    ps_skin_ew_iw <- exp(lps_skin_ew_iw)
    ps_skin_ew_iw_gs441524 <- exp(lps_skin_ew_iw_gs441524)
    cl_skin_rdva <- exp(lcl_skin_rdva)
    cl_skin_amp <- exp(lcl_skin_amp)
    cl_skin_mpn <- exp(lcl_skin_mpn)
    cl_skin_nmp <- exp(lcl_skin_nmp)
    cl_skin_mptn <- exp(lcl_skin_mptn)
    cl_skin_tn <- exp(lcl_skin_tn)
    kp_spleen <- exp(lkp_spleen)
    kp_spleen_gs441524 <- exp(lkp_spleen_gs441524)
    ps_spleen_ew_iw <- exp(lps_spleen_ew_iw)
    ps_spleen_ew_iw_gs441524 <- exp(lps_spleen_ew_iw_gs441524)
    cl_spleen_rdva <- exp(lcl_spleen_rdva)
    cl_spleen_amp <- exp(lcl_spleen_amp)
    cl_spleen_mpn <- exp(lcl_spleen_mpn)
    cl_spleen_nmp <- exp(lcl_spleen_nmp)
    cl_spleen_mptn <- exp(lcl_spleen_mptn)
    cl_spleen_tn <- exp(lcl_spleen_tn)

    # Tissue concentrations (mg/L)
    Cis_adipose <- is_adipose / v_is_adipose
    Cint_adipose <- int_adipose / v_int_adipose
    Cint_adipose_gs704277 <- int_adipose_gs704277 / v_int_adipose
    Cint_adipose_gs441524mp <- int_adipose_gs441524mp / v_int_adipose
    Cis_adipose_gs441524 <- is_adipose_gs441524 / v_is_adipose
    Cint_adipose_gs441524 <- int_adipose_gs441524 / v_int_adipose
    Cint_adipose_gs443902 <- int_adipose_gs443902 / v_int_adipose
    Cis_bone <- is_bone / v_is_bone
    Cint_bone <- int_bone / v_int_bone
    Cint_bone_gs704277 <- int_bone_gs704277 / v_int_bone
    Cint_bone_gs441524mp <- int_bone_gs441524mp / v_int_bone
    Cis_bone_gs441524 <- is_bone_gs441524 / v_is_bone
    Cint_bone_gs441524 <- int_bone_gs441524 / v_int_bone
    Cint_bone_gs443902 <- int_bone_gs443902 / v_int_bone
    Cis_brain <- is_brain / v_is_brain
    Cint_brain <- int_brain / v_int_brain
    Cint_brain_gs704277 <- int_brain_gs704277 / v_int_brain
    Cint_brain_gs441524mp <- int_brain_gs441524mp / v_int_brain
    Cis_brain_gs441524 <- is_brain_gs441524 / v_is_brain
    Cint_brain_gs441524 <- int_brain_gs441524 / v_int_brain
    Cint_brain_gs443902 <- int_brain_gs443902 / v_int_brain
    Cis_gut <- is_gut / v_is_gut
    Cint_gut <- int_gut / v_int_gut
    Cint_gut_gs704277 <- int_gut_gs704277 / v_int_gut
    Cint_gut_gs441524mp <- int_gut_gs441524mp / v_int_gut
    Cis_gut_gs441524 <- is_gut_gs441524 / v_is_gut
    Cint_gut_gs441524 <- int_gut_gs441524 / v_int_gut
    Cint_gut_gs443902 <- int_gut_gs443902 / v_int_gut
    Cis_heart <- is_heart / v_is_heart
    Cint_heart <- int_heart / v_int_heart
    Cint_heart_gs704277 <- int_heart_gs704277 / v_int_heart
    Cint_heart_gs441524mp <- int_heart_gs441524mp / v_int_heart
    Cis_heart_gs441524 <- is_heart_gs441524 / v_is_heart
    Cint_heart_gs441524 <- int_heart_gs441524 / v_int_heart
    Cint_heart_gs443902 <- int_heart_gs443902 / v_int_heart
    Cis_kidney <- is_kidney / v_is_kidney
    Cint_kidney <- int_kidney / v_int_kidney
    Cint_kidney_gs704277 <- int_kidney_gs704277 / v_int_kidney
    Cint_kidney_gs441524mp <- int_kidney_gs441524mp / v_int_kidney
    Cis_kidney_gs441524 <- is_kidney_gs441524 / v_is_kidney
    Cint_kidney_gs441524 <- int_kidney_gs441524 / v_int_kidney
    Cint_kidney_gs443902 <- int_kidney_gs443902 / v_int_kidney
    Cis_liver <- is_liver / v_is_liver
    Cint_liver <- int_liver / v_int_liver
    Cint_liver_gs704277 <- int_liver_gs704277 / v_int_liver
    Cint_liver_gs441524mp <- int_liver_gs441524mp / v_int_liver
    Cis_liver_gs441524 <- is_liver_gs441524 / v_is_liver
    Cint_liver_gs441524 <- int_liver_gs441524 / v_int_liver
    Cint_liver_gs443902 <- int_liver_gs443902 / v_int_liver
    Cis_lung <- is_lung / v_is_lung
    Cint_lung <- int_lung / v_int_lung
    Cint_lung_gs704277 <- int_lung_gs704277 / v_int_lung
    Cint_lung_gs441524mp <- int_lung_gs441524mp / v_int_lung
    Cis_lung_gs441524 <- is_lung_gs441524 / v_is_lung
    Cint_lung_gs441524 <- int_lung_gs441524 / v_int_lung
    Cint_lung_gs443902 <- int_lung_gs443902 / v_int_lung
    Cis_muscle <- is_muscle / v_is_muscle
    Cint_muscle <- int_muscle / v_int_muscle
    Cint_muscle_gs704277 <- int_muscle_gs704277 / v_int_muscle
    Cint_muscle_gs441524mp <- int_muscle_gs441524mp / v_int_muscle
    Cis_muscle_gs441524 <- is_muscle_gs441524 / v_is_muscle
    Cint_muscle_gs441524 <- int_muscle_gs441524 / v_int_muscle
    Cint_muscle_gs443902 <- int_muscle_gs443902 / v_int_muscle
    Cis_remainder <- is_remainder / v_is_remainder
    Cint_remainder <- int_remainder / v_int_remainder
    Cint_remainder_gs704277 <- int_remainder_gs704277 / v_int_remainder
    Cint_remainder_gs441524mp <- int_remainder_gs441524mp / v_int_remainder
    Cis_remainder_gs441524 <- is_remainder_gs441524 / v_is_remainder
    Cint_remainder_gs441524 <- int_remainder_gs441524 / v_int_remainder
    Cint_remainder_gs443902 <- int_remainder_gs443902 / v_int_remainder
    Cis_skin <- is_skin / v_is_skin
    Cint_skin <- int_skin / v_int_skin
    Cint_skin_gs704277 <- int_skin_gs704277 / v_int_skin
    Cint_skin_gs441524mp <- int_skin_gs441524mp / v_int_skin
    Cis_skin_gs441524 <- is_skin_gs441524 / v_is_skin
    Cint_skin_gs441524 <- int_skin_gs441524 / v_int_skin
    Cint_skin_gs443902 <- int_skin_gs443902 / v_int_skin
    Cis_spleen <- is_spleen / v_is_spleen
    Cint_spleen <- int_spleen / v_int_spleen
    Cint_spleen_gs704277 <- int_spleen_gs704277 / v_int_spleen
    Cint_spleen_gs441524mp <- int_spleen_gs441524mp / v_int_spleen
    Cis_spleen_gs441524 <- is_spleen_gs441524 / v_is_spleen
    Cint_spleen_gs441524 <- int_spleen_gs441524 / v_int_spleen
    Cint_spleen_gs443902 <- int_spleen_gs443902 / v_int_spleen
    Cis_lung_gs704277 <- is_lung_gs704277 / v_is_lung

    # ---------------- Plasma and PBMC concentrations ----------------
    # Venous plasma remdesivir (mg/L). central_gs704277 and
    # central_gs441524 are concentration states (mg/L): the forcing
    # function writes both metabolites directly in concentration, with
    # no volume (deposited code, 'A model' and 'N model').
    Cc <- central / vc
    Cc_gs704277 <- central_gs704277
    Cc_gs441524 <- central_gs441524
    Carterial <- arterial / v_arterial
    Carterial_gs704277 <- arterial_gs704277 / v_arterial
    Carterial_gs441524 <- arterial_gs441524 / v_arterial

    # ---------------- ODEs: forcing function (venous plasma) ----------------
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_gs704277) <- k_gs704277_form * Cc - kel_gs704277 * central_gs704277
    d/dt(central_gs441524) <- k_gs441524_form * central_gs704277 - kel_gs441524 * central_gs441524

    # ---------------- ODEs: arterial plasma (amounts) ----------------
    # Arterial plasma is fed by the lung extracellular outflow at the
    # cardiac output.
    d/dt(arterial) <- qc * Cis_lung - qc * Carterial
    d/dt(arterial_gs704277) <- qc * Cis_lung_gs704277 - qc * Carterial_gs704277
    d/dt(arterial_gs441524) <- qc * Cis_lung_gs441524 - qc * Carterial_gs441524

    # ---------------- ODEs: PBMC (concentrations, mg/L) ----------------
    # Driven by venous plasma; uptake does not deplete the forcing
    # function. Only remdesivir and GS-441524 cross the PBMC membrane.
    d/dt(pbmc) <- kin_pbmc * fu_plasma * (Cc - pbmc / kp_pbmc) - k_rdva_pbmc * pbmc
    d/dt(pbmc_gs704277) <- k_rdva_pbmc * pbmc - k_amp_pbmc * pbmc_gs704277
    d/dt(pbmc_gs441524mp) <- k_amp_pbmc * pbmc_gs704277 + k_nmp_pbmc * pbmc_gs441524 - (k_mpn_pbmc + k_mptn_pbmc) * pbmc_gs441524mp
    d/dt(pbmc_gs441524) <- kin_pbmc_gs441524 * fu_plasma_gs441524 * (Cc_gs441524 - pbmc_gs441524 / kp_pbmc_gs441524) + k_mpn_pbmc * pbmc_gs441524mp - k_nmp_pbmc * pbmc_gs441524
    d/dt(pbmc_gs443902) <- k_mptn_pbmc * pbmc_gs441524mp - k_tn_pbmc * pbmc_gs443902

    # ---------------- ODEs: tissues ----------------
    # Extracellular (is_<tissue>) and intracellular (int_<tissue>)
    # amounts (mg). Membrane flux of RDV and GS-441524 is
    # clin * fu * (C_extracellular - C_intracellular / kp) (Methods,
    # transport equation). Metabolic fluxes are clearance times
    # intracellular concentration.

    # ---- Adipose ----
    d/dt(is_adipose) <- q_adipose * Carterial - q_adipose * Cis_adipose - ps_adipose_ew_iw * fu_plasma * (Cis_adipose - Cint_adipose / kp_adipose)
    d/dt(int_adipose) <- ps_adipose_ew_iw * fu_plasma * (Cis_adipose - Cint_adipose / kp_adipose) - cl_adipose_rdva * Cint_adipose
    d/dt(int_adipose_gs704277) <- cl_adipose_rdva * Cint_adipose - cl_adipose_amp * Cint_adipose_gs704277
    d/dt(int_adipose_gs441524mp) <- cl_adipose_amp * Cint_adipose_gs704277 + cl_adipose_nmp * Cint_adipose_gs441524 - (cl_adipose_mpn + cl_adipose_mptn) * Cint_adipose_gs441524mp
    d/dt(is_adipose_gs441524) <- q_adipose * Carterial_gs441524 - q_adipose * Cis_adipose_gs441524 - ps_adipose_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_adipose_gs441524 - Cint_adipose_gs441524 / kp_adipose_gs441524)
    d/dt(int_adipose_gs441524) <- ps_adipose_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_adipose_gs441524 - Cint_adipose_gs441524 / kp_adipose_gs441524) + cl_adipose_mpn * Cint_adipose_gs441524mp - cl_adipose_nmp * Cint_adipose_gs441524
    d/dt(int_adipose_gs443902) <- cl_adipose_mptn * Cint_adipose_gs441524mp - cl_adipose_tn * Cint_adipose_gs443902

    # ---- Bone ----
    d/dt(is_bone) <- q_bone * Carterial - q_bone * Cis_bone - ps_bone_ew_iw * fu_plasma * (Cis_bone - Cint_bone / kp_bone)
    d/dt(int_bone) <- ps_bone_ew_iw * fu_plasma * (Cis_bone - Cint_bone / kp_bone) - cl_bone_rdva * Cint_bone
    d/dt(int_bone_gs704277) <- cl_bone_rdva * Cint_bone - cl_bone_amp * Cint_bone_gs704277
    d/dt(int_bone_gs441524mp) <- cl_bone_amp * Cint_bone_gs704277 + cl_bone_nmp * Cint_bone_gs441524 - (cl_bone_mpn + cl_bone_mptn) * Cint_bone_gs441524mp
    d/dt(is_bone_gs441524) <- q_bone * Carterial_gs441524 - q_bone * Cis_bone_gs441524 - ps_bone_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_bone_gs441524 - Cint_bone_gs441524 / kp_bone_gs441524)
    d/dt(int_bone_gs441524) <- ps_bone_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_bone_gs441524 - Cint_bone_gs441524 / kp_bone_gs441524) + cl_bone_mpn * Cint_bone_gs441524mp - cl_bone_nmp * Cint_bone_gs441524
    d/dt(int_bone_gs443902) <- cl_bone_mptn * Cint_bone_gs441524mp - cl_bone_tn * Cint_bone_gs443902

    # ---- Brain ----
    d/dt(is_brain) <- q_brain * Carterial - q_brain * Cis_brain - ps_brain_ew_iw * fu_plasma * (Cis_brain - Cint_brain / kp_brain)
    d/dt(int_brain) <- ps_brain_ew_iw * fu_plasma * (Cis_brain - Cint_brain / kp_brain) - cl_brain_rdva * Cint_brain
    d/dt(int_brain_gs704277) <- cl_brain_rdva * Cint_brain - cl_brain_amp * Cint_brain_gs704277
    d/dt(int_brain_gs441524mp) <- cl_brain_amp * Cint_brain_gs704277 + cl_brain_nmp * Cint_brain_gs441524 - (cl_brain_mpn + cl_brain_mptn) * Cint_brain_gs441524mp
    d/dt(is_brain_gs441524) <- q_brain * Carterial_gs441524 - q_brain * Cis_brain_gs441524 - ps_brain_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_brain_gs441524 - Cint_brain_gs441524 / kp_brain_gs441524)
    d/dt(int_brain_gs441524) <- ps_brain_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_brain_gs441524 - Cint_brain_gs441524 / kp_brain_gs441524) + cl_brain_mpn * Cint_brain_gs441524mp - cl_brain_nmp * Cint_brain_gs441524
    d/dt(int_brain_gs443902) <- cl_brain_mptn * Cint_brain_gs441524mp - cl_brain_tn * Cint_brain_gs443902

    # ---- GI ----
    d/dt(is_gut) <- q_gut * Carterial - q_gut * Cis_gut - ps_gut_ew_iw * fu_plasma * (Cis_gut - Cint_gut / kp_gut)
    d/dt(int_gut) <- ps_gut_ew_iw * fu_plasma * (Cis_gut - Cint_gut / kp_gut) - cl_gut_rdva * Cint_gut
    d/dt(int_gut_gs704277) <- cl_gut_rdva * Cint_gut - cl_gut_amp * Cint_gut_gs704277
    d/dt(int_gut_gs441524mp) <- cl_gut_amp * Cint_gut_gs704277 + cl_gut_nmp * Cint_gut_gs441524 - (cl_gut_mpn + cl_gut_mptn) * Cint_gut_gs441524mp
    d/dt(is_gut_gs441524) <- q_gut * Carterial_gs441524 - q_gut * Cis_gut_gs441524 - ps_gut_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_gut_gs441524 - Cint_gut_gs441524 / kp_gut_gs441524)
    d/dt(int_gut_gs441524) <- ps_gut_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_gut_gs441524 - Cint_gut_gs441524 / kp_gut_gs441524) + cl_gut_mpn * Cint_gut_gs441524mp - cl_gut_nmp * Cint_gut_gs441524
    d/dt(int_gut_gs443902) <- cl_gut_mptn * Cint_gut_gs441524mp - cl_gut_tn * Cint_gut_gs443902

    # ---- Heart ----
    d/dt(is_heart) <- q_heart * Carterial - q_heart * Cis_heart - ps_heart_ew_iw * fu_plasma * (Cis_heart - Cint_heart / kp_heart)
    d/dt(int_heart) <- ps_heart_ew_iw * fu_plasma * (Cis_heart - Cint_heart / kp_heart) - cl_heart_rdva * Cint_heart
    d/dt(int_heart_gs704277) <- cl_heart_rdva * Cint_heart - cl_heart_amp * Cint_heart_gs704277
    d/dt(int_heart_gs441524mp) <- cl_heart_amp * Cint_heart_gs704277 + cl_heart_nmp * Cint_heart_gs441524 - (cl_heart_mpn + cl_heart_mptn) * Cint_heart_gs441524mp
    d/dt(is_heart_gs441524) <- q_heart * Carterial_gs441524 - q_heart * Cis_heart_gs441524 - ps_heart_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_heart_gs441524 - Cint_heart_gs441524 / kp_heart_gs441524)
    d/dt(int_heart_gs441524) <- ps_heart_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_heart_gs441524 - Cint_heart_gs441524 / kp_heart_gs441524) + cl_heart_mpn * Cint_heart_gs441524mp - cl_heart_nmp * Cint_heart_gs441524
    d/dt(int_heart_gs443902) <- cl_heart_mptn * Cint_heart_gs441524mp - cl_heart_tn * Cint_heart_gs443902

    # ---- Kidney ----
    d/dt(is_kidney) <- q_kidney * Carterial - q_kidney * Cis_kidney - ps_kidney_ew_iw * fu_plasma * (Cis_kidney - Cint_kidney / kp_kidney)
    d/dt(int_kidney) <- ps_kidney_ew_iw * fu_plasma * (Cis_kidney - Cint_kidney / kp_kidney) - cl_kidney_rdva * Cint_kidney
    d/dt(int_kidney_gs704277) <- cl_kidney_rdva * Cint_kidney - cl_kidney_amp * Cint_kidney_gs704277
    d/dt(int_kidney_gs441524mp) <- cl_kidney_amp * Cint_kidney_gs704277 + cl_kidney_nmp * Cint_kidney_gs441524 - (cl_kidney_mpn + cl_kidney_mptn) * Cint_kidney_gs441524mp
    d/dt(is_kidney_gs441524) <- q_kidney * Carterial_gs441524 - q_kidney * Cis_kidney_gs441524 - ps_kidney_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_kidney_gs441524 - Cint_kidney_gs441524 / kp_kidney_gs441524)
    d/dt(int_kidney_gs441524) <- ps_kidney_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_kidney_gs441524 - Cint_kidney_gs441524 / kp_kidney_gs441524) + cl_kidney_mpn * Cint_kidney_gs441524mp - cl_kidney_nmp * Cint_kidney_gs441524
    d/dt(int_kidney_gs443902) <- cl_kidney_mptn * Cint_kidney_gs441524mp - cl_kidney_tn * Cint_kidney_gs443902

    # ---- Liver ----
    # Hepatic artery plus the gut and spleen outflows; the liver drains
    # (q_liver + q_gut + q_spleen).
    d/dt(is_liver) <- q_liver * Carterial + q_gut * Cis_gut + q_spleen * Cis_spleen - (q_liver + q_gut + q_spleen) * Cis_liver - ps_liver_ew_iw * fu_plasma * (Cis_liver - Cint_liver / kp_liver)
    d/dt(int_liver) <- ps_liver_ew_iw * fu_plasma * (Cis_liver - Cint_liver / kp_liver) - cl_liver_rdva * Cint_liver
    d/dt(int_liver_gs704277) <- cl_liver_rdva * Cint_liver - cl_liver_amp * Cint_liver_gs704277
    d/dt(int_liver_gs441524mp) <- cl_liver_amp * Cint_liver_gs704277 + cl_liver_nmp * Cint_liver_gs441524 - (cl_liver_mpn + cl_liver_mptn) * Cint_liver_gs441524mp
    d/dt(is_liver_gs441524) <- q_liver * Carterial_gs441524 + q_gut * Cis_gut_gs441524 + q_spleen * Cis_spleen_gs441524 - (q_liver + q_gut + q_spleen) * Cis_liver_gs441524 - ps_liver_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_liver_gs441524 - Cint_liver_gs441524 / kp_liver_gs441524)
    d/dt(int_liver_gs441524) <- ps_liver_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_liver_gs441524 - Cint_liver_gs441524 / kp_liver_gs441524) + cl_liver_mpn * Cint_liver_gs441524mp - cl_liver_nmp * Cint_liver_gs441524
    d/dt(int_liver_gs443902) <- cl_liver_mptn * Cint_liver_gs441524mp - cl_liver_tn * Cint_liver_gs443902

    # ---- Lung ----
    # Venous plasma (the forcing function) enters the lung extracellular
    # space at the cardiac output and leaves it to arterial plasma.
    d/dt(is_lung) <- qc * Cc - qc * Cis_lung - ps_lung_ew_iw * fu_plasma * (Cis_lung - Cint_lung / kp_lung)
    d/dt(int_lung) <- ps_lung_ew_iw * fu_plasma * (Cis_lung - Cint_lung / kp_lung) - cl_lung_rdva * Cint_lung
    d/dt(int_lung_gs704277) <- cl_lung_rdva * Cint_lung - cl_lung_amp * Cint_lung_gs704277
    d/dt(int_lung_gs441524mp) <- cl_lung_amp * Cint_lung_gs704277 + cl_lung_nmp * Cint_lung_gs441524 - (cl_lung_mpn + cl_lung_mptn) * Cint_lung_gs441524mp
    d/dt(is_lung_gs441524) <- qc * Cc_gs441524 - qc * Cis_lung_gs441524 - ps_lung_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_lung_gs441524 - Cint_lung_gs441524 / kp_lung_gs441524)
    d/dt(int_lung_gs441524) <- ps_lung_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_lung_gs441524 - Cint_lung_gs441524 / kp_lung_gs441524) + cl_lung_mpn * Cint_lung_gs441524mp - cl_lung_nmp * Cint_lung_gs441524
    d/dt(int_lung_gs443902) <- cl_lung_mptn * Cint_lung_gs441524mp - cl_lung_tn * Cint_lung_gs443902
    # GS-704277 in the lung extracellular space only relays venous
    # GS-704277 to arterial plasma; it has no transport into lung cells.
    d/dt(is_lung_gs704277) <- qc * Cc_gs704277 - qc * Cis_lung_gs704277

    # ---- Muscle ----
    d/dt(is_muscle) <- q_muscle * Carterial - q_muscle * Cis_muscle - ps_muscle_ew_iw * fu_plasma * (Cis_muscle - Cint_muscle / kp_muscle)
    d/dt(int_muscle) <- ps_muscle_ew_iw * fu_plasma * (Cis_muscle - Cint_muscle / kp_muscle) - cl_muscle_rdva * Cint_muscle
    d/dt(int_muscle_gs704277) <- cl_muscle_rdva * Cint_muscle - cl_muscle_amp * Cint_muscle_gs704277
    d/dt(int_muscle_gs441524mp) <- cl_muscle_amp * Cint_muscle_gs704277 + cl_muscle_nmp * Cint_muscle_gs441524 - (cl_muscle_mpn + cl_muscle_mptn) * Cint_muscle_gs441524mp
    d/dt(is_muscle_gs441524) <- q_muscle * Carterial_gs441524 - q_muscle * Cis_muscle_gs441524 - ps_muscle_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_muscle_gs441524 - Cint_muscle_gs441524 / kp_muscle_gs441524)
    d/dt(int_muscle_gs441524) <- ps_muscle_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_muscle_gs441524 - Cint_muscle_gs441524 / kp_muscle_gs441524) + cl_muscle_mpn * Cint_muscle_gs441524mp - cl_muscle_nmp * Cint_muscle_gs441524
    d/dt(int_muscle_gs443902) <- cl_muscle_mptn * Cint_muscle_gs441524mp - cl_muscle_tn * Cint_muscle_gs443902

    # ---- Rest of Body ----
    d/dt(is_remainder) <- q_remainder * Carterial - q_remainder * Cis_remainder - ps_remainder_ew_iw * fu_plasma * (Cis_remainder - Cint_remainder / kp_remainder)
    d/dt(int_remainder) <- ps_remainder_ew_iw * fu_plasma * (Cis_remainder - Cint_remainder / kp_remainder) - cl_remainder_rdva * Cint_remainder
    d/dt(int_remainder_gs704277) <- cl_remainder_rdva * Cint_remainder - cl_remainder_amp * Cint_remainder_gs704277
    d/dt(int_remainder_gs441524mp) <- cl_remainder_amp * Cint_remainder_gs704277 + cl_remainder_nmp * Cint_remainder_gs441524 - (cl_remainder_mpn + cl_remainder_mptn) * Cint_remainder_gs441524mp
    d/dt(is_remainder_gs441524) <- q_remainder * Carterial_gs441524 - q_remainder * Cis_remainder_gs441524 - ps_remainder_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_remainder_gs441524 - Cint_remainder_gs441524 / kp_remainder_gs441524)
    d/dt(int_remainder_gs441524) <- ps_remainder_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_remainder_gs441524 - Cint_remainder_gs441524 / kp_remainder_gs441524) + cl_remainder_mpn * Cint_remainder_gs441524mp - cl_remainder_nmp * Cint_remainder_gs441524
    d/dt(int_remainder_gs443902) <- cl_remainder_mptn * Cint_remainder_gs441524mp - cl_remainder_tn * Cint_remainder_gs443902

    # ---- Skin ----
    d/dt(is_skin) <- q_skin * Carterial - q_skin * Cis_skin - ps_skin_ew_iw * fu_plasma * (Cis_skin - Cint_skin / kp_skin)
    d/dt(int_skin) <- ps_skin_ew_iw * fu_plasma * (Cis_skin - Cint_skin / kp_skin) - cl_skin_rdva * Cint_skin
    d/dt(int_skin_gs704277) <- cl_skin_rdva * Cint_skin - cl_skin_amp * Cint_skin_gs704277
    d/dt(int_skin_gs441524mp) <- cl_skin_amp * Cint_skin_gs704277 + cl_skin_nmp * Cint_skin_gs441524 - (cl_skin_mpn + cl_skin_mptn) * Cint_skin_gs441524mp
    d/dt(is_skin_gs441524) <- q_skin * Carterial_gs441524 - q_skin * Cis_skin_gs441524 - ps_skin_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_skin_gs441524 - Cint_skin_gs441524 / kp_skin_gs441524)
    d/dt(int_skin_gs441524) <- ps_skin_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_skin_gs441524 - Cint_skin_gs441524 / kp_skin_gs441524) + cl_skin_mpn * Cint_skin_gs441524mp - cl_skin_nmp * Cint_skin_gs441524
    d/dt(int_skin_gs443902) <- cl_skin_mptn * Cint_skin_gs441524mp - cl_skin_tn * Cint_skin_gs443902

    # ---- Spleen ----
    d/dt(is_spleen) <- q_spleen * Carterial - q_spleen * Cis_spleen - ps_spleen_ew_iw * fu_plasma * (Cis_spleen - Cint_spleen / kp_spleen)
    d/dt(int_spleen) <- ps_spleen_ew_iw * fu_plasma * (Cis_spleen - Cint_spleen / kp_spleen) - cl_spleen_rdva * Cint_spleen
    d/dt(int_spleen_gs704277) <- cl_spleen_rdva * Cint_spleen - cl_spleen_amp * Cint_spleen_gs704277
    d/dt(int_spleen_gs441524mp) <- cl_spleen_amp * Cint_spleen_gs704277 + cl_spleen_nmp * Cint_spleen_gs441524 - (cl_spleen_mpn + cl_spleen_mptn) * Cint_spleen_gs441524mp
    d/dt(is_spleen_gs441524) <- q_spleen * Carterial_gs441524 - q_spleen * Cis_spleen_gs441524 - ps_spleen_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_spleen_gs441524 - Cint_spleen_gs441524 / kp_spleen_gs441524)
    d/dt(int_spleen_gs441524) <- ps_spleen_ew_iw_gs441524 * fu_plasma_gs441524 * (Cis_spleen_gs441524 - Cint_spleen_gs441524 / kp_spleen_gs441524) + cl_spleen_mpn * Cint_spleen_gs441524mp - cl_spleen_nmp * Cint_spleen_gs441524
    d/dt(int_spleen_gs443902) <- cl_spleen_mptn * Cint_spleen_gs441524mp - cl_spleen_tn * Cint_spleen_gs443902

    # ---------------- Micromolar outputs ----------------
    # Conversion factors are those of the deposited code (uM per mg/L).
    # They are applied to species masses that the model carries without
    # molecular-weight conversion (see description); 1.66 matches
    # remdesivir (MW 602.6) and 3.4 GS-441524 (MW 291.3), while the
    # GS-443902 factor 2.16 is the code's value.
    Cis_lung_uM <- 1.66 * Cis_lung # ffRDV_v50_multipleDose.csl: RDVluec_uM = 1.66 * RDVluec (Figure 5a)
    Cpbmc_uM <- 1.66 * pbmc # ffRDV_v50.csl: RDVpbmc_uM = 1.66 * RDVpbmc
    Cpbmc_gs704277_uM <- 2.27 * pbmc_gs704277 # ffRDV_v50.csl: Apbmc_uM = Apbmc * 2.27
    Cpbmc_gs441524mp_uM <- 2.71 * pbmc_gs441524mp # ffRDV_v50.csl: MPpbmc_uM = MPpbmc * 2.71
    Cpbmc_gs441524_uM <- 3.4 * pbmc_gs441524 # ffRDV_v50.csl: Npbmc_uM = 3.4 * Npbmc
    Cpbmc_gs443902_uM <- 2.16 * pbmc_gs443902 # ffRDV_v50.csl: TNpbmc_uM = 2.16 * TNpbmc (Figure 4)
    Cint_adipose_gs443902_uM <- 2.16 * Cint_adipose_gs443902 # code: TN<tissue>ic_uM = 2.16 * TN<tissue>ic
    Cint_bone_gs443902_uM <- 2.16 * Cint_bone_gs443902 # code: TN<tissue>ic_uM = 2.16 * TN<tissue>ic
    Cint_brain_gs443902_uM <- 2.16 * Cint_brain_gs443902 # code: TN<tissue>ic_uM = 2.16 * TN<tissue>ic
    Cint_gut_gs443902_uM <- 2.16 * Cint_gut_gs443902 # code: TN<tissue>ic_uM = 2.16 * TN<tissue>ic
    Cint_heart_gs443902_uM <- 2.16 * Cint_heart_gs443902 # code: TN<tissue>ic_uM = 2.16 * TN<tissue>ic
    Cint_kidney_gs443902_uM <- 2.16 * Cint_kidney_gs443902 # code: TN<tissue>ic_uM = 2.16 * TN<tissue>ic
    Cint_liver_gs443902_uM <- 2.16 * Cint_liver_gs443902 # code: TN<tissue>ic_uM = 2.16 * TN<tissue>ic
    Cint_lung_gs443902_uM <- 2.16 * Cint_lung_gs443902 # code: TN<tissue>ic_uM = 2.16 * TN<tissue>ic
    Cint_muscle_gs443902_uM <- 2.16 * Cint_muscle_gs443902 # code: TN<tissue>ic_uM = 2.16 * TN<tissue>ic
    Cint_remainder_gs443902_uM <- 2.16 * Cint_remainder_gs443902 # code: TN<tissue>ic_uM = 2.16 * TN<tissue>ic
    Cint_skin_gs443902_uM <- 2.16 * Cint_skin_gs443902 # code: TN<tissue>ic_uM = 2.16 * TN<tissue>ic
    Cint_spleen_gs443902_uM <- 2.16 * Cint_spleen_gs443902 # code: TN<tissue>ic_uM = 2.16 * TN<tissue>ic

    Cc ~ add(addSd)
    Cc_gs704277 ~ add(addSd_gs704277)
    Cc_gs441524 ~ add(addSd_gs441524)
  })
}
