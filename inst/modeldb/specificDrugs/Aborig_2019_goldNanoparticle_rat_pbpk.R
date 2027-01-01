Aborig_2019_goldNanoparticle_rat_pbpk <- function() {
  description <- "PBPK (whole-body, 15 organs x 4 sub-compartments, 66 ODE states). Preclinical (rat). Interspecies extrapolation of the mouse gold-nanoparticle biodistribution model to the rat: the anatomical and physiological parameters are rat values (280 g) while every drug-specific parameter and model process is carried over unchanged from the mouse calibration. Evaluated against two literature datasets of citrate-capped gold nanoparticles dosed intravenously (Balasubramanian 2010, 30 nm, 0.01 mg Au/kg; Fraga 2014, 23 nm, 0.7 mg Au/kg). Nanoparticles cross the vascular endothelium by two-pore extravasation and transcytosis, are phagocytosed into macrophages (saturable) and pinocytosed into hepatocytes with biliary excretion, and recirculate via the lymph. Adapted from the Niederalt 2018 large-molecule platform."
  reference <- "Aborig M, Malik PRV, Nambiar S, Chelle P, Darko J, Mutsaers A, Edginton AN, Fleck A, Osei E, Wettig S. Biodistribution and Physiologically-Based Pharmacokinetic Modeling of Gold Nanoparticles in Mice with Interspecies Extrapolation. Pharmaceutics. 2019;11(4):179. doi:10.3390/pharmaceutics11040179"
  vignette <- "Aborig_2019_goldNanoparticle"
  units <- list(time = "h", dosing = "ug", concentration = "ug/mL")
  dosing <- c("aplasma", "aip")
  paper_specific_compartment_pattern <- c(
    "^(ap|ae|am|ais|ah)_",
    "^(aplasma|apm|alymph|alm|aip)$"
  )

  # Structural equations: Supplementary Materials (pharmaceutics-11-00179-s001.pdf),
  # equations S1-S25 (identical to the mouse model). Physiological constants are
  # rat Tables S8-S10 (280 g rat). Model states are AMOUNTS of gold (ug); the
  # supplement writes plasma/interstitial/lymph/IP equations as V x dC/dt and the
  # endothelium/macrophage/hepatocyte equations as dC/dt (multiplied here by the
  # constant sub-compartment volume). Concentrations are recovered as amount /
  # volume. The rat was dosed intravenously, so the dose enters blood plasma and
  # the intraperitoneal depot (aip) stays empty. rnp defaults to the Balasubramanian
  # 30 nm particle; set rnp = 23 for the Fraga dataset. See the vignette source-trace.

  paper_specific_parameters <- c(
    "k_pinocytosis",
    "f_bioavailability_intraperitoneal",
    "fmrec",
    "f_phagocytosis_plasma_liver",
    "fportal",
    "f_exocytosis_plasma",
    "lkphagocytosis_max",
    "radius_nanoparticle",
    "f_pinocytosis_plasma"
  )

  compartmentData <- list(
    aip = list(analyte = "gold", units = "ug", specimen = "administration site", verified = TRUE),
    aplasma = list(analyte = "gold", units = "ug", specimen = "plasma", verified = TRUE),
    apm = list(analyte = "gold", units = "ug", specimen = "plasma", verified = TRUE),
    alymph = list(analyte = "gold", units = "ug", specimen = "lymph", verified = TRUE),
    alm = list(analyte = "gold", units = "ug", specimen = "lymph", verified = TRUE),
    ap_heart = list(analyte = "gold", units = "ug", specimen = "plasma", verified = TRUE),
    ap_kidney = list(analyte = "gold", units = "ug", specimen = "plasma", verified = TRUE),
    ap_muscle = list(analyte = "gold", units = "ug", specimen = "plasma", verified = TRUE),
    ap_skin = list(analyte = "gold", units = "ug", specimen = "plasma", verified = TRUE),
    ap_brain = list(analyte = "gold", units = "ug", specimen = "plasma", verified = TRUE),
    ap_adipose = list(analyte = "gold", units = "ug", specimen = "plasma", verified = TRUE),
    ap_gonads = list(analyte = "gold", units = "ug", specimen = "plasma", verified = TRUE),
    ap_liver = list(analyte = "gold", units = "ug", specimen = "plasma", verified = TRUE),
    ap_stomach = list(analyte = "gold", units = "ug", specimen = "plasma", verified = TRUE),
    ap_spleen = list(analyte = "gold", units = "ug", specimen = "plasma", verified = TRUE),
    ap_pancreas = list(analyte = "gold", units = "ug", specimen = "plasma", verified = TRUE),
    ap_small_intestine = list(analyte = "gold", units = "ug", specimen = "plasma", verified = TRUE),
    ap_large_intestine = list(analyte = "gold", units = "ug", specimen = "plasma", verified = TRUE),
    ap_bone = list(analyte = "gold", units = "ug", specimen = "plasma", verified = TRUE),
    ap_lung = list(analyte = "gold", units = "ug", specimen = "plasma", verified = TRUE),
    ae_heart = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ae_kidney = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ae_muscle = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ae_skin = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ae_brain = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ae_adipose = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ae_gonads = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ae_liver = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ae_stomach = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ae_spleen = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ae_pancreas = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ae_small_intestine = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ae_large_intestine = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ae_bone = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ae_lung = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    am_heart = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    am_kidney = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    am_muscle = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    am_skin = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    am_brain = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    am_adipose = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    am_gonads = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    am_liver = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    am_stomach = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    am_spleen = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    am_pancreas = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    am_small_intestine = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    am_large_intestine = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    am_bone = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    am_lung = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ais_heart = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ais_kidney = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ais_muscle = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ais_skin = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ais_brain = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ais_adipose = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ais_gonads = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ais_liver = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ais_stomach = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ais_spleen = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ais_pancreas = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ais_small_intestine = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ais_large_intestine = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ais_bone = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ais_lung = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE),
    ah_liver = list(analyte = "gold", units = "ug", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rat",
    n_subjects = "literature evaluation datasets (model not fitted to rat data): Balasubramanian 2010 and Fraga 2014",
    n_studies = "two published intravenous biodistribution studies of citrate-capped gold nanoparticles",
    disease_state = "healthy",
    dose_range = "0.01 mg Au/kg (Balasubramanian, 30 nm) and 0.7 mg Au/kg (Fraga, 23 nm), single intravenous dose",
    sampling = "Balasubramanian: liver, spleen, lung, kidney, stomach, intestine at 1, 7, 30, 60 days; Fraga: liver, spleen, lung at 30 min and 28 days",
    notes = paste(
      "Interspecies extrapolation: only anatomy and physiology were changed to",
      "represent a 280 g rat; all drug-specific parameters and processes were",
      "carried over unchanged from the mouse calibration. The evaluation used a",
      "different capping agent (citrate) and larger particles than the mouse",
      "calibration; absolute average fold error across all organs was 2.18.",
      "The model is deterministic (no between-subject variability, no residual-error",
      "model)."
    )
  )

  ini({
    # ---- Drug-specific parameters carried over UNCHANGED from the mouse fit ----
    # Fixed here because the rat model inherits them from the mouse calibration
    # (Section 2.10: "all other parameters and processes in the model were
    # unchanged"); they were not estimated against the rat data.
    lkphagocytosis_max <- fixed(log(0.995)) ; label("Maximum phagocytosis rate per unit macrophage volume (mL/h/mL)")  # Table S7 Pup; mouse-optimized 0.995
    lkbile <- fixed(log(0.0128)) ; label("Biliary excretion rate from hepatocytes (1/h)")                 # Table S7 KBile; mouse-optimized 0.0128
    reflection_lymph <- fixed(0.64) ; label("Lymphatic (interstitial) reflection coefficient, all organs (unitless)")  # Table S7 sigma_IS; mouse-optimized 0.64
    f_bioavailability_intraperitoneal <- fixed(0.76) ; label("Intraperitoneal bioavailability, unused for IV dosing (fraction)")        # Table S7 F; mouse-optimized 0.76

    # ---- Fixed structural / physicochemical constants (Table S7) ----
    radius_nanoparticle <- fixed(30) ; label("Nanoparticle hydrodynamic radius (nm)")                                   # Balasubramanian 30 nm; set rnp = 23 for the Fraga dataset
    kp_interstitial <- fixed(0.96) ; label("Interstitial:plasma partition coefficient (unitless)")                # Table S7 K
    k_pinocytosis <- fixed(0.05) ; label("Pinocytosis/exocytosis rate per unit cell volume (mL/h/mL)")           # Table S7 CLup
    f_pinocytosis_plasma <- fixed(0.5) ; label("Fraction of pinocytic uptake from organ plasma space (fraction)")        # Table S7 F_up
    f_exocytosis_plasma <- fixed(0.5) ; label("Fraction of exocytosis into organ plasma space (fraction)")             # Table S7 F_rec
    f_phagocytosis_plasma_liver <- fixed(0.5) ; label("Fraction of liver phagocytic uptake drawn from plasma (fraction)")      # Table S7 F_Mup
    fmrec <- fixed(0.5) ; label("Fraction of liver macrophage exocytosis returned to plasma (fraction)")  # Table S7 F_Mrec
    km <- fixed(5000) ; label("Michaelis-Menten constant for saturable phagocytosis (ug/mL)")           # Table S7 KM
    fportal <- fixed(0.9) ; label("Fraction of IP-absorbed dose entering portal organs, unused for IV (fraction)")  # Table S7 F_Portal
    ka <- fixed(0.05) ; label("First-order IP absorption rate, unused for IV (1/h)")  # Table S7 KAbs

    # Deterministic extrapolation; the source reports no IIV and no residual-error
    # model. Per the standing policy for unreported RUV, residual error is fixed
    # at zero. Intestine is the summed small + large intestine measured by
    # Balasubramanian.
    propSd_Aliver <- fixed(0) ; label("Proportional residual error, liver (fraction)")
    propSd_Aspleen <- fixed(0) ; label("Proportional residual error, spleen (fraction)")
    propSd_Alung <- fixed(0) ; label("Proportional residual error, lung (fraction)")
    propSd_Akidney <- fixed(0) ; label("Proportional residual error, kidney (fraction)")
    propSd_Astomach <- fixed(0) ; label("Proportional residual error, stomach (fraction)")
    propSd_Aintestine <- fixed(0) ; label("Proportional residual error, intestine (fraction)")
  })

  model({
    # ---------------- derived from ini() ----------------
    kphagocytosis_max <- exp(lkphagocytosis_max)
    kbile <- exp(lkbile)
    # Universal physical constants (Table S7), used in the two-pore permeability.
    rtbody <- 2.58e5 # RT, gas constant times body temperature at 37 C (N*cm/mol)
    navo <- 6.02e23 # Avogadro constant (1/mol)

    # ---------------- physiological constants ----------------
    # Physiological constants (rat). Organ volumes/surface areas Table S9 (mL, cm2),
    # plasma/lymph flows and fluid fluxes Table S10 (mL/h), pore geometry Table S5.
    vplasma <- 6.56; vpm <- 0.1312; vlymph <- 1.15; vlm <- 0.046; llymphnode <- 8.399707
    vh_liver <- 6.825079
    v_heart <- 0.983; vp_heart <- 0.14165; ve_heart <- 0.00734; vm_heart <- 0.012396; vis_heart <- 0.0983; sa_heart <- 244.6687; plq_heart <- 161.7344; lf_heart <- 0.23775; jl_heart <- 0.111391; js_heart <- 0.126359; rl_heart <- 25; rs_heart <- 4.5; al_heart <- 0.05; lp_heart <- 0.03096
    v_kidney <- 2.827; vp_kidney <- 0.163259; ve_kidney <- 0.00846; vm_kidney <- 0.039126; vis_kidney <- 0.5654; sa_kidney <- 281.9933; plq_kidney <- 374.5167; lf_kidney <- 0.265532; jl_kidney <- 0.108033; js_kidney <- 0.157499; rl_kidney <- 25; rs_kidney <- 4.5; al_kidney <- 0.05; lp_kidney <- 0.27
    v_muscle <- 149.97; vp_muscle <- 2.144571; ve_muscle <- 0.111128; vm_muscle <- 2.559265; vis_muscle <- 17.9964; sa_muscle <- 3704.259; plq_muscle <- 304.3641; lf_muscle <- 0.611772; jl_muscle <- 0.099405; js_muscle <- 0.512366; rl_muscle <- 25; rs_muscle <- 4.5; al_muscle <- 0.05; lp_muscle <- 0.01944
    v_skin <- 49.17; vp_skin <- 0.513827; ve_skin <- 0.026626; vm_skin <- 0.667196; vis_skin <- 14.84934; sa_skin <- 887.5185; plq_skin <- 236.5765; lf_skin <- 0.832749; jl_skin <- 0.231638; js_skin <- 0.601111; rl_skin <- 25; rs_skin <- 4.5; al_skin <- 0.05; lp_skin <- 0.04206
    v_brain <- 2.089; vp_brain <- 0.042511; ve_brain <- 0.002203; vm_brain <- 0.080046; vis_brain <- 0.008356; sa_brain <- 73.42835; plq_brain <- 54.06729; lf_brain <- 0.003931; jl_brain <- 0.00085; js_brain <- 0.00308; rl_brain <- 25; rs_brain <- 4.5; al_brain <- 0.05; lp_brain <- 0.000108
    v_adipose <- 12.292; vp_adipose <- 0.067606; ve_adipose <- 0.003503; vm_adipose <- 0.420246; vis_adipose <- 1.65942; sa_adipose <- 116.774; plq_adipose <- 16.22544; lf_adipose <- 0.12234; jl_adipose <- 0.018175; js_adipose <- 0.098244; rl_adipose <- 25; rs_adipose <- 4.5; al_adipose <- 0.05; lp_adipose <- 0.01944
    v_gonads <- 3.073; vp_gonads <- 0.236621; ve_gonads <- 0.012261; vm_gonads <- 0.096739; vis_gonads <- 0.212037; sa_gonads <- 408.709; plq_gonads <- 19.47053; lf_gonads <- 0.216123; jl_gonads <- 0.096212; js_gonads <- 0.119911; rl_gonads <- 25; rs_gonads <- 4.5; al_gonads <- 0.05; lp_gonads <- 0.01944
    v_liver <- 12.6615; vp_liver <- 0.80084; ve_liver <- 0.041498; vm_liver <- 0.91001; vis_liver <- 2.063825; sa_liver <- 1383.269; plq_liver <- 81.14249; lf_liver <- 1.62285; jl_liver <- 1.444183; js_liver <- 0.178666; rl_liver <- 33; rs_liver <- 9; al_liver <- 0.8; lp_liver <- 0.084
    v_stomach <- 1.352; vp_stomach <- 0.023795; ve_stomach <- 0.001233; vm_stomach <- 0.046892; vis_stomach <- 0.1352; sa_stomach <- 41.1008; plq_stomach <- 45.96786; lf_stomach <- 0.091936; jl_stomach <- 0.040928; js_stomach <- 0.051007; rl_stomach <- 25; rs_stomach <- 4.5; al_stomach <- 0.05; lp_stomach <- 0.0858
    v_spleen <- 0.73756; vp_spleen <- 0.114396; ve_spleen <- 0.005928; vm_spleen <- 0.123902; vis_spleen <- 0.110634; sa_spleen <- 197.5923; plq_spleen <- 25.69276; lf_spleen <- 0.511286; jl_spleen <- 0.409554; js_spleen <- 0.101732; rl_spleen <- 33; rs_spleen <- 9; al_spleen <- 0.8; lp_spleen <- 0.084
    v_pancreas <- 1.598; vp_pancreas <- 0.158202; ve_pancreas <- 0.008198; vm_pancreas <- 0.044416; vis_pancreas <- 0.19176; sa_pancreas <- 273.258; plq_pancreas <- 20.95649; lf_pancreas <- 0.634982; jl_pancreas <- 0.034363; js_pancreas <- 0.600619; rl_pancreas <- 25; rs_pancreas <- 4.5; al_pancreas <- 0.05; lp_pancreas <- 0.0696
    v_small_intestine <- 6.146; vp_small_intestine <- 0.081127; ve_small_intestine <- 0.004204; vm_small_intestine <- 0.216663; vis_small_intestine <- 0.577724; sa_small_intestine <- 140.1288; plq_small_intestine <- 101.409; lf_small_intestine <- 0.197748; jl_small_intestine <- 0.030453; js_small_intestine <- 0.167294; rl_small_intestine <- 25; rs_small_intestine <- 4.5; al_small_intestine <- 0.05; lp_small_intestine <- 0.3324
    v_large_intestine <- 2.676; vp_large_intestine <- 0.035323; ve_large_intestine <- 0.00183; vm_large_intestine <- 0.094336; vis_large_intestine <- 0.251544; sa_large_intestine <- 61.0128; plq_large_intestine <- 202.817; lf_large_intestine <- 2.920565; jl_large_intestine <- 0.452204; js_large_intestine <- 2.468361; rl_large_intestine <- 25; rs_large_intestine <- 4.5; al_large_intestine <- 0.05; lp_large_intestine <- 0.4038
    v_bone <- 19.422; vp_bone <- 0.437966; ve_bone <- 0.022695; vm_bone <- 0.666432; vis_bone <- 1.9422; sa_bone <- 756.4869; plq_bone <- 102.7597; lf_bone <- 0.068027; jl_bone <- 0.030283; js_bone <- 0.037743; rl_bone <- 25; rs_bone <- 4.5; al_bone <- 0.05; lp_bone <- 0.01944
    v_lung <- 1.229; vp_lung <- 0.423145; ve_lung <- 0.021927; vm_lung <- 0.008267; vis_lung <- 0.231052; sa_lung <- 730.8863; plq_lung <- 1747.762; lf_lung <- 0.062118; jl_lung <- 0.003362; js_lung <- 0.058756; rl_lung <- 25; rs_lung <- 4.5; al_lung <- 0.05; lp_lung <- 0.01224

    # Total volume of the portal organs (S25), used for IP dose partitioning.
    vportal <- v_stomach + v_spleen + v_pancreas + v_small_intestine + v_large_intestine

    # Sub-compartment concentrations (ug/mL) = amount / volume.
    cplasma <- aplasma / vplasma; cpm <- apm / vpm; clymph <- alymph / vlymph; clm <- alm / vlm
    cp_heart <- ap_heart / vp_heart; ce_heart <- ae_heart / ve_heart; cm_heart <- am_heart / vm_heart; cis_heart <- ais_heart / vis_heart;
    cp_kidney <- ap_kidney / vp_kidney; ce_kidney <- ae_kidney / ve_kidney; cm_kidney <- am_kidney / vm_kidney; cis_kidney <- ais_kidney / vis_kidney;
    cp_muscle <- ap_muscle / vp_muscle; ce_muscle <- ae_muscle / ve_muscle; cm_muscle <- am_muscle / vm_muscle; cis_muscle <- ais_muscle / vis_muscle;
    cp_skin <- ap_skin / vp_skin; ce_skin <- ae_skin / ve_skin; cm_skin <- am_skin / vm_skin; cis_skin <- ais_skin / vis_skin;
    cp_brain <- ap_brain / vp_brain; ce_brain <- ae_brain / ve_brain; cm_brain <- am_brain / vm_brain; cis_brain <- ais_brain / vis_brain;
    cp_adipose <- ap_adipose / vp_adipose; ce_adipose <- ae_adipose / ve_adipose; cm_adipose <- am_adipose / vm_adipose; cis_adipose <- ais_adipose / vis_adipose;
    cp_gonads <- ap_gonads / vp_gonads; ce_gonads <- ae_gonads / ve_gonads; cm_gonads <- am_gonads / vm_gonads; cis_gonads <- ais_gonads / vis_gonads;
    cp_liver <- ap_liver / vp_liver; ce_liver <- ae_liver / ve_liver; cm_liver <- am_liver / vm_liver; cis_liver <- ais_liver / vis_liver; ch_liver <- ah_liver / vh_liver;
    cp_stomach <- ap_stomach / vp_stomach; ce_stomach <- ae_stomach / ve_stomach; cm_stomach <- am_stomach / vm_stomach; cis_stomach <- ais_stomach / vis_stomach;
    cp_spleen <- ap_spleen / vp_spleen; ce_spleen <- ae_spleen / ve_spleen; cm_spleen <- am_spleen / vm_spleen; cis_spleen <- ais_spleen / vis_spleen;
    cp_pancreas <- ap_pancreas / vp_pancreas; ce_pancreas <- ae_pancreas / ve_pancreas; cm_pancreas <- am_pancreas / vm_pancreas; cis_pancreas <- ais_pancreas / vis_pancreas;
    cp_small_intestine <- ap_small_intestine / vp_small_intestine; ce_small_intestine <- ae_small_intestine / ve_small_intestine; cm_small_intestine <- am_small_intestine / vm_small_intestine; cis_small_intestine <- ais_small_intestine / vis_small_intestine;
    cp_large_intestine <- ap_large_intestine / vp_large_intestine; ce_large_intestine <- ae_large_intestine / ve_large_intestine; cm_large_intestine <- am_large_intestine / vm_large_intestine; cis_large_intestine <- ais_large_intestine / vis_large_intestine;
    cp_bone <- ap_bone / vp_bone; ce_bone <- ae_bone / ve_bone; cm_bone <- am_bone / vm_bone; cis_bone <- ais_bone / vis_bone;
    cp_lung <- ap_lung / vp_lung; ce_lung <- ae_lung / ve_lung; cm_lung <- am_lung / vm_lung; cis_lung <- ais_lung / vis_lung;
    # Michaelis-Menten saturation factor 1 - Cm/(Km + Cm) for each macrophage pool.
    mm_plasma <- 1 - cpm / (km + cpm); mm_lymph <- 1 - clm / (km + clm)
    mm_heart <- 1 - cm_heart / (km + cm_heart)
    mm_kidney <- 1 - cm_kidney / (km + cm_kidney)
    mm_muscle <- 1 - cm_muscle / (km + cm_muscle)
    mm_skin <- 1 - cm_skin / (km + cm_skin)
    mm_brain <- 1 - cm_brain / (km + cm_brain)
    mm_adipose <- 1 - cm_adipose / (km + cm_adipose)
    mm_gonads <- 1 - cm_gonads / (km + cm_gonads)
    mm_liver <- 1 - cm_liver / (km + cm_liver)
    mm_stomach <- 1 - cm_stomach / (km + cm_stomach)
    mm_spleen <- 1 - cm_spleen / (km + cm_spleen)
    mm_pancreas <- 1 - cm_pancreas / (km + cm_pancreas)
    mm_small_intestine <- 1 - cm_small_intestine / (km + cm_small_intestine)
    mm_large_intestine <- 1 - cm_large_intestine / (km + cm_large_intestine)
    mm_bone <- 1 - cm_bone / (km + cm_bone)
    mm_lung <- 1 - cm_lung / (km + cm_lung)

    # Two-pore extravasation geometry (S15-S18, S22). rnp in nm; convert to cm
    # (1e-7) inside the permeability formula so P is cm/h. Reflection and
    # permeability are piecewise in gamma = rnp/rpore (closed pore when gamma>=1).
    rnpcm <- radius_nanoparticle * 1e-7
    gammal_heart <- radius_nanoparticle / rl_heart; gammas_heart <- radius_nanoparticle / rs_heart
    gammal_kidney <- radius_nanoparticle / rl_kidney; gammas_kidney <- radius_nanoparticle / rs_kidney
    gammal_muscle <- radius_nanoparticle / rl_muscle; gammas_muscle <- radius_nanoparticle / rs_muscle
    gammal_skin <- radius_nanoparticle / rl_skin; gammas_skin <- radius_nanoparticle / rs_skin
    gammal_brain <- radius_nanoparticle / rl_brain; gammas_brain <- radius_nanoparticle / rs_brain
    gammal_adipose <- radius_nanoparticle / rl_adipose; gammas_adipose <- radius_nanoparticle / rs_adipose
    gammal_gonads <- radius_nanoparticle / rl_gonads; gammas_gonads <- radius_nanoparticle / rs_gonads
    gammal_liver <- radius_nanoparticle / rl_liver; gammas_liver <- radius_nanoparticle / rs_liver
    gammal_stomach <- radius_nanoparticle / rl_stomach; gammas_stomach <- radius_nanoparticle / rs_stomach
    gammal_spleen <- radius_nanoparticle / rl_spleen; gammas_spleen <- radius_nanoparticle / rs_spleen
    gammal_pancreas <- radius_nanoparticle / rl_pancreas; gammas_pancreas <- radius_nanoparticle / rs_pancreas
    gammal_small_intestine <- radius_nanoparticle / rl_small_intestine; gammas_small_intestine <- radius_nanoparticle / rs_small_intestine
    gammal_large_intestine <- radius_nanoparticle / rl_large_intestine; gammas_large_intestine <- radius_nanoparticle / rs_large_intestine
    gammal_bone <- radius_nanoparticle / rl_bone; gammas_bone <- radius_nanoparticle / rs_bone
    gammal_lung <- radius_nanoparticle / rl_lung; gammas_lung <- radius_nanoparticle / rs_lung
    sigl_heart <- ifelse(gammal_heart < 1, 1 - ((1 - gammal_heart)^2 * (2 - (1 - gammal_heart)^2) * (1 - gammal_heart / 3)) / (1 - gammal_heart / 3 + 2 * gammal_heart^2 / 3), 0.999)
    sigs_heart <- ifelse(gammas_heart < 1, 1 - ((1 - gammas_heart)^2 * (2 - (1 - gammas_heart)^2) * (1 - gammas_heart / 3)) / (1 - gammas_heart / 3 + 2 * gammas_heart^2 / 3), 0.999)
    pl_heart <- ifelse(gammal_heart < 1, ((1 - gammal_heart)^(9/2) / (1 - 0.3956 * gammal_heart + 1.0616 * gammal_heart^2)) * (rtbody * al_heart * 4 * lp_heart / (3 * pi * navo * rnpcm * (rl_heart * 1e-7)^2)), 1e-21)
    ps_heart <- ifelse(gammas_heart < 1, ((1 - gammas_heart)^(9/2) / (1 - 0.3956 * gammas_heart + 1.0616 * gammas_heart^2)) * (rtbody * (1 - al_heart) * 4 * lp_heart / (3 * pi * navo * rnpcm * (rs_heart * 1e-7)^2)), 1e-21)
    pel_heart <- jl_heart * (1 - sigl_heart) / (pl_heart * sa_heart); pes_heart <- js_heart * (1 - sigs_heart) / (ps_heart * sa_heart)
    sigl_kidney <- ifelse(gammal_kidney < 1, 1 - ((1 - gammal_kidney)^2 * (2 - (1 - gammal_kidney)^2) * (1 - gammal_kidney / 3)) / (1 - gammal_kidney / 3 + 2 * gammal_kidney^2 / 3), 0.999)
    sigs_kidney <- ifelse(gammas_kidney < 1, 1 - ((1 - gammas_kidney)^2 * (2 - (1 - gammas_kidney)^2) * (1 - gammas_kidney / 3)) / (1 - gammas_kidney / 3 + 2 * gammas_kidney^2 / 3), 0.999)
    pl_kidney <- ifelse(gammal_kidney < 1, ((1 - gammal_kidney)^(9/2) / (1 - 0.3956 * gammal_kidney + 1.0616 * gammal_kidney^2)) * (rtbody * al_kidney * 4 * lp_kidney / (3 * pi * navo * rnpcm * (rl_kidney * 1e-7)^2)), 1e-21)
    ps_kidney <- ifelse(gammas_kidney < 1, ((1 - gammas_kidney)^(9/2) / (1 - 0.3956 * gammas_kidney + 1.0616 * gammas_kidney^2)) * (rtbody * (1 - al_kidney) * 4 * lp_kidney / (3 * pi * navo * rnpcm * (rs_kidney * 1e-7)^2)), 1e-21)
    pel_kidney <- jl_kidney * (1 - sigl_kidney) / (pl_kidney * sa_kidney); pes_kidney <- js_kidney * (1 - sigs_kidney) / (ps_kidney * sa_kidney)
    sigl_muscle <- ifelse(gammal_muscle < 1, 1 - ((1 - gammal_muscle)^2 * (2 - (1 - gammal_muscle)^2) * (1 - gammal_muscle / 3)) / (1 - gammal_muscle / 3 + 2 * gammal_muscle^2 / 3), 0.999)
    sigs_muscle <- ifelse(gammas_muscle < 1, 1 - ((1 - gammas_muscle)^2 * (2 - (1 - gammas_muscle)^2) * (1 - gammas_muscle / 3)) / (1 - gammas_muscle / 3 + 2 * gammas_muscle^2 / 3), 0.999)
    pl_muscle <- ifelse(gammal_muscle < 1, ((1 - gammal_muscle)^(9/2) / (1 - 0.3956 * gammal_muscle + 1.0616 * gammal_muscle^2)) * (rtbody * al_muscle * 4 * lp_muscle / (3 * pi * navo * rnpcm * (rl_muscle * 1e-7)^2)), 1e-21)
    ps_muscle <- ifelse(gammas_muscle < 1, ((1 - gammas_muscle)^(9/2) / (1 - 0.3956 * gammas_muscle + 1.0616 * gammas_muscle^2)) * (rtbody * (1 - al_muscle) * 4 * lp_muscle / (3 * pi * navo * rnpcm * (rs_muscle * 1e-7)^2)), 1e-21)
    pel_muscle <- jl_muscle * (1 - sigl_muscle) / (pl_muscle * sa_muscle); pes_muscle <- js_muscle * (1 - sigs_muscle) / (ps_muscle * sa_muscle)
    sigl_skin <- ifelse(gammal_skin < 1, 1 - ((1 - gammal_skin)^2 * (2 - (1 - gammal_skin)^2) * (1 - gammal_skin / 3)) / (1 - gammal_skin / 3 + 2 * gammal_skin^2 / 3), 0.999)
    sigs_skin <- ifelse(gammas_skin < 1, 1 - ((1 - gammas_skin)^2 * (2 - (1 - gammas_skin)^2) * (1 - gammas_skin / 3)) / (1 - gammas_skin / 3 + 2 * gammas_skin^2 / 3), 0.999)
    pl_skin <- ifelse(gammal_skin < 1, ((1 - gammal_skin)^(9/2) / (1 - 0.3956 * gammal_skin + 1.0616 * gammal_skin^2)) * (rtbody * al_skin * 4 * lp_skin / (3 * pi * navo * rnpcm * (rl_skin * 1e-7)^2)), 1e-21)
    ps_skin <- ifelse(gammas_skin < 1, ((1 - gammas_skin)^(9/2) / (1 - 0.3956 * gammas_skin + 1.0616 * gammas_skin^2)) * (rtbody * (1 - al_skin) * 4 * lp_skin / (3 * pi * navo * rnpcm * (rs_skin * 1e-7)^2)), 1e-21)
    pel_skin <- jl_skin * (1 - sigl_skin) / (pl_skin * sa_skin); pes_skin <- js_skin * (1 - sigs_skin) / (ps_skin * sa_skin)
    sigl_brain <- ifelse(gammal_brain < 1, 1 - ((1 - gammal_brain)^2 * (2 - (1 - gammal_brain)^2) * (1 - gammal_brain / 3)) / (1 - gammal_brain / 3 + 2 * gammal_brain^2 / 3), 0.999)
    sigs_brain <- ifelse(gammas_brain < 1, 1 - ((1 - gammas_brain)^2 * (2 - (1 - gammas_brain)^2) * (1 - gammas_brain / 3)) / (1 - gammas_brain / 3 + 2 * gammas_brain^2 / 3), 0.999)
    pl_brain <- ifelse(gammal_brain < 1, ((1 - gammal_brain)^(9/2) / (1 - 0.3956 * gammal_brain + 1.0616 * gammal_brain^2)) * (rtbody * al_brain * 4 * lp_brain / (3 * pi * navo * rnpcm * (rl_brain * 1e-7)^2)), 1e-21)
    ps_brain <- ifelse(gammas_brain < 1, ((1 - gammas_brain)^(9/2) / (1 - 0.3956 * gammas_brain + 1.0616 * gammas_brain^2)) * (rtbody * (1 - al_brain) * 4 * lp_brain / (3 * pi * navo * rnpcm * (rs_brain * 1e-7)^2)), 1e-21)
    pel_brain <- jl_brain * (1 - sigl_brain) / (pl_brain * sa_brain); pes_brain <- js_brain * (1 - sigs_brain) / (ps_brain * sa_brain)
    sigl_adipose <- ifelse(gammal_adipose < 1, 1 - ((1 - gammal_adipose)^2 * (2 - (1 - gammal_adipose)^2) * (1 - gammal_adipose / 3)) / (1 - gammal_adipose / 3 + 2 * gammal_adipose^2 / 3), 0.999)
    sigs_adipose <- ifelse(gammas_adipose < 1, 1 - ((1 - gammas_adipose)^2 * (2 - (1 - gammas_adipose)^2) * (1 - gammas_adipose / 3)) / (1 - gammas_adipose / 3 + 2 * gammas_adipose^2 / 3), 0.999)
    pl_adipose <- ifelse(gammal_adipose < 1, ((1 - gammal_adipose)^(9/2) / (1 - 0.3956 * gammal_adipose + 1.0616 * gammal_adipose^2)) * (rtbody * al_adipose * 4 * lp_adipose / (3 * pi * navo * rnpcm * (rl_adipose * 1e-7)^2)), 1e-21)
    ps_adipose <- ifelse(gammas_adipose < 1, ((1 - gammas_adipose)^(9/2) / (1 - 0.3956 * gammas_adipose + 1.0616 * gammas_adipose^2)) * (rtbody * (1 - al_adipose) * 4 * lp_adipose / (3 * pi * navo * rnpcm * (rs_adipose * 1e-7)^2)), 1e-21)
    pel_adipose <- jl_adipose * (1 - sigl_adipose) / (pl_adipose * sa_adipose); pes_adipose <- js_adipose * (1 - sigs_adipose) / (ps_adipose * sa_adipose)
    sigl_gonads <- ifelse(gammal_gonads < 1, 1 - ((1 - gammal_gonads)^2 * (2 - (1 - gammal_gonads)^2) * (1 - gammal_gonads / 3)) / (1 - gammal_gonads / 3 + 2 * gammal_gonads^2 / 3), 0.999)
    sigs_gonads <- ifelse(gammas_gonads < 1, 1 - ((1 - gammas_gonads)^2 * (2 - (1 - gammas_gonads)^2) * (1 - gammas_gonads / 3)) / (1 - gammas_gonads / 3 + 2 * gammas_gonads^2 / 3), 0.999)
    pl_gonads <- ifelse(gammal_gonads < 1, ((1 - gammal_gonads)^(9/2) / (1 - 0.3956 * gammal_gonads + 1.0616 * gammal_gonads^2)) * (rtbody * al_gonads * 4 * lp_gonads / (3 * pi * navo * rnpcm * (rl_gonads * 1e-7)^2)), 1e-21)
    ps_gonads <- ifelse(gammas_gonads < 1, ((1 - gammas_gonads)^(9/2) / (1 - 0.3956 * gammas_gonads + 1.0616 * gammas_gonads^2)) * (rtbody * (1 - al_gonads) * 4 * lp_gonads / (3 * pi * navo * rnpcm * (rs_gonads * 1e-7)^2)), 1e-21)
    pel_gonads <- jl_gonads * (1 - sigl_gonads) / (pl_gonads * sa_gonads); pes_gonads <- js_gonads * (1 - sigs_gonads) / (ps_gonads * sa_gonads)
    sigl_liver <- ifelse(gammal_liver < 1, 1 - ((1 - gammal_liver)^2 * (2 - (1 - gammal_liver)^2) * (1 - gammal_liver / 3)) / (1 - gammal_liver / 3 + 2 * gammal_liver^2 / 3), 0.999)
    sigs_liver <- ifelse(gammas_liver < 1, 1 - ((1 - gammas_liver)^2 * (2 - (1 - gammas_liver)^2) * (1 - gammas_liver / 3)) / (1 - gammas_liver / 3 + 2 * gammas_liver^2 / 3), 0.999)
    pl_liver <- ifelse(gammal_liver < 1, ((1 - gammal_liver)^(9/2) / (1 - 0.3956 * gammal_liver + 1.0616 * gammal_liver^2)) * (rtbody * al_liver * 4 * lp_liver / (3 * pi * navo * rnpcm * (rl_liver * 1e-7)^2)), 1e-21)
    ps_liver <- ifelse(gammas_liver < 1, ((1 - gammas_liver)^(9/2) / (1 - 0.3956 * gammas_liver + 1.0616 * gammas_liver^2)) * (rtbody * (1 - al_liver) * 4 * lp_liver / (3 * pi * navo * rnpcm * (rs_liver * 1e-7)^2)), 1e-21)
    pel_liver <- jl_liver * (1 - sigl_liver) / (pl_liver * sa_liver); pes_liver <- js_liver * (1 - sigs_liver) / (ps_liver * sa_liver)
    sigl_stomach <- ifelse(gammal_stomach < 1, 1 - ((1 - gammal_stomach)^2 * (2 - (1 - gammal_stomach)^2) * (1 - gammal_stomach / 3)) / (1 - gammal_stomach / 3 + 2 * gammal_stomach^2 / 3), 0.999)
    sigs_stomach <- ifelse(gammas_stomach < 1, 1 - ((1 - gammas_stomach)^2 * (2 - (1 - gammas_stomach)^2) * (1 - gammas_stomach / 3)) / (1 - gammas_stomach / 3 + 2 * gammas_stomach^2 / 3), 0.999)
    pl_stomach <- ifelse(gammal_stomach < 1, ((1 - gammal_stomach)^(9/2) / (1 - 0.3956 * gammal_stomach + 1.0616 * gammal_stomach^2)) * (rtbody * al_stomach * 4 * lp_stomach / (3 * pi * navo * rnpcm * (rl_stomach * 1e-7)^2)), 1e-21)
    ps_stomach <- ifelse(gammas_stomach < 1, ((1 - gammas_stomach)^(9/2) / (1 - 0.3956 * gammas_stomach + 1.0616 * gammas_stomach^2)) * (rtbody * (1 - al_stomach) * 4 * lp_stomach / (3 * pi * navo * rnpcm * (rs_stomach * 1e-7)^2)), 1e-21)
    pel_stomach <- jl_stomach * (1 - sigl_stomach) / (pl_stomach * sa_stomach); pes_stomach <- js_stomach * (1 - sigs_stomach) / (ps_stomach * sa_stomach)
    sigl_spleen <- ifelse(gammal_spleen < 1, 1 - ((1 - gammal_spleen)^2 * (2 - (1 - gammal_spleen)^2) * (1 - gammal_spleen / 3)) / (1 - gammal_spleen / 3 + 2 * gammal_spleen^2 / 3), 0.999)
    sigs_spleen <- ifelse(gammas_spleen < 1, 1 - ((1 - gammas_spleen)^2 * (2 - (1 - gammas_spleen)^2) * (1 - gammas_spleen / 3)) / (1 - gammas_spleen / 3 + 2 * gammas_spleen^2 / 3), 0.999)
    pl_spleen <- ifelse(gammal_spleen < 1, ((1 - gammal_spleen)^(9/2) / (1 - 0.3956 * gammal_spleen + 1.0616 * gammal_spleen^2)) * (rtbody * al_spleen * 4 * lp_spleen / (3 * pi * navo * rnpcm * (rl_spleen * 1e-7)^2)), 1e-21)
    ps_spleen <- ifelse(gammas_spleen < 1, ((1 - gammas_spleen)^(9/2) / (1 - 0.3956 * gammas_spleen + 1.0616 * gammas_spleen^2)) * (rtbody * (1 - al_spleen) * 4 * lp_spleen / (3 * pi * navo * rnpcm * (rs_spleen * 1e-7)^2)), 1e-21)
    pel_spleen <- jl_spleen * (1 - sigl_spleen) / (pl_spleen * sa_spleen); pes_spleen <- js_spleen * (1 - sigs_spleen) / (ps_spleen * sa_spleen)
    sigl_pancreas <- ifelse(gammal_pancreas < 1, 1 - ((1 - gammal_pancreas)^2 * (2 - (1 - gammal_pancreas)^2) * (1 - gammal_pancreas / 3)) / (1 - gammal_pancreas / 3 + 2 * gammal_pancreas^2 / 3), 0.999)
    sigs_pancreas <- ifelse(gammas_pancreas < 1, 1 - ((1 - gammas_pancreas)^2 * (2 - (1 - gammas_pancreas)^2) * (1 - gammas_pancreas / 3)) / (1 - gammas_pancreas / 3 + 2 * gammas_pancreas^2 / 3), 0.999)
    pl_pancreas <- ifelse(gammal_pancreas < 1, ((1 - gammal_pancreas)^(9/2) / (1 - 0.3956 * gammal_pancreas + 1.0616 * gammal_pancreas^2)) * (rtbody * al_pancreas * 4 * lp_pancreas / (3 * pi * navo * rnpcm * (rl_pancreas * 1e-7)^2)), 1e-21)
    ps_pancreas <- ifelse(gammas_pancreas < 1, ((1 - gammas_pancreas)^(9/2) / (1 - 0.3956 * gammas_pancreas + 1.0616 * gammas_pancreas^2)) * (rtbody * (1 - al_pancreas) * 4 * lp_pancreas / (3 * pi * navo * rnpcm * (rs_pancreas * 1e-7)^2)), 1e-21)
    pel_pancreas <- jl_pancreas * (1 - sigl_pancreas) / (pl_pancreas * sa_pancreas); pes_pancreas <- js_pancreas * (1 - sigs_pancreas) / (ps_pancreas * sa_pancreas)
    sigl_small_intestine <- ifelse(gammal_small_intestine < 1, 1 - ((1 - gammal_small_intestine)^2 * (2 - (1 - gammal_small_intestine)^2) * (1 - gammal_small_intestine / 3)) / (1 - gammal_small_intestine / 3 + 2 * gammal_small_intestine^2 / 3), 0.999)
    sigs_small_intestine <- ifelse(gammas_small_intestine < 1, 1 - ((1 - gammas_small_intestine)^2 * (2 - (1 - gammas_small_intestine)^2) * (1 - gammas_small_intestine / 3)) / (1 - gammas_small_intestine / 3 + 2 * gammas_small_intestine^2 / 3), 0.999)
    pl_small_intestine <- ifelse(gammal_small_intestine < 1, ((1 - gammal_small_intestine)^(9/2) / (1 - 0.3956 * gammal_small_intestine + 1.0616 * gammal_small_intestine^2)) * (rtbody * al_small_intestine * 4 * lp_small_intestine / (3 * pi * navo * rnpcm * (rl_small_intestine * 1e-7)^2)), 1e-21)
    ps_small_intestine <- ifelse(gammas_small_intestine < 1, ((1 - gammas_small_intestine)^(9/2) / (1 - 0.3956 * gammas_small_intestine + 1.0616 * gammas_small_intestine^2)) * (rtbody * (1 - al_small_intestine) * 4 * lp_small_intestine / (3 * pi * navo * rnpcm * (rs_small_intestine * 1e-7)^2)), 1e-21)
    pel_small_intestine <- jl_small_intestine * (1 - sigl_small_intestine) / (pl_small_intestine * sa_small_intestine); pes_small_intestine <- js_small_intestine * (1 - sigs_small_intestine) / (ps_small_intestine * sa_small_intestine)
    sigl_large_intestine <- ifelse(gammal_large_intestine < 1, 1 - ((1 - gammal_large_intestine)^2 * (2 - (1 - gammal_large_intestine)^2) * (1 - gammal_large_intestine / 3)) / (1 - gammal_large_intestine / 3 + 2 * gammal_large_intestine^2 / 3), 0.999)
    sigs_large_intestine <- ifelse(gammas_large_intestine < 1, 1 - ((1 - gammas_large_intestine)^2 * (2 - (1 - gammas_large_intestine)^2) * (1 - gammas_large_intestine / 3)) / (1 - gammas_large_intestine / 3 + 2 * gammas_large_intestine^2 / 3), 0.999)
    pl_large_intestine <- ifelse(gammal_large_intestine < 1, ((1 - gammal_large_intestine)^(9/2) / (1 - 0.3956 * gammal_large_intestine + 1.0616 * gammal_large_intestine^2)) * (rtbody * al_large_intestine * 4 * lp_large_intestine / (3 * pi * navo * rnpcm * (rl_large_intestine * 1e-7)^2)), 1e-21)
    ps_large_intestine <- ifelse(gammas_large_intestine < 1, ((1 - gammas_large_intestine)^(9/2) / (1 - 0.3956 * gammas_large_intestine + 1.0616 * gammas_large_intestine^2)) * (rtbody * (1 - al_large_intestine) * 4 * lp_large_intestine / (3 * pi * navo * rnpcm * (rs_large_intestine * 1e-7)^2)), 1e-21)
    pel_large_intestine <- jl_large_intestine * (1 - sigl_large_intestine) / (pl_large_intestine * sa_large_intestine); pes_large_intestine <- js_large_intestine * (1 - sigs_large_intestine) / (ps_large_intestine * sa_large_intestine)
    sigl_bone <- ifelse(gammal_bone < 1, 1 - ((1 - gammal_bone)^2 * (2 - (1 - gammal_bone)^2) * (1 - gammal_bone / 3)) / (1 - gammal_bone / 3 + 2 * gammal_bone^2 / 3), 0.999)
    sigs_bone <- ifelse(gammas_bone < 1, 1 - ((1 - gammas_bone)^2 * (2 - (1 - gammas_bone)^2) * (1 - gammas_bone / 3)) / (1 - gammas_bone / 3 + 2 * gammas_bone^2 / 3), 0.999)
    pl_bone <- ifelse(gammal_bone < 1, ((1 - gammal_bone)^(9/2) / (1 - 0.3956 * gammal_bone + 1.0616 * gammal_bone^2)) * (rtbody * al_bone * 4 * lp_bone / (3 * pi * navo * rnpcm * (rl_bone * 1e-7)^2)), 1e-21)
    ps_bone <- ifelse(gammas_bone < 1, ((1 - gammas_bone)^(9/2) / (1 - 0.3956 * gammas_bone + 1.0616 * gammas_bone^2)) * (rtbody * (1 - al_bone) * 4 * lp_bone / (3 * pi * navo * rnpcm * (rs_bone * 1e-7)^2)), 1e-21)
    pel_bone <- jl_bone * (1 - sigl_bone) / (pl_bone * sa_bone); pes_bone <- js_bone * (1 - sigs_bone) / (ps_bone * sa_bone)
    sigl_lung <- ifelse(gammal_lung < 1, 1 - ((1 - gammal_lung)^2 * (2 - (1 - gammal_lung)^2) * (1 - gammal_lung / 3)) / (1 - gammal_lung / 3 + 2 * gammal_lung^2 / 3), 0.999)
    sigs_lung <- ifelse(gammas_lung < 1, 1 - ((1 - gammas_lung)^2 * (2 - (1 - gammas_lung)^2) * (1 - gammas_lung / 3)) / (1 - gammas_lung / 3 + 2 * gammas_lung^2 / 3), 0.999)
    pl_lung <- ifelse(gammal_lung < 1, ((1 - gammal_lung)^(9/2) / (1 - 0.3956 * gammal_lung + 1.0616 * gammal_lung^2)) * (rtbody * al_lung * 4 * lp_lung / (3 * pi * navo * rnpcm * (rl_lung * 1e-7)^2)), 1e-21)
    ps_lung <- ifelse(gammas_lung < 1, ((1 - gammas_lung)^(9/2) / (1 - 0.3956 * gammas_lung + 1.0616 * gammas_lung^2)) * (rtbody * (1 - al_lung) * 4 * lp_lung / (3 * pi * navo * rnpcm * (rs_lung * 1e-7)^2)), 1e-21)
    pel_lung <- jl_lung * (1 - sigl_lung) / (pl_lung * sa_lung); pes_lung <- js_lung * (1 - sigs_lung) / (ps_lung * sa_lung)
    # Net plasma->interstitial two-pore solute flux. Algebraic rearrangement of
    # S5/S7/S12-S14 using Pe = J(1-sigma)/(P*S): P*S*(Cp-Cis/K)*Pe/(exp(Pe)-1) =
    # J(1-sigma)*(Cp-Cis/K)/(exp(Pe)-1). Avoids exp() overflow when a pore is
    # closed (Pe->Inf gives finite/Inf = 0); identical to the published form.
    extrav_heart <- jl_heart * (1 - sigl_heart) * (cp_heart + (cp_heart - cis_heart / kp_interstitial) / (exp(pel_heart) - 1)) + js_heart * (1 - sigs_heart) * (cp_heart + (cp_heart - cis_heart / kp_interstitial) / (exp(pes_heart) - 1))
    extrav_kidney <- jl_kidney * (1 - sigl_kidney) * (cp_kidney + (cp_kidney - cis_kidney / kp_interstitial) / (exp(pel_kidney) - 1)) + js_kidney * (1 - sigs_kidney) * (cp_kidney + (cp_kidney - cis_kidney / kp_interstitial) / (exp(pes_kidney) - 1))
    extrav_muscle <- jl_muscle * (1 - sigl_muscle) * (cp_muscle + (cp_muscle - cis_muscle / kp_interstitial) / (exp(pel_muscle) - 1)) + js_muscle * (1 - sigs_muscle) * (cp_muscle + (cp_muscle - cis_muscle / kp_interstitial) / (exp(pes_muscle) - 1))
    extrav_skin <- jl_skin * (1 - sigl_skin) * (cp_skin + (cp_skin - cis_skin / kp_interstitial) / (exp(pel_skin) - 1)) + js_skin * (1 - sigs_skin) * (cp_skin + (cp_skin - cis_skin / kp_interstitial) / (exp(pes_skin) - 1))
    extrav_brain <- jl_brain * (1 - sigl_brain) * (cp_brain + (cp_brain - cis_brain / kp_interstitial) / (exp(pel_brain) - 1)) + js_brain * (1 - sigs_brain) * (cp_brain + (cp_brain - cis_brain / kp_interstitial) / (exp(pes_brain) - 1))
    extrav_adipose <- jl_adipose * (1 - sigl_adipose) * (cp_adipose + (cp_adipose - cis_adipose / kp_interstitial) / (exp(pel_adipose) - 1)) + js_adipose * (1 - sigs_adipose) * (cp_adipose + (cp_adipose - cis_adipose / kp_interstitial) / (exp(pes_adipose) - 1))
    extrav_gonads <- jl_gonads * (1 - sigl_gonads) * (cp_gonads + (cp_gonads - cis_gonads / kp_interstitial) / (exp(pel_gonads) - 1)) + js_gonads * (1 - sigs_gonads) * (cp_gonads + (cp_gonads - cis_gonads / kp_interstitial) / (exp(pes_gonads) - 1))
    extrav_liver <- jl_liver * (1 - sigl_liver) * (cp_liver + (cp_liver - cis_liver / kp_interstitial) / (exp(pel_liver) - 1)) + js_liver * (1 - sigs_liver) * (cp_liver + (cp_liver - cis_liver / kp_interstitial) / (exp(pes_liver) - 1))
    extrav_stomach <- jl_stomach * (1 - sigl_stomach) * (cp_stomach + (cp_stomach - cis_stomach / kp_interstitial) / (exp(pel_stomach) - 1)) + js_stomach * (1 - sigs_stomach) * (cp_stomach + (cp_stomach - cis_stomach / kp_interstitial) / (exp(pes_stomach) - 1))
    extrav_spleen <- jl_spleen * (1 - sigl_spleen) * (cp_spleen + (cp_spleen - cis_spleen / kp_interstitial) / (exp(pel_spleen) - 1)) + js_spleen * (1 - sigs_spleen) * (cp_spleen + (cp_spleen - cis_spleen / kp_interstitial) / (exp(pes_spleen) - 1))
    extrav_pancreas <- jl_pancreas * (1 - sigl_pancreas) * (cp_pancreas + (cp_pancreas - cis_pancreas / kp_interstitial) / (exp(pel_pancreas) - 1)) + js_pancreas * (1 - sigs_pancreas) * (cp_pancreas + (cp_pancreas - cis_pancreas / kp_interstitial) / (exp(pes_pancreas) - 1))
    extrav_small_intestine <- jl_small_intestine * (1 - sigl_small_intestine) * (cp_small_intestine + (cp_small_intestine - cis_small_intestine / kp_interstitial) / (exp(pel_small_intestine) - 1)) + js_small_intestine * (1 - sigs_small_intestine) * (cp_small_intestine + (cp_small_intestine - cis_small_intestine / kp_interstitial) / (exp(pes_small_intestine) - 1))
    extrav_large_intestine <- jl_large_intestine * (1 - sigl_large_intestine) * (cp_large_intestine + (cp_large_intestine - cis_large_intestine / kp_interstitial) / (exp(pel_large_intestine) - 1)) + js_large_intestine * (1 - sigs_large_intestine) * (cp_large_intestine + (cp_large_intestine - cis_large_intestine / kp_interstitial) / (exp(pes_large_intestine) - 1))
    extrav_bone <- jl_bone * (1 - sigl_bone) * (cp_bone + (cp_bone - cis_bone / kp_interstitial) / (exp(pel_bone) - 1)) + js_bone * (1 - sigs_bone) * (cp_bone + (cp_bone - cis_bone / kp_interstitial) / (exp(pes_bone) - 1))
    extrav_lung <- jl_lung * (1 - sigl_lung) * (cp_lung + (cp_lung - cis_lung / kp_interstitial) / (exp(pel_lung) - 1)) + js_lung * (1 - sigs_lung) * (cp_lung + (cp_lung - cis_lung / kp_interstitial) / (exp(pes_lung) - 1))

    # Intraperitoneal depot (S24). Dose enters with bioavailability fbio;
    # absorbed first-order (kabs) into the portal organs (S13) and lymph (S3).
    d/dt(aip) <- -ka * aip
    f(aip) <- f_bioavailability_intraperitoneal

    # Blood plasma (S1): systemic venous return (splanchnic organs drain via the
    # liver), lymph return, outflow to lung, and plasma-macrophage phagocytosis.
    d/dt(aplasma) <- (plq_heart - lf_heart) * cp_heart + (plq_kidney - lf_kidney) * cp_kidney + (plq_muscle - lf_muscle) * cp_muscle + (plq_skin - lf_skin) * cp_skin + (plq_brain - lf_brain) * cp_brain + (plq_adipose - lf_adipose) * cp_adipose + (plq_gonads - lf_gonads) * cp_gonads + (plq_bone - lf_bone) * cp_bone + (plq_liver - lf_liver + plq_stomach - lf_stomach + plq_spleen - lf_spleen + plq_pancreas - lf_pancreas + plq_small_intestine - lf_small_intestine + plq_large_intestine - lf_large_intestine) * cp_liver + llymphnode * clymph - plq_lung * cplasma - kphagocytosis_max * vpm * mm_plasma * cplasma + k_pinocytosis * vpm * cpm
    # Plasma macrophages (S2).
    d/dt(apm) <- kphagocytosis_max * vpm * mm_plasma * cplasma - k_pinocytosis * apm

    # Lymph node (S3): IP-absorbed fraction routed to lymph, interstitial lymph
    # drainage from every organ, return to blood, and lymph-macrophage phagocytosis.
    d/dt(alymph) <- ka * aip * (1 - fportal) + (1 - reflection_lymph) * lf_heart * cis_heart + (1 - reflection_lymph) * lf_kidney * cis_kidney + (1 - reflection_lymph) * lf_muscle * cis_muscle + (1 - reflection_lymph) * lf_skin * cis_skin + (1 - reflection_lymph) * lf_brain * cis_brain + (1 - reflection_lymph) * lf_adipose * cis_adipose + (1 - reflection_lymph) * lf_gonads * cis_gonads + (1 - reflection_lymph) * lf_liver * cis_liver + (1 - reflection_lymph) * lf_stomach * cis_stomach + (1 - reflection_lymph) * lf_spleen * cis_spleen + (1 - reflection_lymph) * lf_pancreas * cis_pancreas + (1 - reflection_lymph) * lf_small_intestine * cis_small_intestine + (1 - reflection_lymph) * lf_large_intestine * cis_large_intestine + (1 - reflection_lymph) * lf_bone * cis_bone + (1 - reflection_lymph) * lf_lung * cis_lung - llymphnode * clymph - kphagocytosis_max * vlm * mm_lymph * clymph + k_pinocytosis * vlm * clm
    # Lymph-node macrophages (S4).
    d/dt(alm) <- kphagocytosis_max * vlm * mm_lymph * clymph - k_pinocytosis * alm

    # Organ plasma spaces. Arterial inflow is lung plasma (S5); the lung draws
    # from blood plasma (S6); the liver additionally receives portal venous inflow (S7).
    d/dt(ap_heart) <- plq_heart * cp_lung - (plq_heart - lf_heart) * cp_heart - extrav_heart - k_pinocytosis * ve_heart * cp_heart * f_pinocytosis_plasma + k_pinocytosis * ve_heart * ce_heart * f_exocytosis_plasma
    d/dt(ap_kidney) <- plq_kidney * cp_lung - (plq_kidney - lf_kidney) * cp_kidney - extrav_kidney - k_pinocytosis * ve_kidney * cp_kidney * f_pinocytosis_plasma + k_pinocytosis * ve_kidney * ce_kidney * f_exocytosis_plasma
    d/dt(ap_muscle) <- plq_muscle * cp_lung - (plq_muscle - lf_muscle) * cp_muscle - extrav_muscle - k_pinocytosis * ve_muscle * cp_muscle * f_pinocytosis_plasma + k_pinocytosis * ve_muscle * ce_muscle * f_exocytosis_plasma
    d/dt(ap_skin) <- plq_skin * cp_lung - (plq_skin - lf_skin) * cp_skin - extrav_skin - k_pinocytosis * ve_skin * cp_skin * f_pinocytosis_plasma + k_pinocytosis * ve_skin * ce_skin * f_exocytosis_plasma
    d/dt(ap_brain) <- plq_brain * cp_lung - (plq_brain - lf_brain) * cp_brain - extrav_brain - k_pinocytosis * ve_brain * cp_brain * f_pinocytosis_plasma + k_pinocytosis * ve_brain * ce_brain * f_exocytosis_plasma
    d/dt(ap_adipose) <- plq_adipose * cp_lung - (plq_adipose - lf_adipose) * cp_adipose - extrav_adipose - k_pinocytosis * ve_adipose * cp_adipose * f_pinocytosis_plasma + k_pinocytosis * ve_adipose * ce_adipose * f_exocytosis_plasma
    d/dt(ap_gonads) <- plq_gonads * cp_lung - (plq_gonads - lf_gonads) * cp_gonads - extrav_gonads - k_pinocytosis * ve_gonads * cp_gonads * f_pinocytosis_plasma + k_pinocytosis * ve_gonads * ce_gonads * f_exocytosis_plasma
    d/dt(ap_stomach) <- plq_stomach * cp_lung - (plq_stomach - lf_stomach) * cp_stomach - extrav_stomach - k_pinocytosis * ve_stomach * cp_stomach * f_pinocytosis_plasma + k_pinocytosis * ve_stomach * ce_stomach * f_exocytosis_plasma
    d/dt(ap_spleen) <- plq_spleen * cp_lung - (plq_spleen - lf_spleen) * cp_spleen - extrav_spleen - k_pinocytosis * ve_spleen * cp_spleen * f_pinocytosis_plasma + k_pinocytosis * ve_spleen * ce_spleen * f_exocytosis_plasma
    d/dt(ap_pancreas) <- plq_pancreas * cp_lung - (plq_pancreas - lf_pancreas) * cp_pancreas - extrav_pancreas - k_pinocytosis * ve_pancreas * cp_pancreas * f_pinocytosis_plasma + k_pinocytosis * ve_pancreas * ce_pancreas * f_exocytosis_plasma
    d/dt(ap_small_intestine) <- plq_small_intestine * cp_lung - (plq_small_intestine - lf_small_intestine) * cp_small_intestine - extrav_small_intestine - k_pinocytosis * ve_small_intestine * cp_small_intestine * f_pinocytosis_plasma + k_pinocytosis * ve_small_intestine * ce_small_intestine * f_exocytosis_plasma
    d/dt(ap_large_intestine) <- plq_large_intestine * cp_lung - (plq_large_intestine - lf_large_intestine) * cp_large_intestine - extrav_large_intestine - k_pinocytosis * ve_large_intestine * cp_large_intestine * f_pinocytosis_plasma + k_pinocytosis * ve_large_intestine * ce_large_intestine * f_exocytosis_plasma
    d/dt(ap_bone) <- plq_bone * cp_lung - (plq_bone - lf_bone) * cp_bone - extrav_bone - k_pinocytosis * ve_bone * cp_bone * f_pinocytosis_plasma + k_pinocytosis * ve_bone * ce_bone * f_exocytosis_plasma
    d/dt(ap_lung) <- plq_lung * cplasma - (plq_lung - lf_lung) * cp_lung - extrav_lung - k_pinocytosis * ve_lung * cp_lung * f_pinocytosis_plasma + k_pinocytosis * ve_lung * ce_lung * f_exocytosis_plasma
    d/dt(ap_liver) <- plq_liver * cp_lung + (plq_stomach - lf_stomach) * cp_stomach + (plq_spleen - lf_spleen) * cp_spleen + (plq_pancreas - lf_pancreas) * cp_pancreas + (plq_small_intestine - lf_small_intestine) * cp_small_intestine + (plq_large_intestine - lf_large_intestine) * cp_large_intestine - (plq_liver - lf_liver + plq_stomach - lf_stomach + plq_spleen - lf_spleen + plq_pancreas - lf_pancreas + plq_small_intestine - lf_small_intestine + plq_large_intestine - lf_large_intestine) * cp_liver - extrav_liver - k_pinocytosis * ve_liver * cp_liver * f_pinocytosis_plasma + k_pinocytosis * ve_liver * ce_liver * f_exocytosis_plasma - kphagocytosis_max * mm_liver * vm_liver * cp_liver * f_phagocytosis_plasma_liver + k_pinocytosis * vm_liver * cm_liver * fmrec

    # Vascular endothelium (S10): pinocytosis from plasma (fup) and interstitium
    # (1 - fup), exocytosis at clup.
    d/dt(ae_heart) <- k_pinocytosis * ve_heart * (cp_heart * f_pinocytosis_plasma + cis_heart * (1 - f_pinocytosis_plasma)) - k_pinocytosis * ae_heart
    d/dt(ae_kidney) <- k_pinocytosis * ve_kidney * (cp_kidney * f_pinocytosis_plasma + cis_kidney * (1 - f_pinocytosis_plasma)) - k_pinocytosis * ae_kidney
    d/dt(ae_muscle) <- k_pinocytosis * ve_muscle * (cp_muscle * f_pinocytosis_plasma + cis_muscle * (1 - f_pinocytosis_plasma)) - k_pinocytosis * ae_muscle
    d/dt(ae_skin) <- k_pinocytosis * ve_skin * (cp_skin * f_pinocytosis_plasma + cis_skin * (1 - f_pinocytosis_plasma)) - k_pinocytosis * ae_skin
    d/dt(ae_brain) <- k_pinocytosis * ve_brain * (cp_brain * f_pinocytosis_plasma + cis_brain * (1 - f_pinocytosis_plasma)) - k_pinocytosis * ae_brain
    d/dt(ae_adipose) <- k_pinocytosis * ve_adipose * (cp_adipose * f_pinocytosis_plasma + cis_adipose * (1 - f_pinocytosis_plasma)) - k_pinocytosis * ae_adipose
    d/dt(ae_gonads) <- k_pinocytosis * ve_gonads * (cp_gonads * f_pinocytosis_plasma + cis_gonads * (1 - f_pinocytosis_plasma)) - k_pinocytosis * ae_gonads
    d/dt(ae_liver) <- k_pinocytosis * ve_liver * (cp_liver * f_pinocytosis_plasma + cis_liver * (1 - f_pinocytosis_plasma)) - k_pinocytosis * ae_liver
    d/dt(ae_stomach) <- k_pinocytosis * ve_stomach * (cp_stomach * f_pinocytosis_plasma + cis_stomach * (1 - f_pinocytosis_plasma)) - k_pinocytosis * ae_stomach
    d/dt(ae_spleen) <- k_pinocytosis * ve_spleen * (cp_spleen * f_pinocytosis_plasma + cis_spleen * (1 - f_pinocytosis_plasma)) - k_pinocytosis * ae_spleen
    d/dt(ae_pancreas) <- k_pinocytosis * ve_pancreas * (cp_pancreas * f_pinocytosis_plasma + cis_pancreas * (1 - f_pinocytosis_plasma)) - k_pinocytosis * ae_pancreas
    d/dt(ae_small_intestine) <- k_pinocytosis * ve_small_intestine * (cp_small_intestine * f_pinocytosis_plasma + cis_small_intestine * (1 - f_pinocytosis_plasma)) - k_pinocytosis * ae_small_intestine
    d/dt(ae_large_intestine) <- k_pinocytosis * ve_large_intestine * (cp_large_intestine * f_pinocytosis_plasma + cis_large_intestine * (1 - f_pinocytosis_plasma)) - k_pinocytosis * ae_large_intestine
    d/dt(ae_bone) <- k_pinocytosis * ve_bone * (cp_bone * f_pinocytosis_plasma + cis_bone * (1 - f_pinocytosis_plasma)) - k_pinocytosis * ae_bone
    d/dt(ae_lung) <- k_pinocytosis * ve_lung * (cp_lung * f_pinocytosis_plasma + cis_lung * (1 - f_pinocytosis_plasma)) - k_pinocytosis * ae_lung

    # Organ macrophages: saturable phagocytosis from interstitium (S8); Kupffer
    # cells in liver also phagocytose directly from plasma (fmup) (S9).
    d/dt(am_heart) <- kphagocytosis_max * vm_heart * mm_heart * cis_heart - k_pinocytosis * am_heart
    d/dt(am_kidney) <- kphagocytosis_max * vm_kidney * mm_kidney * cis_kidney - k_pinocytosis * am_kidney
    d/dt(am_muscle) <- kphagocytosis_max * vm_muscle * mm_muscle * cis_muscle - k_pinocytosis * am_muscle
    d/dt(am_skin) <- kphagocytosis_max * vm_skin * mm_skin * cis_skin - k_pinocytosis * am_skin
    d/dt(am_brain) <- kphagocytosis_max * vm_brain * mm_brain * cis_brain - k_pinocytosis * am_brain
    d/dt(am_adipose) <- kphagocytosis_max * vm_adipose * mm_adipose * cis_adipose - k_pinocytosis * am_adipose
    d/dt(am_gonads) <- kphagocytosis_max * vm_gonads * mm_gonads * cis_gonads - k_pinocytosis * am_gonads
    d/dt(am_stomach) <- kphagocytosis_max * vm_stomach * mm_stomach * cis_stomach - k_pinocytosis * am_stomach
    d/dt(am_spleen) <- kphagocytosis_max * vm_spleen * mm_spleen * cis_spleen - k_pinocytosis * am_spleen
    d/dt(am_pancreas) <- kphagocytosis_max * vm_pancreas * mm_pancreas * cis_pancreas - k_pinocytosis * am_pancreas
    d/dt(am_small_intestine) <- kphagocytosis_max * vm_small_intestine * mm_small_intestine * cis_small_intestine - k_pinocytosis * am_small_intestine
    d/dt(am_large_intestine) <- kphagocytosis_max * vm_large_intestine * mm_large_intestine * cis_large_intestine - k_pinocytosis * am_large_intestine
    d/dt(am_bone) <- kphagocytosis_max * vm_bone * mm_bone * cis_bone - k_pinocytosis * am_bone
    d/dt(am_lung) <- kphagocytosis_max * vm_lung * mm_lung * cis_lung - k_pinocytosis * am_lung
    d/dt(am_liver) <- kphagocytosis_max * vm_liver * mm_liver * (cp_liver * f_phagocytosis_plasma_liver + cis_liver * (1 - f_phagocytosis_plasma_liver)) - k_pinocytosis * am_liver

    # Organ interstitial spaces (S12): two-pore influx, lymph drainage,
    # endothelial and macrophage exchange.
    d/dt(ais_heart) <- extrav_heart - (1 - reflection_lymph) * lf_heart * cis_heart - k_pinocytosis * ve_heart * cis_heart * (1 - f_pinocytosis_plasma) + k_pinocytosis * ve_heart * ce_heart * (1 - f_exocytosis_plasma) - kphagocytosis_max * mm_heart * vm_heart * cis_heart + k_pinocytosis * vm_heart * cm_heart
    d/dt(ais_kidney) <- extrav_kidney - (1 - reflection_lymph) * lf_kidney * cis_kidney - k_pinocytosis * ve_kidney * cis_kidney * (1 - f_pinocytosis_plasma) + k_pinocytosis * ve_kidney * ce_kidney * (1 - f_exocytosis_plasma) - kphagocytosis_max * mm_kidney * vm_kidney * cis_kidney + k_pinocytosis * vm_kidney * cm_kidney
    d/dt(ais_muscle) <- extrav_muscle - (1 - reflection_lymph) * lf_muscle * cis_muscle - k_pinocytosis * ve_muscle * cis_muscle * (1 - f_pinocytosis_plasma) + k_pinocytosis * ve_muscle * ce_muscle * (1 - f_exocytosis_plasma) - kphagocytosis_max * mm_muscle * vm_muscle * cis_muscle + k_pinocytosis * vm_muscle * cm_muscle
    d/dt(ais_skin) <- extrav_skin - (1 - reflection_lymph) * lf_skin * cis_skin - k_pinocytosis * ve_skin * cis_skin * (1 - f_pinocytosis_plasma) + k_pinocytosis * ve_skin * ce_skin * (1 - f_exocytosis_plasma) - kphagocytosis_max * mm_skin * vm_skin * cis_skin + k_pinocytosis * vm_skin * cm_skin
    d/dt(ais_brain) <- extrav_brain - (1 - reflection_lymph) * lf_brain * cis_brain - k_pinocytosis * ve_brain * cis_brain * (1 - f_pinocytosis_plasma) + k_pinocytosis * ve_brain * ce_brain * (1 - f_exocytosis_plasma) - kphagocytosis_max * mm_brain * vm_brain * cis_brain + k_pinocytosis * vm_brain * cm_brain
    d/dt(ais_adipose) <- extrav_adipose - (1 - reflection_lymph) * lf_adipose * cis_adipose - k_pinocytosis * ve_adipose * cis_adipose * (1 - f_pinocytosis_plasma) + k_pinocytosis * ve_adipose * ce_adipose * (1 - f_exocytosis_plasma) - kphagocytosis_max * mm_adipose * vm_adipose * cis_adipose + k_pinocytosis * vm_adipose * cm_adipose
    d/dt(ais_gonads) <- extrav_gonads - (1 - reflection_lymph) * lf_gonads * cis_gonads - k_pinocytosis * ve_gonads * cis_gonads * (1 - f_pinocytosis_plasma) + k_pinocytosis * ve_gonads * ce_gonads * (1 - f_exocytosis_plasma) - kphagocytosis_max * mm_gonads * vm_gonads * cis_gonads + k_pinocytosis * vm_gonads * cm_gonads
    d/dt(ais_bone) <- extrav_bone - (1 - reflection_lymph) * lf_bone * cis_bone - k_pinocytosis * ve_bone * cis_bone * (1 - f_pinocytosis_plasma) + k_pinocytosis * ve_bone * ce_bone * (1 - f_exocytosis_plasma) - kphagocytosis_max * mm_bone * vm_bone * cis_bone + k_pinocytosis * vm_bone * cm_bone
    d/dt(ais_lung) <- extrav_lung - (1 - reflection_lymph) * lf_lung * cis_lung - k_pinocytosis * ve_lung * cis_lung * (1 - f_pinocytosis_plasma) + k_pinocytosis * ve_lung * ce_lung * (1 - f_exocytosis_plasma) - kphagocytosis_max * mm_lung * vm_lung * cis_lung + k_pinocytosis * vm_lung * cm_lung
    # Portal organs (S13) add the IP-absorbed dose partitioned by organ volume.
    d/dt(ais_stomach) <- ka * aip * fportal * (v_stomach / vportal) + extrav_stomach - (1 - reflection_lymph) * lf_stomach * cis_stomach - k_pinocytosis * ve_stomach * cis_stomach * (1 - f_pinocytosis_plasma) + k_pinocytosis * ve_stomach * ce_stomach * (1 - f_exocytosis_plasma) - kphagocytosis_max * mm_stomach * vm_stomach * cis_stomach + k_pinocytosis * vm_stomach * cm_stomach
    d/dt(ais_spleen) <- ka * aip * fportal * (v_spleen / vportal) + extrav_spleen - (1 - reflection_lymph) * lf_spleen * cis_spleen - k_pinocytosis * ve_spleen * cis_spleen * (1 - f_pinocytosis_plasma) + k_pinocytosis * ve_spleen * ce_spleen * (1 - f_exocytosis_plasma) - kphagocytosis_max * mm_spleen * vm_spleen * cis_spleen + k_pinocytosis * vm_spleen * cm_spleen
    d/dt(ais_pancreas) <- ka * aip * fportal * (v_pancreas / vportal) + extrav_pancreas - (1 - reflection_lymph) * lf_pancreas * cis_pancreas - k_pinocytosis * ve_pancreas * cis_pancreas * (1 - f_pinocytosis_plasma) + k_pinocytosis * ve_pancreas * ce_pancreas * (1 - f_exocytosis_plasma) - kphagocytosis_max * mm_pancreas * vm_pancreas * cis_pancreas + k_pinocytosis * vm_pancreas * cm_pancreas
    d/dt(ais_small_intestine) <- ka * aip * fportal * (v_small_intestine / vportal) + extrav_small_intestine - (1 - reflection_lymph) * lf_small_intestine * cis_small_intestine - k_pinocytosis * ve_small_intestine * cis_small_intestine * (1 - f_pinocytosis_plasma) + k_pinocytosis * ve_small_intestine * ce_small_intestine * (1 - f_exocytosis_plasma) - kphagocytosis_max * mm_small_intestine * vm_small_intestine * cis_small_intestine + k_pinocytosis * vm_small_intestine * cm_small_intestine
    d/dt(ais_large_intestine) <- ka * aip * fportal * (v_large_intestine / vportal) + extrav_large_intestine - (1 - reflection_lymph) * lf_large_intestine * cis_large_intestine - k_pinocytosis * ve_large_intestine * cis_large_intestine * (1 - f_pinocytosis_plasma) + k_pinocytosis * ve_large_intestine * ce_large_intestine * (1 - f_exocytosis_plasma) - kphagocytosis_max * mm_large_intestine * vm_large_intestine * cis_large_intestine + k_pinocytosis * vm_large_intestine * cm_large_intestine
    # Liver interstitium (S14) also exchanges with hepatocytes and splits the
    # macrophage flux (1 - fmup / 1 - fmrec), the fmup share going via plasma (S7/S9).
    d/dt(ais_liver) <- extrav_liver - (1 - reflection_lymph) * lf_liver * cis_liver - k_pinocytosis * ve_liver * cis_liver * (1 - f_pinocytosis_plasma) + k_pinocytosis * ve_liver * ce_liver * (1 - f_exocytosis_plasma) - kphagocytosis_max * mm_liver * vm_liver * cis_liver * (1 - f_phagocytosis_plasma_liver) + k_pinocytosis * vm_liver * cm_liver * (1 - fmrec) - k_pinocytosis * vh_liver * cis_liver + k_pinocytosis * vh_liver * ch_liver
    # Liver hepatocytes (S11): pinocytosis from interstitium, exocytosis, biliary excretion.
    d/dt(ah_liver) <- k_pinocytosis * vh_liver * cis_liver - k_pinocytosis * ah_liver - kbile * ah_liver

    # Total gold per organ (ug) = sum of all sub-compartment amounts, the quantity
    # measured in a dissected organ (vascular blood included). Intestine is the
    # summed small + large intestine, as reported by Balasubramanian.
    Aliver <- ap_liver + ae_liver + am_liver + ais_liver + ah_liver
    Aspleen <- ap_spleen + ae_spleen + am_spleen + ais_spleen
    Alung <- ap_lung + ae_lung + am_lung + ais_lung
    Akidney <- ap_kidney + ae_kidney + am_kidney + ais_kidney
    Astomach <- ap_stomach + ae_stomach + am_stomach + ais_stomach
    Aintestine <- ap_small_intestine + ae_small_intestine + am_small_intestine + ais_small_intestine + ap_large_intestine + ae_large_intestine + am_large_intestine + ais_large_intestine
    Aliver ~ prop(propSd_Aliver)
    Aspleen ~ prop(propSd_Aspleen)
    Alung ~ prop(propSd_Alung)
    Akidney ~ prop(propSd_Akidney)
    Astomach ~ prop(propSd_Astomach)
    Aintestine ~ prop(propSd_Aintestine)
  })
}
