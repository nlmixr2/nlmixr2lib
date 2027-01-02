Nishiyama_2019_metformin_cimetidine_ddi_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, transporter-mediated drug-drug interaction). The",
    "metformin and cimetidine PBPK models of Nishiyama 2019 solved",
    "simultaneously, with cimetidine acting as a competitive inhibitor of",
    "the metformin carriers OCT1 (hepatic basolateral), OCT2 (renal",
    "basolateral) and MATE1/MATE2-K (renal luminal). This is the model",
    "behind the paper's headline result: because the electrogenic OCT",
    "steps are driven by a CONSTANT rather than a concentration-dependent",
    "membrane potential, the observed interaction is reproduced using",
    "inhibition constants measured in vitro, whereas the earlier",
    "published models needed those constants lowered 8- to 500-fold. The",
    "simulation also identifies MATE inhibition, not OCT2 inhibition, as",
    "the mechanism: the predicted AUC, Cmax and renal-clearance ratios",
    "are insensitive to the OCT2 Ki across its whole reported range and",
    "strongly sensitive to the MATE Ki. Dosing the cimetidine states with",
    "zero amount recovers the control arm exactly, so the same model",
    "object gives both arms of the interaction. The metformin parameters",
    "are the 250 mg fit, which is the dose of the interaction study;",
    "beta_kidney is shipped at 0.1 with the matching RMATE/dif of 183,",
    "and the three other beta_kidney / RMATE/dif pairs the authors",
    "carried are tabulated in the vignette. The Ki values shipped are the",
    "in vitro geometric means; the vignette also runs the fitted in vivo",
    "MATE Ki of Table 3. No between-subject variability or residual-error",
    "model is reported, so propSd is a placeholder and there are no etas.",
    "NOTE: a 2020 erratum (doi:10.1002/psp4.12539) states that the",
    "authors' software computed the hepatic intrinsic metabolic clearance",
    "CLint,met without the membrane-potential-driven OCT1-mediated efflux",
    "term, and that correcting it raised the hepatic share of total",
    "clearance from 15% to 23% and changed the fitted ka, ktrans and",
    "RMATE/dif. The erratum does not print the refitted values, so this",
    "model keeps the equation as the authors ran it (erratum eq. 1),",
    "which is the only form consistent with the published Table 1 and Table 3",
    "parameters; see the vignette section 'Published erratum'."
  )
  reference <- paste(
    "Nishiyama K, Toshimoto K, Lee W, Ishiguro N, Bister B, Sugiyama Y.",
    "Physiologically-Based Pharmacokinetic Modeling Analysis for",
    "Quantitative Prediction of Renal Transporter-Mediated Interactions",
    "Between Metformin and Cimetidine.",
    "CPT Pharmacometrics Syst Pharmacol. 2019;8(6):396-406.",
    "doi:10.1002/psp4.12398.",
    "Erratum: CPT Pharmacometrics Syst Pharmacol. 2020;9:606-608.",
    "doi:10.1002/psp4.12539.",
    "The two ODE systems are transcribed from Supplementary Material S2",
    "(PSP4-8-396-s008.pdf) and the Supplemental Text (PSP4-8-396-s007.pdf);",
    "the competitive-inhibition term is Methods eq. 15. Metformin",
    "parameters are Table S1 (PSP4-8-396-s003.pdf) and Table 1 (250 mg",
    "panel); cimetidine parameters are Table S4 (PSP4-8-396-s006.pdf);",
    "physiology is Tables S2 and S3 (PSP4-8-396-s004.pdf and",
    "PSP4-8-396-s005.pdf); the in vitro Ki values and their ranges are the",
    "footnote to Table 2 and the fitted in vivo MATE Ki values are Table 3.",
    "The clinical interaction data reproduced are Somogyi A et al.,",
    "Br J Clin Pharmacol. 1987;23:545-551.",
    sep = " "
  )
  vignette <- "Nishiyama_2019_metformin_cimetidine"
  units <- list(time = "h", dosing = "ug", concentration = "ug/L")
  dosing <- c("transit1_met", "intestine_cim")

  covariateData <- list()

  # Compartment vocabulary. Every state carries a `_met` or `_cim` suffix
  # because the two drugs are solved in one system, so none of them is the
  # bare canonical name; the stems are those of the two companion models
  # Nishiyama_2019_metformin_pbpk.R and Nishiyama_2019_cimetidine_pbpk.R,
  # which document them.
  paper_specific_compartments <- c(
    "intestine_cim",
    "a_feces_cim",
    "blood_cim",
    "muscle_cim",
    "skin_cim",
    "adipose_cim",
    "is_liver_cim",
    "int_liver_cim",
    "a_metab_cim",
    "glom_b_cim",
    "glom_urine_cim",
    "pt1_b_cim",
    "pt2_b_cim",
    "pt3_b_cim",
    "pt1_c_cim",
    "pt2_c_cim",
    "pt3_c_cim",
    "pt1_urine_cim",
    "pt2_urine_cim",
    "pt3_urine_cim",
    "dt_b_cim",
    "dt_c_cim",
    "dt_urine_cim",
    "cd_b_cim",
    "cd_c_cim",
    "cd_urine_cim",
    "urine_cim",
    "transit1_met",
    "intestine1_met",
    "intestine2_met",
    "intestine3_met",
    "a_feces_met",
    "plasma_met",
    "rbc_met",
    "muscle_p_met",
    "muscle_e_met",
    "skin_p_met",
    "skin_e_met",
    "adipose_p_met",
    "adipose_e_met",
    "is_liver1_p_met",
    "is_liver2_p_met",
    "is_liver3_p_met",
    "is_liver4_p_met",
    "is_liver5_p_met",
    "is_liver1_e_met",
    "is_liver2_e_met",
    "is_liver3_e_met",
    "is_liver4_e_met",
    "is_liver5_e_met",
    "int_liver1_met",
    "int_liver2_met",
    "int_liver3_met",
    "int_liver4_met",
    "int_liver5_met",
    "a_metab_met",
    "glom_p_met",
    "glom_e_met",
    "glom_urine_met",
    "pt1_p_met",
    "pt2_p_met",
    "pt3_p_met",
    "pt1_e_met",
    "pt2_e_met",
    "pt3_e_met",
    "pt1_c_met",
    "pt2_c_met",
    "pt3_c_met",
    "pt1_urine_met",
    "pt2_urine_met",
    "pt3_urine_met",
    "dt_p_met",
    "dt_e_met",
    "dt_c_met",
    "dt_urine_met",
    "cd_p_met",
    "cd_e_met",
    "cd_c_met",
    "cd_urine_met",
    "urine_met"
  )
  paper_specific_parameters <- c(
    "sa_urine_cd",
    "sa_urine_dt",
    "sa_urine_pt",
    "ph_urine_pt_cim",
    "ph_urine_dt_cim",
    "ph_urine_cd_cim",
    "volt_urine_pt",
    "volt_urine_dt",
    "volt_urine_cd",
    "lktrans_met",
    "r_oct1_met",
    "volt_h",
    "pd_met",
    "r_oct2_met",
    "lr_mate_dif_met",
    "sa_r_pt",
    "sa_r_dt",
    "sa_r_cd",
    "volt_vpt",
    "volt_vdt",
    "volt_vcd",
    "ratio_pd_ion_union_cim",
    "rb_cim",
    "pd_cim",
    "r_oct2_cim",
    "ph_b_cim",
    "ph_c_cim"
  )

  compartmentData <- list(
    intestine_cim = list(analyte = "cimetidine", units = "ug", specimen = "administration site", verified = TRUE),
    a_feces_cim = list(analyte = "cimetidine", units = "ug", specimen = "faeces", verified = TRUE),
    blood_cim = list(analyte = "cimetidine", units = "ug", specimen = "whole blood", verified = TRUE),
    muscle_cim = list(analyte = "cimetidine", units = "ug", specimen = "tissue", verified = TRUE),
    skin_cim = list(analyte = "cimetidine", units = "ug", specimen = "tissue", verified = TRUE),
    adipose_cim = list(analyte = "cimetidine", units = "ug", specimen = "tissue", verified = TRUE),
    is_liver_cim = list(analyte = "cimetidine", units = "ug", specimen = "whole blood", verified = TRUE),
    int_liver_cim = list(analyte = "cimetidine", units = "ug", specimen = "tissue", verified = TRUE),
    a_metab_cim = list(analyte = "cimetidine", units = "ug", specimen = "not applicable", verified = TRUE),
    glom_b_cim = list(analyte = "cimetidine", units = "ug", specimen = "whole blood", verified = TRUE),
    glom_urine_cim = list(analyte = "cimetidine", units = "ug", specimen = "urine", verified = TRUE),
    pt1_b_cim = list(analyte = "cimetidine", units = "ug", specimen = "whole blood", verified = TRUE),
    pt2_b_cim = list(analyte = "cimetidine", units = "ug", specimen = "whole blood", verified = TRUE),
    pt3_b_cim = list(analyte = "cimetidine", units = "ug", specimen = "whole blood", verified = TRUE),
    pt1_c_cim = list(analyte = "cimetidine", units = "ug", specimen = "tissue", verified = TRUE),
    pt2_c_cim = list(analyte = "cimetidine", units = "ug", specimen = "tissue", verified = TRUE),
    pt3_c_cim = list(analyte = "cimetidine", units = "ug", specimen = "tissue", verified = TRUE),
    pt1_urine_cim = list(analyte = "cimetidine", units = "ug", specimen = "urine", verified = TRUE),
    pt2_urine_cim = list(analyte = "cimetidine", units = "ug", specimen = "urine", verified = TRUE),
    pt3_urine_cim = list(analyte = "cimetidine", units = "ug", specimen = "urine", verified = TRUE),
    dt_b_cim = list(analyte = "cimetidine", units = "ug", specimen = "whole blood", verified = TRUE),
    dt_c_cim = list(analyte = "cimetidine", units = "ug", specimen = "tissue", verified = TRUE),
    dt_urine_cim = list(analyte = "cimetidine", units = "ug", specimen = "urine", verified = TRUE),
    cd_b_cim = list(analyte = "cimetidine", units = "ug", specimen = "whole blood", verified = TRUE),
    cd_c_cim = list(analyte = "cimetidine", units = "ug", specimen = "tissue", verified = TRUE),
    cd_urine_cim = list(analyte = "cimetidine", units = "ug", specimen = "urine", verified = TRUE),
    urine_cim = list(analyte = "cimetidine", units = "ug", specimen = "urine", verified = TRUE),
    transit1_met = list(analyte = "metformin", units = "ug", specimen = "administration site", verified = TRUE),
    intestine1_met = list(analyte = "metformin", units = "ug", specimen = "administration site", verified = TRUE),
    intestine2_met = list(analyte = "metformin", units = "ug", specimen = "administration site", verified = TRUE),
    intestine3_met = list(analyte = "metformin", units = "ug", specimen = "administration site", verified = TRUE),
    a_feces_met = list(analyte = "metformin", units = "ug", specimen = "faeces", verified = TRUE),
    plasma_met = list(analyte = "metformin", units = "ug", specimen = "plasma", verified = TRUE),
    rbc_met = list(analyte = "metformin", units = "ug", specimen = "blood cell", verified = TRUE),
    muscle_p_met = list(analyte = "metformin", units = "ug", specimen = "plasma", verified = TRUE),
    muscle_e_met = list(analyte = "metformin", units = "ug", specimen = "blood cell", verified = TRUE),
    skin_p_met = list(analyte = "metformin", units = "ug", specimen = "plasma", verified = TRUE),
    skin_e_met = list(analyte = "metformin", units = "ug", specimen = "blood cell", verified = TRUE),
    adipose_p_met = list(analyte = "metformin", units = "ug", specimen = "plasma", verified = TRUE),
    adipose_e_met = list(analyte = "metformin", units = "ug", specimen = "blood cell", verified = TRUE),
    is_liver1_p_met = list(analyte = "metformin", units = "ug", specimen = "plasma", verified = TRUE),
    is_liver2_p_met = list(analyte = "metformin", units = "ug", specimen = "plasma", verified = TRUE),
    is_liver3_p_met = list(analyte = "metformin", units = "ug", specimen = "plasma", verified = TRUE),
    is_liver4_p_met = list(analyte = "metformin", units = "ug", specimen = "plasma", verified = TRUE),
    is_liver5_p_met = list(analyte = "metformin", units = "ug", specimen = "plasma", verified = TRUE),
    is_liver1_e_met = list(analyte = "metformin", units = "ug", specimen = "blood cell", verified = TRUE),
    is_liver2_e_met = list(analyte = "metformin", units = "ug", specimen = "blood cell", verified = TRUE),
    is_liver3_e_met = list(analyte = "metformin", units = "ug", specimen = "blood cell", verified = TRUE),
    is_liver4_e_met = list(analyte = "metformin", units = "ug", specimen = "blood cell", verified = TRUE),
    is_liver5_e_met = list(analyte = "metformin", units = "ug", specimen = "blood cell", verified = TRUE),
    int_liver1_met = list(analyte = "metformin", units = "ug", specimen = "tissue", verified = TRUE),
    int_liver2_met = list(analyte = "metformin", units = "ug", specimen = "tissue", verified = TRUE),
    int_liver3_met = list(analyte = "metformin", units = "ug", specimen = "tissue", verified = TRUE),
    int_liver4_met = list(analyte = "metformin", units = "ug", specimen = "tissue", verified = TRUE),
    int_liver5_met = list(analyte = "metformin", units = "ug", specimen = "tissue", verified = TRUE),
    a_metab_met = list(analyte = "metformin", units = "ug", specimen = "not applicable", verified = TRUE),
    glom_p_met = list(analyte = "metformin", units = "ug", specimen = "plasma", verified = TRUE),
    glom_e_met = list(analyte = "metformin", units = "ug", specimen = "blood cell", verified = TRUE),
    glom_urine_met = list(analyte = "metformin", units = "ug", specimen = "urine", verified = TRUE),
    pt1_p_met = list(analyte = "metformin", units = "ug", specimen = "plasma", verified = TRUE),
    pt2_p_met = list(analyte = "metformin", units = "ug", specimen = "plasma", verified = TRUE),
    pt3_p_met = list(analyte = "metformin", units = "ug", specimen = "plasma", verified = TRUE),
    pt1_e_met = list(analyte = "metformin", units = "ug", specimen = "blood cell", verified = TRUE),
    pt2_e_met = list(analyte = "metformin", units = "ug", specimen = "blood cell", verified = TRUE),
    pt3_e_met = list(analyte = "metformin", units = "ug", specimen = "blood cell", verified = TRUE),
    pt1_c_met = list(analyte = "metformin", units = "ug", specimen = "tissue", verified = TRUE),
    pt2_c_met = list(analyte = "metformin", units = "ug", specimen = "tissue", verified = TRUE),
    pt3_c_met = list(analyte = "metformin", units = "ug", specimen = "tissue", verified = TRUE),
    pt1_urine_met = list(analyte = "metformin", units = "ug", specimen = "urine", verified = TRUE),
    pt2_urine_met = list(analyte = "metformin", units = "ug", specimen = "urine", verified = TRUE),
    pt3_urine_met = list(analyte = "metformin", units = "ug", specimen = "urine", verified = TRUE),
    dt_p_met = list(analyte = "metformin", units = "ug", specimen = "plasma", verified = TRUE),
    dt_e_met = list(analyte = "metformin", units = "ug", specimen = "blood cell", verified = TRUE),
    dt_c_met = list(analyte = "metformin", units = "ug", specimen = "tissue", verified = TRUE),
    dt_urine_met = list(analyte = "metformin", units = "ug", specimen = "urine", verified = TRUE),
    cd_p_met = list(analyte = "metformin", units = "ug", specimen = "plasma", verified = TRUE),
    cd_e_met = list(analyte = "metformin", units = "ug", specimen = "blood cell", verified = TRUE),
    cd_c_met = list(analyte = "metformin", units = "ug", specimen = "tissue", verified = TRUE),
    cd_urine_met = list(analyte = "metformin", units = "ug", specimen = "urine", verified = TRUE),
    urine_met = list(analyte = "metformin", units = "ug", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 6L,
    disease_state = "healthy adults",
    dose_range = "250 mg metformin with and without 400 mg cimetidine, single oral doses",
    notes = paste(
      "The interaction reproduced is the six-subject crossover of",
      "Somogyi et al. 1987 (Br J Clin Pharmacol 23:545-551), in which",
      "cimetidine raised the metformin plasma AUC 1.47-fold and Cmax",
      "1.72-fold and lowered renal clearance to 0.72 of control. Body",
      "physiology is the standard 70 kg adult of Davies & Morris 1993",
      "(Table S2), so the six subjects enter only as the observed",
      "summary statistics the simulation is compared against, not as a",
      "fitted population."
    )
  )

  ini({
    # =========== METFORMIN (victim) -- 250 mg fit ===========

    # ---------------------------------------------------------------
    # Absorption -- fitted (Table 1, 250 mg panel, the dose used in the
    # cimetidine interaction study). ka was estimated from the 1,500 mg
    # data and reused here; ktrans and r_mate_dif are the 250 mg fits.
    # ---------------------------------------------------------------
    lka_met <- log(0.21)
    label("Intestinal absorption rate constant (1/h)") # Table 1, 1,500 mg: ka 0.21 +/- 0.013 /h
    lktrans_met <- log(0.61)
    label("Gastric transit rate constant into the first intestinal segment (1/h)") # Table 1, 250 mg: ktrans 0.61 +/- 0.044 /h
    fafg_met <- fixed(0.84)
    label("Intestinal availability Fa x Fg (fraction)") # Table S1: FaFg 0.84 at 250 mg; back-calculated from bioavailability

    # ---------------------------------------------------------------
    # Distribution -- Table S1. Kp values are the Rodgers-Leahy-Rowland
    # in silico tissue-to-plasma ratios, tabulated by the authors.
    # ---------------------------------------------------------------
    kp_muscle_met <- fixed(2.09)
    label("Muscle-to-plasma concentration ratio (unitless)") # Table S1: Kp,muscle 2.09
    kp_skin_met <- fixed(1.46)
    label("Skin-to-plasma concentration ratio (unitless)") # Table S1: Kp,skin 1.46
    kp_adipose_met <- fixed(0.27)
    label("Adipose-to-plasma concentration ratio (unitless)") # Table S1: Kp,adipose 0.27
    kin_rbc_met <- fixed(0.006)
    label("Plasma-to-erythrocyte partitioning rate constant (1/h)") # Table S1: kin,RBC 0.006 /h
    kout_rbc_met <- fixed(0.02)
    label("Erythrocyte-to-plasma partitioning rate constant (1/h)") # Table S1: kout,RBC 0.02 /h

    # ---------------------------------------------------------------
    # Liver -- Table S1 and the Supplemental Text eqs. (1)-(7).
    # ---------------------------------------------------------------
    clint_all_met <- fixed(10.7)
    label("Overall hepatic intrinsic clearance (L/h)") # Table S1: CLint,all 10.7 L/h, held constant; back-calculated from the 250 mg intravenous data of Tucker 1981
    ratio_ps_dif_active_met <- fixed(0.186)
    label("Hepatic passive-to-active uptake clearance ratio (unitless)") # Table S1: Rdif 0.186
    f_elimination_liver_met <- fixed(0.5)
    label("Hepatic elimination fraction beta (unitless)") # Table S1: beta,liver 0.5, held constant; fitting was insensitive to 0.2 / 0.5 / 0.8
    r_oct1_met <- fixed(1.32)
    label("OCT1 influx-to-efflux clearance ratio (unitless)") # Table S1: ROCT1,inf/eff 1.32
    km_oct1_um_met <- fixed(1470)
    label("OCT1 Michaelis constant for metformin (umol/L)") # Table S1 in vitro Km: OCT1 1,470 umol/L
    volt_h <- fixed(-40)
    label("Hepatocyte plasma-membrane potential (mV)") # Table S1: membrane potential -40 mV

    # ---------------------------------------------------------------
    # Kidney -- Table S1, Table S3 and Methods eqs. (5)-(14).
    # ---------------------------------------------------------------
    pd_met <- fixed(1.8e-5)
    label("Passive permeability from the PAMPA assay (m/h)") # Table S1: Pd 1.8e-5 m/h
    r_oct2_met <- fixed(1.32)
    label("OCT2 influx-to-efflux clearance ratio (unitless)") # Table S1: ROCT2,inf/eff 1.32
    km_oct2_um_met <- fixed(1178)
    label("OCT2 Michaelis constant for metformin (umol/L)") # Table S1 in vitro Km: OCT2 geometric mean 1,178 umol/L (range 810-1,465)
    km_mate_um_met <- fixed(740)
    label("MATE Michaelis constant for metformin (umol/L)") # Table S1 in vitro Km: MATEs geometric mean 740 umol/L (range 283-1,980)
    f_elimination_kidney_met <- fixed(0.1)
    label("Renal secretion rate-determining fraction beta (unitless)") # Methods: beta,kidney not identifiable, held at 0.1, 0.3, 0.5 or 0.8; 0.1 shipped
    lr_mate_dif_met <- log(183)
    label("Ratio of MATE intrinsic clearance to luminal passive efflux clearance (unitless)") # Table 1, 250 mg, beta,kidney 0.1: RMATE/dif 183 +/- 30.1

    # ---------------------------------------------------------------
    # Body physiology -- Table S2, the standard 70 kg adult of
    # Davies & Morris 1993.
    # ---------------------------------------------------------------
    hct <- fixed(0.44)
    label("Haematocrit (fraction)") # Table S2: Ht 0.44
    v_blood <- fixed(5.20)
    label("Blood volume (L)") # Table S2: Vblood 5.20 L
    v_hepatocyte <- fixed(1.22)
    label("Hepatocyte volume (L)") # Table S2: VHC 1.22 L
    v_liver_extracellular <- fixed(0.469)
    label("Hepatic extracellular volume (L)") # Table S2: VEH 0.469 L
    v_muscle <- fixed(35.0)
    label("Muscle volume (L)") # Table S2: Vmuscle 35.0 L
    v_skin <- fixed(7.80)
    label("Skin volume (L)") # Table S2: Vskin 7.80 L
    v_adipose <- fixed(10.0)
    label("Adipose volume (L)") # Table S2: Vadipose 10.0 L
    v_kidney <- fixed(0.28)
    label("Kidney volume (L)") # Table S2: Vr 0.28 L
    q_liver <- fixed(87.0)
    label("Hepatic blood flow (L/h)") # Table S2: Qh 87.0 L/h
    q_muscle <- fixed(45.0)
    label("Muscle blood flow (L/h)") # Table S2: Qmuscle 45.0 L/h
    q_skin <- fixed(18.0)
    label("Skin blood flow (L/h)") # Table S2: Qskin 18.0 L/h
    q_adipose <- fixed(15.6)
    label("Adipose blood flow (L/h)") # Table S2: Qadipose 15.6 L/h

    # ---------------------------------------------------------------
    # Kidney physiology -- Table S3.
    # ---------------------------------------------------------------
    q_kidney <- fixed(74.4)
    label("Renal blood flow (L/h)") # Table S3: Qr 74.4 L/h
    gfr <- fixed(7.50)
    label("Glomerular filtration rate (L/h)") # Table S3: QGFR 7.50 L/h
    q_urine <- fixed(0.06)
    label("Urine flow (L/h)") # Table S3: Qurine 0.06 L/h
    sa_r_pt <- fixed(0.81)
    label("Proximal-tubule basolateral surface area (m^2)") # Table S3: proximal tubule vessel 0.81 m^2
    sa_urine_pt <- fixed(6.1)
    label("Proximal-tubule luminal surface area (m^2)") # Table S3: proximal tubule lumen 6.1 m^2
    sa_r_dt <- fixed(0.21)
    label("Distal-tubule basolateral surface area (m^2)") # Table S3: distal tubule vessel 0.21 m^2
    sa_urine_dt <- fixed(0.21)
    label("Distal-tubule luminal surface area (m^2)") # Table S3: distal tubule lumen 0.21 m^2
    sa_r_cd <- fixed(0.045)
    label("Collecting-duct basolateral surface area (m^2)") # Table S3: collecting duct vessel 0.045 m^2
    sa_urine_cd <- fixed(0.045)
    label("Collecting-duct luminal surface area (m^2)") # Table S3: collecting duct lumen 0.045 m^2
    volt_vpt <- fixed(-70)
    label("Proximal-tubule basolateral membrane potential (mV)") # Table S3: proximal tubule vessel -70 mV
    volt_urine_pt <- fixed(-60)
    label("Proximal-tubule luminal membrane potential (mV)") # Table S3: proximal tubule lumen -60 mV
    volt_vdt <- fixed(-60)
    label("Distal-tubule basolateral membrane potential (mV)") # Table S3: distal tubule vessel -60 mV
    volt_urine_dt <- fixed(-50)
    label("Distal-tubule luminal membrane potential (mV)") # Table S3: distal tubule lumen -50 mV
    volt_vcd <- fixed(-70)
    label("Collecting-duct basolateral membrane potential (mV)") # Table S3: collecting duct vessel -70 mV
    volt_urine_cd <- fixed(-30)
    label("Collecting-duct luminal membrane potential (mV)") # Table S3: collecting duct lumen -30 mV

    # ---------------------------------------------------------------
    # Residual error. The paper fits by weighted least squares in NAPP
    # and reports no residual-error model, so this is a placeholder held
    # constant to keep the model simulable; see the vignette Errata.
    # ---------------------------------------------------------------

    # =========== CIMETIDINE (perpetrator) ===========

    # ---------------------------------------------------------------
    # Physicochemical and absorption -- Table S4. None of the cimetidine
    # parameters was fitted in this paper: Table S4 cites Burt 2016 for
    # the compound layer, so every value is held constant.
    # ---------------------------------------------------------------
    pka_cim <- fixed(6.9)
    label("Acid dissociation constant (unitless)") # Table S4: pKa 6.9
    ratio_pd_ion_union_cim <- fixed(0.1)
    label("Passive diffusion of the ionised relative to the unionised species (unitless)") # Supplemental Text: lambda set to 0.1 after Yoshikado 2017
    lka_cim <- fixed(log(0.70))
    label("Intestinal absorption rate constant (1/h)") # Table S4: ka 0.70 /h
    ltlag_cim <- fixed(log(0.15))
    label("Intestinal absorption lag time (h)") # Table S4: Tlag 0.15 h
    fafg_cim <- fixed(0.92)
    label("Intestinal availability Fa x Fg (fraction)") # Table S4: FaFg 0.92

    # ---------------------------------------------------------------
    # Distribution -- Table S4. The Kp values are referenced to BLOOD,
    # not plasma, because the cimetidine model carries a single blood
    # compartment.
    # ---------------------------------------------------------------
    fu_cim <- fixed(0.80)
    label("Unbound fraction in plasma (fraction)") # Table S4: fu,cim 0.80
    rb_cim <- fixed(0.97)
    label("Blood-to-plasma concentration ratio (unitless)") # Table S4: Rb 0.97
    kp_muscle_cim <- fixed(0.86)
    label("Muscle-to-blood concentration ratio (unitless)") # Table S4: Kp,muscle 0.86
    kp_skin_cim <- fixed(0.72)
    label("Skin-to-blood concentration ratio (unitless)") # Table S4: Kp,skin 0.72
    kp_adipose_cim <- fixed(0.24)
    label("Adipose-to-blood concentration ratio (unitless)") # Table S4: Kp,adipose 0.24

    # ---------------------------------------------------------------
    # Liver -- Table S4. Uptake is linear, so there is no hepatic Km.
    # ---------------------------------------------------------------
    ps_act_cim <- fixed(12.0)
    label("Hepatic active uptake clearance (L/h)") # Table S4: PSact 12.0 L/h
    ratio_ps_dif_active_cim <- fixed(1.16)
    label("Hepatic passive-to-active uptake clearance ratio (unitless)") # Table S4: Rdif 1.16
    cl_met_h_cim <- fixed(11.3)
    label("Hepatic metabolic intrinsic clearance (L/h)") # Table S4: CLmet 11.3 L/h

    # ---------------------------------------------------------------
    # Kidney -- Table S4. The Vmax values already carry the relative
    # activity factor of Burt 2016, so they are whole-organ maxima.
    # ---------------------------------------------------------------
    pd_cim <- fixed(7.9e-5)
    label("Passive permeability from the PAMPA assay (m/h)") # Table S4: Pd 7.9e-5 m/h
    r_oct2_cim <- fixed(1.32)
    label("OCT2 influx-to-efflux clearance ratio (unitless)") # Table S4: ROCT2,inf/eff 1.32
    km_oct2_um_cim <- fixed(72.6)
    label("OCT2 Michaelis constant for cimetidine (umol/L)") # Table S4: Km,OCT2 72.6 umol/L
    vmax_oct2_umol_cim <- fixed(7265)
    label("OCT2 maximum transport rate (umol/h)") # Table S4: Vmax,OCT2 7,265 umol/h
    km_oat3_um_cim <- fixed(161)
    label("OAT3 Michaelis constant for cimetidine (umol/L)") # Table S4: Km,OAT3 161 umol/L
    vmax_oat3_umol_cim <- fixed(4124)
    label("OAT3 maximum transport rate (umol/h)") # Table S4: Vmax,OAT3 4,124 umol/h
    km_mate_um_cim <- fixed(7.7)
    label("MATE Michaelis constant for cimetidine (umol/L)") # Table S4: Km,MATE 7.7 umol/L
    vmax_mate_umol_cim <- fixed(453)
    label("MATE maximum transport rate (umol/h)") # Table S4: Vmax,MATE 453 umol/h

    # ---------------------------------------------------------------
    # Body physiology -- Table S2 (shared with the metformin model).
    # ---------------------------------------------------------------

    # ---------------------------------------------------------------
    # Kidney physiology -- Table S3 (shared with the metformin model).
    # ---------------------------------------------------------------
    ph_b_cim <- fixed(7.4)
    label("Vascular pH (unitless)") # Table S3: vessel pH 7.4
    ph_c_cim <- fixed(7.2)
    label("Tubular-cell pH (unitless)") # Table S3: cell pH 7.2
    ph_urine_pt_cim <- fixed(7.0)
    label("Proximal-tubule luminal pH (unitless)") # Table S3: proximal tubule lumen pH 7.0
    ph_urine_dt_cim <- fixed(6.7)
    label("Distal-tubule luminal pH (unitless)") # Table S3: distal tubule lumen pH 6.7
    ph_urine_cd_cim <- fixed(6.4)
    label("Collecting-duct luminal pH (unitless)") # Table S3: collecting duct lumen pH 6.4
    # ---------------------------------------------------------------
    # Inhibition constants of cimetidine for the metformin carriers.
    # Shipped values are the in vitro geometric means of the footnote to
    # Table 2. Ranges are OCT2 72.6-509 umol/L and MATEs 1.22-13.5
    # umol/L; OCT1 has a single reported value.
    # ---------------------------------------------------------------
    ki_oct1_um <- fixed(104)
    label("Cimetidine inhibition constant for OCT1 (umol/L)") # Table 2 footnote: OCT1 Ki 104 umol/L
    ki_oct2_um <- fixed(159)
    label("Cimetidine inhibition constant for OCT2 (umol/L)") # Table 2 footnote: OCT2 Ki geometric mean 159 umol/L (range 72.6-509)
    ki_mate_um <- fixed(3.93)
    label("Cimetidine inhibition constant for MATEs (umol/L)") # Table 2 footnote: MATEs Ki geometric mean 3.93 umol/L (range 1.22-13.5)

    propSd <- fixed(0.1)
    label("Proportional residual error (fraction)") # not reported; placeholder
  })

  model({
    fara <- 96485 # Faraday constant, C/mol
    rgas <- 8.314 # gas constant, J/(mol K)
    tabs <- 310 # body temperature, K
    zval <- 1 # metformin valence at physiological pH
    nh <- zval * volt_h / 1000 * fara / (rgas * tabs)
    enh <- exp(nh)
    nvpt <- zval * volt_vpt / 1000 * fara / (rgas * tabs)
    envpt <- exp(nvpt)
    nu_urine_pt <- zval * volt_urine_pt / 1000 * fara / (rgas * tabs)
    enu_urine_pt <- exp(nu_urine_pt)
    nvdt <- zval * volt_vdt / 1000 * fara / (rgas * tabs)
    envdt <- exp(nvdt)
    nu_urine_dt <- zval * volt_urine_dt / 1000 * fara / (rgas * tabs)
    enu_urine_dt <- exp(nu_urine_dt)
    nvcd <- zval * volt_vcd / 1000 * fara / (rgas * tabs)
    envcd <- exp(nvcd)
    nu_urine_cd <- zval * volt_urine_cd / 1000 * fara / (rgas * tabs)
    enu_urine_cd <- exp(nu_urine_cd)
    q_urine1 <- gfr
    dqu <- (gfr - q_urine) / 5
    q_urine2 <- q_urine1 - dqu
    q_urine3 <- q_urine2 - dqu
    q_urine4 <- q_urine3 - dqu
    q_urine5 <- q_urine4 - dqu
    q_urine6 <- q_urine
    qr1 <- q_kidney - gfr
    qr2 <- qr1 + dqu
    qr3 <- qr2 + dqu
    qr4 <- qr3 + dqu
    qr5 <- qr4 + dqu
    qr6 <- q_kidney - q_urine6

    # ============ CIMETIDINE (perpetrator) ============

    mw_cim <- 252.34 # cimetidine_cim free_cim base_cim, g_cim/mol_cim; converts_cim Km_cim and_cim Vmax_cim from_cim umol_cim to_cim ug_cim

    ka_cim <- exp(lka_cim)
    tlag_cim <- exp(ltlag_cim)

    fr_ion_cim <- 1 / (1 + 10^(ph_b_cim - pka_cim))
    fr_union_cim <- fr_ion_cim * 10^(ph_b_cim - pka_cim)
    fc_ion_cim <- 1 / (1 + 10^(ph_c_cim - pka_cim))
    fc_union_cim <- fc_ion_cim * 10^(ph_c_cim - pka_cim)
    f_urine_ion_pt_cim <- 1 / (1 + 10^(ph_urine_pt_cim - pka_cim))
    f_urine_union_pt_cim <- f_urine_ion_pt_cim * 10^(ph_urine_pt_cim - pka_cim)
    f_urine_ion_dt_cim <- 1 / (1 + 10^(ph_urine_dt_cim - pka_cim))
    f_urine_union_dt_cim <- f_urine_ion_dt_cim * 10^(ph_urine_dt_cim - pka_cim)
    f_urine_ion_cd_cim <- 1 / (1 + 10^(ph_urine_cd_cim - pka_cim))
    f_urine_union_cd_cim <- f_urine_ion_cd_cim * 10^(ph_urine_cd_cim - pka_cim)


    gamma_h_cim <- (fr_union_cim + ratio_pd_ion_union_cim * fr_ion_cim) / (fc_union_cim + enh * ratio_pd_ion_union_cim * fc_ion_cim)
    ps_h_difinf_cim <- ratio_ps_dif_active_cim * ps_act_cim
    ps_h_difeff_cim <- ps_h_difinf_cim / gamma_h_cim

    pd_union_cim <- pd_cim / (fr_ion_cim * ratio_pd_ion_union_cim + fr_union_cim)
    pd_ion_cim <- pd_union_cim * ratio_pd_ion_union_cim
    ps_r_pt_difinf_cim <- pd_union_cim * sa_r_pt * 1000 * fr_union_cim +
      pd_ion_cim * sa_r_pt * 1000 * nvpt / (envpt - 1) * fr_ion_cim
    gamma_r_pt_cim <- (ratio_pd_ion_union_cim * fr_ion_cim + fr_union_cim) / (envpt * ratio_pd_ion_union_cim * fc_ion_cim + fc_union_cim)
    ps_r_pt_difeff_cim <- ps_r_pt_difinf_cim / gamma_r_pt_cim
    ps_urine_pt_difinf_cim <- pd_union_cim * sa_urine_pt * 1000 * f_urine_union_pt_cim +
      pd_ion_cim * sa_urine_pt * 1000 * nu_urine_pt / (enu_urine_pt - 1) * f_urine_ion_pt_cim
    gamma_urine_pt_cim <- (ratio_pd_ion_union_cim * f_urine_ion_pt_cim + f_urine_union_pt_cim) / (enu_urine_pt * ratio_pd_ion_union_cim * fc_ion_cim + fc_union_cim)
    ps_urine_pt_difeff_cim <- ps_urine_pt_difinf_cim / gamma_urine_pt_cim
    ps_r_dt_difinf_cim <- pd_union_cim * sa_r_dt * 1000 * fr_union_cim +
      pd_ion_cim * sa_r_dt * 1000 * nvdt / (envdt - 1) * fr_ion_cim
    gamma_r_dt_cim <- (ratio_pd_ion_union_cim * fr_ion_cim + fr_union_cim) / (envdt * ratio_pd_ion_union_cim * fc_ion_cim + fc_union_cim)
    ps_r_dt_difeff_cim <- ps_r_dt_difinf_cim / gamma_r_dt_cim
    ps_urine_dt_difinf_cim <- pd_union_cim * sa_urine_dt * 1000 * f_urine_union_dt_cim +
      pd_ion_cim * sa_urine_dt * 1000 * nu_urine_dt / (enu_urine_dt - 1) * f_urine_ion_dt_cim
    gamma_urine_dt_cim <- (ratio_pd_ion_union_cim * f_urine_ion_dt_cim + f_urine_union_dt_cim) / (enu_urine_dt * ratio_pd_ion_union_cim * fc_ion_cim + fc_union_cim)
    ps_urine_dt_difeff_cim <- ps_urine_dt_difinf_cim / gamma_urine_dt_cim
    ps_r_cd_difinf_cim <- pd_union_cim * sa_r_cd * 1000 * fr_union_cim +
      pd_ion_cim * sa_r_cd * 1000 * nvcd / (envcd - 1) * fr_ion_cim
    gamma_r_cd_cim <- (ratio_pd_ion_union_cim * fr_ion_cim + fr_union_cim) / (envcd * ratio_pd_ion_union_cim * fc_ion_cim + fc_union_cim)
    ps_r_cd_difeff_cim <- ps_r_cd_difinf_cim / gamma_r_cd_cim
    ps_urine_cd_difinf_cim <- pd_union_cim * sa_urine_cd * 1000 * f_urine_union_cd_cim +
      pd_ion_cim * sa_urine_cd * 1000 * nu_urine_cd / (enu_urine_cd - 1) * f_urine_ion_cd_cim
    gamma_urine_cd_cim <- (ratio_pd_ion_union_cim * f_urine_ion_cd_cim + f_urine_union_cd_cim) / (enu_urine_cd * ratio_pd_ion_union_cim * fc_ion_cim + fc_union_cim)
    ps_urine_cd_difeff_cim <- ps_urine_cd_difinf_cim / gamma_urine_cd_cim

    km_oct2_cim <- km_oct2_um_cim * mw_cim
    vmax_oct2_cim <- vmax_oct2_umol_cim * mw_cim
    km_oat3_cim <- km_oat3_um_cim * mw_cim
    vmax_oat3_cim <- vmax_oat3_umol_cim * mw_cim
    km_mate_cim <- km_mate_um_cim * mw_cim
    vmax_mate_cim <- vmax_mate_umol_cim * mw_cim


    vr_b_cim <- 0.30 * v_kidney
    vr_cell_cim <- 0.24 * v_kidney
    vr_urine_cim <- 0.46 * v_kidney
    v_glom_b_cim <- 5 / 129 * vr_b_cim
    v_pt_b_cim <- 17 / 129 * vr_b_cim
    v_dt_b_cim <- 11 / 129 * vr_b_cim
    v_cd_b_cim <- 62 / 129 * vr_b_cim
    v_glom_urine_cim <- 5 / 129 * vr_urine_cim
    v_pt_urine_cim <- 17 / 129 * vr_urine_cim
    v_dt_urine_cim <- 11 / 129 * vr_urine_cim
    v_cd_urine_cim <- 62 / 129 * vr_urine_cim
    v_pt_c_cim <- 17 / 124 * vr_cell_cim
    v_dt_c_cim <- 11 / 124 * vr_cell_cim
    v_cd_c_cim <- 62 / 124 * vr_cell_cim

    c_blood_cim <- blood_cim / v_blood
    c_muscle_cim <- muscle_cim / v_muscle
    c_skin_cim <- skin_cim / v_skin
    c_adipose_cim <- adipose_cim / v_adipose
    c_eh_cim <- is_liver_cim / v_liver_extracellular
    c_hc_cim <- int_liver_cim / v_hepatocyte
    c_glom_b_cim <- glom_b_cim / v_glom_b_cim
    c_glom_urine_cim <- glom_urine_cim / v_glom_urine_cim
    c_pt1_b_cim <- pt1_b_cim / (v_pt_b_cim / 3)
    c_pt2_b_cim <- pt2_b_cim / (v_pt_b_cim / 3)
    c_pt3_b_cim <- pt3_b_cim / (v_pt_b_cim / 3)
    c_pt1_c_cim <- pt1_c_cim / (v_pt_c_cim / 3)
    c_pt2_c_cim <- pt2_c_cim / (v_pt_c_cim / 3)
    c_pt3_c_cim <- pt3_c_cim / (v_pt_c_cim / 3)
    c_pt1_urine_cim <- pt1_urine_cim / (v_pt_urine_cim / 3)
    c_pt2_urine_cim <- pt2_urine_cim / (v_pt_urine_cim / 3)
    c_pt3_urine_cim <- pt3_urine_cim / (v_pt_urine_cim / 3)
    c_dt_b_cim <- dt_b_cim / v_dt_b_cim
    c_dt_c_cim <- dt_c_cim / v_dt_c_cim
    c_dt_urine_cim <- dt_urine_cim / v_dt_urine_cim
    c_cd_b_cim <- cd_b_cim / v_cd_b_cim
    c_cd_c_cim <- cd_c_cim / v_cd_c_cim
    c_cd_urine_cim <- cd_urine_cim / v_cd_urine_cim

    c_pt1_b_cim_ionized_unbound <- fu_cim * fr_ion_cim * c_pt1_b_cim / rb_cim
    c_pt2_b_cim_ionized_unbound <- fu_cim * fr_ion_cim * c_pt2_b_cim / rb_cim
    c_pt3_b_cim_ionized_unbound <- fu_cim * fr_ion_cim * c_pt3_b_cim / rb_cim
    c_pt1_c_cim_ionized_unbound <- fc_ion_cim * c_pt1_c_cim
    c_pt2_c_cim_ionized_unbound <- fc_ion_cim * c_pt2_c_cim
    c_pt3_c_cim_ionized_unbound <- fc_ion_cim * c_pt3_c_cim
    jo2_1_cim <- vmax_oct2_cim / 3 * (c_pt1_b_cim_ionized_unbound / (km_oct2_cim + c_pt1_b_cim_ionized_unbound) - c_pt1_c_cim_ionized_unbound * envpt / r_oct2_cim / (km_oct2_cim + c_pt1_c_cim_ionized_unbound))
    jo2_2_cim <- vmax_oct2_cim / 3 * (c_pt2_b_cim_ionized_unbound / (km_oct2_cim + c_pt2_b_cim_ionized_unbound) - c_pt2_c_cim_ionized_unbound * envpt / r_oct2_cim / (km_oct2_cim + c_pt2_c_cim_ionized_unbound))
    jo2_3_cim <- vmax_oct2_cim / 3 * (c_pt3_b_cim_ionized_unbound / (km_oct2_cim + c_pt3_b_cim_ionized_unbound) - c_pt3_c_cim_ionized_unbound * envpt / r_oct2_cim / (km_oct2_cim + c_pt3_c_cim_ionized_unbound))
    joat_1_cim <- vmax_oat3_cim / 3 * c_pt1_b_cim_ionized_unbound / (km_oat3_cim + c_pt1_b_cim_ionized_unbound)
    joat_2_cim <- vmax_oat3_cim / 3 * c_pt2_b_cim_ionized_unbound / (km_oat3_cim + c_pt2_b_cim_ionized_unbound)
    joat_3_cim <- vmax_oat3_cim / 3 * c_pt3_b_cim_ionized_unbound / (km_oat3_cim + c_pt3_b_cim_ionized_unbound)
    jmate_1_cim <- vmax_mate_cim / 3 * c_pt1_c_cim_ionized_unbound / (km_mate_cim + c_pt1_c_cim_ionized_unbound)
    jmate_2_cim <- vmax_mate_cim / 3 * c_pt2_c_cim_ionized_unbound / (km_mate_cim + c_pt2_c_cim_ionized_unbound)
    jmate_3_cim <- vmax_mate_cim / 3 * c_pt3_c_cim_ionized_unbound / (km_mate_cim + c_pt3_c_cim_ionized_unbound)

    d/dt(intestine_cim) <- -ka_cim / fafg_cim * intestine_cim
    alag(intestine_cim) <- tlag_cim
    d/dt(a_feces_cim) <- ka_cim * (1 - fafg_cim) / fafg_cim * intestine_cim

    d/dt(blood_cim) <- q_liver * c_eh_cim + qr6 * c_cd_b_cim - q_liver * c_blood_cim - q_kidney * c_blood_cim -
      q_muscle * (c_blood_cim - c_muscle_cim / kp_muscle_cim) -
      q_skin * (c_blood_cim - c_skin_cim / kp_skin_cim) -
      q_adipose * (c_blood_cim - c_adipose_cim / kp_adipose_cim)
    d/dt(muscle_cim) <- q_muscle * (c_blood_cim - c_muscle_cim / kp_muscle_cim)
    d/dt(skin_cim) <- q_skin * (c_blood_cim - c_skin_cim / kp_skin_cim)
    d/dt(adipose_cim) <- q_adipose * (c_blood_cim - c_adipose_cim / kp_adipose_cim)

    d/dt(is_liver_cim) <- ka_cim * intestine_cim + q_liver * (c_blood_cim - c_eh_cim) + ps_h_difeff_cim * c_hc_cim -
      fu_cim * (ps_h_difinf_cim + ps_act_cim) * c_eh_cim / rb_cim
    d/dt(int_liver_cim) <- fu_cim * (ps_h_difinf_cim + ps_act_cim) * c_eh_cim / rb_cim -
      ps_h_difeff_cim * c_hc_cim - cl_met_h_cim * c_hc_cim
    d/dt(a_metab_cim) <- cl_met_h_cim * c_hc_cim

    d/dt(glom_b_cim) <- q_kidney * c_blood_cim - qr1 * c_glom_b_cim - fu_cim * q_urine1 * c_glom_b_cim / rb_cim
    d/dt(glom_urine_cim) <- gfr * (fu_cim * c_glom_b_cim / rb_cim - c_glom_urine_cim)

    d/dt(pt1_b_cim) <- qr1 * c_glom_b_cim + ps_r_pt_difeff_cim / 3 * c_pt1_c_cim - jo2_1_cim - joat_1_cim -
      ps_r_pt_difinf_cim / 3 * fu_cim * c_pt1_b_cim / rb_cim - qr2 * c_pt1_b_cim
    d/dt(pt2_b_cim) <- qr2 * c_pt1_b_cim + ps_r_pt_difeff_cim / 3 * c_pt2_c_cim - jo2_2_cim - joat_2_cim -
      ps_r_pt_difinf_cim / 3 * fu_cim * c_pt2_b_cim / rb_cim - qr3 * c_pt2_b_cim
    d/dt(pt3_b_cim) <- qr3 * c_pt2_b_cim + ps_r_pt_difeff_cim / 3 * c_pt3_c_cim - jo2_3_cim - joat_3_cim -
      ps_r_pt_difinf_cim / 3 * fu_cim * c_pt3_b_cim / rb_cim - qr4 * c_pt3_b_cim
    d/dt(pt1_c_cim) <- jo2_1_cim + joat_1_cim + ps_r_pt_difinf_cim / 3 * fu_cim * c_pt1_b_cim / rb_cim +
      ps_urine_pt_difinf_cim / 3 * c_pt1_urine_cim - ps_r_pt_difeff_cim / 3 * c_pt1_c_cim -
      jmate_1_cim - ps_urine_pt_difeff_cim / 3 * c_pt1_c_cim
    d/dt(pt2_c_cim) <- jo2_2_cim + joat_2_cim + ps_r_pt_difinf_cim / 3 * fu_cim * c_pt2_b_cim / rb_cim +
      ps_urine_pt_difinf_cim / 3 * c_pt2_urine_cim - ps_r_pt_difeff_cim / 3 * c_pt2_c_cim -
      jmate_2_cim - ps_urine_pt_difeff_cim / 3 * c_pt2_c_cim
    d/dt(pt3_c_cim) <- jo2_3_cim + joat_3_cim + ps_r_pt_difinf_cim / 3 * fu_cim * c_pt3_b_cim / rb_cim +
      ps_urine_pt_difinf_cim / 3 * c_pt3_urine_cim - ps_r_pt_difeff_cim / 3 * c_pt3_c_cim -
      jmate_3_cim - ps_urine_pt_difeff_cim / 3 * c_pt3_c_cim
    d/dt(pt1_urine_cim) <- q_urine1 * c_glom_urine_cim + jmate_1_cim + ps_urine_pt_difeff_cim / 3 * c_pt1_c_cim -
      ps_urine_pt_difinf_cim / 3 * c_pt1_urine_cim - q_urine2 * c_pt1_urine_cim
    d/dt(pt2_urine_cim) <- q_urine2 * c_pt1_urine_cim + jmate_2_cim + ps_urine_pt_difeff_cim / 3 * c_pt2_c_cim -
      ps_urine_pt_difinf_cim / 3 * c_pt2_urine_cim - q_urine3 * c_pt2_urine_cim
    d/dt(pt3_urine_cim) <- q_urine3 * c_pt2_urine_cim + jmate_3_cim + ps_urine_pt_difeff_cim / 3 * c_pt3_c_cim -
      ps_urine_pt_difinf_cim / 3 * c_pt3_urine_cim - q_urine4 * c_pt3_urine_cim

    d/dt(dt_b_cim) <- qr4 * c_pt3_b_cim + ps_r_dt_difeff_cim * c_dt_c_cim -
      ps_r_dt_difinf_cim * fu_cim * c_dt_b_cim / rb_cim - qr5 * c_dt_b_cim
    d/dt(dt_c_cim) <- ps_r_dt_difinf_cim * fu_cim * c_dt_b_cim / rb_cim + ps_urine_dt_difinf_cim * c_dt_urine_cim -
      ps_r_dt_difeff_cim * c_dt_c_cim - ps_urine_dt_difeff_cim * c_dt_c_cim
    d/dt(dt_urine_cim) <- q_urine4 * c_pt3_urine_cim + ps_urine_dt_difeff_cim * c_dt_c_cim - ps_urine_dt_difinf_cim * c_dt_urine_cim - q_urine5 * c_dt_urine_cim

    d/dt(cd_b_cim) <- qr5 * c_dt_b_cim + ps_r_cd_difeff_cim * c_cd_c_cim -
      ps_r_cd_difinf_cim * fu_cim * c_cd_b_cim / rb_cim - qr6 * c_cd_b_cim
    d/dt(cd_c_cim) <- ps_r_cd_difinf_cim * fu_cim * c_cd_b_cim / rb_cim + ps_urine_cd_difinf_cim * c_cd_urine_cim -
      ps_r_cd_difeff_cim * c_cd_c_cim - ps_urine_cd_difeff_cim * c_cd_c_cim
    d/dt(cd_urine_cim) <- q_urine5 * c_dt_urine_cim + ps_urine_cd_difeff_cim * c_cd_c_cim - ps_urine_cd_difinf_cim * c_cd_urine_cim - q_urine6 * c_cd_urine_cim
    d/dt(urine_cim) <- q_urine6 * c_cd_urine_cim



    # --- Competitive inhibition of metformin transport by cimetidine
    #     (Methods eq. 15). Eq. 15 divides the active clearance by
    #     (1 + I / Ki); because the carriers here are written as explicit
    #     Michaelis-Menten terms, the algebraically equivalent and
    #     mechanistically correct competitive form is used instead --
    #     Km is multiplied by (1 + I / Ki), which reproduces eq. 15
    #     exactly in the linear range where metformin sits (its Km values
    #     are three orders of magnitude above the concentrations reached).
    #     The inhibitor concentration at each site is the unbound
    #     cimetidine concentration on the blood side of the membrane for
    #     the basolateral carriers OCT1 and OCT2, and the tubular-cell
    #     concentration for the luminal carrier MATE, which MATE sees
    #     from its cis side. Both sides of each bidirectional carrier are
    #     inhibited, as competitive inhibition requires.
    ki_oct1 <- ki_oct1_um * mw_cim
    ki_oct2 <- ki_oct2_um * mw_cim
    ki_mate <- ki_mate_um * mw_cim
    inh_oct1 <- 1 + fu_cim * c_eh_cim / rb_cim / ki_oct1
    inh_oct2_1 <- 1 + fu_cim * c_pt1_b_cim / rb_cim / ki_oct2
    inh_oct2_2 <- 1 + fu_cim * c_pt2_b_cim / rb_cim / ki_oct2
    inh_oct2_3 <- 1 + fu_cim * c_pt3_b_cim / rb_cim / ki_oct2
    inh_mate_1 <- 1 + c_pt1_c_cim / ki_mate
    inh_mate_2 <- 1 + c_pt2_c_cim / ki_mate
    inh_mate_3 <- 1 + c_pt3_c_cim / ki_mate

    # ============ METFORMIN (victim) ============

    mw_met <- 129.16 # metformin_met free_met base_met, g_met/mol_met; converts_met in_met vitro_met Km_met from_met umol_met/L_met to_met ug_met/L_met

    ka_met <- exp(lka_met)
    ktrans_met <- exp(lktrans_met)
    r_mate_dif_met <- exp(lr_mate_dif_met)

    gamma_h_met <- 1 / enh

    ps_h_act_met <- clint_all_met / (f_elimination_liver_met * (1 + ratio_ps_dif_active_met))
    ps_h_difinf_met <- ps_h_act_met * ratio_ps_dif_active_met
    ps_h_difeff_met <- ps_h_difinf_met / gamma_h_met
    # Erratum eq. 1, as the authors ran it; see the metformin model file.
    cl_met_met <- clint_all_met / (1 - f_elimination_liver_met) * ratio_ps_dif_active_met / ((1 + ratio_ps_dif_active_met) * gamma_h_met)
    km_oct1_met <- km_oct1_um_met * mw_met
    vmax_oct1_met <- ps_h_act_met * km_oct1_met

    ps_r_pt_difinf_met <- pd_met * sa_r_pt * 1000 * nvpt / (envpt - 1)
    ps_r_pt_difeff_met <- ps_r_pt_difinf_met * envpt
    ps_urine_pt_difinf_met <- pd_met * sa_urine_pt * 1000 * nu_urine_pt / (enu_urine_pt - 1)
    ps_urine_pt_difeff_met <- ps_urine_pt_difinf_met * enu_urine_pt
    ps_r_dt_difinf_met <- pd_met * sa_r_dt * 1000 * nvdt / (envdt - 1)
    ps_r_dt_difeff_met <- ps_r_dt_difinf_met * envdt
    ps_urine_dt_difinf_met <- pd_met * sa_urine_dt * 1000 * nu_urine_dt / (enu_urine_dt - 1)
    ps_urine_dt_difeff_met <- ps_urine_dt_difinf_met * enu_urine_dt
    ps_r_cd_difinf_met <- pd_met * sa_r_cd * 1000 * nvcd / (envcd - 1)
    ps_r_cd_difeff_met <- ps_r_cd_difinf_met * envcd
    ps_urine_cd_difinf_met <- pd_met * sa_urine_cd * 1000 * nu_urine_cd / (enu_urine_cd - 1)
    ps_urine_cd_difeff_met <- ps_urine_cd_difinf_met * enu_urine_cd

    ps_mate_met <- ps_urine_pt_difeff_met * r_mate_dif_met
    km_mate_met <- km_mate_um_met * mw_met
    vmax_mate_met <- ps_mate_met * km_mate_met
    ps_oct2_met <- ((r_mate_dif_met + 1) * ps_urine_pt_difeff_met * (1 - f_elimination_kidney_met) / f_elimination_kidney_met -
      ps_r_pt_difeff_met) * r_oct2_met / envpt
    km_oct2_met <- km_oct2_um_met * mw_met
    vmax_oct2_met <- ps_oct2_met * km_oct2_met

    qh_p_met <- q_liver * (1 - hct)
    qh_e_met <- q_liver * hct
    qmuscle_p_met <- q_muscle * (1 - hct)
    qmuscle_e_met <- q_muscle * hct
    qskin_p_met <- q_skin * (1 - hct)
    qskin_e_met <- q_skin * hct
    qadipose_p_met <- q_adipose * (1 - hct)
    qadipose_e_met <- q_adipose * hct
    qr_p_met <- q_kidney * (1 - hct)
    qr_e_met <- q_kidney * hct
    qr1_p_met <- qr1 * (1 - hct)
    qr1_e_met <- qr1 * hct
    qr2_p_met <- qr2 * (1 - hct)
    qr2_e_met <- qr2 * hct
    qr3_p_met <- qr3 * (1 - hct)
    qr3_e_met <- qr3 * hct
    qr4_p_met <- qr4 * (1 - hct)
    qr4_e_met <- qr4 * hct
    qr5_p_met <- qr5 * (1 - hct)
    qr5_e_met <- qr5 * hct
    qr6_p_met <- qr6 * (1 - hct)
    qr6_e_met <- qr6 * hct

    v_plasma_met <- (1 - hct) * v_blood
    v_rbc_met <- hct * v_blood
    v_eh_p_met <- (1 - hct) * v_liver_extracellular
    v_eh_e_met <- hct * v_liver_extracellular
    v_muscle_p_met <- (1 - hct) * (0.026 + 0.12) * v_muscle + 0.854 * v_muscle
    v_muscle_e_met <- hct * (0.026 + 0.12) * v_muscle
    v_skin_p_met <- (1 - hct) * (0.019 + 0.302) * v_skin + 0.679 * v_skin
    v_skin_e_met <- hct * (0.019 + 0.302) * v_skin
    v_adipose_p_met <- (1 - hct) * (0.01 + 0.135) * v_adipose + 0.855 * v_adipose
    v_adipose_e_met <- hct * (0.01 + 0.135) * v_adipose
    vr_p_met <- 0.30 * (1 - hct) * v_kidney
    vr_e_met <- 0.30 * hct * v_kidney
    vr_cell_met <- 0.24 * v_kidney
    vr_urine_met <- 0.46 * v_kidney
    v_glom_p_met <- 5 / 129 * vr_p_met
    v_pt_p_met <- 17 / 129 * vr_p_met
    v_dt_p_met <- 11 / 129 * vr_p_met
    v_cd_p_met <- 62 / 129 * vr_p_met
    v_glom_e_met <- 5 / 129 * vr_e_met
    v_pt_e_met <- 17 / 129 * vr_e_met
    v_dt_e_met <- 11 / 129 * vr_e_met
    v_cd_e_met <- 62 / 129 * vr_e_met
    v_glom_urine_met <- 5 / 129 * vr_urine_met
    v_pt_urine_met <- 17 / 129 * vr_urine_met
    v_dt_urine_met <- 11 / 129 * vr_urine_met
    v_cd_urine_met <- 62 / 129 * vr_urine_met
    v_pt_c_met <- 17 / 124 * vr_cell_met
    v_dt_c_met <- 11 / 124 * vr_cell_met
    v_cd_c_met <- 62 / 124 * vr_cell_met

    c_plasma_met <- plasma_met / v_plasma_met
    c_rbc_met <- rbc_met / v_rbc_met
    c_muscle_p_met <- muscle_p_met / v_muscle_p_met
    c_muscle_e_met <- muscle_e_met / v_muscle_e_met
    c_skin_p_met <- skin_p_met / v_skin_p_met
    c_skin_e_met <- skin_e_met / v_skin_e_met
    c_adipose_p_met <- adipose_p_met / v_adipose_p_met
    c_adipose_e_met <- adipose_e_met / v_adipose_e_met
    c_eh1_p_met <- is_liver1_p_met / (v_eh_p_met / 5)
    c_eh2_p_met <- is_liver2_p_met / (v_eh_p_met / 5)
    c_eh3_p_met <- is_liver3_p_met / (v_eh_p_met / 5)
    c_eh4_p_met <- is_liver4_p_met / (v_eh_p_met / 5)
    c_eh5_p_met <- is_liver5_p_met / (v_eh_p_met / 5)
    c_eh1_e_met <- is_liver1_e_met / (v_eh_e_met / 5)
    c_eh2_e_met <- is_liver2_e_met / (v_eh_e_met / 5)
    c_eh3_e_met <- is_liver3_e_met / (v_eh_e_met / 5)
    c_eh4_e_met <- is_liver4_e_met / (v_eh_e_met / 5)
    c_eh5_e_met <- is_liver5_e_met / (v_eh_e_met / 5)
    c_hc1_met <- int_liver1_met / (v_hepatocyte / 5)
    c_hc2_met <- int_liver2_met / (v_hepatocyte / 5)
    c_hc3_met <- int_liver3_met / (v_hepatocyte / 5)
    c_hc4_met <- int_liver4_met / (v_hepatocyte / 5)
    c_hc5_met <- int_liver5_met / (v_hepatocyte / 5)
    c_glom_p_met <- glom_p_met / v_glom_p_met
    c_glom_e_met <- glom_e_met / v_glom_e_met
    c_glom_urine_met <- glom_urine_met / v_glom_urine_met
    c_pt1_p_met <- pt1_p_met / (v_pt_p_met / 3)
    c_pt2_p_met <- pt2_p_met / (v_pt_p_met / 3)
    c_pt3_p_met <- pt3_p_met / (v_pt_p_met / 3)
    c_pt1_e_met <- pt1_e_met / (v_pt_e_met / 3)
    c_pt2_e_met <- pt2_e_met / (v_pt_e_met / 3)
    c_pt3_e_met <- pt3_e_met / (v_pt_e_met / 3)
    c_pt1_c_met <- pt1_c_met / (v_pt_c_met / 3)
    c_pt2_c_met <- pt2_c_met / (v_pt_c_met / 3)
    c_pt3_c_met <- pt3_c_met / (v_pt_c_met / 3)
    c_pt1_urine_met <- pt1_urine_met / (v_pt_urine_met / 3)
    c_pt2_urine_met <- pt2_urine_met / (v_pt_urine_met / 3)
    c_pt3_urine_met <- pt3_urine_met / (v_pt_urine_met / 3)
    c_dt_p_met <- dt_p_met / v_dt_p_met
    c_dt_e_met <- dt_e_met / v_dt_e_met
    c_dt_c_met <- dt_c_met / v_dt_c_met
    c_dt_urine_met <- dt_urine_met / v_dt_urine_met
    c_cd_p_met <- cd_p_met / v_cd_p_met
    c_cd_e_met <- cd_e_met / v_cd_e_met
    c_cd_c_met <- cd_c_met / v_cd_c_met
    c_cd_urine_met <- cd_urine_met / v_cd_urine_met

    jo1_1_met <- vmax_oct1_met / 5 * (c_eh1_p_met / (km_oct1_met * inh_oct1 + c_eh1_p_met) - c_hc1_met * enh / r_oct1_met / (km_oct1_met * inh_oct1 + c_hc1_met))
    jo1_2_met <- vmax_oct1_met / 5 * (c_eh2_p_met / (km_oct1_met * inh_oct1 + c_eh2_p_met) - c_hc2_met * enh / r_oct1_met / (km_oct1_met * inh_oct1 + c_hc2_met))
    jo1_3_met <- vmax_oct1_met / 5 * (c_eh3_p_met / (km_oct1_met * inh_oct1 + c_eh3_p_met) - c_hc3_met * enh / r_oct1_met / (km_oct1_met * inh_oct1 + c_hc3_met))
    jo1_4_met <- vmax_oct1_met / 5 * (c_eh4_p_met / (km_oct1_met * inh_oct1 + c_eh4_p_met) - c_hc4_met * enh / r_oct1_met / (km_oct1_met * inh_oct1 + c_hc4_met))
    jo1_5_met <- vmax_oct1_met / 5 * (c_eh5_p_met / (km_oct1_met * inh_oct1 + c_eh5_p_met) - c_hc5_met * enh / r_oct1_met / (km_oct1_met * inh_oct1 + c_hc5_met))
    jo2_1_met <- vmax_oct2_met / 3 * (c_pt1_p_met / (km_oct2_met * inh_oct2_1 + c_pt1_p_met) - c_pt1_c_met * envpt / r_oct2_met / (km_oct2_met * inh_oct2_1 + c_pt1_c_met))
    jo2_2_met <- vmax_oct2_met / 3 * (c_pt2_p_met / (km_oct2_met * inh_oct2_2 + c_pt2_p_met) - c_pt2_c_met * envpt / r_oct2_met / (km_oct2_met * inh_oct2_2 + c_pt2_c_met))
    jo2_3_met <- vmax_oct2_met / 3 * (c_pt3_p_met / (km_oct2_met * inh_oct2_3 + c_pt3_p_met) - c_pt3_c_met * envpt / r_oct2_met / (km_oct2_met * inh_oct2_3 + c_pt3_c_met))
    jmate_1_met <- vmax_mate_met / 3 / (km_mate_met * inh_mate_1 + c_pt1_c_met) * c_pt1_c_met
    jmate_2_met <- vmax_mate_met / 3 / (km_mate_met * inh_mate_2 + c_pt2_c_met) * c_pt2_c_met
    jmate_3_met <- vmax_mate_met / 3 / (km_mate_met * inh_mate_3 + c_pt3_c_met) * c_pt3_c_met

    ktr_gi_met <- ka_met * (1 - fafg_met)^(1 / 3) / (1 - (1 - fafg_met)^(1 / 3))
    d/dt(transit1_met) <- -ktrans_met * transit1_met
    d/dt(intestine1_met) <- ktrans_met * transit1_met - ka_met * intestine1_met - ktr_gi_met * intestine1_met
    d/dt(intestine2_met) <- ktr_gi_met * intestine1_met - ka_met * intestine2_met - ktr_gi_met * intestine2_met
    d/dt(intestine3_met) <- ktr_gi_met * intestine2_met - ka_met * intestine3_met - ktr_gi_met * intestine3_met
    d/dt(a_feces_met) <- ktr_gi_met * intestine3_met

    d/dt(plasma_met) <- qh_p_met * c_eh5_p_met + qr6_p_met * c_cd_p_met + kout_rbc_met * rbc_met -
      qh_p_met * c_plasma_met - qr_p_met * c_plasma_met -
      qmuscle_p_met * (c_plasma_met - c_muscle_p_met / kp_muscle_met) -
      qskin_p_met * (c_plasma_met - c_skin_p_met / kp_skin_met) -
      qadipose_p_met * (c_plasma_met - c_adipose_p_met / kp_adipose_met) -
      kin_rbc_met * plasma_met
    d/dt(rbc_met) <- qh_e_met * c_eh5_e_met + qr6_e_met * c_cd_e_met + kin_rbc_met * plasma_met -
      qh_e_met * c_rbc_met - qr_e_met * c_rbc_met -
      qmuscle_e_met * (c_rbc_met - c_muscle_e_met) -
      qskin_e_met * (c_rbc_met - c_skin_e_met) -
      qadipose_e_met * (c_rbc_met - c_adipose_e_met) -
      kout_rbc_met * rbc_met

    d/dt(muscle_p_met) <- qmuscle_p_met * c_plasma_met + kout_rbc_met * muscle_e_met -
      kin_rbc_met * v_muscle_p_met * c_muscle_p_met / kp_muscle_met - qmuscle_p_met * c_muscle_p_met / kp_muscle_met
    d/dt(muscle_e_met) <- qmuscle_e_met * c_rbc_met + kin_rbc_met * v_muscle_p_met * c_muscle_p_met / kp_muscle_met -
      kout_rbc_met * muscle_e_met - qmuscle_e_met * c_muscle_e_met
    d/dt(skin_p_met) <- qskin_p_met * c_plasma_met + kout_rbc_met * skin_e_met -
      kin_rbc_met * v_skin_p_met * c_skin_p_met / kp_skin_met - qskin_p_met * c_skin_p_met / kp_skin_met
    d/dt(skin_e_met) <- qskin_e_met * c_rbc_met + kin_rbc_met * v_skin_p_met * c_skin_p_met / kp_skin_met -
      kout_rbc_met * skin_e_met - qskin_e_met * c_skin_e_met
    d/dt(adipose_p_met) <- qadipose_p_met * c_plasma_met + kout_rbc_met * adipose_e_met -
      kin_rbc_met * v_adipose_p_met * c_adipose_p_met / kp_adipose_met - qadipose_p_met * c_adipose_p_met / kp_adipose_met
    d/dt(adipose_e_met) <- qadipose_e_met * c_rbc_met + kin_rbc_met * v_adipose_p_met * c_adipose_p_met / kp_adipose_met -
      kout_rbc_met * adipose_e_met - qadipose_e_met * c_adipose_e_met

    d/dt(is_liver1_p_met) <- ka_met * (intestine1_met + intestine2_met + intestine3_met) +
      qh_p_met * (c_plasma_met - c_eh1_p_met) + kout_rbc_met * is_liver1_e_met +
      ps_h_difeff_met / 5 * c_hc1_met - jo1_1_met - ps_h_difinf_met / 5 * c_eh1_p_met - kin_rbc_met * is_liver1_p_met
    d/dt(is_liver2_p_met) <- qh_p_met * (c_eh1_p_met - c_eh2_p_met) + kout_rbc_met * is_liver2_e_met +
      ps_h_difeff_met / 5 * c_hc2_met - jo1_2_met - ps_h_difinf_met / 5 * c_eh2_p_met - kin_rbc_met * is_liver2_p_met
    d/dt(is_liver3_p_met) <- qh_p_met * (c_eh2_p_met - c_eh3_p_met) + kout_rbc_met * is_liver3_e_met +
      ps_h_difeff_met / 5 * c_hc3_met - jo1_3_met - ps_h_difinf_met / 5 * c_eh3_p_met - kin_rbc_met * is_liver3_p_met
    d/dt(is_liver4_p_met) <- qh_p_met * (c_eh3_p_met - c_eh4_p_met) + kout_rbc_met * is_liver4_e_met +
      ps_h_difeff_met / 5 * c_hc4_met - jo1_4_met - ps_h_difinf_met / 5 * c_eh4_p_met - kin_rbc_met * is_liver4_p_met
    d/dt(is_liver5_p_met) <- qh_p_met * (c_eh4_p_met - c_eh5_p_met) + kout_rbc_met * is_liver5_e_met +
      ps_h_difeff_met / 5 * c_hc5_met - jo1_5_met - ps_h_difinf_met / 5 * c_eh5_p_met - kin_rbc_met * is_liver5_p_met
    d/dt(is_liver1_e_met) <- qh_e_met * (c_rbc_met - c_eh1_e_met) + kin_rbc_met * is_liver1_p_met - kout_rbc_met * is_liver1_e_met
    d/dt(is_liver2_e_met) <- qh_e_met * (c_eh1_e_met - c_eh2_e_met) + kin_rbc_met * is_liver2_p_met - kout_rbc_met * is_liver2_e_met
    d/dt(is_liver3_e_met) <- qh_e_met * (c_eh2_e_met - c_eh3_e_met) + kin_rbc_met * is_liver3_p_met - kout_rbc_met * is_liver3_e_met
    d/dt(is_liver4_e_met) <- qh_e_met * (c_eh3_e_met - c_eh4_e_met) + kin_rbc_met * is_liver4_p_met - kout_rbc_met * is_liver4_e_met
    d/dt(is_liver5_e_met) <- qh_e_met * (c_eh4_e_met - c_eh5_e_met) + kin_rbc_met * is_liver5_p_met - kout_rbc_met * is_liver5_e_met
    d/dt(int_liver1_met) <- jo1_1_met + ps_h_difinf_met / 5 * c_eh1_p_met - ps_h_difeff_met / 5 * c_hc1_met - cl_met_met / 5 * c_hc1_met
    d/dt(int_liver2_met) <- jo1_2_met + ps_h_difinf_met / 5 * c_eh2_p_met - ps_h_difeff_met / 5 * c_hc2_met - cl_met_met / 5 * c_hc2_met
    d/dt(int_liver3_met) <- jo1_3_met + ps_h_difinf_met / 5 * c_eh3_p_met - ps_h_difeff_met / 5 * c_hc3_met - cl_met_met / 5 * c_hc3_met
    d/dt(int_liver4_met) <- jo1_4_met + ps_h_difinf_met / 5 * c_eh4_p_met - ps_h_difeff_met / 5 * c_hc4_met - cl_met_met / 5 * c_hc4_met
    d/dt(int_liver5_met) <- jo1_5_met + ps_h_difinf_met / 5 * c_eh5_p_met - ps_h_difeff_met / 5 * c_hc5_met - cl_met_met / 5 * c_hc5_met
    d/dt(a_metab_met) <- cl_met_met / 5 * (c_hc1_met + c_hc2_met + c_hc3_met + c_hc4_met + c_hc5_met)

    d/dt(glom_p_met) <- qr_p_met * c_plasma_met + kout_rbc_met * glom_e_met - qr1_p_met * c_glom_p_met -
      q_urine1 * c_glom_p_met - kin_rbc_met * glom_p_met
    d/dt(glom_e_met) <- qr_e_met * c_rbc_met + kin_rbc_met * glom_p_met - qr1_e_met * c_glom_e_met - kout_rbc_met * glom_e_met
    d/dt(glom_urine_met) <- gfr * (c_glom_p_met - c_glom_urine_met)

    d/dt(pt1_p_met) <- qr1_p_met * c_glom_p_met + ps_r_pt_difeff_met / 3 * c_pt1_c_met + kout_rbc_met * pt1_e_met -
      jo2_1_met - ps_r_pt_difinf_met / 3 * c_pt1_p_met - qr2_p_met * c_pt1_p_met - kin_rbc_met * pt1_p_met
    d/dt(pt2_p_met) <- qr2_p_met * c_pt1_p_met + ps_r_pt_difeff_met / 3 * c_pt2_c_met + kout_rbc_met * pt2_e_met -
      jo2_2_met - ps_r_pt_difinf_met / 3 * c_pt2_p_met - qr3_p_met * c_pt2_p_met - kin_rbc_met * pt2_p_met
    d/dt(pt3_p_met) <- qr3_p_met * c_pt2_p_met + ps_r_pt_difeff_met / 3 * c_pt3_c_met + kout_rbc_met * pt3_e_met -
      jo2_3_met - ps_r_pt_difinf_met / 3 * c_pt3_p_met - qr4_p_met * c_pt3_p_met - kin_rbc_met * pt3_p_met
    d/dt(pt1_e_met) <- qr1_e_met * c_glom_e_met + kin_rbc_met * pt1_p_met - qr2_e_met * c_pt1_e_met - kout_rbc_met * pt1_e_met
    d/dt(pt2_e_met) <- qr2_e_met * c_pt1_e_met + kin_rbc_met * pt2_p_met - qr3_e_met * c_pt2_e_met - kout_rbc_met * pt2_e_met
    d/dt(pt3_e_met) <- qr3_e_met * c_pt2_e_met + kin_rbc_met * pt3_p_met - qr4_e_met * c_pt3_e_met - kout_rbc_met * pt3_e_met
    d/dt(pt1_c_met) <- jo2_1_met + ps_r_pt_difinf_met / 3 * c_pt1_p_met + ps_urine_pt_difinf_met / 3 * c_pt1_urine_met -
      ps_r_pt_difeff_met / 3 * c_pt1_c_met - jmate_1_met - ps_urine_pt_difeff_met / 3 * c_pt1_c_met
    d/dt(pt2_c_met) <- jo2_2_met + ps_r_pt_difinf_met / 3 * c_pt2_p_met + ps_urine_pt_difinf_met / 3 * c_pt2_urine_met -
      ps_r_pt_difeff_met / 3 * c_pt2_c_met - jmate_2_met - ps_urine_pt_difeff_met / 3 * c_pt2_c_met
    d/dt(pt3_c_met) <- jo2_3_met + ps_r_pt_difinf_met / 3 * c_pt3_p_met + ps_urine_pt_difinf_met / 3 * c_pt3_urine_met -
      ps_r_pt_difeff_met / 3 * c_pt3_c_met - jmate_3_met - ps_urine_pt_difeff_met / 3 * c_pt3_c_met
    d/dt(pt1_urine_met) <- q_urine1 * c_glom_urine_met + jmate_1_met + ps_urine_pt_difeff_met / 3 * c_pt1_c_met -
      ps_urine_pt_difinf_met / 3 * c_pt1_urine_met - q_urine2 * c_pt1_urine_met
    d/dt(pt2_urine_met) <- q_urine2 * c_pt1_urine_met + jmate_2_met + ps_urine_pt_difeff_met / 3 * c_pt2_c_met -
      ps_urine_pt_difinf_met / 3 * c_pt2_urine_met - q_urine3 * c_pt2_urine_met
    d/dt(pt3_urine_met) <- q_urine3 * c_pt2_urine_met + jmate_3_met + ps_urine_pt_difeff_met / 3 * c_pt3_c_met -
      ps_urine_pt_difinf_met / 3 * c_pt3_urine_met - q_urine4 * c_pt3_urine_met

    d/dt(dt_p_met) <- qr4_p_met * c_pt3_p_met + ps_r_dt_difeff_met * c_dt_c_met + kout_rbc_met * dt_e_met -
      ps_r_dt_difinf_met * c_dt_p_met - qr5_p_met * c_dt_p_met - kin_rbc_met * dt_p_met
    d/dt(dt_e_met) <- qr4_e_met * c_pt3_e_met + kin_rbc_met * dt_p_met - qr5_e_met * c_dt_e_met - kout_rbc_met * dt_e_met
    d/dt(dt_c_met) <- ps_r_dt_difinf_met * c_dt_p_met + ps_urine_dt_difinf_met * c_dt_urine_met -
      ps_r_dt_difeff_met * c_dt_c_met - ps_urine_dt_difeff_met * c_dt_c_met
    d/dt(dt_urine_met) <- q_urine4 * c_pt3_urine_met + ps_urine_dt_difeff_met * c_dt_c_met - ps_urine_dt_difinf_met * c_dt_urine_met - q_urine5 * c_dt_urine_met

    d/dt(cd_p_met) <- qr5_p_met * c_dt_p_met + ps_r_cd_difeff_met * c_cd_c_met + kout_rbc_met * cd_e_met -
      ps_r_cd_difinf_met * c_cd_p_met - qr6_p_met * c_cd_p_met - kin_rbc_met * cd_p_met
    d/dt(cd_e_met) <- qr5_e_met * c_dt_e_met + kin_rbc_met * cd_p_met - qr6_e_met * c_cd_e_met - kout_rbc_met * cd_e_met
    d/dt(cd_c_met) <- ps_r_cd_difinf_met * c_cd_p_met + ps_urine_cd_difinf_met * c_cd_urine_met -
      ps_r_cd_difeff_met * c_cd_c_met - ps_urine_cd_difeff_met * c_cd_c_met
    d/dt(cd_urine_met) <- q_urine5 * c_dt_urine_met + ps_urine_cd_difeff_met * c_cd_c_met - ps_urine_cd_difinf_met * c_cd_urine_met - q_urine6 * c_cd_urine_met
    d/dt(urine_met) <- q_urine6 * c_cd_urine_met



    # --- Observations. Cc is metformin in plasma (the DDI endpoint of
    #     Figure 3); Cb is metformin in whole blood and Ccim is
    #     cimetidine in plasma, the perpetrator exposure driving the
    #     inhibition.
    Cc <- c_plasma_met
    Cb <- (1 - hct) * c_plasma_met + hct * c_rbc_met
    Ccim <- c_blood_cim / rb_cim
    Cc ~ prop(propSd)
  })
}
