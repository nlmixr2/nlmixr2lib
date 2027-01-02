Voronova_2021_imaradenant_mouse_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (mouse). Quantitative systems pharmacology model of the",
    "adenosine A2A receptor (A2AR) inhibitor imaradenant (AZD4635) alone and in",
    "combination with an anti-PD-L1 monoclonal antibody across syngeneic mouse",
    "tumor microenvironments (CT26, MC38, and MCA205). Couples a two-compartment",
    "oral PK sub-model with saturable Michaelis-Menten absorption for AZD4635",
    "and a one-compartment intraperitoneal PK sub-model for the anti-PD-L1 mAb",
    "to an immuno-oncology cancer-immunity cycle model (adapted from Kosinsky",
    "et al. 2018) with ten ODE states: drug disposition (depot, central,",
    "peripheral1 for AZD4635; depot_mab, central_mab for anti-PD-L1 mAb),",
    "logistic tumor growth with cytotoxic T-cell killing (tumor), naive and",
    "differentiated effector T cells (tcell_naive, tcell_ctl), intratumoral",
    "PD-L1 (pdl1), and intratumoral adenosine (adenosine). Competitive binding",
    "of adenosine and AZD4635 to A2AR modulates antigen presentation and the",
    "immune activation rate alongside PD-L1 and lumped immunosuppressive cells",
    "(ISC). Between-animal variability (BAV) is encoded on naive T-cell (sl)",
    "and ISC (sr) antigen-infiltration sensitivities, between-study variability",
    "(BSV) via study and syngeneic-model covariates, and residual error via a",
    "proportional error model on tumor volume. Optional post-day-7 modulation",
    "switches (cd73_block, isc_block, vacc_boost, act_boost; all fixed at 0 by",
    "default) reproduce the virtual combination scenarios of Figure 4C.",
    sep = " "
  )
  reference <- paste(
    "Voronova V, Peskov K, Kosinsky Y, Helmlinger G, Chu L, Borodovsky A,",
    "Woessner R, Sachsenmeier K, Shao W, Kumar R, Pouliot G, Merchant M,",
    "Kimko H, Mugundu G. Evaluation of Combination Strategies for the A2AR",
    "Inhibitor AZD4635 Across Tumor Microenvironment Conditions via a Systems",
    "Pharmacology Model. Front Immunol. 2021;12:617316.",
    "doi:10.3389/fimmu.2021.617316. PMID: 33737925. PMCID: PMC7962275.",
    "Model equations and parameters from Supplementary Material Section 2 and",
    "Table S2 and the authors' deposited Monolix model and parameter files",
    "(https://github.com/VeronikaVor2/IO-QSP-model-adenosine-:",
    "A2A_clean_tv_sim.txt, run01_finalref.mlxtran, populationParameters.txt).",
    "Core immuno-oncology structure and anti-PD-L1 mAb PK adapted from",
    "Kosinsky Y et al. J Immunother Cancer. 2018;6:30.",
    sep = " "
  )
  vignette <- "Voronova_2021_imaradenant_mouse_qsp"

  # Paper-mechanistic states for the co-administered anti-PD-L1 mAb and the
  # tumor microenvironment; depot, central, peripheral1, and tumor are
  # canonical compartments.
  paper_specific_compartments <- c(
    "depot_mab",
    "central_mab",
    "tcell_naive",
    "tcell_ctl",
    "pdl1",
    "adenosine"
  )

  paper_specific_parameters <- c(
    "lr_tumor",
    "ag_norm",
    "kpdl1",
    "kto_ado",
    "lconc_adenosine_tumor_max",
    "cd73_block",
    "isc_block",
    "vacc_boost",
    "act_boost",
    "cov_study_civ226_ec50_antigen_tcell_naive_infiltration",
    "cov_study_civ227_ec50_antigen_tcell_naive_infiltration",
    "cov_study_civ258_ec50_antigen_tcell_naive_infiltration"
  )

  units <- list(
    time = "day",
    dosing = paste(
      "mg for both agents. Imaradenant (AZD4635) is dosed orally into depot",
      "(0.25, 0.625, or 1.25 mg per 25 g mouse for 10, 25, or 50 mg/kg BID);",
      "anti-PD-L1 mAb is dosed intraperitoneally into depot_mab (0.125 mg per",
      "25 g mouse for 5 mg/kg BIW). Treatment starts on day 7 and runs to day 22.",
      sep = " "
    ),
    concentration = paste(
      "uL (= mm^3) for the observed tumor volume (tumor). Derived drug plasma",
      "concentrations (Cc for AZD4635, Cc_mab for anti-PD-L1 mAb) and",
      "intratumoral adenosine are in nM; T-cell states are cell counts; pdl1 is",
      "a normalized dimensionless expression level.",
      sep = " "
    )
  )
  dosing <- c("depot", "depot_mab")

  compartmentData <- list(
    depot = list(
      analyte = "imaradenant",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "imaradenant",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "imaradenant",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    depot_mab = list(
      analyte = "anti-PD-L1 monoclonal antibody",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_mab = list(
      analyte = "anti-PD-L1 monoclonal antibody",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    tumor = list(
      analyte = "tumor",
      units = "uL",
      specimen = "not applicable",
      verified = TRUE
    ),
    tcell_naive = list(
      analyte = "naive CD8 T cell",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tcell_ctl = list(
      analyte = "cytotoxic CD8 T-lymphocyte",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    pdl1 = list(
      analyte = "PD-L1",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    adenosine = list(
      analyte = "adenosine",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    TUMTP_MC38 = list(
      description = "Syngeneic murine MC38 colorectal tumor-model indicator (1 = MC38, 0 = other)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CT26 when TUMTP_MC38 = 0 and TUMTP_MCA205 = 0)",
      notes = "Modulates maximal intratumoral adenosine (vado) and ISC infiltration sensitivity (sr). Initial tumor volume shift beta_TVin_Model_MC38 is 0.",
      source_name = "Model"
    ),
    TUMTP_MCA205 = list(
      description = "Syngeneic murine MCA205 fibrosarcoma tumor-model indicator (1 = MCA205, 0 = other)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CT26 when TUMTP_MC38 = 0 and TUMTP_MCA205 = 0)",
      notes = "Modulates initial tumor volume (rbase_tumor), maximal intratumoral adenosine (vado), and ISC infiltration sensitivity (sr).",
      source_name = "Model"
    ),
    STUDY_CIV226 = list(
      description = "CT26 syngeneic mouse efficacy study CIV226 indicator (1 = CIV226, 0 = other)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (MCA205 efficacy study CIV151 when all STUDY_CIV* indicators are 0)",
      notes = "Modulates naive T-cell tumor infiltration sensitivity (sl). Paired with TUMTP_MC38 = 0, TUMTP_MCA205 = 0.",
      source_name = "Study"
    ),
    STUDY_CIV227 = list(
      description = "MC38 syngeneic mouse efficacy study CIV227 indicator (1 = CIV227, 0 = other)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (MCA205 efficacy study CIV151 when all STUDY_CIV* indicators are 0)",
      notes = "Modulates naive T-cell tumor infiltration sensitivity (sl). Paired with TUMTP_MC38 = 1, TUMTP_MCA205 = 0.",
      source_name = "Study"
    ),
    STUDY_CIV258 = list(
      description = "MCA205 syngeneic mouse dose-finding study CIV258 indicator (1 = CIV258, 0 = other)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (MCA205 efficacy study CIV151 when all STUDY_CIV* indicators are 0)",
      notes = "Modulates naive T-cell tumor infiltration sensitivity (sl). Paired with TUMTP_MC38 = 0, TUMTP_MCA205 = 1.",
      source_name = "Study"
    )
  )

  population <- list(
    species = "mouse (Balb/c; CT26, MC38, and MCA205 syngeneic tumor models)",
    n_subjects = 156L,
    n_studies = 4L,
    weight_median = "0.025 kg",
    disease_state = "subcutaneous syngeneic tumors (CT26, MC38, MCA205)",
    dose_range = paste(
      "AZD4635 (imaradenant) 10, 25, or 50 mg/kg PO twice daily (0.25, 0.625,",
      "or 1.25 mg per 25 g mouse) and anti-PD-L1 mAb 5 mg/kg IP twice weekly",
      "(0.125 mg per 25 g mouse), administered for 2 weeks starting on day 7.",
      sep = " "
    ),
    notes = paste(
      "Pooled tumor-size dynamics dataset from four syngeneic mouse studies",
      "(156 animals total in estimatedIndividualParameters.txt: 40 CT26 in",
      "CIV226, 36 MC38 in CIV227, 40 MCA205 in efficacy study CIV151, and 40",
      "MCA205 in dose-finding study CIV258; Materials and Methods describes",
      "116 mice across the three efficacy studies plus 40 mice in the",
      "dose-finding study). AZD4635 PK parameters were estimated separately",
      "from 9 Balb/c mice receiving single oral doses of 10, 25, or 50 mg/kg,",
      "and A2AR binding affinities from in vitro functional cAMP studies.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Imaradenant (AZD4635) PK and A2AR binding (Table S2 & A2A_clean_tv_sim.txt)
    # Estimated separately from mouse PK (n = 9) / in vitro cAMP data and
    # held constant during the tumor-volume NLME fit.
    # ------------------------------------------------------------------
    lvmax_abs <- fixed(log(12.6)); label("Maximal imaradenant (AZD4635) oral absorption rate (mg/day)")  # Table S2 Vmaxabs_AZD4635 = 12.6 mg/d (RSE 10.6%); A2A_clean_tv_sim.txt Vmaxabs_azd = 12.6
    lec50_abs <- fixed(log(0.178)); label("Imaradenant (AZD4635) gut amount for half-maximal absorption rate (mg)")  # Table S2 EC50abs_AZD4635 = 0.178 mg (RSE 21.9%); A2A_clean_tv_sim.txt EC50abs_azd = 0.178
    lkel <- fixed(log(320)); label("Imaradenant (AZD4635) central elimination rate constant (1/day)")  # Table S2 kel_AZD4635 = 320 1/d; A2A_clean_tv_sim.txt kel_azd = 320
    lq <- fixed(log(9.58)); label("Imaradenant (AZD4635) intercompartmental clearance (L/day)")  # Table S2 Q_AZD4635 = 9.58 L/d (RSE 18.5%); A2A_clean_tv_sim.txt Q_azd = 9.58
    lvc <- fixed(log(0.0476)); label("Imaradenant (AZD4635) central volume of distribution (L)")  # Table S2 Vc_AZD4635 = 0.0476 L (RSE 34.4%); A2A_clean_tv_sim.txt Vc_azd = 0.0476
    lvp <- fixed(log(1.43)); label("Imaradenant (AZD4635) peripheral volume of distribution (L)")  # Table S2 Vp_AZD4635 = 1.43 L (RSE 14.4%); A2A_clean_tv_sim.txt Vp_azd = 1.43
    mw_azd <- fixed(315.73); label("Imaradenant (AZD4635) molecular weight, taken from PubChem CID 86676119 (g/mol)")  # Table S2 MW_AZD4635 = 315.73 g/mol; A2A_clean_tv_sim.txt 315.73
    kd_azd <- fixed(13.43); label("Imaradenant (AZD4635) dissociation constant for A2AR (nM)")  # A2A_clean_tv_sim.txt Kd_azd = 13.43 nM (Table S2 misprints 0.013 nM, i.e. 0.013 uM)

    # ------------------------------------------------------------------
    # Anti-PD-L1 monoclonal antibody PK and binding (A2A_clean_tv_sim.txt & Table S2)
    # ------------------------------------------------------------------
    ka_mab <- fixed(8.0); label("Anti-PD-L1 mAb intraperitoneal absorption rate constant, taken from Kosinsky 2018 (1/day)")  # Table S2 ka = 8.0 d-1; A2A_clean_tv_sim.txt kainput1 = 8
    nmol_per_mg_antibody <- fixed(6.66); label("Anti-PD-L1 mAb dose conversion from mg to nmol (nmol/mg)")  # A2A_clean_tv_sim.txt convF1 = 6.66 (10/1.5, MW ~150 kDa)
    vc_mab <- fixed(0.003); label("Anti-PD-L1 mAb central volume of distribution, taken from Kosinsky 2018 (L)")  # Table S2 Vd = 0.003 L; A2A_clean_tv_sim.txt Vc = 0.003
    kel_mab <- fixed(0.1); label("Anti-PD-L1 mAb elimination rate constant, taken from Kosinsky 2018 (1/day)")  # A2A_clean_tv_sim.txt kelmab = 0.1 1/d (Table S2 prints 0.15 d-1)
    kd_mab <- fixed(30); label("Anti-PD-L1 mAb dissociation constant for PD-L1, taken from Kosinsky 2018 (nM)")  # Table S2 KD = 30 nM; A2A_clean_tv_sim.txt Kd1 = 30

    # ------------------------------------------------------------------
    # Tumor growth dynamics (populationParameters.txt & Table S2)
    # ------------------------------------------------------------------
    lrbase_tumor <- log(2.05452388904701); label("Initial tumor volume in CT26 and MC38 reference models (uL)")  # populationParameters.txt TVin_pop = 2.054524 (RSE 31.7%; Table S2 prints 2.05)
    cov_tumtp_mca205_rbase_tumor <- fixed(0.69); label("Log-scale MCA205 tumor-model effect on initial tumor volume (unitless)")  # populationParameters.txt beta_TVin_Model_MCA205 = 0.69; Table S2 0.69
    popmax_tumor <- fixed(3500); label("Maximal carrying-capacity tumor volume, assumed (uL)")  # populationParameters.txt TVmax_pop = 3500; Table S2 TVmax = 3500 uL
    kdeath_spont <- fixed(0.01); label("Spontaneous tumor cell death rate constant, taken from Kosinsky 2018 (1/day)")  # A2A_clean_tv_sim.txt d = 0.01; Table S2 d0 = 0.01 d-1
    lr_tumor <- log(0.521743095907443); label("Intrinsic logistic tumor growth rate constant (1/day)")  # populationParameters.txt r_pop = 0.521743 (RSE 10.0%; Table S2 prints 0.522)

    # ------------------------------------------------------------------
    # T-cell dynamics and cancer-immunity cycle (populationParameters.txt & Table S2)
    # ------------------------------------------------------------------
    kpro_tn <- fixed(3.0); label("Naive effector T-cell proliferation rate constant, taken from Kosinsky 2018 (1/day)")  # A2A_clean_tv_sim.txt kpro = 3; Table S2 3.0 d-1
    k_tcell_naive_tcell_ctl <- fixed(3.2); label("Naive effector T-cell differentiation rate constant, taken from Kosinsky 2018 (1/day)")  # A2A_clean_tv_sim.txt kdif = 3.2; Table S2 3.2 d-1
    kel_tn <- fixed(0.2); label("Naive effector T-cell elimination rate constant, taken from Kosinsky 2018 (1/day)")  # A2A_clean_tv_sim.txt kel = 0.2; Table S2 0.2 d-1
    k_apop_tcell_ctl <- fixed(2.0); label("Cytotoxic effector T-cell apoptosis rate constant, taken from Kosinsky 2018 (1/day)")  # A2A_clean_tv_sim.txt kapo = 2.0; Table S2 2.0 d-1
    kkill_tcell_ctl <- fixed(0.001); label("Tumor cell kill rate per cytotoxic effector T-cell, taken from Kosinsky 2018 (1/(day*cell))")  # populationParameters.txt beff_pop = 0.001; Table S2 0.001
    lkin_max_tcell_naive <- log(209.674023531827); label("Maximal influx rate of naive effector T cells (cells/day)")  # populationParameters.txt kLn_pop = 209.674 (RSE 5.47%; Table S2 prints 210)
    lec50_antigen_tcell_naive_infiltration <- log(4.55575391256157); label("Antigen sensitivity of naive T-cell tumor infiltration in CIV151 reference study (uL/day)")  # populationParameters.txt sL_pop = 4.555754 (RSE 24.3%; Table S2 prints 4.56)
    cov_study_civ226_ec50_antigen_tcell_naive_infiltration <- -0.737482483434612; label("Log-scale study CIV226 (CT26) effect on sL (unitless)")  # populationParameters.txt beta_sL_Study_CIV226 = -0.737482 (RSE 15.8%; Table S2 -0.737)
    cov_study_civ227_ec50_antigen_tcell_naive_infiltration <- -0.747030668928987; label("Log-scale study CIV227 (MC38) effect on sL (unitless)")  # populationParameters.txt beta_sL_Study_CIV227 = -0.747031 (RSE 15.2%; Table S2 -0.747)
    cov_study_civ258_ec50_antigen_tcell_naive_infiltration <- 0.261260213403196; label("Log-scale study CIV258 (MCA205) effect on sL (unitless)")  # populationParameters.txt beta_sL_Study_CIV258 = 0.261260 (RSE 31.5%; Table S2 0.261)
    ag_norm <- fixed(1); label("Control multiplier for systemic tumor antigen supply (unitless)")  # A2A_clean_tv_sim.txt Ag_fl = 1; Table S2 Ag_norm = 1

    # ------------------------------------------------------------------
    # Tumor microenvironment: PD-L1, adenosine / A2AR, and ISC
    # ------------------------------------------------------------------
    kpdl1 <- fixed(1.0); label("PD-L1 expression turnover rate constant, taken from Kosinsky 2018 (1/day)")  # Table S2 kpdl = 1.0 d-1; A2A_clean_tv_sim.txt unit rate in ddt_PDL1
    lkp_pdl1 <- log(1279.91714283438); label("Cytotoxic effector T-cell count for half-maximal PD-L1 induction (cells)")  # populationParameters.txt Kp_pop = 1279.917 (RSE 32.5%; Table S2 prints initial estimate 478)
    kto_ado <- fixed(1.0); label("Apparent intratumoral adenosine turnover rate constant, assumed (1/day)")  # Table S2 kado = 1 d-1; A2A_clean_tv_sim.txt km_to = 1
    lconc_adenosine_tumor_max <- fixed(log(100000)); label("Maximal intratumoral adenosine concentration in CT26 reference model (nM)")  # populationParameters.txt Vado_pop = 100000 nM (Table S2 100 uM)
    cov_tumtp_mc38_conc_adenosine_tumor_max <- fixed(-0.5); label("Log-scale MC38 tumor-model effect on maximal adenosine concentration (unitless)")  # populationParameters.txt beta_Vado_Model_MC38 = -0.5; Table S2 -0.5
    cov_tumtp_mca205_conc_adenosine_tumor_max <- fixed(-3); label("Log-scale MCA205 tumor-model effect on maximal adenosine concentration (unitless)")  # populationParameters.txt beta_Vado_Model_MCA205 = -3; Table S2 -3
    tumor_volume50_adenosine <- fixed(80); label("Tumor volume for half-maximal intratumoral adenosine accumulation (uL)")  # populationParameters.txt Kado_pop = 80 uL (omitted from Table S2; run01_finalref.mlxtran FIXED)
    sf_adenosine <- fixed(1); label("Scaling factor from total intratumoral to effective extracellular adenosine (unitless)")  # populationParameters.txt sCf_pop = 1; Table S2 scF_Ado = 1
    kd_ado <- fixed(1182); label("Adenosine dissociation constant for A2AR (nM)")  # A2A_clean_tv_sim.txt Kd_ado = 1182 nM (Table S2 1.182 uM)
    vmax_supr <- fixed(0.7); label("Maximal adenosine/A2AR-mediated immune suppression (unitless)")  # A2A_clean_tv_sim.txt Vmax_supr = 0.7 (Table S2 prints Fmax_A2Rs = 1)
    lic50_a2ar <- log(1.82315256991075); label("A2AR occupancy for half-maximal adenosine-mediated immune suppression (unitless)")  # populationParameters.txt IC50_pop = 1.823153 (RSE 39.3%; omitted from Table S2)
    lec50_antigen_immunosuppressive_infiltration <- log(57.0519720073586); label("Antigen sensitivity of immunosuppressive cell infiltration in CT26 reference model (uL/day)")  # populationParameters.txt sR_pop = 57.05197 (RSE 38.5%; Table S2 prints 57.1)
    cov_tumtp_mc38_ec50_antigen_immunosuppressive_infiltration <- -0.155518400669642; label("Log-scale MC38 tumor-model effect on sR (unitless)")  # populationParameters.txt beta_sR_Model_MC38 = -0.155518 (RSE 53.8%; Table S2 -0.156)
    cov_tumtp_mca205_ec50_antigen_immunosuppressive_infiltration <- 0.530815811383967; label("Log-scale MCA205 tumor-model effect on sR (unitless)")  # populationParameters.txt beta_sR_Model_MCA205 = 0.530816 (RSE 15.6%; Table S2 0.531)

    # ------------------------------------------------------------------
    # Optional post-day-7 virtual combination switches (A2A_clean_tv_sim.txt,
    # Figure 4C; all 0 in the fitted AZD4635 + anti-PD-L1 mAb model)
    # ------------------------------------------------------------------
    cd73_block <- fixed(0); label("Fractional post-day-7 blockade of adenosine production by CD73 mAb (unitless)")  # A2A_clean_tv_sim.txt cd73 = 0 default (1 for Figure 4C CD73 mAb)
    isc_block <- fixed(0); label("Fractional post-day-7 blockade of immunosuppressive cell influx (unitless)")  # A2A_clean_tv_sim.txt cytost = 0 default (1 for Figure 4C ISC blocker)
    vacc_boost <- fixed(0); label("Fractional post-day-7 increase in tumor antigen supply by vaccine (unitless)")  # A2A_clean_tv_sim.txt vacc = 0 default (1 for Figure 4C vaccine)
    act_boost <- fixed(0); label("Fractional post-day-7 increase in naive T-cell influx by ACT (unitless)")  # A2A_clean_tv_sim.txt act = 0 default (1 for Figure 4C ACT)

    # ------------------------------------------------------------------
    # Between-animal variability (Monolix omega reported as SD; squared here)
    # ------------------------------------------------------------------
    etalec50_antigen_tcell_naive_infiltration ~ 0.103829755610885  # populationParameters.txt omega_sL = 0.322226 SD (RSE 7.47%; Table S2 0.322); variance = 0.322226249102547^2
    etalec50_antigen_immunosuppressive_infiltration ~ 0.0187241134021164 # populationParameters.txt omega_sR = 0.136836 SD (RSE 29.4%; Table S2 0.137); variance = 0.136836082237707^2

    # ------------------------------------------------------------------
    # Residual error on observed tumor volume
    # ------------------------------------------------------------------
    propSd_tumor <- 0.270883650012783; label("Proportional residual error on tumor volume (fraction)")  # populationParameters.txt b1 = 0.270884 (RSE 3.02%; Table S2 b = 0.271)
  })

  model({
    # 1. Individual structural and covariate-adjusted parameters
    vmax_abs <- exp(lvmax_abs)
    ec50_abs <- exp(lec50_abs)
    kel <- exp(lkel)
    q <- exp(lq)
    vc <- exp(lvc)
    vp <- exp(lvp)

    rbase_tumor <- exp(lrbase_tumor + cov_tumtp_mca205_rbase_tumor * TUMTP_MCA205)
    r_tumor <- exp(lr_tumor)
    kin_max_tcell_naive <- exp(lkin_max_tcell_naive)
    ec50_antigen_tcell_naive_infiltration <- exp(
      lec50_antigen_tcell_naive_infiltration +
        cov_study_civ226_ec50_antigen_tcell_naive_infiltration * STUDY_CIV226 +
        cov_study_civ227_ec50_antigen_tcell_naive_infiltration * STUDY_CIV227 +
        cov_study_civ258_ec50_antigen_tcell_naive_infiltration * STUDY_CIV258 +
        etalec50_antigen_tcell_naive_infiltration
    )
    kp_pdl1 <- exp(lkp_pdl1)
    conc_adenosine_tumor_max <- exp(lconc_adenosine_tumor_max + cov_tumtp_mc38_conc_adenosine_tumor_max * TUMTP_MC38 + cov_tumtp_mca205_conc_adenosine_tumor_max * TUMTP_MCA205)
    ic50_a2ar <- exp(lic50_a2ar)
    ec50_antigen_immunosuppressive_infiltration <- exp(lec50_antigen_immunosuppressive_infiltration + cov_tumtp_mc38_ec50_antigen_immunosuppressive_infiltration * TUMTP_MC38 + cov_tumtp_mca205_ec50_antigen_immunosuppressive_infiltration * TUMTP_MCA205 + etalec50_antigen_immunosuppressive_infiltration)

    # 2. Micro-constants and drug disposition ODEs (Supplement Eqs 1-5; A2A_clean_tv_sim.txt)
    k12 <- q / vc
    k21 <- q / vp
    abs_rate <- vmax_abs * depot / (ec50_abs + depot)

    d/dt(depot) <- -abs_rate
    d/dt(central) <- abs_rate - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    d/dt(depot_mab) <- -ka_mab * depot_mab
    d/dt(central_mab) <- ka_mab * depot_mab * nmol_per_mg_antibody - kel_mab * central_mab

    # Drug plasma concentrations in nM
    # AZD4635: (mg / L) / (g / mol) * 1e6 = nM; mAb: nmol / L = nM
    Cc <- central / vc / mw_azd * 1e6
    Cc_mab <- central_mab / vc_mab

    # 3. Treatment-period and growth-arrest switches (A2A_clean_tv_sim.txt)
    if (time > 7 & tumor < 10) {
      xf <- 0
    } else {
      xf <- 1
    }
    if (time > 7) {
      tr_fac <- 1
    } else {
      tr_fac <- 0
    }

    # 4. Receptor occupancy and immune suppression (Supplement Eqs 13, 15, 16)
    pdl1_unbound <- pdl1 / (1 + Cc_mab / kd_mab)
    a2ar_occup <- (adenosine * sf_adenosine / kd_ado) / (1 + adenosine * sf_adenosine / kd_ado + Cc / kd_azd)
    ado_suppr <- vmax_supr * a2ar_occup / (a2ar_occup + ic50_a2ar)

    # 5. Antigen release and immune activation rate (Supplement Eqs 7, 8, 11, 17)
    tkr <- kkill_tcell_ctl * tcell_ctl + kdeath_spont
    tcd <- tkr * tumor
    ag <- tcd * (1 - ado_suppr) * ag_norm * (1 + vacc_boost * tr_fac)
    ag_norm_rate <- tkr * (1 - ado_suppr) * ag_norm * (1 + vacc_boost * tr_fac)
    isc <- (ag / (ag + ec50_antigen_immunosuppressive_infiltration)) * (1 - isc_block * tr_fac)
    iar <- (1 - pdl1_unbound) * (1 - isc) * (1 - ado_suppr)
    tn_inf <- kin_max_tcell_naive * ag / (ag + ec50_antigen_tcell_naive_infiltration) * (1 + act_boost * tr_fac)
    cd8_total <- tcell_ctl + tcell_naive

    # 6. Initial condition (only tumor volume is seeded; TME states start at 0)
    tumor(0) <- rbase_tumor

    # 7. Tumor, T-cell, PD-L1, and adenosine ODEs (Supplement Eqs 6, 9, 10, 12, 14)
    d/dt(tumor) <- tumor * r_tumor * (1 - tumor / popmax_tumor) * xf - tcd
    d/dt(tcell_naive) <- tn_inf + iar * (kpro_tn - k_tcell_naive_tcell_ctl) * tcell_naive - kel_tn * tcell_naive
    d/dt(tcell_ctl) <- iar * k_tcell_naive_tcell_ctl * tcell_naive - k_apop_tcell_ctl * tcell_ctl
    d/dt(pdl1) <- kpdl1 * (tcell_ctl / (tcell_ctl + kp_pdl1) - pdl1)
    d/dt(adenosine) <- kto_ado * (conc_adenosine_tumor_max * tumor * (1 - cd73_block * tr_fac) / (tumor + tumor_volume50_adenosine) - adenosine)

    # 8. Observation and residual error (Supplement Eq 23; run01_finalref.mlxtran)
    tumor ~ prop(propSd_tumor)
  })
}
