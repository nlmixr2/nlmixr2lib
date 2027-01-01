Scotcher_2020_creatinine_bidirectionalOCT2 <- function() {
  description <- paste(
    "PBPK (semi-mechanistic kidney model, MATLAB/Simulink). Physiologically-based",
    "model of creatinine renal disposition in healthy adults (Scotcher 2020),",
    "bidirectional-OCT2 variant, coupled to one- and two-compartment PK models of 11",
    "renal-transporter inhibitors (trimethoprim, cimetidine, DX-619, cobicistat,",
    "dolutegravir, indomethacin, pyrimethamine, famotidine at low and high dose,",
    "ranolazine, rilpivirine, ranitidine) to simulate creatinine-drug interactions.",
    "Creatinine is synthesised at a constant rate into a central compartment (with",
    "an optional oral creatinine depot) and handled by the proximal tubule through",
    "three states (peritubular blood/interstitium, tubular cell, tubular filtrate):",
    "glomerular filtration, basolateral OAT2 uptake, bidirectional basolateral OCT2",
    "transport of the cationic species driven by the membrane potential",
    "(Goldman-Hodgkin-Katz flux), apical MATE1 and MATE2-K efflux into the filtrate, and",
    "transcellular and paracellular passive permeability, with a fixed fraction of",
    "the distal filtrate reabsorbed; non-renal clearance is minor. Apparent",
    "permeability and OAT2 intrinsic clearance were fitted to creatinine renal",
    "clearance and creatinine-trimethoprim interaction data, the other transporter",
    "clearances following at fixed ratios to OAT2. Each inhibitor's unbound plasma",
    "concentration inhibits the transporters competitively. Creatinine starts at",
    "its analytic steady state.",
    sep = " "
  )
  reference <- paste(
    "Scotcher D, Arya V, Yang X, Zhao P, Zhang L, Huang S-M, Rostami-Hodjegan A,",
    "Galetin A. A Novel Physiologically Based Model of Creatinine Renal",
    "Disposition to Integrate Current Knowledge of Systems Parameters and Clinical",
    "Observations. CPT Pharmacometrics Syst Pharmacol. 2020;9(6):310-321.",
    "doi:10.1002/psp4.12509.",
    "Model structure and the fitted creatinine parameters are taken from the",
    "deposited MATLAB/Simulink code (Supporting Information 'Model Code and Data':",
    "Creatinine_Inh_model_bidirectional.slx, runmodel_creat_inh_bidirectional.m, reabivive.m,",
    "CreatinineModelsWorkspace.mat); inhibitor PK and IC50 values from the",
    "Supplementary Material Tables S-3 and S-5.",
    sep = " "
  )
  vignette <- "Scotcher_2020_creatinine"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list()

  # The three proximal-tubule states and the inhibitor compartments carry
  # names that are specific to this model. `central_creatinine` and
  # `urine_creatinine` use the registered `creatinine` co-analyte suffix.
  paper_specific_compartments <- c(
    "depot_creatinine",
    "pt_blood",
    "pt_cell",
    "pt_filtrate",
    "depot_trimethoprim",
    "central_trimethoprim",
    "depot_cimetidine",
    "central_cimetidine",
    "central_dx619",
    "depot_cobicistat",
    "central_cobicistat",
    "depot_dolutegravir",
    "central_dolutegravir",
    "peripheral1_dolutegravir",
    "depot_indomethacin",
    "central_indomethacin",
    "peripheral1_indomethacin",
    "depot_pyrimethamine",
    "central_pyrimethamine",
    "depot_famotidine_lowdose",
    "central_famotidine_lowdose",
    "depot_famotidine_highdose",
    "central_famotidine_highdose",
    "depot_ranolazine",
    "central_ranolazine",
    "depot_rilpivirine",
    "central_rilpivirine",
    "peripheral1_rilpivirine",
    "depot_ranitidine",
    "central_ranitidine"
  )

  compartmentData <- list(
    depot_creatinine = list(analyte = "creatinine", units = "mg", specimen = "administration site", verified = TRUE),
    central_creatinine = list(analyte = "creatinine", units = "mg", specimen = "serum", verified = TRUE),
    pt_blood = list(analyte = "creatinine", units = "mg", specimen = "tissue", verified = TRUE),
    pt_cell = list(analyte = "creatinine", units = "mg", specimen = "tissue", verified = TRUE),
    pt_filtrate = list(analyte = "creatinine", units = "mg", specimen = "urine", verified = TRUE),
    urine_creatinine = list(analyte = "creatinine", units = "mg", specimen = "urine", verified = TRUE),
    depot_trimethoprim = list(
      analyte = "trimethoprim",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_trimethoprim = list(analyte = "trimethoprim", units = "mg", specimen = "plasma", verified = TRUE),
    depot_cimetidine = list(analyte = "cimetidine", units = "mg", specimen = "administration site", verified = TRUE),
    central_cimetidine = list(analyte = "cimetidine", units = "mg", specimen = "plasma", verified = TRUE),
    central_dx619 = list(analyte = "DX-619", units = "mg", specimen = "plasma", verified = TRUE),
    depot_cobicistat = list(analyte = "cobicistat", units = "mg", specimen = "administration site", verified = TRUE),
    central_cobicistat = list(analyte = "cobicistat", units = "mg", specimen = "plasma", verified = TRUE),
    depot_dolutegravir = list(
      analyte = "dolutegravir",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_dolutegravir = list(analyte = "dolutegravir", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_dolutegravir = list(analyte = "dolutegravir", units = "mg", specimen = "tissue", verified = TRUE),
    depot_indomethacin = list(
      analyte = "indomethacin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_indomethacin = list(analyte = "indomethacin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_indomethacin = list(analyte = "indomethacin", units = "mg", specimen = "tissue", verified = TRUE),
    depot_pyrimethamine = list(
      analyte = "pyrimethamine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_pyrimethamine = list(analyte = "pyrimethamine", units = "mg", specimen = "plasma", verified = TRUE),
    depot_famotidine_lowdose = list(
      analyte = "famotidine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_famotidine_lowdose = list(analyte = "famotidine", units = "mg", specimen = "plasma", verified = TRUE),
    depot_famotidine_highdose = list(
      analyte = "famotidine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_famotidine_highdose = list(analyte = "famotidine", units = "mg", specimen = "plasma", verified = TRUE),
    depot_ranolazine = list(analyte = "ranolazine", units = "mg", specimen = "administration site", verified = TRUE),
    central_ranolazine = list(analyte = "ranolazine", units = "mg", specimen = "plasma", verified = TRUE),
    depot_rilpivirine = list(analyte = "rilpivirine", units = "mg", specimen = "administration site", verified = TRUE),
    central_rilpivirine = list(analyte = "rilpivirine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_rilpivirine = list(analyte = "rilpivirine", units = "mg", specimen = "tissue", verified = TRUE),
    depot_ranitidine = list(analyte = "ranitidine", units = "mg", specimen = "administration site", verified = TRUE),
    central_ranitidine = list(analyte = "ranitidine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  dosing <- c(
    "depot_creatinine",
    "depot_trimethoprim",
    "depot_cimetidine",
    "central_dx619",
    "depot_cobicistat",
    "depot_dolutegravir",
    "depot_indomethacin",
    "depot_pyrimethamine",
    "depot_famotidine_lowdose",
    "depot_famotidine_highdose",
    "depot_ranolazine",
    "depot_rilpivirine",
    "depot_ranitidine"
  )

  population <- list(
    species = "human",
    n_subjects = 44L,
    n_studies = 6L,
    disease_state = "healthy adults with normal renal function (GFR or creatinine clearance > 80 mL/min)",
    dose_range = paste(
      "Trimethoprim 200-1600 mg/day oral (fitting data); 10 further perpetrators at",
      "their clinical creatinine-interaction regimens (Table S-5)"
    ),
    regions = "Published literature and US FDA Clinical Pharmacology reviews",
    notes = paste(
      "System parameters are literature values for a typical healthy adult",
      "(Table 1, Table S-2: 73 kg reference body weight, GFR 7.5 L/h). Apparent",
      "permeability and OAT2 intrinsic clearance were fitted to an observed",
      "creatinine renal clearance of 8.2 L/h and to the steady-state or maximal",
      "percent change in serum creatinine of six creatinine-trimethoprim",
      "interaction studies (44 subjects, 200-1600 mg/day). Perpetrator PK models",
      "were fitted by naive pooling to published mean profiles or taken from",
      "published population PK analyses (Supplementary Material Section 5)."
    )
  )

  paper_specific_parameters <- c("ratio_clint_oct2_oat2", "ratio_clint_mate1_oat2", "ratio_clint_mate2k_oat2")

  ini({
    # ---------------------------------------------------------------
    # Creatinine system parameters (Table 1; exact values from the deposited
    # CreatinineModelsWorkspace.mat 'system' vector)
    ksyn_creatinine <- fixed(70.8); label("Endogenous creatinine synthesis rate (mg/h)") # Table 1 R_syn 70.8; .mat system(1) 'G' 70.8
    lvc_creatinine <- fixed(log(43.498635)); label("Creatinine central (reservoir) volume (L)") # Table 1 V_2 43.5; Table S-2 Vc 43.499; .mat system(2) 'Volc' 43.498635
    cl_nonrenal_creatinine <- fixed(0.17); label("Non-renal creatinine clearance (L/h)") # Table 1 CLnonrenal 0.17; .mat system(3)
    gfr <- fixed(7.5); label("Glomerular filtration rate (L/h)") # Table 1 GFR 7.5; .mat system(4)
    v_ptbi <- fixed(0.08176); label("Proximal tubule blood and interstitium water volume (L)") # Table 1 V_3 0.0818; Table S-2 V_PT,bi 0.08176; .mat system(5)
    q_proximal_tubule_blood <- fixed(58.449); label("Blood flow rate to the proximal tubule (L/h)") # Table 1 Q_PT,blood 58.45; Table S-2 58.449; .mat system(6)
    v_ptc <- fixed(0.066076); label("Proximal tubule intracellular water volume (L)") # Table 1 V_4 0.0661; Table S-2 V_PT,cell 0.066076; .mat system(7)
    v_ptfilt <- fixed(0.053529); label("Proximal tubule filtrate (luminal) volume (L)") # Table 1 V_5 0.0535; Table S-2 V_PT,filt 0.053529; .mat system(8)
    q_ptdt <- fixed(2.7); label("Filtrate flow rate exiting the proximal tubule (L/h)") # Table 1 Q_PT-U,filt 2.7; .mat system(9)
    pka_creatinine <- fixed(4.74); label("Creatinine pKa; base (unitless)") # Table 1 pKa 4.74; .mat 'creatininePka' 4.74
    ph_blood <- fixed(7.4); label("pH of blood plasma (unitless)") # Table 1 pHplasma 7.4; .mat system(11)
    ph_ptc <- fixed(7.2); label("pH of the proximal tubule cell (unitless)") # Table 1 pHPTC 7.2; .mat system(12)
    em_ptc <- fixed(-0.07); label("Membrane potential across the basolateral membrane of the proximal tubule cell (V)") # Table 1 PhiPTC -0.07; .mat system(10) 'Em' -0.07
    z_creatinine <- fixed(1); label("Valence of cationic creatinine (unitless)") # Table 1 Z +1; Creatinine_Inh_model_bidirectional.slx block 'N/z' (default value 1)
    faraday <- fixed(96490); label("Faraday constant; C/mol (not stated)") # Table 1 F 96,490; .slx block 'N/F' 96490
    gas_constant <- fixed(8.314); label("Gas constant (J/mol/K)") # Table 1 R 8.314; .slx block 'N/R' 8.314
    temp_body <- fixed(310); label("Absolute temperature (K)") # Table 1 T 310; .slx block 'N/T' 310
    lka_creatinine <- fixed(log(1)); label("Absorption rate constant of oral exogenous creatinine (1/h)") # Table 1 k_a 1 'Assumed value to recover rapid absorption'

    # Passive permeability: apparent permeability scaled by tubular surface
    # areas (reabivive.m). Papp and the OAT2 intrinsic clearance were fitted
    # to creatinine-trimethoprim data (Table 3 section 3).
    papp_creatinine <- 14.0126438178; label("Creatinine apparent permeability (1e-6 cm/s)") # Table 3 footnote f 'Estimated Papp = 14.0'; .mat globalMin(2).Theta(1) 14.0126438178
    sa_pt <- fixed(61072.5611857856); label("Proximal tubule surface area (cm^2)") # reabivive.m 'Papp/1000000*60*61072.5611857856*60/1000'
    f_transcellular <- fixed(0.07); label("Fraction of proximal tubule permeability through the transcellular route (unitless)") # reabivive.m 'CLpd_pt*0.07*2' and 'CLpd_pt*0.93' (Eqs 3-6 f_Trans)
    sa_loh <- fixed(1628.60163); label("Loop of Henle surface area (cm^2)") # reabivive.m 'Papp/1000000*60*1628.60163'
    sa_dt <- fixed(2073.45115); label("Distal tubule surface area (cm^2)") # reabivive.m 'Papp/1000000*60*2073.45115'
    sa_cd <- fixed(453.48631793); label("Collecting duct surface area (cm^2)") # reabivive.m 'Papp/1000000*60*453.48631793'
    q_loh <- fixed(35); label("Filtrate flow in the loop of Henle (mL/min)") # reabivive.m 'CLintLoH/(CLintLoH+35)'
    q_distal_tubule <- fixed(17.8); label("Filtrate flow in the distal tubule (mL/min)") # reabivive.m 'CLintDT/(CLintDT+17.8)'
    q_collecting_duct <- fixed(6.3); label("Filtrate flow in the collecting duct (mL/min)") # reabivive.m 'CLintCD/(CLintCD+6.3)'

    # Transporter intrinsic clearances: OAT2 fitted, the others at fixed ratios
    # to OAT2 (Eq 22, .mat 'optimList.Rel' row 2). The OCT2 ratio applies to
    # CL_int,OCT2,preMP (Eqs 8, 11), which acts on the cationic fraction only;
    # times that fraction at pH 7.4 (0.002183) it is the 8.75 L/h of Table 3.
    clint_oat2 <- 21.4857307826; label("OAT2 intrinsic clearance (L/h)") # Table 3 section 3 'bidirectional OCT2 model' OAT2 21.5; .mat globalMin(2).Theta(2) 21.4857307826
    ratio_clint_oct2_oat2 <- fixed(186.60706353); label("Ratio of OCT2 (without membrane-potential effect) to OAT2 intrinsic clearance (unitless)") # .mat optimList.Rel(2,1) 186.60706353; x clint_oat2 x cationic fraction = Table 3 OCT2 8.75
    ratio_clint_mate1_oat2 <- fixed(0.0075373907893); label("Ratio of MATE1 to OAT2 intrinsic clearance (unitless)") # .mat optimList.Rel(2,2); x clint_oat2 = Table 3 MATE1 0.162
    ratio_clint_mate2k_oat2 <- fixed(0.024526136532); label("Ratio of MATE2-K to OAT2 intrinsic clearance (unitless)") # .mat optimList.Rel(2,3); x clint_oat2 = Table 3 MATE2-K 0.527

    # ---------------------------------------------------------------
    # Perpetrator PK (Table S-3; Supplementary Material Section 5, Models 1-3
    # and the intravenous one-compartment model). F = 1 for all oral models
    # (Section 5: 'F was assumed to be 1'), so CL and V are apparent values.
    # fu,p and IC50 from Table S-5. The printed Table S-5 header lists OCT2
    # before OAT2, but the deposited code carries the first IC50 column as
    # OAT2 (trimethoprim OAT2_IC50 1000, OCT2_IC50 25.8), so the first column
    # is taken as OAT2. IC50 = 1000 uM means no inhibition (Table S-5 footnote b).
    # Molecular weights convert mg doses to umol; only trimethoprim's is in the
    # deposited code, the rest are PubChem free-base values.

    # Trimethoprim: Model 1, fitted to all literature data
    lcl_trimethoprim <- log(3.776); label("Trimethoprim apparent clearance (L/h)") # Table S-3 CL 3.78; .mat drugInfoStruct.CL 3.776
    lvc_trimethoprim <- log(97.82); label("Trimethoprim apparent volume (L)") # Table S-3 V2 97.82; .mat drugInfoStruct.Vc 97.82
    lka_trimethoprim <- log(4.373); label("Trimethoprim absorption rate constant (1/h)") # Table S-3 ka 4.37; .mat drugInfoStruct.ka 4.373
    fu_trimethoprim <- fixed(0.51); label("Trimethoprim fraction unbound in plasma (fraction)") # Table S-5 0.510; .mat fup 0.51
    mw_trimethoprim <- fixed(290.32); label("Trimethoprim molecular weight (g/mol)") # .mat drugInfoStruct.Mr 290.32
    ic50_oat2_trimethoprim <- fixed(1000); label("Trimethoprim IC50 on OAT2 (uM)") # Table S-5 1000 (footnote b); .mat OAT2_IC50 1000
    ic50_oct2_trimethoprim <- fixed(25.8); label("Trimethoprim IC50 on OCT2 (uM)") # Table S-5 25.8; .mat OCT2_IC50 25.8
    ic50_mate1_trimethoprim <- fixed(1.62); label("Trimethoprim IC50 on MATE1 (uM)") # Table S-5 1.62; .mat MATE1_IC50 1.62
    ic50_mate2k_trimethoprim <- fixed(0.58); label("Trimethoprim IC50 on MATE2-K (uM)") # Table S-5 0.58; .mat MATE2K_IC50 0.58

    # Cimetidine: Model 1
    lcl_cimetidine <- log(39.20); label("Cimetidine apparent clearance (L/h)") # Table S-3 CL 39.20
    lvc_cimetidine <- log(115.80); label("Cimetidine apparent volume (L)") # Table S-3 V2 115.80
    lka_cimetidine <- log(1.57); label("Cimetidine absorption rate constant (1/h)") # Table S-3 ka 1.57
    fu_cimetidine <- fixed(0.824); label("Cimetidine fraction unbound in plasma (fraction)") # Table S-5 0.824
    mw_cimetidine <- fixed(252.34); label("Cimetidine molecular weight (g/mol)") # PubChem CID 2756, C10H16N6S; not printed in the source
    ic50_oat2_cimetidine <- fixed(102.3); label("Cimetidine IC50 on OAT2 (uM)") # Table S-5 102.3
    ic50_oct2_cimetidine <- fixed(36.3); label("Cimetidine IC50 on OCT2 (uM)") # Table S-5 36.3
    ic50_mate1_cimetidine <- fixed(3.78); label("Cimetidine IC50 on MATE1 (uM)") # Table S-5 3.78
    ic50_mate2k_cimetidine <- fixed(23.7); label("Cimetidine IC50 on MATE2-K (uM)") # Table S-5 23.7

    # DX-619: one-compartment intravenous model
    lcl_dx619 <- log(9.00); label("DX-619 clearance (L/h)") # Table S-3 CL 9.00
    lvc_dx619 <- log(114.80); label("DX-619 volume (L)") # Table S-3 V2 114.80
    fu_dx619 <- fixed(0.320); label("DX-619 fraction unbound in plasma (fraction)") # Table S-5 0.320
    mw_dx619 <- fixed(401.4); label("DX-619 molecular weight (g/mol)") # PubChem CID 9865774, C21H24FN3O4; not printed in the source
    ic50_oat2_dx619 <- fixed(1000); label("DX-619 IC50 on OAT2 (uM)") # Table S-5 1000 (footnote b)
    ic50_oct2_dx619 <- fixed(0.94); label("DX-619 IC50 on OCT2 (uM)") # Table S-5 0.94
    ic50_mate1_dx619 <- fixed(0.82); label("DX-619 IC50 on MATE1 (uM)") # Table S-5 0.82
    ic50_mate2k_dx619 <- fixed(0.1); label("DX-619 IC50 on MATE2-K (uM)") # Table S-5 0.1

    # Cobicistat: Model 1
    lcl_cobicistat <- log(10.00); label("Cobicistat apparent clearance (L/h)") # Table S-3 CL 10.00
    lvc_cobicistat <- log(67.40); label("Cobicistat apparent volume (L)") # Table S-3 V2 67.40
    lka_cobicistat <- log(0.49); label("Cobicistat absorption rate constant (1/h)") # Table S-3 ka 0.49
    fu_cobicistat <- fixed(0.063); label("Cobicistat fraction unbound in plasma (fraction)") # Table S-5 0.063
    mw_cobicistat <- fixed(776.0); label("Cobicistat molecular weight (g/mol)") # PubChem CID 25151504, C40H53N7O5S2; not printed in the source
    ic50_oat2_cobicistat <- fixed(24.1); label("Cobicistat IC50 on OAT2 (uM)") # Table S-5 24.1
    ic50_oct2_cobicistat <- fixed(10.7); label("Cobicistat IC50 on OCT2 (uM)") # Table S-5 10.7
    ic50_mate1_cobicistat <- fixed(4.1); label("Cobicistat IC50 on MATE1 (uM)") # Table S-5 4.1
    ic50_mate2k_cobicistat <- fixed(22.5); label("Cobicistat IC50 on MATE2-K (uM)") # Table S-5 22.5

    # Dolutegravir: Model 2
    lcl_dolutegravir <- log(0.65); label("Dolutegravir apparent clearance (L/h)") # Table S-3 CL 0.65
    lvc_dolutegravir <- log(9.09); label("Dolutegravir apparent central volume (L)") # Table S-3 V2 9.09
    lka_dolutegravir <- log(4.73); label("Dolutegravir absorption rate constant (1/h)") # Table S-3 ka 4.73
    lq_dolutegravir <- log(0.43); label("Dolutegravir apparent intercompartmental clearance (L/h)") # Table S-3 Q 0.43
    lvp_dolutegravir <- log(3.08); label("Dolutegravir apparent peripheral volume (L)") # Table S-3 V3 3.08
    fu_dolutegravir <- fixed(0.006); label("Dolutegravir fraction unbound in plasma (fraction)") # Table S-5 0.006
    mw_dolutegravir <- fixed(419.4); label("Dolutegravir molecular weight (g/mol)") # PubChem CID 54726191, C20H19F2N3O5; not printed in the source
    ic50_oat2_dolutegravir <- fixed(1000); label("Dolutegravir IC50 on OAT2 (uM)") # Table S-5 1000 (footnote b)
    ic50_oct2_dolutegravir <- fixed(8.25); label("Dolutegravir IC50 on OCT2 (uM)") # Table S-5 8.25
    ic50_mate1_dolutegravir <- fixed(5.8); label("Dolutegravir IC50 on MATE1 (uM)") # Table S-5 5.8
    ic50_mate2k_dolutegravir <- fixed(49.3); label("Dolutegravir IC50 on MATE2-K (uM)") # Table S-5 49.3

    # Indomethacin: Model 2
    lcl_indomethacin <- log(3.77); label("Indomethacin apparent clearance (L/h)") # Table S-3 CL 3.77
    lvc_indomethacin <- log(7.71); label("Indomethacin apparent central volume (L)") # Table S-3 V2 7.71
    lka_indomethacin <- log(1.86); label("Indomethacin absorption rate constant (1/h)") # Table S-3 ka 1.86
    lq_indomethacin <- log(2.24); label("Indomethacin apparent intercompartmental clearance (L/h)") # Table S-3 Q 2.24
    lvp_indomethacin <- log(19.30); label("Indomethacin apparent peripheral volume (L)") # Table S-3 V3 19.30
    fu_indomethacin <- fixed(0.060); label("Indomethacin fraction unbound in plasma (fraction)") # Table S-5 0.060
    mw_indomethacin <- fixed(357.8); label("Indomethacin molecular weight (g/mol)") # PubChem CID 3715, C19H16ClNO4; not printed in the source
    ic50_oat2_indomethacin <- fixed(2.1); label("Indomethacin IC50 on OAT2 (uM)") # Table S-5 2.1
    ic50_oct2_indomethacin <- fixed(1000); label("Indomethacin IC50 on OCT2 (uM)") # Table S-5 1000
    ic50_mate1_indomethacin <- fixed(1000); label("Indomethacin IC50 on MATE1 (uM)") # Table S-5 1000
    ic50_mate2k_indomethacin <- fixed(1000); label("Indomethacin IC50 on MATE2-K (uM)") # Table S-5 1000

    # Pyrimethamine: Model 1
    lcl_pyrimethamine <- log(1.14); label("Pyrimethamine apparent clearance (L/h)") # Table S-3 CL 1.14
    lvc_pyrimethamine <- log(137.18); label("Pyrimethamine apparent volume (L)") # Table S-3 V2 137.18
    lka_pyrimethamine <- log(2.04); label("Pyrimethamine absorption rate constant (1/h)") # Table S-3 ka 2.04
    fu_pyrimethamine <- fixed(0.112); label("Pyrimethamine fraction unbound in plasma (fraction)") # Table S-5 0.112
    mw_pyrimethamine <- fixed(248.71); label("Pyrimethamine molecular weight (g/mol)") # PubChem CID 4993, C12H13ClN4; not printed in the source
    ic50_oat2_pyrimethamine <- fixed(1000); label("Pyrimethamine IC50 on OAT2 (uM)") # Table S-5 1000 (footnote b)
    ic50_oct2_pyrimethamine <- fixed(0.93); label("Pyrimethamine IC50 on OCT2 (uM)") # Table S-5 0.93
    ic50_mate1_pyrimethamine <- fixed(0.17); label("Pyrimethamine IC50 on MATE1 (uM)") # Table S-5 0.17
    ic50_mate2k_pyrimethamine <- fixed(0.35); label("Pyrimethamine IC50 on MATE2-K (uM)") # Table S-5 0.35

    # Famotidine: two Model 1 parameter sets, one for low-dose (20 mg BID)
    # and one for high-dose (200 mg then 160 mg) regimens (Section 5)
    lcl_famotidine_lowdose <- log(60.74); label("Famotidine apparent clearance, low-dose model (L/h)") # Table S-3 'Famotidine (low dose)' CL 60.74
    lvc_famotidine_lowdose <- log(89.46); label("Famotidine apparent volume, low-dose model (L)") # Table S-3 'Famotidine (low dose)' V2 89.46
    lka_famotidine_lowdose <- log(0.27); label("Famotidine absorption rate constant, low-dose model (1/h)") # Table S-3 'Famotidine (low dose)' ka 0.27
    lcl_famotidine_highdose <- fixed(log(116.00)); label("Famotidine apparent clearance, high-dose model (L/h)") # Table S-3 'Famotidine (high dose)' CL 116.00 (published popPK, ref 65)
    lvc_famotidine_highdose <- fixed(log(715.00)); label("Famotidine apparent volume, high-dose model (L)") # Table S-3 'Famotidine (high dose)' V2 715.00 (published popPK, ref 65)
    lka_famotidine_highdose <- fixed(log(1.14)); label("Famotidine absorption rate constant, high-dose model (1/h)") # Table S-3 'Famotidine (high dose)' ka 1.14 (published popPK, ref 65)
    fu_famotidine <- fixed(0.724); label("Famotidine fraction unbound in plasma (fraction)") # Table S-5 0.724
    mw_famotidine <- fixed(337.5); label("Famotidine molecular weight (g/mol)") # PubChem CID 5702160, C8H15N7O2S3; not printed in the source
    ic50_oat2_famotidine <- fixed(184); label("Famotidine IC50 on OAT2 (uM)") # Table S-5 184
    ic50_oct2_famotidine <- fixed(27.9); label("Famotidine IC50 on OCT2 (uM)") # Table S-5 27.9
    ic50_mate1_famotidine <- fixed(0.27); label("Famotidine IC50 on MATE1 (uM)") # Table S-5 0.27
    ic50_mate2k_famotidine <- fixed(7.3); label("Famotidine IC50 on MATE2-K (uM)") # Table S-5 7.3

    # Ranolazine: Model 3 (linear plus Michaelis-Menten elimination), published
    # extended-release popPK estimates (Section 5, ref 67)
    lcl_ranolazine <- fixed(log(22.40)); label("Ranolazine apparent linear clearance (L/h)") # Table S-3 CL 22.40
    lvc_ranolazine <- fixed(log(110.00)); label("Ranolazine apparent volume (L)") # Table S-3 V2 110.00
    lka_ranolazine <- fixed(log(0.06)); label("Ranolazine absorption rate constant (1/h)") # Table S-3 ka 0.06
    lvmax_ranolazine <- fixed(log(128.6)); label("Ranolazine maximum saturable elimination rate (umol/h)") # Table S-3 Vmax 128.6
    lkm_ranolazine <- fixed(log(4.80)); label("Ranolazine Michaelis constant (uM)") # Table S-3 Km 4.80
    fu_ranolazine <- fixed(0.372); label("Ranolazine fraction unbound in plasma (fraction)") # Table S-5 0.372
    mw_ranolazine <- fixed(427.5); label("Ranolazine molecular weight (g/mol)") # PubChem CID 56959, C24H33N3O4; not printed in the source
    ic50_oat2_ranolazine <- fixed(109); label("Ranolazine IC50 on OAT2 (uM)") # Table S-5 109
    ic50_oct2_ranolazine <- fixed(7.42); label("Ranolazine IC50 on OCT2 (uM)") # Table S-5 7.42
    ic50_mate1_ranolazine <- fixed(5.56); label("Ranolazine IC50 on MATE1 (uM)") # Table S-5 5.56
    ic50_mate2k_ranolazine <- fixed(55.4); label("Ranolazine IC50 on MATE2-K (uM)") # Table S-5 55.4

    # Rilpivirine: Model 2
    lcl_rilpivirine <- log(8.84); label("Rilpivirine apparent clearance (L/h)") # Table S-3 CL 8.84
    lvc_rilpivirine <- log(142.83); label("Rilpivirine apparent central volume (L)") # Table S-3 V2 142.83
    lka_rilpivirine <- log(0.19); label("Rilpivirine absorption rate constant (1/h)") # Table S-3 ka 0.19
    lq_rilpivirine <- log(11.96); label("Rilpivirine apparent intercompartmental clearance (L/h)") # Table S-3 Q 11.96
    lvp_rilpivirine <- log(311.62); label("Rilpivirine apparent peripheral volume (L)") # Table S-3 V3 311.62
    fu_rilpivirine <- fixed(0.005); label("Rilpivirine fraction unbound in plasma (fraction)") # Table S-5 0.005
    mw_rilpivirine <- fixed(366.4); label("Rilpivirine molecular weight (g/mol)") # PubChem CID 6451164, C22H18N6; not printed in the source
    ic50_oat2_rilpivirine <- fixed(1000); label("Rilpivirine IC50 on OAT2 (uM)") # Table S-5 1000 (footnote b)
    ic50_oct2_rilpivirine <- fixed(0.38); label("Rilpivirine IC50 on OCT2 (uM)") # Table S-5 0.38
    ic50_mate1_rilpivirine <- fixed(0.25); label("Rilpivirine IC50 on MATE1 (uM)") # Table S-5 0.25
    ic50_mate2k_rilpivirine <- fixed(0.28); label("Rilpivirine IC50 on MATE2-K (uM)") # Table S-5 0.28

    # Ranitidine: Model 1
    lcl_ranitidine <- log(33.40); label("Ranitidine apparent clearance (L/h)") # Table S-3 CL 33.40
    lvc_ranitidine <- log(135.00); label("Ranitidine apparent volume (L)") # Table S-3 V2 135.00
    lka_ranitidine <- log(0.72); label("Ranitidine absorption rate constant (1/h)") # Table S-3 ka 0.72
    fu_ranitidine <- fixed(0.728); label("Ranitidine fraction unbound in plasma (fraction)") # Table S-5 0.728
    mw_ranitidine <- fixed(314.41); label("Ranitidine molecular weight (g/mol)") # PubChem CID 3001055, C13H22N4O3S; not printed in the source
    ic50_oat2_ranitidine <- fixed(1000); label("Ranitidine IC50 on OAT2 (uM)") # Table S-5 1000 (footnote b)
    ic50_oct2_ranitidine <- fixed(2.41); label("Ranitidine IC50 on OCT2 (uM)") # Table S-5 2.41
    ic50_mate1_ranitidine <- fixed(5.6); label("Ranitidine IC50 on MATE1 (uM)") # Table S-5 5.6
    ic50_mate2k_ranitidine <- fixed(3.4); label("Ranitidine IC50 on MATE2-K (uM)") # Table S-5 3.4
  })

  model({
    # --- Passive permeability and distal reabsorption (Eqs 3-6, reabivive.m) ---
    clpd_pt <- papp_creatinine / 1e6 * 60 * sa_pt * 60 / 1000
    clpd_mem <- clpd_pt * f_transcellular * 2
    clpd_para <- clpd_pt * (1 - f_transcellular)
    clint_loh <- papp_creatinine / 1e6 * 60 * sa_loh
    clint_dt <- papp_creatinine / 1e6 * 60 * sa_dt
    clint_cd <- papp_creatinine / 1e6 * 60 * sa_cd
    f_reab_dt <- 1 - (1 - clint_loh / (clint_loh + q_loh)) *
      (1 - clint_dt / (clint_dt + q_distal_tubule)) *
      (1 - clint_cd / (clint_cd + q_collecting_duct))

    # --- Transporter intrinsic clearances (Eq 22) ---
    clint_oct2 <- clint_oat2 * ratio_clint_oct2_oat2
    clint_mate1 <- clint_oat2 * ratio_clint_mate1_oat2
    clint_mate2k <- clint_oat2 * ratio_clint_mate2k_oat2

    # --- OCT2: bidirectional transport of cationic creatinine driven by the
    # membrane potential (Eqs 7, 9, 11; Goldman-Hodgkin-Katz form wired in
    # Creatinine_Inh_model_bidirectional.slx) ---
    f_cation_blood <- 10^(pka_creatinine - ph_blood) / (10^(pka_creatinine - ph_blood) + 1)
    f_cation_cell <- 10^(pka_creatinine - ph_ptc) / (10^(pka_creatinine - ph_ptc) + 1)
    n_ptc <- z_creatinine * em_ptc * faraday / (gas_constant * temp_body)
    ghk_ptc <- n_ptc / (exp(n_ptc) - 1)
    oct2_in <- clint_oct2 * ghk_ptc * f_cation_blood
    oct2_out <- clint_oct2 * ghk_ptc * f_cation_cell * exp(n_ptc)

    # --- Analytic steady state of the uninhibited creatinine system ---
    # Blood, cell and filtrate concentrations per unit central concentration
    # (Cramer's rule), then the central concentration from the whole-body
    # balance rsyn = cl_nr * C + urinary excretion rate.
    ss_m11 <- -(clpd_para + q_proximal_tubule_blood + clpd_mem + clint_oat2 + oct2_in)
    ss_m12 <- clpd_mem + oct2_out
    ss_m13 <- clpd_para
    ss_m21 <- clint_oat2 + oct2_in + clpd_mem
    ss_m22 <- -(2 * clpd_mem + clint_mate1 + clint_mate2k + oct2_out)
    ss_m23 <- clpd_mem
    ss_m31 <- clpd_para
    ss_m32 <- clint_mate1 + clint_mate2k + clpd_mem
    ss_m33 <- -(q_ptdt + clpd_mem + clpd_para)
    ss_r1 <- -q_proximal_tubule_blood
    ss_r3 <- -gfr
    ss_det <- ss_m11 * (ss_m22 * ss_m33 - ss_m23 * ss_m32) -
      ss_m12 * (ss_m21 * ss_m33 - ss_m23 * ss_m31) +
      ss_m13 * (ss_m21 * ss_m32 - ss_m22 * ss_m31)
    ss_xb <- (ss_r1 * (ss_m22 * ss_m33 - ss_m23 * ss_m32) -
      ss_m12 * (-ss_m23 * ss_r3) +
      ss_m13 * (-ss_m22 * ss_r3)) / ss_det
    ss_xt <- (ss_m11 * (-ss_m23 * ss_r3) -
      ss_r1 * (ss_m21 * ss_m33 - ss_m23 * ss_m31) +
      ss_m13 * (ss_m21 * ss_r3)) / ss_det
    ss_xf <- (ss_m11 * (ss_m22 * ss_r3) -
      ss_m12 * (ss_m21 * ss_r3) +
      ss_r1 * (ss_m21 * ss_m32 - ss_m22 * ss_m31)) / ss_det
    css_creatinine <- ksyn_creatinine / (cl_nonrenal_creatinine + q_ptdt * (1 - f_reab_dt) * ss_xf)

    # --- Creatinine and perpetrator PK ---
    vc_creatinine <- exp(lvc_creatinine)
    ka_creatinine <- exp(lka_creatinine)
    cl_trimethoprim <- exp(lcl_trimethoprim)
    vc_trimethoprim <- exp(lvc_trimethoprim)
    ka_trimethoprim <- exp(lka_trimethoprim)
    cl_cimetidine <- exp(lcl_cimetidine)
    vc_cimetidine <- exp(lvc_cimetidine)
    ka_cimetidine <- exp(lka_cimetidine)
    cl_dx619 <- exp(lcl_dx619)
    vc_dx619 <- exp(lvc_dx619)
    cl_cobicistat <- exp(lcl_cobicistat)
    vc_cobicistat <- exp(lvc_cobicistat)
    ka_cobicistat <- exp(lka_cobicistat)
    cl_dolutegravir <- exp(lcl_dolutegravir)
    vc_dolutegravir <- exp(lvc_dolutegravir)
    ka_dolutegravir <- exp(lka_dolutegravir)
    q_dolutegravir <- exp(lq_dolutegravir)
    vp_dolutegravir <- exp(lvp_dolutegravir)
    cl_indomethacin <- exp(lcl_indomethacin)
    vc_indomethacin <- exp(lvc_indomethacin)
    ka_indomethacin <- exp(lka_indomethacin)
    q_indomethacin <- exp(lq_indomethacin)
    vp_indomethacin <- exp(lvp_indomethacin)
    cl_pyrimethamine <- exp(lcl_pyrimethamine)
    vc_pyrimethamine <- exp(lvc_pyrimethamine)
    ka_pyrimethamine <- exp(lka_pyrimethamine)
    cl_famotidine_lowdose <- exp(lcl_famotidine_lowdose)
    vc_famotidine_lowdose <- exp(lvc_famotidine_lowdose)
    ka_famotidine_lowdose <- exp(lka_famotidine_lowdose)
    cl_famotidine_highdose <- exp(lcl_famotidine_highdose)
    vc_famotidine_highdose <- exp(lvc_famotidine_highdose)
    ka_famotidine_highdose <- exp(lka_famotidine_highdose)
    cl_ranolazine <- exp(lcl_ranolazine)
    vc_ranolazine <- exp(lvc_ranolazine)
    ka_ranolazine <- exp(lka_ranolazine)
    vmax_ranolazine <- exp(lvmax_ranolazine)
    km_ranolazine <- exp(lkm_ranolazine)
    cl_rilpivirine <- exp(lcl_rilpivirine)
    vc_rilpivirine <- exp(lvc_rilpivirine)
    ka_rilpivirine <- exp(lka_rilpivirine)
    q_rilpivirine <- exp(lq_rilpivirine)
    vp_rilpivirine <- exp(lvp_rilpivirine)
    cl_ranitidine <- exp(lcl_ranitidine)
    vc_ranitidine <- exp(lvc_ranitidine)
    ka_ranitidine <- exp(lka_ranitidine)

    # Total plasma concentrations (mg/L)
    Cc_trimethoprim <- central_trimethoprim / vc_trimethoprim
    Cc_cimetidine <- central_cimetidine / vc_cimetidine
    Cc_dx619 <- central_dx619 / vc_dx619
    Cc_cobicistat <- central_cobicistat / vc_cobicistat
    Cc_dolutegravir <- central_dolutegravir / vc_dolutegravir
    Cc_indomethacin <- central_indomethacin / vc_indomethacin
    Cc_pyrimethamine <- central_pyrimethamine / vc_pyrimethamine
    Cc_famotidine <- central_famotidine_lowdose / vc_famotidine_lowdose +
      central_famotidine_highdose / vc_famotidine_highdose
    Cc_ranolazine <- central_ranolazine / vc_ranolazine
    Cc_rilpivirine <- central_rilpivirine / vc_rilpivirine
    Cc_ranitidine <- central_ranitidine / vc_ranitidine

    # Unbound plasma concentrations (uM = mg/L / (g/mol) * 1000)
    Cc_trimethoprim_unbound <- fu_trimethoprim * Cc_trimethoprim / mw_trimethoprim * 1000
    Cc_cimetidine_unbound <- fu_cimetidine * Cc_cimetidine / mw_cimetidine * 1000
    Cc_dx619_unbound <- fu_dx619 * Cc_dx619 / mw_dx619 * 1000
    Cc_cobicistat_unbound <- fu_cobicistat * Cc_cobicistat / mw_cobicistat * 1000
    Cc_dolutegravir_unbound <- fu_dolutegravir * Cc_dolutegravir / mw_dolutegravir * 1000
    Cc_indomethacin_unbound <- fu_indomethacin * Cc_indomethacin / mw_indomethacin * 1000
    Cc_pyrimethamine_unbound <- fu_pyrimethamine * Cc_pyrimethamine / mw_pyrimethamine * 1000
    Cc_famotidine_unbound <- fu_famotidine * Cc_famotidine / mw_famotidine * 1000
    Cc_ranolazine_unbound <- fu_ranolazine * Cc_ranolazine / mw_ranolazine * 1000
    Cc_rilpivirine_unbound <- fu_rilpivirine * Cc_rilpivirine / mw_rilpivirine * 1000
    Cc_ranitidine_unbound <- fu_ranitidine * Cc_ranitidine / mw_ranitidine * 1000

    # Ranolazine saturable elimination: Vmax (umol/h) at a total plasma
    # concentration in uM, converted to mg/h
    c_ranolazine_um <- Cc_ranolazine / mw_ranolazine * 1000
    mm_ranolazine <- vmax_ranolazine * c_ranolazine_um / (km_ranolazine + c_ranolazine_um) * mw_ranolazine / 1000

    # --- Fraction of transporter activity remaining (Eq 23) ---
    # Competitive inhibition; the inhibitor terms add when more than one
    # perpetrator is dosed (the source simulated one perpetrator at a time).
    finh_oat2 <- 1 / (1 + Cc_trimethoprim_unbound / ic50_oat2_trimethoprim +
      Cc_cimetidine_unbound / ic50_oat2_cimetidine + Cc_dx619_unbound / ic50_oat2_dx619 +
      Cc_cobicistat_unbound / ic50_oat2_cobicistat + Cc_dolutegravir_unbound / ic50_oat2_dolutegravir +
      Cc_indomethacin_unbound / ic50_oat2_indomethacin + Cc_pyrimethamine_unbound / ic50_oat2_pyrimethamine +
      Cc_famotidine_unbound / ic50_oat2_famotidine + Cc_ranolazine_unbound / ic50_oat2_ranolazine +
      Cc_rilpivirine_unbound / ic50_oat2_rilpivirine + Cc_ranitidine_unbound / ic50_oat2_ranitidine)
    finh_oct2 <- 1 / (1 + Cc_trimethoprim_unbound / ic50_oct2_trimethoprim +
      Cc_cimetidine_unbound / ic50_oct2_cimetidine + Cc_dx619_unbound / ic50_oct2_dx619 +
      Cc_cobicistat_unbound / ic50_oct2_cobicistat + Cc_dolutegravir_unbound / ic50_oct2_dolutegravir +
      Cc_indomethacin_unbound / ic50_oct2_indomethacin + Cc_pyrimethamine_unbound / ic50_oct2_pyrimethamine +
      Cc_famotidine_unbound / ic50_oct2_famotidine + Cc_ranolazine_unbound / ic50_oct2_ranolazine +
      Cc_rilpivirine_unbound / ic50_oct2_rilpivirine + Cc_ranitidine_unbound / ic50_oct2_ranitidine)
    finh_mate1 <- 1 / (1 + Cc_trimethoprim_unbound / ic50_mate1_trimethoprim +
      Cc_cimetidine_unbound / ic50_mate1_cimetidine + Cc_dx619_unbound / ic50_mate1_dx619 +
      Cc_cobicistat_unbound / ic50_mate1_cobicistat + Cc_dolutegravir_unbound / ic50_mate1_dolutegravir +
      Cc_indomethacin_unbound / ic50_mate1_indomethacin + Cc_pyrimethamine_unbound / ic50_mate1_pyrimethamine +
      Cc_famotidine_unbound / ic50_mate1_famotidine + Cc_ranolazine_unbound / ic50_mate1_ranolazine +
      Cc_rilpivirine_unbound / ic50_mate1_rilpivirine + Cc_ranitidine_unbound / ic50_mate1_ranitidine)
    finh_mate2k <- 1 / (1 + Cc_trimethoprim_unbound / ic50_mate2k_trimethoprim +
      Cc_cimetidine_unbound / ic50_mate2k_cimetidine + Cc_dx619_unbound / ic50_mate2k_dx619 +
      Cc_cobicistat_unbound / ic50_mate2k_cobicistat + Cc_dolutegravir_unbound / ic50_mate2k_dolutegravir +
      Cc_indomethacin_unbound / ic50_mate2k_indomethacin + Cc_pyrimethamine_unbound / ic50_mate2k_pyrimethamine +
      Cc_famotidine_unbound / ic50_mate2k_famotidine + Cc_ranolazine_unbound / ic50_mate2k_ranolazine +
      Cc_rilpivirine_unbound / ic50_mate2k_rilpivirine + Cc_ranitidine_unbound / ic50_mate2k_ranitidine)

    # --- Creatinine fluxes (mg/h), Creatinine_Inh_model_bidirectional.slx ---
    c_cent <- central_creatinine / vc_creatinine
    c_blood <- pt_blood / v_ptbi
    c_cell <- pt_cell / v_ptc
    c_filt <- pt_filtrate / v_ptfilt
    j_oat2 <- clint_oat2 * finh_oat2 * c_blood
    j_oct2 <- finh_oct2 * (oct2_in * c_blood - oct2_out * c_cell)
    j_mate <- (clint_mate1 * finh_mate1 + clint_mate2k * finh_mate2k) * c_cell
    j_out_pt <- q_ptdt * c_filt

    # Eqs 12-17
    d/dt(depot_creatinine) <- -ka_creatinine * depot_creatinine
    d/dt(central_creatinine) <- ksyn_creatinine + ka_creatinine * depot_creatinine +
      j_out_pt * f_reab_dt + q_proximal_tubule_blood * c_blood -
      (cl_nonrenal_creatinine + gfr + q_proximal_tubule_blood) * c_cent
    d/dt(pt_blood) <- q_proximal_tubule_blood * c_cent + clpd_mem * c_cell + clpd_para * c_filt -
      (clpd_para + q_proximal_tubule_blood + clpd_mem) * c_blood - j_oct2 - j_oat2
    d/dt(pt_cell) <- j_oat2 + j_oct2 + clpd_mem * c_blood + clpd_mem * c_filt -
      2 * clpd_mem * c_cell - j_mate
    d/dt(pt_filtrate) <- j_mate + clpd_mem * c_cell + gfr * c_cent + clpd_para * c_blood -
      (q_ptdt + clpd_mem + clpd_para) * c_filt
    d/dt(urine_creatinine) <- j_out_pt * (1 - f_reab_dt)

    # Perpetrator PK (Supplementary Material Eqs S-24 to S-30)
    d/dt(depot_trimethoprim) <- -ka_trimethoprim * depot_trimethoprim
    d/dt(central_trimethoprim) <- ka_trimethoprim * depot_trimethoprim -
      cl_trimethoprim * Cc_trimethoprim
    d/dt(depot_cimetidine) <- -ka_cimetidine * depot_cimetidine
    d/dt(central_cimetidine) <- ka_cimetidine * depot_cimetidine - cl_cimetidine * Cc_cimetidine
    d/dt(central_dx619) <- -cl_dx619 * Cc_dx619
    d/dt(depot_cobicistat) <- -ka_cobicistat * depot_cobicistat
    d/dt(central_cobicistat) <- ka_cobicistat * depot_cobicistat - cl_cobicistat * Cc_cobicistat
    d/dt(depot_dolutegravir) <- -ka_dolutegravir * depot_dolutegravir
    d/dt(central_dolutegravir) <- ka_dolutegravir * depot_dolutegravir -
      (cl_dolutegravir + q_dolutegravir) * Cc_dolutegravir +
      q_dolutegravir * peripheral1_dolutegravir / vp_dolutegravir
    d/dt(peripheral1_dolutegravir) <- q_dolutegravir * Cc_dolutegravir -
      q_dolutegravir * peripheral1_dolutegravir / vp_dolutegravir
    d/dt(depot_indomethacin) <- -ka_indomethacin * depot_indomethacin
    d/dt(central_indomethacin) <- ka_indomethacin * depot_indomethacin -
      (cl_indomethacin + q_indomethacin) * Cc_indomethacin +
      q_indomethacin * peripheral1_indomethacin / vp_indomethacin
    d/dt(peripheral1_indomethacin) <- q_indomethacin * Cc_indomethacin -
      q_indomethacin * peripheral1_indomethacin / vp_indomethacin
    d/dt(depot_pyrimethamine) <- -ka_pyrimethamine * depot_pyrimethamine
    d/dt(central_pyrimethamine) <- ka_pyrimethamine * depot_pyrimethamine -
      cl_pyrimethamine * Cc_pyrimethamine
    d/dt(depot_famotidine_lowdose) <- -ka_famotidine_lowdose * depot_famotidine_lowdose
    d/dt(central_famotidine_lowdose) <- ka_famotidine_lowdose * depot_famotidine_lowdose -
      cl_famotidine_lowdose / vc_famotidine_lowdose * central_famotidine_lowdose
    d/dt(depot_famotidine_highdose) <- -ka_famotidine_highdose * depot_famotidine_highdose
    d/dt(central_famotidine_highdose) <- ka_famotidine_highdose * depot_famotidine_highdose -
      cl_famotidine_highdose / vc_famotidine_highdose * central_famotidine_highdose
    d/dt(depot_ranolazine) <- -ka_ranolazine * depot_ranolazine
    d/dt(central_ranolazine) <- ka_ranolazine * depot_ranolazine -
      cl_ranolazine * Cc_ranolazine - mm_ranolazine
    d/dt(depot_rilpivirine) <- -ka_rilpivirine * depot_rilpivirine
    d/dt(central_rilpivirine) <- ka_rilpivirine * depot_rilpivirine -
      (cl_rilpivirine + q_rilpivirine) * Cc_rilpivirine +
      q_rilpivirine * peripheral1_rilpivirine / vp_rilpivirine
    d/dt(peripheral1_rilpivirine) <- q_rilpivirine * Cc_rilpivirine -
      q_rilpivirine * peripheral1_rilpivirine / vp_rilpivirine
    d/dt(depot_ranitidine) <- -ka_ranitidine * depot_ranitidine
    d/dt(central_ranitidine) <- ka_ranitidine * depot_ranitidine - cl_ranitidine * Cc_ranitidine

    # Start the creatinine system at its steady state
    central_creatinine(0) <- css_creatinine * vc_creatinine
    pt_blood(0) <- ss_xb * css_creatinine * v_ptbi
    pt_cell(0) <- ss_xt * css_creatinine * v_ptc
    pt_filtrate(0) <- ss_xf * css_creatinine * v_ptfilt

    # --- Outputs ---
    Cc_creatinine <- c_cent
    scr <- Cc_creatinine / 10
    scr_baseline <- css_creatinine / 10
    pct_change_scr <- 100 * (Cc_creatinine - css_creatinine) / css_creatinine
    clr_creatinine <- j_out_pt * (1 - f_reab_dt) / c_cent
    kpuu_ptc <- c_cell / c_cent
  })
}
