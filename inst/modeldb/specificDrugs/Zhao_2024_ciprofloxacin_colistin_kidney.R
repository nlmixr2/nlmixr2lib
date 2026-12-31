Zhao_2024_ciprofloxacin_colistin_kidney <- function() {
  description <- "Semi-mechanistic PK/PD (QSP) model predicting Escherichia coli killing in the kidney interstitium (pyelonephritis) by intravenous ciprofloxacin and colistimethate sodium, alone and in combination. The in vitro time-kill PD model of Zhao 2024 (five pre-existing subpopulations on the 2x2 ciprofloxacin/colistin susceptible-resistant grid plus a pre-existing resting subpopulation, additive killing with EC50-shifting interaction factors) is driven by UNBOUND KIDNEY INTERSTITIAL concentrations, predicted by appending a lumped kidney tissue-plus-tubule compartment per species to two published critically-ill population PK models: a two-compartment model for ciprofloxacin (Khachman 2011) and the CMS1/CMS2 prodrug plus formed-colistin model of Kristoffersson 2020. Kidney concentrations are predicted about 10-fold (ciprofloxacin) and 150-fold (colistin) higher than plasma, so effective killing is reached at much lower doses and much higher MICs than for a bloodstream infection. Colistin EC50 is rescaled to the simulated strain MIC. Sibling models: Zhao_2024_ciprofloxacin_colistin_invitro (the underlying time-kill fit) and Zhao_2024_ciprofloxacin_colistin_plasma (the same model driven by unbound plasma concentrations)."
  reference <- paste(
    "Zhao C, Kristoffersson AN, Khan DD, Lagerback P, Lustig U, Cao S,",
    "Annerstedt C, Cars O, Andersson DI, Hughes D, Nielsen EI, Friberg LE.",
    "Quantifying combined effects of colistin and ciprofloxacin against",
    "Escherichia coli in an in silico pharmacokinetic-pharmacodynamic model.",
    "Sci Rep. 2024;14(1):11706. doi:10.1038/s41598-024-61518-0.",
    "Pharmacodynamic structure and estimates: main text Eqs 1-18 and Table 1.",
    "Population PK parameters and the plasma-driven implementation: the",
    "authors' deposited mrgsolve model, Supplementary zip,",
    "Supplementary/PKPD_CIPCST_run422b.cpp, with the strain-specific parameter",
    "sets and dosing regimens in",
    "Supplementary/MrgSolve_CIPCST_PKPD_clean_0326.Rmd. Upstream population PK",
    "sources cited by that file: Khachman D et al, J Antimicrob Chemother",
    "2011;66:1798-1809 (ciprofloxacin) and Kristoffersson AN et al, Clin",
    "Microbiol Infect 2020;26:1644-1650 (colistimethate/colistin). Kidney",
    "interstitial concentrations follow Supplementary Methods Eqs. S1-S7.",
    "Reproduces main text Fig. 3 (kidney panels) and Fig. 5.",
    sep = " "
  )
  vignette <- "Zhao_2024_ciprofloxacin_colistin"
  units <- list(time = "h", dosing = "mg (ciprofloxacin) or mol (colistimethate)", concentration = "mg/L")
  dosing <- c("cipCentral", "cms1Central")

  # Bacterial subpopulation indices follow Fig. 1 of the paper (see the sibling
  # in vitro model). cipCentral/cipPeripheral/cipKidney carry ciprofloxacin;
  # cms1Central/cms1Peripheral/cms2Central/cms2Peripheral/cstCentral carry the
  # two colistimethate species and the formed colistin; cmsKidney/cstKidney are
  # the lumped kidney tissue-plus-tubule compartments of Supplementary Eqs S4-S5
  # (cmsKidney and cstKidney are the states that drive the drug effect in this
  # model; cstKidney is divided by the kidney interstitial volume fraction).
  paper_specific_compartments <- c(
    "cipCentral",
    "cipPeripheral",
    "cipKidney",
    "cms1Central",
    "cms1Peripheral",
    "cms2Central",
    "cms2Peripheral",
    "cstCentral",
    "cmsKidney",
    "cstKidney",
    "bact_s1",
    "bact_r1",
    "bact_nc1",
    "bact_s2",
    "bact_r2",
    "bact_nc2",
    "bact_s3",
    "bact_r3",
    "bact_nc3",
    "bact_s4",
    "bact_r4",
    "bact_nc4",
    "bact_pr"
  )
  paper_specific_parameters <- c(
    "co_exp",
    "crcl_exp",
    "ratio_secretion_filtration_ciprofloxacin",
    "si_crcl",
    "q1cms",
    "q2cms",
    "scrcl",
    "conv_col",
    "ivf_kid",
    "co_scale",
    "ratio_ep",
    "fmut_cip",
    "fmut_prc47",
    "ksnc_max",
    "ksnc50",
    "k_noncolony_susceptible",
    "t_noncolony_transfer_end",
    "fmut_cst",
    "int_cstc47",
    "int_cst347",
    "int_cip"
  )

  # Ciprofloxacin states are in mg and the colistimethate/colistin states in
  # mol, matching the units the two upstream population PK models were built
  # in; colistin is converted to mg/L with 1163 g/mol where it drives effect.
  # The bacterial states carry specimen "not applicable": they live at the
  # site of infection, which the controlled specimen vocabulary does not name.
  compartmentData <- list(
    cipCentral = list(analyte = "ciprofloxacin", units = "mg", specimen = "plasma", verified = TRUE),
    cipPeripheral = list(analyte = "ciprofloxacin", units = "mg", specimen = "tissue", verified = TRUE),
    cipKidney = list(analyte = "ciprofloxacin", units = "mg", specimen = "tissue", verified = TRUE),
    cms1Central = list(
      analyte = "colistimethate sodium, species CMS1",
      units = "mol",
      specimen = "plasma",
      verified = TRUE
    ),
    cms1Peripheral = list(
      analyte = "colistimethate sodium, species CMS1",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    cms2Central = list(
      analyte = "colistimethate sodium, species CMS2",
      units = "mol",
      specimen = "plasma",
      verified = TRUE
    ),
    cms2Peripheral = list(
      analyte = "colistimethate sodium, species CMS2",
      units = "mol",
      specimen = "tissue",
      verified = TRUE
    ),
    cstCentral = list(
      analyte = "colistin formed from colistimethate",
      units = "mol",
      specimen = "plasma",
      verified = TRUE
    ),
    cmsKidney = list(analyte = "colistimethate sodium", units = "mol", specimen = "tissue", verified = TRUE),
    cstKidney = list(analyte = "colistin", units = "mol", specimen = "tissue", verified = TRUE),
    bact_s1 = list(
      analyte = "Escherichia coli, ciprofloxacin-susceptible and colistin-susceptible subpopulation, growing (S) state",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_r1 = list(
      analyte = "Escherichia coli, ciprofloxacin-susceptible and colistin-susceptible subpopulation, resting (R) state",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_nc1 = list(
      analyte = "Escherichia coli, ciprofloxacin-susceptible and colistin-susceptible subpopulation, non-colony-forming (Nc) state",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_s2 = list(
      analyte = "Escherichia coli, ciprofloxacin-susceptible and colistin-resistant subpopulation, growing (S) state",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_r2 = list(
      analyte = "Escherichia coli, ciprofloxacin-susceptible and colistin-resistant subpopulation, resting (R) state",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_nc2 = list(
      analyte = "Escherichia coli, ciprofloxacin-susceptible and colistin-resistant subpopulation, non-colony-forming (Nc) state",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_s3 = list(
      analyte = "Escherichia coli, ciprofloxacin-resistant and colistin-susceptible subpopulation, growing (S) state",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_r3 = list(
      analyte = "Escherichia coli, ciprofloxacin-resistant and colistin-susceptible subpopulation, resting (R) state",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_nc3 = list(
      analyte = "Escherichia coli, ciprofloxacin-resistant and colistin-susceptible subpopulation, non-colony-forming (Nc) state",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_s4 = list(
      analyte = "Escherichia coli, ciprofloxacin-resistant and colistin-resistant subpopulation, growing (S) state",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_r4 = list(
      analyte = "Escherichia coli, ciprofloxacin-resistant and colistin-resistant subpopulation, resting (R) state",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_nc4 = list(
      analyte = "Escherichia coli, ciprofloxacin-resistant and colistin-resistant subpopulation, non-colony-forming (Nc) state",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_pr = list(
      analyte = "Escherichia coli, pre-existing resting (persister) subpopulation, present only in strain C47",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    BACT = list(
      description = "Bacterial strain indicator selecting the strain-specific colistin PD parameter set, the strain's colistin MIC used to rescale EC50, and the fraction of pre-existing resting bacteria in the inoculum.",
      units = "(categorical)",
      type = "categorical",
      source_name = "STRAIN",
      notes = paste(
        "Levels follow the FSTRAIN coding of the authors' NONMEM dataset, reduced to the three groups that the simulation chapter of MrgSolve_CIPCST_PKPD_clean_0326.Rmd steps through (STRAIN = 'C47', 'WT', 'LM'):",
        "47 = C47, the clinical urinary isolate; the only group carrying a pre-existing resting subpopulation, and the only one for which the combination beats ciprofloxacin monotherapy at every dose because colistin also kills those bacteria.",
        "347 = LM347, the MG1655 wild type; the one group whose colistin potency is REDUCED in combination (I_CST = 1.19 > 1).",
        "421 = the LM378/LM421 laboratory-mutant group, which shares one colistin PD parameter set (Table 1 column 'LM378, LM421'). Level 378 is accepted as a synonym of 421.",
        "There is no reference level: each level selects its own parameter set rather than contributing a contrast against a baseline.",
        "The simulations deliberately use MICs far above those of the source strains (Table 1 was fitted at MIC_CIP 0.023-1 mg/L); set micCip and micCst to the extrapolated values and BACT only to pick the PD parameter set. Because kidney concentrations are far higher than plasma, the kidney scenarios use MIC_CIP 8-64 mg/L rather than the 1-8 mg/L of the plasma scenarios."
      )
    ),
    WT = list(
      description = "Total body weight, used for the cardiac-output and kidney-volume allometry that sets renal blood flow and kidney volume.",
      units = "kg",
      type = "continuous",
      source_name = "WT",
      notes = "Fixed to 80 kg for every simulated patient (Supplementary Methods: 'a male with a body weight of 80 kg'). At 80 kg the allometric expressions reproduce the Q_kidney = 73 L/h and V_kidney = 0.34 L quoted in the Supplementary Methods."
    ),
    CRCL = list(
      description = "Creatinine clearance, driving ciprofloxacin total clearance, colistimethate renal clearance and colistin clearance.",
      units = "mL/min",
      type = "continuous",
      source_name = "CLCR",
      notes = "RAW creatinine clearance in mL/min, NOT normalised to 1.73 m^2 body surface area, matching the parameterisation of both upstream population PK models (precedent for the un-normalised form under this canonical: Delattre_2010_amikacin.R). Fixed to 90 mL/min in every simulation; the authors note in the Discussion that using a single CrCL value makes the simulated variability narrower than a real patient population with a wide CrCL range."
    )
  )

  population <- list(
    species = "human (simulated)",
    n_subjects = 1000L,
    n_studies = 0L,
    disease_state = "Simulated critically ill adults with Escherichia coli pyelonephritis. Because most E. coli infections are extracellular, the free drug concentration in the interstitial fluid of the kidney is taken to represent the target space. The bacterial strains are deliberately extrapolated beyond those used to fit the PD model: MIC_CIP 8-64 mg/L (bacteria up to MIC_CIP 8 mg/L are already cleared in the kidney by ciprofloxacin 400 mg q8h alone) and MIC_CST 2 or 4 mg/L, 2 mg/L being the EUCAST epidemiological cut-off for resistance.",
    model_system = "Monte Carlo simulation of 1000 virtual patients over 32 h in mrgsolve, linking two published critically-ill population PK models, extended with a whole-body-PBPK-derived kidney compartment per species, to the in vitro time-kill PD model. Reported inter-individual and inter-occasion variability of the PK models were included; all patients share WT 80 kg and CrCL 90 mL/min. Kidney tissue and tubular compartments were lumped and assumed to be at the same concentration, because of limited human information on the substructures.",
    initial_inoculum = "10^6 CFU/mL at the time of the first dose",
    dose_range = "Ciprofloxacin 400 mg as a 1 h intravenous infusion q8h in every scenario. Colistimethate sodium 0.5 + 0.25, 0.2 + 0.1 or 0.1 + 0.05 MU (loading + maintenance) as a 0.5 h intravenous infusion q12h, alone or combined with ciprofloxacin. Doses above 0.5 + 0.25 MU already produce the maximum killing rate as monotherapy in the kidney, so only lower doses are informative.",
    notes = paste(
      "1 MU of colistimethate sodium corresponds to 45.9 micromol; doses are therefore given in mol into cms1Central, while ciprofloxacin is dosed in mg into cipCentral (Supplementary Methods, last paragraph).",
      "The colistin plasma concentration driving the effect is the unbound formed-colistin concentration, converted from mol/L to mg/L with 1163 g/mol and multiplied by the unbound fraction 0.34. Ciprofloxacin uses an unbound fraction of 0.65.",
      "Ciprofloxacin population PK (two-compartment, CrCL on clearance) is from Khachman 2011; colistimethate/colistin population PK (two prodrug species CMS1 and CMS2 each with a peripheral compartment, feeding a single formed-colistin compartment) is from Kristoffersson 2020. Neither was re-estimated here.",
      "The delay in formation of colistin from colistimethate is what produces the transient rise in bacterial load at the start of colistin monotherapy that the paper describes.",
      "The unbound kidney colistin concentration is additionally divided by the kidney interstitial volume fraction (0.196) because colistin distributes mainly extracellularly; no such correction is applied to ciprofloxacin, which also accumulates intracellularly (Supplementary Methods).",
      "Simulated colistin EC50 is rescaled from the fitted value by the ratio of the simulated to the source-strain MIC (Eq. 18, with the power fixed to 1). The authors' deposited code does NOT apply that rescaling to the pre-existing-resting-subpopulation EC50; this file reproduces that behaviour and flags it in the vignette Errata.",
      "Sibling models: Zhao_2024_ciprofloxacin_colistin_invitro (the underlying time-kill fit) and Zhao_2024_ciprofloxacin_colistin_plasma (identical apart from the two concentrations that drive the drug effect)."
    )
  )

  ini({
    # ---- Simulation design inputs ---------------------------------------
    # Exposed as fixed ini() entries so a scenario can be set with
    # rxSolve(params = c(...)). Defaults reproduce the C47 panel of Fig. 4 at
    # the lowest simulated ciprofloxacin MIC.
    inoculum   <- fixed(1e6); label("Bacterial density at the time of the first dose (CFU/mL)")                 # Fig. 5 caption: "Antibiotics were administered at a bacterial concentration of 6 log10 CFU/mL"
    mic_cip <- fixed(8);   label("Ciprofloxacin MIC of the simulated strain (mg/L)")                          # Predictions of clinical drug effect: strains with MIC_CIP 8-64 mg/L were simulated in kidney
    mic_cst <- fixed(2);   label("Colistin MIC of the simulated strain (mg/L)")                               # Predictions of clinical drug effect: MIC_CST 2 or 4 mg/L, 2 mg/L being the EUCAST epidemiological cut-off

    # ---- Ciprofloxacin population PK (Khachman 2011) --------------------
    vc_cip     <- fixed(38);    label("Ciprofloxacin central volume (L)")                                     # PKPD_CIPCST_run422b.cpp $PARAM TVVcCIP : 38 : (L) cipro V1 Khachman D et al (2011)
    vp_cip     <- fixed(73);    label("Ciprofloxacin peripheral volume (L)")                                  # PKPD_CIPCST_run422b.cpp $PARAM TVVpCIP : 73 : (L) cipro Vp Khachman D et al (2011)
    q_cip      <- fixed(60);    label("Ciprofloxacin intercompartmental clearance (L/h)")                     # PKPD_CIPCST_run422b.cpp $PARAM TVQCIP : 60 : (L/h) cipro Q Khachman D et al (2011)
    cl_cip     <- fixed(18);    label("Ciprofloxacin total clearance at the reference creatinine clearance (L/h)") # PKPD_CIPCST_run422b.cpp $PARAM TVCLCIP : 18 : (L/h) cipro CLtot Khachman D et al (2011)
    crcl_ref   <- fixed(91.7);  label("Reference creatinine clearance for ciprofloxacin clearance (mL/min)")  # PKPD_CIPCST_run422b.cpp $MAIN: CLCIP = TVCLCIP*pow((CLCR/91.7),0.42)*...
    crcl_exp   <- fixed(0.42);  label("Exponent of creatinine clearance on ciprofloxacin clearance (unitless)")          # PKPD_CIPCST_run422b.cpp $MAIN: CLCIP = TVCLCIP*pow((CLCR/91.7),0.42)*...
    fu_cip     <- fixed(0.65);  label("Ciprofloxacin unbound fraction in plasma (fraction)")                             # Predictions of clinical drug effect: "Adopted unbound fraction in plasma was 0.65 for CIP"; Supplementary Methods ref 3 (Sadiq 2017)
    ratio_secretion_filtration_ciprofloxacin      <- fixed(0.674); label("Ciprofloxacin tubular secretion factor (unitless)")                               # Supplementary Methods Eq. S2: R_SEC set to 0.674
    kp_kidney_cip  <- fixed(8.09);  label("Ciprofloxacin kidney-to-plasma distribution coefficient (unitless)")              # Supplementary Methods: "Kp_CIPkidney ... was set to the reported value of 8.09"

    # ---- Colistimethate / colistin population PK (Kristoffersson 2020) --
    vc_cms    <- fixed(1.52);     label("Central volume of CMS1 and CMS2 (L)")                                 # PKPD_CIPCST_run422b.cpp $PARAM Vc : 1.52 : Kristoffersson et al. CMI 2020
    vp_cms    <- fixed(13.0);     label("Peripheral volume of CMS1 and CMS2 (L)")                              # PKPD_CIPCST_run422b.cpp $PARAM Vp : 13.0 : Kristoffersson et al. CMI 2020
    v_col     <- fixed(81.2);     label("Volume of distribution of formed colistin (L)")                       # PKPD_CIPCST_run422b.cpp $PARAM Vcol : 81.2 : Kristoffersson et al. CMI 2020
    cl_nonrenal_cms  <- fixed(5.49);     label("Non-renal clearance of CMS1 and CMS2, i.e. conversion to colistin (L/h)") # PKPD_CIPCST_run422b.cpp $PARAM CLnrcms : 5.49; Supplementary Methods: CL_NR,CMS = 5.49 L/h
    cl_nonrenal_col    <- fixed(3.03);     label("Non-renal clearance of formed colistin (L/h)")                        # PKPD_CIPCST_run422b.cpp $PARAM CLcol : 3.03; Supplementary Methods: CL_NR,CST = 3.03 L/h
    si_crcl   <- fixed(0.338);    label("Proportionality factor for renal clearance of CMS1 and CMS2 (unitless)")         # PKPD_CIPCST_run422b.cpp $PARAM SIcrcl : 0.338 : Kristoffersson et al. CMI 2020
    q1cms    <- fixed(604);      label("Intercompartmental clearance of CMS1 (L/h)")                          # PKPD_CIPCST_run422b.cpp $PARAM Q1 : 604 : Kristoffersson et al. CMI 2020
    q2cms    <- fixed(7.29);     label("Intercompartmental clearance of CMS2 (L/h)")                          # PKPD_CIPCST_run422b.cpp $PARAM Q2 : 7.29 : Kristoffersson et al. CMI 2020
    scrcl    <- fixed(0.182);    label("Slope of creatinine clearance on formed-colistin clearance (1/(L/h))")          # PKPD_CIPCST_run422b.cpp $PARAM SCrCL : 0.182, used as CLcol*(1 + SCrCL*(CLCR-80)*60/1000)
    kp_kidney_cms <- fixed(12.9);     label("CMS kidney-to-plasma distribution coefficient (unitless)")                       # Supplementary Methods: "Kp_CMSkidney and Kp_CSTkidney ... the adopted values were 12.9 and 20.8"
    kp_kidney_cst <- fixed(20.8);     label("Colistin kidney-to-plasma distribution coefficient (unitless)")                  # Supplementary Methods: "Kp_CMSkidney and Kp_CSTkidney ... the adopted values were 12.9 and 20.8"
    fu_cst  <- fixed(0.34);     label("Colistin unbound fraction in plasma (fraction)")                                 # Predictions of clinical drug effect: "0.34 for CST"; Supplementary Methods: f_u,p equal to 0.34
    conv_col  <- fixed(1163000);  label("Conversion factor from mol/L to mg/L for colistin (mg/mol)")      # Supplementary Methods: "using the conversion factor of 1 mol/L equivalent to 1163 g/L"
    ivf_kid   <- fixed(0.196);    label("Interstitial volume fraction of the kidney (fraction)")                          # Supplementary Methods: "dividing interstitial volume fraction (IVf = 0.196 for kidney)"

    # ---- Physiology (Supplementary Methods) ------------------------------
    co_scale   <- fixed(15);       label("Cardiac-output allometric coefficient; L/h per kg^exponent (not stated)")        # PKPD_CIPCST_run422b.cpp $MAIN: CO = 15*pow(WT, 0.74)
    co_exp     <- fixed(0.74);     label("Cardiac-output allometric exponent (unitless)")                                 # PKPD_CIPCST_run422b.cpp $MAIN: CO = 15*pow(WT, 0.74)
    frac_qkid  <- fixed(0.19);     label("Fraction of cardiac output perfusing the kidney (fraction)")                    # PKPD_CIPCST_run422b.cpp $MAIN: QKID = CO*0.19. At WT 80 kg this gives 73 L/h, the Q_kidney of the Supplementary Methods
    fvol_kidney <- fixed(0.004247); label("Kidney volume per kg body weight (L/kg)")                            # PKPD_CIPCST_run422b.cpp $MAIN: VKID = 0.004247*WT. At WT 80 kg this gives 0.34 L, the V_kidney of the Supplementary Methods
    ratio_ep   <- fixed(0.5);      label("Ratio of albumin in interstitial fluid to plasma (unitless)")                   # Supplementary Methods Eq. S3: "E/P ... was set to 0.5 as reported for rat kidney"

    # ---- Bacterial growth model (Table 1) --------------------------------
    kgrow_susceptible  <- fixed(1.69);  label("Growth rate constant of the ciprofloxacin-susceptible subpopulations 1 and 2 (1/h)") # Table 1: k_g1,2 = 1.69 FIX
    kgrow_resistant  <- fixed(0.316); label("Growth rate constant of the ciprofloxacin-resistant subpopulations 3 and 4 (1/h)")   # Table 1: k_g3,4 = 0.316 FIX
    kdeath_bacteria   <- fixed(0.179); label("Natural death rate constant (1/h)")                                                   # Table 1: k_d = 0.179 FIX
    lbmax <- fixed(log(1.56e9)); label("Log of the maximum bacterial density in the system (CFU/mL)")             # Table 1: Bmax = 1.56e9 CFU/mL (11% RSE); PKPD_CIPCST_run422b.cpp $PARAM Bmax : 1.56*10^(9). Carried on the log scale per the library naming convention and back-transformed in model()

    # ---- Ciprofloxacin PD (Table 1; fixed to Khan 2015) ------------------
    emax_cip    <- fixed(6.75);    label("Emax of ciprofloxacin on k_CIP,1,2 and k_CIP,3,4 (1/h)")            # Table 1: E_maxCIP = 6.75 FIX
    ec50_cip_slp <- fixed(1.38);    label("Multiplier of the ciprofloxacin EC50-MIC power relation (mg/L)")     # Table 1: EC50_CIP,1,2 = 1.38 x MIC^0.996 FIX; cpp: EC50CI = 1.38*pow(CIPMIC,0.996)
    ec50_cip_pwr <- fixed(0.996);   label("Exponent of the ciprofloxacin EC50-MIC power relation (unitless)")              # Table 1: EC50_CIP,1,2 = 1.38 x MIC^0.996 FIX
    ec50_cip_r   <- fixed(1.53);    label("EC50 of ciprofloxacin on the ciprofloxacin-resistant subpopulations 3 and 4 (mg/L)") # Table 1: EC50_CIP,3,4 = 1.53 FIX
    hill_cip    <- fixed(1.60);    label("Hill factor of ciprofloxacin (unitless)")                                       # Table 1: gamma_CIP = 1.60 FIX
    fmut_cip    <- fixed(1.23e-6); label("Fraction of ciprofloxacin-resistant bacteria in the inoculum (fraction)")       # Table 1: f_MUTCIP = 1.23 per 10^6 FIX
    fmut_prc47  <- fixed(3.91e-3); label("Fraction of pre-existing resting bacteria in the inoculum, strain C47 (fraction)") # Table 1: f_MUTP = 3910 per 10^6 FIX for C47, 0 otherwise; cpp MUTR : 3910*10^(-6)
    ksnc_max    <- fixed(4.69);    label("Emax of the S-to-Nc transfer rate constant (1/h)")                   # Table 1: k_SNc,max = 4.69 FIX
    ksnc50     <- fixed(0.183);   label("EC50 of the S-to-Nc transfer rate constant; tr50 (unitless)")                  # Table 1: t_r50 = 0.183 FIX
    hill_snc    <- fixed(20);      label("Hill factor of the S-to-Nc transfer rate constant (unitless)")                  # Table 1: gamma_SNc = 20 FIX
    k_noncolony_susceptible       <- fixed(0.449);   label("Scaling factor of the Nc-to-S transfer rate constant (1/h)")         # Table 1: k_NcS = 0.449 FIX
    t_noncolony_transfer_end        <- fixed(3.2);     label("Time after which transfer from S to Nc is switched off (h)")         # Table 1: t_Nc = 3.2 FIX; cpp $MAIN: if (self.time<=3.2) FLAG = 1

    # ---- Colistin PD (Table 1) -------------------------------------------
    emax_cst_s      <- fixed(50);     label("Emax of colistin on the colistin-susceptible subpopulations 1 and 3 (1/h)")  # Table 1: E_maxCST,1,3 = 50 FIX
    emax_cstrc47   <- fixed(1.44);   label("Emax of colistin on subpopulations 2 and 4, strain C47 (1/h)")               # Table 1: E_maxCST,2,4 = 1.44 for C47; driver Rmd: emaxcst2 = 1.44 for STRAIN 'C47'
    emax_cst_r_lab   <- fixed(2.44);   label("Emax of colistin on subpopulations 2 and 4, laboratory strains (1/h)")       # Table 1: E_maxCST,2,4 = 2.44; driver Rmd: emaxcst2 = 2.44 for STRAIN 'WT' and 'LM'
    ec50_cst       <- fixed(0.110);  label("EC50 of colistin at the source-strain MIC, before MIC rescaling (mg/L)")     # Table 1: EC50_CST = 0.110; driver Rmd passes EC50 = 0.11*factor with factor = MIC_sim/MIC_mod
    emax_cstpr     <- fixed(2.44);   label("Emax of colistin on the pre-existing resting subpopulation, strain C47 (1/h)") # Table 1: E_maxCST,PR = 2.44; driver Rmd: emaxcst3 = 2.44 for STRAIN 'C47', 0 otherwise
    ec50_cstpr     <- fixed(0.2504); label("EC50 of colistin on the pre-existing resting subpopulation; NOT MIC-rescaled (mg/L)") # cpp $PARAM EC50CST3 : 0.110*(1+1.28) = 0.2504, equal to Table 1 EC50_CST,PR = 0.251. The driver Rmd never overrides EC50CST3, so unlike ec50Cst it is not rescaled to the simulated MIC; see the vignette Errata
    hill_cstsc47   <- fixed(5.26);   label("Hill factor of colistin on subpopulations 1 and 3, strain C47 (unitless)")              # Table 1: gamma_CST,1,3 = 5.26 for C47; driver Rmd: gamd = 5.26
    hill_csts347   <- fixed(3.55);   label("Hill factor of colistin on subpopulations 1 and 3, strain LM347 (unitless)")            # Table 1: gamma_CST,1,3 = 3.55 for LM347; driver Rmd: gamd = 3.55 for STRAIN 'WT'
    hill_cst_s_lm    <- fixed(20);     label("Hill factor of colistin on subpopulations 1 and 3, strains LM378/LM421 (unitless)")     # Table 1: gamma_CST,1,3 = 20 FIX; driver Rmd: gamd = 20 for STRAIN 'LM'
    hill_cst_r_lab   <- fixed(0.270);  label("Hill factor of colistin on subpopulations 2 and 4, laboratory strains (unitless)")      # Table 1: gamma_CST,2,4 = 0.270; driver Rmd: gamd2 = 0.27 for STRAIN 'WT' and 'LM'
    fmut_cst       <- fixed(3.80e-6); label("Fraction of colistin-resistant bacteria in the inoculum (fraction)")                   # Table 1: f_MUTCST = 3.80 per 10^6; cpp MUTC : 3.8*10^(-6)
    mic_cstc47     <- fixed(0.75);   label("Colistin MIC of the source strain C47, the denominator of the EC50 rescaling (mg/L)") # Methods: MIC_CST 0.75 mg/L for C47; driver Rmd: CSTMIC = 0.75 with CSTMICfactor = 2/CSTMIC
    mic_cst_lab     <- fixed(0.5);    label("Colistin MIC of the source laboratory strains, the denominator of the EC50 rescaling (mg/L)") # Methods: MIC_CST 0.5 mg/L for LM347/LM378/LM421; driver Rmd: CSTMIC = 0.5

    # ---- Combination model (Table 1) -------------------------------------
    int_cstc47 <- fixed(0.541); label("Factor on the colistin EC50 in combination, strains C47/LM378/LM421 (unitless)") # Table 1: I_CST = 0.541; driver Rmd: ICST = 0.541 for STRAIN 'C47' and 'LM'
    int_cst347 <- fixed(1.19);  label("Factor on the colistin EC50 in combination, strain LM347 (unitless)")            # Table 1: I_CST = 1.19 for LM347; driver Rmd: ICST = 1.19 for STRAIN 'WT'
    int_cip    <- fixed(1.60);  label("Factor on the ciprofloxacin EC50 in combination, shared across strains (unitless)") # Table 1: I_CIP = 1.60

    # ---- PK variability (mrgsolve $OMEGA of the deposited model) ---------
    # A diagonal matrix; the labels below are the authors' own. mrgsolve draws
    # the entries labelled IOV* once per simulated subject, so they act as
    # additional inter-individual variability here; see the vignette Assumptions.
    etavc_cip   ~ 0.3342555 # PKPD_CIPCST_run422b.cpp $OMEGA label IIVVcCIP = 0.3342555
    etaq_cip    ~ 0.4176571 # PKPD_CIPCST_run422b.cpp $OMEGA label IIVQCIP = 0.4176571
    etacl_cip   ~ 0.2790508 # IIVCLCIP (0.1696584) + IOVCLCIP (0.1093924). The deposited model uses these only as the sum exp(IIVCLCIP + IOVCLCIP), so the two independent normals collapse exactly into one with the summed variance
    etacl_nonrenal_cms ~ 0.0843750 # IIVCLcms (0.0166767) + IOVCLcms (0.0676983). Likewise only ever used as the sum exp(IIVCLcms + IOVCLcms), in BOTH the non-renal and the renal CMS clearance, so the pairing between those two clearances is preserved
    etacl_nonrenal_col   ~ 0.0591144 # PKPD_CIPCST_run422b.cpp $OMEGA label IIVCLcol = 0.0591144 (SCALE = 1)
    etav_col    ~ 0.0541416 # PKPD_CIPCST_run422b.cpp $OMEGA label IOVfm = 0.0541416. NOT collapsed: the deposited model applies this same draw to the formed-colistin volume AND to the formed-colistin clearance, so it must stay a shared eta
    etavp_cms   ~ 0.0566257 # PKPD_CIPCST_run422b.cpp $OMEGA label IOVVp = 0.0566257

    # ---- Residual error ---------------------------------------------------
    addSd <- fixed(1.2983); label("Additive residual SD on the log10 bacterial count (log10 CFU/mL)") # run422b_clean.mod $ERROR: W = SQRT(SIGMA(1) + SIGMA(2)) = sqrt(1.66489 + 0.0205917). The deposited mrgsolve model simulates PREDCFU without residual error; the term is carried here so the model is usable for stochastic simulation
  })

  model({
    eps <- 1e-30
    bmax <- exp(lbmax)

    # ---- 1. Strain-specific parameter selection (BACT) ------------------
    if (BACT == 47) {
      emaxCstR <- emax_cstrc47
      hillCstS <- hill_cstsc47
      hillCstR <- hill_cstsc47
      hillCstPr <- hill_cstsc47
      emaxCstPrStrain <- emax_cstpr
      fmutPr <- fmut_prc47
      intCst <- int_cstc47
      micCstSrc <- mic_cstc47
    } else if (BACT == 347) {
      emaxCstR <- emax_cst_r_lab
      hillCstS <- hill_csts347
      hillCstR <- hill_cst_r_lab
      hillCstPr <- hill_csts347
      emaxCstPrStrain <- 0
      fmutPr <- 0
      intCst <- int_cst347
      micCstSrc <- mic_cst_lab
    } else {
      emaxCstR <- emax_cst_r_lab
      hillCstS <- hill_cst_s_lm
      hillCstR <- hill_cst_r_lab
      hillCstPr <- hill_cst_s_lm
      emaxCstPrStrain <- 0
      fmutPr <- 0
      intCst <- int_cstc47
      micCstSrc <- mic_cst_lab
    }

    # ---- 2. EC50 values for the simulated strain ------------------------
    # Eq. 18 with the power fixed to 1: EC50_sim = EC50_mod x MIC_sim/MIC_mod.
    ec50CstSim <- ec50_cst * mic_cst / micCstSrc
    ec50Cip <- ec50_cip_slp * mic_cip^ec50_cip_pwr

    # ---- 3. Individual PK parameters ------------------------------------
    vcCipI <- vc_cip * exp(etavc_cip)
    qCipI <- q_cip * exp(etaq_cip)
    clCipI <- cl_cip * (CRCL / crcl_ref)^crcl_exp * exp(etacl_cip)
    # Ciprofloxacin renal clearance (Supplementary Eq. S2).
    clrCip <- (CRCL * 60 / 1000) * fu_cip * (1 + ratio_secretion_filtration_ciprofloxacin)

    crclCms <- CRCL * 60 / 1000
    clNrCmsI <- cl_nonrenal_cms * exp(etacl_nonrenal_cms)
    clColI <- cl_nonrenal_col * (1 + (CRCL - 80) * 60 / 1000 * scrcl) * exp(etacl_nonrenal_col + etav_col)
    clrCmsI <- si_crcl * exp(etacl_nonrenal_cms) * crclCms
    vColI <- v_col * exp(etav_col)
    vpCmsI <- vp_cms * exp(etavp_cms)

    # Micro-rate constants, transcribed from $MAIN of the deposited model.
    # Note k1p2p uses the CENTRAL volume, as the authors wrote it.
    k1c1p <- q1cms / vc_cms
    k1p1c <- q1cms / vp_cms
    k1c2c <- clNrCmsI / vc_cms
    k1p2p <- clNrCmsI / vc_cms
    k2ccol <- clNrCmsI / vc_cms
    k2c2p <- q2cms / vc_cms
    k2p2c <- q2cms / vpCmsI
    kcol0 <- clColI / vColI
    k1c0 <- clrCmsI / vc_cms
    k2c0 <- clrCmsI / vc_cms

    # Population (non-individualised) clearances used by the kidney model.
    clrCst <- cl_nonrenal_col * scrcl * (CRCL - 80) * 60 / 1000
    clNrCst <- cl_nonrenal_col
    clrCms <- si_crcl * crclCms

    # ---- 4. Physiology --------------------------------------------------
    co <- co_scale * WT^co_exp
    qKid <- co * frac_qkid
    vKid <- fvol_kidney * WT

    # ---- 5. Concentrations ----------------------------------------------
    # Unbound fraction in interstitial fluid (Supplementary Eq. S3).
    fu_interstitial_cip <- 1 / (1 + ratio_ep * (1 - fu_cip) / fu_cip)
    fu_interstitial_cst <- 1 / (1 + ratio_ep * (1 - fu_cst) / fu_cst)

    cipPlasma <- cipCentral / vcCipI * fu_cip
    cipKidneyConc <- cipKidney / vKid * fu_interstitial_cip

    cmsPlasma <- cms1Central / vc_cms + cms2Central / vc_cms
    cstPlasmaMolar <- cstCentral / vColI
    cstPlasma <- cstPlasmaMolar * conv_col * fu_cst
    cstKidneyConc <- cstKidney / vKid * conv_col * fu_interstitial_cst / ivf_kid

    # ---- 6. Concentrations driving the antibacterial effect -------------
    # THIS BLOCK is the only difference from the sibling plasma model:
    # PKPD_CIPCST_run422b_kidney.cpp substitutes CIPCKID for CIPCplasma and
    # CPcolKID for CPcolumg, leaving every other line of the model untouched.
    cipConc <- cipKidneyConc
    cstConc <- cstKidneyConc

    # ---- 7. Interaction factors (Eq. 17) --------------------------------
    if (cstConc * cipConc > 0) {
      iCst <- intCst
      iCip <- int_cip
    } else {
      iCst <- 1
      iCip <- 1
    }

    # ---- 8. Drug killing (Eq. 12 and Eq. 16) ----------------------------
    if (cipConc > 0) {
      kCipS <- emax_cip * cipConc^hill_cip / ((ec50Cip * iCip)^hill_cip + cipConc^hill_cip)
      kCipR <- emax_cip * cipConc^hill_cip / (ec50_cip_r^hill_cip + cipConc^hill_cip)
      ksncS <- ksnc_max * (cipConc / ec50Cip)^hill_snc /
        ((cipConc / ec50Cip)^hill_snc + ksnc50^hill_snc)
      ksncR <- ksnc_max * (cipConc / ec50_cip_r)^hill_snc /
        ((cipConc / ec50_cip_r)^hill_snc + ksnc50^hill_snc)
      kncsS <- k_noncolony_susceptible * ec50Cip / cipConc
      kncsR <- k_noncolony_susceptible * ec50_cip_r / cipConc
    } else {
      kCipS <- 0
      kCipR <- 0
      ksncS <- 0
      ksncR <- 0
      kncsS <- 0
      kncsR <- 0
    }

    if (cstConc > 0) {
      kCstS <- emax_cst_s * cstConc^hillCstS / ((ec50CstSim * iCst)^hillCstS + cstConc^hillCstS)
      kCstR <- emaxCstR * cstConc^hillCstR / (ec50CstSim^hillCstR + cstConc^hillCstR)
      kCstPr <- emaxCstPrStrain * cstConc^hillCstPr /
        ((ec50_cstpr * iCst)^hillCstPr + cstConc^hillCstPr)
    } else {
      kCstS <- 0
      kCstR <- 0
      kCstPr <- 0
    }

    kTot1 <- kCipS + kCstS
    kTot2 <- kCipS + kCstR
    kTot3 <- kCipR + kCstS
    kTot4 <- kCipR + kCstR
    # The pre-existing resting subpopulation regains ciprofloxacin
    # susceptibility only when colistin is also present.
    if (cstConc * cipConc > 0) {
      kTotPr <- kCipS + kCstPr
    } else {
      kTotPr <- kCstPr
    }

    if (t <= t_noncolony_transfer_end) {
      flagNc <- 1
    } else {
      flagNc <- 0
    }

    # ---- 9. Density-dependent S-to-R transfer (Eqs. 9 and 10) -----------
    bact_total <- bact_s1 + bact_r1 + bact_nc1 +
      bact_s2 + bact_r2 + bact_nc2 +
      bact_s3 + bact_r3 + bact_nc3 +
      bact_s4 + bact_r4 + bact_nc4 + bact_pr
    ksrS <- bact_total / bmax * (kgrow_susceptible - kdeath_bacteria)
    ksrR <- bact_total / bmax * (kgrow_resistant - kdeath_bacteria)

    # ---- 10. Growth cut-off below one bacterium in 2 mL -----------------
    vol <- 2
    if (bact_s1 * vol < 0.5) {
      grow1 <- 0
    } else {
      grow1 <- 1
    }
    if (bact_s2 * vol < 0.5) {
      grow2 <- 0
    } else {
      grow2 <- 1
    }
    if (bact_s3 * vol < 0.5) {
      grow3 <- 0
    } else {
      grow3 <- 1
    }
    if (bact_s4 * vol < 0.5) {
      grow4 <- 0
    } else {
      grow4 <- 1
    }

    # ---- 11. Ciprofloxacin PK ODEs (Khachman 2011 plus Supplementary Eq. S1) ----
    d/dt(cipCentral) <- -clCipI / vcCipI * cipCentral -
      qCipI / vcCipI * cipCentral + qCipI / vp_cip * cipPeripheral
    d/dt(cipPeripheral) <- qCipI / vcCipI * cipCentral - qCipI / vp_cip * cipPeripheral
    d/dt(cipKidney) <- qKid * cipCentral / vcCipI -
      qKid * cipKidney / vKid / kp_kidney_cip - cipCentral / vcCipI * clrCip

    # ---- 12. Colistimethate and colistin PK ODEs -------------------------
    #         (Kristoffersson 2020 plus Supplementary Eqs. S4-S5)
    d/dt(cms1Central) <- k1p1c * cms1Peripheral - k1c1p * cms1Central -
      k1c2c * cms1Central - k1c0 * cms1Central
    d/dt(cms2Central) <- k2p2c * cms2Peripheral - k2c2p * cms2Central -
      k2ccol * cms2Central - k2c0 * cms2Central + k1c2c * cms1Central
    d/dt(cstCentral) <- k2ccol * cms2Central - kcol0 * cstCentral
    d/dt(cms1Peripheral) <- k1c1p * cms1Central - k1p1c * cms1Peripheral - k1p2p * cms1Peripheral
    d/dt(cms2Peripheral) <- k2c2p * cms2Central - k2p2c * cms2Peripheral + k1p2p * cms1Peripheral
    d/dt(cmsKidney) <- qKid * cmsPlasma - cmsKidney / kp_kidney_cms * cl_nonrenal_cms / WT -
      qKid * cmsKidney / vKid / kp_kidney_cms - cmsPlasma * clrCms
    d/dt(cstKidney) <- qKid * cstPlasmaMolar + cmsKidney / kp_kidney_cms * cl_nonrenal_cms / WT -
      qKid * cstKidney / vKid / kp_kidney_cst - cstKidney * clNrCst / WT / kp_kidney_cst -
      cstPlasmaMolar * clrCst

    # ---- 13. Bacterial ODEs (Eqs. 6-8 and 11) ---------------------------
    d/dt(bact_s1) <- grow1 * kgrow_susceptible * bact_s1 - (kdeath_bacteria + kTot1) * bact_s1 -
      ksrS * bact_s1 + kncsS * bact_nc1 - ksncS * bact_s1 * flagNc
    d/dt(bact_r1) <- -kdeath_bacteria * bact_r1 + ksrS * bact_s1
    d/dt(bact_nc1) <- ksncS * bact_s1 * flagNc - kncsS * bact_nc1 - (kdeath_bacteria + kTot1) * bact_nc1

    d/dt(bact_s2) <- grow2 * kgrow_susceptible * bact_s2 - (kdeath_bacteria + kTot2) * bact_s2 -
      ksrS * bact_s2 + kncsS * bact_nc2 - ksncS * bact_s2 * flagNc
    d/dt(bact_r2) <- -kdeath_bacteria * bact_r2 + ksrS * bact_s2
    d/dt(bact_nc2) <- ksncS * bact_s2 * flagNc - kncsS * bact_nc2 - (kdeath_bacteria + kTot2) * bact_nc2

    d/dt(bact_s3) <- grow3 * kgrow_resistant * bact_s3 - (kdeath_bacteria + kTot3) * bact_s3 -
      ksrR * bact_s3 + kncsR * bact_nc3 - ksncR * bact_s3 * flagNc
    d/dt(bact_r3) <- -kdeath_bacteria * bact_r3 + ksrR * bact_s3
    d/dt(bact_nc3) <- ksncR * bact_s3 * flagNc - kncsR * bact_nc3 - (kdeath_bacteria + kTot3) * bact_nc3

    d/dt(bact_s4) <- grow4 * kgrow_resistant * bact_s4 - (kdeath_bacteria + kTot4) * bact_s4 -
      ksrR * bact_s4 + kncsR * bact_nc4 - ksncR * bact_s4 * flagNc
    d/dt(bact_r4) <- -kdeath_bacteria * bact_r4 + ksrR * bact_s4
    d/dt(bact_nc4) <- ksncR * bact_s4 * flagNc - kncsR * bact_nc4 - (kdeath_bacteria + kTot4) * bact_nc4

    # The deposited mrgsolve model splits the pre-existing resting bacteria
    # across the 2x2 resistance grid as PR1-PR4. All four share one rate
    # equation and one killing rate, and only their sum is ever used, so they
    # are collapsed here into the single Persister compartment that the fitted
    # NONMEM model (run422b_clean.mod, A(15)) actually used. The two forms are
    # algebraically identical.
    d/dt(bact_pr) <- -(kdeath_bacteria + kTotPr) * bact_pr

    # ---- 14. Initial conditions (Eqs. 1-5) ------------------------------
    bact_s1(0) <- inoculum * (1 - fmut_cip) * (1 - fmut_cst) * (1 - fmutPr)
    bact_s2(0) <- inoculum * (1 - fmut_cip) * fmut_cst * (1 - fmutPr)
    bact_s3(0) <- inoculum * fmut_cip * (1 - fmut_cst) * (1 - fmutPr)
    bact_s4(0) <- inoculum * fmut_cip * fmut_cst * (1 - fmutPr)
    bact_pr(0) <- inoculum * fmutPr

    # ---- 15. Outputs ----------------------------------------------------
    # Nc bacteria are viable but do not form colonies and are excluded from the
    # plate count, exactly as in $ERROR of the fitted model.
    cfuObserved <- bact_s1 + bact_r1 + bact_s2 + bact_r2 +
      bact_s3 + bact_r3 + bact_s4 + bact_r4 + bact_pr
    log_cfu <- log10(max(cfuObserved, eps))
    log_cfu ~ add(addSd)
  })
}
