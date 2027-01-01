Lu_2015_RG7232_qsp <- function() {
  description <- paste(
    "QSP. Systems pharmacology model of the short half-life CETP inhibitor",
    "RG7232 in healthy men (Lu 2015): a two-compartment population PK model",
    "with first-order absorption and lag time (typical values) drives an",
    "Emax inhibition of the three CETP-mediated cholesteryl-ester transfers",
    "(HDL to VLDL, HDL to LDL, LDL to HDL) inside the Lu 2014 lipoprotein",
    "metabolism and kinetics (LMK) model (pre-beta1 ApoA-I, alpha-HDL",
    "ApoA-I, CE and particle number, VLDL-CE, LDL-CE), extended with a",
    "two-compartment ApoB model (VLDL, LDL) whose LDL clearance depends on",
    "the LDL-CE/ApoB composition ratio. kABCA1, rinVLDL and rApoBin are",
    "estimated per dose cohort (80, 180, 420 mg once daily), selected by",
    "DOSE_RG7232_MG, and each cohort starts at its own drug-free steady",
    "state. Deterministic: no IIV or residual error. Time in days.",
    sep = " "
  )
  reference <- paste(
    "Lu J, Hubner K, Nanjee MN, Brinton EA, Mazer NA (2015).",
    "Analysis of 'On/Off' Kinetics of a CETP Inhibitor Using a Mechanistic",
    "Model of Lipoprotein Metabolism and Kinetics.",
    "CPT Pharmacometrics Syst Pharmacol 4(8):465-473. doi:10.1002/psp4.27.",
    "Structure of the LMK sub-model and its physicochemical constants from",
    "the authors' SimBiology project (Supplementary File 1, LMK-CETPi-model)",
    "and MATLAB functions (Supplementary Files F_remodel.m, HDL_C.m,",
    "HDL_size.m); parameter values from Tables 1 and 2.",
    sep = " "
  )
  vignette <- "Lu_2015_RG7232_qsp"

  paper_specific_parameters <- c(
    "lgamma",
    "lr_in",
    "lk_kidney",
    "lk_dissoc",
    "lk_cetp_hv",
    "lk_cetp_hl",
    "lk_cetp_lh",
    "lk_vl",
    "lk_out_vldl",
    "lk_out_ldl",
    "lk_srb1",
    "lk_holo_c",
    "k_holo_l",
    "lslope_hdl_fusion",
    "lk_out_apob",
    "k_out_ldl_linear",
    "lk_out_apob_vldl",
    "ratio_ce_apob_ldl_ref",
    "lk_abca1_dose80mg",
    "lk_abca1_dose180mg",
    "lk_abca1_dose420mg",
    "lr_in_vldl_dose80mg",
    "lr_in_vldl_dose180mg",
    "lr_in_vldl_dose420mg",
    "lr_in_apob_dose80mg",
    "lr_in_apob_dose180mg",
    "lr_in_apob_dose420mg",
    "mw_apoa1",
    "mw_fc",
    "ratio_fc_apoa1_mw",
    "v_ce",
    "v_tg",
    "t_surf",
    "r_tg_ce",
    "area_fc",
    "area_pl",
    "area_aa",
    "f_apoa1_prot",
    "n_aa_apoa1",
    "n_apoa1_nascent",
    "d_holo_ref",
    "v_plasma",
    "f_ldl_ce",
    "bl_apoa1_prebeta_dose80mg",
    "bl_apoa1_hdl_dose80mg",
    "bl_ce_hdl_dose80mg",
    "bl_n_hdl_dose80mg",
    "bl_ce_ldl_dose80mg",
    "bl_apob_ldl_dose80mg",
    "bl_apoa1_prebeta_dose180mg",
    "bl_apoa1_hdl_dose180mg",
    "bl_ce_hdl_dose180mg",
    "bl_n_hdl_dose180mg",
    "bl_ce_ldl_dose180mg",
    "bl_apob_ldl_dose180mg",
    "bl_apoa1_prebeta_dose420mg",
    "bl_apoa1_hdl_dose420mg",
    "bl_ce_hdl_dose420mg",
    "bl_n_hdl_dose420mg",
    "bl_ce_ldl_dose420mg",
    "bl_apob_ldl_dose420mg"
  )

  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "ng/mL (RG7232 Cc); mg/dL (lipoprotein states and outputs)"
  )

  compartmentData <- list(
    depot = list(analyte = "RG7232", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "RG7232", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "RG7232", units = "mg", specimen = "plasma", verified = TRUE),
    apoa1_prebeta = list(
      analyte = "lipid-poor (pre-beta1) ApoA-I",
      units = "mg/dL",
      specimen = "plasma",
      verified = TRUE
    ),
    apoa1_hdl = list(
      analyte = "ApoA-I on alpha-HDL particles",
      units = "mg/dL",
      specimen = "plasma",
      verified = TRUE
    ),
    ce_hdl = list(
      analyte = "cholesteryl ester in alpha-HDL (as free-cholesterol mass)",
      units = "mg/dL",
      specimen = "plasma",
      verified = TRUE
    ),
    n_hdl = list(
      analyte = "alpha-HDL particle concentration",
      units = "mmol/dL",
      specimen = "plasma",
      verified = TRUE
    ),
    ce_vldl = list(
      analyte = "cholesteryl ester in VLDL (as free-cholesterol mass)",
      units = "mg/dL",
      specimen = "plasma",
      verified = TRUE
    ),
    ce_ldl = list(
      analyte = "cholesteryl ester in LDL (as free-cholesterol mass)",
      units = "mg/dL",
      specimen = "plasma",
      verified = TRUE
    ),
    apob_vldl = list(
      analyte = "ApoB on VLDL particles",
      units = "mg/dL",
      specimen = "plasma",
      verified = TRUE
    ),
    apob_ldl = list(
      analyte = "ApoB on LDL particles",
      units = "mg/dL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    DOSE_RG7232_MG = list(
      description = paste(
        "RG7232 once-daily dose of the subject's multiple-ascending-dose",
        "cohort (mg). Selects the cohort-specific kABCA1, rinVLDL and",
        "rApoBin estimates and the matching drug-free baseline. Only 80,",
        "180 and 420 are defined; any other value makes the lipoprotein",
        "states NaN (no cohort estimates exist for it)."
      ),
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject. The dose amount itself is supplied as",
        "the event 'amt'; this column only identifies the cohort (Table 2",
        "rows '80 mg', '180 mg', '420 mg'; Supplementary Text 2 k_DGi)."
      ),
      source_name = "dose group"
    ),
    DOSE_HIGH = list(
      description = "1 = subject is in the 420 mg dose cohort; 0 = any lower dose (10-180 mg).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (doses of 10-180 mg; relative bioavailability 1)",
      notes = paste(
        "Table 1: relative bioavailability F = 0.625 'only for 420 mg dose';",
        "exposure was dose-proportional from 10 to 180 mg (Results, PK of",
        "RG7232)."
      ),
      source_name = "420 mg dose group"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 58L,
    n_studies = 1L,
    age_range = "18-45 years",
    sex_female_pct = 0,
    disease_state = "Healthy male volunteers (BMI 18-32 kg/m^2)",
    dose_range = paste(
      "RG7232 10, 30, 60, 80, 180 or 420 mg orally once daily for 14 days",
      "(single and multiple ascending dose study); the PK model used all",
      "six dose groups (2,427 concentrations), the lipoprotein model the",
      "mean HDL-C, LDL-C, ApoA-I and ApoB of the 80, 180 and 420 mg groups."
    ),
    regions = "Not reported",
    notes = paste(
      "Supplementary Text 1 (inclusion criteria). Baseline HDL-C 44.78-50.95",
      "mg/dL, ApoA-I 123.6-134.8 mg/dL, LDL-C 97.3-110.0 mg/dL and ApoB",
      "69.6-79.9 mg/dL across the three modelled cohorts (Results)."
    )
  )

  ini({
    # --- RG7232 population PK, typical values (Table 1; per-hour units, converted to days in model()) ---
    lka <- log(1.36); label("Absorption rate constant (1/h)") # Table 1 'Rate of absorption, Ka' 1.36 1/hour (RSE 12.9%)
    lcl <- log(9.38); label("Apparent clearance CL/F (L/h)") # Table 1 'Clearance, CL/F' 9.38 L/hour (RSE 3.1%)
    lvc <- log(25.2); label("Apparent central volume V/F (L)") # Table 1 'Central volume of distribution, V/F' 25.2 L (RSE 2.3%)
    lvp <- log(15.2); label("Apparent peripheral volume VP/F (L)") # Table 1 'Peripheral volume of distribution, VP/F' 15.2 L (RSE 8.3%)
    lq <- log(0.587); label("Apparent intercompartmental clearance Q/F (L/h)") # Table 1 'Intercompartmental clearance, Q/F' 0.587 L/hour (RSE 5.7%)
    ltlag <- log(0.984); label("Absorption lag time (h)") # Table 1 'Lag time, ALAG' 0.984 hour (RSE 0.1%)
    cov_dose_high_fdepot <- 0.625; label("Relative bioavailability of the 420 mg dose (unitless)") # Table 1 'Relative bioavailability (only for 420 mg dose), F' 0.625 (RSE 3.6%)

    # --- CETP inhibition by RG7232 (Table 2, posterior means) ---
    lemax <- log(0.91); label("Maximal fractional inhibition of CETP-mediated CE transfer (unitless)") # Table 2 'Emax' 0.91
    lec50 <- log(6.7); label("RG7232 plasma concentration giving half-maximal CETP inhibition (ng/mL)") # Table 2 'EC50' 6.7 ng/mL

    # --- LMK parameters shared across the three dose cohorts (Table 2, posterior means) ---
    lr_in <- log(28.93); label("Synthesis rate of lipid-poor ApoA-I (mg/dL/day)") # Table 2 'rinlp' 28.93
    lk_kidney <- log(2.57); label("Rate constant of kidney elimination of lipid-poor ApoA-I (1/day)") # Table 2 'kkidney' 2.57
    lk_dissoc <- log(181.89); label("Dissociation rate constant of excess ApoA-I from alpha-HDL (1/day)") # Table 2 'kdissoc' 181.89
    lgamma <- log(8.58); label("Stoichiometry of free cholesterol to ApoA-I in nascent HDL (unitless)") # Table 2 'gamma' 8.58
    lk_cetp_hv <- log(1.49); label("Rate constant of CETP-mediated CE transfer from HDL to VLDL (1/day)") # Table 2 'kCETPHV' 1.49
    lk_cetp_hl <- log(6.87); label("Rate constant of CETP-mediated CE transfer from HDL to LDL (1/day)") # Table 2 'kCETPHL' 6.87
    lk_cetp_lh <- log(2.93); label("Rate constant of CETP-mediated CE transfer from LDL to HDL (1/day)") # Table 2 'kCETPLH' 2.93
    lk_vl <- log(7.71); label("Rate constant of VLDL-to-LDL conversion by lipolysis (1/day)") # Table 2 'kVL' 7.71
    lk_out_vldl <- log(0.83); label("Rate constant of CE elimination from VLDL (1/day)") # Table 2 'kVLDLout' 0.83
    lk_out_ldl <- log(0.57); label("Composition-independent rate constant of CE elimination from LDL (1/day)") # Table 2 'kLDLout' 0.57; Methods Eq. 1
    lk_srb1 <- log(0.65); label("Rate constant of SR-BI-mediated CE elimination from HDL (1/day)") # Table 2 'kHDLSRB1' 0.65
    lk_holo_c <- log(0.14); label("Constant term of the alpha-HDL holo-particle uptake rate (1/day)") # Table 2 'kcholo' 0.14
    k_holo_l <- -0.015; label("Size slope of the alpha-HDL holo-particle uptake rate (1/(day*nm))") # Table 2 'klholo' -0.015 pool/day/nm
    lslope_hdl_fusion <- log(50005); label("Particle-concentration dependence of nascent HDL fusion (1/(mmol/dL))") # Table 2 'kf' 50005 1/(mmol/dL)

    # --- ApoB extension (Methods Eqs. 1-2; Table 2) ---
    lk_out_apob <- log(0.57); label("Composition-independent rate constant of LDL ApoB elimination (1/day)") # Table 2 'kApoBout' 0.57; Methods Eq. 2
    k_out_ldl_linear <- -0.31; label("Slope of LDL CE and ApoB clearance on the LDL-CE/ApoB ratio (1/day)") # Table 2 'kLDLout,linear' -0.31; Methods Eqs. 1-2
    lk_out_apob_vldl <- fixed(log(1)); label("Holo-particle clearance rate constant of VLDL ApoB (1/day)") # Methods 'assumed to be at the rate of 1 pool/day'; Eq. 2 term (1/day)*[ApoB]VLDL
    ratio_ce_apob_ldl_ref <- fixed(1.12); label("Nominal LDL-CE/ApoB-LDL mass ratio (unitless)") # Methods Eqs. 1-2 'the value 1.12 represents the nominal value of the ratio'

    # --- Dose-cohort-specific LMK parameters (Table 2; Supplementary Text 2 k_DGi) ---
    lk_abca1_dose80mg <- log(100.01); label("ABCA1 lipidation rate constant of lipid-poor ApoA-I, 80 mg cohort (1/day)") # Table 2 'kABCA1' 80 mg: 100.01
    lk_abca1_dose180mg <- log(90.67); label("ABCA1 lipidation rate constant of lipid-poor ApoA-I, 180 mg cohort (1/day)") # Table 2 'kABCA1' 180 mg: 90.67
    lk_abca1_dose420mg <- log(93.77); label("ABCA1 lipidation rate constant of lipid-poor ApoA-I, 420 mg cohort (1/day)") # Table 2 'kABCA1' 420 mg: 93.77
    lr_in_vldl_dose80mg <- log(1.10); label("Synthesis rate of VLDL CE, 80 mg cohort (mg/dL/day)") # Table 2 'rinVLDL' 80 mg: 1.10
    lr_in_vldl_dose180mg <- log(2.41); label("Synthesis rate of VLDL CE, 180 mg cohort (mg/dL/day)") # Table 2 'rinVLDL' 180 mg: 2.41
    lr_in_vldl_dose420mg <- log(1.42); label("Synthesis rate of VLDL CE, 420 mg cohort (mg/dL/day)") # Table 2 'rinVLDL' 420 mg: 1.42
    lr_in_apob_dose80mg <- log(43.78); label("Synthesis rate of ApoB into VLDL, 80 mg cohort (mg/dL/day)") # Table 2 'rApoBin' 80 mg: 43.78
    lr_in_apob_dose180mg <- log(43.61); label("Synthesis rate of ApoB into VLDL, 180 mg cohort (mg/dL/day)") # Table 2 'rApoBin' 180 mg: 43.61
    lr_in_apob_dose420mg <- log(39.55); label("Synthesis rate of ApoB into VLDL, 420 mg cohort (mg/dL/day)") # Table 2 'rApoBin' 420 mg: 39.55

    # --- Physicochemical and geometric constants of the HDL model (SimBiology project; F_remodel.m, HDL_C.m, HDL_size.m) ---
    mw_apoa1 <- fixed(28500); label("Molecular weight of ApoA-I (g/mol)") # F_remodel.m massApoAI = 28500
    mw_fc <- fixed(386); label("Molecular weight of cholesterol (g/mol)") # F_remodel.m / HDL_C.m massFC = 386
    ratio_fc_apoa1_mw <- fixed(0.0135); label("Cholesterol-to-ApoA-I molecular-weight ratio in the HDL-CE efflux term (unitless)") # SimBiology reaction 'Initial of RCT: HDL-CE effect' rate 0.0135*gamma*k_ABCA1*[pre-beta1]
    v_ce <- fixed(1068); label("Molecular volume of cholesteryl ester in Angstrom^3 ((0.1 nm)^3)") # HDL_size.m VCE = 1068
    v_tg <- fixed(1556); label("Molecular volume of triglyceride in Angstrom^3 ((0.1 nm)^3)") # HDL_size.m VTG = 1556
    r_tg_ce <- fixed(0.13); label("Nominal TG-to-CE molar ratio of the HDL core (unitless)") # HDL_size.m nominalTGtoCERatio = 0.13
    t_surf <- fixed(20.2); label("Thickness of the HDL surface monolayer in Angstrom (0.1 nm)") # HDL_size.m nC(): rCAng + 20.2
    area_fc <- fixed(39.1); label("Surface area of a free-cholesterol molecule in Angstrom^2 ((0.1 nm)^2)") # HDL_size.m nPL(): AC = 39.1
    area_pl <- fixed(68.5); label("Surface area of a phospholipid molecule in Angstrom^2 ((0.1 nm)^2)") # HDL_size.m nPL(): APL = 68.5
    area_aa <- fixed(15.6); label("Surface area of an amino acid in Angstrom^2 ((0.1 nm)^2)") # HDL_size.m nApoAI(): AAA = 15.6
    f_apoa1_prot <- fixed(0.6); label("Fraction of HDL surface protein that is ApoA-I (fraction)") # HDL_size.m nApoAI(): FApoAI = 0.6
    n_aa_apoa1 <- fixed(243); label("Number of amino acids per ApoA-I molecule (unitless)") # HDL_size.m nApoAI(): nAA * FApoAI / 243
    n_apoa1_nascent <- fixed(2); label("Number of ApoA-I molecules per nascent HDL particle (unitless)") # SimBiology reaction 'Initiation of RCT' stoichiometry 1.75438596e-5 = 1/(2*28500)
    d_holo_ref <- fixed(7.0); label("Reference HDL diameter of the size-dependent holo-particle uptake (nm)") # SimBiology reactions 'HDL holo-uptake': (particle_size - 7.0)
    v_plasma <- fixed(3.15); label("Plasma volume of a 70 kg adult used for the whole-body RCT rate (L)") # SimBiology rule 'RCT rate (g/day) per 70kg': factor 31.5 = 3.15 L * 10 dL/L
    f_ldl_ce <- fixed(0.7); label("Fraction of LDL cholesterol carried as CE (fraction)") # SimBiology rule 'LDL cholesterol' = 1.4286*[LDL ChE] (1/0.7)

    # --- Drug-free steady-state baselines per dose cohort ---
    # Computed by the maintainers (not published): steady state of this model
    # with no drug at the Table 2 values of each cohort (drug-free solve to
    # 3000 days). The authors' SimBiology project likewise starts each cohort
    # from stored initial states. ce_vldl and apob_vldl start at their
    # analytic steady states, computed in model().
    bl_apoa1_prebeta_dose80mg <- fixed(6.02794943406); label("Drug-free steady-state pre-beta1 ApoA-I, 80 mg cohort (mg/dL)") # maintainer-computed steady state
    bl_apoa1_hdl_dose80mg <- fixed(126.343085306); label("Drug-free steady-state alpha-HDL ApoA-I, 80 mg cohort (mg/dL)") # maintainer-computed steady state
    bl_ce_hdl_dose80mg <- fixed(31.3697377289); label("Drug-free steady-state alpha-HDL CE, 80 mg cohort (mg/dL)") # maintainer-computed steady state
    bl_n_hdl_dose80mg <- fixed(0.00140019532321); label("Drug-free steady-state alpha-HDL particle concentration, 80 mg cohort (mmol/dL)") # maintainer-computed steady state
    bl_ce_ldl_dose80mg <- fixed(73.7710515625); label("Drug-free steady-state LDL CE, 80 mg cohort (mg/dL)") # maintainer-computed steady state
    bl_apob_ldl_dose80mg <- fixed(67.1855860826); label("Drug-free steady-state LDL ApoB, 80 mg cohort (mg/dL)") # maintainer-computed steady state
    bl_apoa1_prebeta_dose180mg <- fixed(6.22201081262); label("Drug-free steady-state pre-beta1 ApoA-I, 180 mg cohort (mg/dL)") # maintainer-computed steady state
    bl_apoa1_hdl_dose180mg <- fixed(120.922388967); label("Drug-free steady-state alpha-HDL ApoA-I, 180 mg cohort (mg/dL)") # maintainer-computed steady state
    bl_ce_hdl_dose180mg <- fixed(29.5045437236); label("Drug-free steady-state alpha-HDL CE, 180 mg cohort (mg/dL)") # maintainer-computed steady state
    bl_n_hdl_dose180mg <- fixed(0.00135006871458); label("Drug-free steady-state alpha-HDL particle concentration, 180 mg cohort (mmol/dL)") # maintainer-computed steady state
    bl_ce_ldl_dose180mg <- fixed(69.504314929); label("Drug-free steady-state LDL CE, 180 mg cohort (mg/dL)") # maintainer-computed steady state
    bl_apob_ldl_dose180mg <- fixed(65.5794254189); label("Drug-free steady-state LDL ApoB, 180 mg cohort (mg/dL)") # maintainer-computed steady state
    bl_apoa1_prebeta_dose420mg <- fixed(6.14846355100); label("Drug-free steady-state pre-beta1 ApoA-I, 420 mg cohort (mg/dL)") # maintainer-computed steady state
    bl_apoa1_hdl_dose420mg <- fixed(123.374422919); label("Drug-free steady-state alpha-HDL ApoA-I, 420 mg cohort (mg/dL)") # maintainer-computed steady state
    bl_ce_hdl_dose420mg <- fixed(30.6078565515); label("Drug-free steady-state alpha-HDL CE, 420 mg cohort (mg/dL)") # maintainer-computed steady state
    bl_n_hdl_dose420mg <- fixed(0.00136876012113); label("Drug-free steady-state alpha-HDL particle concentration, 420 mg cohort (mmol/dL)") # maintainer-computed steady state
    bl_ce_ldl_dose420mg <- fixed(72.4413036792); label("Drug-free steady-state LDL CE, 420 mg cohort (mg/dL)") # maintainer-computed steady state
    bl_apob_ldl_dose420mg <- fixed(62.6537793184); label("Drug-free steady-state LDL ApoB, 420 mg cohort (mg/dL)") # maintainer-computed steady state
  })

  model({
    # 1. Dose-cohort selection. Exactly one indicator is 1 for a defined
    # cohort; any other DOSE_RG7232_MG gives n_cohort = 0 and NaN below.
    coh80 <- (DOSE_RG7232_MG == 80)
    coh180 <- (DOSE_RG7232_MG == 180)
    coh420 <- (DOSE_RG7232_MG == 420)
    n_cohort <- coh80 + coh180 + coh420

    k_abca1 <- (coh80 * exp(lk_abca1_dose80mg) + coh180 * exp(lk_abca1_dose180mg) +
      coh420 * exp(lk_abca1_dose420mg)) / n_cohort
    r_in_vldl <- (coh80 * exp(lr_in_vldl_dose80mg) + coh180 * exp(lr_in_vldl_dose180mg) +
      coh420 * exp(lr_in_vldl_dose420mg)) / n_cohort
    r_in_apob <- (coh80 * exp(lr_in_apob_dose80mg) + coh180 * exp(lr_in_apob_dose180mg) +
      coh420 * exp(lr_in_apob_dose420mg)) / n_cohort

    # 2. PK (Table 1): per-hour parameters converted to per-day
    ka <- exp(lka) * 24
    cl <- exp(lcl) * 24
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq) * 24
    tlag <- exp(ltlag) / 24
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Shared LMK and ApoB parameters
    gamma <- exp(lgamma)
    r_in <- exp(lr_in)
    k_kidney <- exp(lk_kidney)
    k_dissoc <- exp(lk_dissoc)
    k_vl <- exp(lk_vl)
    k_out_vldl <- exp(lk_out_vldl)
    k_out_ldl <- exp(lk_out_ldl)
    k_srb1 <- exp(lk_srb1)
    k_holo_c <- exp(lk_holo_c)
    slope_hdl_fusion <- exp(lslope_hdl_fusion)
    k_out_apob <- exp(lk_out_apob)
    k_out_apob_vldl <- exp(lk_out_apob_vldl)
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # 4. CETP inhibition (Results, E_CETPi(t) and the three inhibited rate constants)
    Cc <- central / vc * 1000
    e_cetpi <- emax * Cc / (ec50 + Cc)
    k_cetp_hv <- (1 - e_cetpi) * exp(lk_cetp_hv)
    k_cetp_hl <- (1 - e_cetpi) * exp(lk_cetp_hl)
    k_cetp_lh <- (1 - e_cetpi) * exp(lk_cetp_lh)

    # 5. Spherical alpha-HDL geometry (HDL_size.m, F_remodel.m, HDL_C.m)
    ce_per_particle <- (ce_hdl / mw_fc) / n_hdl
    r_core_ang <- (3 / (4 * pi) * ce_per_particle * (v_ce + r_tg_ce * v_tg))^(1 / 3)
    hdl_size <- 2 * (r_core_ang + t_surf) / 10
    n_fc_particle <- ((r_core_ang + t_surf)^3 - r_core_ang^3) *
      exp(-84.4 / (r_core_ang + t_surf) - 6.09)
    n_pl_particle <- (4 * pi * r_core_ang^2 - n_fc_particle * area_fc) / area_pl
    n_aa_particle <- (4 * pi * (r_core_ang + t_surf)^2 - n_pl_particle * area_pl) / area_aa
    n_apoa1_shen <- n_aa_particle * f_apoa1_prot / n_aa_apoa1
    remodel_flux <- k_dissoc * (apoa1_hdl - mw_apoa1 * n_hdl * n_apoa1_shen)

    # 6. Size-dependent holo-particle uptake; composition-dependent LDL clearance
    k_holo <- max(0, k_holo_c + k_holo_l * (hdl_size - d_holo_ref))
    ratio_ce_apob_ldl <- ce_ldl / apob_ldl
    k_out_ldl_total <- max(0, k_out_ldl + k_out_ldl_linear * (ratio_ce_apob_ldl - ratio_ce_apob_ldl_ref))
    k_out_apob_ldl <- max(0, k_out_apob + k_out_ldl_linear * (ratio_ce_apob_ldl - ratio_ce_apob_ldl_ref))

    # 7. Steady-state initial conditions of the subject's cohort
    bl_ce_hdl <- (coh80 * bl_ce_hdl_dose80mg + coh180 * bl_ce_hdl_dose180mg +
      coh420 * bl_ce_hdl_dose420mg) / n_cohort
    apoa1_prebeta(0) <- (coh80 * bl_apoa1_prebeta_dose80mg + coh180 * bl_apoa1_prebeta_dose180mg +
      coh420 * bl_apoa1_prebeta_dose420mg) / n_cohort
    apoa1_hdl(0) <- (coh80 * bl_apoa1_hdl_dose80mg + coh180 * bl_apoa1_hdl_dose180mg +
      coh420 * bl_apoa1_hdl_dose420mg) / n_cohort
    ce_hdl(0) <- bl_ce_hdl
    n_hdl(0) <- (coh80 * bl_n_hdl_dose80mg + coh180 * bl_n_hdl_dose180mg +
      coh420 * bl_n_hdl_dose420mg) / n_cohort
    ce_vldl(0) <- (r_in_vldl + exp(lk_cetp_hv) * bl_ce_hdl) / (k_vl + k_out_vldl)
    ce_ldl(0) <- (coh80 * bl_ce_ldl_dose80mg + coh180 * bl_ce_ldl_dose180mg +
      coh420 * bl_ce_ldl_dose420mg) / n_cohort
    apob_vldl(0) <- r_in_apob / (k_vl + k_out_apob_vldl)
    apob_ldl(0) <- (coh80 * bl_apob_ldl_dose80mg + coh180 * bl_apob_ldl_dose180mg +
      coh420 * bl_apob_ldl_dose420mg) / n_cohort

    # 8. ODEs: PK (Table 1) then the LMK reactions of the SimBiology project
    # and the ApoB model of Methods Eq. 2
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    d/dt(apoa1_prebeta) <- r_in - k_abca1 * apoa1_prebeta - k_kidney * apoa1_prebeta +
      remodel_flux
    d/dt(apoa1_hdl) <- k_abca1 * apoa1_prebeta - remodel_flux - k_holo * apoa1_hdl
    d/dt(ce_hdl) <- ratio_fc_apoa1_mw * gamma * k_abca1 * apoa1_prebeta +
      k_cetp_lh * ce_ldl - (k_cetp_hv + k_cetp_hl + k_srb1 + k_holo) * ce_hdl
    d/dt(n_hdl) <- k_abca1 * apoa1_prebeta / (n_apoa1_nascent * mw_apoa1) /
      (1 + slope_hdl_fusion * n_hdl) - k_holo * n_hdl
    d/dt(ce_vldl) <- r_in_vldl + k_cetp_hv * ce_hdl - (k_vl + k_out_vldl) * ce_vldl
    d/dt(ce_ldl) <- k_vl * ce_vldl + k_cetp_hl * ce_hdl -
      (k_cetp_lh + k_out_ldl_total) * ce_ldl
    d/dt(apob_vldl) <- r_in_apob - k_vl * apob_vldl - k_out_apob_vldl * apob_vldl
    d/dt(apob_ldl) <- k_vl * apob_vldl - k_out_apob_ldl * apob_ldl

    # 9. Oral absorption: lag (Table 1) and 420 mg relative bioavailability
    alag(depot) <- tlag
    f(depot) <- cov_dose_high_fdepot^DOSE_HIGH

    # 10. Clinical outputs (HDL_C.m; SimBiology rules 'Plasma ApoAI',
    # 'LDL cholesterol', 'Pre-beta1 fraction', 'RCT rate')
    hdl <- mw_fc * n_hdl * (ce_per_particle + n_fc_particle)
    ldl <- ce_ldl / f_ldl_ce
    apoa1 <- apoa1_prebeta + apoa1_hdl
    apob <- apob_vldl + apob_ldl
    pct_apoa1_prebeta <- 100 * apoa1_prebeta / apoa1
    rct_rate <- (v_plasma * 10 / 1000) * ratio_fc_apoa1_mw * gamma * k_abca1 * apoa1_prebeta
  })
}
