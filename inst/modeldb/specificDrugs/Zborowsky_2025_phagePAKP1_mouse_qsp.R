Zborowsky_2025_phagePAKP1_mouse_qsp <- function() {
  description <- paste(
    "Preclinical (mouse). QSP. Mechanistic population PK/PD/QSP model of",
    "intranasal bacteriophage PAK_P1 therapy against acute Pseudomonas",
    "aeruginosa (strain PAKlumi) pneumonia in immunocompetent and",
    "clodronate-induced alveolar macrophage (AM)-depleted adult male BALB/c",
    "mice. Seventeen coupled ODEs track pulmonary clodronate disposition,",
    "blood and lung neutrophils, blood and lung monocytes, a five-stage",
    "monocyte-to-AM differentiation transit chain, alveolar macrophages,",
    "phage-susceptible, phage-resistant, infected-latent, and",
    "infected-productive bacteria, and two bacteriophage pools (administered",
    "phage and lysis-produced phage) with distinct AM-mediated phage clearance",
    "rates and nonlinear Hill-type AM inhibition of phage adsorption.",
    "Estimated sequentially in Monolix 2021R2 (SAEM) with log-normal",
    "inter-individual variability and six observed endpoints (log10 lung",
    "bacterial density, log10 lung phage density, BAL AM, BAL neutrophils,",
    "blood monocytes, and blood neutrophils).",
    sep = " "
  )
  reference <- paste(
    "Zborowsky S, Seurat J, Balacheff Q, Ecomard S, Mulet C, Minh CNN,",
    "Titecat M, Evrard E, Rodriguez-Gonzalez RA, Marchi J, Weitz JS,",
    "Debarbieux L. Macrophage-induced reduction of bacteriophage density",
    "limits the efficacy of in vivo pulmonary phage therapy.",
    "Nat Commun. 2025;16:5725. doi:10.1038/s41467-025-61268-1.",
    "Model structure: Supplementary Information Eqs. S1-S15 and published",
    "Monolix code (GitFront: jeremyseurat/MacrophagePhage).",
    "Parameter estimates: Supplementary Table S1 and Monolix project",
    "BPNM_noAMkill_adsinhnonlin_iM30_gam5.mlxtran.",
    sep = " "
  )
  vignette <- "Zborowsky_2025_phagePAKP1_mouse_qsp"

  units <- list(
    time = "h",
    dosing = "mg (clodronate); CFU (bacteria); PFU (phage)",
    concentration = "log10 CFU/mL (bacteria); log10 PFU/mL (phage); cells/mL (immune cells)"
  )
  dosing <- c("clodronate", "bact_susceptible", "bact_resistant", "phage_admin")

  covariateData <- list()

  # Paper-specific QSP states (bact_susceptible and bact_resistant match the
  # canonical bacterialSubpopRegex and are omitted from this exception list).
  paper_specific_compartments <- c(
    "clodronate",
    "neut_blood",
    "neut_lung",
    "mono_blood",
    "mono_lung",
    "mono_tr1",
    "mono_tr2",
    "mono_tr3",
    "mono_tr4",
    "mono_tr5",
    "macrophage_lung",
    "bact_infected1",
    "bact_infected2",
    "phage_admin",
    "phage_lytic"
  )
  paper_specific_parameters <- c(
    "f_neutrophil_recruitment_macrophage_mediated",
    "lburst",
    "lk_monocyte_macrophage",
    "lk_eclipse_infected",
    "lsf_lung_bacteria",
    "lsf_lavage_macrophage",
    "lsf_lavage_neutrophil",
    "lsf_lung_phage",
    "ratio_kgrow_resistant_susceptible",
    "lkmax_recruitment_neutrophil",
    "lk_adsorption_phage"
  )

  compartmentData <- list(
    clodronate = list(
      analyte = "clodronate (liposomal)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    neut_blood = list(
      analyte = "neutrophils (blood)",
      units = "cells/mL",
      specimen = "whole blood",
      verified = TRUE
    ),
    neut_lung = list(
      analyte = "neutrophils (lung)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    mono_blood = list(
      analyte = "monocytes (blood)",
      units = "cells/mL",
      specimen = "whole blood",
      verified = TRUE
    ),
    mono_lung = list(
      analyte = "monocytes (lung)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    mono_tr1 = list(
      analyte = "differentiating lung monocytes (stage 1)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    mono_tr2 = list(
      analyte = "differentiating lung monocytes (stage 2)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    mono_tr3 = list(
      analyte = "differentiating lung monocytes (stage 3)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    mono_tr4 = list(
      analyte = "differentiating lung monocytes (stage 4)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    mono_tr5 = list(
      analyte = "differentiating lung monocytes (stage 5)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    macrophage_lung = list(
      analyte = "alveolar macrophages (lung)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    bact_susceptible = list(
      analyte = "Pseudomonas aeruginosa PAKlumi (phage-susceptible)",
      units = "CFU",
      specimen = "tissue",
      verified = TRUE
    ),
    bact_resistant = list(
      analyte = "Pseudomonas aeruginosa PAKlumi (phage-resistant)",
      units = "CFU",
      specimen = "tissue",
      verified = TRUE
    ),
    bact_infected1 = list(
      analyte = "Pseudomonas aeruginosa PAKlumi (phage-infected latent)",
      units = "CFU",
      specimen = "tissue",
      verified = TRUE
    ),
    bact_infected2 = list(
      analyte = "Pseudomonas aeruginosa PAKlumi (phage-infected productive)",
      units = "CFU",
      specimen = "tissue",
      verified = TRUE
    ),
    phage_admin = list(
      analyte = "bacteriophage PAK_P1 (administered)",
      units = "PFU",
      specimen = "tissue",
      verified = TRUE
    ),
    phage_lytic = list(
      analyte = "bacteriophage PAK_P1 (lysis-produced)",
      units = "PFU",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (BALB/c, male)",
    n_subjects = 58L,
    n_studies = 1L,
    age_range = "9-11 weeks",
    sex_female_pct = 0,
    disease_state = "acute Pseudomonas aeruginosa (strain PAKlumi) pulmonary infection (pneumonia)",
    dose_range = paste(
      "Clodronate liposomes 0.4 mg (400 ug) intratracheally 96 h pre-infection",
      "(or 0 mg empty liposomes); P. aeruginosa PAKlumi 5e6 CFU intranasally",
      "(4,999,995 susceptible + 5 resistant CFU) at t = 96 h; bacteriophage",
      "PAK_P1 5e7 PFU (MOI 10) intranasally at t = 98 h (2 h post-infection).",
      sep = " "
    ),
    notes = paste(
      "Main Monolix SAEM dataset (Supplementary Fig. 5 and GitFront",
      "dips_mlx_cloexp_long.txt) includes N = 58 infected male BALB/c mice",
      "(11 empty liposome, 15 empty liposome + PAK_P1, 12 clodronate,",
      "13 clodronate + PAK_P1, 5 wild-type, 2 wild-type + PAK_P1). Sequential",
      "upstream fits used uninfected mice for clodronate AM depletion",
      "(Supplementary Fig. 2: n = 8 empty liposome, n = 3 clodronate) and",
      "uninfected mice for phage decay (Fig. 5A: n = 3-4 per time point per",
      "group). Bioluminescence-to-CFU calibration used n = 44 immunocompetent",
      "mice (Supplementary Fig. 3A).",
      sep = " "
    )
  )

  ini({
    # ---- Clodronate PK and alveolar macrophage depletion (Eqs. S1, S9; Table S1) ----
    lkel_clodronate <- fixed(log(0.14)); label("Linear elimination rate of clodronate from lung, from Thepen 1989 (1/h)")  # Table S1 keC = 0.14 /h (Thepen et al. 1989); mlxtran ke_C_pop = 0.14 FIXED
    lemax_c <- fixed(log(400)); label("Maximal clodronate effect on AM elimination (unitless)")  # Table S1 Emax,C = 400 (This study, uninfected*); mlxtran Emax_clo_pop = 400 FIXED
    la50_c <- fixed(log(0.16)); label("Clodronate amount for half-maximal AM depletion; sequentially estimated (mg)")  # Table S1 A50,C = 0.16 mg (RSE 34%, omega 0.43; This study uninfected); mlxtran CL50_pop = 0.16 FIXED

    # ---- Physiological organ volumes (Table S1; mlxtran) ----
    lv_blood <- fixed(log(1.2)); label("Mouse blood volume, from Mitruka 1977 (mL)")  # Table S1 Vb = 1.2 mL (Mitruka et al. 1977); mlxtran V_b_pop = 0.0012 L FIXED
    lv_lung <- fixed(log(1)); label("Mouse lung volume, from Irvin 2003 (mL)")  # Table S1 Vl = 1 mL (Irvin et al. 2003); mlxtran V_l_pop = 0.001 L FIXED

    # ---- Neutrophil dynamics (Eqs. S2-S3; Table S1) ----
    lrbase_neutrophil_blood <- log(1.8e6); label("Baseline blood neutrophil concentration (cells/mL)")  # Table S1 NB0 = 1.8e6 cells/mL (RSE 12%, omega 0.41; This study); mlxtran NB0_pop MLE
    lkout_nb <- fixed(log(0.115)); label("Blood neutrophil elimination rate constant, from Boxio 2004 (1/h)")  # Table S1 koutN = 0.115 /h (Boxio et al. 2004); mlxtran kout_NB_pop = 0.115 FIXED
    lrbase_neutrophil_lung <- fixed(log(81500)); label("Baseline lung neutrophil concentration (cells/mL)")  # Table S1 NL0 = 81500 cells/mL (omega 0.66; This study uninfected); mlxtran NL0_pop = 81500 FIXED
    lsf_lavage_neutrophil <- fixed(log(0.0042)); label("BAL-to-lung correction factor for neutrophils (unitless)")  # mlxtran S_NL_pop = 0.0042 FIXED (rounded to 0.004 in Table S1 fcN)
    lkmax_recruitment_neutrophil <- fixed(log(0.485)); label("Maximal neutrophil recruitment rate constant (1/h)")  # mlxtran r_max_pop = 0.485 FIXED (rounded to 0.48 in Table S1 rmax, omega 0.6)
    lec50_bacteria_neutrophil_recruitment <- fixed(log(1.4e6)); label("Bacterial load for half-maximal neutrophil recruitment, from Roach 2017 (CFU)")  # Table S1 KNn,B = 1.4e6 CFUeq (Roach et al. 2017); mlxtran K_NnB_pop = 1400000 FIXED
    f_neutrophil_recruitment_macrophage_mediated <- fixed(0.5); label("Fraction of neutrophil recruitment mediated by AM, from Kooguchi 1998 (fraction)")  # Table S1 IkM = 0.5 (Kooguchi et al. 1998; Table S1 unit typo 'cells/mL', Eq S2-S3 dimensionless fraction); mlxtran I_k_AML_pop = 0.5 FIXED
    lec50_macrophage_neutrophil_recruitment <- fixed(log(1e6)); label("AM concentration for half-maximal neutrophil recruitment modulation (cells/mL)")  # Table S1 KNn,M = 1e6 cells/mL (This study*); mlxtran K_NnM_pop = 1000000 FIXED

    # ---- Monocyte and alveolar macrophage dynamics (Eqs. S4-S9; Table S1) ----
    lrbase_monocyte_blood <- fixed(log(4e5)); label("Baseline blood monocyte concentration (cells/mL)")  # Table S1 MB0 = 4e5 cells/mL (omega 0.56; This study uninfected); mlxtran MB0_pop = 400000 FIXED
    lkout_mb <- fixed(log(0.04)); label("Blood monocyte elimination rate constant, from O'Connell 2015 (1/h)")  # Table S1 koutM = 0.04 /h (O'Connell et al. 2015); mlxtran kout_MB_pop = 0.04 FIXED
    lrbase_macrophage_lung <- fixed(log(4e6)); label("Baseline alveolar macrophage concentration, from Rodero 2015 (cells/mL)")  # Table S1 MA0 = 4e6 cells/mL (omega 1.11; Rodero et al. 2015 & this study); mlxtran AML0_pop = 4000000 FIXED
    lsf_lavage_macrophage <- fixed(log(0.003)); label("BAL-to-lung correction factor for alveolar macrophages (unitless)")  # Table S1 fcM = 0.003 mL(lung)/mL(BAL) (This study); mlxtran S_AML_pop = 0.003 FIXED
    lkout_am <- fixed(log(0.001)); label("Alveolar macrophage elimination rate constant, from Murphy 2008 (1/h)")  # Table S1 koutAM = 0.001 /h (Murphy et al. 2008); mlxtran kout_AM_pop = 0.001 FIXED
    lk_monocyte_macrophage <- fixed(log(0.6)); label("Monocyte-to-AM transit differentiation rate constant, from Kooguchi 1998 (1/h)")  # Table S1 dM = 0.6 /h (Kooguchi et al. 1998); mlxtran d_M_pop = 0.6 FIXED
    lec50_bacteria_monocyte_differentiation <- fixed(log(1e5)); label("Bacterial load for half-maximal monocyte differentiation, from Kooguchi 1998 (CFU)")  # Table S1 KNm = 1e5 CFUeq (Kooguchi et al. 1998); mlxtran K_Nm_pop = 100000 FIXED

    # ---- Bacterial growth and neutrophil killing (Eqs. S10-S13; Table S1) ----
    lsf_lung_bacteria <- log(89); label("Scaling correction factor for lung bacterial load (unitless)")  # Table S1 fcB = 89 mL (RSE 23%, omega 1.27; This study; multiplies Vl = 1 mL in code); mlxtran LF_B_pop MLE
    lkgrow_susceptible <- fixed(log(0.75)); label("Maximal growth rate of phage-susceptible bacteria, from Roach 2017 (1/h)")  # Table S1 alphaS = 0.75 /h (Roach et al. 2017); mlxtran alpha_S_pop = 0.75 FIXED
    ratio_kgrow_resistant_susceptible <- fixed(1); label("Relative growth fitness of phage-resistant vs susceptible bacteria (unitless)")  # mlxtran w_R_pop = 1 FIXED (Table S1 alphaR = 0.75 /h = w_R * alpha_S)
    lbmax <- fixed(log(1e10)); label("Bacterial carrying capacity in lung (CFU)")  # Table S1 Bmax = 1e10 CFUeq (This study*); mlxtran B_max_pop = 1e10 FIXED
    lkkill_neutrophil <- log(2.9e-7); label("Neutrophil-mediated bacterial killing rate constant (mL/(h*cell))")  # Table S1 epsN = 2.9e-7 mL/(h*cell) (RSE 21%, omega 0.75; This study); mlxtran eps_N_pop MLE
    lic50_bacteria_neutrophil_killing <- fixed(log(5.4e6)); label("Bacterial load for half-maximal neutrophil killing evasion, from Roach 2017 (CFU)")  # Table S1 KD,N = 5.4e6 CFUeq (Roach et al. 2017); mlxtran K_Dn_pop = 5400000 FIXED

    # ---- Bacteriophage PAK_P1 adsorption, lysis, and AM-mediated clearance (Eqs. S10, S12-S15; Table S1) ----
    lsf_lung_phage <- fixed(log(1.54)); label("Scaling correction factor for lung phage load; sequentially estimated (unitless)")  # mlxtran LF_P_pop = 1.54 FIXED (rounded to 1.5 mL, RSE 21% in Table S1 fcP; multiplies Vl = 1 mL)
    lk_adsorption_phage <- log(1.2e-7); label("Maximal adsorption rate constant of phage PAK_P1 (1/(h*PFU))")  # Table S1 phi = 1.2e-7 /(h*PFU) (RSE 4%, omega 0.07; This study); mlxtran phi_pop MLE
    imax_adsorption_macrophage <- fixed(0.3); label("Maximal AM-mediated inhibition of phage adsorption (fraction)")  # Table S1 iotaM = 0.3 (This study*); mlxtran iota_M_pop = 0.3 FIXED
    lic50_adsorption_macrophage <- fixed(log(2.4e6)); label("AM concentration for half-maximal phage adsorption inhibition (cells/mL)")  # Table S1 M50 = 2.4e6 cells/mL (This study*); mlxtran M_50_pop = 2400000 FIXED
    hill_am <- fixed(5); label("Hill coefficient for AM-mediated phage adsorption inhibition (unitless)")  # Table S1 gammaM = 5 (This study*); mlxtran gam_M_pop = 5 FIXED
    lic50_adsorption_phage <- fixed(log(7.5e6)); label("Phage adsorption saturation threshold; from Monolix project (PFU)")  # mlxtran P_C_pop = 7500000 FIXED (Table S1 misprints 7.5e5; 7.5e6 required to reproduce Figs. 5E-F and 6)
    lk_eclipse_infected <- fixed(log(6)); label("Infected-bacteria maturation and lysis rate constant (1/h)")  # Table S1 e = 6 /h (one-step growth study; 20-min lytic cycle = 2/6 h); mlxtran ecl_pop = 6 FIXED
    lburst <- fixed(log(100)); label("Phage PAK_P1 burst size per lysed bacterium, from Roach 2017 (PFU/CFU)")  # Table S1 beta = 100 PFU/CFUeq (Roach et al. 2017); mlxtran burst_pop = 100 FIXED
    lkdecay_phage <- fixed(log(0.023)); label("Natural lung phage decay rate constant; sequentially estimated (1/h)")  # Table S1 omegaP = 0.023 /h (RSE 15%; This study uninfected AM-depleted); mlxtran decay_pop = 0.023 FIXED
    lkdecay_phage_macrophage_admin <- fixed(log(1.15e-8)); label("AM-mediated decay rate constant of administered phage; sequentially estimated (mL/(h*cell))")  # mlxtran psi_pop = 1.15e-8 FIXED (rounded to 1.1e-8, RSE 2% in Table S1 psi)
    lkdecay_phage_macrophage_lytic <- fixed(log(3.0e-6)); label("AM-mediated decay rate constant of lysis-produced phage (mL/(h*cell))")  # Table S1 psi_n = 3.0e-6 mL/(h*cell) (This study*); mlxtran psi_n_pop = 0.000003 FIXED

    # ---- Inter-individual variability (Table S1 omega = SD on log scale; ini() uses variance = omega^2) ----
    etalrbase_neutrophil_blood ~ 0.1681              # Table S1 NB0 omega = 0.41 SD -> var = 0.41^2 = 0.1681; mlxtran omega_NB0 MLE
    etalrbase_neutrophil_lung ~ fixed(0.4356)       # Table S1 NL0 omega = 0.66 SD -> var = 0.66^2 = 0.4356; mlxtran omega_NL0 = 0.66
    etalkmax_recruitment_neutrophil ~ fixed(0.36)        # Table S1 rmax omega = 0.60 SD -> var = 0.6^2 = 0.36; mlxtran omega_r_max = 0.6
    etalrbase_monocyte_blood ~ fixed(0.3136)       # Table S1 MB0 omega = 0.56 SD -> var = 0.56^2 = 0.3136; mlxtran omega_MB0 = 0.56
    etalrbase_macrophage_lung ~ fixed(1.2321)       # Table S1 MA0 omega = 1.11 SD -> var = 1.11^2 = 1.2321; mlxtran omega_AML0 = 1.11
    etala50_c ~ fixed(0.1849)     # Table S1 A50,C omega = 0.43 SD -> var = 0.43^2 = 0.1849; mlxtran omega_CL50 = 0.43
    etalsf_lung_bacteria ~ 1.6129              # Table S1 fcB omega = 1.27 SD -> var = 1.27^2 = 1.6129; mlxtran omega_LF_B MLE
    etalkkill_neutrophil ~ 0.5625            # Table S1 epsN omega = 0.75 SD -> var = 0.75^2 = 0.5625; mlxtran omega_eps_N MLE
    etalk_adsorption_phage ~ 0.0049              # Table S1 phi omega = 0.07 SD -> var = 0.07^2 = 0.0049; mlxtran omega_phi MLE

    # ---- Residual error parameters (Table S1; mlxtran LONGITUDINAL block) ----
    addSd_logB <- 0.52; label("Additive residual SD on log10 lung bacterial density (log10 CFU/mL)")  # Table S1 sigma_interB = 0.52 (RSE 9%); mlxtran aB MLE
    addSd_logP <- 0.44; label("Additive residual SD on log10 lung phage density (log10 PFU/mL)")  # Table S1 sigma_interP = 0.44 (RSE 28%); mlxtran aP MLE
    propSd_AMbal <- 0.50; label("Proportional residual SD on BAL alveolar macrophages (fraction)")  # Table S1 sigma_slopeMA = 0.50 (RSE 25%); mlxtran bAM_L MLE
    propSd_NLbal <- 0.44; label("Proportional residual SD on BAL lung neutrophils (fraction)")  # Table S1 sigma_slopeNL = 0.44 (RSE 29%); mlxtran bN_L MLE
    propSd_MB <- 0.20; label("Proportional residual SD on blood monocytes (fraction)")  # Table S1 sigma_slopeMB = 0.20 (RSE 20%); mlxtran bM_B MLE
    propSd_NB <- 0.45; label("Proportional residual SD on blood neutrophils (fraction)")  # Table S1 sigma_slopeNB = 0.45 (RSE 15%); mlxtran bN_B MLE
  })

  model({
    # 1. Individual parameters (log-normal IIV matching Monolix DEFINITION block)
    kel_clodronate <- exp(lkel_clodronate)
    emax_c <- exp(lemax_c)
    a50_c <- exp(la50_c + etala50_c)

    v_blood <- exp(lv_blood)
    v_lung <- exp(lv_lung)

    rbase_neutrophil_blood <- exp(lrbase_neutrophil_blood + etalrbase_neutrophil_blood)
    kout_nb <- exp(lkout_nb)
    rin_nb <- rbase_neutrophil_blood * kout_nb
    rbase_neutrophil_lung <- exp(lrbase_neutrophil_lung + etalrbase_neutrophil_lung)
    sf_lavage_neutrophil <- exp(lsf_lavage_neutrophil)
    kmax_recruitment_neutrophil <- exp(lkmax_recruitment_neutrophil + etalkmax_recruitment_neutrophil)
    ec50_bacteria_neutrophil_recruitment <- exp(lec50_bacteria_neutrophil_recruitment)
    ec50_macrophage_neutrophil_recruitment <- exp(lec50_macrophage_neutrophil_recruitment)

    rbase_monocyte_blood <- exp(lrbase_monocyte_blood + etalrbase_monocyte_blood)
    kout_mb <- exp(lkout_mb)
    rin_mb <- rbase_monocyte_blood * kout_mb
    rbase_macrophage_lung <- exp(lrbase_macrophage_lung + etalrbase_macrophage_lung)
    # Published Monolix code scales ML0 = MA0/3 and Mmax = 3*MA0 per individual
    # so 1 - MA0/Mmax = 2/3 stays positive under large IIV on MA0 (omega = 1.11).
    ml0 <- rbase_macrophage_lung / 3
    mmax <- rbase_macrophage_lung * 3
    k_mbl <- 2 * kout_mb
    k_mlb <- k_mbl * rbase_monocyte_blood / ml0 * (v_blood / v_lung)
    sf_lavage_macrophage <- exp(lsf_lavage_macrophage)
    kout_am <- exp(lkout_am)
    alpha_am <- kout_am / (1 - rbase_macrophage_lung / mmax)
    k_monocyte_macrophage <- exp(lk_monocyte_macrophage)
    ec50_bacteria_monocyte_differentiation <- exp(lec50_bacteria_monocyte_differentiation)

    sf_lung_bacteria <- exp(lsf_lung_bacteria + etalsf_lung_bacteria)
    kgrow_susceptible <- exp(lkgrow_susceptible)
    alpha_r <- ratio_kgrow_resistant_susceptible * kgrow_susceptible
    bmax <- exp(lbmax)
    kkill_neutrophil <- exp(lkkill_neutrophil + etalkkill_neutrophil)
    ic50_bacteria_neutrophil_killing <- exp(lic50_bacteria_neutrophil_killing)

    sf_lung_phage <- exp(lsf_lung_phage)
    k_adsorption_phage <- exp(lk_adsorption_phage + etalk_adsorption_phage)
    ic50_adsorption_macrophage <- exp(lic50_adsorption_macrophage)
    ic50_adsorption_phage <- exp(lic50_adsorption_phage)
    k_eclipse_infected <- exp(lk_eclipse_infected)
    burst <- exp(lburst)
    kdecay_phage <- exp(lkdecay_phage)
    kdecay_phage_macrophage_admin <- exp(lkdecay_phage_macrophage_admin)
    kdecay_phage_macrophage_lytic <- exp(lkdecay_phage_macrophage_lytic)

    # 2. Algebraic totals and rate terms (Eqs. S2-S15)
    bact_total <- bact_susceptible + bact_infected1 + bact_infected2 + bact_resistant
    phage_total <- phage_admin + phage_lytic

    # Nonlinear Hill-type AM inhibition and phage saturation on adsorption
    ads_inh <- 1 - imax_adsorption_macrophage * macrophage_lung^hill_am / (macrophage_lung^hill_am + ic50_adsorption_macrophage^hill_am)
    ads_rate <- k_adsorption_phage * ads_inh / (1 + phage_total / ic50_adsorption_phage)

    # Saturable neutrophil bacterial killing (immune evasion at high bacterial load)
    neut_kill <- kkill_neutrophil * neut_lung / (1 + bact_total / ic50_bacteria_neutrophil_killing)

    # Neutrophil recruitment from blood to lung modulated by AM
    neut_rec <- kmax_recruitment_neutrophil * neut_blood * (bact_total / (bact_total + ec50_bacteria_neutrophil_recruitment)) *
      (1 - f_neutrophil_recruitment_macrophage_mediated * (1 - macrophage_lung / (macrophage_lung + ec50_macrophage_neutrophil_recruitment)))

    # Monocyte recruitment from blood to lung (code sets K_rm = K_NnB)
    mono_rec <- k_mbl * (1 + (kmax_recruitment_neutrophil - k_mbl) / k_mbl * (bact_total / (bact_total + ec50_bacteria_neutrophil_recruitment)))

    # Bacterial-driven monocyte-to-AM differentiation rate through 5 transit stages
    mono_diff <- k_monocyte_macrophage * (bact_total / (bact_total + ec50_bacteria_monocyte_differentiation)) * (1 - macrophage_lung / mmax)

    # 3. ODE system (Supplementary Information Eqs. S1-S15)
    # Eq. S1: Pulmonary clodronate amount (mg)
    d/dt(clodronate) <- -kel_clodronate * clodronate

    # Eq. S2: Blood neutrophil concentration (cells/mL)
    d/dt(neut_blood) <- rin_nb - kout_nb * neut_blood - neut_rec

    # Eq. S3: Lung neutrophil concentration (cells/mL)
    d/dt(neut_lung) <- neut_rec * (v_blood / v_lung)

    # Eq. S4: Blood monocyte concentration (cells/mL)
    d/dt(mono_blood) <- rin_mb - (kout_mb + mono_rec) * mono_blood +
      k_mlb * mono_lung * (v_lung / v_blood)

    # Eq. S5: Lung monocyte concentration (cells/mL)
    d/dt(mono_lung) <- mono_rec * mono_blood * (v_blood / v_lung) -
      k_mlb * mono_lung - mono_diff * mono_lung

    # Eqs. S6-S8: Five-stage monocyte-to-AM differentiation transit chain (cells/mL)
    d/dt(mono_tr1) <- mono_diff * (mono_lung - mono_tr1)
    d/dt(mono_tr2) <- mono_diff * (mono_tr1 - mono_tr2)
    d/dt(mono_tr3) <- mono_diff * (mono_tr2 - mono_tr3)
    d/dt(mono_tr4) <- mono_diff * (mono_tr3 - mono_tr4)
    d/dt(mono_tr5) <- mono_diff * (mono_tr4 - mono_tr5)

    # Eq. S9: Alveolar macrophage concentration (cells/mL)
    d/dt(macrophage_lung) <- alpha_am * macrophage_lung * (1 - macrophage_lung / mmax) -
      kout_am * macrophage_lung * (1 + emax_c * clodronate / (clodronate + a50_c)) +
      mono_diff * mono_tr5

    # Eq. S10: Phage-susceptible bacteria in lung (CFU)
    d/dt(bact_susceptible) <- kgrow_susceptible * bact_susceptible * (1 - bact_total / bmax) -
      neut_kill * bact_susceptible - ads_rate * bact_susceptible * phage_total

    # Eq. S11: Phage-resistant bacteria in lung (CFU)
    d/dt(bact_resistant) <- alpha_r * bact_resistant * (1 - bact_total / bmax) -
      neut_kill * bact_resistant

    # Eq. S12: Phage-infected latent bacteria in lung (CFU)
    d/dt(bact_infected1) <- ads_rate * bact_susceptible * phage_total -
      neut_kill * bact_infected1 - k_eclipse_infected * bact_infected1

    # Eq. S13: Phage-infected productive bacteria in lung (CFU)
    d/dt(bact_infected2) <- k_eclipse_infected * bact_infected1 -
      neut_kill * bact_infected2 - k_eclipse_infected * bact_infected2

    # Eq. S14: Administered bacteriophage PAK_P1 in lung (PFU)
    d/dt(phage_admin) <- -kdecay_phage * phage_admin -
      ads_rate * (bact_susceptible + bact_infected1 + bact_infected2) * phage_admin -
      kdecay_phage_macrophage_admin * phage_admin * macrophage_lung

    # Eq. S15: Lysis-produced bacteriophage PAK_P1 in lung (PFU)
    d/dt(phage_lytic) <- burst * k_eclipse_infected * bact_infected2 - kdecay_phage * phage_lytic -
      ads_rate * (bact_susceptible + bact_infected1 + bact_infected2) * phage_lytic -
      kdecay_phage_macrophage_lytic * phage_lytic * macrophage_lung

    # 4. Initial conditions (uninfected physiological homeostasis at t = 0)
    clodronate(0) <- 0
    neut_blood(0) <- rbase_neutrophil_blood
    neut_lung(0) <- rbase_neutrophil_lung
    mono_blood(0) <- rbase_monocyte_blood
    mono_lung(0) <- ml0
    mono_tr1(0) <- 0
    mono_tr2(0) <- 0
    mono_tr3(0) <- 0
    mono_tr4(0) <- 0
    mono_tr5(0) <- 0
    macrophage_lung(0) <- rbase_macrophage_lung
    bact_susceptible(0) <- 0
    bact_resistant(0) <- 0
    bact_infected1(0) <- 0
    bact_infected2(0) <- 0
    phage_admin(0) <- 0
    phage_lytic(0) <- 0

    # 5. Observations and residual error models (Monolix OUTPUT and LONGITUDINAL blocks)
    logB <- log10(max(bact_total, 0) / (v_lung * sf_lung_bacteria) + 1e-6)
    logP <- log10(max(phage_total, 0) / (v_lung * sf_lung_phage) + 1e-6)
    AMbal <- macrophage_lung * sf_lavage_macrophage
    NLbal <- neut_lung * sf_lavage_neutrophil
    MB <- mono_blood
    NB <- neut_blood + 1e-6

    logB ~ add(addSd_logB)
    logP ~ add(addSd_logP)
    AMbal ~ prop(propSd_AMbal)
    NLbal ~ prop(propSd_NLbal)
    MB ~ prop(propSd_MB)
    NB ~ prop(propSd_NB)
  })
}
