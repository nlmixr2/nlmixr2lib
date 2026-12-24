Babaev_2025b_losartan <- function() {
  description <- paste(
    "Mechanistic compartmental PK model for oral losartan and its active",
    "CYP2C9 metabolite carboxylosartan (E-3174) incorporating CYP2C9 (*1/*1",
    "vs *3/*3) and ABCB1/P-gp (2677G>T / 3435C>T diplotypes GG/CC, GT/CT,",
    "TT/TT) gene polymorphisms, coupled to a sigmoidal E-max exposure-response",
    "link from cumulative E-3174 AUC to AT1-receptor blocking activity",
    "(k_block). Five drug pools (stomach -> intestine <-> enterocyte ->",
    "central <-> peripheral1) plus central E-3174 feature half-wave rectified",
    "sinusoidal gastric pyloric valve emptying, bidirectional enterocyte",
    "ABCB1 efflux, and delayed first-order CYP2C9 conversion of losartan to",
    "E-3174. Calibrated deterministically to digitized mean clinical profiles",
    "from Korean healthy volunteers; no between-subject variability or",
    "residual error was estimated (residual SDs fixed to zero)."
  )
  reference <- paste(
    "Babaev D, Kutumova E, Kolpakov F. Modeling the Influence of CYP2C9 and",
    "ABCB1 Gene Polymorphisms on the Pharmacokinetics and Pharmacodynamics of",
    "Losartan. Pharmaceutics. 2025;17(7):935.",
    "doi:10.3390/pharmaceutics17070935. PMID: 40733143. PMCID: PMC12298228.",
    "Structural equations from Supplementary Tables S1-S4; optimized",
    "parameters from Section 3.3, Table 4, and Supplementary Table S9;",
    "fixed sinusoidal pyloric-valve period (b = 3.95 h) and SBML verification",
    "from the authors' published BioModels deposit MODEL2504020001",
    "(https://www.ebi.ac.uk/biomodels/MODEL2504020001).",
    sep = " "
  )
  vignette <- "Babaev_2025b_losartan"

  # Oral losartan potassium (MW = 461.01 g/mol) is dosed into the stomach
  # compartment (Supplementary Table S3 initial assignment).
  dosing <- "stomach"

  units <- list(
    time          = "h",
    dosing        = "mg",
    concentration = "nmol/L"
  )

  # State units are nmol (exact 1e-3 linear rescaling of the source SBML pmol
  # amounts so Cc = central / vc is directly in nmol/L = nM).
  compartmentData <- list(
    stomach           = list(analyte = "losartan", units = "nmol", specimen = "administration site", verified = TRUE),
    intestine         = list(analyte = "losartan", units = "nmol", specimen = "administration site", verified = TRUE),
    enterocyte        = list(analyte = "losartan", units = "nmol", specimen = "tissue", verified = TRUE),
    central           = list(analyte = "losartan", units = "nmol", specimen = "plasma", verified = TRUE),
    peripheral1       = list(analyte = "losartan", units = "nmol", specimen = "plasma", verified = TRUE),
    central_e3174     = list(analyte = "E-3174", units = "nmol", specimen = "plasma", verified = TRUE),
    auc_central_e3174 = list(analyte = "E-3174", units = "nmol*h/L", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list(
    CYP2C9_PM = list(
      description        = "CYP2C9 poor-metabolizer (*3/*3) genotype indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (CYP2C9*1/CYP2C9*1 wild-type)",
      notes              = paste(
        "1 = CYP2C9*3/CYP2C9*3 (rs1057910 homozygous), k_m = 0.039 1/h;",
        "0 = CYP2C9*1/CYP2C9*1 reference, k_m = 2.817 1/h (Section 3.3).",
        "CYP2C9*2 was excluded from the source model due to rarity in the",
        "Korean calibration cohorts."
      ),
      source_name        = "CYP2C9 genotype"
    ),
    SNP_ABCB1_RS2032582_HET = list(
      description        = "ABCB1 2677G>T/A (rs2032582) heterozygous 2677GT indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (2677GG wild-type when paired with SNP_ABCB1_RS2032582_HOM = 0)",
      notes              = paste(
        "1 = 2677GT heterozygote; 0 = otherwise. Multiplied inside model()",
        "with SNP_ABCB1_RS1045642_HET to form the joint 2677GT/3435CT",
        "(GT/CT) diplotype indicator (k_ent_int = 101.800 1/h vs 151.485 1/h",
        "for GG/CC; Section 2.2 and Section 3.3)."
      ),
      source_name        = "ABCB1 2677/3435 genotype (GT/CT)"
    ),
    SNP_ABCB1_RS2032582_HOM = list(
      description        = "ABCB1 2677G>T/A (rs2032582) homozygous 2677TT indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (non-2677TT)",
      notes              = paste(
        "1 = 2677TT homozygote; 0 = otherwise. Multiplied inside model()",
        "with SNP_ABCB1_RS1045642_HOM to form the joint 2677TT/3435TT",
        "(TT/TT) diplotype indicator (k_ent_int = 1.431e-12 1/h vs",
        "151.485 1/h for GG/CC; Section 2.2 and Section 3.3)."
      ),
      source_name        = "ABCB1 2677/3435 genotype (TT/TT)"
    ),
    SNP_ABCB1_RS1045642_HET = list(
      description        = "ABCB1 c.3435C>T (rs1045642) heterozygous 3435CT indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (3435CC wild-type when paired with SNP_ABCB1_RS1045642_HOM = 0)",
      notes              = paste(
        "1 = 3435CT heterozygote; 0 = otherwise. Multiplied inside model()",
        "with SNP_ABCB1_RS2032582_HET to form the joint 2677GT/3435CT",
        "(GT/CT) diplotype indicator (Section 2.2 and Section 3.3)."
      ),
      source_name        = "ABCB1 2677/3435 genotype (GT/CT)"
    ),
    SNP_ABCB1_RS1045642_HOM = list(
      description        = "ABCB1 c.3435C>T (rs1045642) homozygous 3435TT indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (non-3435TT)",
      notes              = paste(
        "1 = 3435TT homozygote; 0 = otherwise. Multiplied inside model()",
        "with SNP_ABCB1_RS2032582_HOM to form the joint 2677TT/3435TT",
        "(TT/TT) diplotype indicator (Section 2.2 and Section 3.3)."
      ),
      source_name        = "ABCB1 2677/3435 genotype (TT/TT)"
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 51L,
    n_studies      = 2L,
    age_range      = "healthy adults; individual age/weight ranges not tabulated in Babaev 2025",
    race_ethnicity = c(Korean = 100),
    disease_state  = paste(
      "Healthy Korean volunteers in two digitized PK studies (Bae et al. 2011,",
      "n = 12 CYP2C9*1/*1 and n = 1 CYP2C9*3/*3; Shin et al. 2020, n = 13",
      "GG/CC, n = 12 GT/CT, n = 13 TT/TT); downstream blood-pressure",
      "simulations in Section 3.6 used 100 virtual hypertensive patients from",
      "an external cardiorenal model (Kutumova et al. 2022, MODEL2202160001)"
    ),
    dose_range     = "50 mg single oral dose of losartan potassium for PK calibration; 25, 50, and 100 mg oral daily doses for E-max k_block calibration",
    regions        = "South Korea (PK calibration cohorts); external BP comparison cohort from Turkey (Goktas et al. 2016)",
    notes          = paste(
      "Sample sizes from Figure 5 caption and Section 2.9; digitized",
      "mean concentration-time profiles in Supplementary Tables S6 and S7.",
      "Subjects with unknown ABCB1 genotype in Bae et al. 2011 were assumed",
      "GT/CT, and subjects with unknown CYP2C9 genotype in Shin et al. 2020",
      "were assumed CYP2C9*1/*1 (Section 3.2, Table 5)."
    )
  )

  ini({
    # Systemic disposition of losartan (parent) and E-3174 (active metabolite)
    lcl       <- log(43.859);  label("Apparent systemic clearance of losartan (L/h)")                                # Supplementary Table S9 CL_p = 43.859 L/h (SBML: 43.859069)
    lvc       <- log(13.173);  label("Apparent central volume of distribution of losartan (L)")                      # Supplementary Table S9 Vp_1 = 13.173 L (SBML: 13.173183)
    lvp       <- log(33.890);  label("Apparent peripheral volume of distribution of losartan (L)")                   # Supplementary Table S9 Vp_2 = 33.890 L (SBML: 33.890240)
    lq        <- log(134.072); label("Apparent intercompartmental clearance of losartan (L/h)")                      # Supplementary Table S9 Q = 134.072 L/h (SBML: 134.071598)
    lcl_e3174 <- log(6.374);   label("Apparent systemic clearance of E-3174 (L/h)")                                  # Supplementary Table S9 CL_m = 6.374 L/h (SBML: 6.373581)
    lvc_e3174 <- log(26.192);  label("Apparent central volume of distribution of E-3174 (L)")                        # Supplementary Table S9 Vm = 26.192 L (SBML: 26.191629)

    # Sinusoidal gastric pyloric valve emptying and intestinal/enterocyte transport
    lkst_amp                <- log(3.685);   label("Amplitude of sinusoidal gastric pyloric valve emptying rate (1/h)")          # Supplementary Table S9 a = 3.685 1/h (SBML: 3.684986)
    lkst_period             <- fixed(log(3.95)); label("Period of sinusoidal gastric pyloric valve cycle; from BioModels MODEL2504020001 (h)") # BioModels MODEL2504020001 b = 3.95 h (carried from Babaev 2024)
    lk_intestine_enterocyte <- log(12.663);  label("Rate constant of losartan absorption from intestine into enterocytes (1/h)") # Supplementary Table S9 k_int_ent = 12.663 1/h (SBML: 12.662786)
    lk_enterocyte_central   <- log(6.418);   label("Rate constant of losartan absorption from enterocytes into blood (1/h)")     # Supplementary Table S9 k_ent_cc = 6.418 1/h (SBML: 6.418052)
    lk_enterocyte_intestine <- log(151.485); label("ABCB1 enterocyte-to-intestine efflux rate constant for GG/CC reference (1/h)") # Section 3.3 k_ent_int GG/CC = 151.485 1/h

    # ABCB1 genotype effects on enterocyte-to-intestine efflux (log shifts vs GG/CC)
    e_abcb1_gtct_k_enterocyte_intestine <- log(101.800 / 151.485);   label("Log ratio of ABCB1 efflux rate for 2677GT/3435CT vs GG/CC (unitless)") # Section 3.3 k_ent_int GT/CT = 101.800 1/h
    e_abcb1_tttt_k_enterocyte_intestine <- log(1.431e-12 / 151.485); label("Log ratio of ABCB1 efflux rate for 2677TT/3435TT vs GG/CC (unitless)") # Section 3.3 k_ent_int TT/TT = 1.431e-12 1/h

    # Delayed CYP2C9 conversion of losartan to E-3174 and CYP2C9*3/*3 genotype shift
    lkmet            <- log(2.817);        label("CYP2C9 conversion rate constant of losartan to E-3174 for *1/*1 reference (1/h)") # Section 3.3 k_m CYP2C9*1/CYP2C9*1 = 2.817 1/h
    e_cyp2c9_pm_kmet <- log(0.039 / 2.817); label("Log ratio of CYP2C9 conversion rate for *3/*3 vs *1/*1 (unitless)")              # Section 3.3 k_m CYP2C9*3/CYP2C9*3 = 0.039 1/h
    ltlag_e3174      <- log(0.500);        label("Delay time before onset of CYP2C9 conversion of losartan to E-3174 (h)")          # Supplementary Table S9 T = 0.500 h (SBML: 0.500000)

    # E-max link from cumulative E-3174 AUC to AT1-receptor blocking activity k_block (Eq. 1)
    lemax  <- log(0.955);    label("Maximal AT1-receptor blocking activity k_block (unitless)")                 # Table 4 Emax = 0.955
    lauc50 <- log(5304.326); label("E-3174 AUC0-inf producing half-maximal AT1-receptor blockade (nmol*h/L)")   # Table 4 ED50 = 5304.326 nmol*h/L
    hill   <- 6.785;         label("Hill exponent of E-max relationship between E-3174 AUC0-inf and k_block (unitless)") # Table 4 alpha = 6.785

    # Deterministic optimization model; no residual error estimated by the source
    propSd       <- fixed(0); label("Proportional residual error for losartan; not published (fraction)") # Deterministic fit to digitized means
    propSd_e3174 <- fixed(0); label("Proportional residual error for E-3174; not published (fraction)")   # Deterministic fit to digitized means
  })

  model({
    # 1. Composite two-locus ABCB1 2677/3435 diplotype indicators (GG/CC = both 0)
    abcb1_gtct <- SNP_ABCB1_RS2032582_HET * SNP_ABCB1_RS1045642_HET
    abcb1_tttt <- SNP_ABCB1_RS2032582_HOM * SNP_ABCB1_RS1045642_HOM

    # 2. Structural parameters
    cl       <- exp(lcl)
    vc       <- exp(lvc)
    vp       <- exp(lvp)
    q        <- exp(lq)
    cl_e3174 <- exp(lcl_e3174)
    vc_e3174 <- exp(lvc_e3174)

    kst_amp                <- exp(lkst_amp)
    kst_period             <- exp(lkst_period)
    k_intestine_enterocyte <- exp(lk_intestine_enterocyte)
    k_enterocyte_central   <- exp(lk_enterocyte_central)
    k_enterocyte_intestine <- exp(
      lk_enterocyte_intestine +
        e_abcb1_gtct_k_enterocyte_intestine * abcb1_gtct +
        e_abcb1_tttt_k_enterocyte_intestine * abcb1_tttt
    )

    kmet       <- exp(lkmet + e_cyp2c9_pm_kmet * CYP2C9_PM)
    tlag_e3174 <- exp(ltlag_e3174)

    emax  <- exp(lemax)
    auc50 <- exp(lauc50)

    # 3. Micro-constants and time-dependent rate terms (Supplementary Tables S1 & S3)
    kel       <- cl / vc
    kel_e3174 <- cl_e3174 / vc_e3174
    k12       <- q / vc
    k21       <- q / vp

    kst          <- max(0, kst_amp * sin(2 * pi / kst_period * time))
    start_cyp2c9 <- ifelse(time > tlag_e3174, 1, 0)

    # 4. ODE system (Supplementary Table S1 reactions 1-9; amounts in nmol)
    d/dt(stomach)       <- -kst * stomach
    d/dt(intestine)     <-  kst * stomach - k_intestine_enterocyte * intestine + k_enterocyte_intestine * enterocyte
    d/dt(enterocyte)    <-  k_intestine_enterocyte * intestine - k_enterocyte_intestine * enterocyte - k_enterocyte_central * enterocyte
    d/dt(central)       <-  k_enterocyte_central * enterocyte - kel * central - k12 * central + k21 * peripheral1 - kmet * start_cyp2c9 * central
    d/dt(peripheral1)   <-  k12 * central - k21 * peripheral1
    d/dt(central_e3174) <-  kmet * start_cyp2c9 * central - kel_e3174 * central_e3174

    # 5. Oral dose unit conversion: mg losartan potassium (MW = 461.01 g/mol) -> nmol
    f(stomach) <- 1e6 / 461.01

    # 6. Observations (nmol/L = nM), cumulative E-3174 AUC, and Eq. 1 k_block
    Cc       <- central / vc
    Cc_e3174 <- central_e3174 / vc_e3174
    C_total  <- Cc + Cc_e3174

    d/dt(auc_central_e3174) <- Cc_e3174
    auc_e3174_pos <- max(auc_central_e3174, 0)
    k_block       <- emax * auc_e3174_pos^hill / (auc50^hill + auc_e3174_pos^hill)

    Cc       ~ prop(propSd)
    Cc_e3174 ~ prop(propSd_e3174)
  })
}
