Cha_2025_phage_invivo_qsp <- function() {
  description <- paste(
    "QSP. In vivo mouse extension of the Cha 2025 bacteriophage-bacteria",
    "cocktail model (MP-A, PP-A, PP-B) against multidrug-resistant",
    "Pseudomonas aeruginosa, calibrated to lung PKPD data from an acute",
    "pneumonia model in ICR mice. Extends the in vitro cocktail model",
    "(Cha_2025_phage_invitro_qsp) with two additional modules: (i) a",
    "two-compartment lung PK structure for each phage (central lung PA/PB/PC",
    "with first-order elimination kel and inter-compartmental transfer k12,",
    "k21 to a peripheral compartment PA2/PB2/PC2; Eqs 5-6), and (ii)",
    "saturable innate immune clearance of proliferating bacteria driven by a",
    "bacterial-burden-activated immune state I (Eqs 7-11). Sixteen bacterial",
    "ODEs (eight resistance genotypes x proliferating/dormant) + six phage PK",
    "ODEs + one immune ODE. Most bacterial parameters are retained from the",
    "in vitro fit; the proliferative capacity (10^8.79 CFU/mL), PP-A burst",
    "size (170) and wild-type PP-A infectivity (10^-7.67) were recalibrated,",
    "and phage clearance/transfer and immune parameters were calibrated to",
    "the in vivo data. Deterministic (hand-calibrated): no between-subject",
    "variability or residual error is reported. In vivo experiments dosed the",
    "MP-A + PP-A cocktail only; PP-B (PC) is retained for structural fidelity",
    "with the authors' model but was not administered or calibrated in vivo.",
    "Values are from the authors' rxode2 code in the Mendeley Data deposit",
    "(doi:10.17632/w9kd3tnmf3.1).",
    sep = " "
  )
  reference <- paste(
    "Cha JS, Kim K, You HJ, Kim D, Park HH, Heo S, Kim CO, Jin BH,",
    "Yong D, Chae D (2025). Model-informed development of bacteriophage",
    "therapy: bridging in vitro and in vivo efficacy against",
    "multidrug-resistant Pseudomonas aeruginosa. mSystems 10(12):e01384-25.",
    "doi:10.1128/msystems.01384-25. PMCID: PMC12710366.",
    "In vivo model structure: Results 'Model extension for in vivo",
    "conditions' (Eqs 5-11) and Supplementary Methods. Recalibrated and",
    "calibrated parameter values are from the authors' rxode2 code",
    "(code_r/phage_model_func_241023.r and code_r/immunity_and_cocktail.r)",
    "in the Mendeley Data deposit doi:10.17632/w9kd3tnmf3.1.",
    sep = " "
  )
  vignette <- "Cha_2025_phage_pseudomonas"

  units <- list(
    time = "h",
    dosing = "PFU/mL",
    concentration = "CFU/mL"
  )

  population <- list(
    species = "mouse (ICR, male and female, 5-7 weeks)",
    disease_state = paste(
      "acute pneumonia from intranasal P. aeruginosa 15-4; phages given",
      "intravenously (tail vein) 1-2 h after infection"
    ),
    dose_range = paste(
      "MP-A + PP-A cocktail 1e7, 1e9 or 1e11 PFU/mouse (low/moderate/high);",
      "lung volume assumed 1 mL"
    ),
    notes = paste(
      "Deterministic in vivo recalibration of the in vitro cocktail model.",
      "Immune function is represented by the magnitude of eps (immune kill",
      "rate); eps at its ini() value corresponds to a fully immunocompetent",
      "host, and the paper scales it from 0 (no immunity) to 100%. Phages:",
      "MP-A (Myoviridae), PP-A (Podoviridae); PP-B retained structurally but",
      "not dosed in vivo."
    )
  )

  # Mechanistic bacterial subpopulations (B<P|F>ijk: P proliferating, F
  # dormant; i,j,k = resistance to MP-A, PP-A, PP-B), phage central lung
  # titres (PA, PB, PC) and their peripheral PK compartments (PA2, PB2, PC2),
  # and the innate immune state (I).
  paper_specific_compartments <- c(
    "BP000",
    "BF000",
    "BP001",
    "BF001",
    "BP010",
    "BF010",
    "BP011",
    "BF011",
    "BP100",
    "BF100",
    "BP101",
    "BF101",
    "BP110",
    "BF110",
    "BP111",
    "BF111",
    "PA",
    "PA2",
    "PB",
    "PB2",
    "PC",
    "PC2",
    "I"
  )
  paper_specific_parameters <- c(
    "b50imm",
    "bacteria_0",
    "burst_mpa",
    "burst_ppa",
    "burst_ppb",
    "k_dormant_proliferating",
    "log10c",
    "log10kinfm_mpa",
    "log10kinfm_ppa",
    "log10kinfm_ppb",
    "log10kinfw_mpa",
    "log10kinfw_ppa",
    "log10kinfw_ppb",
    "coef_genotype_mmm",
    "coef_genotype_mmw",
    "coef_genotype_mwm",
    "coef_genotype_mww",
    "coef_genotype_wmm",
    "coef_genotype_wmw",
    "coef_genotype_wwm",
    "coef_genotype_www"
  )

  # Phages are dosed into the central lung titre compartments.
  dosing <- c("PA", "PB", "PC")

  compartmentData <- list(
    BP000 = list(
      analyte = "P. aeruginosa 15-4, genotype 000 (sensitive to all three phages), proliferating",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    BF000 = list(
      analyte = "P. aeruginosa 15-4, genotype 000 (sensitive to all three phages), dormant",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    BP001 = list(
      analyte = "P. aeruginosa 15-4, genotype 001 (resistant to PP-B), proliferating",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    BF001 = list(
      analyte = "P. aeruginosa 15-4, genotype 001 (resistant to PP-B), dormant",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    BP010 = list(
      analyte = "P. aeruginosa 15-4, genotype 010 (resistant to PP-A), proliferating",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    BF010 = list(
      analyte = "P. aeruginosa 15-4, genotype 010 (resistant to PP-A), dormant",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    BP011 = list(
      analyte = "P. aeruginosa 15-4, genotype 011 (resistant to PP-A+PP-B), proliferating",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    BF011 = list(
      analyte = "P. aeruginosa 15-4, genotype 011 (resistant to PP-A+PP-B), dormant",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    BP100 = list(
      analyte = "P. aeruginosa 15-4, genotype 100 (resistant to MP-A), proliferating",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    BF100 = list(
      analyte = "P. aeruginosa 15-4, genotype 100 (resistant to MP-A), dormant",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    BP101 = list(
      analyte = "P. aeruginosa 15-4, genotype 101 (resistant to MP-A+PP-B), proliferating",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    BF101 = list(
      analyte = "P. aeruginosa 15-4, genotype 101 (resistant to MP-A+PP-B), dormant",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    BP110 = list(
      analyte = "P. aeruginosa 15-4, genotype 110 (resistant to MP-A+PP-A), proliferating",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    BF110 = list(
      analyte = "P. aeruginosa 15-4, genotype 110 (resistant to MP-A+PP-A), dormant",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    BP111 = list(
      analyte = "P. aeruginosa 15-4, genotype 111 (resistant to MP-A+PP-A+PP-B), proliferating",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    BF111 = list(
      analyte = "P. aeruginosa 15-4, genotype 111 (resistant to MP-A+PP-A+PP-B), dormant",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    PA = list(
      analyte = "MP-A phage titre, central (lung) compartment",
      units = "PFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    PA2 = list(
      analyte = "MP-A phage titre, peripheral compartment",
      units = "PFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    PB = list(
      analyte = "PP-A phage titre, central (lung) compartment",
      units = "PFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    PB2 = list(
      analyte = "PP-A phage titre, peripheral compartment",
      units = "PFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    PC = list(
      analyte = "PP-B phage titre, central (lung) compartment",
      units = "PFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    PC2 = list(
      analyte = "PP-B phage titre, peripheral compartment",
      units = "PFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    I = list(analyte = "innate immune activity state", units = "unitless", specimen = "tissue", verified = TRUE)
  )

  ini({
    # ---- Host growth (in vitro values retained unless noted) -------------
    bacteria_0 <- fixed(0.01)
    label("Initial bacterial load B0, in OD600 units, x 2e8 gives CFU/mL (unitless)") # immunity_and_cocktail.r param_vivo['B0'] = 0.01
    kgrow <- fixed(0.854232123484738)
    label("Bacterial growth rate constant kgrowth (1/h)") # in vitro Table 1 kgrowth = 0.854
    kdeath <- fixed(0.0207353445269554)
    label("Bacterial death rate constant kdeath (1/h)") # in vitro Table 1 kdeath = 0.0207
    k_dormant_proliferating <- fixed(0.0307444034394272)
    label("Dormant-to-proliferating conversion rate constant kDP (1/h)") # in vitro Table 1 kDP = 0.0307
    log10c <- fixed(8.79)
    label("Log10 proliferative carrying capacity log10(C) (log10 CFU/mL)") # Eq text: recalibrated in vivo to 10^8.79 CFU/mL

    # ---- Phage-bacteria interaction (in vitro values unless recalibrated)-
    log10kinfw_mpa <- fixed(-7.78589137083722)
    label("Log10 adsorption rate of MP-A to sensitive bacteria (log10 mL/CFU/h)") # in vitro Table 1 = -7.79
    log10kinfw_ppa <- fixed(-7.67)
    label("Log10 adsorption rate of PP-A to sensitive bacteria (log10 mL/CFU/h)") # recalibrated in vivo (text) = -7.67
    log10kinfw_ppb <- fixed(-8.05909934592902)
    label("Log10 adsorption rate of PP-B to sensitive bacteria (log10 mL/CFU/h)") # in vitro Table 1 = -8.06
    log10kinfm_mpa <- fixed(-9.45889045087013)
    label("Log10 adsorption rate of MP-A to MP-A-resistant bacteria (log10 mL/CFU/h)") # in vitro Table 1 = -9.46
    log10kinfm_ppa <- fixed(-9.94816042032704)
    label("Log10 adsorption rate of PP-A to PP-A-resistant bacteria (log10 mL/CFU/h)") # in vitro Table 1 = -9.95
    log10kinfm_ppb <- fixed(-9.71495602755392)
    label("Log10 adsorption rate of PP-B to PP-B-resistant bacteria (log10 mL/CFU/h)") # in vitro Table 1 = -9.71

    burst_mpa <- fixed(29.1464598642364)
    label("Burst size of MP-A (virions/cell)") # in vitro Table 1 = 29.1
    burst_ppa <- fixed(170)
    label("Burst size of PP-A (virions/cell)") # recalibrated in vivo (text) = 170
    burst_ppb <- fixed(19.5071867052146)
    label("Burst size of PP-B (virions/cell)") # in vitro Table 1 = 19.5

    # ---- Subpopulation structure (logit coefficients, from in vitro) -----
    coef_genotype_www <- fixed(0)
    label("Logit coefficient, all-sensitive genotype, reference (unitless)") # in vitro Table 1 = 0 fixed
    coef_genotype_wwm <- fixed(-4.89892747057375)
    label("Logit coefficient, PP-B-resistant genotype (unitless)") # in vitro Table 1 = -4.9
    coef_genotype_wmw <- fixed(-7.81216273988249)
    label("Logit coefficient, PP-A-resistant genotype (unitless)") # in vitro Table 1 = -7.81
    coef_genotype_wmm <- fixed(-7.98297677819687)
    label("Logit coefficient, PP-A+PP-B-resistant genotype (unitless)") # in vitro Table 1 = -7.98
    coef_genotype_mww <- fixed(-6.83093459478167)
    label("Logit coefficient, MP-A-resistant genotype (unitless)") # in vitro Table 1 = -6.83
    coef_genotype_mwm <- fixed(-7.30874765879888)
    label("Logit coefficient, MP-A+PP-B-resistant genotype (unitless)") # in vitro Table 1 = -7.31
    coef_genotype_mmw <- fixed(-17.1200513745545)
    label("Logit coefficient, MP-A+PP-A-resistant genotype (unitless)") # in vitro Table 1 = -17.1
    coef_genotype_mmm <- fixed(-16.3142555665037)
    label("Logit coefficient, all-resistant genotype (unitless)") # in vitro Table 1 = -16.3

    # ---- Phage PK (two-compartment lung; calibrated to in vivo) ----------
    kel_MPA <- fixed(0.024)
    label("First-order lung elimination rate of MP-A (1/h)") # immunity_and_cocktail.r keA = 0.024 (lung t1/2 ~28.8 h)
    kel_PPA <- fixed(0.023)
    label("First-order lung elimination rate of PP-A (1/h)") # immunity_and_cocktail.r keB = 0.023 (lung t1/2 ~30.7 h)
    kel_PPB <- fixed(0)
    label("First-order lung elimination rate of PP-B (1/h)") # keC = 0 (PP-B not dosed in vivo)
    k12_MPA <- fixed(1)
    label("Central-to-peripheral transfer of MP-A (1/h)") # phage_model_func_241023.r k12A = 1
    k21_MPA <- fixed(0.01)
    label("Peripheral-to-central transfer of MP-A (1/h)") # phage_model_func_241023.r k21A = 0.01
    k12_PPA <- fixed(0.01)
    label("Central-to-peripheral transfer of PP-A (1/h)") # phage_model_func_241023.r k12B = 0.01
    k21_PPA <- fixed(0.1)
    label("Peripheral-to-central transfer of PP-A (1/h)") # phage_model_func_241023.r k21B = 0.1
    k12_PPB <- fixed(1)
    label("Central-to-peripheral transfer of PP-B (1/h)") # phage_model_func_241023.r k12C = 1
    k21_PPB <- fixed(0.1)
    label("Peripheral-to-central transfer of PP-B (1/h)") # phage_model_func_241023.r k21C = 0.1

    # ---- Innate immunity (Eq 11; calibrated to in vivo) ------------------
    ksyn_immune <- fixed(200)
    label("Immune activation rate constant alpha (mL/CFU/h)") # immunity_and_cocktail.r alpha = 200
    kdeg_immune <- fixed(1)
    label("Immune decay rate constant beta (1/h)") # phage_model_func_241023.r beta = 1
    kkill_immune <- fixed(5e-7)
    label("Immune-mediated bacterial kill rate constant epsilon, per immune unit (1/h)") # immunity_and_cocktail.r eps = 5e-7 (full immune function)
    km_kill_immune <- fixed(1e6)
    label("Half-saturation proliferating-bacteria load for immune kill B50 (CFU/mL)") # phage_model_func_241023.r log10B50 = 6
    b50imm <- fixed(1e5)
    label("Half-saturation proliferating-bacteria load for immune activation B50' (CFU/mL)") # phage_model_func_241023.r log10B50_2 = 5
  })
  model({
    C <- 10^log10c
    kinfW_MPA <- 10^log10kinfw_mpa
    kinfW_PPA <- 10^log10kinfw_ppa
    kinfW_PPB <- 10^log10kinfw_ppb
    kinfM_MPA <- 10^log10kinfm_mpa
    kinfM_PPA <- 10^log10kinfm_ppa
    kinfM_PPB <- 10^log10kinfm_ppb

    # Genotype fractions from the logit coefficients.
    e000 <- exp(coef_genotype_www)
    e001 <- exp(coef_genotype_wwm)
    e010 <- exp(coef_genotype_wmw)
    e011 <- exp(coef_genotype_wmm)
    e100 <- exp(coef_genotype_mww)
    e101 <- exp(coef_genotype_mwm)
    e110 <- exp(coef_genotype_mmw)
    e111 <- exp(coef_genotype_mmm)
    totfr <- e000 + e001 + e010 + e011 + e100 + e101 + e110 + e111
    fr000 <- e000 / totfr
    fr001 <- e001 / totfr
    fr010 <- e010 / totfr
    fr011 <- e011 / totfr
    fr100 <- e100 / totfr
    fr101 <- e101 / totfr
    fr110 <- e110 / totfr
    fr111 <- e111 / totfr

    BP0xx <- BP000 + BP001 + BP010 + BP011
    BP1xx <- BP100 + BP101 + BP110 + BP111
    BPx0x <- BP000 + BP001 + BP100 + BP101
    BPx1x <- BP010 + BP011 + BP110 + BP111
    BPxx0 <- BP000 + BP010 + BP100 + BP110
    BPxx1 <- BP001 + BP011 + BP101 + BP111
    # Total proliferating bacteria (drives immune activation and kill).
    BP <- BP0xx + BP1xx

    B <- BP000 + BF000 + BP001 + BF001 + BP010 + BF010 + BP011 + BF011 +
      BP100 + BF100 + BP101 + BF101 + BP110 + BF110 + BP111 + BF111

    kPD <- B / C
    # Saturable immune clearance factor applied to proliferating bacteria.
    immkill <- kkill_immune * I / (1 + BP / km_kill_immune)

    BP000(0) <- fr000 * bacteria_0 * 2e8
    BP001(0) <- fr001 * bacteria_0 * 2e8
    BP010(0) <- fr010 * bacteria_0 * 2e8
    BP011(0) <- fr011 * bacteria_0 * 2e8
    BP100(0) <- fr100 * bacteria_0 * 2e8
    BP101(0) <- fr101 * bacteria_0 * 2e8
    BP110(0) <- fr110 * bacteria_0 * 2e8
    BP111(0) <- fr111 * bacteria_0 * 2e8

    # ---- Bacterial dynamics (Eqs 7-10 generalised to 3 phages) -----------
    d/dt(BP000) <- kgrow * BP000 - kPD * BP000 + k_dormant_proliferating * BF000 - kdeath * BP000 - (kinfW_MPA * PA + kinfW_PPA * PB + kinfW_PPB * PC) * BP000 - immkill * BP000
    d/dt(BF000) <- kPD * BP000 - k_dormant_proliferating * BF000 - kdeath * BF000
    d/dt(BP001) <- kgrow * BP001 - kPD * BP001 + k_dormant_proliferating * BF001 - kdeath * BP001 - (kinfW_MPA * PA + kinfW_PPA * PB + kinfM_PPB * PC) * BP001 - immkill * BP001
    d/dt(BF001) <- kPD * BP001 - k_dormant_proliferating * BF001 - kdeath * BF001
    d/dt(BP010) <- kgrow * BP010 - kPD * BP010 + k_dormant_proliferating * BF010 - kdeath * BP010 - (kinfW_MPA * PA + kinfM_PPA * PB + kinfW_PPB * PC) * BP010 - immkill * BP010
    d/dt(BF010) <- kPD * BP010 - k_dormant_proliferating * BF010 - kdeath * BF010
    d/dt(BP011) <- kgrow * BP011 - kPD * BP011 + k_dormant_proliferating * BF011 - kdeath * BP011 - (kinfW_MPA * PA + kinfM_PPA * PB + kinfM_PPB * PC) * BP011 - immkill * BP011
    d/dt(BF011) <- kPD * BP011 - k_dormant_proliferating * BF011 - kdeath * BF011
    d/dt(BP100) <- kgrow * BP100 - kPD * BP100 + k_dormant_proliferating * BF100 - kdeath * BP100 - (kinfM_MPA * PA + kinfW_PPA * PB + kinfW_PPB * PC) * BP100 - immkill * BP100
    d/dt(BF100) <- kPD * BP100 - k_dormant_proliferating * BF100 - kdeath * BF100
    d/dt(BP101) <- kgrow * BP101 - kPD * BP101 + k_dormant_proliferating * BF101 - kdeath * BP101 - (kinfM_MPA * PA + kinfW_PPA * PB + kinfM_PPB * PC) * BP101 - immkill * BP101
    d/dt(BF101) <- kPD * BP101 - k_dormant_proliferating * BF101 - kdeath * BF101
    d/dt(BP110) <- kgrow * BP110 - kPD * BP110 + k_dormant_proliferating * BF110 - kdeath * BP110 - (kinfM_MPA * PA + kinfM_PPA * PB + kinfW_PPB * PC) * BP110 - immkill * BP110
    d/dt(BF110) <- kPD * BP110 - k_dormant_proliferating * BF110 - kdeath * BF110
    d/dt(BP111) <- kgrow * BP111 - kPD * BP111 + k_dormant_proliferating * BF111 - kdeath * BP111 - (kinfM_MPA * PA + kinfM_PPA * PB + kinfM_PPB * PC) * BP111 - immkill * BP111
    d/dt(BF111) <- kPD * BP111 - k_dormant_proliferating * BF111 - kdeath * BF111

    # ---- Phage PK (amplification + 2-compartment lung disposition) -------
    d/dt(PA) <- (burst_mpa - 1) * (kinfW_MPA * BP0xx + kinfM_MPA * BP1xx) * PA - kel_MPA * PA - (k12_MPA * PA - k21_MPA * PA2)
    d/dt(PA2) <- k12_MPA * PA - k21_MPA * PA2
    d/dt(PB) <- (burst_ppa - 1) * (kinfW_PPA * BPx0x + kinfM_PPA * BPx1x) * PB - kel_PPA * PB - (k12_PPA * PB - k21_PPA * PB2)
    d/dt(PB2) <- k12_PPA * PB - k21_PPA * PB2
    d/dt(PC) <- (burst_ppb - 1) * (kinfW_PPB * BPxx0 + kinfM_PPB * BPxx1) * PC - kel_PPB * PC - (k12_PPB * PC - k21_PPB * PC2)
    d/dt(PC2) <- k12_PPB * PC - k21_PPB * PC2

    # ---- Innate immunity (Eq 11) -----------------------------------------
    d/dt(I) <- ksyn_immune * BP / (1 + BP / b50imm) - kdeg_immune * I

    # ---- Observations ----------------------------------------------------
    Btot_CFU <- B
    log10Btot <- log10(B + 1)
  })
}
