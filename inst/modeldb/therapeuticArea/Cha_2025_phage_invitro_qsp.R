Cha_2025_phage_invitro_qsp <- function() {
  description <- paste(
    "QSP. In vitro bacteriophage-bacteria population-dynamics model of a",
    "three-phage cocktail (MP-A, PP-A, PP-B) against multidrug-resistant",
    "Pseudomonas aeruginosa strain 15-4 (Cha 2025). Extends the classical",
    "predator-prey model with (i) density-dependent switching between a",
    "proliferating, phage-sensitive state and a dormant, phage-refractory",
    "state, and (ii) partitioning of bacteria into the eight combinatorial",
    "genotypes defined by resistance (0 = sensitive, 1 = resistant) to each",
    "of the three phages. Sixteen bacterial ODEs (proliferating BP and",
    "dormant BF for each genotype) plus one ODE per phage. Phages infect",
    "proliferating bacteria with genotype-dependent adsorption rate",
    "constants (wild-type kinfW on sensitive, mutant kinfM on resistant",
    "subpopulations) and amplify with a burst size; dormant bacteria are",
    "phage-refractory. Nonlinear mixed-effects fit to 24 h, 96-well OD600",
    "kinetic assays across a wide MOI range (Monolix 2023R1); inter-plate",
    "variability on structural parameters, additive residual error on OD600",
    "(Btot). Parameter estimates are Table 1 / Table S1 and the authors'",
    "Monolix run pbi_all_240709_02 in the Mendeley Data deposit",
    "(doi:10.17632/w9kd3tnmf3.1).",
    sep = " "
  )
  reference <- paste(
    "Cha JS, Kim K, You HJ, Kim D, Park HH, Heo S, Kim CO, Jin BH,",
    "Yong D, Chae D (2025). Model-informed development of bacteriophage",
    "therapy: bridging in vitro and in vivo efficacy against",
    "multidrug-resistant Pseudomonas aeruginosa. mSystems 10(12):e01384-25.",
    "doi:10.1128/msystems.01384-25. PMCID: PMC12710366.",
    "Structural equations: Results 'In vitro cocktail model development'",
    "and Supplementary Methods; parameter estimates: Table 1 and Table S1.",
    "Model code (rxode2 and Monolix) is in the Mendeley Data deposit",
    "doi:10.17632/w9kd3tnmf3.1 (codes_used_for_analysis.zip); the fitted",
    "values are those of the Monolix run pbi_all_240709_02.",
    sep = " "
  )
  vignette <- "Cha_2025_phage_pseudomonas"

  units <- list(
    time = "h",
    dosing = "PFU/mL",
    concentration = "OD600"
  )

  population <- list(
    species = "in vitro (Pseudomonas aeruginosa strain 15-4)",
    disease_state = paste(
      "carbapenem-resistant (imipenem- and meropenem-resistant) clinical",
      "P. aeruginosa 15-4 from a pneumonia case"
    ),
    dose_range = paste(
      "96-well kinetic assays, starting inoculum 5.0e6 CFU/mL, phage MOI",
      "1e-7 to 1e2; independent 25 mL flask experiments used for validation"
    ),
    n_studies = 14,
    notes = paste(
      "Monolix 2023R1 non-linear mixed-effects fit; the random-effect level",
      "is the kinetic-assay experiment (inter-plate variability), not a",
      "human subject. Phages: MP-A (Myoviridae, LPS receptor), PP-A",
      "(Podoviridae, pilus receptor), PP-B (Podoviridae, LPS receptor)."
    )
  )

  # Every state is a mechanistic bacterial subpopulation or phage species;
  # none maps onto a canonical PK compartment. Bacterial states are named
  # B<P|F>ijk: P = proliferating (phage-sensitive), F = dormant
  # (phage-refractory); the digits i, j, k are resistance (0 = sensitive,
  # 1 = resistant) to MP-A, PP-A and PP-B respectively. PA, PB, PC are the
  # MP-A, PP-A and PP-B phage titres.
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
    "PB",
    "PC"
  )
  paper_specific_parameters <- c(
    "lbacteria_0",
    "lburst_mpa",
    "lburst_ppa",
    "lburst_ppb",
    "lk_dormant_proliferating",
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

  # Phages are given as dosing events into their titre compartments; the
  # bacterial subpopulations self-initialise from B0 and the genotype
  # fractions (set in model() via BPijk(0) <- ...).
  dosing <- c("PA", "PB", "PC")

  compartmentData <- list(
    BP000 = list(
      analyte = "P. aeruginosa 15-4, genotype 000 (sensitive to all three phages), proliferating",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    BF000 = list(
      analyte = "P. aeruginosa 15-4, genotype 000 (sensitive to all three phages), dormant",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    BP001 = list(
      analyte = "P. aeruginosa 15-4, genotype 001 (resistant to PP-B), proliferating",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    BF001 = list(
      analyte = "P. aeruginosa 15-4, genotype 001 (resistant to PP-B), dormant",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    BP010 = list(
      analyte = "P. aeruginosa 15-4, genotype 010 (resistant to PP-A), proliferating",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    BF010 = list(
      analyte = "P. aeruginosa 15-4, genotype 010 (resistant to PP-A), dormant",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    BP011 = list(
      analyte = "P. aeruginosa 15-4, genotype 011 (resistant to PP-A+PP-B), proliferating",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    BF011 = list(
      analyte = "P. aeruginosa 15-4, genotype 011 (resistant to PP-A+PP-B), dormant",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    BP100 = list(
      analyte = "P. aeruginosa 15-4, genotype 100 (resistant to MP-A), proliferating",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    BF100 = list(
      analyte = "P. aeruginosa 15-4, genotype 100 (resistant to MP-A), dormant",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    BP101 = list(
      analyte = "P. aeruginosa 15-4, genotype 101 (resistant to MP-A+PP-B), proliferating",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    BF101 = list(
      analyte = "P. aeruginosa 15-4, genotype 101 (resistant to MP-A+PP-B), dormant",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    BP110 = list(
      analyte = "P. aeruginosa 15-4, genotype 110 (resistant to MP-A+PP-A), proliferating",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    BF110 = list(
      analyte = "P. aeruginosa 15-4, genotype 110 (resistant to MP-A+PP-A), dormant",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    BP111 = list(
      analyte = "P. aeruginosa 15-4, genotype 111 (resistant to MP-A+PP-A+PP-B), proliferating",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    BF111 = list(
      analyte = "P. aeruginosa 15-4, genotype 111 (resistant to MP-A+PP-A+PP-B), dormant",
      units = "CFU/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    PA = list(analyte = "MP-A phage titre", units = "PFU/mL", specimen = "culture medium", verified = TRUE),
    PB = list(analyte = "PP-A phage titre", units = "PFU/mL", specimen = "culture medium", verified = TRUE),
    PC = list(analyte = "PP-B phage titre", units = "PFU/mL", specimen = "culture medium", verified = TRUE)
  )

  ini({
    # ---- Host growth (Table 1; fitted values from pbi_all_240709_02) -----
    # logNormal inter-plate variability -> log-transformed typical values.
    lbacteria_0 <- log(0.0162725491302306)
    label("Initial bacterial load B0, in OD600 units (unitless)") # Table 1 B0 = 0.0163 OD600
    lkgrow <- log(0.854232123484738)
    label("Bacterial growth rate constant kgrowth (1/h)") # Table 1 kgrowth = 0.854 /h
    lkdeath <- log(0.0207353445269554)
    label("Bacterial death rate constant kdeath (1/h)") # Table 1 kdeath = 0.0207 /h
    lk_dormant_proliferating <- log(0.0307444034394272)
    label("Dormant-to-proliferating conversion rate constant kDP (1/h)") # Table 1 kDP = 0.0307 /h
    # Proliferative capacity C = 10^log10C; normal inter-plate variability.
    log10c <- 7.81238480703625
    label("Log10 proliferative carrying capacity log10(C) (log10 CFU/mL)") # Table 1 log10(C) = 7.81

    # ---- Phage-bacteria interaction (Table 1) ----------------------------
    # Adsorption rate constants are reported log10-transformed (normal IIV);
    # kinf = 10^log10kinf (mL/CFU/h). W = wild-type (sensitive), M = mutant
    # (resistant) bacterial subpopulations.
    log10kinfw_mpa <- -7.78589137083722
    label("Log10 adsorption rate of MP-A to sensitive bacteria (log10 mL/CFU/h)") # Table 1 log10(kinf,W) MP-A = -7.79
    log10kinfw_ppa <- -7.25167127868978
    label("Log10 adsorption rate of PP-A to sensitive bacteria (log10 mL/CFU/h)") # Table 1 log10(kinf,W) PP-A = -7.25
    log10kinfw_ppb <- -8.05909934592902
    label("Log10 adsorption rate of PP-B to sensitive bacteria (log10 mL/CFU/h)") # Table 1 log10(kinf,W) PP-B = -8.06
    log10kinfm_mpa <- -9.45889045087013
    label("Log10 adsorption rate of MP-A to MP-A-resistant bacteria (log10 mL/CFU/h)") # Table 1 log10(kinf,M) MP-A = -9.46
    log10kinfm_ppa <- -9.94816042032704
    label("Log10 adsorption rate of PP-A to PP-A-resistant bacteria (log10 mL/CFU/h)") # Table 1 log10(kinf,M) PP-A = -9.95
    log10kinfm_ppb <- -9.71495602755392
    label("Log10 adsorption rate of PP-B to PP-B-resistant bacteria (log10 mL/CFU/h)") # Table 1 log10(kinf,M) PP-B = -9.71

    # Burst sizes (logNormal IIV) -> log-transformed typical values.
    lburst_mpa <- log(29.1464598642364)
    label("Burst size of MP-A (virions/cell)") # Table 1 burst MP-A = 29.1
    lburst_ppa <- log(20.4767773748774)
    label("Burst size of PP-A (virions/cell)") # Table 1 burst PP-A = 20.05
    lburst_ppb <- log(19.5071867052146)
    label("Burst size of PP-B (virions/cell)") # Table 1 burst PP-B = 19.5

    # ---- Subpopulation structure: logit coefficients phi_ijk (Table 1) ---
    # Genotype fraction fr_ijk = exp(phi_ijk) / sum_ijk exp(phi_ijk); the
    # all-sensitive reference phi_WWW is fixed to 0. Digits i,j,k = MP-A,
    # PP-A, PP-B resistance. Normal IIV.
    coef_genotype_www <- fixed(0)
    label("Logit coefficient, all-sensitive genotype, reference (unitless)") # Table 1 phi_WWW = 0 fixed
    coef_genotype_wwm <- -4.89892747057375
    label("Logit coefficient, PP-B-resistant genotype (unitless)") # Table 1 phi_WWM = -4.9
    coef_genotype_wmw <- -7.81216273988249
    label("Logit coefficient, PP-A-resistant genotype (unitless)") # Table 1 phi_WMW = -7.81
    coef_genotype_wmm <- -7.98297677819687
    label("Logit coefficient, PP-A+PP-B-resistant genotype (unitless)") # Table 1 phi_WMM = -7.98
    coef_genotype_mww <- -6.83093459478167
    label("Logit coefficient, MP-A-resistant genotype (unitless)") # Table 1 phi_MWW = -6.83
    coef_genotype_mwm <- -7.30874765879888
    label("Logit coefficient, MP-A+PP-B-resistant genotype (unitless)") # Table 1 phi_MWM = -7.31
    coef_genotype_mmw <- -17.1200513745545
    label("Logit coefficient, MP-A+PP-A-resistant genotype (unitless)") # Table 1 phi_MMW = -17.1
    coef_genotype_mmm <- -16.3142555665037
    label("Logit coefficient, all-resistant genotype (unitless)") # Table 1 phi_MMM = -16.3

    # ---- Inter-plate variability (Table S1 omega; SD on the (log-)scale) -
    # Correlated block (Table S1 correlation matrix): B0, kdeath, kgrowth,
    # kDP, log10C. Covariances = corr * sd_i * sd_j (verified positive
    # definite). Order matches the block LHS below.
    etalbacteria_0 + etalkdeath + etalkgrow + etalk_dp + etalog10c ~ c(
      0.7385279,
      -0.2586569, 1.667865,
      -0.09421491, 0.1349079, 0.09782959,
      -0.06639868, -0.3618424, 0.04597823, 2.016944,
      0.04789655, 0.1392665, -0.02695045, -0.2416646, 0.06427197
    )
    etalog10kinfw_mpa ~ 0.133719974815597^2 # Table S1 omega log10(kinf,W) MP-A = 0.134
    etalog10kinfw_ppa ~ 0.219994751701665^2 # Table S1 omega log10(kinf,W) PP-A = 0.220
    etalog10kinfw_ppb ~ 0.353274787695781^2 # Table S1 omega log10(kinf,W) PP-B = 0.353
    etalog10kinfm_mpa ~ 0.090534038946918^2 # Table S1 omega log10(kinf,M) MP-A = 0.0905
    etalog10kinfm_ppa ~ 0.310389352281922^2 # Table S1 omega log10(kinf,M) PP-A = 0.310
    etalog10kinfm_ppb ~ 0.440112966602469^2 # Table S1 omega log10(kinf,M) PP-B = 0.440
    etalburst_mpa ~ 0.491085606495588^2 # Table S1 omega burst MP-A = 0.491
    etalburst_ppa ~ 0.343768007486003^2 # Table S1 omega burst PP-A = 0.344
    etalburst_ppb ~ 0.903228389100154^2 # Table S1 omega burst PP-B = 0.903
    etacoef_genotype_wwm ~ 2.36782484273057^2 # Table S1 omega phi_WWM = 2.37
    etacoef_genotype_wmw ~ 1.9164508343591^2 # Table S1 omega phi_WMW = 1.92
    etacoef_genotype_wmm ~ 2.56667692382815^2 # Table S1 omega phi_WMM = 2.57
    etacoef_genotype_mww ~ 1.09664064560346^2 # Table S1 omega phi_MWW = 1.10
    etacoef_genotype_mwm ~ 3.3098299801767^2 # Table S1 omega phi_MWM = 3.31
    etacoef_genotype_mmw ~ 5.59233261124431^2 # Table S1 omega phi_MMW = 5.59
    etacoef_genotype_mmm ~ 5.92650191436581^2 # Table S1 omega phi_MMM = 5.93

    # ---- Residual error (additive on OD600; Table S1) --------------------
    addSd <- 0.0262911217564601
    label("Additive residual error on the OD600 readout (unitless)") # Table S1 err_a = 0.0263
  })
  model({
    # ---- Individual parameters -------------------------------------------
    bacteria_0 <- exp(lbacteria_0 + etalbacteria_0)
    kgrow <- exp(lkgrow + etalkgrow)
    kdeath <- exp(lkdeath + etalkdeath)
    kDP <- exp(lk_dormant_proliferating + etalk_dp)
    C <- 10^(log10c + etalog10c)

    kinfW_MPA <- 10^(log10kinfw_mpa + etalog10kinfw_mpa)
    kinfW_PPA <- 10^(log10kinfw_ppa + etalog10kinfw_ppa)
    kinfW_PPB <- 10^(log10kinfw_ppb + etalog10kinfw_ppb)
    kinfM_MPA <- 10^(log10kinfm_mpa + etalog10kinfm_mpa)
    kinfM_PPA <- 10^(log10kinfm_ppa + etalog10kinfm_ppa)
    kinfM_PPB <- 10^(log10kinfm_ppb + etalog10kinfm_ppb)

    burst_MPA <- exp(lburst_mpa + etalburst_mpa)
    burst_PPA <- exp(lburst_ppa + etalburst_ppa)
    burst_PPB <- exp(lburst_ppb + etalburst_ppb)

    # Genotype fractions from the logit coefficients.
    e000 <- exp(coef_genotype_www)
    e001 <- exp(coef_genotype_wwm + etacoef_genotype_wwm)
    e010 <- exp(coef_genotype_wmw + etacoef_genotype_wmw)
    e011 <- exp(coef_genotype_wmm + etacoef_genotype_wmm)
    e100 <- exp(coef_genotype_mww + etacoef_genotype_mww)
    e101 <- exp(coef_genotype_mwm + etacoef_genotype_mwm)
    e110 <- exp(coef_genotype_mmw + etacoef_genotype_mmw)
    e111 <- exp(coef_genotype_mmm + etacoef_genotype_mmm)
    totfr <- e000 + e001 + e010 + e011 + e100 + e101 + e110 + e111
    fr000 <- e000 / totfr
    fr001 <- e001 / totfr
    fr010 <- e010 / totfr
    fr011 <- e011 / totfr
    fr100 <- e100 / totfr
    fr101 <- e101 / totfr
    fr110 <- e110 / totfr
    fr111 <- e111 / totfr

    # ---- Derived population sums (proliferating bacteria by resistance) --
    # i-index (MP-A): BP0xx sensitive, BP1xx resistant; etc.
    BP0xx <- BP000 + BP001 + BP010 + BP011
    BP1xx <- BP100 + BP101 + BP110 + BP111
    BPx0x <- BP000 + BP001 + BP100 + BP101
    BPx1x <- BP010 + BP011 + BP110 + BP111
    BPxx0 <- BP000 + BP010 + BP100 + BP110
    BPxx1 <- BP001 + BP011 + BP101 + BP111

    B <- BP000 + BF000 + BP001 + BF001 + BP010 + BF010 + BP011 + BF011 +
      BP100 + BF100 + BP101 + BF101 + BP110 + BF110 + BP111 + BF111

    # Density-dependent proliferating-to-dormant rate (kPD in the paper).
    kPD <- B / C

    # ---- Initial conditions (self-initialising bacteria) -----------------
    # All bacteria start proliferating (dormant fraction 0), partitioned by
    # genotype fraction; 2e8 CFU/mL per OD600 unit.
    BP000(0) <- fr000 * bacteria_0 * 2e8
    BP001(0) <- fr001 * bacteria_0 * 2e8
    BP010(0) <- fr010 * bacteria_0 * 2e8
    BP011(0) <- fr011 * bacteria_0 * 2e8
    BP100(0) <- fr100 * bacteria_0 * 2e8
    BP101(0) <- fr101 * bacteria_0 * 2e8
    BP110(0) <- fr110 * bacteria_0 * 2e8
    BP111(0) <- fr111 * bacteria_0 * 2e8

    # ---- Bacterial dynamics (Eqs 1-4 generalised to 3 phages) ------------
    d/dt(BP000) <- kgrow * BP000 - kPD * BP000 + kDP * BF000 - kdeath * BP000 - (kinfW_MPA * PA + kinfW_PPA * PB + kinfW_PPB * PC) * BP000
    d/dt(BF000) <- kPD * BP000 - kDP * BF000 - kdeath * BF000
    d/dt(BP001) <- kgrow * BP001 - kPD * BP001 + kDP * BF001 - kdeath * BP001 - (kinfW_MPA * PA + kinfW_PPA * PB + kinfM_PPB * PC) * BP001
    d/dt(BF001) <- kPD * BP001 - kDP * BF001 - kdeath * BF001
    d/dt(BP010) <- kgrow * BP010 - kPD * BP010 + kDP * BF010 - kdeath * BP010 - (kinfW_MPA * PA + kinfM_PPA * PB + kinfW_PPB * PC) * BP010
    d/dt(BF010) <- kPD * BP010 - kDP * BF010 - kdeath * BF010
    d/dt(BP011) <- kgrow * BP011 - kPD * BP011 + kDP * BF011 - kdeath * BP011 - (kinfW_MPA * PA + kinfM_PPA * PB + kinfM_PPB * PC) * BP011
    d/dt(BF011) <- kPD * BP011 - kDP * BF011 - kdeath * BF011
    d/dt(BP100) <- kgrow * BP100 - kPD * BP100 + kDP * BF100 - kdeath * BP100 - (kinfM_MPA * PA + kinfW_PPA * PB + kinfW_PPB * PC) * BP100
    d/dt(BF100) <- kPD * BP100 - kDP * BF100 - kdeath * BF100
    d/dt(BP101) <- kgrow * BP101 - kPD * BP101 + kDP * BF101 - kdeath * BP101 - (kinfM_MPA * PA + kinfW_PPA * PB + kinfM_PPB * PC) * BP101
    d/dt(BF101) <- kPD * BP101 - kDP * BF101 - kdeath * BF101
    d/dt(BP110) <- kgrow * BP110 - kPD * BP110 + kDP * BF110 - kdeath * BP110 - (kinfM_MPA * PA + kinfM_PPA * PB + kinfW_PPB * PC) * BP110
    d/dt(BF110) <- kPD * BP110 - kDP * BF110 - kdeath * BF110
    d/dt(BP111) <- kgrow * BP111 - kPD * BP111 + kDP * BF111 - kdeath * BP111 - (kinfM_MPA * PA + kinfM_PPA * PB + kinfM_PPB * PC) * BP111
    d/dt(BF111) <- kPD * BP111 - kDP * BF111 - kdeath * BF111

    # ---- Phage dynamics (amplification on proliferating bacteria) --------
    d/dt(PA) <- (burst_MPA - 1) * (kinfW_MPA * BP0xx + kinfM_MPA * BP1xx) * PA
    d/dt(PB) <- (burst_PPA - 1) * (kinfW_PPA * BPx0x + kinfM_PPA * BPx1x) * PB
    d/dt(PC) <- (burst_PPB - 1) * (kinfW_PPB * BPxx0 + kinfM_PPB * BPxx1) * PC

    # ---- Observation: total bacterial density in OD600 -------------------
    Btot <- B / 2e8
    Btot ~ add(addSd)
  })
}
