Hallow_2024_endothelin1_qsp <- function() {
  description <- paste(
    "QSP. Mechanistic two-compartment model of endogenous Big ET-1 and",
    "endothelin-1 (ET-1) kinetics with quasi-equilibrium ETA/ETB receptor",
    "binding, receptor-mediated internalization clearance, and competitive",
    "selective or non-selective ETA/ETB antagonism in healthy human subjects",
    "(Hallow 2024). Tracks Big ET-1, total unlabeled ET-1 in plasma and",
    "tissue, optional radiolabeled ET-1 tracer in plasma and tissue (for",
    "radiotracer clearance studies), and a tissue-equilibration state for",
    "antagonist delivery. Study-specific ECE concentrations from simultaneous",
    "calibration (Hunter 2017 default 98 nmol/L; Parker 1999 162.6 nmol/L and",
    "Kaasjager 1997 27 nmol/L via STUDY_PARKER1999 and STUDY_KAASJAGER1997",
    "switches) are encoded inside the model, with endogenous Big ET-1",
    "production, baseline free tissue ET-1, and total tissue receptor density",
    "derived dynamically from steady-state constraints. Deterministic: no IIV",
    "or residual error reported. Time in min, amounts in pmol, ET-1/Big ET-1",
    "and receptor concentrations in pmol/L, antagonist concentration and",
    "affinities (Kia, Kib) in nmol/L.",
    sep = " "
  )
  reference <- paste(
    "Hallow KM, Greasley PJ, Heerspink HJL, Yu H (2024).",
    "Kinetics of endothelin-1 and effect selective ETA antagonism on ETB",
    "activation: a mathematical modeling analysis.",
    "Front Pharmacol 15:1332388. doi:10.3389/fphar.2024.1332388.",
    "PMID: 39664514. PMCID: PMC11632605.",
    "Structural ODE formulation and steady-state constraints verified against",
    "the authors' published RxODE code",
    "(https://github.com/hallowkm/endothelin-kinetics; the Bitbucket URL in",
    "Section 2.7 returns HTTP 410).",
    sep = " "
  )
  vignette <- "Hallow_2024_endothelin1_qsp"

  units <- list(time = "min", dosing = "pmol", concentration = "pmol/L")

  paper_specific_compartments <- c(
    "big_et",
    "et1_t_total",
    "et1_p_total",
    "et1_p_lab_total",
    "et1_t_lab_total",
    "era_t"
  )
  paper_specific_parameters <- c(
    "biget0",
    "ece_hunter",
    "ece_kaasjager",
    "ece_parker",
    "et1_p0",
    "f_etb_receptor_plasma",
    "f_etb_receptor_tissue",
    "k_era_t",
    "ki_antagonist_eta_receptor",
    "ki_antagonist_etb_receptor",
    "receptor_p_total"
  )

  # Infusions enter big_et (Hunter 2017 Big ET-1), et1_tot_p (Kaasjager 1997
  # and Bohm 2003 unlabeled ET-1), or et1_tot_p_lab (Parker 1999 tracer ET-1).
  dosing <- c("big_et", "et1_p_total", "et1_p_lab_total")

  covariateData <- list(
    CP_ENDOTHELIN_RECEPTOR_ANTAGONIST_NM = list(
      description = "Instantaneous plasma concentration of a competitive endothelin receptor antagonist",
      units = "nmol/L",
      type = "continuous",
      notes = paste(
        "Time-varying or constant plasma concentration of a competitive ETA/ETB",
        "antagonist (0 = no antagonist). Enters [I]/Kia and [I]/Kib directly in",
        "plasma and drives the tissue equilibration state era_t (rate k_era_t).",
        "Pair with drug-specific kia and kib (nmol/L) in ini().",
        "Reference as the source reports it: 0.",
        sep = " "
      ),
      source_name = "I"
    ),
    STUDY_PARKER1999 = list(
      description = "1 = Parker 1999 radiolabeled ET-1 bolus study ([ECE] = 162.6 nmol/L); 0 = Hunter 2017 default (98 nmol/L).",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Subject-level (time-fixed). Mutually exclusive with STUDY_KAASJAGER1997; selects Parker 1999 [ECE] from Table 1.",
      source_name = "Parker"
    ),
    STUDY_KAASJAGER1997 = list(
      description = "1 = Kaasjager 1997 graded ET-1 infusion study ([ECE] = 27 nmol/L); 0 = Hunter 2017 default (98 nmol/L).",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Subject-level (time-fixed). Mutually exclusive with STUDY_PARKER1999; selects Kaasjager 1997 [ECE] from Table 1.",
      source_name = "Kaasjager"
    )
  )

  compartmentData <- list(
    big_et = list(
      analyte = "Big endothelin-1 (Big ET-1)",
      units = "pmol",
      specimen = "tissue",
      verified = TRUE
    ),
    et1_t_total = list(
      analyte = "endothelin-1 (unlabeled, total free plus ETA/ETB-bound)",
      units = "pmol",
      specimen = "tissue",
      verified = TRUE
    ),
    et1_p_total = list(
      analyte = "endothelin-1 (unlabeled, total free plus ETA/ETB-bound)",
      units = "pmol",
      specimen = "plasma",
      verified = TRUE
    ),
    et1_p_lab_total = list(
      analyte = "radiolabeled endothelin-1 (total free plus ETA/ETB-bound)",
      units = "pmol",
      specimen = "plasma",
      verified = TRUE
    ),
    et1_t_lab_total = list(
      analyte = "radiolabeled endothelin-1 (total free plus ETA/ETB-bound)",
      units = "pmol",
      specimen = "tissue",
      verified = TRUE
    ),
    era_t = list(
      analyte = "endothelin receptor antagonist",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 27L,
    n_studies = 4L,
    disease_state = "healthy volunteers",
    dose_range = paste(
      "Parker 1999 (N=5): trace radiolabeled ET-1 5-min IV bolus;",
      "Kaasjager 1997 (N=6): ET-1 IV 0.5, 1.0, 2.0 ng/kg/min (60 min each);",
      "Hunter 2017 (N=10): Big ET-1 IV 0.75, 15, 300 pmol/min (30 min each);",
      "Bohm 2003 validation (N=6 healthy men): saline, BQ123 (2.5-5 nmol/kg/min",
      "for 50 min), or BQ788 (4 nmol/kg/min for 15 min) plus ET-1 IV 4 pmol/kg/min",
      "from 30 to 50 min",
      sep = " "
    ),
    notes = paste(
      "Calibration pooled 21 healthy subjects across three published infusion studies",
      "(Section 2.2) and external validation used 6 healthy male subjects from Bohm et al.",
      "(2003) (Section 2.5). Section 3.3.2 notes that nearly all data were collected in",
      "males; age and weight tables are not reported in Hallow 2024 (calibration and",
      "validation scripts use 77 kg for weight-based ET-1 infusions).",
      sep = " "
    )
  )

  ini({
    # Literature baseline and kinetic constants (Table 1; calcNomParams.R)
    biget0 <- fixed(0.93); label("Baseline plasma Big ET-1 concentration, Miyauchi 2012 (pmol/L)") # Table 1 row 'BigET(0)' = 0.93 pmol/L, source Miyauchi et al. (2012)
    et1_p0 <- fixed(3.2); label("Baseline free plasma ET-1 concentration, Kaasjager 1997 (pmol/L)") # Table 1 row '[ET1]p(0)' = 3.2 pmol/L, source Kaasjager et al. (1997)
    kcat_km <- fixed(2.64e-4); label("ECE catalytic efficiency Kcat/Km, Schweizer 1997 (L/min/pmol)") # Table 1 row 'Kcat/Km' = 2.64e-4 L/min/pmol, source Schweizer et al. (1997)
    kd <- fixed(400); label("ET-1 dissociation constant for ETA and ETB receptors, Bacon 1996 (pmol/L)") # Table 1 row 'Kd' = 400 pmol/L, source Bacon et al. (1996)

    # Estimated structural volumes and distribution/internalization rates (Table 1)
    lvc <- log(81.6); label("Central plasma compartment volume Vp (L)") # Table 1 row 'Vp' = 81.6 L (1.1% RSE), estimated; V_cent in modelfile.R
    lvp <- log(2.64); label("Tissue compartment volume Vt and Big ET-1 volume (L)") # Table 1 row 'Vt' = 2.64 L (7% RSE), estimated; V_peri and V_bigET in modelfile.R
    lk12 <- log(0.87); label("ET-1 distribution rate constant from plasma to tissue Kpt (1/min)") # Table 1 row 'Kpt' = 0.87 /min (18.5% RSE), estimated; K_ET1_cp in modelfile.R
    lk21 <- log(0.98); label("ET-1 distribution rate constant from tissue to plasma Ktp (1/min)") # Table 1 row 'Ktp' = 0.98 /min (2.3% RSE), estimated; K_ET1_pc in modelfile.R
    kint <- 0.0095; label("Receptor-ligand complex internalization rate constant Kint (1/min)") # Table 1 row 'Kint' = 0.0095 (0.4% RSE), estimated; Table 1 prints 'pmol/min' in error, calcNomParams.R confirms 1/min

    # Estimated study-specific ECE concentrations (Table 1; Section 3.1)
    ece_hunter <- 98; label("Endothelin converting enzyme concentration, Hunter 2017 reference (nmol/L)") # Table 1 row '[ECE]' Hunter = 98 nmol/L (4.6% RSE), estimated; default
    ece_parker <- 162.6; label("Endothelin converting enzyme concentration, Parker 1999 study (nmol/L)") # Table 1 row '[ECE]' Parker = 162.6 nmol/L (2.5% RSE), estimated
    ece_kaasjager <- 27; label("Endothelin converting enzyme concentration, Kaasjager 1997 study (nmol/L)") # Table 1 row '[ECE]' Kaasjager = 27 nmol/L (10.7% RSE), estimated

    # Estimated plasma receptor density and ETB subtype fractions (Table 1)
    receptor_p_total <- 460; label("Total ETA plus ETB receptor concentration in plasma Rtot,p (pmol/L)") # Table 1 row 'Rtot,p' = 460 pmol/L (1.2% RSE), estimated; Rtot_cent in modelfile.R
    f_etb_receptor_tissue <- 0.65; label("Fraction of tissue receptors that are ETB, fB,t (fraction)") # Table 1 row 'fB,t' = 0.65 (11% RSE), estimated; ETB_internalization_fraction in modelfile.R
    f_etb_receptor_plasma <- 0.8; label("Fraction of plasma receptors that are ETB, fB,c (fraction)") # Table 1 row 'fB,c' = 0.8 (15% RSE), estimated; ETB_internalization_fraction_cent in modelfile.R

    # Antagonist affinities and tissue equilibration delay (Sections 2.4, 2.5, 3.3.1; calcNomParams.R)
    ki_antagonist_eta_receptor <- fixed(1); label("Antagonist dissociation constant for ETA receptor Kia (nmol/L)") # Section 3.3.1 and calcNomParams.R default Kia = 1 nmol/L; override per drug (BQ123 0.78, BQ788 1000)
    ki_antagonist_etb_receptor <- fixed(1); label("Antagonist dissociation constant for ETB receptor Kib (nmol/L)") # calcNomParams.R default Kib = 1 nmol/L; override per drug (BQ123 24300, BQ788 9.8)
    k_era_t <- fixed(1); label("First-order antagonist equilibration rate constant into tissue C_Ib_peri (1/min)") # calcNomParams.R and validationplots.R default C_Ib_peri = 1 /min (0.05 /min for delayed BQ788 arm in Figure 3A)
  })

  model({
    # 1. Back-transformed structural parameters and study-specific [ECE] switch
    vc <- exp(lvc)
    vp <- exp(lvp)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    ece_nm <- ece_hunter +
      STUDY_PARKER1999 * (ece_parker - ece_hunter) +
      STUDY_KAASJAGER1997 * (ece_kaasjager - ece_hunter)
    ece_pm <- ece_nm * 1000

    # 2. Steady-state constraints (Eqs 10-12 and calcNomParams.R)
    # Intercompartmental flows (L/min) and plasma internalization capacity (pmol/min)
    q_pt <- k12 * vc
    q_tp <- k21 * vp
    qint_p <- kint * receptor_p_total * vc

    # Endogenous Big ET-1 production rate (pmol/min; Eq 10)
    prod_biget <- ece_pm * kcat_km * biget0 * vp

    # Baseline free tissue ET-1 concentration (pmol/L; Eq 11)
    et1_t0 <- (qint_p * (et1_p0 / (kd + et1_p0)) + q_pt * et1_p0) / q_tp

    # Baseline tissue internalization capacity (pmol/min) and total receptor density (pmol/L; Eq 12)
    qint_t <- (prod_biget - q_tp * et1_t0 + q_pt * et1_p0) / (et1_t0 / (kd + et1_t0))
    receptor_t_total <- qint_t / (kint * vp)

    # Constant receptor subtype concentrations (pmol/L; Eqs 13-14)
    eta_p_total <- (1 - f_etb_receptor_plasma) * receptor_p_total
    etb_p_total <- f_etb_receptor_plasma * receptor_p_total
    eta_t_total <- (1 - f_etb_receptor_tissue) * receptor_t_total
    etb_t_total <- f_etb_receptor_tissue * receptor_t_total

    # Baseline bound complexes and total (free + bound) ET-1 concentrations (pmol/L; Eqs 2, 15-16)
    et1_eta_p0 <- eta_p_total * et1_p0 / (kd + et1_p0)
    et1_etb_p0 <- etb_p_total * et1_p0 / (kd + et1_p0)
    et1_p_total0 <- et1_p0 + et1_eta_p0 + et1_etb_p0

    et1_eta_t0 <- eta_t_total * et1_t0 / (kd + et1_t0)
    et1_etb_t0 <- etb_t_total * et1_t0 / (kd + et1_t0)
    et1_t_total0 <- et1_t0 + et1_eta_t0 + et1_etb_t0

    # 3. Initial conditions (amounts in pmol; era_t in nmol/L)
    big_et(0) <- biget0 * vp
    et1_t_total(0) <- et1_t_total0 * vp
    et1_p_total(0) <- et1_p_total0 * vc
    et1_p_lab_total(0) <- 0
    et1_t_lab_total(0) <- 0
    era_t(0) <- 0

    # 4. State concentrations (pmol/L) and unlabeled/labeled split
    c_biget <- big_et / vp
    c_et1_t_total <- et1_t_total / vp
    c_et1_p_total <- et1_p_total / vc
    c_et1_t_lab_total <- et1_t_lab_total / vp
    c_et1_p_lab_total <- et1_p_lab_total / vc

    c_et1_p_comb_total <- c_et1_p_total + c_et1_p_lab_total
    c_et1_t_comb_total <- c_et1_t_total + c_et1_t_lab_total

    if (c_et1_p_comb_total > 0) {
      frac_lab_p <- c_et1_p_lab_total / c_et1_p_comb_total
    } else {
      frac_lab_p <- 0
    }
    if (c_et1_t_comb_total > 0) {
      frac_lab_t <- c_et1_t_lab_total / c_et1_t_comb_total
    } else {
      frac_lab_t <- 0
    }

    # 5. Quasi-equilibrium free ET-1 via analytical cubic (Supplement Eq A16; modelfile.R)
    # One Newton-Raphson polish step on strictly monotonic Eq A15 prevents cancellation
    # at extreme antagonist concentrations (e.g. Conc/Ki = 1e5).
    i_p <- CP_ENDOTHELIN_RECEPTOR_ANTAGONIST_NM
    i_t <- era_t

    ka_eff_t <- kd * (1 + i_t / ki_antagonist_eta_receptor)
    kb_eff_t <- kd * (1 + i_t / ki_antagonist_etb_receptor)
    b_t <- ka_eff_t + kb_eff_t + eta_t_total + etb_t_total - c_et1_t_comb_total
    c_t <- ka_eff_t * kb_eff_t + eta_t_total * kb_eff_t + etb_t_total * ka_eff_t -
      c_et1_t_comb_total * (ka_eff_t + kb_eff_t)
    d_t <- -c_et1_t_comb_total * ka_eff_t * kb_eff_t
    term1_t <- (-b_t^3) / 27 + b_t * c_t / 6 - d_t / 2
    term2_t <- c_t / 3 - (b_t^2) / 9
    y_t <- sqrt(abs(term1_t^2 + term2_t^3))
    r_t <- sqrt(term1_t^2 + y_t^2)
    theta_t <- atan2(y_t, term1_t)
    et1_t_raw <- max(0, 2 * (r_t^(1 / 3)) * cos(theta_t / 3) - b_t / 3)
    f_t <- et1_t_raw + eta_t_total * et1_t_raw / (ka_eff_t + et1_t_raw) +
      etb_t_total * et1_t_raw / (kb_eff_t + et1_t_raw) - c_et1_t_comb_total
    df_t <- 1 + eta_t_total * ka_eff_t / (ka_eff_t + et1_t_raw)^2 +
      etb_t_total * kb_eff_t / (kb_eff_t + et1_t_raw)^2
    et1_t_comb <- max(0, et1_t_raw - f_t / df_t)

    ka_eff_p <- kd * (1 + i_p / ki_antagonist_eta_receptor)
    kb_eff_p <- kd * (1 + i_p / ki_antagonist_etb_receptor)
    b_p <- ka_eff_p + kb_eff_p + eta_p_total + etb_p_total - c_et1_p_comb_total
    c_p <- ka_eff_p * kb_eff_p + eta_p_total * kb_eff_p + etb_p_total * ka_eff_p -
      c_et1_p_comb_total * (ka_eff_p + kb_eff_p)
    d_p <- -c_et1_p_comb_total * ka_eff_p * kb_eff_p
    term1_p <- (-b_p^3) / 27 + b_p * c_p / 6 - d_p / 2
    term2_p <- c_p / 3 - (b_p^2) / 9
    y_p <- sqrt(abs(term1_p^2 + term2_p^3))
    r_p <- sqrt(term1_p^2 + y_p^2)
    theta_p <- atan2(y_p, term1_p)
    et1_p_raw <- max(0, 2 * (r_p^(1 / 3)) * cos(theta_p / 3) - b_p / 3)
    f_p <- et1_p_raw + eta_p_total * et1_p_raw / (ka_eff_p + et1_p_raw) +
      etb_p_total * et1_p_raw / (kb_eff_p + et1_p_raw) - c_et1_p_comb_total
    df_p <- 1 + eta_p_total * ka_eff_p / (ka_eff_p + et1_p_raw)^2 +
      etb_p_total * kb_eff_p / (kb_eff_p + et1_p_raw)^2
    et1_p_comb <- max(0, et1_p_raw - f_p / df_p)

    # 6. Unlabeled and radiolabeled free ET-1 and receptor-bound complexes (Eqs 19-20)
    Cc <- et1_p_comb * (1 - frac_lab_p)
    et1_p_lab <- et1_p_comb * frac_lab_p
    et1_t <- et1_t_comb * (1 - frac_lab_t)
    et1_t_lab <- et1_t_comb * frac_lab_t

    eta_p_frac_bound <- et1_p_comb / (ka_eff_p + et1_p_comb)
    etb_p_frac_bound <- et1_p_comb / (kb_eff_p + et1_p_comb)
    eta_t_frac_bound <- et1_t_comb / (ka_eff_t + et1_t_comb)
    etb_t_frac_bound <- et1_t_comb / (kb_eff_t + et1_t_comb)

    et1_eta_p <- eta_p_total * eta_p_frac_bound * (1 - frac_lab_p)
    et1_etb_p <- etb_p_total * etb_p_frac_bound * (1 - frac_lab_p)
    et1_eta_t <- eta_t_total * eta_t_frac_bound * (1 - frac_lab_t)
    et1_etb_t <- etb_t_total * etb_t_frac_bound * (1 - frac_lab_t)

    # 7. Mass fluxes (pmol/min) and ODE system (Eqs 1, 17, 18; modelfile.R)
    et1_prod_from_biget <- kcat_km * c_biget * ece_pm * vp
    et1_dist <- -q_tp * et1_t + q_pt * Cc
    et1_dist_lab <- -q_tp * et1_t_lab + q_pt * et1_p_lab

    qint_b_t <- qint_t * f_etb_receptor_tissue
    qint_a_t <- qint_t * (1 - f_etb_receptor_tissue)
    qint_b_p <- qint_p * f_etb_receptor_plasma
    qint_a_p <- qint_p * (1 - f_etb_receptor_plasma)

    et1_etb_int_t <- qint_b_t * etb_t_frac_bound * (1 - frac_lab_t)
    et1_etb_int_t_lab <- qint_b_t * etb_t_frac_bound * frac_lab_t
    et1_eta_int_t <- qint_a_t * eta_t_frac_bound * (1 - frac_lab_t)
    et1_eta_int_t_lab <- qint_a_t * eta_t_frac_bound * frac_lab_t

    et1_etb_int_p <- qint_b_p * etb_p_frac_bound * (1 - frac_lab_p)
    et1_etb_int_p_lab <- qint_b_p * etb_p_frac_bound * frac_lab_p
    et1_eta_int_p <- qint_a_p * eta_p_frac_bound * (1 - frac_lab_p)
    et1_eta_int_p_lab <- qint_a_p * eta_p_frac_bound * frac_lab_p

    d/dt(big_et) <- prod_biget - et1_prod_from_biget
    d/dt(et1_t_total) <- et1_prod_from_biget + et1_dist - et1_etb_int_t - et1_eta_int_t
    d/dt(et1_p_total) <- -et1_dist - et1_etb_int_p - et1_eta_int_p
    d/dt(et1_p_lab_total) <- -et1_dist_lab - et1_etb_int_p_lab - et1_eta_int_p_lab
    d/dt(et1_t_lab_total) <- et1_dist_lab - et1_etb_int_t_lab - et1_eta_int_t_lab
    d/dt(era_t) <- k_era_t * (i_p - era_t)
  })
}
