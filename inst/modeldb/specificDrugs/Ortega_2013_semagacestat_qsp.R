Ortega_2013_semagacestat_qsp <- function() {
  description <- paste(
    "QSP. Plasma amyloid-beta (A-beta) response to single oral doses of",
    "the gamma-secretase inhibitor semagacestat (LY450139) in healthy",
    "volunteers (Ortega 2013): one-compartment PK with first-order",
    "absorption (Equations 2-3; Supplemental Table S3) drives the",
    "secretase-network model of APP processing (Tables 1-2, Equations",
    "5-9) with the SH-SY5Y in-vitro system parameters of Supplemental",
    "Table S2, plus first-order A-beta degradation (Equation 11). The",
    "plasma concentration is scaled by an effective inhibitor fraction",
    "feff (Equation 4) before it inhibits gamma-secretase competitively.",
    "Reproduces the biphasic plasma A-beta40 profile of Figure 5: a dip to",
    "~45-60% of baseline at 4-6 h, then a rebound to ~250-300% at",
    "14-19 h as accumulated C99 is cleared once semagacestat has gone.",
    "abeta_pct is plasma A-beta as a percentage of its pre-dose steady",
    "state. Intermediates and A-beta start at their drug-free steady",
    "state. Deterministic: no between-subject variability or residual",
    "error.",
    sep = " "
  )
  reference <- paste(
    "Ortega F, Stott J, Visser SAG, Bendtsen C. Interplay between alpha-,",
    "beta-, and gamma-secretases determines biphasic amyloid-beta protein",
    "level in the presence of a gamma-secretase inhibitor. J Biol Chem.",
    "2013;288(2):785-792. doi:10.1074/jbc.M112.419135.",
    "PK model Equations 2-4 and Supplemental Table S3; system parameters",
    "Supplemental Tables S2a and S2b; A-beta degradation Equation 11;",
    "feff and the A-beta half-life in Results ('Model Reproduces Clinical",
    "A-beta Profile in Response to Semagacestat'). Clinical data of the",
    "Japanese single-dose study cited as Ortega 2013 reference 27.",
    sep = " "
  )
  vignette <- "Ortega_2013_secretase_gsi"

  # APP, its C-terminal fragments and plasma A-beta have no canonical
  # compartment role; app and c99 follow Ramakrishnan_2023_amyloid_qsp.
  paper_specific_compartments <- c("app", "c99", "c83", "abeta")

  paper_specific_parameters <- c(
    "feff",
    "km_beta_secretase",
    "vmax_alpha_secretase_app",
    "vmax_gamma_secretase_c83",
    "vmax_gamma_secretase_c99",
    "vmax_alpha_secretase_c99",
    "ki_gamma_secretase"
  )
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L (semagacestat Cc); arbitrary concentration units for app, c99, c83 and abeta",
    abeta_pct = "% of the pre-dose plasma A-beta steady state"
  )
  dosing <- "depot"

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "semagacestat", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "semagacestat", units = "mg", specimen = "plasma", verified = TRUE),
    app = list(
      analyte = "amyloid precursor protein (APP)",
      units = "a.c.u.",
      specimen = "not applicable",
      verified = TRUE
    ),
    c99 = list(
      analyte = "C99 (beta-secretase C-terminal fragment of APP)",
      units = "a.c.u.",
      specimen = "not applicable",
      verified = TRUE
    ),
    c83 = list(
      analyte = "C83 (alpha-secretase C-terminal fragment of APP)",
      units = "a.c.u.",
      specimen = "not applicable",
      verified = TRUE
    ),
    abeta = list(analyte = "A-beta40", units = "a.c.u.", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 25L,
    n_studies = 1L,
    disease_state = "healthy volunteers",
    race_ethnicity = "Japanese",
    dose_range = "Semagacestat 40, 100 or 140 mg single oral dose",
    regions = "Japan",
    notes = paste(
      "Plasma A-beta40 measured over 24 h after a single oral dose in 25",
      "healthy Japanese volunteers (Ortega 2013 reference 27). The PK",
      "model was fitted to the mean plasma semagacestat profiles and the",
      "system parameters to the SH-SY5Y in-vitro data; feff and the",
      "A-beta half-life were then fitted to the mean plasma A-beta40",
      "profiles (relative residual error 11%; F = 10.7, p < 1e-5)."
    )
  )

  ini({
    # Supplemental Table S3. The table prints 'l min-1' for kA and 'min-1'
    # for kCl; the values are per second (Vm units of Table S1a): only that
    # reading reproduces the Figure 5 inset (peak 1.4 / 3.5 / 4.9 uM at
    # ~1 h for 40 / 100 / 140 mg). See the vignette.
    lka <- log(0.0006193); label("Absorption rate constant kA (1/s)") # Table S3 kA 0.0006193 (printed 'l min-1'; per second)
    lkel <- log(0.0000783); label("Elimination rate constant kCl (1/s)") # Table S3 kCl 0.0000783 (printed 'min-1'; per second)
    lvc <- log(58.14); label("Plasma volume of distribution V (L)") # Table S3 V 58.14 l
    mw_semagacestat <- fixed(361.44); label("Semagacestat molecular weight (g/mol)") # computed from the molecular formula C19H27N3O4; not printed in the source

    # Results, 'Model Reproduces Clinical A-beta Profile': 'The obtained
    # estimates are 3.1 h for the half-life of A-beta in plasma and 0.05 h
    # for the effective inhibitor fraction' (feff is dimensionless).
    feff <- 0.05; label("Effective inhibitor fraction feff (unitless)") # Results text 0.05; Equation 4
    lkdeg <- log(log(2) / 3.1); label("Plasma A-beta degradation rate constant kdeg (1/h)") # Results text A-beta half-life 3.1 h; Equation 11

    # Supplemental Table S2a: Km in arbitrary concentration units (a.c.u.),
    # Vm in a.c.u. per second.
    vmax_alpha_secretase_app <- 1.003; label("Vm1, alpha-secretase APP -> C83 maximum rate (conc_unit/s)") # Table S2a row v_r1,alpha Vm 1.003
    km_alpha_secretase_app <- 0.007834; label("Km1, alpha-secretase Michaelis constant for APP (conc_unit)") # Table S2a row v_r1,alpha Km 0.007834
    vmax_beta_secretase <- 0.03; label("Vm2, beta-secretase APP -> C99 maximum rate (conc_unit/s)") # Table S2a row v_r2,beta Vm 0.03
    km_beta_secretase <- 4.283; label("Km2, beta-secretase Michaelis constant for APP (conc_unit)") # Table S2a row v_r2,beta Km 4.283
    vmax_gamma_secretase_c83 <- 1.523; label("Vm3, gamma-secretase C83 -> p3 maximum rate (conc_unit/s)") # Table S2a row v_r3,gamma Vm 1.523
    km_gamma_secretase_c83 <- 1.999; label("Km3, gamma-secretase Michaelis constant for C83 (conc_unit)") # Table S2a row v_r3,gamma Km 1.999
    vmax_gamma_secretase_c99 <- 4.947; label("Vm4, gamma-secretase C99 -> A-beta maximum rate (conc_unit/s)") # Table S2a row v_r4,gamma Vm 4.947
    km_gamma_secretase_c99 <- 3.68; label("Km4, gamma-secretase Michaelis constant for C99 (conc_unit)") # Table S2a row v_r4,gamma Km 3.68
    vmax_alpha_secretase_c99 <- 0.7025; label("Vm5, alpha-secretase C99 -> C83 maximum rate (conc_unit/s)") # Table S2a row v_r5,alpha Vm 0.7025
    km_alpha_secretase_c99 <- 0.002928; label("Km5, alpha-secretase Michaelis constant for C99 (conc_unit)") # Table S2a row v_r5,alpha Km 0.002928

    # Not printed in the paper; back-solved by the maintainers (see
    # Ortega_2013_semagacestat_shsy5y_invitro).
    kin <- fixed(1); label("vr0, zero-order APP production rate (conc_unit/s)") # back-solved from Figures 3, 5 and S2; not printed in the paper

    # Supplemental Table S2b, LY450139 row; Kiu1 and Kiu2 'Large' (omitted).
    ki_gamma_secretase <- 0.1152; label("Kic (KX), dissociation constant of free gamma-secretase for semagacestat (nM)") # Table S2b row LY450139 Kic 0.1152
  })
  model({
    # Tables S2a and S3 give rates per second; the model clock is hours.
    s_per_h <- 3600
    ka <- exp(lka) * s_per_h
    kel <- exp(lkel) * s_per_h
    vc <- exp(lvc)
    kdeg <- exp(lkdeg)

    # Equations 2-3 (Xg in mg; Xp = central / vc).
    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central
    Cc <- central / vc

    # Equation 4: X = Xp * feff, with Xp converted from mg/L to nM so that
    # it is on the scale of Kic.
    gsi <- feff * Cc / mw_semagacestat * 1e6

    # Drug-free steady state of Equations 5-7 with the Table S2a
    # parameters (kin = 1), solved numerically by the maintainers; plasma
    # A-beta starts at its Equation 11 steady state v4 / kdeg.
    app_bl <- 2.11871066
    c99_bl <- 0.0074127259
    c83_bl <- 3.7917913
    v4_bl <- vmax_gamma_secretase_c99 * (c99_bl / km_gamma_secretase_c99) / (1 + c83_bl / km_gamma_secretase_c83 + c99_bl / km_gamma_secretase_c99)
    abeta_bl <- s_per_h * v4_bl / kdeg
    app(0) <- app_bl
    c99(0) <- c99_bl
    c83(0) <- c83_bl
    abeta(0) <- abeta_bl

    # Table 1: alpha-secretase with APP and C99 competing (r1, r5).
    den_alpha <- 1 + app / km_alpha_secretase_app + c99 / km_alpha_secretase_c99
    v1 <- vmax_alpha_secretase_app * (app / km_alpha_secretase_app) / den_alpha
    v5 <- vmax_alpha_secretase_c99 * (c99 / km_alpha_secretase_c99) / den_alpha
    # Table 1: beta-secretase (r2).
    v2 <- vmax_beta_secretase * (app / km_beta_secretase) / (1 + app / km_beta_secretase)
    # Table 2 with Ki1 = Ki2 = infinity: competitive inhibition only.
    f_kx <- 1 + gsi / ki_gamma_secretase
    den_gamma <- 1 + (c83 / km_gamma_secretase_c83) / f_kx + (c99 / km_gamma_secretase_c99) / f_kx
    v3 <- (vmax_gamma_secretase_c83 / f_kx) * (c83 / km_gamma_secretase_c83) / den_gamma
    v4 <- (vmax_gamma_secretase_c99 / f_kx) * (c99 / km_gamma_secretase_c99) / den_gamma

    # Equations 5-7 and 11 (p3 is not tracked in the clinical model).
    d / dt(app) <- s_per_h * (kin - v1 - v2)
    d / dt(c99) <- s_per_h * (v2 - v5 - v4)
    d / dt(c83) <- s_per_h * (v1 + v5 - v3)
    d / dt(abeta) <- s_per_h * v4 - kdeg * abeta

    abeta_pct <- 100 * abeta / abeta_bl
  })
}
