Jain_2014_carboplatin_abt737_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). QSP (age-structured PDE). Ovarian-carcinoma",
    "(IGROV-1) xenograft response to carboplatin plus the Bcl-2/Bcl-xL",
    "inhibitor ABT-737, coupling three-compartment intraperitoneal",
    "carboplatin pharmacokinetics, three-compartment ABT-737",
    "pharmacokinetics with intracellular Bcl-xL/Bax binding, and a",
    "tumour model in which carboplatin arrests proliferating cells into an",
    "age-structured growth-arrested pool whose death rate depends on the",
    "tissue carboplatin at the time of arrest and on free Bax (raised by",
    "ABT-737). The arrested-cell McKendrick equation (Jain 2014 Eqs.",
    "S1.2-S1.3) is solved by the method of lines on a 48-cell arrest-age",
    "grid, with a co-transported damage-weighted density (DM) carrying the",
    "frozen arrest-time carboplatin C_T(t-a) that an ODE engine cannot",
    "otherwise represent. Monoclonal (carboplatin-sensitive) tumour; the",
    "acquired/intrinsic resistance variants of Fig. 4 are not included (the",
    "acquired-resistance repair probability p is not tabulated). See the",
    "vignette Errata for the carboplatin tissue-transfer and X_phys",
    "deviations from the printed equations."
  )
  reference <- paste(
    "Jain HV, Richardson RB, Meyer-Hermann M, Byrne HM. Exploiting the",
    "synergy between carboplatin and ABT-737 in the treatment of ovarian",
    "carcinomas. PLoS One. 2014;9(1):e81582.",
    "doi:10.1371/journal.pone.0081582. Equations from Supplementary File S1",
    "(S1.1-S1.3, S1.14-S1.18, S1.7-S1.13, S3.2-S3.6); parameter values from",
    "Supplementary Tables S1, S3 and S4."
  )
  vignette <- "Jain_2014_carboplatin_abt737"

  units <- list(
    time = "day",
    dosing = "uM (carboplatin, into Cperit) / nM (ABT-737, into Aperit)",
    concentration = "uM (carboplatin), nM (ABT-737, Bcl-xL, Bax), millions of cells (tumour)"
  )

  # Carboplatin is dosed into the intraperitoneal cavity Cperit and ABT-737
  # into Aperit (both intraperitoneal injections raise the cavity
  # concentration directly, so the dose amt is in concentration units).
  dosing <- c("Cperit", "Aperit")

  # Non-canonical, paper-mechanistic states. The scalar QSP states are
  # declared literally; the arrested-cell age grid expands M and DM into
  # M_1..M_48 and DM_1..DM_48 (cell 1 at arrest age a = 0, cell 48 at the
  # recovery age a = a_r), matched by the regex.
  paper_specific_compartments <- c(
    "Cperit",
    "CP",
    "CT",
    "Aperit",
    "AP",
    "AC",
    "B",
    "X",
    "P",
    "Q",
    "N"
  )
  paper_specific_compartment_pattern <- "^(M|DM)_[0-9]+$"

  paper_specific_parameters <- c(
    "k_peritoneum_plasma_carboplatin",
    "k_plasma_tissue_carboplatin",
    "k_tissue_plasma_carboplatin",
    "k_peritoneum_plasma_abt737",
    "k_plasma_intracellular_abt737",
    "k_intracellular_plasma_abt737",
    "bclxl_tot",
    "bax_tot",
    "kmax_arrest_carboplatin",
    "coef_bax_sensitivity_arrested",
    "time_arrest_recovery",
    "time_arrest_apoptosis_initiation",
    "n_grid_arrest_age"
  )

  # One compartmentData entry per ODE state (48-cell grid).
  .cell <- function(analyte, specimen) {
    list(analyte = analyte, units = "see model units", specimen = specimen, verified = TRUE)
  }
  compartmentData <- c(
    list(
      Cperit = .cell("carboplatin, intraperitoneal cavity (uM)", "administration site"),
      CP = .cell("carboplatin, plasma (uM)", "plasma"),
      CT = .cell("carboplatin, peripheral tissue (uM)", "tissue"),
      Aperit = .cell("ABT-737, intraperitoneal cavity (nM)", "administration site"),
      AP = .cell("ABT-737, plasma (nM)", "plasma"),
      AC = .cell("ABT-737, intracellular (nM)", "tumor"),
      B = .cell("free intracellular Bcl-xL (nM)", "tumor"),
      X = .cell("free intracellular Bax (nM)", "tumor"),
      P = .cell("Bcl-xL-ABT-737 complex (nM)", "tumor"),
      Q = .cell("Bcl-xL-Bax complex (nM)", "tumor"),
      N = .cell("proliferating carboplatin-sensitive tumour cells (millions)", "tumor")
    ),
    stats::setNames(
      rep(list(.cell("growth-arrested tumour cells by arrest age (millions/day)", "tumor")), 48L),
      paste0("M_", seq_len(48L))
    ),
    stats::setNames(
      rep(list(.cell("arrest-time-carboplatin-weighted arrested-cell density (uM x millions/day)", "tumor")), 48L),
      paste0("DM_", seq_len(48L))
    )
  )

  population <- list(
    species = "mouse (IGROV-1 ovarian-carcinoma xenograft)",
    disease_state = "Subcutaneous IGROV-1 human ovarian-carcinoma xenografts in mice",
    dose_range = paste(
      "Carboplatin 30 mg/kg weekly (bolus or infusion); ABT-737 100 mg/kg",
      "daily, both intraperitoneal; treatment modelled from day 19 as in",
      "Witham et al. 2007"
    ),
    notes = paste(
      "Structural QSP model fitted by Jain et al. (least squares,",
      "Matlab lsqcurvefit, 2-3 parameters per data set) to IGROV-1 xenograft",
      "growth and growth-inhibition time-courses from Witham et al., Clin",
      "Cancer Res 2007;13:7191. lambda_N, K and r_X from the control /",
      "ABT-737-only fits (Fig. 1C); r_C, rho_C and rho_S from the",
      "carboplatin / combination fits (Fig. 1D). No between-animal",
      "variability or residual error was estimated (deterministic model)."
    )
  )

  ini({
    # --- carboplatin pharmacokinetics (Table S3; rates per day) ---
    k_peritoneum_plasma_carboplatin <- fixed(201.60)
    label("Carboplatin extravasation rate, peritoneum to plasma (1/day)") # Table S3 mu_C = 201.60/day (average of KPCT, KTCP)
    k_plasma_tissue_carboplatin <- fixed(201.60)
    label("Carboplatin transfer rate, plasma to tissue (1/day)") # Table S3 K^C_PT = 201.60/day [Siddik 1987]
    k_tissue_plasma_carboplatin <- fixed(201.60)
    label("Carboplatin transfer rate, tissue to plasma (1/day)") # Table S3 K^C_TP = 201.60/day [Siddik 1987]
    kel_carboplatin <- fixed(90.72)
    label("Carboplatin clearance rate from plasma (1/day)") # Table S3 K^C = 90.72/day [Siddik 1987]
    v_peritoneum_carboplatin <- fixed(3.23e-3)
    label("Carboplatin peritoneal volume of distribution (L)") # S3.2 prose: average of V^C_P and V^C_T = (2.50+3.96)/2 x 10^-3 L; reproduces Table S4 kappa_perit = 500.36 uM (Table S3 misprints 2.50e-3)
    v_plasma_carboplatin <- fixed(2.50e-3)
    label("Carboplatin plasma volume of distribution (L)") # Table S3 V^C_P = 2.50e-3 L [Siddik 1987]
    # --- ABT-737 pharmacokinetics (Table S1; rates per day) ---
    k_peritoneum_plasma_abt737 <- fixed(6)
    label("ABT-737 extravasation rate, peritoneum to plasma (1/day)") # Table S1 mu_A = 6/day (see text; >= 5.30/day)
    kel_abt737 <- fixed(3.36)
    label("ABT-737 clearance rate from plasma (1/day)") # Table S1 K_A = 3.36/day (see text)
    k_plasma_intracellular_abt737 <- fixed(3e-3)
    label("ABT-737 entry rate, plasma to intracellular (1/day)") # Table S1 K^A_PC = 3e-3/day (see text; slow entry)
    k_intracellular_plasma_abt737 <- fixed(2.40)
    label("ABT-737 leakage rate, intracellular to plasma (1/day)") # Table S1 K^A_CP = 2.40/day (see text; fast leakage keeps AC ~ a few nM)
    v_peritoneum_abt737 <- fixed(1)
    label("ABT-737 peritoneal volume (unitless)") # S2.1 assumes V^A_perit ~ V^A_P ~ V^A_C, so the volume ratios are 1
    v_plasma_abt737 <- fixed(1)
    label("ABT-737 plasma volume (unitless)") # S2.1: V^A_P ~ V^A_perit ~ V^A_C
    v_intracellular_abt737 <- fixed(1)
    label("ABT-737 intracellular volume (unitless)") # S2.1: V^A_C ~ V^A_perit ~ V^A_P
    # --- intracellular Bcl-xL / Bax binding (Table S1; nM, per day) ---
    kon_bclxl_abt737 <- fixed(172.80)
    label("Association rate, Bcl-xL + ABT-737 (1/day/nM)") # Table S1 k^A_a = 172.80/day/nM [Hua 2005; Oltersdorf 2005]
    koff_bclxl_abt737 <- fixed(172.80)
    label("Dissociation rate, Bcl-xL-ABT-737 complex (1/day)") # Table S1 k^A_d = 172.80/day (Kd ~ 1 nM) [Oltersdorf 2005]
    kon_bclxl_bax <- fixed(172.80)
    label("Association rate, Bcl-xL + Bax (1/day/nM)") # Table S1 k^X_a = 172.80/day/nM [Hua 2005]
    koff_bclxl_bax <- fixed(1728)
    label("Dissociation rate, Bcl-xL-Bax complex (1/day)") # Table S1 k^X_d = 1728/day [Hua 2005]
    bclxl_tot <- fixed(75)
    label("Total intracellular Bcl-xL (nM)") # Table S1 beta = 75 nM [Hua 2005]
    bax_tot <- fixed(83.33)
    label("Total intracellular Bax (nM)") # Table S1 chi = 83.33 nM [Hua 2005]
    # --- tumour growth and treatment (Table S4) ---
    kgrow_tumor <- fixed(0.13)
    label("IGROV-1 proliferation rate (1/day)") # Table S4 lambda_N = 0.13/day [Witham 2007]
    popmax_tumor <- fixed(18.18)
    label("Tumour carrying capacity (1e6 cells)") # Table S4 K = 18.18 million cells [Witham 2007]
    slope_kdeath_bax <- fixed(1.53e-3)
    label("Bax-dependent cell-death rate coefficient on free Bax (1/day/nM)") # Table S4 r_X = 1.53e-3/nM/day [Witham 2007]
    kmax_arrest_carboplatin <- fixed(5.47)
    label("Maximal carboplatin-induced arrest rate (1/day)") # Table S4 r_C = 5.47/day [Witham 2007]
    ec50_arrest_carboplatin <- fixed(21)
    label("Carboplatin concentration at half-maximal arrest (uM)") # Table S4 K_carb = 21 uM [Jain & Meyer-Hermann 2011]
    slope_kdeath_arrested_carboplatin <- fixed(8.21e-3)
    label("Carboplatin-dependent arrested-cell death rate (1/day/uM)") # Table S4 rho_C = 8.21e-3/uM/day [Witham 2007]
    coef_bax_sensitivity_arrested <- fixed(134)
    label("Arrested-cell sensitivity to Bax per carboplatin (1/uM)") # Table S4 rho_S = 134/uM [Witham 2007]
    # --- arrest-age structure (apoptosis-initiation and recovery ages) ---
    time_arrest_recovery <- fixed(2)
    label("Maximum arrest age / recovery time a_r (day)") # Jain 2014 inline eq (pone.0081582.e095): a_r = 48 h = 2 day
    time_arrest_apoptosis_initiation <- fixed(0.5833333)
    label("Apoptosis-initiation arrest age a_char (day)") # Methods: apoptosis observed 12-16 h post dose; midpoint 14 h = 0.5833 day (not tabulated; see Errata)
    n_grid_arrest_age <- fixed(48)
    label("Number of arrest-age grid cells (count)") # method-of-lines resolution; verified converged vs a finer grid (see vignette)
  })
  model({
    # Self-consistent pre-therapy free Bax X_phys: the closed-form steady
    # state of the Bcl-xL/Bax binding system (S1.10-S1.13) with AC = 0. Using
    # the rounded Table S4 value 27.83 nM instead would leave the model's own
    # baseline free Bax (28.044 nM) above X_phys and inflate carboplatin
    # monotherapy death via rho_S * r_X * (X - X_phys) (see Errata).
    rkx <- kon_bclxl_bax / koff_bclxl_bax
    cXB <- bax_tot - bclxl_tot
    Xphys <- (-(1 - rkx * cXB) + sqrt((1 - rkx * cXB)^2 + 4 * rkx * bax_tot)) / (2 * rkx)

    # Arrest-age grid u = a / a_r in [0, 1]; transport is towards increasing u
    # (arrest age grows with time), so the default upwind du() applies.
    grid(u, from = 0, to = 1, n = n_grid_arrest_age)

    # Initial conditions (Eqs. S1.1, S1.10-S1.11): a monoclonal tumour of
    # 0.69 million proliferating cells, with all Bcl-xL and Bax initially
    # free (M, DM and all drug states start at 0). B and X relax to their
    # pre-therapy steady states (19.8 and 28.0 nM) within hours.
    N(0) <- 0.69
    B(0) <- bclxl_tot
    X(0) <- bax_tot

    # Carboplatin PK (Eqs. S1.4-S1.6, Option C: the printed V_P/V_T tissue
    # volume-ratio scaling is dropped so C_T,ss = C_P,ss; see Errata).
    d/dt(Cperit) <- -k_peritoneum_plasma_carboplatin * Cperit
    d/dt(CP) <- k_peritoneum_plasma_carboplatin * (v_peritoneum_carboplatin / v_plasma_carboplatin) * Cperit - kel_carboplatin * CP - k_plasma_tissue_carboplatin * CP + k_tissue_plasma_carboplatin * CT
    d/dt(CT) <- k_plasma_tissue_carboplatin * CP - k_tissue_plasma_carboplatin * CT

    # ABT-737 PK and intracellular Bcl-xL/Bax binding (Eqs. S1.7-S1.13, the
    # full dimensional system; it agrees with the paper's asymptotic
    # reduction S2.25-S2.29, Fig. S1F, and is solved directly here).
    d/dt(Aperit) <- -k_peritoneum_plasma_abt737 * Aperit
    d/dt(AP) <- k_peritoneum_plasma_abt737 * (v_peritoneum_abt737 / v_plasma_abt737) * Aperit - kel_abt737 * AP - k_plasma_intracellular_abt737 * AP + k_intracellular_plasma_abt737 * (v_intracellular_abt737 / v_plasma_abt737) * AC
    d/dt(AC) <- -kon_bclxl_abt737 * AC * B + koff_bclxl_abt737 * P + k_plasma_intracellular_abt737 * (v_plasma_abt737 / v_intracellular_abt737) * AP - k_intracellular_plasma_abt737 * AC
    d/dt(B) <- -kon_bclxl_abt737 * AC * B + koff_bclxl_abt737 * P - kon_bclxl_bax * X * B + koff_bclxl_bax * Q
    d/dt(X) <- -kon_bclxl_bax * X * B + koff_bclxl_bax * Q
    d/dt(P) <- kon_bclxl_abt737 * AC * B - koff_bclxl_abt737 * P
    d/dt(Q) <- kon_bclxl_bax * X * B - koff_bclxl_bax * Q

    # Carboplatin-induced arrest rate alpha_C(C_T) (Eq. S1.15) and the
    # carboplatin- and Bax-dependent arrested-cell death rate delta_M (Eq.
    # S1.16). The frozen arrest-time carboplatin C_T(t-a) is recovered per
    # age cell as DM/M (DM co-transports C_T * M with the same death rate, so
    # the ratio returns C_T at the time that cohort was arrested); H(a-achar)
    # is the step u > achar/ar.
    alphaC <- kmax_arrest_carboplatin * CT * CT / (CT * CT + ec50_arrest_carboplatin * ec50_arrest_carboplatin)
    Deff[u] <- max(DM[u], 0) / (max(M[u], 0) + 1e-12)
    deltaM[u] <- (slope_kdeath_arrested_carboplatin + coef_bax_sensitivity_arrested * slope_kdeath_bax * (X - Xphys)) * Deff[u] * (u > time_arrest_apoptosis_initiation / time_arrest_recovery)

    # Arrested-cell McKendrick equation (Eqs. S1.2-S1.3): influx at a = 0 is
    # the arrest flux alpha_C * N; DM enters weighted by the current tissue
    # carboplatin C_T.
    value(M, u = 0) <- alphaC * N
    value(DM, u = 0) <- CT * alphaC * N
    d/dt(M[u]) <- -(1 / time_arrest_recovery) * du(M) - deltaM[u] * max(M[u], 0)
    d/dt(DM[u]) <- -(1 / time_arrest_recovery) * du(DM) - deltaM[u] * max(DM[u], 0)

    # Total arrested cells (integral of M over age a = a_r * integral over u)
    # and the recovery flux of cells returning to the proliferating pool at
    # a = a_r (Eq. S1.1 recovery term).
    Mtot <- time_arrest_recovery * integrate(M, u)
    Mrec <- max(M[u = 1], 0)

    # Proliferating cells (Eq. S1.1): logistic growth against total cell
    # number, Bax-dependent death delta_N = r_X * X, carboplatin-induced
    # arrest, and recovery from the arrested pool.
    deltaN <- slope_kdeath_bax * X
    d/dt(N) <- kgrow_tumor * N * (1 - (N + Mtot) / popmax_tumor) - deltaN * N - alphaC * N + Mrec

    # Total viable tumour-cell number (proliferating + arrested), the model
    # output compared against the xenograft growth curves.
    tumor_total <- N + Mtot
  })
}
