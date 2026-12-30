Eikenberry_2010_prostate_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (rat) multi-scale mechanistic model of",
    "androgen-regulated prostate epithelial growth (Eikenberry 2010): a",
    "6-ODE coupling of intracellular androgen-receptor (AR) chemical",
    "kinetics (free AR, free testosterone, free DHT, T:AR complex and",
    "DHT:AR complex) to a single prostate epithelial cell-count ODE driven",
    "by the effective AR:ligand concentration Ct = C_T:R + 2.4*C_D:R and by",
    "androgen-induced oxidative stress S(Ct). 5-alpha-reductase converts T",
    "to DHT by Michaelis-Menten kinetics; the competitive inhibitor",
    "finasteride raises the effective KM. Serum testosterone (nM) and",
    "finasteride concentration (nM) are imposed as covariates. Proliferation",
    "and death are Hill functions of Ct and S with a logistic crowding term.",
    "The paper's third scale, a 100-state AR-expression evolution model",
    "(Eqs 15-17), is omitted because its mutation rate gamma is reported",
    "nowhere in the paper. Deterministic: parameterised on rat prostate and",
    "LNCaP data, no IIV or residual error. Time in hours, concentrations in",
    "nM, cell count dimensionless.",
    sep = " "
  )
  reference <- paste(
    "Eikenberry SE, Nagy JD, Kuang Y (2010).",
    "The evolutionary impact of androgen levels on prostate cancer in a",
    "multi-scale mathematical model.",
    "Biol Direct 5:24. doi:10.1186/1745-6150-5-24.",
    sep = " "
  )
  vignette <- "Eikenberry_2010_prostate_qsp"

  units <- list(time = "h", dosing = "nmol", concentration = "nM")

  # Six mechanistic states: five AR-kinetics species (Eqs 1-5) and the
  # prostate epithelial cell count P (Eq 11). None map to a canonical PK
  # compartment, so they are declared here.
  paper_specific_compartments <- c(
    "freeAR",
    "freeT",
    "freeDHT",
    "ctar",
    "cdar",
    "pcells"
  )

  # QSP rate constants and shape parameters belonging to this paper's model.
  paper_specific_parameters <- c(
    "ka_tar",
    "kd_tar",
    "ka_dar",
    "kd_dar",
    "kdeg_ar",
    "kdeg_testo",
    "kdeg_dht",
    "red5a_conc",
    "kcat",
    "km_red5a",
    "ki_finast",
    "ar_set",
    "p_init",
    "ct50_ros_low",
    "ct50_ros_high",
    "ros_base",
    "hill_ros_low",
    "hill_ros_high",
    "ct50_prolif",
    "ct50_apop",
    "ros_prolif_k",
    "s50_death",
    "hill_death",
    "crowd_k",
    "death_base",
    "prolif_max",
    "death_max"
  )

  compartmentData <- list(
    freeAR = list(analyte = "free intracellular androgen receptor", units = "nM", specimen = "tissue", verified = TRUE),
    freeT = list(analyte = "free intracellular testosterone", units = "nM", specimen = "tissue", verified = TRUE),
    freeDHT = list(
      analyte = "free intracellular dihydrotestosterone (DHT)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    ctar = list(analyte = "testosterone:AR complex (C_T:R)", units = "nM", specimen = "tissue", verified = TRUE),
    cdar = list(analyte = "DHT:AR complex (C_D:R)", units = "nM", specimen = "tissue", verified = TRUE),
    pcells = list(analyte = "prostate epithelial cell count", units = "cells", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    TESTOSTERONE = list(
      description = "Imposed total serum testosterone concentration (T_S) driving the empirical intraprostatic testosterone influx U(T_S).",
      units = "nmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Serum testosterone is imposed exogenously (it does not obey an",
        "ODE). Eikenberry 2010 AR Kinetics Parametrization: the normal",
        "physiologic range of serum T in the rat is 3-6 nM; figures explore",
        "1-10 nM and up to ~15.5 nM. The influx U(T_S) is the piecewise",
        "cubic of Equation 18 fitted to Wright et al. for Rt = 45 nM.",
        sep = " "
      ),
      source_name = "TS"
    ),
    CONC_FINASTERIDE_NM = list(
      description = "Imposed concentration of the 5-alpha-reductase competitive inhibitor finasteride (I), raising the effective Michaelis constant via eta = 1 + I / KI.",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Imposed on the system rather than measured; a theoretical inhibitor",
        "concentration, not a plasma observation. Eikenberry 2010 Equation",
        "9: the T->DHT conversion rate becomes alpha*kcat*T / (eta*KM + T)",
        "with eta = 1 + I / KI, KI = 0.46 nM (Table 1). I = 0 recovers the",
        "uninhibited model (eta = 1). Increasing finasteride (larger eta)",
        "models 5-alpha-reductase inhibition.",
        sep = " "
      ),
      source_name = "I"
    )
  )

  population <- list(
    species = "rat",
    disease_state = paste(
      "Normal and androgen-manipulated rat prostate epithelium; AR-binding",
      "kinetics anchored additionally on LNCaP prostate carcinoma cells.",
      sep = " "
    ),
    dose_range = "No drug dosing. Serum testosterone imposed over ~1-15.5 nM; finasteride concentration imposed to vary 5-alpha-reductase inhibition.",
    notes = paste(
      "Not fitted to individual data. AR-binding rate constants are from",
      "Wilson and French (testosterone and DHT association/dissociation),",
      "the free-AR degradation half-life from Gregory et al. (LNCaP), and",
      "the 5-alpha-reductase kcat, KM and finasteride KI from the enzyme",
      "literature (Table 1). The testosterone influx U(T_S), 5-alpha-",
      "reductase concentration red5a_conc and DHT degradation rate kdeg_dht",
      "were estimated against the castrated-rat intraprostatic T and DHT",
      "data of Wright et al. (Figures 1-3) with total AR fixed at Rt = 45",
      "nM. The growth-model shape parameters (Table 2) are an ad hoc first",
      "approximation chosen to reproduce qualitative prostate-mass and",
      "turnover behaviour, not a fit; the paper stresses that absolute cell",
      "counts are unimportant and only the curve shapes matter.",
      sep = " "
    )
  )

  ini({
    # Every value is a fixed constant (nothing was estimated in the usual
    # popPK sense). Table 1 = AR-kinetics parameters; Table 2 = growth-model
    # parameters. Rate units: association nM^-1 h^-1, all others 1/h unless
    # noted. Concentrations nM.

    # --- AR-binding kinetics (Table 1; Wilson & French [80]) ------------
    ka_tar <- fixed(0.14)
    label("T:AR association rate constant (1/nM/h)") # Table 1 'T:AR rate of association' .14 nM^-1 hr^-1
    kd_tar <- fixed(0.069)
    label("T:AR dissociation rate constant (1/h)") # Table 1 'T:AR dissociation rate' .069 hr^-1
    ka_dar <- fixed(0.053)
    label("DHT:AR association rate constant (1/nM/h)") # Table 1 'DHT:AR rate of association' .053 nM^-1 hr^-1
    kd_dar <- fixed(0.018)
    label("DHT:AR dissociation rate constant (1/h)") # Table 1 'DHT:AR dissociation rate' .018 hr^-1

    # --- First-order degradation rates (Table 1) -----------------------
    kdeg_ar <- fixed(log(2) / 3)
    label("Free AR degradation rate; also taken as the normal AR turnover rate betaR* (1/h)") # Table 1 'Free AR degradation rate' ln(2)/3 hr^-1 [82]; Eqs 8/20 betaR* = betaR
    kdeg_testo <- fixed(log(2) / 3)
    label("Free testosterone degradation rate (1/h)") # Table 1 'Free T degradation rate' ln(2)/3 hr^-1
    kdeg_dht <- fixed(log(2) / 9)
    label("Free DHT degradation rate (1/h)") # Table 1 'Free DHT degradation rate' ln(2)/9 hr^-1, estimated from Wright et al. [60], consistent with [61]

    # --- 5-alpha-reductase (Table 1) -----------------------------------
    red5a_conc <- fixed(5.0)
    label("5-alpha-reductase concentration (mg/L)") # Table 1 '5alpha-reductase concentration' 5.0 mg L^-1, estimated from Wright et al. [60]
    kcat <- fixed(18)
    label("5-alpha-reductase turnover number, T->DHT (nmol/h/mg)") # Table 1 'Rate of T->DHT conversion' 18 nmol hr^-1 mg^-1 [97]
    km_red5a <- fixed(75)
    label("Michaelis constant of 5-alpha-reductase for T (nM)") # Table 1 'Michaelis constant for 5alpha-R' 75 nM [97]
    ki_finast <- fixed(0.46)
    label("Finasteride dissociation (inhibition) constant (nM)") # Table 1 'Michaelis constant for finasteride' .46 nM [97]

    # --- Homeostatic AR and initial cell count -------------------------
    ar_set <- fixed(45)
    label("Homeostatic total AR concentration Rt = R + C_T:R + C_D:R (nM)") # text: best fit at Rt = 45 nM (Figs 2-3); AR production lambda = betaR*(Rt - C_T:R - C_D:R), Eqs 8/20
    p_init <- fixed(5e8)
    label("Initial prostate epithelial cell count (cells)") # arbitrary positive start; the growth steady state is independent of P(0)

    # --- Oxidative stress S(Ct) (Table 2; Eq 12) -----------------------
    ct50_ros_low <- fixed(30)
    label("Half-maximal Ct for low-androgen-induced ROS, theta1 (nM)") # Table 2 'theta1' 30 nM
    ct50_ros_high <- fixed(225)
    label("Half-maximal Ct for high-androgen-induced ROS, theta2 (nM)") # Table 2 'theta2' 225 nM
    ros_base <- fixed(0.05)
    label("Background ROS level, mu (unitless)") # Table 2 'mu' .05
    hill_ros_low <- fixed(4)
    label("Hill coefficient for low-androgen-induced ROS, n (unitless)") # Table 2 'n' 4
    hill_ros_high <- fixed(4)
    label("Hill coefficient for high-androgen-induced ROS, m (unitless)") # Table 2 'm' 4

    # --- Proliferation and death shape parameters (Table 2; Eqs 13-14) -
    ct50_prolif <- fixed(110)
    label("Half-maximal Ct for high-androgen-induced proliferation, phi1 (nM)") # Table 2 'phi1' 110 nM
    ct50_apop <- fixed(40)
    label("Half-maximal Ct for low-androgen-induced apoptosis, phi2 (nM)") # Table 2 'phi2' 40 nM
    ros_prolif_k <- fixed(4)
    label("ROS-induced proliferation signal shape parameter, phi (unitless)") # Table 2 'phi' 4
    s50_death <- fixed(1)
    label("Half-maximal S for ROS-induced death, omega (unitless)") # Table 2 'omega' 1
    hill_death <- fixed(8)
    label("Hill coefficient for ROS-induced death, q (unitless)") # Table 2 'q' 8
    crowd_k <- fixed(1.5e-10)
    label("Logistic crowding coefficient for proliferation attenuation, sigma (1/cell/h)") # Table 2 'sigma' 1.5e-10 cell^-1 hour^-1
    death_base <- fixed(0.004)
    label("Background per-capita death rate, delta_0 (1/h)") # Table 2 prints 'delta' twice; .004 hour^-1 is the background rate delta_0 of Eq 14
    prolif_max <- fixed(log(2) / 24)
    label("Maximum per-capita proliferation rate, r (1/h)") # Table 2 'r' ln(2)/24 hour^-1
    death_max <- fixed(log(2) / 24)
    label("Maximum per-capita death rate, delta (1/h)") # Table 2 'delta' (max death rate) ln(2)/24 hour^-1
  })

  model({
    # Effective 5-alpha-reductase inhibition by finasteride (Eq 9).
    # CONC_FINASTERIDE_NM = 0 gives eta = 1 (no inhibition).
    eta <- 1 + CONC_FINASTERIDE_NM / ki_finast

    # Empirical intraprostatic testosterone influx U(T_S), fitted to Wright
    # et al. for Rt = 45 nM (Eq 18; piecewise cubic in serum T, nM/h).
    if (TESTOSTERONE <= 1.375) {
      U <- 0.02938 * TESTOSTERONE^3 - 0.006729 * TESTOSTERONE^2 +
        0.05514 * TESTOSTERONE + 0.0004823
    } else if (TESTOSTERONE <= 7) {
      U <- 0.01138 * TESTOSTERONE^3 - 0.06751 * TESTOSTERONE^2 +
        0.203 * TESTOSTERONE - 0.05441
    } else {
      U <- -0.0012 * TESTOSTERONE^3 + 0.048 * TESTOSTERONE^2 +
        0.42 * TESTOSTERONE - 2.9
    }

    # AR production regulated to the homeostatic set point Rt (Eqs 8/20),
    # with the normal AR turnover rate taken equal to kdeg_ar (betaR).
    lambda <- kdeg_ar * (ar_set - ctar - cdar)

    # 5-alpha-reductase conversion of T to DHT (Michaelis-Menten, Eq 9).
    v5ar <- red5a_conc * kcat * freeT / (eta * km_red5a + freeT)

    # AR chemical kinetics (Eqs 1-5).
    d/dt(freeAR) <- lambda - ka_tar * freeT * freeAR + kd_tar * ctar -
      ka_dar * freeDHT * freeAR + kd_dar * cdar - kdeg_ar * freeAR
    d/dt(freeT) <- U - ka_tar * freeT * freeAR + kd_tar * ctar - v5ar -
      kdeg_testo * freeT
    d/dt(freeDHT) <- v5ar - ka_dar * freeDHT * freeAR + kd_dar * cdar -
      kdeg_dht * freeDHT
    d/dt(ctar) <- ka_tar * freeT * freeAR - kd_tar * ctar
    d/dt(cdar) <- ka_dar * freeDHT * freeAR - kd_dar * cdar

    # Effective AR:ligand concentration: DHT is 2.4x as potent as T (Eq 10).
    ct <- ctar + 2.4 * cdar

    # Androgen-induced oxidative stress (Eq 12).
    S <- ros_base + ct50_ros_low^hill_ros_low /
      (ct^hill_ros_low + ct50_ros_low^hill_ros_low) +
      ct^hill_ros_high / (ct^hill_ros_high + ct50_ros_high^hill_ros_high)

    # Per-capita proliferation and death signals (Eqs 13-14, un-halved
    # form: the printed r/2 and delta/2 are discarded because Figures 5d
    # and 8-10 were generated with r and delta un-halved; see the vignette
    # Errata for the three-significant-digit evidence).
    Msig <- prolif_max * (ct^2 / (ct50_prolif^2 + ct^2) +
      ros_prolif_k * S * exp(1 - ros_prolif_k * S)) - crowd_k * pcells
    Nsig <- death_max * (ct50_apop^2 / (ct^2 + ct50_apop^2) +
      S^hill_death / (s50_death^hill_death + S^hill_death)) + death_base

    # Prostate epithelial cell count (Eq 11).
    d/dt(pcells) <- pcells * Msig - pcells * Nsig

    # Initial conditions: free AR at the homeostatic level, androgens and
    # complexes zero (Figure 6); cell count at an arbitrary positive start.
    freeAR(0) <- ar_set
    pcells(0) <- p_init

    # Derived observables reported in the paper's figures.
    totalT <- freeT + ctar # Figure 6b Total T
    totalDHT <- freeDHT + cdar # Figure 6b Total DHT
    totalAR <- freeAR + ctar + cdar # Figure 6b Total AR (= Rt at steady state)
    turnover <- Nsig # per-capita turnover rate; at steady state Msig = Nsig (Figure 10)
  })
}
