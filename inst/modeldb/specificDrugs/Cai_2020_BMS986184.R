Cai_2020_BMS986184 <- function() {
  description <- "Two-compartment quasi-steady-state (QSS) two-target TMDD population PK/target-engagement model for BMS-986184, an anti-interferon-gamma-induced protein 10 (IP-10/CXCL10) human IgG monoclonal antibody, in healthy adults (Cai 2020; first-in-human SAD/MAD study IM012-004, NCT02864264). Total drug in central with first-order SC absorption and bioavailability, linear elimination of free drug, free-drug distribution to a peripheral compartment, QSS binding to soluble IP-10 (total IP-10 state with zero-order production stimulated by an Emax function of free drug, first-order degradation of free IP-10 and internalization of the drug-IP-10 complex), and a Michaelis-Menten elimination term for a second, unobserved low-affinity target (hypothesised MIG/CXCL9). Doses and concentrations are on the molar scale (nmol, nmol/L). Outputs: total BMS-986184 (Cc), free IP-10 (Ctarget) and total IP-10 (Ctotal_target), each with combined proportional and additive residual error. No covariates."
  reference <- "Cai W, Leil TA, Gibiansky L, Krishna M, Zhang H, Gu H, Sun H, Throup J, Banerjee S, Girgis I. Modeling and Simulation of the Pharmacokinetics and Target Engagement of an Antagonist Monoclonal Antibody to Interferon-gamma-Induced Protein 10, BMS-986184, in Healthy Participants to Guide Therapeutic Dosing. Clin Pharmacol Drug Dev. 2020;9(6):689-698. doi:10.1002/cpdd.784"
  vignette <- "Cai_2020_BMS986184"
  dosing <- c("depot", "central")
  units <- list(
    time = "h",
    dosing = "nmol",
    concentration = "nmol/L (total BMS-986184: Cc; free IP-10: Ctarget; total IP-10: Ctotal_target)"
  )

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "BMS-986184", units = "nmol", specimen = "administration site", verified = TRUE),
    central = list(
      analyte = "BMS-986184 (total: free + IP-10-bound)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(analyte = "BMS-986184 (free)", units = "nmol", specimen = "tissue", verified = TRUE),
    target_total = list(
      analyte = "IP-10/CXCL10 (total: free + BMS-986184-bound)",
      units = "nmol/L",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 54L,
    n_studies = 1L,
    n_observations = "744 BMS-986184, 523 free IP-10 and 523 total IP-10 serum concentrations (348 free and 21 total IP-10 below LLOQ, handled with the M3 method)",
    age_range = "18-51 years (all < 65)",
    sex_female_pct = 29.6,
    race_ethnicity = c(White = 79.6, Asian = 14.8, Other = 5.6),
    disease_state = "Healthy adult volunteers",
    dose_range = "Single IV doses 30, 37.5, 100, 200 and 300 mg; single SC doses 100 and 200 mg; IV 75 or 200 mg Q2W for 2 doses (6 active participants per panel)",
    regions = "Australia (Nucleus Network, Melbourne)",
    baseline_ip10 = "Typical baseline total = free IP-10 = Kin/Kdeg = 0.020/1.247 = 0.016 nmol/L (model-derived; observed baselines not tabulated)",
    notes = "Demographics from Cai 2020 Table 1 (BMS-986184 arms only: 16/54 female; 43 White, 8 Asian (Indian, Chinese or other), 3 other). The 18 placebo recipients were not in the analysis data set. Body weight was not reported. Dose and concentration data were converted to molar units for the fit; the drug assay LLOQ is 0.67 nmol/L = 100 ng/mL, free IP-10 LLOQ 0.0012 nmol/L = 10 pg/mL, total IP-10 LLOQ 0.012 nmol/L = 100 pg/mL."
  )

  ini({
    # Fixed effects: Cai 2020 Table 2 (each reported as exp(theta)); structure and
    # parameterisation from the NONMEM control stream in the Supporting Information.
    lcl <- log(0.021); label("Linear clearance of free drug CL (L/h)") # Table 2 CL 0.021 L/h (exp(theta1))
    lvc <- log(3.521); label("Central volume of distribution VC (L)") # Table 2 VC 3.521 L (exp(theta2))
    lq <- log(0.031); label("Intercompartmental clearance Q (L/h)") # Table 2 Q 0.031 L/h (exp(theta3))
    lvp <- log(3.255); label("Peripheral volume of distribution VP (L)") # Table 2 VP 3.255 L (exp(theta4))
    lka <- log(0.009); label("First-order SC absorption rate constant Ka (1/h)") # Table 2 Ka 0.009 1/h (exp(theta5))
    lkin <- log(0.020); label("Zero-order IP-10 production rate Kin (nmol/L/h)") # Table 2 Kin 0.020 nmol/(L h) (exp(theta6))
    lkdeg <- log(1.247); label("First-order free IP-10 degradation rate constant Kdeg (1/h)") # Table 2 Kdeg 1.247 1/h (exp(theta7))
    lkint <- log(0.109); label("Drug-IP-10 complex internalization rate constant Kint (1/h)") # Table 2 Kint 0.109 1/h (exp(theta8))
    lkss <- log(0.002); label("Quasi-steady-state constant KSS for drug-IP-10 binding (nmol/L)") # Table 2 KSS 0.002 nmol/L (exp(theta9))
    lfdepot <- log(0.787); label("SC bioavailability F1 (fraction)") # Table 2 F1 0.787 (exp(theta10))
    lemax <- log(6.367); label("Maximum fractional stimulation of IP-10 production by drug EMAX (unitless)") # Table 2 EMAX 6.367 (exp(theta11))
    lec50 <- log(96.57); label("Free drug concentration at half-maximal stimulation EC50 (nmol/L)") # Table 2 EC50 96.57 nmol/L (exp(theta12))
    lvmax <- log(0.146); label("Maximum rate of second-target (Michaelis-Menten) elimination VMAX (nmol/L/h)") # Table 2 VMAX 0.146 nmol/(L h) (exp(theta13))
    lkm <- log(2.886); label("Michaelis-Menten constant of second-target elimination Km (nmol/L)") # Table 2 Km 2.886 nmol/L (exp(theta14))

    # IIV: Table 2 'Random effects' (variances of log-normal etas, diagonal OMEGA).
    etalcl ~ 0.419 # Table 2 omega2 CL = 0.419
    etalvc ~ 0.036 # Table 2 omega2 VC = 0.036
    etalq ~ 0.769 # Table 2 omega2 Q = 0.769
    etalvp ~ 0.492 # Table 2 omega2 VP = 0.492
    etalka ~ 0.181 # Table 2 omega2 Ka = 0.181
    etalkin ~ 0.117 # Table 2 omega2 Kin = 0.117
    etalkdeg ~ 0.031 # Table 2 omega2 Kdeg = 0.031
    etalkint ~ 0.034 # Table 2 omega2 Kint = 0.034
    etalkss ~ 3.181 # Table 2 omega2 KSS = 3.181
    etalfdepot ~ 0.260 # Table 2 omega2 F1 = 0.260
    etalemax ~ 0.347 # Table 2 omega2 EMAX = 0.347
    etalec50 ~ 3.503 # Table 2 omega2 EC50 = 3.503
    etalvmax ~ fixed(0.010) # Table 2 omega2 VMAX = 0.010 (asterisk: not estimated); control stream OMEGA 13
    etalkm ~ fixed(0.010) # Table 2 omega2 KM = 0.010 (asterisk: not estimated); control stream OMEGA 14

    # Residual error. Drug: Table 2 Sigma(1,1) and Sigma(2,2) are VARIANCES
    # (Y = IPRED*(1 + ERR(1)) + EPS(2)), so the SDs are their square roots.
    propSd <- 0.2; label("Proportional residual error, total BMS-986184 (fraction)") # Table 2 sigma2 p_drug = 0.040 -> sqrt = 0.2
    addSd <- 0.7477; label("Additive residual error, total BMS-986184 (nmol/L)") # Table 2 sigma2 a_drug = 0.559 nM^2 -> sqrt = 0.7477
    # IP-10 analytes: Table 2 theta15-theta18 multiply ERR() terms whose SIGMA is
    # fixed to 1 in the control stream (Y = IPRED + IPRED*THETA(15)*ERR(3) + THETA(16)*ERR(4)),
    # so these thetas are standard deviations even though Table 2 lists them as sigma2.
    propSd_Ctarget <- 0.433; label("Proportional residual error, free IP-10 (fraction)") # Table 2 theta15 sigma p_free_ip10 = 0.433
    addSd_Ctarget <- 0; label("Additive residual error, free IP-10 (nmol/L)") # Table 2 theta16 sigma a_free_ip10 printed 0.000 (95% CI 0-0.001)
    propSd_Ctarget_total <- 0.369; label("Proportional residual error, total IP-10 (fraction)") # Table 2 theta17 sigma p_total_ip10 = 0.369
    addSd_Ctarget_total <- 0.007; label("Additive residual error, total IP-10 (nmol/L)") # Table 2 theta18 sigma a_total_ip10 = 0.007
  })

  model({
    # Individual parameters (control stream $PK: P = EXP(MU + ETA) for every parameter)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    ka <- exp(lka + etalka)
    kin <- exp(lkin + etalkin)
    kdeg <- exp(lkdeg + etalkdeg)
    kint <- exp(lkint + etalkint)
    kss <- exp(lkss + etalkss)
    fdepot <- exp(lfdepot + etalfdepot)
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50 + etalec50)
    vmax <- exp(lvmax + etalvmax)
    km <- exp(lkm + etalkm)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    rbase <- kin / kdeg

    # QSS free drug concentration (control stream $DES CONC2). `central` is the
    # total drug amount (nmol); `total_target` is the total IP-10 concentration (nM).
    Cc_total <- central / vc
    Cc_unbound <- 0.5 * ((Cc_total - target_total - kss) + sqrt((Cc_total - target_total - kss)^2 + 4 * kss * Cc_total))

    # Linear and IP-10-mediated elimination act on free drug / complex; the
    # Michaelis-Menten second-target term multiplies the TOTAL amount by
    # vmax/(cfree + km), exactly as in the control stream (VMAX*A(2)/(CONC2+KM)).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kint * target_total * Cc_unbound * vc / (kss + Cc_unbound) -
      (kel + k12) * Cc_unbound * vc + k21 * peripheral1 - vmax * central / (Cc_unbound + km)
    d/dt(peripheral1) <- k12 * Cc_unbound * vc - k21 * peripheral1
    d/dt(target_total) <- kin * (1 + emax * Cc_unbound / (ec50 + Cc_unbound)) - kdeg * target_total -
      (kint - kdeg) * target_total * Cc_unbound / (kss + Cc_unbound)
    target_total(0) <- rbase

    f(depot) <- fdepot

    # Observations (control stream $ERROR): total drug A(2)/VC, free IP-10
    # A(4)*KSS/(KSS + CONC) and total IP-10 A(4), all in nmol/L.
    Cc <- Cc_total
    Ctarget <- target_total * kss / (kss + Cc_unbound)
    Ctarget_total <- target_total
    Cc ~ prop(propSd) + add(addSd)
    Ctarget ~ prop(propSd_Ctarget) + add(addSd_Ctarget)
    Ctarget_total ~ prop(propSd_Ctarget_total) + add(addSd_Ctarget_total)
  })
}
