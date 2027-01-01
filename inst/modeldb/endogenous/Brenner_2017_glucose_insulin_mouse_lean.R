Brenner_2017_glucose_insulin_mouse_lean <- function() {
  description <- paste(
    "QSP. Preclinical (mouse, B6D2F1). Mechanistic glucose-insulin homeostasis",
    "model for intraperitoneal glucose tolerance test (IPGTT) in lean chow-fed",
    "male B6D2F1 mice (Brenner 2017, Table 2 Lean column; companion to",
    "Brenner_2017_glucose_insulin_mouse_hfd). Three coupled linear ODEs adopted",
    "from Lombarte et al. (2013) track peritoneal glucose amount (depot_ip, mg),",
    "plasma glucose concentration (glucose, mg/dL), and plasma insulin",
    "concentration (insulin, pmol/L) following a 1 g/kg IP glucose bolus",
    "(typical 29.86 mg for a 29.86 g lean mouse). Plasma glucose dynamics",
    "combine hepatic glucose transfer k4*(I - Ipi) (release when I < Ipi,",
    "uptake when I > Ipi), insulin-dependent tissue uptake k2*I, zero-order",
    "insulin-independent tissue uptake k3, and peritoneal-to-blood entry k0*D;",
    "insulin dynamics combine glucose-stimulated pancreatic secretion k1*G and",
    "first-order clearance k6*I. Deterministic typical-value model using cohort",
    "mean estimates from n = 12 mice individually fitted in Arena/OptQuest",
    "(Table 2); no IIV or residual-error model was fitted or reported.",
    sep = " "
  )
  reference <- paste(
    "Brenner M, Abadi SEM, Balouchzadeh R, Lee HF, Ko HS, Johns M, Malik N,",
    "Lee JJ, Kwon G (2017). Estimation of insulin secretion, glucose uptake by",
    "tissues, and liver handling of glucose using a mathematical model of",
    "glucose-insulin homeostasis in lean and obese mice. Heliyon 3(6):e00310.",
    "doi:10.1016/j.heliyon.2017.e00310. PMID: 28626803; PMCID: PMC5463011.",
    "Structural equations adopted from Lombarte M, Lupo M, Campetelli G,",
    "Basualdo M, Rigalli A (2013) Math Biosci 245:269-277",
    "doi:10.1016/j.mbs.2013.07.017.",
    sep = " "
  )
  vignette <- "Brenner_2017_glucose_insulin"

  paper_specific_parameters <- c(
    "lthreshold_insulin_liver",
    "lk_uptake_glucose_insulin_independent",
    "lk_hepatic_glucose",
    "lk_depot_ip_glucose",
    "lk_secretion_insulin",
    "lk_uptake_glucose_insulin_dependent"
  )
  units <- list(
    time = "min",
    dosing = "mg",
    concentration = "mg/dL"
  )
  dosing <- "depot_ip"

  # Verified against Brenner 2017 Table 1 and Materials and methods.
  # State `depot_ip` holds peritoneal glucose amount (D, mg); `glucose` holds
  # plasma glucose concentration (G, mg/dL); `insulin` holds plasma insulin
  # concentration (I, pmol/L).
  compartmentData <- list(
    depot_ip = list(analyte = "glucose", units = "mg", specimen = "administration site", verified = TRUE),
    glucose = list(analyte = "glucose", units = "mg/dL", specimen = "plasma", verified = TRUE),
    insulin = list(analyte = "insulin", units = "pmol/L", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "mouse (B6D2F1, male)",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "17-19 weeks at IPGTT (4-6 weeks at arrival, 1 week acclimation, 3 months lean chow diet)",
    weight_range = "29.86 +/- 0.46 g (mean +/- SEM, n = 12; Fig. 1A)",
    sex_female_pct = 0,
    disease_state = paste(
      "Healthy lean male B6D2F1 mice (C57BL/6 x DBA/2 F1 hybrids) fed standard",
      "lean chow (13.4% kcal fat per Methods; Abstract states 11% fat) for 3",
      "months; 5-h fasting blood glucose 121.91 +/- 2.26 mg/dL (mean +/- SEM).",
      sep = " "
    ),
    dose_range = paste(
      "Single intraperitoneal bolus of 1 g/kg glucose after a 5-h fast",
      "(typical dose 29.86 mg for the cohort mean body weight of 29.86 g).",
      sep = " "
    ),
    regions = "United States (Southern Illinois University Edwardsville, Edwardsville, IL)",
    notes = paste(
      "Lean cohort (n = 12 of 24 total mice; companion high-fat-diet cohort of",
      "n = 12 is packaged in Brenner_2017_glucose_insulin_mouse_hfd). Tail-tip",
      "blood glucose measured with Contour meter at 0, 1-16 min (q1 min),",
      "18-30 min (q2 min), 35-60 min (q5 min), and 75-120 min (q15 min). Basal",
      "plasma insulin was assayed by RIA (~300 pmol/L) as an initial simulation",
      "input, then 9 parameters (basal insulin, Ipi, k0, k1, k2, k3, k4, k6,",
      "ka) were estimated per mouse by SSE minimization in Arena/OptQuest.",
      "Table 2 reports cohort arithmetic means +/- SEM; Table 3 reports the",
      "9x9 Pearson correlation matrix across individual mouse fits.",
      sep = " "
    )
  )

  ini({
    # -------------------------------------------------------------------------
    # Measured cohort-mean fasting blood glucose at t = 0 (not estimated by
    # OptQuest; held fixed at the measured cohort mean from Abstract / Results
    # / Fig. 1B).
    # -------------------------------------------------------------------------
    lrbase_glucose <- fixed(log(121.91)) ; label("Fasting plasma glucose concentration at t = 0, measured cohort mean (mg/dL)")  # Abstract, Results, Fig. 1B: 121.91 +/- 2.26 mg/dL (mean +/- SEM, n = 12)

    # -------------------------------------------------------------------------
    # Nine parameters estimated per mouse by Arena/OptQuest SSE minimization
    # (Brenner 2017 Table 2, Lean column; cohort arithmetic means across n = 12
    # mice; all positive quantities stored on the log scale).
    # -------------------------------------------------------------------------
    lrbase_insulin <- log(218.13)        ; label("Basal plasma insulin concentration at t = 0 (pmol/L)")                                    # Table 2 Lean, row 'Basal Insulin': 218.13 +/- 51.58 pmol/L
    lthreshold_insulin_liver           <- log(490.53)        ; label("Plasma insulin threshold where liver switches from glucose release to uptake Ipi (pmol/L)") # Table 2 Lean, row 'IPI': 490.53 +/- 62.34 pmol/L
    lk_depot_ip_glucose            <- log(0.658)         ; label("Rate constant of glucose entering blood from peritoneal cavity k0 (1/(dL*min))")           # Table 2 Lean, row 'K0': 0.658 +/- 0.042 dL^-1 min^-1
    lk_secretion_insulin            <- log(0.714)         ; label("Rate constant of pancreatic insulin secretion k1 (pmol*dL/(min*mg*L))")                   # Table 2 Lean, row 'K1': 0.714 +/- 0.073 pmol dL min^-1 mg^-1 L^-1
    lk_uptake_glucose_insulin_dependent            <- log(0.04)          ; label("Rate constant of insulin-dependent glucose transfer to tissues k2 (mg*L/(dL*min*pmol))")  # Table 2 Lean, row 'K2': 0.04 +/- 0.007 mg L dL^-1 min^-1 pmol^-1
    lk_uptake_glucose_insulin_independent            <- log(6.039)         ; label("Rate constant of insulin-independent glucose transfer to tissues k3 (mg/(dL*min))")       # Table 2 Lean, row 'K3': 6.039 +/- 0.881 mg dL^-1 min^-1
    lk_hepatic_glucose            <- log(0.057)         ; label("Rate constant of hepatic glucose transfer k4 (mg*L/(dL*min*pmol))")                       # Table 2 Lean, row 'K4': 0.057 +/- 0.008 mg L dL^-1 min^-1 pmol^-1
    lkel_insulin            <- log(0.440)         ; label("Rate constant of insulin clearance from blood k6 (1/min)")                                # Table 2 Lean, row 'K6': 0.440 +/- 0.063 min^-1
    lka            <- log(0.060)         ; label("Rate constant of glucose leaving peritoneal cavity ka (1/min)")                           # Table 2 Lean, row 'Ka': 0.060 +/- 0.016 min^-1
  })

  model({
    # Back-transformed positive parameters.
    rbase_glucose <- exp(lrbase_glucose)
    rbase_insulin <- exp(lrbase_insulin)
    threshold_insulin_liver           <- exp(lthreshold_insulin_liver)
    k_depot_ip_glucose            <- exp(lk_depot_ip_glucose)
    k_secretion_insulin            <- exp(lk_secretion_insulin)
    k_uptake_glucose_insulin_dependent            <- exp(lk_uptake_glucose_insulin_dependent)
    k_uptake_glucose_insulin_independent            <- exp(lk_uptake_glucose_insulin_independent)
    k_hepatic_glucose            <- exp(lk_hepatic_glucose)
    kel_insulin            <- exp(lkel_insulin)
    ka            <- exp(lka)

    # Brenner 2017 Eqs. (1)-(3) (adopted from Lombarte et al. 2013):
    #   dG/dt = -k4 * (I - Ipi) - k2 * I - k3 + k0 * D   (Eq. 1; mg/(dL*min))
    #   dI/dt =  k1 * G - k6 * I                         (Eq. 2; pmol/(L*min))
    #   dD/dt = -ka * D                                  (Eq. 3; mg/min)
    d/dt(depot_ip) <- -ka * depot_ip
    d/dt(glucose)  <- -k_hepatic_glucose * (insulin - threshold_insulin_liver) - k_uptake_glucose_insulin_dependent * insulin - k_uptake_glucose_insulin_independent + k_depot_ip_glucose * depot_ip
    d/dt(insulin)  <-  k_secretion_insulin * glucose - kel_insulin * insulin

    # Initial conditions at t = 0 (pre-IPGTT 5-h fasted state).
    # Note: Arena/OptQuest fitted the 9 individual-mouse parameters without
    # constraining (G(0), I(0)) to equal the ODE equilibrium
    # (Iss = (k4*Ipi - k3)/(k4 + k2), Gss = (k6/k1)*Iss).
    glucose(0) <- rbase_glucose
    insulin(0) <- rbase_insulin

    # Concentration aliases matching state scales.
    Gc <- glucose
    Ic <- insulin
  })
}
