Avedissian_2019_cefepime_rat <- function() {
  description <- paste(
    "Preclinical (rat). Four-compartment population PK model for intravenous",
    "cefepime in male Sprague-Dawley rats describing total plasma and cerebral",
    "spinal fluid (CSF) concentrations: a central (plasma) compartment exchanging",
    "reversibly with a peripheral compartment (K12, K21), transferring via a",
    "single first-order CSF lag compartment (lat1; K13 -> K34) into the CSF",
    "compartment, returning from CSF to central (K41), with first-order",
    "elimination (kel) from central. Fitted nonparametrically in Pmetrics 1.5.0",
    "(NPAG); no covariates entered the final model. Between-animal variability",
    "from the discrete NPAG support distribution is approximated as independent",
    "log-normal marginals matched to the printed median and CV%. Residual error",
    "uses the paper's linear assay-error polynomial (combined1) at gamma = 1",
    "because the fitted multiplicative gamma factor was not published.",
    sep = " "
  )
  reference <- paste(
    "Avedissian SN, Pais G, Joshi MD, Rhodes NJ, Scheetz MH.",
    "A Translational Pharmacokinetic Rat Model of Cerebral Spinal Fluid and",
    "Plasma Concentrations of Cefepime.",
    "mSphere. 2019;4(1):e00595-18. doi:10.1128/mSphere.00595-18.",
    "PMID: 30700511; PMCID: PMC6354808.",
    sep = " "
  )
  vignette <- "Avedissian_2019_cefepime_rat"
  paper_specific_parameters <- c("lk_lat1_csf")
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "cefepime", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "cefepime", units = "mg", specimen = "plasma", verified = TRUE),
    lat1 = list(analyte = "cefepime", units = "mg", specimen = "not applicable", verified = TRUE),
    csf = list(analyte = "cefepime", units = "mg", specimen = "CSF", verified = TRUE)
  )

  population <- list(
    species = "rat (Sprague-Dawley; male)",
    n_subjects = 11L,
    n_studies = 1L,
    n_observations = paste(
      "98 plasma concentrations (9 per rat across all 11 rats, minus 1 excluded",
      "5,082 ug/mL outlier suspected of syringe contamination) and a median of",
      "6 CSF concentrations per rat among the 7 rats with patent intracisternal",
      "catheters (4 rats had catheter occlusion prior to any CSF sample)."
    ),
    weight_range = "mean 306 g (range and SD not reported)",
    sex_female_pct = 0,
    disease_state = paste(
      "Healthy (uninfected, non-inflamed meninges) male Sprague-Dawley rats",
      "with surgically implanted internal jugular vein and intracisternal",
      "catheters."
    ),
    dose_range = paste(
      "Cefepime hydrochloride 150 mg/kg/day (approximately 45.9 mg for a 306 g",
      "rat) administered intravenously over 2 min once every 24 h for 4 days",
      "(allometrically scaled to a 24 mg/kg human dose)."
    ),
    regions = "United States (Midwestern University, Downers Grove, Illinois)",
    notes = paste(
      "Study design and cohort details from Materials and Methods 'Experimental",
      "design and animals', Results 'Characteristics of animal cohort', and",
      "Table 4 (staggered 4-day blood and CSF sampling protocol). Total (not",
      "unbound) cefepime concentrations were quantified by LC-MS/MS (linear",
      "0.5-60 ug/mL in plasma and 0.125-40 ug/mL in CSF; 1 ug/mL = 1 mg/L).",
      "Fitted nonparametrically using the NPAG algorithm in Pmetrics 1.5.0 for",
      "R 3.2.1; final 4-compartment lag model selected on lowest AIC (528.3 in",
      "Table 1; Results text prints 509, which matches the Table 1 -2LL column)",
      "and predictive performance (Bayesian R^2 = 0.956 plasma, 0.565 CSF)."
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Structural parameters: Avedissian 2019 Table 2 'Median parameter values
    # from final model' and Results 'Cefepime PK models'. NPAG estimates a
    # discrete nonparametric support distribution; each typical value is the
    # printed median encoded as exp(mu) of a log-normal marginal. Volumes are
    # absolute (liters per rat, not normalized to kg); doses are absolute mg.
    # ------------------------------------------------------------------------
    lkel <- log(3.15); label("Elimination rate constant from central compartment, kel (1/h)") # Table 2 & Results: kel median 3.15 1/h (CV 7.52%, Table 2 rounded 7.5%, var 0.059)
    lvc <- log(0.11); label("Central (plasma) volume of distribution, Vc (L)") # Table 2 & Results: Vc median 0.11 L (CV 22.9%, var 0.001)
    lv_csf <- log(0.14); label("CSF compartment volume of distribution, VCSF (L)") # Table 2 & Results: VCSF median 0.14 L (CV 64.4%, var 0.014)
    lk12 <- log(18.20); label("Transfer rate constant central to peripheral1, K12 (1/h)") # Table 2 & Results: K12 median 18.20 1/h (CV 40.17%, Table 2 rounded 40.2%, var 45.55)
    lk21 <- log(41.98); label("Transfer rate constant peripheral1 to central, K21 (1/h)") # Table 2 & Results: K21 median 41.98 1/h (CV 10%, var 16.668)
    lk_central_lat1 <- log(0.13); label("Transfer rate constant central to CSF lag compartment, K13 (1/h)") # Table 2 & Results: K13 median 0.13 1/h (CV 23.42%, Table 2 rounded 23.4%, var 0.001)
    lk_lat1_csf <- log(2.96); label("Transfer rate constant CSF lag compartment to CSF, K34 (1/h)") # Table 2 & Results: K34 median 2.96 1/h (CV 116.27%, Table 2 rounded 116.3%, var 180.807)
    lk_csf_central <- log(0.47); label("Transfer rate constant CSF to central compartment, K41 (1/h)") # Table 2 & Results: K41 median 0.47 1/h (CV 54.86%, Table 2 rounded 54.9%, var 0.101)

    # ------------------------------------------------------------------------
    # Inter-individual (between-animal) variability. NPAG produces a discrete
    # joint support-point distribution rather than an OMEGA matrix; no
    # off-diagonal covariances are reported. Each printed CV% from Results
    # prose (2 decimal places; Table 2 rounds the same values to 1 decimal
    # place) is mapped to a diagonal log-normal variance via
    # omega^2 = log(1 + CV^2).
    # ------------------------------------------------------------------------
    etalkel ~ 0.005639 # Results: kel CV 7.52% (Table 2: 7.5%) -> log(1 + 0.0752^2)
    etalvc ~ 0.051112 # Results & Table 2: Vc CV 22.9% -> log(1 + 0.229^2)
    etalv_csf ~ 0.346943 # Results & Table 2: VCSF CV 64.4% -> log(1 + 0.644^2)
    etalk12 ~ 0.149594 # Results: K12 CV 40.17% (Table 2: 40.2%) -> log(1 + 0.4017^2)
    etalk21 ~ 0.009950 # Results & Table 2: K21 CV 10% -> log(1 + 0.10^2)
    etalk_central_lat1 ~ 0.053398 # Results: K13 CV 23.42% (Table 2: 23.4%) -> log(1 + 0.2342^2)
    etalk_lat1_csf ~ 0.855211 # Results: K34 CV 116.27% (Table 2: 116.3%) -> log(1 + 1.1627^2)
    etalk_csf_central ~ 0.263104 # Results: K41 CV 54.86% (Table 2: 54.9%) -> log(1 + 0.5486^2)

    # ------------------------------------------------------------------------
    # Residual unexplained variability. Methods 'Cefepime PK model' specifies
    # the Pmetrics multiplicative (gamma) assay-error polynomial
    #   error = SD * gamma,   SD = C0 + C1 * Y
    # with plasma C0 = 0.25, C1 = 0.15 and CSF C0 = 0.0625, C1 = 0.15.
    # Methods prints 'ng/ml' after the CSF coefficients, which is a unit typo:
    # the LC-MS/MS assay is linear 0.5-60 ug/mL (plasma) and 0.125-40 ug/mL
    # (CSF), so C0 = LLOQ/2 is 0.25 mg/L (plasma) and 0.0625 mg/L (CSF), and
    # C1 = 0.15 is a dimensionless 15% proportional CV. Because the fitted
    # gamma multiplier is not published anywhere in the paper, the stated
    # assay constants are held with gamma assumed 1 (a lower bound on total
    # residual SD when gamma >= 1). Pmetrics sums C0 and C1*Y linearly, which
    # corresponds to nlmixr2 combined1().
    # ------------------------------------------------------------------------
    addSd <- fixed(0.25); label("Additive residual SD, plasma; assay C0, gamma assumed 1 (mg/L)") # Methods 'Cefepime PK model': plasma C0 = 0.25 (half of 0.5 ug/mL LLOQ)
    propSd <- fixed(0.15); label("Proportional residual SD, plasma; assay C1, gamma assumed 1 (fraction)") # Methods 'Cefepime PK model': plasma C1 = 0.15
    addSd_Ccsf <- fixed(0.0625); label("Additive residual SD, CSF; assay C0, gamma assumed 1 (mg/L)") # Methods 'Cefepime PK model': CSF C0 = 0.0625 (half of 0.125 ug/mL LLOQ; printed with unit typo ng/ml)
    propSd_Ccsf <- fixed(0.15); label("Proportional residual SD, CSF; assay C1, gamma assumed 1 (fraction)") # Methods 'Cefepime PK model': CSF C1 = 0.15 (dimensionless; printed with unit typo ng/ml)
  })

  model({
    # 1. Individual PK parameters (no covariates in the final model).
    kel <- exp(lkel + etalkel)
    vc <- exp(lvc + etalvc)
    v_csf <- exp(lv_csf + etalv_csf)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    k_central_lat1 <- exp(lk_central_lat1 + etalk_central_lat1)
    k_lat1_csf <- exp(lk_lat1_csf + etalk_lat1_csf)
    k_csf_central <- exp(lk_csf_central + etalk_csf_central)

    # 2. Four-compartment ODE system (Avedissian 2019 Figure 1):
    #    X1 = central (plasma), X2 = peripheral1, X3 = lat1 (CSF lag), X4 = csf.
    #    dX1/dt = R(t) - (K12 + K13 + Kel)*X1 + K21*X2 + K41*X4
    #    dX2/dt = K12*X1 - K21*X2
    #    dX3/dt = K13*X1 - K34*X3
    #    dX4/dt = K34*X3 - K41*X4
    d/dt(central) <- -(k12 + k_central_lat1 + kel) * central +
      k21 * peripheral1 + k_csf_central * csf
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(lat1) <- k_central_lat1 * central - k_lat1_csf * lat1
    d/dt(csf) <- k_lat1_csf * lat1 - k_csf_central * csf

    # 3. Observations and residual error. Doses in mg and volumes in L yield
    #    total cefepime concentrations in mg/L (= ug/mL). combined1() matches
    #    the linear Pmetrics assay-error sum SD = C0 + C1*Y.
    Cc <- central / vc
    Ccsf <- csf / v_csf

    Cc ~ add(addSd) + prop(propSd) + combined1()
    Ccsf ~ add(addSd_Ccsf) + prop(propSd_Ccsf) + combined1()
  })
}
