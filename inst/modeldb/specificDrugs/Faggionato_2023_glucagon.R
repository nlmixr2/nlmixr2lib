Faggionato_2023_glucagon <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous glucagon in 53",
    "healthy adults whose endogenous glucagon and insulin secretion was",
    "suppressed by a somatostatin infusion. Linear elimination from the",
    "central compartment and a zero-order delay (t0) between switching on",
    "the infusion pump and glucagon reaching the circulation. Fixed",
    "allometric scaling: total body mass on the central volume (exponent 1)",
    "and body surface area on clearance and intercompartmental clearance",
    "(exponent 3/4) and on the peripheral volume (exponent 1). Log-normal",
    "between-subject variability on all five parameters with a CL-V1",
    "correlation; combined additive + proportional residual error with both",
    "coefficients fixed to the assay quality-control values.",
    sep = " "
  )
  reference <- paste(
    "Faggionato E, Laurenti MC, Vella A, Dalla Man C. Nonlinear Mixed",
    "Effects Modeling of Glucagon Kinetics in Healthy Subjects. IEEE Trans",
    "Biomed Eng. 2023;70(9):2733-2740. doi:10.1109/TBME.2023.3262974",
    sep = " "
  )
  vignette <- "Faggionato_2023_glucagon"

  # Faggionato 2023 eq. (1)-(2): Q (pmol) is the amount of glucagon, ir
  # (pmol/min) the infusion rate, y (pmol/L) the plasma concentration; the
  # rate constants are in min^-1 and Table III reports CL and BCL in L/min,
  # volumes in L and t0 in min. Amount / volume is therefore pmol/L directly.
  units <- list(time = "min", dosing = "pmol", concentration = "pmol/L")

  dosing <- "central"

  compartmentData <- list(
    central = list(
      analyte = "glucagon",
      units = "pmol",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "glucagon",
      units = "pmol",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Total body mass (body weight), the allometric size covariate on the central volume V1",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Faggionato 2023 eq. (10): V1 = V1pop * (TBM / TBM-bar) * exp(eta),",
        "a fixed linear (exponent 1) allometric term. TBM-bar is the",
        "population mean body size (eq. (7): 'W-bar is the mean body size",
        "in the population'); Table I reports TBM 81.3 +/- 15.3 kg, so 81.3",
        "kg is used. Eq. (6) instead describes covariate centring on the",
        "population median, which is not reported. Baseline value."
      ),
      source_name = "TBM"
    ),
    BSA = list(
      description = "Body surface area, the allometric size covariate on CL, BCL (Q) and V2",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Faggionato 2023 eq. (10): CL and BCL scale with (BSA / BSA-bar)^(3/4)",
        "and V2 with (BSA / BSA-bar)^1, all exponents fixed (Allometric",
        "Scaling section: 'without the need of estimating additional",
        "parameters'). BSA-bar is the population mean (eq. (7)); Table I",
        "reports BSA 1.92 +/- 0.22 m^2, so 1.92 m^2 is used. The BSA formula",
        "is not stated. Baseline value."
      ),
      source_name = "BSA"
    )
  )

  # Covariates Faggionato 2023 screened (Table II-C and Discussion) but did
  # not retain in the final model.
  covariatesDataExcluded <- list(
    LBM = list(
      description = "Lean body mass",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Tested as an allometric size descriptor on CL, V1, V2 and BCL",
        "(Table II-C); not selected. Table I: 47.1 +/- 10.4 kg."
      )
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = paste(
        "Tested as an allometric size descriptor (Table II-C); not selected.",
        "Table I: 170 +/- 9.8 cm."
      )
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = paste(
        "Tested as an allometric size descriptor (Table II-C); not selected.",
        "Table I: 28.2 +/- 3.9 kg/m^2."
      )
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Discussion: age and gender were tried but degraded the precision",
        "of the estimates unacceptably and were excluded; functional form",
        "not reported. Table I: 54.5 +/- 12.5 years."
      )
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Discussion: tried as a covariate and excluded for the same reason",
        "as age. 36 of 53 subjects were female."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 53L,
    n_studies = 1L,
    age_mean_sd = "54.5 +/- 12.5 years",
    weight_mean_sd = "81.3 +/- 15.3 kg",
    lbm_mean_sd = "47.1 +/- 10.4 kg",
    height_mean_sd = "170 +/- 9.8 cm",
    bmi_mean_sd = "28.2 +/- 3.9 kg/m^2",
    bsa_mean_sd = "1.92 +/- 0.22 m^2",
    sex_female_pct = 67.9,
    disease_state = "healthy, non-diabetic adults",
    dose_range = paste(
      "Constant intravenous glucagon infusion from t = 120 to 300 min during",
      "a somatostatin (60 ng/kg/min) pancreatic clamp started at t = 0"
    ),
    regions = "United States (Mayo Clinic, Rochester, MN)",
    notes = paste(
      "Same database as Laurenti 2020 (Am J Physiol Endocrinol Metab",
      "320:E71-E77), which analysed 51 of the 53 subjects. Glucagon was",
      "measured by two-site ELISA (LLoD 1.7 pmol/L, upper limit 130 pmol/L)",
      "at 120-300 min; data below the LLoD were handled as censored in the",
      "Monolix SAEM likelihood. Only data from t >= 120 min entered the fit.",
      "Table I prints the sex split as '36 / 37 females / males'; the",
      "Database section states 36 females and 17 males (53 total)."
    )
  )

  ini({
    # Final estimates, Faggionato 2023 Table III ('Estimated Model
    # Parameters'), for a subject at the population-mean TBM (81.3 kg) and
    # BSA (1.92 m^2).
    lcl <- log(1.25); label("Clearance CL (L/min)") # Table III 'CLpop = 1.25 L/min' (RSE 3%)
    lvc <- log(5.46); label("Central volume of distribution V1 (L)") # Table III 'V1pop = 5.46 L' (RSE 7%)
    lq <- log(0.42); label("Between-compartment clearance BCL (L/min)") # Table III 'BCLpop = 0.42 L/min' (RSE 12%)
    lvp <- log(5.51); label("Peripheral volume of distribution V2 (L)") # Table III 'V2pop = 5.51 L' (RSE 42%)
    ltlag <- log(10.55); label("Infusion delay t0 (min)") # Table III 't0pop = 10.55 min' (RSE 7%)

    # Fixed allometric exponents, eq. (8)-(10) and Allometric Scaling section.
    cov_bsa_cl_q <- fixed(0.75); label("Allometric exponent of BSA on CL and BCL (unitless)") # eq. (10) '(BSA/BSA-bar)^(3/4)' on CL and BCL; eq. (9)
    cov_wt_vc <- fixed(1); label("Allometric exponent of TBM on V1 (unitless)") # eq. (10) 'V1 = V1pop (TBM/TBM-bar)'; eq. (8) linear for volumes
    cov_bsa_vp <- fixed(1); label("Allometric exponent of BSA on V2 (unitless)") # eq. (10) 'V2 = V2pop (BSA/BSA-bar)'; eq. (8)

    # Table III reports the SD of each log-normal random effect (omega);
    # variances are omega^2. Covariance CL-V1 = rho * omega_CL * omega_V1 =
    # 0.75 * 0.19 * 0.38 = 0.05415 (eq. (11) block structure).
    etalcl + etalvc ~ c(0.0361, 0.05415, 0.1444) # Table III 'omega_CL = 0.19', 'omega_V1 = 0.38', 'rho_CL,V1 = 0.75'
    etalq ~ 0.2401 # Table III 'omega_BCL = 0.49'
    etalvp ~ 6.0516 # Table III 'omega_V2 = 2.46'
    etaltlag ~ 0.2304 # Table III 'omega_t0 = 0.48'

    # Error model section: SD = a + b * y with a and b 'fixed to 0.07 pmol/L
    # and 0.049, respectively, that were determined experimentally by the
    # quality control of the Mayo Clinic laboratory'.
    addSd <- fixed(0.07); label("Additive residual error a (pmol/L)") # Error model section 'a ... 0.07 pmol/L' (fixed)
    propSd <- fixed(0.049); label("Proportional residual error b (fraction)") # Error model section 'b ... 0.049' (fixed)
  })

  model({
    # Individual parameters, Faggionato 2023 eq. (10); reference sizes are
    # the Table I population means.
    cl <- exp(lcl + etalcl) * (BSA / 1.92)^cov_bsa_cl_q
    vc <- exp(lvc + etalvc) * (WT / 81.3)^cov_wt_vc
    q <- exp(lq + etalq) * (BSA / 1.92)^cov_bsa_cl_q
    vp <- exp(lvp + etalvp) * (BSA / 1.92)^cov_bsa_vp
    tlag <- exp(ltlag + etaltlag)

    # Eq. (3)-(4): CL = V1 k01, BCL = V1 k21 = V2 k12 (paper indexing:
    # k21 is central -> peripheral, k12 is peripheral -> central).
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Eq. (2): glucagon enters the central compartment as ir(t - t0).
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(central) <- tlag

    # Eq. (2): y = Q1 / V1 (pmol / L).
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
