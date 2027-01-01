Faggionato_2021_insulinLispro <- function() {
  description <- paste(
    "Population PK model of subcutaneous insulin lispro absorption in adults with",
    "type 1 diabetes (Faggionato 2021; variability Model 11 on the Schiavon 2018",
    "structural model). Linear three-compartment model: the dose enters the",
    "non-monomeric subcutaneous pool (depot) after a lag time, from which insulin",
    "is either absorbed directly into plasma (ka) or dissociates into the monomeric",
    "subcutaneous pool (depot2, rate ktr = ka_depot2 + ktr_excess), which is",
    "absorbed into plasma (ka_depot2); plasma insulin is eliminated first-order",
    "(kel) from a body-weight-proportional volume. Log-normal IIV on every",
    "parameter with correlated IIV on vc, ka_depot2 and kel; body mass index on",
    "ka_depot2; combined additive + proportional residual error estimated",
    "separately for each of the three studies."
  )
  reference <- paste(
    "Faggionato E, Schiavon M, Dalla Man C. Modeling Between-Subject Variability",
    "in Subcutaneous Absorption of a Fast-Acting Insulin Analogue by a Nonlinear",
    "Mixed Effects Approach. Metabolites. 2021;11(4):235.",
    "doi:10.3390/metabo11040235"
  )
  vignette <- "Faggionato_2021_insulinLispro"
  units <- list(time = "min", dosing = "U", concentration = "uU/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline. The plasma insulin distribution volume VI is estimated per kg",
        "of body weight (Table 2, L/kg), so vc = VI * WT; equivalently the",
        "authors' per-kg dose u in Equation (3)."
      ),
      source_name = "BW"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline. Exponential deviation effect on ka_depot2 (Equation 12):",
        "exp(cov_bmi_ka_depot2 * (BMI - 24.6)). The paper centres BMI at 'the",
        "mean value of our database' without printing it; 24.6 kg/m^2 is the",
        "subject-weighted mean of the BMI computed from each study's printed",
        "mean weight and height (Section 2.1; 42/37/37 subjects)."
      ),
      source_name = "BMI"
    ),
    STUDY_SCHIAVON2018_CLAMP = list(
      description = paste(
        "Faggionato 2021 Study 2 indicator (1 = euglycaemic-clamp study with",
        "0.2 U/kg insulin lispro, radioimmunoassay BQL 5.5 uU/mL; reported in",
        "Schiavon 2018)"
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Study 1 when STUDY_SCHIAVON2018_MEAL is also 0)",
      notes = paste(
        "Selects the Study 2 residual-error pair (a2, b2). Structural",
        "parameters are shared across studies."
      ),
      source_name = "Study 2"
    ),
    STUDY_SCHIAVON2018_MEAL = list(
      description = paste(
        "Faggionato 2021 Study 3 indicator (1 = standardised-meal study with",
        "0.2 U/kg insulin lispro, radioimmunoassay BQL 5.6 uU/mL; reported in",
        "Schiavon 2018)"
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Study 1 when STUDY_SCHIAVON2018_CLAMP is also 0)",
      notes = paste(
        "Selects the Study 3 residual-error pair (a3, b3). Structural",
        "parameters are shared across studies."
      ),
      source_name = "Study 3"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "insulin lispro (non-monomeric)",
      units = "U",
      specimen = "administration site",
      verified = TRUE
    ),
    depot2 = list(
      analyte = "insulin lispro (monomeric)",
      units = "U",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "insulin lispro",
      units = "U",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 116L,
    n_studies = 3L,
    age_range = "study means 42-47 years (SD 11-13)",
    weight_range = "study means 74-81 kg (SD 8-10)",
    height_range = "study means 175-180 cm (SD 5-8)",
    sex_female_pct = NA_real_,
    disease_state = "type 1 diabetes",
    dose_range = paste(
      "single subcutaneous insulin lispro injection: 12 U (Study 1) or",
      "0.2 U/kg (Studies 2 and 3)"
    ),
    regions = "Germany (Profil Institute for Metabolic Research, Neuss)",
    notes = paste(
      "Section 2.1: Study 1 (n = 42; 42 +/- 11 years, 74 +/- 10 kg,",
      "175 +/- 8 cm) euglycaemic clamp, 12 U; Study 2 (n = 37; 47 +/- 12 years,",
      "80 +/- 8 kg, 180 +/- 5 cm) euglycaemic clamp, 0.2 U/kg; Study 3",
      "(n = 37; 44 +/- 13 years, 81 +/- 10 kg, 180 +/- 8 cm) standardised meal,",
      "0.2 U/kg. All after an overnight fast, injection at about noon.",
      "Plasma insulin lispro by radioimmunoassay; BQL samples discarded.",
      "Sex distribution not reported."
    )
  )

  ini({
    # Fixed effects -- Table 2 'Fixed effects' (Monolix 2020R1, SAEM)
    ltlag <- log(5.62); label("Absorption lag time tau (min)") # Table 2 'tau_pop' = 5.62 min
    lvc <- log(0.135); label("Plasma insulin distribution volume VI per kg body weight (L/kg)") # Table 2 'VI_pop' = 0.135 L/kg
    lktr_excess <- log(0.0155); label("Excess of the dissociation rate kd over ka_depot2, alpha = kd - ka2 (1/min)") # Table 2 'alpha_pop' = 0.0155 1/min
    lka <- log(0.000134); label("Direct absorption rate ka1, non-monomeric depot to plasma (1/min)") # Table 2 'ka1_pop' = 0.000134 1/min
    lka_depot2 <- log(0.0128); label("Absorption rate ka2, monomeric depot2 to plasma, at BMI 24.6 kg/m^2 (1/min)") # Table 2 'ka2_pop' = 0.0128 1/min
    lkel <- log(0.113); label("Plasma insulin elimination rate constant ke (1/min)") # Table 2 'ke_pop' = 0.113 1/min
    cov_bmi_ka_depot2 <- -0.0865; label("Exponential BMI effect on ka_depot2 per kg/m^2 deviation from 24.6 kg/m^2 (m^2/kg)") # Table 2 'beta_BMI,ka2' = -0.0865 m2/kg

    # IIV -- Table 2 'Standard deviations of the random effects' (omega, log
    # scale) squared to variances; correlations from Table 2 'Correlations
    # between random effects' as covariance = rho * omega_i * omega_j.
    etaltlag ~ 0.534361 # Table 2 omega_tau = 0.731 (0.731^2)
    etalktr_excess ~ 1.0404 # Table 2 omega_alpha = 1.02 (1.02^2)
    etalka ~ 3.4596 # Table 2 omega_ka1 = 1.86 (1.86^2)
    # Block order vc, ka_depot2, kel: omega_VI = 0.319, omega_ka2 = 0.322,
    # omega_ke = 0.303; rho_VI,ka2 = 0.681, rho_VI,ke = -0.579, rho_ka2,ke = -0.506
    etalvc + etalka_depot2 + etalkel ~ c(
      0.101761,
      0.069951, 0.103684,
      -0.055964, -0.049368, 0.091809
    ) # Table 2 omegas and rhos (Equation 13)

    # Residual error -- Equation (7) v = sqrt(a^2 + b^2 y^2) eps, one (a, b)
    # pair per study (Section 2.2.3; Table 2 'Error model parameters')
    addSd_Cc_study1 <- 1.96; label("Additive residual error, Study 1 (uU/mL)") # Table 2 'a1' = 1.96 uU/mL
    propSd_Cc_study1 <- 0.0773; label("Proportional residual error, Study 1 (fraction)") # Table 2 'b1' = 0.0773
    addSd_Cc_study2 <- 2.33; label("Additive residual error, Study 2 (uU/mL)") # Table 2 'a2' = 2.33 uU/mL
    propSd_Cc_study2 <- 0.0516; label("Proportional residual error, Study 2 (fraction)") # Table 2 'b2' = 0.0516
    addSd_Cc_study3 <- 2.77; label("Additive residual error, Study 3 (uU/mL)") # Table 2 'a3' = 2.77 uU/mL
    propSd_Cc_study3 <- 0.0559; label("Proportional residual error, Study 3 (fraction)") # Table 2 'b3' = 0.0559
  })

  model({
    # Individual parameters (Equation 12); every parameter is log-normal
    tlag <- exp(ltlag + etaltlag)
    vc <- exp(lvc + etalvc) * WT
    ktr_excess <- exp(lktr_excess + etalktr_excess)
    ka <- exp(lka + etalka)
    ka_depot2 <- exp(
      lka_depot2 + cov_bmi_ka_depot2 * (BMI - 24.6) + etalka_depot2
    )
    kel <- exp(lkel + etalkel)

    # Dissociation rate kd = ka2 + alpha (Section 2.3), which enforces kd >= ka2
    ktr <- ka_depot2 + ktr_excess

    # Equation (3): Isc1 = depot, Isc2 = depot2, Ip = central
    d/dt(depot) <- -(ka + ktr) * depot
    d/dt(depot2) <- ktr * depot - ka_depot2 * depot2
    d/dt(central) <- ka * depot + ka_depot2 * depot2 - kel * central
    alag(depot) <- tlag

    # y = Ip / VI; central in U and vc in L, so x 1000 converts U/L to uU/mL
    Cc <- 1000 * central / vc

    addSd <- addSd_Cc_study1 *
      (1 - STUDY_SCHIAVON2018_CLAMP - STUDY_SCHIAVON2018_MEAL) +
      addSd_Cc_study2 * STUDY_SCHIAVON2018_CLAMP +
      addSd_Cc_study3 * STUDY_SCHIAVON2018_MEAL
    propSd <- propSd_Cc_study1 *
      (1 - STUDY_SCHIAVON2018_CLAMP - STUDY_SCHIAVON2018_MEAL) +
      propSd_Cc_study2 * STUDY_SCHIAVON2018_CLAMP +
      propSd_Cc_study3 * STUDY_SCHIAVON2018_MEAL
    Cc ~ add(addSd) + prop(propSd) + combined2()
  })
}
