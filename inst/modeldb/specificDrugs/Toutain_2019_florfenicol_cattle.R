Toutain_2019_florfenicol_cattle <- function() {
  description <- "Veterinary (cattle, calves). Two-compartment population PK model with first-order absorption for plasma florfenicol after a single 40 mg/kg subcutaneous dose of a long-acting formulation (Nuflor or its bioequivalent generic Norfenicol) in healthy calves, fitted in Phoenix NLME in the closed-form macro-constant parameterisation (A, alpha, B, beta, Ka) with independent log-normal between-animal variability on all five parameters; built to derive the VetCAST PK/PD cut-off (Toutain 2019)"
  reference <- paste(
    "Toutain PL, Sidhu PK, Lees P, Rassouli A, Pelligand L.",
    "VetCAST Method for Determination of the Pharmacokinetic-Pharmacodynamic",
    "Cut-Off Values of a Long-Acting Formulation of Florfenicol to Support",
    "Clinical Breakpoints for Florfenicol Antimicrobial Susceptibility Testing",
    "in Cattle. Front Microbiol. 2019;10:1310.",
    "doi:10.3389/fmicb.2019.01310",
    sep = " "
  )
  vignette <- "Toutain_2019_florfenicol_cattle"
  # The macro-constants A and B are published in ug/mL at the single studied
  # dose of 40 mg/kg, so doses are given in mg/kg and compartment amounts are
  # carried in mg/kg. vc is then an apparent volume (V/F) in L/kg and
  # central / vc is mg/L = ug/mL.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")
  dosing <- "depot"

  # No covariates: Methods state that 'No covariates were included in the final
  # model'. Data source (A, B, C) and formulation (Nuflor vs generic) were
  # explored only to support pooling the data sets and were not retained; the
  # paper prints no estimate for either on a structural parameter.
  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "florfenicol", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "florfenicol", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "florfenicol", units = "mg/kg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "cattle (calves)",
    n_subjects = 50,
    n_studies = 3,
    age_range = "79-131 days (source A); about 5-9 months (source B); not reported (source C)",
    weight_range = "108-205 kg (145-204 kg source A; 136-205 kg source B; 108-165 kg source C)",
    disease_state = "healthy calves",
    dose_range = "40 mg/kg single subcutaneous dose of a long-acting florfenicol formulation (Nuflor or the generic Norfenicol)",
    regions = "not reported (source B data supplied by Norbrook Laboratories; European stock calves)",
    notes = paste(
      "Toutain 2019 Methods and Table 1: 50 concentration-time profiles",
      "(870 plasma samples, 22 BLQ samples ignored) pooled from three",
      "sources. Source A: 10 healthy female Aberdeen Angus calves (Sidhu",
      "et al. 2014, Nuflor, LLOQ 0.25 mg/L, 0-80 h). Source B: 16 European",
      "stock calves (7 male, 9 female) in a two-way cross-over",
      "bioequivalence study of Nuflor and Norfenicol, each calf providing",
      "two profiles (LLOQ 0.05 mg/L, 0-192 h). Source C: 8 Holstein/Friesian",
      "cross-bred calves, unpublished study (Nuflor, LLOQ 0.05 mg/L,",
      "0-216 h). The analysis treated the 50 profiles as 50 individuals,",
      "from 42 distinct animals. Sex is not reported for source C, so the",
      "female percentage is left unset (at least 19 of the 34 animals with",
      "reported sex were female)."
    )
  )

  ini({
    # Phoenix NLME closed-form two-compartment model with first-order
    # absorption (Equation 1):
    #   C(t) = A exp(-alpha t) + B exp(-beta t) - (A + B) exp(-Ka t)
    # with A and B in ug/mL at the 40 mg/kg SC dose. Final estimates from
    # Table 2. model() maps the closed form exactly onto the canonical
    # depot / central / peripheral1 ODEs so the model is dose proportional
    # and can be given repeated doses.
    lka <- log(0.975); label("First-order SC absorption rate constant Ka (1/h)") # Table 2 tvKa = 0.975 1/h (SE 0.123)
    lmacro_a <- log(5.05); label("Macro-constant intercept A of the alpha phase at 40 mg/kg SC (ug/mL)") # Table 2 tvA = 5.05 ug/mL (SE 0.2368)
    lalpha <- log(0.0442); label("Hybrid rate constant alpha of the first disposition phase (1/h)") # Table 2 tvAlpha = 0.0442 1/h (SE 0.0041); half-life 15.7 h
    lmacro_b <- log(0.781); label("Macro-constant intercept B of the beta phase at 40 mg/kg SC (ug/mL)") # Table 2 tvB = 0.781 ug/mL (SE 0.243)
    lbeta <- log(0.0104); label("Hybrid rate constant beta of the terminal phase (1/h)") # Table 2 tvBeta = 0.0104 1/h (SE 0.0019); half-life 66.7 h

    # Equation 2: theta_i = theta * exp(eta_i), diagonal OMEGA (Methods:
    # covariances 'ignored (diagonal matrix)'). Values are the variances in
    # the Table 2 OMEGA block; BSV CV% = 100 * sqrt(exp(omega^2) - 1).
    etalka ~ 0.279 # Table 2 OMEGA nKa variance = 0.279 (BSV 56.69%)
    etalmacro_a ~ 0.080 # Table 2 OMEGA nA variance = 0.080 (BSV 28.92%)
    etalalpha ~ 0.033 # Table 2 OMEGA nAlpha variance = 0.033 (BSV 18.23%)
    etalmacro_b ~ 0.036 # Table 2 OMEGA nB variance = 0.036 (BSV 19.11%)
    etalbeta ~ 0.103 # Table 2 OMEGA nBeta variance = 0.103 (BSV 32.97%)

    # Equation 4: Y = f * (1 + eps1) + eps2, independent eps -> combined
    # proportional + additive error (variances add).
    propSd <- 0.1397; label("Proportional residual error (fraction)") # Table 2 tvC1MultStdev = 0.1397 (13.970%); Results 'multiplicative component of the residual was 14%'
    addSd <- 0.0152; label("Additive residual error (ug/mL)") # Table 2 stdev0 = 0.0152 ug/mL (SE 0.0112)
  })

  model({
    # 1. Individual parameters (Equation 2)
    ka <- exp(lka + etalka)
    macro_a <- exp(lmacro_a + etalmacro_a)
    alpha <- exp(lalpha + etalalpha)
    macro_b <- exp(lmacro_b + etalmacro_b)
    beta <- exp(lbeta + etalbeta)

    # 2. Equation 1 is the extravascular two-compartment response, whose
    #    coefficients carry the absorption factor ka / (ka - lambda). Removing
    #    it gives the disposition (unit-impulse) coefficients at the
    #    reference dose, from which the canonical identities give the apparent
    #    central volume and the micro-constants:
    #      vc  = Dref / (A_iv + B_iv)
    #      k21 = (A_iv beta + B_iv alpha) / (A_iv + B_iv)
    #      kel = alpha beta / k21
    #      k12 = alpha + beta - k21 - kel
    #    k21 is a weighted mean of alpha and beta, so k12 >= 0 whenever ka
    #    exceeds both exponents (true for the typical values: 0.975 vs 0.0442
    #    and 0.0104 1/h).
    dref <- 40 # mg/kg: Methods 'all received a subcutaneous florfenicol dose of 40 mg/kg'
    a_iv <- macro_a * (ka - alpha) / ka
    b_iv <- macro_b * (ka - beta) / ka
    vc <- dref / (a_iv + b_iv)
    k21 <- (a_iv * beta + b_iv * alpha) / (a_iv + b_iv)
    kel <- alpha * beta / k21
    k12 <- alpha + beta - k21 - kel

    # Clearance-parameterisation equivalents (apparent, relative to the
    # unknown SC bioavailability; derived outputs)
    cl <- kel * vc
    q <- k12 * vc
    vp <- q / k21

    # 3. ODE system: SC dose into depot, first-order absorption to central
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 4. Observation: central (mg/kg) / vc (L/kg) = mg/L = ug/mL
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
