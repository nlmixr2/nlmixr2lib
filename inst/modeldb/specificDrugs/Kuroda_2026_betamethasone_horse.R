Kuroda_2026_betamethasone_horse <- function() {
  description <- paste(
    "Veterinary (horse; Thoroughbred and Standardbred). Three-compartment",
    "population PK model for betamethasone (BET) after intravenous (IV),",
    "intramuscular (IM) and intranasal jet (INJ) administration of",
    "betamethasone sodium phosphate to healthy horses, fitted by nonlinear",
    "mixed-effects modelling (Phoenix NLME 8.5, Laplacian engine) to plasma and",
    "urine BET from 20 horses (12 Japanese Thoroughbred mares, 8 German",
    "Thoroughbred/Standardbred geldings). Disposition is a central compartment",
    "(V) linked to two peripheral compartments (V2 via CL2, V3 via CL3) with",
    "elimination clearance CL from V; every volume and clearance is per",
    "kilogram of body weight. IM and INJ doses enter route-specific first-order",
    "depots (KabsIM fixed at 50 1/h, KabsINJ estimated), each with a",
    "bioavailability held on the logit scale. Urine BET is not a kinetic",
    "compartment: it is the plasma concentration times the steady-state",
    "urine-to-plasma concentration ratio Rss. Exponential between-subject",
    "variability on all ten random-effect parameters with a full OMEGA matrix;",
    "combined additive plus proportional residual error estimated separately",
    "for each route and matrix (ROUTE_IV / ROUTE_INTRANASAL select it). No",
    "covariate (body weight, age, sex, breed, study origin) was retained."
  )
  reference <- paste(
    "Kuroda T, Machnik M, Thevis M, Minamijima Y, Leung GN-W, Nomura M,",
    "Mizobe F, Ishikawa Y, Kamiya K, Toutain P-L. (2026).",
    "Population Pharmacokinetics and Detection Times of Betamethasone After",
    "Intravenous, Intramuscular, and Intranasal Jet Administration of",
    "Betamethasone Sodium Phosphate in Horses.",
    "Drug Testing and Analysis 18(11):1456-1469. doi:10.1002/dta.70144.",
    "Final-model Phoenix code: Data S1 (Supporting Information).",
    sep = " "
  )
  vignette <- "Kuroda_2026_betamethasone_horse"

  # Kuroda 2026 Table 1 estimates a separate proportional AND additive
  # residual SD for each of the six route-by-matrix datasets (IV, IM and INJ
  # plasma and urine). The route suffixes `iv`, `im` and `intranasal` are
  # registered route stratum levels; `Curine` is the urine output.
  paper_specific_residual_sds <- c(
    "propSd_Cc_iv",
    "propSd_Cc_im",
    "propSd_Cc_intranasal",
    "propSd_Curine_iv",
    "propSd_Curine_im",
    "propSd_Curine_intranasal",
    "addSd_Cc_iv",
    "addSd_Cc_im",
    "addSd_Cc_intranasal",
    "addSd_Curine_iv",
    "addSd_Curine_im",
    "addSd_Curine_intranasal"
  )

  units <- list(
    time = "h",
    dosing = "ug/kg",
    concentration = "ng/mL"
  )
  dosing <- c("central", "depot_im", "depot_nasal")

  paper_specific_parameters <- c("lratio_urine_central")

  compartmentData <- list(
    depot_im = list(analyte = "betamethasone", units = "ug/kg", specimen = "administration site", verified = TRUE),
    depot_nasal = list(analyte = "betamethasone", units = "ug/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "betamethasone", units = "ug/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "betamethasone", units = "ug/kg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "betamethasone", units = "ug/kg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    ROUTE_IV = list(
      description = "Indicator for intravenous administration of betamethasone sodium phosphate",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (intramuscular or intranasal jet; intramuscular when ROUTE_INTRANASAL is also 0)",
      notes = paste(
        "Per-record dataset indicator (1 = IV bolus study). Kuroda 2026 retained no route effect on",
        "any structural parameter; route enters the structure only through the dose record's",
        "compartment (central, depot_im or depot_nasal). The indicator selects the route-specific",
        "residual-error pair for plasma and urine (Table 1; Data S1 CMultStdev/CEps for IV,",
        "CMultStdevIM/CEpsIM for IM, CMultStdevIH/CEpsIH for INJ). Set it on observation records.",
        sep = " "
      ),
      source_name = "separate IV observation streams CObs / CObsurine in Data S1"
    ),
    ROUTE_INTRANASAL = list(
      description = "Indicator for intranasal jet (INJ) administration of betamethasone sodium phosphate",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (intravenous or intramuscular; intramuscular when ROUTE_IV is also 0)",
      notes = paste(
        "Per-record dataset indicator (1 = intranasal jet nebulisation study: aerosol delivered to the",
        "laryngopharynx through a tube inserted through the nostril; the paper also labels this",
        "route 'inhalation' and the Data S1 code 'IH'). Selects the INJ residual-error pair for",
        "plasma and urine; ROUTE_IV and ROUTE_INTRANASAL are never both 1.",
        sep = " "
      ),
      source_name = "separate INJ observation streams CObIH / CObsIHurine in Data S1"
    )
  )

  # Screened in the stepwise BIC covariate search on CL, V, V2, V3 and Rss
  # using the IV data, and rejected; no effect size is reported (Results).
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened on CL, V1, V2, V3 and Rss (stepwise, BIC thresholds 6.635 forward / 10.823 backward) and not retained. Parameters are per kilogram, so doses are given in ug/kg. Japanese horses 404-520 kg, German horses 445-680 kg."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened and not retained. Japanese horses 3-9 years, German horses 7-12 years."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened and not retained. All Japanese horses were mares and all German horses geldings, so sex was confounded with study origin."
    ),
    BREED_THOROUGHBRED = list(
      description = "Thoroughbred breed indicator (vs Standardbred)",
      units = "(binary)",
      type = "binary",
      notes = "Screened ('breed') and not retained. The German study had 2 Thoroughbreds and 6 Standardbreds."
    ),
    STUDY_GERMANY = list(
      description = "Study-origin indicator (German vs Japanese study)",
      units = "(binary)",
      type = "binary",
      notes = "Screened ('study origin') and not retained, although the Discussion notes that dose-normalised German IV concentrations looked slightly lower (Figure 1)."
    )
  )

  population <- list(
    species = "horse (Thoroughbred and Standardbred)",
    n_subjects = 20L,
    n_studies = 2L,
    age_range = "3-9 years (Japan); 7-12 years (Germany)",
    weight_range = "404-520 kg (Japan); 445-680 kg (Germany)",
    sex_female_pct = 60,
    disease_state = "healthy experimental horses",
    dose_range = paste(
      "Japan (12 Thoroughbred mares, 19 profiles): single IV bolus 0.06 mg/kg BET (n = 7); single IM",
      "20 mg/horse BET (n = 7); intranasal jet nebulisation 4 mg/horse BET every 24 h for 5 days",
      "(n = 6). Germany (8 geldings, 2 Thoroughbred and 6 Standardbred): single IV bolus 0.04 mg/kg",
      "BET (n = 8). All doses given as betamethasone sodium phosphate and expressed as BET.",
      sep = " "
    ),
    regions = "Japan (Equine Research Institute, Japan Racing Association); Germany (Research Centre for Agriculture, Mariensee)",
    notes = paste(
      "Plasma and urine BET by LC-MS/MS (LOQ 0.01 ng/mL in both matrices in Japan; 0.05 ng/mL",
      "plasma and 0.1 ng/mL urine in Germany); urine was hydrolysed with beta-glucuronidase in",
      "Japan. Urine volumes were not measured, so urine enters the model only through Rss. Some",
      "Japanese horses contributed to more than one route (washout of at least 10 months).",
      "All eta shrinkages were < 0.3.",
      sep = " "
    )
  )

  ini({
    # Structural disposition parameters -- Kuroda 2026 Table 1 (final model,
    # per kilogram of body weight). Naming map (Table 1 / Data S1 ->
    # canonical): V -> vc, CL -> cl, CL2 -> q with V2 -> vp, CL3 -> q2 with
    # V3 -> vp2. Values are carried in mL/kg and mL/kg/h as printed.
    lvc <- log(99.8); label("Central volume of distribution V (mL/kg)") # Table 1 tvV = 99.8 mL/kg (bootstrap mean 103.3, RSE 17.0%)
    lcl <- log(276.1); label("Plasma clearance CL (mL/kg/h)") # Table 1 tvCl = 276.1 mL/kg/h (bootstrap mean 275.0, RSE 8.8%)
    lq <- log(727.5); label("Distribution clearance to peripheral1 CL2 (mL/kg/h)") # Table 1 tvCl2 = 727.5 mL/kg/h (bootstrap mean 750.0, RSE 13.5%)
    lq2 <- log(8.2); label("Distribution clearance to peripheral2 CL3 (mL/kg/h)") # Table 1 tvCl3 = 8.2 mL/kg/h (bootstrap mean 8.2, RSE 38.2%)
    lvp <- log(861.3); label("Peripheral1 volume V2 (mL/kg)") # Table 1 tvV2 = 861.3 mL/kg (bootstrap mean 870.1, RSE 6.2%)
    lvp2 <- log(111.1); label("Peripheral2 volume V3 (mL/kg)") # Table 1 tvV3 = 111.1 mL/kg (bootstrap mean 109.3, RSE 26.6%)

    # Steady-state urine-to-plasma concentration ratio Rss: urine BET is
    # Rss times plasma BET (Data S1: Curine = Rss*C).
    lratio_urine_central <- log(25.8); label("Steady-state urine-to-plasma concentration ratio Rss (unitless)") # Table 1 tvRss = 25.8 (bootstrap mean 25.6, RSE 8.0%)

    # Extravascular absorption. KabsIM was unidentifiable and fixed at
    # 50 1/h (Methods; Data S1 'fixef(tvKabsIM(freeze) = c(,50,))').
    lka_im <- fixed(log(50)); label("IM first-order absorption rate constant KabsIM (1/h)") # Table 1 tvKabsIM (fixed) = 50 1/h
    lka_intranasal <- log(97.3); label("INJ first-order absorption rate constant KabsINJ (1/h)") # Table 1 tvKabsINJ = 97.3 1/h (bootstrap mean 126.4, RSE 52.6%)

    # Bioavailability on the logit scale: F = ilogit(f) (Methods; Data S1
    # 'bioavail = (ilogit(fIM))'). Table 1 prints tvfIM = 1.5 to two
    # significant figures; the secondary F_IM = 81.1% = ilogit(tvfIM) pins
    # it more precisely as qlogis(0.811) = 1.4566, which rounds to 1.5.
    # tvfINJ = 0.0026 gives ilogit(0.0026) = 50.1%, matching F_inhalation.
    logitfdepot_im <- qlogis(0.811); label("Logit of IM bioavailability; F_IM = 0.811 (unitless)") # Table 1 tvfIM (ilogit) = 1.5; secondary F_IM = 81.1% (bootstrap mean 83.2%, RSE 10.5%)
    logitfdepot_intranasal <- 0.0026; label("Logit of INJ apparent bioavailability; F_INJ = 0.501 (unitless)") # Table 1 tvfINJ (ilogit) = 0.0026 (bootstrap mean 0.00261, RSE 28.6%); secondary F_inhalation = 50.1%

    # Between-subject variability -- exponential model (Methods: 'Inter-animal
    # variability was described using an exponential model'); Table 1 BSV%
    # is the log-normal CV, so each variance is omega^2 = log(1 + CV^2)
    # (the Data S1 block diagonals reproduce Table-1-like CVs only under
    # this reading: e.g. 0.2540 -> 53.8% vs CL 55.3%, 3.744 -> 642% vs CL3
    # 652.7%; the sqrt(omega^2) reading gives 50.4% and 193%).
    #   V 84.8% -> 0.541803   CL 55.3% -> 0.266823   CL2 37.1% -> 0.128957
    #   CL3 652.7% -> 3.7751    V2 28.7% -> 0.0791522  V3 321.3% -> 2.42687
    #   Rss 35.1% -> 0.116183  fIM 843.3% -> 4.27827   fINJ 173.4% -> 1.38798
    #   KabsINJ 218.1% -> 1.75037
    # (rounded to 6 significant figures; the rounded block stays positive
    # definite, smallest eigenvalue 2.6e-5)
    # The fit used a FULL OMEGA block (Data S1 'ranef(block(nV, nCl, nC12,
    # nC13, nV2, nV3, nRss, nfIM, nfIH, nKabsIH) = ...)'). Table 1 prints only
    # the diagonal, so the off-diagonals here are the Data S1 block's
    # CORRELATIONS applied to the Table 1 variances (cov_ij = r_ij *
    # sqrt(omega_ii * omega_jj)). The Data S1 block itself carries the
    # initial estimates of the final run (its thetas differ slightly from
    # Table 1, e.g. tvV 99.58 vs 99.8), so its variances are not used.
    # The eta order follows the Data S1 block. The etas on the two logit
    # bioavailabilities are exponential on the LOGIT value, as in Data S1
    # 'stparm(fIM = tvfIM * exp(nfIM))', not additive on the logit scale.
    etalvc + etalcl + etalq + etalq2 + etalvp + etalvp2 + etalratio_urine_central + etalogitfdepot_im + etalogitfdepot_intranasal + etalka_intranasal ~ c(
      0.541803,
      0.377593, 0.266823,
      0.0726031, 0.0490326, 0.128957,
      1.37654, 0.975491, 0.177581, 3.7751,
      0.206095, 0.143481, 0.0193271, 0.527817, 0.0791522,
      1.10162, 0.769184, 0.113723, 2.99381, 0.425987, 2.42687,
      -0.0475376, -0.0236022, 0.0733305, -0.119735, -0.0256661, -0.162232, 0.116183,
      1.47959, 1.04263, 0.0504802, 3.73911, 0.570896, 2.98956, -0.192563, 4.27827,
      -0.796648, -0.565513, -0.238333, -2.01734, -0.291717, -1.53456, -0.0731991, -2.05946, 1.38798,
      -0.448871, -0.287268, 0.263127, -0.990185, -0.195597, -0.988959, 0.397249, -1.57858, 0.182343, 1.75037
    )

    # Residual error -- Phoenix combined form (Data S1):
    #   CObs = C + CEps * sqrt(1 + C^2 * (CMultStdev / sigma())^2)
    # i.e. variance = CEps_sd^2 + (CMultStdev * C)^2, nlmixr2 combined2.
    # Proportional SDs: Table 1. Additive SDs: Table 1 prints a value only
    # for INJ urine (0.0102 ng/mL) and '< LOQ' for the other five; those
    # five are carried at the Data S1 'error(CEps... = ...)' values, which
    # are all far below the 0.01 ng/mL LOQ, as the table states.
    propSd_Cc_iv <- 0.23; label("Proportional residual error, IV plasma (fraction)") # Table 1 'Proportional IV plasma' = 0.23 (RSE 7.6%)
    propSd_Curine_iv <- 0.44; label("Proportional residual error, IV urine (fraction)") # Table 1 'Proportional IV urine' = 0.44 (RSE 11.6%)
    propSd_Cc_im <- 0.23; label("Proportional residual error, IM plasma (fraction)") # Table 1 'Proportional IM plasma' = 0.23 (RSE 10.7%)
    propSd_Curine_im <- 0.34; label("Proportional residual error, IM urine (fraction)") # Table 1 'Proportional IM urine' = 0.34 (RSE 4.5%)
    propSd_Cc_intranasal <- 0.39; label("Proportional residual error, INJ plasma (fraction)") # Table 1 'Proportional INJ plasma' = 0.39 (RSE 19.7%)
    propSd_Curine_intranasal <- 0.34; label("Proportional residual error, INJ urine (fraction)") # Table 1 'Proportional INJ urine' = 0.34 (RSE 29.0%)
    addSd_Cc_iv <- 6.22e-10; label("Additive residual error, IV plasma (ng/mL)") # Table 1 '< LOQ'; Data S1 error(CEps = 6.21884422947409E-10)
    addSd_Curine_iv <- 3.57e-6; label("Additive residual error, IV urine (ng/mL)") # Table 1 '< LOQ'; Data S1 error(CEpsurine = 3.57291493045263E-06)
    addSd_Cc_im <- 5.74e-6; label("Additive residual error, IM plasma (ng/mL)") # Table 1 '< LOQ'; Data S1 error(CEpsIM = 5.73694900868596E-06)
    addSd_Curine_im <- 2.26e-5; label("Additive residual error, IM urine (ng/mL)") # Table 1 '< LOQ'; Data S1 error(CEpsIMurine = 2.26238511920087E-05)
    addSd_Cc_intranasal <- 3.14e-7; label("Additive residual error, INJ plasma (ng/mL)") # Table 1 '< LOQ'; Data S1 error(CEpsIH = 3.13893072428079E-07)
    addSd_Curine_intranasal <- 0.0102; label("Additive residual error, INJ urine (ng/mL)") # Table 1 'Additive urine INJ' = 0.0102 ng/mL (bootstrap mean 0.01022, RSE 16.7%)
  })

  model({
    # Individual parameters (per kilogram of body weight)
    vc <- exp(lvc + etalvc)
    cl <- exp(lcl + etalcl)
    q <- exp(lq + etalq)
    q2 <- exp(lq2 + etalq2)
    vp <- exp(lvp + etalvp)
    vp2 <- exp(lvp2 + etalvp2)
    ratio_urine_central <- exp(lratio_urine_central + etalratio_urine_central)
    ka_im <- exp(lka_im)
    ka_intranasal <- exp(lka_intranasal + etalka_intranasal)

    # Data S1: fIM = tvfIM * exp(nfIM); bioavail = ilogit(fIM). The eta
    # scales the logit value, so with tvfIM > 0 the individual F stays above
    # 50% for every draw.
    fdepot_im <- expit(logitfdepot_im * exp(etalogitfdepot_im))
    fdepot_intranasal <- expit(logitfdepot_intranasal * exp(etalogitfdepot_intranasal))

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # Data S1 writes three parallel copies of this system (IV, IM, IH); a
    # horse receives one route per study period, so one shared system with
    # route-specific depots is equivalent.
    d/dt(depot_im) <- -ka_im * depot_im
    d/dt(depot_nasal) <- -ka_intranasal * depot_nasal
    d/dt(central) <- ka_im * depot_im + ka_intranasal * depot_nasal -
      kel * central - k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    f(depot_im) <- fdepot_im
    f(depot_nasal) <- fdepot_intranasal

    # Dose in ug/kg, volume in mL/kg: ug/mL, times 1000 for ng/mL.
    Cc <- 1000 * central / vc
    # Data S1: Curine = Rss * C
    Curine <- ratio_urine_central * Cc

    # Route-specific residual error (intramuscular when both indicators are 0)
    route_im <- 1 - ROUTE_IV - ROUTE_INTRANASAL
    propSd <- propSd_Cc_iv * ROUTE_IV + propSd_Cc_im * route_im + propSd_Cc_intranasal * ROUTE_INTRANASAL
    addSd <- addSd_Cc_iv * ROUTE_IV + addSd_Cc_im * route_im + addSd_Cc_intranasal * ROUTE_INTRANASAL
    propSd_Curine <- propSd_Curine_iv * ROUTE_IV + propSd_Curine_im * route_im + propSd_Curine_intranasal * ROUTE_INTRANASAL
    addSd_Curine <- addSd_Curine_iv * ROUTE_IV + addSd_Curine_im * route_im + addSd_Curine_intranasal * ROUTE_INTRANASAL

    Cc ~ add(addSd) + prop(propSd) + combined2()
    Curine ~ add(addSd_Curine) + prop(propSd_Curine) + combined2()
  })
}
