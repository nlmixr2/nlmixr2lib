Franken_2026_guanabenz_map <- function() {
  description <- paste(
    "Pediatric pharmacodynamic model for the effect of guanabenz on mean",
    "arterial pressure (MAP) in children with vanishing white matter, developed",
    "sequentially on top of the Franken 2026 pediatric plasma PK. Plasma",
    "concentration drives an effect-site compartment (equilibration rate ke0);",
    "a sigmoid-free Emax function of the effect-site concentration reduces MAP",
    "directly (MAP = MAPBL * (1 - E)). Tolerance is modelled as an",
    "exposure-driven rise in EC50: EC50 grows as a power of the cumulative",
    "plasma AUC, so the antihypertensive effect wanes with continued dosing.",
    "The PK layer reproduces the final one-compartment oral model with",
    "allometric weight scaling. Interindividual variability on baseline MAP,",
    "EC50 and ke0; combined additive-plus-proportional residual error on MAP."
  )
  reference <- paste(
    "Franken L, van Lieshout B, Eugenio J, Verbeek R, Voermans M,",
    "van den Berg E, Bet P, Mathot R, van der Laan D, Abbink TEM,",
    "van der Knaap MS, Bartelink I.",
    "Pediatric pharmacokinetics and pharmacodynamics of guanabenz for the",
    "treatment of vanishing white matter.",
    "Sci Rep. 2026;16:... doi:10.1038/s41598-026-47959-9.",
    "MAP structural equations from Eqs. 2-3, 5; parameter estimates from",
    "Table 3 ('MAP'). PK layer from Table 1 ('Final model').",
    sep = " "
  )
  vignette <- "Franken_2026_guanabenz"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  # PK doses in mg, volumes in L; Cc is converted to ug/L (x1000) so it matches
  # the paper's reported concentration units and the EC50 of 1.31 ug/L.
  # `effect` is the effect-site concentration (ug/L). `auc_central` is the
  # canonical cumulative plasma-AUC integrator (ug*h/L) that drives tolerance.
  # MAP is an algebraic PD output (mmHg), not an ODE state. verified = TRUE:
  # analyte/specimen read off the model equations and Table 3.
  compartmentData <- list(
    depot = list(analyte = "guanabenz", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "guanabenz", units = "mg", specimen = "plasma", verified = TRUE),
    effect = list(analyte = "guanabenz", units = "ug/L", specimen = "plasma", verified = TRUE),
    auc_central = list(analyte = "guanabenz", units = "ug*h/L", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling on the PK clearance and central volume, centred on the 15 kg reference child (Table 1).",
      source_name = "Body weight (kg)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 32,
    n_studies = 1,
    age_range = "2.4-12.9 years",
    weight_range = "10.8-49.1 kg",
    sex_female_pct = 37.5,
    disease_state = paste(
      "Children with DNA-confirmed vanishing white matter in an open-label",
      "phase 1/2 study; the MAP model was fitted to 2106 systolic/diastolic",
      "blood-pressure measurements during the dose-titration phase."
    ),
    dose_range = "Oral guanabenz once daily, titrated from ~0.15-0.5 up to 1.04-1.68 mg/kg.",
    regions = "Netherlands (Amsterdam University Medical Center).",
    notes = paste(
      "Mean arterial pressure derived from measured blood pressures as",
      "MAP = DBP + (SBP - DBP)/3 (Eq. 2). Sequential PK/PD: the individual PK",
      "profiles were fixed from the final PK model and the PD parameters",
      "estimated on top. The effect compartment and an exposure-driven EC50",
      "tolerance significantly improved the fit."
    )
  )

  ini({
    # --- PK layer (final pediatric model, Table 1 'Final model'). Apparent oral
    # CL/F and Vc/F per kg for the 15 kg reference child, carried as totals
    # (value x 15). Reproduced so the PD model is self-driving.
    lcl <- log(105); label("Apparent oral clearance CL/F at 15 kg (L/h)")                      # Table 1 final: Cl 7 L/h/kg * 15 kg
    lvc <- log(823.5); label("Apparent central volume Vc/F at 15 kg (L)")                       # Table 1 final: Vd 54.9 L/kg * 15 kg
    lka <- log(1.16); label("First-order absorption rate constant ka (1/h)")                    # Table 1 final: KA 1.16 /h
    cov_wt_cl <- 0.764; label("Allometric exponent on CL (unitless)")                             # Table 1 final: WT on CL 0.764
    cov_wt_vc <- 1.02; label("Allometric exponent on Vc (unitless)")                              # Table 1 final: WT on Vd 1.02
    etalcl ~ 0.1362; label("IIV on CL (var)")                                                   # Table 1 final: CV% CL 38.2
    etalvc ~ 0.1755; label("IIV on Vc (var)")                                                   # Table 1 final: CV% Vd 43.8
    etalka ~ 0.4820; label("IIV on ka (var)")                                                   # Table 1 final: CV% Ka 78.7

    # --- PD layer (MAP), Table 3.
    lrbase <- log(81.2); label("Baseline mean arterial pressure MAPBL (mmHg)")                  # Table 3 MAP: MAPBL 81.2 mmHg (2.7% RSE)
    lemax <- log(0.797); label("Maximal fractional reduction of MAP Emax (fraction)")           # Table 3 MAP: Emax 0.797 (15.7% RSE)
    lec50 <- log(1.31); label("Effect-site EC50 at zero cumulative exposure (ug/L)")            # Table 3 MAP: EC50,BL 1.31 ug/L (29.7% RSE)
    lke0 <- log(0.21); label("Effect-site equilibration rate constant ke (1/h)")                # Table 3 MAP: ke 0.21 /h (30.8% RSE)

    # Exposure-driven tolerance exponent (Eq. 5): EC50 grows as
    # (cumulative AUC + 1)^TOL, so the antihypertensive effect wanes with
    # continued dosing. Modelled on cumulative plasma AUC (auc_central, ug*h/L).
    cov_exposure_ec50 <- 0.43; label("Power of cumulative exposure on EC50, TOL (unitless)")      # Table 3 MAP: TOL 0.43 (3% RSE)

    # IIV, Table 3 CV% back-transformed as omega^2 = log(CV%^2 + 1):
    #   MAPBL 6.9%  -> 0.00475
    #   EC50  33.2% -> 0.10457
    #   ke    96.3% -> 0.65622
    etalrbase ~ 0.00475; label("IIV on baseline MAP (var)")                                     # Table 3 MAP: CV% MAPBL 6.9 [shr 10.6]
    etalec50 ~ 0.10457; label("IIV on EC50 (var)")                                              # Table 3 MAP: CV% EC50 33.2 [shr 23.5]
    etalke0 ~ 0.65622; label("IIV on ke (var)")                                                 # Table 3 MAP: CV% ke 96.3 [shr 12.1]

    # PK venous proportional error (Table 1 'Final model'), carried so the
    # combined model is multi-output (plasma Cc and MAP). PK and PD were fitted
    # sequentially in the paper; the combined object here simulates both.
    propSd <- 0.32; label("Proportional residual error, venous plasma (fraction)")              # Table 1 final: CV% prop. error venous 32

    # Combined residual error on MAP. Proportional CV% 8.8; the "Additive error
    # 32.9" row is read as a variance (mmHg^2) -> SD = sqrt(32.9) = 5.74 mmHg,
    # because an additive SD of 32.9 mmHg on an ~81 mmHg baseline would drive
    # MAP negative (see the vignette Errata).
    propSd_MAP <- 0.088; label("Proportional residual error on MAP (fraction)")                 # Table 3 MAP: CV% proportional error 8.8 (6.2% RSE)
    addSd_MAP <- 5.736; label("Additive residual error on MAP (mmHg)")                          # Table 3 MAP: Additive error 32.9 (15.3% RSE) read as variance -> SD 5.736
  })

  model({
    # 1. PK individual parameters with allometric weight scaling (reference 15 kg).
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / 15)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 15)^cov_wt_vc
    kel <- cl / vc

    # 2. PD individual parameters.
    ke0 <- exp(lke0 + etalke0)
    mapbl <- exp(lrbase + etalrbase)
    emax <- exp(lemax)
    ec50bl <- exp(lec50 + etalec50)

    # 3. PK ODE system (one-compartment oral). Cc in ug/L (x1000 from mg/L).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    Cc <- 1000 * central / vc

    # 4. Cumulative plasma AUC integrator (canonical auc_central), the tolerance
    # driver.
    d/dt(auc_central) <- Cc

    # 5. Effect-site compartment: concentration equilibrates with plasma at
    # rate ke0 (the delayed MAP response, Eq. 3 effect compartment).
    d/dt(effect) <- ke0 * (Cc - effect)

    # 6. Exposure-driven tolerance on EC50 (Eq. 5) and the Emax effect (Eq. 3).
    ec50 <- ec50bl * (auc_central + 1)^cov_exposure_ec50
    eff <- emax * effect / (ec50 + effect)
    MAP <- mapbl * (1 - eff)

    # 7. Observations (multi-output): plasma concentration and MAP.
    Cc ~ prop(propSd)
    MAP ~ add(addSd_MAP) + prop(propSd_MAP)
  })
}
