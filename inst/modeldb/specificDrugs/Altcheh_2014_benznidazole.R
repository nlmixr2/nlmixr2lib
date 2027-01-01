Altcheh_2014_benznidazole <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption and",
    "first-order elimination for oral benznidazole, fitted jointly to",
    "children 2-12 years with Chagas disease (n = 38) and published adult",
    "data (n = 14; Raaflaub 1979/1980) (Altcheh 2014). Apparent volume is",
    "LINEAR in body weight, V/F = -5.73 + 0.707 * WT (L), and apparent",
    "clearance is the additive expression CL/F = 0.418 + 0.0049 * AGE +",
    "(WT/70)^0.0743 (L/h). Ka = 0.294 1/h. Inter-individual variability is",
    "exponential on Ka (246% CV), V/F (27.05% CV) and CL/F (43.35% CV);",
    "residual error is proportional (27%)."
  )
  reference <- paste(
    "Altcheh J, Moscatelli G, Mastrantonio G, Moroni S, Giglio N, Marson ME,",
    "Ballering G, Bisio M, Koren G, Garcia-Bournissen F. Population",
    "pharmacokinetic study of benznidazole in pediatric Chagas disease",
    "suggests efficacy despite lower plasma concentrations than in adults.",
    "PLoS Neglected Tropical Diseases. 2014;8(5):e2907.",
    "doi:10.1371/journal.pntd.0002907.",
    sep = " "
  )
  vignette <- "Altcheh_2014_benznidazole"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Benznidazole was measured in plasma by HPLC-UV (LOQ 0.32 mg/L) in the
  # children (Altcheh 2014 Methods, 'Measurement of benznidazole in plasma
  # samples'); the Figure 2 VPC is labelled 'benznidazole concentrations in
  # plasma'.
  compartmentData <- list(
    depot = list(analyte = "benznidazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "benznidazole", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters V/F LINEARLY (V/F = -5.73 + 0.707 * WT) and CL/F as the",
        "additive power term (WT/70)^0.0743 (Altcheh 2014 Table 2 and the",
        "two displayed final-model equations). Because the V/F intercept is",
        "negative, typical V/F reaches zero at WT = 8.1 kg; the fitted data",
        "span 11.5-64 kg in children (Results, 'Demographics') plus adults",
        "of mean 55.4 kg (SD 7.8)."
      ),
      source_name = "Weight"
    ),
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters CL/F linearly as 0.0049 * AGE (L/h per year; Altcheh 2014",
        "Table 2 b1 and displayed CL/F equation, 'Age (ys)'). Fitted range",
        "2-12 years in children plus adults of mean 33.3 years (SD 12)."
      ),
      source_name = "Age"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Screened as 'gender' on V/F, Ka and CL/F and not retained (Altcheh",
        "2014 Results, 'Covariate analysis')."
      ),
      source_name = "gender"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 52L,
    n_studies = 3L,
    n_observations = 285L,
    age_range = "2-12 years (children); adults mean 33.3 years (SD 12)",
    age_mean = "children 7.3 years (SD 3.5)",
    weight_range = "children 11.5-64.0 kg; adults mean 55.4 kg (SD 7.8)",
    weight_mean = "children 27.2 kg (SD 12.8)",
    sex_female_pct = 45,
    disease_state = paste(
      "Children with chronic Chagas disease (Trypanosoma cruzi infection),",
      "treatment-naive, asymptomatic with no cardiac involvement, at the",
      "Buenos Aires Children's Hospital 'R Gutierrez' (NCT00699387); plus",
      "6 healthy female adult volunteers (single dose) and 8 adult chronic",
      "Chagas disease patients (30-day treatment) from Raaflaub 1979/1980."
    ),
    dose_range = paste(
      "Children: oral benznidazole (Radanil 100 mg tablets fractioned by a",
      "pharmacist) 5-8 mg/kg/day in two divided doses for 60 days; mean",
      "dose 6.4 mg/kg/day (SD 1; range 5.0-8.7). Adults: single and 30-day",
      "multiple-dose regimens as published by Raaflaub."
    ),
    sampling = paste(
      "Children: at least 3 plasma samples at random times within windows",
      "after the first dose (0-2, 2-6, 6-12 h), at steady state (trough,",
      "0-2, 2-6 h) or after the last dose (12-18, 18-24, 24-36 h); 117",
      "samples from 38 children. Adults: 168 concentrations tabulated in",
      "the Raaflaub publications. HPLC-UV, LOQ 0.32 mg/L."
    ),
    regions = "Argentina (children); adult literature data (Raaflaub, Switzerland/Brazil)",
    notes = paste(
      "NONMEM VII, IMP followed by SAEM (ADVAN5). Final parameter estimates",
      "from Altcheh 2014 Table 2 and the displayed final-model equations.",
      "Child-versus-adult status influenced V/F univariately but was not",
      "retained once weight was in the model; gender was not retained.",
      "sex_female_pct is the enrolled children (18/40 girls); the adults",
      "were 10/14 female (6/6 healthy volunteers, 4/8 patients)."
    )
  )

  ini({
    # ---------------------------------------------------------------
    # Structural parameters, Altcheh 2014 Table 2 ('Final model') and the
    # two displayed equations that follow it:
    #   V/F = -5.73 + 0.707 x Weight (kg)
    #   CL/F = 0.418 + 0.0049 x Age (ys) + (Weight/70)^0.0743
    # All apparent (no intravenous benznidazole exists; Discussion).
    # ---------------------------------------------------------------
    lka <- log(0.294); label("Absorption rate constant Ka (1/h)") # Altcheh 2014 Table 2: Ka = 0.294 h-1 [95% CI 0.17; 0.606]

    # V/F = b0 + b1 * WT with a NEGATIVE intercept, so b0 is the signed
    # bare vc_int (l<param> cannot carry a negative value).
    vc_int <- -5.73; label("Intercept b0 of the linear V/F-weight relationship; signed (L)") # Altcheh 2014 Table 2: b0 = -5.73 [95% CI -8.106; -2.999]
    cov_wt_vc <- 0.707; label("Linear additive effect of WT on V/F; per kg body weight (L/kg)") # Altcheh 2014 Table 2: b1 = 0.707 [95% CI 0.632; 0.802]

    # CL/F = b0 + b1 * AGE + (WT/70)^b2. The intercept is positive, so it
    # takes the log form lcl per the additive-intercept rule.
    lcl <- log(0.418); label("Intercept b0 of the additive CL/F expression (L/h)") # Altcheh 2014 Table 2: b0 = 0.418 [95% CI 0; 1.654]
    cov_age_cl <- 0.0049; label("Linear additive effect of AGE on CL/F (L/h/year)") # Altcheh 2014 Table 2: b1 = 0.0049 [95% CI 0; 0.0186]
    cov_wt_cl <- 0.0743; label("Exponent b2 of the additive (WT/70)^b2 term of CL/F (unitless)") # Altcheh 2014 Table 2: b2 = 0.0743 [95% CI 0; 3.497]

    # ---------------------------------------------------------------
    # Inter-individual variability: 'exponential error models' (Methods,
    # 'Error models'), reported as CV%. omega^2 = log(CV^2 + 1).
    # ---------------------------------------------------------------
    etalka ~ 1.953255 # Altcheh 2014 Table 2: IIV Ka = 246% -> log(2.46^2 + 1)
    etavc ~ 0.070618 # Altcheh 2014 Table 2: IIV V/F = 27.05% -> log(0.2705^2 + 1)
    etalcl ~ 0.172218 # Altcheh 2014 Table 2: IIV CL/F = 43.35% -> log(0.4335^2 + 1)

    # Residual error: 'A proportional error model' (Methods, 'Error models').
    propSd <- 0.27; label("Proportional residual error on Cc (fraction)") # Altcheh 2014 Table 2: Residual error (Proportional) = 27% [95% CI 22.8; 32.3%]
  })

  model({
    ka <- exp(lka + etalka)

    # Natural-scale covariate expressions (Altcheh 2014 displayed equations),
    # each multiplied by its exponential random effect.
    vc <- (vc_int + cov_wt_vc * WT) * exp(etavc)
    cl <- (exp(lcl) + cov_age_cl * AGE + (WT / 70)^cov_wt_cl) * exp(etalcl)

    kel <- cl / vc

    # One compartment with first-order absorption (Altcheh 2014 Results,
    # 'Initial POPPK analysis': no improvement with two compartments or
    # zero-order absorption).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg / L = mg/L, the HPLC plasma assay units.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
