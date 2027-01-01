Park_2016_imatinib <- function() {
  description <- paste0(
    "Two-compartment population PK model with Weibull-type time-dependent ",
    "first-order absorption and first-order elimination for single oral ",
    "doses of imatinib mesylate (100 or 400 mg) in healthy Korean adult ",
    "men (Park 2016). Age is a power covariate on Vc/F and Q/F ",
    "(reference 24 years). Inter-individual variability on all six ",
    "parameters with two 2x2 blocks (CL/F-Vc/F and Vp/F-Q/F); combined ",
    "proportional and additive residual error."
  )
  reference <- paste0(
    "Park GJ, Park WS, Bae S, Park SM, Han S, Yim DS. Population ",
    "pharmacokinetics of imatinib mesylate in healthy Korean subjects. ",
    "Transl Clin Pharmacol. 2016;24(2):96-104. ",
    "doi:10.12793/tcp.2016.24.2.96"
  )
  vignette <- "Park_2016_imatinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "imatinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "imatinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "imatinib", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    AGE = list(
      description = "Subject age at enrolment",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Power effect (AGE/24)^theta on Vc/F and on Q/F (Park 2016 ",
        "Table 5). The reference age of 24 years is printed in the ",
        "covariate equations; the cohort mean was 25.6 years (range ",
        "20-45, Table 1)."
      ),
      source_name = "Age"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste0(
        "Screened on CL/F, Vp/F and the Weibull shape parameter GAMMA ",
        "(Park 2016 Table 4, steps 2, 6, 10). Vp/F and GAMMA passed ",
        "forward selection but were removed at backward elimination ",
        "(p < 0.01); age was the only covariate retained in the final ",
        "model (Results, p. 99)."
      ),
      source_name = "Bwt"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 112L,
    n_studies = 3L,
    n_observations = 1773L,
    age_range = "20-45 years (mean 25.6)",
    weight_range = "52.8-85.9 kg (mean 67.1)",
    sex_female_pct = 0,
    race_ethnicity = c(Korean = 100),
    disease_state = "Healthy volunteers",
    dose_range = paste0(
      "Single oral dose of imatinib mesylate (Gleevec reference ",
      "formulation): 100 mg (n = 36, study 3) or 400 mg (n = 76, ",
      "studies 1 and 2)"
    ),
    regions = "South Korea (Seoul St. Mary's Hospital)",
    bioanalytical = paste0(
      "HPLC-MS/MS; LLOQ 3 ng/mL (100 mg study) and 5 ng/mL (400 mg ",
      "studies) (Table 2)"
    ),
    notes = paste0(
      "Three randomised 2x2 crossover bioequivalence studies; only ",
      "reference-formulation periods were modelled. Sampling predose and ",
      "0.5-72 h (400 mg) or 0.5-60 h (100 mg) after dosing (Table 1). ",
      "Estimation by NONMEM 7.3 FOCE-I."
    )
  )

  ini({
    # Structural parameters: Park 2016 Table 5 (final-model estimates).
    lcl <- log(13.6); label("Apparent clearance CL/F (L/h)") # Table 5 theta1 CL/F = 13.6 L/h
    lvc <- log(153); label("Apparent central volume Vc/F at age 24 years (L)") # Table 5 theta2 Vc/F = 153 L
    lvp <- log(64); label("Apparent peripheral volume Vp/F (L)") # Table 5 theta3 Vp = 64 L
    lq <- log(8.64); label("Apparent intercompartmental clearance Q/F at age 24 years (L/h)") # Table 5 theta4 Q = 8.64 L/h

    # Weibull absorption, Park 2016 p. 98 equation and Figure 1:
    # ka(t) = 1 - exp(-(k * t)^gamma). The printed equation carries no
    # multiplier, so the asymptotic rate constant is 1 1/h; it is encoded
    # here as a fixed kamax so the unit is explicit.
    lkamax <- fixed(log(1)); label("Asymptotic Weibull absorption rate constant KAMAX (1/h)") # p. 98 equation and Figure 1: implicit unit coefficient of '1 - exp(-(k*t)^gamma)'
    lrate_weibull <- log(0.998); label("Weibull absorption scale parameter KA1 (1/h)") # Table 5 theta5 Scale parameter = 0.998
    lshape_weibull <- log(2.24); label("Weibull absorption shape parameter GAMMA (unitless)") # Table 5 theta6 Shape parameter = 2.24

    # Covariate effects: Park 2016 Table 5 covariate equations
    # Vc = theta2 * (Age/24)^theta9 and Q = theta4 * (Age/24)^theta10.
    cov_age_vc <- 0.312; label("Power exponent of AGE/24 on Vc/F (unitless)") # Table 5 theta9 Age on Vc = 0.312
    cov_age_q <- 0.531; label("Power exponent of AGE/24 on Q/F (unitless)") # Table 5 theta10 Age on Q = 0.531

    # IIV: exponential model, variances from Park 2016 Table 5. The table
    # assigns omega33 = 0.129 to Vp and omega44 = 0.448 to Q (the abstract
    # pairs the corresponding 35.9% and 67% CVs the other way round; the
    # table is followed, see the vignette).
    etalcl + etalvc ~ c(
      0.0548,
      0.0519,
      0.0852
    ) # Table 5 omega11 = 0.0548, omega12 = 0.0519, omega22 = 0.0852
    etalvp + etalq ~ c(
      0.129,
      0.212,
      0.448
    ) # Table 5 omega33 = 0.129, omega34 = 0.212, omega44 = 0.448
    etalrate_weibull ~ 0.362 # Table 5 omega55 IIV on scale parameter = 0.362
    etalshape_weibull ~ 0.483 # Table 5 omega66 IIV on shape parameter = 0.483

    # Residual error: DV = IPRED * (1 + eps_prop) + eps_add (Methods p. 98);
    # Table 5 reports the variances sigma^2, converted here to SDs.
    propSd <- 0.3286335; label("Proportional residual error (fraction)") # Table 5 sigma2^2 = 0.108 -> sqrt(0.108)
    addSd <- fixed(0.01); label("Additive residual error (ng/mL)") # Table 5 sigma1^2 = 0.0001 (fixed) -> sqrt(0.0001)
  })

  model({
    # Individual parameters (Pj = TVP * exp(eta), Methods p. 98).
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc) * (AGE / 24)^cov_age_vc
    vp <- exp(lvp + etalvp)
    q <- exp(lq + etalq) * (AGE / 24)^cov_age_q

    kamax <- exp(lkamax)
    rate_weibull <- exp(lrate_weibull + etalrate_weibull)
    shape_weibull <- exp(lshape_weibull + etalshape_weibull)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Time-dependent first-order absorption rate constant
    # ka(t) = 1 - exp(-(KA1 * t)^GAMMA) (p. 98 and Figure 1), with t the time
    # since the oral dose. The fitted data were single doses, so time since
    # dose equals time; tad(depot) restarts the rise at each dose of a
    # repeated regimen. ka is zero before the first dose.
    ka <- 0.0
    if (tad(depot) >= 0.0) ka <- kamax * (1 - exp(-(rate_weibull * tad(depot))^shape_weibull))

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg and volume in L give mg/L; x 1000 gives ng/mL, the unit of
    # the plasma assay and of the additive residual error.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
