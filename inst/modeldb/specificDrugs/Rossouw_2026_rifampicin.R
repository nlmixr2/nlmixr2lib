Rossouw_2026_rifampicin <- function() {
  description <- paste(
    "One-compartment population PK model for oral rifampicin at steady",
    "state in South African adults with HIV-associated pulmonary",
    "tuberculosis and without diabetes, randomised to adjunctive metformin",
    "or not (METHOD trial, Rossouw 2026). First-order absorption",
    "(ka 1.03 1/h) and linear elimination (CL 15.8 L/h, V 50.8 L at a",
    "45 kg fat-free mass, allometric exponents 0.75 / 1). Concomitant",
    "metformin lowers bioavailability by 24.0%. Between-subject variability",
    "on CL and two-occasion between-occasion variability on bioavailability",
    "and ka; combined proportional (32.1%) and additive (0.0234 mg/L)",
    "residual error."
  )
  reference <- paste(
    "Rossouw J, Wallis R, Kornfeld H, Singhal A, Maartens G, Wiesner L,",
    "Denti P, Wasmann RE. The effect of metformin on the pharmacokinetics of",
    "rifampicin, isoniazid, and pyrazinamide in adults with tuberculosis.",
    "Antimicrob Agents Chemother. 2026. doi:10.1128/aac.00748-26.",
    "Parameter estimates from Table 3; model equations from the rifampicin",
    "NONMEM control stream in supplementary section S3.",
    sep = " "
  )
  vignette <- "Rossouw_2026_metformin_first_line_tb_drugs"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "rifampicin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "rifampicin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass, computed from sex, total body weight and height by the Janmahasatian (2005) formula",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric size descriptor on CL and V with exponents 0.75 / 1,",
        "normalised to TVFFM = 45 kg as in the control stream. Fat-free",
        "mass fitted better than total body weight (dOFV -11.5). Cohort",
        "median 46.7 kg (IQR 41.1-51.8), Table 1."
      ),
      source_name = "FFM_KG"
    ),
    CONMED_METFORMIN = list(
      description = "Concomitant metformin: 1 = randomised to the adjunctive metformin arm, 0 = control arm",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no metformin)",
      notes = paste(
        "Metformin hydrochloride 500 mg once daily for the first week, then",
        "twice daily to week 12, taken together with the fixed-dose TB",
        "combination; all PK sampling was at week 5, so the indicator is",
        "time-fixed within the modelled period. Multiplies the",
        "bioavailability by (1 + cov_conmed_metformin_fdepot) (control stream",
        "MET_BIO = 1 + THETA(7)). dOFV -7.26."
      ),
      source_name = "METFORMIN"
    ),
    OCC = list(
      description = "Occasion index (1 or 2) for the between-occasion variability on bioavailability and ka",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Each dose and the observations that follow it are one occasion",
        "(Methods); the control stream multiplexes the etas over OCC 1 and",
        "2, each pair sharing one variance. On the week-5 PK visit occasion",
        "1 is the dose before the visit with its pre-dose sample and",
        "occasion 2 the observed dose. Any other OCC value switches the",
        "between-occasion variability off."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested in the stepwise covariate search (Methods) and not retained."
    ),
    ALCOHOL_USE = list(
      description = "Alcohol consumption above 5 g/day",
      units = "(binary)",
      type = "binary",
      notes = "Tested in the stepwise covariate search (Methods) and not retained; 34.6% of participants (Table 1)."
    ),
    ART_STATUS = list(
      description = "Antiretroviral therapy status at the week-5 PK visit: not on ART, recently initiated, or ART-experienced at study entry",
      units = "(category)",
      type = "categorical",
      notes = "Tested in the stepwise covariate search (Methods) and not retained; dolutegravir-based ART in 79.5% at the PK visit."
    ),
    LIVER_FUNCTION = list(
      description = "Liver function markers (bilirubin, AST, ALT)",
      units = "(various)",
      type = "continuous",
      notes = "Tested in the stepwise covariate search (Methods) and not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 78L,
    n_studies = 1L,
    age_range = "median 43 years (IQR 35-49); 18-65 years eligible",
    weight_range = "median 60.8 kg (IQR 53.9-67.8)",
    ffm_range = "median 46.7 kg (IQR 41.1-51.8)",
    height_range = "median 166 cm (IQR 160-172)",
    sex_female_pct = 37.2,
    race_ethnicity = "Not reported; participants were enrolled in South Africa",
    disease_state = paste(
      "HIV-associated, rifampicin-susceptible pulmonary tuberculosis without",
      "diabetes; 79.5% on dolutegravir-based ART at the PK visit"
    ),
    dose_range = paste(
      "Fixed-dose combination tablets once daily (rifampicin 150 mg per",
      "tablet, with isoniazid 75 mg, pyrazinamide 400 mg and ethambutol",
      "275 mg) by South African weight band: 3 tablets at 38-54 kg, 4 at",
      "55-70 kg, 5 at 71 kg or more (450, 600 or 750 mg rifampicin);",
      "sampled at steady state at week 5 after an overnight fast."
    ),
    regions = "South Africa (Johannesburg and Gqeberha)",
    co_medication = paste(
      "Metformin 500 mg twice daily in 43 of 78 participants (Results;",
      "Table 1 lists 41); dolutegravir-based ART."
    ),
    notes = paste(
      "Pharmacokinetic substudy of the METHOD phase IIa randomised trial",
      "(NCT04930744). Intensive sampling (pre-dose, 1, 2, 4, 6, 8, 10 h) in",
      "19 and semi-intensive (pre-dose, 2, 6 h) in 59 participants; 72",
      "(23.2%) rifampicin concentrations below the LLOQ were handled by the",
      "M7+ method. Saturable hepatic elimination, first-pass extraction",
      "and transit absorption (the Chirehwa framework) were tested and not",
      "supported."
    )
  )

  ini({
    # Structural values are Table 3 and match the supplementary S3 control
    # stream's $THETA (15.8, 50.8, 1.03, 0.321, -0.240).
    lcl <- log(15.8)
    label("Clearance at the reference fat-free mass of 45 kg (L/h)") # Table 3 clearance = 15.8 L/h (13.5-18.7); control stream THETA(1)
    lvc <- log(50.8)
    label("Volume of distribution at the reference fat-free mass of 45 kg (L)") # Table 3 central volume = 50.8 L (42.9-60.4); control stream THETA(2)
    lka <- log(1.03)
    label("First-order absorption rate constant (1/h)") # Table 3 ka = 1.03 1/h (0.774-1.48); control stream THETA(3)
    lfdepot <- fixed(log(1))
    label("Oral bioavailability without metformin (unitless)") # Table 3 bioavailability = 1 fixed; control stream THETA(4) = 1 FIX
    cov_conmed_metformin_fdepot <- -0.240
    label("Fractional change in bioavailability with concomitant metformin (unitless)") # Table 3 metformin effect on bioavailability = -24.0% (-7.83 to -36.3); control stream THETA(7) = -0.240

    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent of fat-free mass on clearance (unitless)") # Methods 'fixed allometric exponents (0.75 for clearances and 1 for volumes)'; control stream ALLMCL_FFM
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of fat-free mass on volume (unitless)") # Methods; control stream ALLMV_FFM

    # Table 3 percentages are sqrt(exp(omega^2) - 1) of the control stream
    # $OMEGA variances: 0.164 -> 42.2%, 0.0930 -> 31.2%, 0.0936 -> 31.3%.
    etalcl ~ 0.164
    label("Between-subject variability in CL (log-scale variance)") # Table 3 BSV clearance = 42.2%; control stream $OMEGA 0.164
    etaiov_fdepot_1 ~ 0.0930
    label("Between-occasion variability in bioavailability, occasion 1 (log-scale variance)") # Table 3 BOV F = 31.2%; control stream $OMEGA 0.0930
    etaiov_fdepot_2 ~ fix(0.0930) # control stream $OMEGA BLOCK(1) SAME
    etaiov_ka_1 ~ 0.0936
    label("Between-occasion variability in ka, occasion 1 (log-scale variance)") # Table 3 BOV Ka = 31.3%; control stream $OMEGA 0.0936
    etaiov_ka_2 ~ fix(0.0936) # control stream $OMEGA BLOCK(1) SAME

    # Control stream $ERROR: W = SQRT(ADD^2 + PROP^2) with ADD = THETA(6) +
    # 0.2 * LLOQ, THETA(6) = 0 FIX and LLOQ = 0.117 mg/L.
    propSd <- 0.321
    label("Proportional residual error (fraction)") # Table 3 proportional error = 32.1% (29.0-37.8); control stream THETA(5) = 0.321
    addSd <- fixed(0.0234)
    label("Additive residual error (mg/L)") # Table 3 additive error 0.02 mg/L fixed; control stream ADD = 0 + 0.2 * 0.117 = 0.0234
  })
  model({
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2

    cl <- exp(lcl + etalcl) * (FFM / 45)^cov_ffm_cl
    vc <- exp(lvc) * (FFM / 45)^cov_ffm_vc
    ka <- exp(lka + iov_ka)
    fdepot <- exp(lfdepot + iov_fdepot) *
      (1 + cov_conmed_metformin_fdepot * CONMED_METFORMIN)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    f(depot) <- fdepot

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
