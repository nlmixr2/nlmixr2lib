Brussee_2019_sildenafil_reference <- function() {
  description <- paste(
    "One-compartment oral population PK reference model for sildenafil in",
    "children aged 1-17 years with pulmonary arterial hypertension (Brussee",
    "2019). Data-driven model in which apparent clearance (referenced to 70 kg)",
    "and apparent distribution volume (referenced to 28 kg) scale with body",
    "weight via estimated power exponents; first-order absorption rate constant",
    "fixed at 1 1/h. Log-normal IIV on CL/F; proportional residual error."
  )
  reference <- paste(
    "Brussee JM, Krekels EHJ, Calvier EAM, Palic S, Rostami-Hodjegan A,",
    "Danhof M, Barrett JS, de Wildt SN, Knibbe CAJ.",
    "A Pediatric Covariate Function for CYP3A-Mediated Midazolam Clearance",
    "Can Scale Clearance of Selected CYP3A Substrates in Children.",
    "AAPS J. 2019;21(5):81. doi:10.1208/s12248-019-0351-9."
  )
  vignette <- "Brussee_2019_midazolam_sildenafil"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/L"
  )

  compartmentData <- list(
    depot = list(
      analyte = "sildenafil",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "sildenafil",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on CL/F (normalized to 70 kg) and on V/F (normalized",
        "to cohort median weight of 28 kg; Table III, Reference model; cohort",
        "range 8.2-106.0 kg)."
      ),
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested in systematic covariate analysis (Methods) and not retained",
        "after body weight. Cohort median 10 years (range 1-17 years; Table I)."
      )
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Tested in systematic covariate analysis (girls relative to boys;",
        "Methods) and not retained. Cohort 57 male / 99 female (37%/63%;",
        "Table I)."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 156L,
    n_studies = 1L,
    age_range = "1-17 years",
    age_median = "10 years",
    weight_range = "8.2-106.0 kg",
    weight_median = "28.0 kg",
    sex_female_pct = 63,
    disease_state = "Pulmonary arterial hypertension",
    dose_range = paste(
      "10-80 mg oral TID at steady state (median 20 mg; weight-stratified",
      "low/medium/high dose groups: 10/20/40/80 mg)"
    ),
    notes = paste(
      "591 steady-state plasma samples (median 4, range 1-4 samples/patient at",
      "trough and ~3, 6, and 8 h post-dose) from a randomized, double-blind,",
      "placebo-controlled, dose-ranging trial (Barst et al. 2012); baseline",
      "demographics in Table I."
    )
  )

  ini({
    # Structural PK parameters (Table III, Reference model; apparent oral parameters)
    lka <- fixed(log(1)); label("First-order oral absorption rate constant (1/h)")   # Table III: ka = 1 fix (h^-1)
    lcl <- log(113); label("Apparent clearance at 70 kg (L/h)")                      # Table III (Reference model): (CL/F)_70kg = 113 L/h (RSE 13%)
    lvc <- log(540); label("Apparent volume of distribution at 28 kg (L)")           # Table III (Reference model): (V/F)_28kg = 540 L (RSE 33%)

    # Body-weight power exponents (Table III, Reference model)
    cov_wt_cl <- 1.08; label("Body weight power exponent on CL/F (unitless)")          # Table III (Reference model): k1 = 1.08 (RSE 11%)
    cov_wt_vc <- 3.18; label("Body weight power exponent on V/F (unitless)")           # Table III (Reference model): k2 = 3.18 (RSE 10%)

    # Interindividual variability (Table III, Reference model, variance omega^2)
    etalcl ~ 0.493  # Table III (Reference model): 'omega^2 CL/F' = 0.493 (RSE 14%)

    # Residual unexplained variability (Table III, Reference model, variance sigma^2)
    propSd <- sqrt(0.627); label("Proportional residual error SD (fraction)")        # Table III (Reference model): 'Proportional error sigma^2' = 0.627 (RSE 7%) -> SD = sqrt(0.627) = 0.792
  })

  model({
    # Reference body weights from Table III (70 kg for CL/F, 28 kg for V/F)
    wt_ref_cl <- 70
    wt_ref_vc <- 28

    # Individual PK parameters (Eq. 1, Eq. 3, Table III Reference model)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / wt_ref_cl)^cov_wt_cl
    vc <- exp(lvc) * (WT / wt_ref_vc)^cov_wt_vc

    # Micro-constant
    kel <- cl / vc

    # One-compartment oral ODE system (amounts in mg, time in h)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Concentration in ug/L (1 mg/L = 1000 ug/L; Supplement Fig. S4)
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
