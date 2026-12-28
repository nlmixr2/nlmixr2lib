Brussee_2019_sildenafil_extrapolation <- function() {
  description <- paste(
    "One-compartment oral population PK extrapolation model for sildenafil in",
    "children aged 1-17 years with pulmonary arterial hypertension (Brussee",
    "2019). Apparent clearance is scaled from adult CL/F (100 L/h at 70 kg)",
    "using the pediatric CYP3A midazolam body-weight exponent (0.874), both",
    "fixed; apparent distribution volume (referenced to 28 kg), its weight",
    "exponent, IIV on CL/F, and proportional residual error are estimated from",
    "the pediatric sildenafil data; absorption rate constant fixed at 1 1/h."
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
        "Power covariate on CL/F (normalized to 70 kg with exponent 0.874",
        "transferred from the midazolam model, Eq. 5) and on V/F (normalized",
        "to cohort median weight of 28 kg; Table III, Extrapolation model;",
        "cohort range 8.2-106.0 kg)."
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
        "Not included in the extrapolation model; cohort median 10 years",
        "(range 1-17 years; Table I)."
      )
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Not included in the extrapolation model; cohort 57 male / 99 female",
        "(37%/63%; Table I)."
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
    # Structural PK parameters (Table III, Extrapolation model; apparent oral parameters)
    lka <- fixed(log(1)); label("First-order oral absorption rate constant (1/h)")    # Table III: ka = 1 fix (h^-1)
    lcl <- fixed(log(100)); label("Adult apparent clearance at 70 kg, literature value (L/h)") # Table III (Extrapolation model): (CL/F)_70kg = 100 fix (41 L/h / 0.41, Methods ref 32)
    lvc <- log(590); label("Apparent volume of distribution at 28 kg (L)")            # Table III (Extrapolation model): (V/F)_28kg = 590 L (RSE 29%)

    # Body-weight power exponents (Table III, Extrapolation model)
    cov_wt_cl <- fixed(0.874); label("Body weight power exponent on CL/F, transferred from midazolam (unitless)") # Table III (Extrapolation model): k1 = 0.874 fix (from midazolam model, Table II & Eq. 5)
    cov_wt_vc <- 3.18; label("Body weight power exponent on V/F (unitless)")            # Table III (Extrapolation model): k2 = 3.18 (RSE 10%)

    # Interindividual variability (Table III, Extrapolation model, variance omega^2)
    etalcl ~ 0.510  # Table III (Extrapolation model): 'omega^2 CL/F' = 0.510 (RSE 13%)

    # Residual unexplained variability (Table III, Extrapolation model, variance sigma^2)
    propSd <- sqrt(0.651); label("Proportional residual error SD (fraction)")         # Table III (Extrapolation model): 'Proportional error sigma^2' = 0.651 (RSE 8%) -> SD = sqrt(0.651) = 0.807
  })

  model({
    # Reference body weights from Table III (70 kg for CL/F, 28 kg for V/F)
    wt_ref_cl <- 70
    wt_ref_vc <- 28

    # Individual PK parameters (Eq. 1, Eq. 5, Table III Extrapolation model)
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
