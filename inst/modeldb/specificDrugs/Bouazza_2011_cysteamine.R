Bouazza_2011_cysteamine <- function() {
  description <- "One-compartment population PK model with first-order oral absorption for cysteamine (immediate-release cysteamine bitartrate, Cystagon) in children and adults with nephropathic cystinosis, with allometric body-weight scaling of CL/F (exponent 0.75) and V/F (exponent 1) normalised to 70 kg, sequentially linked to an indirect-response PD model for polymorphonuclear white-blood-cell cystine in which plasma cysteamine stimulates the first-order cystine removal (dR/dt = kout * R0 - kout * Emax * C / (EC50 + C) * R, no drug-independent loss term, as printed in Bouazza 2011). Dose is mg cysteamine base; plasma cysteamine is in umol/L (MW 77.15 g/mol); cystine is in nmol half-cystine/mg protein."
  reference <- "Bouazza N, Treluyer JM, Ottolenghi C, Urien S, Deschenes G, Ricquier D, Niaudet P, Chadefaux-Vekemans B. Population pharmacokinetics and pharmacodynamics of cysteamine in nephropathic cystinosis patients. Orphanet J Rare Dis. 2011;6:86. doi:10.1186/1750-1172-6-86"
  vignette <- "Bouazza_2011_cysteamine"
  units <- list(time = "h", dosing = "mg", concentration = "umol/L")
  dosing <- "depot"

  # Polymorphonuclear-leukocyte cystine content, the PD response state of the
  # indirect-response model; not a canonical compartment.
  paper_specific_compartments <- c("cystine")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of CL/F (exponent 0.75) and V/F (exponent 1), reference 70 kg (Methods 'Modeling strategy'; Table 2 footnote). Cohort range 7.6-83 kg, mean 34.3 kg (Table 1).",
      source_name = "BW"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "cysteamine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cysteamine", units = "mg", specimen = "plasma", verified = TRUE),
    cystine = list(
      analyte = "cystine (nmol half-cystine per mg protein)",
      units = "nmol/mg",
      specimen = "blood cell",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 69L,
    n_studies = 2L,
    n_observations = "250 plasma cysteamine and 243 white-blood-cell cystine concentrations",
    age_range = "0.4-36 years",
    age_mean = "12.5 years",
    weight_range = "7.6-83 kg",
    weight_mean = "34.3 kg",
    height_range = "67-177 cm",
    sex_female_pct = NA_real_,
    race_ethnicity = NA,
    renal_function = "Creatinine clearance 6.4-172.5 mL/min (mean 88.6); serum creatinine 24-800 umol/L (mean 125.2)",
    disease_state = "Nephropathic cystinosis treated with immediate-release cysteamine bitartrate",
    dose_range = "Cysteamine bitartrate capsules every 6 hours; median daily dose 1 g (range 0.2-2.7 g), mean 35.5 (SD 21) mg/kg/day",
    regions = "France (Paris paediatric nephrology and metabolic biochemistry centres, per the author affiliations; recruitment sites not stated)",
    notes = "Thirteen non-transplant patients (2.5-28 years, 13.7-80.2 kg) at steady state contributed predose and 2, 3, 4 and 6 h post-dose samples; 56 routine-monitoring patients contributed 6 h post-dose samples (Methods 'Study design'). Cysteamine measured as total cysteamine by LC-MS/MS; polymorphonuclear-cell cystine by LC-MS/MS. Fitted in Monolix 3.1s (SAEM); PK fitted first, then a simultaneous PK-PD fit. Sex and race not reported."
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened on the PK parameters but not retained after allometric weight scaling (Results 'Cysteamine pharmacokinetics')."
    ),
    CRCL = list(
      description = "Creatinine clearance",
      units = "mL/min",
      type = "continuous",
      notes = "Screened on the PK parameters but not retained (Results 'Cysteamine pharmacokinetics')."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Screened as 'size' on the PK parameters but not retained (Results 'Cysteamine pharmacokinetics')."
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Screened on the PK parameters but not retained (Results 'Cysteamine pharmacokinetics')."
    )
  )

  ini({
    # Structural PK, typical 70 kg patient (Table 2)
    lka <- log(1.38); label("Absorption rate constant ka (1/h)") # Table 2: ka = 1.38 1/h (RSE 7%)
    lcl <- log(42.3); label("Apparent clearance CL/F (L/h)") # Table 2: CL/F = 42.3 L/h/70 kg (RSE 8%)
    lvc <- log(82.4); label("Apparent volume of distribution V/F (L)") # Table 2: V/F = 82.4 L/70 kg (RSE 11%)

    # Allometric exponents, fixed (Methods 'Modeling strategy'; Table 2 footnote)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL/F (unitless)") # Table 2 footnote: PWR = 0.75 for CL
    cov_wt_vc <- fixed(1); label("Allometric exponent on V/F (unitless)") # Table 2 footnote: PWR = 1 for V

    # Structural PD, indirect response with stimulated removal (Table 2)
    lrbase <- log(1.59); label("Baseline (predose) WBC cystine R0, half-cystine per protein (nmol/mg)") # Table 2: Ro = 1.59 nmol half-cystine/mg protein (RSE 9%)
    lkout <- log(20.2); label("First-order cystine removal rate constant kout (1/h)") # Table 2: Kout = 20.2 1/h (RSE 33%)
    lemax <- log(3.82); label("Maximal stimulation of kout Emax (unitless)") # Table 2: Emax = 3.82 (RSE 7%)
    lec50 <- log(12.5); label("Cysteamine concentration giving half-maximal stimulation EC50 (umol/L)") # Table 2: EC50 = 12.5 umol/L (RSE 15%)

    # IIV, exponential; Monolix omega is a standard deviation, so variance = omega^2
    etalcl ~ 0.0784 # Table 2: omega CL/F = 0.28 (RSE 10%); 0.28^2
    etalrbase ~ 0.3844 # Table 2: omega Ro = 0.62 (RSE 11%); 0.62^2

    # Residual error, proportional (Results)
    propSd <- 0.45; label("Proportional residual error, plasma cysteamine (fraction)") # Table 2: PK sigma = 0.45 (RSE 5%)
    propSd_cystine <- 0.49; label("Proportional residual error, WBC cystine (fraction)") # Table 2: PD sigma = 0.49 (RSE 5%)
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    kel <- cl / vc

    rbase <- exp(lrbase + etalrbase)
    kout <- exp(lkout)
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    kin <- kout * rbase

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # central in mg cysteamine base, vc in L -> mg/L; x 1000 / 77.15 g/mol
    # (cysteamine MW) -> umol/L, the unit EC50 and the observations use.
    Cc <- central / vc * 1000 / 77.15

    # Methods equation: the drug stimulates the removal of cystine and there
    # is no drug-independent loss term, so kin = kout * R0 is a production
    # rate and R0 is the value of the state at the start of the solve.
    cystine(0) <- rbase
    d/dt(cystine) <- kin - kout * emax * Cc / (ec50 + Cc) * cystine

    Cc ~ prop(propSd)
    cystine ~ prop(propSd_cystine)
  })
}
