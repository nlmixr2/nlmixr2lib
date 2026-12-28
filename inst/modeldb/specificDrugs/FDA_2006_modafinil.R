FDA_2006_modafinil <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption and an",
    "absorption lag time for oral racemic modafinil (Provigil) in pediatric",
    "patients, fitted by the sponsor (Cephalon) in NONMEM to pooled sparse and",
    "rich data from pediatric attention-deficit/hyperactivity disorder (ADHD)",
    "studies and reproduced in the FDA Pediatric Clinical Pharmacology Review of",
    "NDA 20-717 (narcolepsy pediatric supplement, review signed 2006). The same",
    "ADHD model was shown to predict modafinil concentrations in the pediatric",
    "narcolepsy study (3027). Body weight is a covariate on apparent clearance",
    "(power model, exponent 0.349) and on apparent central volume (additive",
    "linear slope 0.492 L/kg); inter-compartmental clearance Q/F and peripheral",
    "volume Vp/F carry no weight effect. Interindividual variability is on ka,",
    "CL/F and Vc/F; residual error is proportional (23% CV). The review did not",
    "print the covariate reference weight, so a rounded 40 kg (near the pooled",
    "ADHD cohort mean of 41.7 kg) is used; see the validation vignette.",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. Pediatric Clinical Pharmacology",
    "Review for Provigil (modafinil) Tablets, NDA 20-717 (excessive sleepiness",
    "due to narcolepsy in pediatric patients), sponsor Cephalon, submission date",
    "December 21, 2005, review signed electronically August 16, 2006 (Primary",
    "reviewer Venkatesh Atul Bhattaram). Population pharmacokinetic parameter",
    "table (Question 2), p. 9.",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/020717s21_modafinil_Provigil-ClinPharmRev.pdf .",
    sep = " "
  )
  vignette <- "FDA_2006_modafinil"
  paper_specific_parameters <- c("llag")
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    WT = list(
      description = "Total body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Acts on apparent clearance CL/F through a power model (exponent 0.349)",
        "and on apparent central volume Vc/F through an additive linear slope",
        "(0.492 L/kg). The FDA review (p. 9 parameter table) prints only the",
        "point estimates and the covariate labels ('Exponent of weight on CL/F',",
        "'Slope of weight on V/F (L/kg)'), not the full equations or the",
        "reference weight. A rounded reference weight of 40 kg is used, close to",
        "the pooled ADHD modeling-cohort mean of 41.7 kg (median 38.1 kg).",
        "Units: kg."
      ),
      source_name = "WT"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "modafinil",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "modafinil",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "modafinil",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 552L,
    n_studies = 5L,
    age_range = "6-17 years",
    weight_range = "18.8-101.6 kg",
    weight_median = "38.1 kg",
    weight_mean = "41.7 kg",
    sex_female_pct = 27.7,
    disease_state = paste(
      "Model developed in pediatric patients with attention-deficit/",
      "hyperactivity disorder (ADHD); shown to predict concentrations in",
      "pediatric narcolepsy (study C1538/3027)."
    ),
    dose_range = "85-425 mg/day oral",
    regions = "United States",
    fitted_by = "sponsor (Cephalon)",
    notes = paste(
      "Pooled ADHD pharmacokinetic analysis dataset: 399 males and 153 females",
      "(552 subjects) across phase 1 study C1538d/113/BA/US and phase 3 studies",
      "C1538d/309-312/AD/US; sparse plus rich sampling. Age is a continuous",
      "covariate in the modeling. Demographics from the FDA review demographic",
      "tables (pp. 7-8). The minimum value of the objective function was",
      "624.230. The racemic-modafinil pediatric narcolepsy study (3027) provided",
      "97 subjects with sparse PK used to confirm the ADHD model."
    )
  )

  ini({
    # Structural parameters -- apparent (oral) values at the 40 kg reference weight
    lka <- log(1.14)
    label("First-order absorption rate constant ka (1/h)") # FDA review p. 9 table 'ka (1/hr)' = 1.14 (SEM 27.6%)
    lcl <- log(2.10)
    label("Apparent clearance CL/F at 40 kg (L/h)") # FDA review p. 9 table 'CL/F (L/hr)' = 2.10 (SEM 4.9%)
    lvc <- log(19.1)
    label("Apparent central volume Vc/F at 40 kg (L)") # FDA review p. 9 table 'Vc/F (L)' = 19.1 (SEM 6.9%)
    lq <- log(0.448)
    label("Apparent inter-compartmental clearance Q/F (L/h)") # FDA review p. 9 table 'Q/F (L/hr)' = 0.448 (SEM 24.3%)
    lvp <- log(16.3)
    label("Apparent peripheral volume Vp/F (L)") # FDA review p. 9 table 'Vp/F (L)' = 16.3 (SEM 65.6%)
    ltlag <- log(0.401)
    label("Absorption lag time (h)") # FDA review p. 9 table 'Lag Time (hr)' = 0.401 (SEM 9.3%)

    # Body-weight covariate effects
    cov_wt_cl <- 0.349
    label("Exponent of body weight on CL/F, reference 40 kg (unitless)") # FDA review p. 9 table 'Exponent of weight on CL/F' = 0.349 (SEM 30.7%)
    cov_wt_vc <- 0.492
    label("Additive slope of body weight on Vc/F, reference 40 kg (L/kg)") # FDA review p. 9 table 'Slope of weight on V/F (L/kg)' = 0.492 (SEM 20.3%)

    # Interindividual variability (log-normal; omega^2 = log(1 + CV^2))
    etalka ~ log(1 + 0.940^2) # FDA review p. 9 table ka IIV = 94.0% CV (SEM 42.8%)
    etalcl ~ log(1 + 0.172^2) # FDA review p. 9 table CL/F IIV = 17.2% CV (SEM 38.1%)
    etalvc ~ log(1 + 0.062^2) # FDA review p. 9 table Vc/F IIV = 6.2% CV (SEM 313%)

    # Residual error
    propSd <- 0.230
    label("Proportional residual error (fraction)") # FDA review p. 9 table 'Residual Variability (%CV)' = 23.0 (SEM 18.7%)
  })

  model({
    # Individual parameters: weight on CL/F is a power model, weight on Vc/F is
    # an additive linear slope, both referenced to 40 kg (see covariateData).
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / 40)^cov_wt_cl
    vc <- (exp(lvc) + cov_wt_vc * (WT - 40)) * exp(etalvc)
    q <- exp(lq)
    vp <- exp(lvp)

    # Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment disposition with first-order lagged oral absorption
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- exp(ltlag)

    # Observation and error model
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
