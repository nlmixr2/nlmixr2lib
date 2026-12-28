FDA_1991_benazepril <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption for",
    "benazepril (parent drug) at steady state in hypertensive pediatric",
    "patients aged 0.91-16.9 years (Novartis Study US03), fitted by the",
    "sponsor in NONMEM and reported in the FDA Clinical Pharmacology and",
    "Biopharmaceutics review of the Lotensin pediatric supplement (NDA",
    "019851). Apparent oral clearance increases linearly with age (additive",
    "slope per year above 0.91 years), exponential IIV on CL/F only, and",
    "combined proportional plus additive residual error."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER). NDA 019851 (Lotensin, benazepril hydrochloride tablets;",
    "Novartis; original approval 1991-06-25), pediatric supplement SE5-028",
    "(submitted 2003-04-28). Clinical Pharmacology and Biopharmaceutics Review",
    "(reviewer Elena V. Mishina, review dated 2003-10-16), Section 6.1.3,",
    "Study US03 population PK analysis of benazepril: Table 7 (PDF p. 34,",
    "final covariate model 23), Table 8 (PDF p. 34, final estimates) and",
    "text on PDF p. 35. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/019851s028_benazepril_Lotensin_ClinPharmReview.pdf"
  )
  vignette <- "FDA_1991_benazepril"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  dosing <- "depot"

  covariateData <- list(
    AGE = list(
      description = "Subject age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Additive linear term (AGE - 0.91) * 13.9 L/h on CL/F (review Table 7,",
        "PDF p. 34). 0.91 years is the youngest subject in the analysis set",
        "(review Table 3, PDF p. 31); modelled range 0.91-16.9 years."
      ),
      source_name = "AGE"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "benazepril",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "benazepril",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 31L,
    n_studies = 1L,
    studies = paste(
      "Novartis Study US03: multicenter, open-label, steady-state PK study of",
      "once-daily oral benazepril in 57 pediatric patients; 31 of them had",
      "benazepril concentrations above the 0.5 ng/mL limit of quantitation",
      "(67 of 281 samples) and form the benazepril analysis set."
    ),
    age_range = "0.91-16.9 years",
    age_median = "11.9 years",
    age_mean_sd = "10.6 +/- 4.9 years",
    weight_range = "9.5-165.9 kg",
    weight_median = "65.2 kg",
    height_range = "72-190 cm",
    sex_female_pct = 55,
    race_ethnicity = c(Caucasian = 52, Black = 39, Other = 9),
    disease_state = "Pediatric hypertension (90%) or other conditions with proteinuria (10%)",
    dose_range = paste(
      "Benazepril hydrochloride 0.1-0.5 mg/kg once daily (suspension for",
      "ages <= 6 years, 5 or 10 mg tablet for older children); analysis set",
      "4-30 mg/day (0.083-1.10 mg/kg/day)"
    ),
    regions = "United States",
    notes = paste(
      "Demographics of the benazepril NONMEM analysis set from review Table 3",
      "(PDF p. 31). Sparse sampling: each subject was randomised to one of",
      "four 4-sample windows (1-4, 5-8, 12-15 or 21-24 h post dose) at steady",
      "state (review PDF p. 28)."
    )
  )

  ini({
    # Structural parameters -- review Table 8 (PDF p. 34), final model 23
    lka <- log(0.88); label("First-order absorption rate constant (1/h)") # Table 8: ka (theta3) = 0.88 +/- 0.34 1/h
    lcl <- log(129); label("Apparent oral clearance CL/F at age 0.91 years (L/h)") # Table 8: CL (theta1) = 129 +/- 30.0 L/h
    lvc <- log(203); label("Apparent volume of distribution V/F (L)") # Table 8: V (theta2) = 203 +/- 69.9 L

    # Covariate effect -- review Table 7 (PDF p. 34): TVCL = theta1 + (AGE - 0.91) x theta6
    cov_age_cl <- 13.9; label("Additive increase in CL/F per year of age above 0.91 years (L/h/year)") # Table 8: Age on CL (theta6) = 13.9 +/- 4.79

    # IIV -- review Table 8 (PDF p. 34)
    etalcl ~ 0.11 # Table 8: 'Variance on CL' = 0.11 +/- 0.05; text PDF p. 35: IIV 33.2% for CL = sqrt(0.11)

    # Residual error -- review Table 8 (PDF p. 34) and text PDF p. 35
    propSd <- 0.548; label("Proportional residual error SD (fraction)") # Table 8: proportional error term (theta4) = 0.30 +/- 0.038; text PDF p. 35: proportional error 54.8% = sqrt(0.30)
    addSd <- 0.75; label("Additive residual error SD (ng/mL)") # Table 8: additive error term (theta5) = 0.75 +/- 0.06; text PDF p. 35: additive 0.75 ng/mL
  })

  model({
    # Individual parameters (review Table 7, model 23)
    ka <- exp(lka)
    cl <- (exp(lcl) + cov_age_cl * (AGE - 0.91)) * exp(etalcl)
    vc <- exp(lvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg / L * 1000 = ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
