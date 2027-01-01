FDA_1991_benazeprilat <- function() {
  description <- paste(
    "One-compartment population PK model for benazeprilat (active metabolite)",
    "after once-daily oral benazepril in hypertensive pediatric patients aged",
    "0.91-16.9 years (Novartis Study US03), fitted by the sponsor in NONMEM",
    "and reported in the FDA Clinical Pharmacology and Biopharmaceutics",
    "review of the Lotensin pediatric supplement (NDA 019851). The benazepril",
    "dose enters a depot and appears as benazeprilat through a single",
    "first-order formation/absorption rate constant; apparent clearance",
    "matures with age by a hyperbolic (Emax, hill = 1) function, exponential",
    "IIV on CL/F and V/F, and exponential (log-normal) residual error."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER). NDA 019851 (Lotensin, benazepril hydrochloride tablets;",
    "Novartis; original approval 1991-06-25), pediatric supplement SE5-028",
    "(submitted 2003-04-28). Clinical Pharmacology and Biopharmaceutics Review",
    "(reviewer Elena V. Mishina, review dated 2003-10-16), Section 6.1.3,",
    "Study US03 population PK analysis of benazeprilat: Table 14 (PDF pp.",
    "40-41, final model 20 'CL vs. AGE (Emax)'), age-correction equation (PDF",
    "p. 43), Table 16 (PDF p. 45, final estimates) and text on PDF p. 45. URL:",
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
        "Hyperbolic maturation of CL/F: CL = theta1 * AGE / (AGE + theta4),",
        "theta4 = 15.1 years, inferred from the review's age-correction",
        "equation 'Age corrected CL = CL x (Age + 15.1) / Age' (PDF p. 43)",
        "for model 20. Modelled range 0.91-16.9 years (review Table 10, PDF",
        "p. 38)."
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
      analyte = "benazeprilat",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 56L,
    n_studies = 1L,
    studies = paste(
      "Novartis Study US03: multicenter, open-label, steady-state PK study of",
      "once-daily oral benazepril in 57 pediatric patients; 56 of them had",
      "benazeprilat concentrations above the 0.5 ng/mL limit of quantitation",
      "(209 of 281 samples) and form the benazeprilat analysis set."
    ),
    age_range = "0.91-16.9 years",
    age_median = "10.8 years",
    age_mean_sd = "10.4 +/- 4.8 years",
    weight_range = "9.5-165.9 kg",
    weight_median = "48.9 kg",
    height_range = "72-190 cm",
    sex_female_pct = 54,
    race_ethnicity = c(Caucasian = 57, Black = 34, Other = 9),
    disease_state = "Pediatric hypertension (87.5%) or other conditions with proteinuria (12.5%)",
    dose_range = paste(
      "Benazepril hydrochloride 0.1-0.5 mg/kg once daily (suspension for",
      "ages <= 6 years, 5 or 10 mg tablet for older children); analysis set",
      "2.2-80 mg/day (0.083-1.63 mg/kg/day)"
    ),
    regions = "United States",
    notes = paste(
      "Demographics of the benazeprilat NONMEM analysis set from review Table",
      "10 and the categorical table that follows it (PDF p. 38). Sparse",
      "sampling: each subject was randomised to one of four 4-sample windows",
      "(1-4, 5-8, 12-15 or 21-24 h post dose) at steady state (review PDF p.",
      "28)."
    )
  )

  ini({
    # Structural parameters -- review Table 16 (PDF p. 45), final model 20
    lka <- log(0.755); label("First-order benazeprilat formation/absorption rate constant (1/h)") # Table 16: ka (theta3) = 0.755 +/- 0.157 1/h
    lcl <- log(30.3); label("Maximal (mature) apparent clearance of benazeprilat CL/F (L/h)") # Table 16: CL (theta1) = 30.3 +/- 12.2 L/h
    lvc <- log(90.4); label("Apparent volume of distribution of benazeprilat V/F (L)") # Table 16: V (theta2) = 90.4 +/- 20.2 L

    # Age maturation of CL/F -- Table 14 model 20 'CL vs. AGE (Emax)'; equation PDF p. 43
    lage50_cl <- log(15.1); label("Age at half-maximal apparent clearance (year)") # Table 16: Age on CL (theta4) = 15.1 +/- 9.59; PDF p. 43: 'Age corrected CL = CL x (Age + 15.1) / Age'

    # IIV -- review Table 16 (PDF p. 45)
    etalcl ~ 0.22 # Table 16: 'Inter-subject variance on CL' = 0.22 +/- 0.06; text PDF p. 45: 46.9% = sqrt(0.22)
    etalvc ~ 0.74 # Table 16: 'Inter-subject variance on V' = 0.74 +/- 0.39; text PDF p. 45: 86.0% = sqrt(0.74)

    # Residual error -- review Table 16 (PDF p. 45); exponential model (PDF p. 40)
    expSd <- 0.332; label("Residual SD on the log scale (unitless)")  # Table 16: residual variance sigma1^2 = 0.11 +/- 0.02 (exponential model); text PDF p. 45: residual variability 33.2% = sqrt(0.11)
  })

  model({
    # Individual parameters (Table 14 model 20; age equation PDF p. 43)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * AGE / (exp(lage50_cl) + AGE)
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    # The benazepril dose is the input; benazeprilat appears in central via ka
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg / L * 1000 = ng/mL
    Cc <- 1000 * central / vc
    Cc ~ lnorm(expSd)
  })
}
