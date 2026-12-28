FDA_2006_celecoxib_pk <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption for",
    "celecoxib oral suspension in children with juvenile rheumatoid arthritis",
    "(JRA, 2 to <17 years) pooled with adults with rheumatoid arthritis (RA),",
    "fitted by the sponsor (Pfizer) to study N49-01-02-195 and the adult RA",
    "suspension data and reviewed in the FDA Clinical Pharmacology Review for",
    "NDA 20-998 SE5-021 (pediatric supplement, 2006). Final Model: CL/F and V/F",
    "scale with body weight as power functions normalised to 41 kg, CL/F is",
    "20.6% higher in the sex coded 1 (taken here to be male; see vignette),",
    "correlated log-normal IIV on CL/F and V/F, and a proportional residual",
    "error estimated separately for JRA and adult RA subjects.",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. Clinical Pharmacology Review (with appended Pharmacometrics",
    "Review) for Celebrex (celecoxib) capsules, NDA 20-998 SUPPL-21 (SE5-021),",
    "pediatric exclusivity submission for juvenile rheumatoid arthritis;",
    "reviewers S. C. Nallani and A. Bhattaram, signed 2006-11-22; action date",
    "2006-12-15. Population PK Final Model: Pharmacometrics Review PDF pp. 55-56",
    "(document pp. 84-85).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/020998s021_celecoxib_Celebrex-ClinPharmRev.pdf",
    sep = " "
  )
  vignette <- "FDA_2006_celecoxib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot")

  compartmentData <- list(
    depot = list(
      analyte = "celecoxib",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "celecoxib",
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
        "Power functions (WT/41)^theta on CL/F and V/F (Final Model covariate",
        "sub-model equations, PDF p. 55). 41 kg is the normalising weight",
        "printed in the equations."
      ),
      source_name = "Weight"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = 1,
      notes = paste(
        "The review prints CL_i = theta3 * (Weight/41)^theta7 * (1 + theta8 * Sex)",
        "with theta8 = 0.206 but does not state which sex is coded 1. Sex = 1 is",
        "taken as male, so male CL/F is 20.6% higher and the female value is the",
        "printed typical value: the review simulated a female to obtain the upper",
        "(safety) exposure boundary (PDF p. 22 and p. 67), and the individual",
        "CL/F mean of the adult RA group (44.9 L/h, 61% female) is matched better",
        "with that coding. Implemented as (1 + cov_male_cl * (1 - SEXF))."
      ),
      source_name = "Sex"
    ),
    CHILD = list(
      description = "Pediatric (JRA) subject indicator, 1 = JRA child or adolescent, 0 = adult RA",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Switches the proportional residual SD between the JRA subjects",
        "(2.0-16.9 years) and the adult RA subjects (18.9-83.2 years)",
        "(PDF p. 56 rows 'Residual Variability (%CV) JRA / Adult RA'). The band",
        "spans children and adolescents below 17 years."
      ),
      source_name = "JRA vs Adult RA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 188L,
    n_studies = 2L,
    age_range = "JRA 2.0-16.9 years (median 11.1-11.3); adult RA 18.9-83.2 years (median 52.6)",
    weight_range = "JRA 10.6-92.7 kg (median 35.9-37.3); adult RA 53.3-112.8 kg (median 81.7)",
    sex_female_pct = 69.1,
    race_ethnicity = "JRA: White 54.6%, Black 9.2%, Asian 2.6%, not listed 33.6%; adult RA: White 100%",
    disease_state = "Juvenile rheumatoid arthritis (pauciarticular or polyarticular course) and adult rheumatoid arthritis",
    dose_range = paste(
      "JRA: celecoxib oral suspension 3 or 6 mg/kg BID given as fixed weight-band",
      "doses of 25-150 mg BID (3 mg/kg arm) or 50-300 mg BID (6 mg/kg arm);",
      "adult RA: 200 mg BID suspension for 2 weeks"
    ),
    regions = "Not stated in the review",
    notes = paste(
      "797 plasma concentrations: 73 JRA subjects (266 observations, 3 mg/kg",
      "BID), 79 JRA subjects (279 observations, 6 mg/kg BID) and 36 adult RA",
      "subjects (252 observations, 200 mg BID) (PDF p. 50; demographics PDF",
      "p. 51). Sparse JRA sampling (pre-dose or 12 h, 0.5, 3, 6 h after the",
      "most recent dose); adult samples at the Week 2 visit pre-dose and",
      "0.25-6 h post-dose. Fitted in NONMEM by the sponsor."
    )
  )

  ini({
    # Pharmacometrics Review PDF p. 56, 'Final Model' column; covariate
    # equations PDF p. 55.
    lka <- log(0.778); label("Absorption rate constant (1/h)") # PDF p. 56: Ka 0.778 (SE 0.079) 1/h
    lcl <- log(35.2); label("Apparent clearance CL/F for a 41-kg female (L/h)") # PDF p. 56: CL/F 35.2 (SE 1.58) L/h
    lvc <- log(406); label("Apparent volume V/F for a 41-kg subject (L)") # PDF p. 56: V/F 406 (SE 32.8) L
    cov_wt_cl <- 0.265; label("Power exponent of (WT/41) on CL/F (unitless)") # PDF p. 56: CL/F Weight 0.265 (SE 0.063)
    cov_wt_vc <- 0.499; label("Power exponent of (WT/41) on V/F (unitless)") # PDF p. 56: V/F Weight 0.499 (SE 0.115)
    cov_male_cl <- 0.206; label("Fractional increase in CL/F for males (unitless)") # PDF p. 56: CL/F Gender 0.206 (SE 0.074); coding of Sex = 1 inferred, see covariateData

    # IIV: PDF p. 56 second table, Model 4 'Final Model' variances 0.211
    # (45.9%) and 0.297 (54.5%); eta correlation 0.89 (first table).
    # Covariance = 0.89 * sqrt(0.211 * 0.297) = 0.2228.
    etalcl + etalvc ~ c(0.211, 0.2228, 0.297)

    propSd_Cc_ped <- 0.495; label("Proportional residual SD, JRA subjects (fraction)") # PDF p. 56: Residual Variability (%CV) JRA 49.5
    propSd_Cc_adult <- 0.378; label("Proportional residual SD, adult RA subjects (fraction)") # PDF p. 56: Residual Variability (%CV) Adult RA 37.8
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 41)^cov_wt_cl * (1 + cov_male_cl * (1 - SEXF))
    vc <- exp(lvc + etalvc) * (WT / 41)^cov_wt_vc
    kel <- cl / vc

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central

    # Dose in mg and volume in L give mg/L; x1000 for ng/mL.
    Cc <- central / vc * 1000

    propSd <- propSd_Cc_ped * CHILD + propSd_Cc_adult * (1 - CHILD)
    Cc ~ prop(propSd)
  })
}
