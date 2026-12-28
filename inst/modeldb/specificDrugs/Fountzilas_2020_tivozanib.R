Fountzilas_2020_tivozanib <- function() {
  description <- "One-compartment population PK model for oral tivozanib in adults with advanced inoperable hepatocellular carcinoma (Fountzilas 2020): first-order absorption and linear elimination, parameters apparent (relative to the unknown bioavailability), exponential IIV on ka, CL/F and V/F, proportional residual error, no covariates."
  reference <- "Fountzilas C, Gupta M, Lee S, Krishnamurthi S, Estfan B, Wang K, Attwood K, Wilton J, Bies R, Bshara W, Iyer R. A multicentre phase 1b/2 study of tivozanib in patients with advanced inoperable hepatocellular carcinoma. Br J Cancer. 2020;122(7):963-970. doi:10.1038/s41416-020-0737-6"
  vignette <- "Fountzilas_2020_tivozanib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "tivozanib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tivozanib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 27L,
    n_studies = 1L,
    age_range = "23.3-81.8 years (efficacy population, N = 19)",
    age_median = "67.5 years (efficacy population, N = 19)",
    sex_female_pct = 0,
    disease_state = "Advanced or metastatic inoperable hepatocellular carcinoma, Child-Pugh class A, ECOG 0-2, no prior systemic therapy; hepatitis B or C allowed. Baseline albumin median 4.0 g/dL (3.3-4.7) and bilirubin median 0.9 mg/dL (0.3-1.9) in the efficacy population.",
    dose_range = "Tivozanib 1 mg (DL1) or 1.5 mg (DL2) orally once daily, 21 days on / 7 days off; recommended phase 2 dose 1 mg. PK sampled on cycle 1 days 1 and 15, pre-dose and 2 and 4 h post-dose.",
    regions = "United States (Roswell Park Comprehensive Cancer Centre; Case Comprehensive Cancer Centre)",
    notes = "All 27 treated patients were in the PK analysis (NCT01835223); one post-dose sample BLQ (LLOQ 0.500 ng/mL), handled with M3. Demographics in Table 1 are for the 19-patient efficacy population (all male); the 27-patient PK population demographics are not reported. Weight, race and covariate testing were not reported."
  )

  ini({
    # Supplement Table 3 'Primary PK Parameters estimates' (NONMEM 7.4.1, FOCE-I with Laplacian)
    lka <- log(0.239); label("Absorption rate constant ka (1/h)") # Supplement Table 3, 'ka/F' = 0.239 1/h (RSE 59.0%)
    lcl <- log(0.803); label("Apparent clearance CL/F (L/h)") # Supplement Table 3, 'CL/F' = 0.803 L/h (RSE 14.1%)
    lvc <- log(105); label("Apparent volume of distribution V/F (L)") # Supplement Table 3, 'V/F' = 105 L (RSE 25.9%)

    # IIV: exponential (log-normal) random effects; the %CV in Supplement Table 3
    # is converted to the log-scale variance as omega^2 = log(1 + CV^2).
    etalka ~ 0.2857 # Supplement Table 3, 'IIV in ka/F' = 57.5 %CV -> log(1 + 0.575^2)
    etalcl ~ 0.1653 # Supplement Table 3, 'IIV in CL/F' = 42.4 %CV -> log(1 + 0.424^2)
    etalvc ~ 0.1904 # Supplement Table 3, 'IIV in V/F' = 45.8 %CV -> log(1 + 0.458^2)

    # Supplement Table 3 prints 0.0923 in the '%CV' column; read as the NONMEM
    # $SIGMA variance of the proportional error, so the SD is sqrt(0.0923).
    propSd <- 0.3038; label("Proportional residual error (fraction)") # Supplement Table 3, 'Proportional residual unexplained variability' = 0.0923 (variance) -> sqrt(0.0923)
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg and volume in L give mg/L; x 1000 for ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
