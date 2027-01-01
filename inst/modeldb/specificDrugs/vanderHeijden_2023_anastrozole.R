vanderHeijden_2023_anastrozole <- function() {
  description <- paste(
    "Naive pooled data (NPD) PK model for oral microdose anastrozole in",
    "healthy adult men (van der Heijden 2023). Developed from digitized",
    "microdose plasma concentration data (1.98 ug single oral dose) to",
    "evaluate extrapolation to therapeutic dosing (1 mg single oral dose in",
    "postmenopausal women with advanced breast cancer). Two-compartment linear",
    "disposition with zero-order absorption over a fixed 1-h duration into",
    "the central compartment, bioavailability fixed to 1, no inter-individual",
    "variability (NPD approach), and proportional residual error.",
    sep = " "
  )
  reference <- paste(
    "van der Heijden L, van Nuland M, Beijnen J, Huitema A, Dorlo T.",
    "A naive pooled data approach for extrapolation of Phase 0 microdose",
    "trials to therapeutic dosing regimens. Clin Transl Sci.",
    "2023;16(2):258-268. doi:10.1111/cts.13446",
    sep = " "
  )
  vignette <- "vanderHeijden_2023_gemcitabine_anastrozole"
  units <- list(time = "h", dosing = "ug", concentration = "ug/L")

  compartmentData <- list(
    central = list(
      analyte = "anastrozole",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "anastrozole",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 6L,
    n_studies = 1L,
    age_mean = "30.2 +/- 8.3 years",
    sex_female_pct = 0,
    race_ethnicity = c(Japanese = 100),
    disease_state = paste(
      "Healthy volunteers (microdose model-development cohort; therapeutic",
      "extrapolation evaluated against 6 postmenopausal women with advanced",
      "breast cancer, age 64.2 +/- 6.0 years)."
    ),
    dose_range = paste(
      "1.98 ug single oral microdose co-administered with cetrozole and",
      "TDM-322 (model-development fit); 1 mg single oral dose (therapeutic",
      "extrapolation evaluation)."
    ),
    regions = "Japan (microdose study; therapeutic comparator from published clinical dose-finding study).",
    n_observations = paste(
      "66 anastrozole plasma concentrations from 6 subjects digitized via",
      "Plot Digitizer v2.6.8 over 0-72 h postdose (LC-MS/MS LLOQ 0.2 pg/mL;",
      "therapeutic comparator sampled over 0-100 h by gas chromatography)."
    ),
    notes = paste(
      "Demographics from Supplemental Table S1 and Methods ('Anastrozole",
      "studies'). Software: NONMEM 7.3 (FOCE-I, ADVAN4 TRANS4), NPD fit",
      "without between-subject variability. Uncertainty evaluated via",
      "sampling importance resampling (SIR)."
    )
  )

  ini({
    # Anastrozole 2-compartment structural parameters (Table 2).
    # Zero-order oral absorption directly into central compartment (NONMEM
    # ADVAN4 compartment 2, D2 = 1 h fixed; F = 1 fixed).
    lvc <- log(4.52) ; label("Central volume of distribution Vc (L)") # Table 2 'Vc (L)' = 4.52 (95% CI 0.43-9.62)
    lvp <- log(79.5) ; label("Peripheral volume of distribution Vp (L)") # Table 2 'Vp (L)' = 79.5 (95% CI 71.6-87.1)
    lcl <- log(1.57) ; label("Apparent clearance Cl (L/h)") # Table 2 'Cl (L/h)' = 1.57 (95% CI 1.44-1.72)
    lq <- log(139) ; label("Intercompartmental clearance Q (L/h)") # Table 2 'Q (L/h)' = 139 (95% CI 109-177)
    lfcentral <- fixed(log(1)) ; label("Bioavailability F (fraction)") # Table 2 'F' = 1 (footnote a: fixed)
    ld1 <- fixed(log(1)) ; label("Zero-order absorption duration D2 into central (h)") # Table 2 'D2 (h)' = 1 (footnote a: fixed; dosing into compartment 2)

    # Proportional residual error (Table 2). Unlike Table 1 (M3 SDs), Table 2
    # FOCE-I reports variance sigma^2 = 0.0428 -> SD = sqrt(0.0428) = 0.2069,
    # verified to four digits against Figure 3b CWRES and Figure S3 VPC.
    # Additive error was fixed to 0 / omitted (Results: 'estimated to be close
    # to zero'). No IIV (NPD model).
    propSd <- 0.2069 ; label("Proportional residual error SD (fraction)") # Table 2 'sigma^2 proportional' = 0.0428 (95% CI 0.0309-0.0633); sqrt(0.0428) = 0.2069
  })

  model({
    # Typical PK parameters (NPD model: no IIV and no covariates).
    vc <- exp(lvc)
    vp <- exp(lvp)
    cl <- exp(lcl)
    q <- exp(lq)
    fcentral <- exp(lfcentral)
    d1 <- exp(ld1)

    # Micro-constants (1/h).
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment disposition with zero-order oral input into central over
    # d1 = 1 h (dose records require rate = -2 so rxode2 applies dur(central)).
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(central) <- fcentral
    dur(central) <- d1

    # Plasma concentration in ug/L (= ng/mL): dose (ug) / volume (L) = ug/L.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
