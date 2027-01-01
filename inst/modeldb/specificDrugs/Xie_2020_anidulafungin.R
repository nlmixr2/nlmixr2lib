Xie_2020_anidulafungin <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous anidulafungin in",
    "infants to older adults (1.8 days to 81 years, 0.75-240 kg) with",
    "confirmed, suspected or high-risk invasive candidiasis, pooled across",
    "one pediatric phase 3b study, two adult studies and one pediatric",
    "investigator-initiated PK study (Xie 2020). Zero-order infusion into the",
    "central compartment with first-order elimination. Body weight",
    "(reference 70 kg) enters CL, Vc and Vp as estimated power functions; Q",
    "carries no weight term. Correlated IIV on CL and Vc, independent IIV on",
    "Q and Vp, and a proportional residual error."
  )
  reference <- paste(
    "Xie R, McFadyen L, Raber S, Swanson R, Tawadrous M, Leister-Tebbe H,",
    "Cohen-Wolkowiez M, Benjamin DK, Liu P. Population analysis of",
    "anidulafungin in infants to older adults with confirmed or suspected",
    "invasive candidiasis. Clin Pharmacol Ther. 2020;108(2):316-325.",
    "doi:10.1002/cpt.1831. All estimates are from supplementary Table S3",
    "('Parameter estimates for the final model')."
  )
  vignette <- "Xie_2020_anidulafungin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "central"

  compartmentData <- list(
    central = list(analyte = "anidulafungin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "anidulafungin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Table S3 footnote b: 'theta = thetaTV*(WT/70 kg)**thetax', applied",
        "to CL, Vc and Vp (footnote a: typical values are for a 70 kg",
        "patient). Q has no weight term in Table S3. Pooled cohort median",
        "54.0 kg, range 0.75-240.0 kg (Table 1). Baseline (time-fixed) per",
        "subject; the paper does not state that weight was time-varying."
      ),
      source_name = "WT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 163L,
    n_studies = 4L,
    n_observations = 797L,
    age_range = "1.8 days to 81 years",
    age_median = "21 years",
    weight_range = "0.75-240.0 kg",
    weight_median = "54.0 kg",
    sex_female_pct = 41.7,
    race_ethnicity = c(White = 83.44, Black = 6.13, Asian = 4.91, Other = 4.91),
    disease_state = paste(
      "Confirmed, suspected or high risk of invasive candidiasis; adult",
      "studies included ICU patients and neutropenic and non-neutropenic",
      "patients"
    ),
    dose_range = paste(
      "Pediatric (< 18 years): 3.0 mg/kg IV loading dose (max 200 mg) then",
      "1.5 mg/kg IV once daily (max 100 mg). Adults: 200 mg IV loading dose",
      "then 100 mg IV once daily."
    ),
    regions = "Multinational (Pfizer-sponsored studies plus a Duke University investigator-initiated study)",
    notes = paste(
      "Study 1 (NCT00761267, n = 66, 1 month to < 18 years), Study 2",
      "(NCT00496197, n = 33 adults), Study 3 (NCT00689338, n = 50 adult ICU",
      "patients) and the pediatric investigator-initiated study (n = 14,",
      "neonates and infants < 24 months; ages 1.8-451.1 days). 391 of 797",
      "concentrations (49.1%) came from pediatric patients. Demographics",
      "from Table 1 and Supplementary Table S1; sampling schedules in",
      "Supplementary Table S2. Assay LLOQ 50 ug/L."
    )
  )

  ini({
    # Structural parameters for a 70 kg patient (Table S3 footnote a)
    lcl <- log(1.16); label("Clearance for a 70 kg patient (L/h)") # Table S3: 'CL, L/h' = 1.16 (RSE 3.92%)
    lvc <- log(26.7); label("Central volume of distribution for a 70 kg patient (L)") # Table S3: 'Vc, L' = 26.7 (RSE 6.5%)
    lq <- log(2.37); label("Intercompartmental clearance (L/h)") # Table S3: 'Q, L/h' = 2.37 (RSE 15.2%)
    lvp <- log(22.4); label("Peripheral volume of distribution for a 70 kg patient (L)") # Table S3: 'Vp, L' = 22.4 (RSE 12.9%)

    # Estimated body-weight power exponents, (WT/70)^theta (Table S3 footnote b)
    cov_wt_cl <- 0.915; label("Power exponent of body weight on CL (unitless)") # Table S3: 'WT on CL' = 0.915 (RSE 2.98%); Results text rounds to 0.92
    cov_wt_vc <- 1.2; label("Power exponent of body weight on Vc (unitless)") # Table S3: 'WT on Vc' = 1.2 (RSE 4.95%)
    cov_wt_vp <- 0.769; label("Power exponent of body weight on Vp (unitless)") # Table S3: 'WT on Vp' = 0.769 (RSE 6.04%); Results text rounds to 0.77

    # IIV. Diagonals are omega^2 = (CV%/100)^2; the CL-Vc off-diagonal is the
    # printed value taken as a covariance (Table S3 footnote c: 'estimate of
    # the covariance between CL and Vc'), implied correlation 0.908.
    etalcl + etalvc ~ c(0.143641, 0.16, 0.216225) # Table S3: 'IIV on CL, %' = 37.9 -> 0.379^2; 'Corr CL-Vc' = 0.16 (footnote c: covariance); 'IIV on Vc, %' = 46.5 -> 0.465^2
    etalq ~ 0.272484 # Table S3: 'IIV on Q, %' = 52.2 -> 0.522^2 (shrinkage 54.6%)
    etalvp ~ 0.289444 # Table S3: 'IIV on Vp, %' = 53.8 -> 0.538^2 (shrinkage 44.7%)

    # Residual error
    propSd <- 0.212; label("Proportional residual error (fraction)") # Table S3: 'Residual error, %' = 21.2 (RSE 6.77%)
  })

  model({
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
