Zhao_2014_azithromycin <- function() {
  description <- "Population PK model for oral azithromycin (serum) after the fixed-dose azithromycin-chloroquine combination tablet in healthy adults and children with uncomplicated falciparum malaria (Zhao 2014). Three-compartment model with first-order absorption (no lag) and linear elimination; body weight enters every clearance (exponent 0.75, fixed) and volume (exponent 1, fixed) allometrically with reference weight 70 kg; correlated IIV on CL/F and V1/F; log-normal residual error."
  reference <- "Zhao Q, Tensfeldt TG, Chandra R, Mould DR. Population pharmacokinetics of azithromycin and chloroquine in healthy adults and paediatric malaria subjects following oral administration of fixed-dose azithromycin and chloroquine combination tablets. Malar J. 2014;13:36. doi:10.1186/1475-2875-13-36"
  vignette <- "Zhao_2014_azithromycin_chloroquine"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "azithromycin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "azithromycin", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "azithromycin", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "azithromycin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight at baseline.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric power model normalised to the 70 kg reference patient (Zhao 2014 Methods 'Population PK analysis'), with exponents fixed at 0.75 on CL/F, Q2/F and Q3/F and at 1 on V1/F, V2/F and V3/F (Methods; Table 2 'Normalized for weight' rows). The only covariate retained in the final model.",
      source_name = "Weight at baseline"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 219,
    n_studies = 2,
    age_range = "6 months to adult (children 6-59 months and 5-12 years; healthy adults)",
    weight_range = "Not reported in Zhao 2014; the 6-59 month AZCQ cohort weighed 6.1-19.0 kg (mean 12.5) per the companion efficacy report (Sykes 2015, doi:10.1186/s12936-015-0620-8, Table 2).",
    disease_state = "Children with symptomatic uncomplicated Plasmodium falciparum malaria (efficacy study) and healthy adult volunteers (bioavailability study).",
    dose_range = "Children: about 30 mg/kg azithromycin once daily for 3 days as AZCQ 300/100 mg (>= 20 kg) or 150/50 mg (5 to < 20 kg) tablets. Adults: single 500 mg dose as two AZCQ 250/155 mg tablets or one commercial 500 mg azithromycin tablet.",
    regions = "Six sites in sub-Saharan Africa (children); United States (adults).",
    n_observations = "1198 serum azithromycin concentrations.",
    notes = "219 subjects: 40 healthy adults, 123 children aged < 5 years and 56 children aged 5 to 12 years (Zhao 2014 Results 'Subject disposition and demographics'). Paediatric sampling was sparse (pre-dose day 0 and day 2, 3 h and 8 h after the day-2 dose, one random sample on day 7); adult sampling was intensive to 96 h. No baseline demographics table is published."
  )

  ini({
    # Structural parameters for the 70 kg reference patient (Zhao 2014 Methods).
    lka <- log(0.259); label("Absorption rate constant, Ka (1/h)") # Zhao 2014 Table 2: Ka = 0.259 1/h (RSE 10.2%)
    lcl <- log(100); label("Apparent clearance, CL/F, at 70 kg (L/h)") # Zhao 2014 Table 2: CL/F = 100 L/h (RSE 6.1%)
    lvc <- log(186); label("Apparent central volume, V1/F, at 70 kg (L)") # Zhao 2014 Table 2: V1/F = 186 L (RSE 22.4%)
    lq <- log(180); label("Apparent intercompartmental clearance to peripheral1, Q2/F, at 70 kg (L/h)") # Zhao 2014 Table 2: Q2/F = 180 L/h (RSE 8.2%)
    lvp <- log(2890); label("Apparent first peripheral volume, V2/F, at 70 kg (L)") # Zhao 2014 Table 2: V2/F = 2,890 L (RSE 4.8%)
    lq2 <- log(10.6); label("Apparent intercompartmental clearance to peripheral2, Q3/F, at 70 kg (L/h)") # Zhao 2014 Table 2: Q3/F = 10.6 L/h (RSE 19.0%)
    lvp2 <- log(2610); label("Apparent second peripheral volume, V3/F, at 70 kg (L)") # Zhao 2014 Table 2: V3/F = 2,610 L (RSE 46.7%)

    # Allometric exponents fixed a priori (Zhao 2014 Methods: 0.75 for
    # clearances and 1 for volumes; Table 2 '0.75 FIXED' / '1 FIXED').
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL/F, Q2/F and Q3/F (unitless)") # Zhao 2014 Table 2: 'Normalized for weight 0.75 FIXED'
    cov_wt_vc <- fixed(1); label("Allometric exponent on V1/F, V2/F and V3/F (unitless)") # Zhao 2014 Table 2: 'Normalized for weight 1 FIXED'

    # IIV: Table 2 gives %CV; variances use omega^2 = log(CV^2 + 1).
    # The printed 'CL:V1 covariance 0.28' is a correlation coefficient: read
    # as a covariance, the chloroquine column's 0.72 would imply a
    # correlation near 5, so both columns are taken as correlations.
    # cov = 0.28 * sqrt(log(1 + 0.313^2) * log(1 + 1.13^2)) = 0.07765.
    etalcl + etalvc ~ c(
      0.09346,
      0.07765,
      0.82282
    ) # Zhao 2014 Table 2: CL/F 31.3% CV, V1/F 113% CV, CL:V1 0.28

    # Residual error: log-transform-both-sides additive error (Zhao 2014
    # Methods), i.e. log-normal on the linear scale. Table 2 prints 0.406;
    # taken as the SD on the log scale (see vignette).
    expSd <- 0.406; label("Log-scale residual error SD (unitless)") # Zhao 2014 Table 2: residual error 0.406 (RSE 2.4%)
  })
  model({
    wt_ref <- 70

    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / wt_ref)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / wt_ref)^cov_wt_vc
    q <- exp(lq) * (WT / wt_ref)^cov_wt_cl
    vp <- exp(lvp) * (WT / wt_ref)^cov_wt_vc
    q2 <- exp(lq2) * (WT / wt_ref)^cov_wt_cl
    vp2 <- exp(lvp2) * (WT / wt_ref)^cov_wt_vc

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
