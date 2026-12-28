Zhao_2014_chloroquine <- function() {
  description <- "Population PK model for oral chloroquine (plasma) after the fixed-dose azithromycin-chloroquine combination tablet in healthy adults and children with uncomplicated falciparum malaria (Zhao 2014). Two-compartment model with first-order absorption after a lag time and linear elimination; body weight enters CL/F and Q/F (exponent 0.75, fixed) and V1/F and V2/F (exponent 1, fixed) allometrically with reference weight 70 kg; correlated IIV on CL/F and V1/F; log-normal residual error."
  reference <- "Zhao Q, Tensfeldt TG, Chandra R, Mould DR. Population pharmacokinetics of azithromycin and chloroquine in healthy adults and paediatric malaria subjects following oral administration of fixed-dose azithromycin and chloroquine combination tablets. Malar J. 2014;13:36. doi:10.1186/1475-2875-13-36"
  vignette <- "Zhao_2014_azithromycin_chloroquine"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "chloroquine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "chloroquine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "chloroquine", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight at baseline.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric power model normalised to the 70 kg reference patient (Zhao 2014 Methods 'Population PK analysis'), with exponents fixed at 0.75 on CL/F and Q2/F and at 1 on V1/F and V2/F (Table 2 'Normalized for weight' rows). The only covariate retained in the final model.",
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
    dose_range = "Children: about 10 mg/kg chloroquine (base) once daily for 3 days as AZCQ 300/100 mg (>= 20 kg) or 150/50 mg (5 to < 20 kg) tablets. Adults: single dose as two AZCQ 250/155 mg tablets (310 mg) or one commercial 300 mg chloroquine tablet.",
    regions = "Six sites in sub-Saharan Africa (children); United States (adults).",
    n_observations = "1197 plasma chloroquine concentrations.",
    notes = "219 subjects: 40 healthy adults, 123 children aged < 5 years and 56 children aged 5 to 12 years (Zhao 2014 Results 'Subject disposition and demographics'). Paediatric sampling was sparse (pre-dose day 0 and day 2, 3 h and 8 h after the day-2 dose, one random sample on day 7); adult sampling was intensive to 96 h. Desethylchloroquine was measured in children only and was not modelled. No baseline demographics table is published."
  )

  ini({
    # Structural parameters for the 70 kg reference patient (Zhao 2014 Methods).
    lka <- log(6.12); label("Absorption rate constant, Ka (1/h)") # Zhao 2014 Table 2: Ka = 6.12 1/h (RSE 29.4%)
    ltlag <- log(0.387); label("Absorption lag time, LAG (h)") # Zhao 2014 Table 2: LAG = 0.387 h (RSE 6.7%)
    lcl <- log(59.1); label("Apparent clearance, CL/F, at 70 kg (L/h)") # Zhao 2014 Table 2: CL/F = 59.1 L/h (RSE 2.3%)
    lvc <- log(2870); label("Apparent central volume, V1/F, at 70 kg (L)") # Zhao 2014 Table 2: V1/F = 2,870 L (RSE 4.3%)
    lq <- log(61.4); label("Apparent intercompartmental clearance, Q2/F, at 70 kg (L/h)") # Zhao 2014 Table 2: Q2/F = 61.4 L/h (RSE 11.3%)
    lvp <- log(1890); label("Apparent peripheral volume, V2/F, at 70 kg (L)") # Zhao 2014 Table 2: V2/F = 1,890 L (RSE 4.9%)

    # Allometric exponents fixed a priori (Zhao 2014 Methods; Table 2).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL/F and Q2/F (unitless)") # Zhao 2014 Table 2: 'Normalized for weight 0.75 FIXED'
    cov_wt_vc <- fixed(1); label("Allometric exponent on V1/F and V2/F (unitless)") # Zhao 2014 Table 2: 'Normalized for weight 1 FIXED'

    # IIV: Table 2 gives %CV; variances use omega^2 = log(CV^2 + 1).
    # The printed 'CL:V1 covariance 0.72' is a correlation coefficient: as a
    # covariance it would imply a correlation near 5.
    # cov = 0.72 * sqrt(log(1 + 0.305^2) * log(1 + 0.466^2)) = 0.09519.
    etalcl + etalvc ~ c(
      0.08895,
      0.09519,
      0.19652
    ) # Zhao 2014 Table 2: CL/F 30.5% CV, V1/F 46.6% CV, CL:V1 0.72

    # Residual error: log-transform-both-sides additive error (Zhao 2014
    # Methods), i.e. log-normal on the linear scale. Table 2 prints 0.249;
    # taken as the SD on the log scale (see vignette).
    expSd <- 0.249; label("Log-scale residual error SD (unitless)") # Zhao 2014 Table 2: residual error 0.249 (RSE 2.6%)
  })
  model({
    wt_ref <- 70

    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / wt_ref)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / wt_ref)^cov_wt_vc
    q <- exp(lq) * (WT / wt_ref)^cov_wt_cl
    vp <- exp(lvp) * (WT / wt_ref)^cov_wt_vc

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    alag(depot) <- exp(ltlag)
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
