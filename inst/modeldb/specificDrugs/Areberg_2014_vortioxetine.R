Areberg_2014_vortioxetine <- function() {
  description <- "Two-compartment population PK model for oral vortioxetine in healthy adults (26 pooled clinical pharmacology studies), with first-order absorption after a lag time, CYP2D6-inferred-metabolic-status-specific oral clearance, a linear age effect on CL/F and a linear height effect on V2/F (Areberg 2014)"
  reference <- "Areberg J, Petersen KB, Chen G, Naik H. Population pharmacokinetic meta-analysis of vortioxetine in healthy individuals. Basic Clin Pharmacol Toxicol. 2014;115(6):552-559. doi:10.1111/bcpt.12256"
  vignette <- "Areberg_2014_vortioxetine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "vortioxetine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "vortioxetine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "vortioxetine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear additive effect on CL/F: CL/F decreases by 0.277 L/h per year of (AGE - 40). The paper says continuous covariates were centred but does not print the centring value; 40 years is the age of the paper's 'typical subject' and is the only centre that reproduces all four of its typical-subject exposure shifts (see vignette).",
      source_name = "AGE"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear additive effect on V2/F: V2/F increases by 17.4 L per cm of (HT - 175). Centring value not printed; 175 cm is the height of the paper's 'typical subject' (the same subject whose age, 40 years, is confirmed as the age centre).",
      source_name = "HT"
    ),
    CYP2D6_UM = list(
      description = "CYP2D6 ultra-metaboliser inferred metabolic status (gene-dose sum > 2)",
      units = "(binary)",
      type = "binary",
      reference_category = "0; CYP2D6_UM = CYP2D6_IM = CYP2D6_PM = 0 is the extensive-metaboliser reference",
      notes = "Inferred from genotype by the Steimer gene-dose method (full function 1, decreased 0.5, none 0; sum > 2 = UM). Typical CL/F 52.9 L/h vs 34.1 L/h in EM.",
      source_name = "CYP2D6 UM"
    ),
    CYP2D6_IM = list(
      description = "CYP2D6 intermediate-metaboliser inferred metabolic status (gene-dose sum 0.5 or 1)",
      units = "(binary)",
      type = "binary",
      reference_category = "0; CYP2D6_UM = CYP2D6_IM = CYP2D6_PM = 0 is the extensive-metaboliser reference",
      notes = "Typical CL/F 26.6 L/h vs 34.1 L/h in EM.",
      source_name = "CYP2D6 IM"
    ),
    CYP2D6_PM = list(
      description = "CYP2D6 poor-metaboliser inferred metabolic status (gene-dose sum 0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0; CYP2D6_UM = CYP2D6_IM = CYP2D6_PM = 0 is the extensive-metaboliser reference",
      notes = "Typical CL/F 18.1 L/h vs 34.1 L/h in EM. Subjects with missing CYP2D6 genotype were imputed as EM in the analysis.",
      source_name = "CYP2D6 PM"
    )
  )

  covariatesDataExcluded <- list(
    CYP2C19 = list(
      description = "CYP2C19 inferred metabolic status (EM / IM / PM)",
      units = "(categorical)",
      type = "categorical",
      notes = "Dropped ~72 OFV points as the first forward-inclusion step, but not carried forward because a model with both CYP2D6 and CYP2C19 status on CL/F was over-parameterised; not in the final model. Univariate CL/F: EM 36, IM 29, PM 25 L/h."
    ),
    SEXF = list(
      description = "Sex",
      units = "(binary)",
      type = "binary",
      notes = "Significant on V2/F and CL/F alone, but no longer significant once height was on V2/F; not in the final model."
    ),
    CRCL = list(
      description = "Creatinine clearance (Cockcroft-Gault)",
      units = "mL/min",
      type = "continuous",
      notes = "Screened; not significant in the final model."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 887,
    n_studies = 26,
    n_observations = 21758,
    age_range = "18-78 years",
    age_median = "30 years",
    weight_range = "45.2-112 kg",
    weight_median = "73.3 kg",
    height_range = "144-203 cm",
    height_median = "173 cm",
    sex_female_pct = 29.3,
    race_ethnicity = c(White = 657, Black = 98, Asian = 129, NHPI = 1, AIAN = 1, Missing = 1),
    cyp2d6_status = "UM 21, EM 540, IM 276, PM 38, missing 12 (imputed EM)",
    disease_state = "Healthy volunteers (healthy controls only from the renal- and hepatic-impairment studies)",
    dose_range = "2.5-75 mg single oral dose; 2.5-60 mg once-daily oral multiple dosing",
    regions = "EU 327, USA 444, Japan 116",
    notes = "Pooled rich-sampling data from 26 clinical pharmacology studies (Table 1); demographics in Table 2. Drug-drug-interaction studies contributed only their vortioxetine-alone periods."
  )

  ini({
    # Structural parameters: Table 4 of Areberg 2014 (final model, NONMEM 7.1, FOCE on ln-transformed data)
    lka <- log(0.142)
    label("Absorption rate constant ka (1/h)") # Table 4 'ka Estimate (1/hr)' = 0.142
    lcl <- log(34.1)
    label("Typical CL/F in CYP2D6 extensive metabolisers at age 40 y (L/h)") # Table 4 'CL/F Estimate' = 34.1 (EM)
    lvc <- log(1970)
    label("Central volume of distribution V2/F at height 175 cm (L)") # Table 4 'V2/F Estimate (L)' = 1.97 x 10^3
    lq <- log(22.5)
    label("Intercompartmental clearance Q/F (L/h)") # Table 4 'Q/F Estimate (L/hr)' = 22.5
    lvp <- log(661)
    label("Peripheral volume of distribution V3/F (L)") # Table 4 'V3/F Estimate (L)' = 6.61 x 10^2
    ltlag <- log(0.781)
    label("Absorption lag time ALAG1 (h)") # Table 4 'ALAG Estimate (hr)' = 0.781

    # CYP2D6-specific typical CL/F (Table 4: 52.9 UM, 34.1 EM, 26.6 IM, 18.1 PM L/h),
    # encoded as log-ratios to the EM value so exp(lcl + cov_...) returns each printed value exactly.
    cov_cyp2d6_um_cl <- log(52.9 / 34.1)
    label("Log ratio of typical CL/F, CYP2D6 UM vs EM (unitless)") # Table 4 'CL/F Estimate' = 52.9 (UM)
    cov_cyp2d6_im_cl <- log(26.6 / 34.1)
    label("Log ratio of typical CL/F, CYP2D6 IM vs EM (unitless)") # Table 4 'CL/F Estimate' = 26.6 (IM)
    cov_cyp2d6_pm_cl <- log(18.1 / 34.1)
    label("Log ratio of typical CL/F, CYP2D6 PM vs EM (unitless)") # Table 4 'CL/F Estimate' = 18.1 (PM)

    # Linear additive covariate effects (Methods: continuous covariates centred, all relationships linear)
    cov_age_cl <- 0.277
    label("Decrease in CL/F per year of (AGE - 40) (L/h/year)") # Table 4 'Age on CL/F (L/hr/yr)' = 0.277; Results 'CL/F decreased with age by 0.28 L/hr for every year'
    cov_ht_vc <- 17.4
    label("Increase in V2/F per cm of (HT - 175) (L/cm)") # Table 4 'Height on V2/F (L/cm)' = 17.4

    # IIV: Table 5 covariance matrix of the etas (exponential IIV on ka, V2/F, CL/F)
    etalka ~ 0.26 # Table 5 'ka' variance = 0.26 (IIV 51%)
    etalvc + etalcl ~ c(
      0.094,
      0.078, 0.18
    ) # Table 5 V2/F 0.094, CL/F-V2/F 0.078, CL/F 0.18 (IIV 31% / 42%, correlation 0.61)

    # Residual error: proportional, fitted on ln-transformed concentrations (additive in the log domain)
    expSd <- sqrt(0.0654)
    label("Residual SD on ln-transformed concentrations (unitless)") # Table 4 'Residual error Estimate' = 0.0654 (variance; 26% = 100*sqrt(0.0654))
  })

  model({
    # Typical CL/F by CYP2D6-inferred metabolic status (EM reference), then the linear age term
    tvcl_cyp2d6 <- exp(lcl + cov_cyp2d6_um_cl * CYP2D6_UM + cov_cyp2d6_im_cl * CYP2D6_IM + cov_cyp2d6_pm_cl * CYP2D6_PM)
    cl <- (tvcl_cyp2d6 - cov_age_cl * (AGE - 40)) * exp(etalcl)
    vc <- (exp(lvc) + cov_ht_vc * (HT - 175)) * exp(etalvc)
    ka <- exp(lka + etalka)
    q <- exp(lq)
    vp <- exp(lvp)
    tlag <- exp(ltlag)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    alag(depot) <- tlag
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L: mg/L x 1000 = ng/mL
    Cc <- 1000 * central / vc
    Cc ~ lnorm(expSd)
  })
}
