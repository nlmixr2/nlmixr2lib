Miao_2019_vortioxetine <- function() {
  description <- paste(
    "Two-compartment population PK model for oral vortioxetine in healthy",
    "Chinese adults and Chinese patients with major depressive disorder",
    "(pooled N = 186 across two phase I studies and one phase III study),",
    "with first-order absorption after a lag time and linear elimination.",
    "ALAG1 (0.781 h) is fixed from the cited healthy-subject meta-analysis",
    "(Areberg 2014); Q/F (22.5 L/h) and V3/F (661 L) are unreported in",
    "Miao 2019 and inherited from Areberg 2014 Table 4 (the stated",
    "structural base, reproducing the reported 79.8 h mean half-life);",
    "and body weight on V2/F is retained as a placeholder held at 0 because",
    "its form, centring weight, and estimate are unreported (Miao 2019).",
    sep = " "
  )
  reference <- paste(
    "Miao J, Wang G, Hou J, Areberg J, Zhao Y, Hojer AM, Ettrup A.",
    "Pharmacokinetics and Safety of Vortioxetine in the Chinese Population.",
    "Adv Ther. 2019;36(11):3134-3146. doi:10.1007/s12325-019-01092-4.",
    "Structural base and inherited ALAG1, Q/F, and V3/F from Areberg J,",
    "Petersen KB, Chen G, Naik H (2014) Basic Clin Pharmacol Toxicol",
    "115(6):552-559, doi:10.1111/bcpt.12256; see modellib('Areberg_2014_vortioxetine').",
    sep = " "
  )
  vignette <- "Miao_2019_vortioxetine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "vortioxetine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "vortioxetine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "vortioxetine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Weight on V2/F was the only significant covariate-parameter relationship in the final model (increase in V2/F with increasing weight; Results PK Evaluation), but neither its functional form, centring weight, nor coefficient is reported in Miao 2019 or its supplement. Carried here centred on the printed popPK dataset mean weight (61.4 kg; Discussion) with cov_wt_vc held at 0 as a placeholder so V2/F equals 2000 L at every weight until an estimate is supplied.",
      source_name = "weight"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested during covariate screening (Methods PK Evaluation); not retained in the final model."
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      notes = "Tested during covariate screening (Methods PK Evaluation); not retained in the final model."
    ),
    CRCL = list(
      description = "Creatinine clearance",
      units = "mL/min",
      type = "continuous",
      notes = "Tested during covariate screening (Methods PK Evaluation); not retained in the final model."
    ),
    SEXF = list(
      description = "Sex",
      units = "(binary)",
      type = "binary",
      notes = "Tested during covariate screening (Methods PK Evaluation); not retained in the final model."
    ),
    DIS_HEALTHY = list(
      description = "Healthy participant versus MDD patient indicator",
      units = "(binary)",
      type = "binary",
      notes = "Tested as categorical healthy/patient covariate during screening (Methods PK Evaluation); not retained in the final model."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 186L,
    n_studies = 3L,
    age_range = "18-63 years",
    weight_range = "37.2-99 kg",
    weight_mean = "61.4 +/- 10.8 kg",
    height_range = "150-190 cm",
    bmi_range = "15.7-32.1 kg/m^2",
    sex_female_pct = 51.0,
    race_ethnicity = c(Chinese = 100),
    disease_state = "Healthy Chinese adults (n = 79) and Chinese patients with major depressive disorder (n = 107)",
    dose_range = "10 mg single oral dose (Study 1); 10 or 20 mg single and 14-day once-daily oral doses (Study 2); 10 mg once-daily oral for 8 weeks (Study 3)",
    regions = "China",
    notes = "Baseline demographics for all enrolled Chinese vortioxetine participants (N = 204: 16 Study 1, 64 Study 2, 124 Study 3) are in Table 2; 186 participants contributed quantifiable plasma concentrations to the population PK analysis (16 Study 1, 63 Study 2, 107 Study 3; popPK dataset mean weight 61.4 +/- 10.8 kg, Discussion)."
  )

  ini({
    # Structural PK parameters estimated in the Chinese popPK analysis (Table 3, NONMEM 7 FOCE INTER)
    lka <- log(0.14)
    label("Absorption rate constant ka (1/h)") # Table 3, 'Absorption rate constant (ka)' = 0.14 [6.9% RSE]; table prints unit 'L/h' (typo for 1/h)
    lvc <- log(2000)
    label("Central volume of distribution V2/F (L)") # Table 3, 'Volume of distribution, central compartment (V2/F)' = 2.0 x 10^3 L [4.4% RSE]
    lcl <- log(31)
    label("Oral clearance CL/F (L/h)") # Table 3, 'Oral clearance (CL/F)' = 31 L/h [5% RSE]

    # Lag time fixed by the authors to the value from the cited pooled healthy-subject analysis (Areberg 2014 [22])
    ltlag <- fixed(log(0.781))
    label("Absorption lag time ALAG1 from Areberg 2014 (h)") # Results PK Evaluation: 'fixing lag time (ALAG) to the value of 0.781 found in the previous pooled phase I analysis [22]'

    # Intercompartmental clearance Q/F and peripheral volume V3/F are part of the 2-compartment
    # structure (Methods PK Evaluation, Fig. 1) but are not printed in Table 3, text, or supplement,
    # and Miao 2019 does not state whether they were fixed or estimated. Inherited from the cited
    # structural base Areberg 2014 Table 4 (modellib('Areberg_2014_vortioxetine')); reproduces
    # Miao 2019 mean individual elimination half-life (79.8 h).
    lq <- fixed(log(22.5))
    label("Intercompartmental clearance Q/F inherited from Areberg 2014 (L/h)") # Inherited from Areberg 2014 Table 4 (cited structural base [22]); unreported in Miao 2019
    lvp <- fixed(log(661))
    label("Peripheral volume of distribution V3/F inherited from Areberg 2014 (L)") # Inherited from Areberg 2014 Table 4 (cited structural base [22]); unreported in Miao 2019

    # Body weight on V2/F was the only significant covariate (Results PK Evaluation), but neither its
    # functional form, reference weight, nor estimate is printed in Miao 2019. Carried as a 0 placeholder.
    cov_wt_vc <- fixed(0)
    label("Linear effect of body weight on V2/F; unreported in source, placeholder (L/kg)") # Results PK Evaluation: 'Weight on central volume of distribution (V2/F) was the only significant covariate-parameter relationship', value unreported

    # Interindividual variability variances (Table 3, Chinese population column; no off-diagonals reported)
    etalka ~ 0.24 # Table 3, 'omega^2_ka' = 0.24 [22% RSE]
    etalvc ~ 0.11 # Table 3, 'omega^2_V2' = 0.11 [25% RSE]
    etalcl ~ 0.44 # Table 3, 'omega^2_CL' = 0.44 [13% RSE]

    # Residual error: Table 3 reports sigma^2 = 0.091 [19% RSE] alongside Areberg 2014 (0.065)
    # and Naik 2016 (0.28), both fitted as additive residual variance on ln-transformed concentrations.
    expSd <- sqrt(0.091)
    label("Residual SD on ln-transformed concentrations (unitless)") # Table 3, 'sigma^2' = 0.091 [19% RSE]; SD = sqrt(0.091)
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- (exp(lvc) + cov_wt_vc * (WT - 61.4)) * exp(etalvc)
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
