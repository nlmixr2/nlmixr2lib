Macintyre_2017_artefenomel <- function() {
  description <- paste(
    "Three-compartment population PK model of oral artefenomel (OZ439) with",
    "first-order absorption after a lag time in adults and children aged 6",
    "months to 60 years with uncomplicated Plasmodium falciparum or",
    "P. vivax malaria (Macintyre 2017; pooled phase IIa monotherapy studies",
    "MMV_OZ439_10_002 and MMV_OZ439_12_006 with the phase IIb",
    "artefenomel-piperaquine study MMV_OZ439_13_003; n = 530). All",
    "clearances and volumes scale allometrically on body weight (fixed",
    "exponents 0.75 and 1, reference 50 kg). Relative bioavailability rises",
    "with age (power exponent 0.19, reference 20 years) and is 51 percent",
    "lower in patients who vomited after dosing, with a larger between-subject",
    "variability in vomiters (86 versus 62 percent). The absorption rate",
    "constant decreases with the actual administered dose and the apparent",
    "clearance decreases with the adult-equivalent dose group (power",
    "exponents -0.34 and -0.37, reference 800 mg), the empirical description",
    "of the non-linear PK across 100-1200 mg. Fitted in Monolix 4.3.3."
  )
  reference <- paste(
    "Macintyre F, Adoke Y, Tiono AB, Duong TT, Mombo-Ngoma G, Bouyou-Akotet M,",
    "et al. A randomised, double-blind clinical phase II trial of the",
    "efficacy, safety, tolerability and pharmacokinetics of a single dose",
    "combination treatment with artefenomel and piperaquine in adults and",
    "children with uncomplicated Plasmodium falciparum malaria. BMC Med.",
    "2017;15:181. doi:10.1186/s12916-017-0940-3. PMID 28988541; PMCID",
    "PMC5632828. Parameter estimates from Additional file 3 (S3",
    "Pharmacokinetic analysis details), Table 2."
  )
  vignette <- "Macintyre_2017_artefenomel_piperaquine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling of CL/F, Q/F and Q2/F (exponent 0.75, fixed) and",
        "of V1/F, V2/F and V3/F (exponent 1, fixed), normalised to 50 kg",
        "(S3 Table 2 equations; S3 text 'The body weight was normalised to",
        "50 kg')."
      ),
      source_name = "BW"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on relative bioavailability, (AGE / 20)^0.19, applied",
        "to both the non-vomiter and the vomiter typical value (S3 Table 2",
        "rows F and Fvom). A 1-year-old has a bioavailability 43 percent",
        "lower than a 20-year-old (the paper rounds this to 40 percent)."
      ),
      source_name = "AGE"
    ),
    AE_EMESIS = list(
      description = "Vomiting after dosing (1 = vomiter, 0 = non-vomiter)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-vomiter)",
      notes = paste(
        "Per-subject flag for the single dose. Patients who vomited within 5",
        "minutes of the start of dosing were re-dosed once; patients who",
        "vomited later, or vomited again, are vomiters (median time of",
        "vomiting 0.47 h, range 0.08-2.45 h, in MMV_OZ439_13_003; 0.5 h,",
        "range 0.08-135 h, across the three pooled studies; S3 Table 1).",
        "121 of 530 patients (23 percent) were vomiters. Selects the vomiter",
        "typical bioavailability (0.51 times the non-vomiter value) and the",
        "vomiter between-subject variability of F (86 percent)."
      ),
      source_name = "Vomiters (S3 Table 1); Fvom (S3 Table 2)"
    ),
    DOSE_ARTEFENOMEL_MG = list(
      description = "Actual administered single oral artefenomel dose",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "ODOS in S3 Table 2: the dose actually given, 100-1200 mg in the",
        "monotherapy studies and 200-800 mg by weight band in",
        "MMV_OZ439_13_003 (800 mg at >= 35 kg; 600, 400, 300 and 200 mg at",
        "24-34.9, 15-23.9, 10-14.9 and 5-9.9 kg). Enters as",
        "(DOSE_ARTEFENOMEL_MG / 800)^-0.34 on ka. Populate with the same",
        "value as the dose record amt."
      ),
      source_name = "ODOS"
    ),
    DOSE_ARTEFENOMEL_ADEQ_MG = list(
      description = "Adult-equivalent artefenomel dose group",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "ODGP in S3 Table 2: the dose group a patient belongs to, expressed",
        "as the dose an adult would receive. Equal to the actual dose in the",
        "adult monotherapy studies (100-1200 mg) and 800 mg for every patient",
        "in MMV_OZ439_13_003, where children under 35 kg received",
        "weight-band-reduced doses intended to match the adult 800 mg",
        "exposure. Enters as (DOSE_ARTEFENOMEL_ADEQ_MG / 800)^-0.37 on CL/F."
      ),
      source_name = "ODGP"
    )
  )

  # Separate typical values and between-subject variances for the
  # vomiter and non-vomiter bioavailability are the paper's own
  # parameterisation (S3 Table 2 rows F and Fvom).
  paper_specific_parameters <- c("etalfdepot_vomit")

  compartmentData <- list(
    depot = list(analyte = "artefenomel", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "artefenomel", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "artefenomel", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "artefenomel", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 530L,
    n_studies = 3L,
    age_range = "0.5-60 years",
    age_median = "4 years",
    weight_range = "5.6-85 kg",
    weight_median = "17.5 kg",
    sex_female_pct = 34.3,
    disease_state = paste(
      "Uncomplicated malaria: P. falciparum 489, P. vivax 40, mixed 1",
      "(S3 Table 1)"
    ),
    dose_range = paste(
      "Single oral artefenomel 100-1200 mg (monotherapy, powder in bottle",
      "with milk) or 800 mg adult-equivalent (200-800 mg by weight band, TPGS",
      "suspension, fasted) with piperaquine phosphate 640, 960 or 1440 mg"
    ),
    regions = paste(
      "Africa 345 (six countries in MMV_OZ439_13_003), Asia 185 (Vietnam in",
      "MMV_OZ439_13_003; Asian sites of the two monotherapy studies not named",
      "in the paper)"
    ),
    notes = paste(
      "S3 Table 1: MMV_OZ439_10_002 (n = 81, phase IIa, adults, Asia),",
      "MMV_OZ439_12_006 (n = 22, phase IIa, adults, Asia) and",
      "MMV_OZ439_13_003 (n = 427, phase IIb, 281 African children <= 5",
      "years, 64 African patients > 5 years, 82 Asian patients > 5 years).",
      "4913 concentration records, 18 percent below the 1 ng/mL limit of",
      "quantification and handled as left-censored. Vomiters 121 (23",
      "percent)."
    )
  )

  ini({
    # Typical values at WT = 50 kg, AGE = 20 years and 800 mg
    # (S3 Table 2; equations decoded from the table's embedded equation
    # objects, RSE % in parentheses in the source).
    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability in non-vomiters at AGE = 20 years (fraction)") # S3 Table 2 row F: '1 * (AGE/20)^0.19(12)' (reference, no RSE)
    cov_ae_emesis_fdepot <- 0.51
    label("Relative oral bioavailability of vomiters as a fraction of non-vomiters (fraction)") # S3 Table 2 row Fvom: '0.51 (9) * (AGE/20)^0.19(12)'
    cov_age_fdepot <- 0.19
    label("Power exponent of age (reference 20 years) on relative bioavailability (unitless)") # S3 Table 2 rows F and Fvom: exponent 0.19 (RSE 12%)
    ltlag <- log(0.41)
    label("Absorption lag time (h)") # S3 Table 2 row tlag: 0.41 h (RSE 1%)
    lka <- log(0.17)
    label("Absorption rate constant at an administered dose of 800 mg (1/h)") # S3 Table 2 row ka: '0.17 (2) * (ODOS/800)^-0.34(8)'
    cov_dose_ka <- -0.34
    label("Power exponent of the administered dose (reference 800 mg) on ka (unitless)") # S3 Table 2 row ka: exponent -0.34 (RSE 8%)
    lcl <- log(49.2)
    label("Apparent clearance CL/F at WT = 50 kg and an adult-equivalent dose of 800 mg (L/h)") # S3 Table 2 row Cl/F: '49.2 (2) * (BW/50)^0.75 * (ODGP/800)^-0.37(11)'
    cov_doseadeq_cl <- -0.37
    label("Power exponent of the adult-equivalent dose group (reference 800 mg) on CL/F (unitless)") # S3 Table 2 row Cl/F: exponent -0.37 (RSE 11%)
    lvc <- log(135)
    label("Apparent central volume V1/F at WT = 50 kg (L)") # S3 Table 2 row V1/F: '135 (5) * (BW/50)^1'
    lq <- log(9.7)
    label("Apparent intercompartmental clearance Q/F to the first peripheral compartment at WT = 50 kg (L/h)") # S3 Table 2 row Q/F: '9.7 (4) * (BW/50)^0.75'
    lvp <- log(269)
    label("Apparent first peripheral volume V2/F at WT = 50 kg (L)") # S3 Table 2 row V2/F: '269 (5) * (BW/50)^1'
    lq2 <- log(7.0)
    label("Apparent intercompartmental clearance Q2/F to the second peripheral compartment at WT = 50 kg (L/h)") # S3 Table 2 row Q2: '7.0 (3) * (BW/50)^0.75'
    lvp2 <- log(1130)
    label("Apparent second peripheral volume V3/F at WT = 50 kg (L)") # S3 Table 2 row V3: '1130 (4) * (BW/50)^1'
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL/F, Q/F and Q2/F (unitless)") # S3 Table 2 equations; S3 text 'theoretical exponents (0.75 for clearances and 1 for volumes)'
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on V1/F, V2/F and V3/F (unitless)") # S3 Table 2 equations; S3 text 'theoretical exponents (0.75 for clearances and 1 for volumes)'

    # Between-subject variability. Monolix reports omega, the SD of the
    # log-normal random effect; S3 Table 2 prints 100 * omega as 'BSV (%)',
    # so each variance is (BSV / 100)^2.
    etalfdepot ~ 0.3844 # S3 Table 2 row F: BSV 62% (RSE 4%), non-vomiters; 0.62^2
    etalfdepot_vomit ~ 0.7396 # S3 Table 2 row Fvom: BSV 86% (RSE 8%), vomiters; 0.86^2
    etaltlag ~ 0.0196 # S3 Table 2 row tlag: BSV 14% (RSE 8%); 0.14^2
    etalka ~ 0.0484 # S3 Table 2 row ka: BSV 22% (RSE 8%); 0.22^2
    etalcl ~ 0.1089 # S3 Table 2 row Cl/F: BSV 33% (RSE 5%); 0.33^2
    etalvc ~ 0.5329 # S3 Table 2 row V1/F: BSV 73% (RSE 6%); 0.73^2
    etalq ~ 0.1296 # S3 Table 2 row Q/F: BSV 36% (RSE 8%); 0.36^2
    etalvp2 ~ 0.2601 # S3 Table 2 row V3: BSV 51% (RSE 2%); 0.51^2

    propSd <- 0.26
    label("Proportional residual error (fraction)") # S3 Table 2 row residual: proportional 0.26 (RSE 2%)
  })

  model({
    # Bioavailability: separate typical value and random effect for
    # vomiters and non-vomiters (S3 Table 2 rows F and Fvom), both scaled
    # by the same power of age.
    eta_f <- etalfdepot * (1 - AE_EMESIS) + etalfdepot_vomit * AE_EMESIS
    fdepot <- exp(lfdepot + eta_f) * cov_ae_emesis_fdepot^AE_EMESIS *
      (AGE / 20)^cov_age_fdepot

    tlag <- exp(ltlag + etaltlag)
    ka <- exp(lka + etalka) * (DOSE_ARTEFENOMEL_MG / 800)^cov_dose_ka
    cl <- exp(lcl + etalcl) * (WT / 50)^cov_wt_cl *
      (DOSE_ARTEFENOMEL_ADEQ_MG / 800)^cov_doseadeq_cl
    vc <- exp(lvc + etalvc) * (WT / 50)^cov_wt_vc
    q <- exp(lq + etalq) * (WT / 50)^cov_wt_cl
    vp <- exp(lvp) * (WT / 50)^cov_wt_vc
    q2 <- exp(lq2) * (WT / 50)^cov_wt_cl
    vp2 <- exp(lvp2 + etalvp2) * (WT / 50)^cov_wt_vc

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    f(depot) <- fdepot
    alag(depot) <- tlag

    # Dose in mg and volume in L give mg/L; x 1000 gives ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
