Macintyre_2017_piperaquine <- function() {
  description <- paste(
    "Three-compartment population PK model of oral piperaquine with a",
    "three-transit-compartment absorption chain in adults and children aged",
    "6 months to 60 years with uncomplicated Plasmodium falciparum malaria",
    "given a single dose of artefenomel 800 mg plus piperaquine phosphate",
    "640, 960 or 1440 mg (adult-equivalent doses; Macintyre 2017, phase IIb",
    "study MMV_OZ439_13_003, n = 426). Clearances and volumes scale on body",
    "weight with estimated allometric exponents (0.71 for clearances, 0.64",
    "for volumes, reference 70 kg). Relative bioavailability is fixed to 1",
    "in non-vomiters and is 0.68 in patients who vomited after dosing, with",
    "one between-subject variability shared by both groups. Developed from",
    "the Tarning 2014 piperaquine model and fitted in NONMEM 7.3."
  )
  reference <- paste(
    "Macintyre F, Adoke Y, Tiono AB, Duong TT, Mombo-Ngoma G, Bouyou-Akotet M,",
    "et al. A randomised, double-blind clinical phase II trial of the",
    "efficacy, safety, tolerability and pharmacokinetics of a single dose",
    "combination treatment with artefenomel and piperaquine in adults and",
    "children with uncomplicated Plasmodium falciparum malaria. BMC Med.",
    "2017;15:181. doi:10.1186/s12916-017-0940-3. PMID 28988541; PMCID",
    "PMC5632828. Parameter estimates from Additional file 3 (S3",
    "Pharmacokinetic analysis details), Table 4."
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
        "Allometric scaling with estimated exponents: 0.71 on CL/F, Q/F and",
        "Q2/F, 0.64 on V1/F, V2/F and V3/F, normalised to 70 kg (S3 Table 4",
        "equations)."
      ),
      source_name = "BW"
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
        "vomiting 0.47 h, range 0.08-2.45 h; 114 of 426 patients, 27",
        "percent; S3 Table 3). Multiplies relative bioavailability by 0.68",
        "(S3 Table 4 row Fvom); the between-subject variability of F is",
        "common to both groups."
      ),
      source_name = "Vomiters (S3 Table 3); Fvom (S3 Table 4)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "piperaquine", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "piperaquine", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "piperaquine", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "piperaquine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "piperaquine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "piperaquine", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "piperaquine", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 426L,
    n_studies = 1L,
    age_range = "0.5-60 years",
    age_median = "3 years",
    weight_range = "5.6-85 kg",
    weight_median = "14.5 kg",
    sex_female_pct = 39.2,
    disease_state = "Uncomplicated Plasmodium falciparum malaria",
    dose_range = paste(
      "Single oral dose of artefenomel 800 mg plus piperaquine phosphate 640,",
      "960 or 1440 mg at >= 35 kg; weight-band-reduced doses below 35 kg",
      "(piperaquine phosphate 160-1120 mg; TPGS suspension, fasted)"
    ),
    regions = "Africa 344 (six countries), Asia 82 (Vietnam)",
    notes = paste(
      "S3 Table 3: MMV_OZ439_13_003, 280 African children <= 5 years, 64",
      "African patients > 5 years and 82 Asian patients > 5 years. 3302",
      "concentration records; samples below the 1 ng/mL limit of",
      "quantification (5 percent) were removed. Vomiters 114 (27 percent)."
    )
  )

  ini({
    # Typical values at WT = 70 kg (S3 Table 4; equations decoded from the
    # table's embedded equation objects, RSE % in parentheses in the source).
    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability in non-vomiters (fraction)") # S3 Table 4 row F: 1 (fixed; S3 text 'F was fixed to 1 for non-vomiters')
    cov_ae_emesis_fdepot <- 0.68
    label("Relative oral bioavailability of vomiters as a fraction of non-vomiters (fraction)") # S3 Table 4 row Fvom: 0.68 (RSE 11%)
    lmtt <- log(1.76)
    label("Mean transit time of the absorption chain with three transit compartments (h)") # S3 Table 4 row MTT: 1.76 h (RSE 0.001%); footnote c 'Ktr=4/MTT; ka=Ktr'
    lcl <- log(151)
    label("Apparent clearance CL/F at WT = 70 kg (L/h)") # S3 Table 4 row Cl/F: '151 (5) * (BW/70)^0.71(11)'
    lvc <- log(9626)
    label("Apparent central volume V1/F at WT = 70 kg (L)") # S3 Table 4 row V1/F: '9626 (11) * (BW/70)^0.64(14)'
    lq <- log(332)
    label("Apparent intercompartmental clearance Q/F to the first peripheral compartment at WT = 70 kg (L/h)") # S3 Table 4 row Q/F: '332 (6) * (BW/70)^0.71(11)'
    lvp <- log(15770)
    label("Apparent first peripheral volume V2/F at WT = 70 kg (L)") # S3 Table 4 row V2/F: '15770 (11) * (BW/70)^0.64(14)'
    lq2 <- log(172)
    label("Apparent intercompartmental clearance Q2/F to the second peripheral compartment at WT = 70 kg (L/h)") # S3 Table 4 row Q2: '172 (6) * (BW/70)^0.71(11)'
    lvp2 <- log(51300)
    label("Apparent second peripheral volume V3/F at WT = 70 kg (L)") # S3 Table 4 row V3: '51300 (11) * (BW/70)^0.64(14)'
    cov_wt_cl <- 0.71
    label("Allometric exponent of body weight on CL/F, Q/F and Q2/F (unitless)") # S3 Table 4 rows Cl/F, Q/F, Q2: exponent 0.71 (RSE 11%)
    cov_wt_vc <- 0.64
    label("Allometric exponent of body weight on V1/F, V2/F and V3/F (unitless)") # S3 Table 4 rows V1/F, V2/F, V3: exponent 0.64 (RSE 14%)

    # Between-subject variability, NONMEM; S3 Table 4 'BSV (%)' read as the
    # coefficient of variation of a log-normal parameter, so
    # omega^2 = log(1 + (BSV / 100)^2).
    etalfdepot ~ 0.4367 # S3 Table 4 row F: BSV 74% (RSE 8%), common to non-vomiters and vomiters; log(1 + 0.74^2)
    etalmtt ~ 0.3497 # S3 Table 4 row MTT: BSV 65% (RSE 2%); log(1 + 0.65^2)
    etalcl ~ 0.0755 # S3 Table 4 row Cl/F: BSV 28% (RSE 29%); log(1 + 0.28^2)
    etalvc ~ 0.3497 # S3 Table 4 row V1/F: BSV 64% (RSE 16%); log(1 + 0.64^2)

    # Additive residual error on log-transformed concentrations, which is
    # proportional error on the linear scale.
    propSd <- 0.45
    label("Proportional residual error; SD of the additive error on log concentrations (fraction)") # S3 Table 4 row residual: 'Additional (log domain)' 0.45 (RSE 0.1%)
  })

  model({
    mtt <- exp(lmtt + etalmtt)
    # Three transit compartments plus the absorption step give four equal
    # transitions: ktr = 4 / MTT and ka = ktr (S3 Table 4 footnote c).
    ktr <- 4 / mtt

    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq) * (WT / 70)^cov_wt_cl
    vp <- exp(lvp) * (WT / 70)^cov_wt_vc
    q2 <- exp(lq2) * (WT / 70)^cov_wt_cl
    vp2 <- exp(lvp2) * (WT / 70)^cov_wt_vc

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(central) <- ktr * transit3 - kel * central - k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    f(depot) <- exp(lfdepot + etalfdepot) * cov_ae_emesis_fdepot^AE_EMESIS

    # Dose in mg of piperaquine phosphate and volume in L give mg/L;
    # x 1000 gives ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
