Nyangwa_2026_moxifloxacin <- function() {
  description <- paste(
    "Two-compartment population PK model for oral moxifloxacin 400 mg once",
    "daily in adults with rifampicin-resistant pulmonary tuberculosis on the",
    "BPaLM regimen (bedaquiline, pretomanid, linezolid, moxifloxacin) in the",
    "TB-PRACTECAL PKPD sub-study (Nyang'wa 2026). First-order absorption",
    "(ka fixed to 0.569 1/h) into a central compartment with first-order",
    "elimination (CL/F 14.2 L/h, V/F 167 L) and one peripheral compartment",
    "with Q/F and Vp/F fixed to literature values. A priori allometric",
    "body-size scaling with fixed exponents 0.75 on CL and Q and 1 on Vc and",
    "Vp; the paper names the size descriptor fat-free mass, but the",
    "authors' deposited data column is proportional to DuBois body surface",
    "area, so the model scales on BSA (reference 1.693 m^2). Correlated",
    "between-subject variability on CL and Vc; log-normal residual error."
  )
  reference <- paste(
    "Nyang'wa BT, Motta I, Moodliar R, Solodovnikova V, Rajaram S, Rasool M,",
    "Berry C, Moore DAJ, Davies G, Kloprogge F. Pharmacokinetics,",
    "bactericidal activity and toxicity of short oral regimens for",
    "rifampicin-resistant tuberculosis treatment. Nat Commun. 2026.",
    "doi:10.1038/s41467-026-74335-y."
  )
  vignette <- "Nyangwa_2026_practecal_pkpd"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "moxifloxacin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "moxifloxacin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "moxifloxacin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    BSA = list(
      description = "Body surface area (DuBois), computed from time-varying body weight and height",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying (the deposited dataset recomputes it at every visit",
        "from the visit body weight). Enters as a priori allometric scaling,",
        "(BSA / 1.692716)^0.75 on CL and Q and (BSA / 1.692716)^1 on Vc and",
        "Vp, all exponents fixed.",
        "",
        "WHY BSA AND NOT FAT-FREE MASS. The paper (Modelling methods; Table",
        "S1 footnote) says the allometric descriptor is fat-free mass, and",
        "the authors' fitted nlmixr2 model (Source Data file",
        "'moxifloxacin.final.model') scales on a data column named logFFM.",
        "In the dataset deposited with that fit, however, logFFM =",
        "log(FFM / 28.918353) where the column named FFM equals",
        "17.08399 * 0.007184 * WT^0.425 * HT^0.725 (WT = time-varying body",
        "weight in kg, HT = height in cm) on all 547 records to machine",
        "precision, i.e. a constant multiple of the DuBois body surface",
        "area. A genuine Janmahasatian fat-free mass is present in the same",
        "dataset as a separate column (FFM2) and was not used. Because the",
        "constant cancels in the ratio, the fitted covariate is exactly",
        "log(BSA / 1.692716), with BSA by DuBois and 1.692716 m^2 =",
        "28.918353 / 17.08399. This model reproduces what was fitted; the",
        "reference is the mean first-record value over the 37 moxifloxacin",
        "participants. See the vignette Assumptions and deviations.",
        "",
        "To simulate with the cohort's typical BSA, supply BSA = 1.692716."
      ),
      source_name = "logFFM"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 37L,
    n_studies = 1L,
    age_range = "Adolescents and adults aged 15 years or older; PK population (n = 94) median 36 years (IQR 31-43)",
    weight_range = "PK population (n = 94) median 56.8 kg (IQR 48.2-67.8)",
    bmi_range = "PK population (n = 94) median 19.75 kg/m^2 (IQR 17.6-22.2)",
    sex_female_pct = 36,
    disease_state = paste(
      "Rifampicin-resistant pulmonary tuberculosis; 41% of the 94-patient",
      "PK population were living with HIV. Patients with moderate or",
      "severe renal, hepatic, haematologic or cardiac disease were",
      "excluded from the trial."
    ),
    dose_range = paste(
      "Moxifloxacin 400 mg orally once daily for 24 weeks as part of BPaLM",
      "(with bedaquiline 400 mg daily for 2 weeks then 200 mg three times",
      "weekly, pretomanid 200 mg daily, and linezolid 600 mg daily for 16",
      "weeks then 300 mg daily for 8 weeks)."
    ),
    regions = "Belarus and South Africa",
    notes = paste(
      "PRACTECAL-PKPD sub-study (NCT04081077) of TB-PRACTECAL",
      "(NCT02589782). 298 moxifloxacin plasma samples from the 37 BPaLM",
      "participants (median 9, range 4-9 per patient), taken at 0, 2 and",
      "23 h post-dose at baseline, 0, 6.5 and 23 h at week 8, and as",
      "troughs at weeks 12, 16, 20 and 24. Demographics are reported only",
      "for the 94-patient PK population (Table 1; 34 female, 39 with HIV).",
      "Estimation with FOCEI in nlmixr2 under R 4.1.2."
    )
  )

  ini({
    # Every value is the final estimate stored in the authors' fitted
    # nlmixr2 object deposited as Source Data ('moxifloxacin.final.model'),
    # transcribed at full precision; the trailing comment gives the rounded
    # Table S1 value as the independent cross-check.

    # ka, Q and Vp were fixed to literature values (Zvada 2014) because of
    # the sparse sampling design (Modelling methods).
    lka <- fixed(-0.563874844855806)
    label("Absorption rate constant (1/h)") # deposited fit tka <- fix(); exp() = 0.569; Table S1 moxifloxacin ka 0.569 FIXED
    lcl <- 2.65097831540549
    label("Apparent clearance CL/F at BSA 1.692716 m^2 (L/h)") # deposited fit tcl; exp() = 14.17; Table S1 cl 14.2 (95% CI 12.2-16.4), RSE 2.84%
    lvc <- 5.12039335500903
    label("Apparent central volume Vc/F at BSA 1.692716 m^2 (L)") # deposited fit tvc; exp() = 167.4; Table S1 vc 167 (133-211), RSE 2.29%
    lq <- fixed(0.830812143200449)
    label("Apparent intercompartmental clearance Q/F at BSA 1.692716 m^2 (L/h)") # deposited fit tq <- fix(); exp() = 2.295; Table S1 q 2.3 FIXED
    lvp <- fixed(4.46517888731279)
    label("Apparent peripheral volume Vp/F at BSA 1.692716 m^2 (L)") # deposited fit tvp <- fix(); exp() = 86.94; Table S1 vp prints 87.4 FIXED (the fitted value is kept)

    # Allometric exponents; literal constants in the deposited model code.
    cov_bsa_cl <- fixed(0.75)
    label("Allometric exponent of body size on CL/F (unitless)") # deposited fit 'logFFM * 0.75' in cl; Table S1 footnote 'power fixed to 0.75'
    cov_bsa_q <- fixed(0.75)
    label("Allometric exponent of body size on Q/F (unitless)") # deposited fit 'logFFM * 0.75' in q
    cov_bsa_vc <- fixed(1)
    label("Allometric exponent of body size on Vc/F (unitless)") # deposited fit '+ logFFM' in vc; Table S1 footnote 'and 1'
    cov_bsa_vp <- fixed(1)
    label("Allometric exponent of body size on Vp/F (unitless)") # deposited fit '+ logFFM' in vp

    # Between-subject variability: log-scale variances with covariance.
    # sqrt(exp(0.0520268) - 1) = 23.1% and sqrt(exp(0.0121692) - 1) = 11.1%
    # reproduce the Table S1 BSV(CV%) column.
    etalcl + etalvc ~ c(
      0.0520268058419413,
      0.0229672333791124,
      0.0121692312005202
    ) # deposited fit omega eta.cl, cov(eta.cl, eta.vc), eta.vc; Table S1 BSV 23.1% (cl), 11.1% (vc)

    # Residual error: additive on the log scale (lognormal).
    expSd <- 0.644647255985619
    label("Log-normal residual error; log-scale SD (unitless)") # deposited fit logn.sd; Table S1 logn.err 0.645
  })

  model({
    # Body-size ratio. The deposited covariate logFFM equals log(BSA / 1.692716)
    # exactly (see covariateData$BSA$notes).
    bsa_ratio <- BSA / 1.692716

    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * bsa_ratio^cov_bsa_cl
    vc <- exp(lvc + etalvc) * bsa_ratio^cov_bsa_vc
    q <- exp(lq) * bsa_ratio^cov_bsa_q
    vp <- exp(lvp) * bsa_ratio^cov_bsa_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Oral doses enter depot; CL/F etc. are apparent, so no f() term.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg and volume in L give mg/L. The authors fitted ng/mL against
    # doses in ug; the log-normal residual is unit-free.
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
