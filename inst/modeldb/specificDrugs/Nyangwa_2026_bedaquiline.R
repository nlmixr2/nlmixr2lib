Nyangwa_2026_bedaquiline <- function() {
  description <- paste(
    "Three-compartment population PK model for oral bedaquiline in adults",
    "with rifampicin-resistant pulmonary tuberculosis on the BPaL, BPaLC or",
    "BPaLM regimens in the TB-PRACTECAL PKPD sub-study (Nyang'wa 2026).",
    "Absorption through a two-compartment transit chain with mean",
    "absorption time and the fraction of it spent in the delay fixed to",
    "literature values (MAT 3.96 h, FR 0.47); first-order elimination",
    "(CL/F 1.93 L/h, Vc/F 103 L) and two peripheral compartments (Vp/F",
    "6510 L with Q/F 7.49 L/h; Vp2/F 98.9 L with Q2/F 7.02 L/h). A priori",
    "body-mass-index scaling with fixed exponents 0.75 on clearances and 1",
    "on volumes around a BMI of 19.72 kg/m^2. Full 4 x 4 block of",
    "between-subject variability on CL, Vc, Vp and Q; combined proportional",
    "and additive residual error."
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
      analyte = "bedaquiline",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "bedaquiline",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "bedaquiline",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "bedaquiline",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "bedaquiline",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "bedaquiline",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    BMI = list(
      description = "Baseline body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed baseline value. Enters as a priori power scaling,",
        "(BMI / 19.72)^0.75 on CL, Q and Q2 and (BMI / 19.72)^1 on Vc, Vp",
        "and Vp2, all exponents fixed (covbmiPow1-6 in the deposited fit).",
        "The authors' fitted nlmixr2 model (Source Data file",
        "'bedaquiline.final.model') scales on a data column logBMI; in the",
        "dataset deposited with the fit, logBMI = round(log(BMI / 19.72), 2)",
        "for all 94 participants (19.72 kg/m^2 is the only reference in",
        "19.60-19.85 that reproduces every rounded value, and is the median",
        "baseline BMI of the 94 participants in that dataset; Table 1 prints",
        "19.75). The model uses the unrounded log ratio. The paper's",
        "Modelling methods state that both fat-free mass and BMI were",
        "embedded a priori; the fitted bedaquiline model uses BMI."
      ),
      source_name = "logBMI"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 94L,
    n_studies = 1L,
    age_range = "Adolescents and adults aged 15 years or older; median 36 years (IQR 31-43)",
    weight_range = "Median 56.8 kg (IQR 48.2-67.8)",
    bmi_range = "Median 19.75 kg/m^2 (IQR 17.6-22.2)",
    sex_female_pct = 36,
    disease_state = paste(
      "Rifampicin-resistant pulmonary tuberculosis; 39 of 94 (41%) living",
      "with HIV; 37 (40%) with lung cavitation. Patients with moderate or",
      "severe renal, hepatic, haematologic or cardiac disease were",
      "excluded from the trial."
    ),
    dose_range = paste(
      "Bedaquiline 400 mg orally once daily for 2 weeks, then 200 mg three",
      "times weekly for 22 weeks, with pretomanid 200 mg daily and",
      "linezolid 600 mg daily for 16 weeks then 300 mg daily for 8 weeks,",
      "alone (BPaL), with clofazimine 100 mg daily (BPaLC) or with",
      "moxifloxacin 400 mg daily (BPaLM)."
    ),
    regions = "Belarus and South Africa",
    notes = paste(
      "PRACTECAL-PKPD sub-study (NCT04081077) of TB-PRACTECAL",
      "(NCT02589782); Table 1 Pharmacokinetics column. 952 bedaquiline",
      "plasma samples (median 11, range 3-12 per patient) at 0, 2 and 23 h",
      "post-dose at baseline, 0, 6.5 and 23 h at week 8, troughs at weeks",
      "12, 16, 20 and 24, and follow-up samples at weeks 32 and 72.",
      "Estimation with FOCEI in nlmixr2 under R 4.1.2."
    )
  )

  ini({
    # Every estimated value is the final estimate stored in the authors'
    # fitted nlmixr2 object deposited as Source Data
    # ('bedaquiline.final.model'), at full precision; the trailing comment
    # gives the rounded Table S1 value as the independent cross-check.
    lcl <- 0.657664940678068
    label("Apparent clearance CL/F at BMI 19.72 kg/m^2 (L/h)") # deposited fit lcl; exp() = 1.930; Table S1 bedaquiline cl 1.93 (95% CI 1.58-2.36)
    lvc <- 4.630628258975882
    label("Apparent central volume Vc/F at BMI 19.72 kg/m^2 (L)") # deposited fit lvc; exp() = 102.6; Table S1 vc 103 (73.6-143)
    lvp <- 8.780733669909695
    label("Apparent first peripheral volume Vp/F at BMI 19.72 kg/m^2 (L)") # deposited fit lvp; exp() = 6508; Table S1 vp 6.51e+03 (5.45e+03-7.77e+03)
    lq <- 2.013996742043326
    label("Apparent intercompartmental clearance Q/F to the first peripheral compartment at BMI 19.72 kg/m^2 (L/h)") # deposited fit lq; exp() = 7.493; Table S1 q 7.49 (5.58-10.1)
    lvp2 <- 4.594511905666822
    label("Apparent second peripheral volume Vp2/F at BMI 19.72 kg/m^2 (L)") # deposited fit lvp2; exp() = 98.94; Table S1 vp2 98.9 (49.3-199)
    lq2 <- 1.9492100851225
    label("Apparent intercompartmental clearance Q2/F to the second peripheral compartment at BMI 19.72 kg/m^2 (L/h)") # deposited fit lq2; exp() = 7.023; Table S1 q2 7.02 (4.26-11.6)

    # Transit absorption fixed to literature values (Svensson 2016;
    # Modelling methods: 'for bedaquiline only ka was fixed'). The deposited
    # code sets TVMAT <- 0.66 (a fraction of 6 h) and TVFR <- 0.47 as
    # constants and derives MAT = 6 * 0.66 = 3.96 h.
    lmat <- fixed(log(6 * 0.66))
    label("Mean absorption time MAT (h)") # deposited fit 'TVMAT <- 0.66', 'MAT = 6 * expit(logit(TVMAT))'; Table S1 MAT 0.66 FIXED
    f_mat_transit <- fixed(0.47)
    label("Fraction of MAT spent in the transit delay (fraction)") # deposited fit 'TVFR <- 0.47'; Table S1 FR 0.47 FIXED

    # BMI exponents, fixed (covbmiPow1-6 <- fix() in the deposited fit).
    cov_bmi_cl <- fixed(0.75)
    label("Exponent of BMI on CL/F (unitless)") # deposited fit covbmiPow1; Table S1 footnote 'power fixed to 0.75'
    cov_bmi_vc <- fixed(1)
    label("Exponent of BMI on Vc/F (unitless)") # deposited fit covbmiPow2; Table S1 footnote 'and 1'
    cov_bmi_vp <- fixed(1)
    label("Exponent of BMI on Vp/F (unitless)") # deposited fit covbmiPow3
    cov_bmi_q <- fixed(0.75)
    label("Exponent of BMI on Q/F (unitless)") # deposited fit covbmiPow4
    cov_bmi_vp2 <- fixed(1)
    label("Exponent of BMI on Vp2/F (unitless)") # deposited fit covbmiPow5
    cov_bmi_q2 <- fixed(0.75)
    label("Exponent of BMI on Q2/F (unitless)") # deposited fit covbmiPow6

    # Between-subject variability: full block, log-scale variances and
    # covariances. sqrt(exp(omega^2) - 1) gives 43.1%, 131.8%, 37.1% and
    # 66.1%, the Table S1 BSV(CV%) column.
    etalcl + etalvc + etalvp + etalq ~ c(
      0.1705889290322375,
      0.1191337811579156, 1.0070337986739573,
      0.0769135145575074, 0.0996341348606989, 0.1287490838266628,
      0.0929882830527574, 0.2255781707728859, 0.0757361546968746, 0.3625465003793391
    ) # deposited fit omega (eta.cl, eta.vc, eta.vp, eta.q); Table S1 BSV 43.1%, 132%, 37.1%, 66.1%

    # Residual error. The authors fitted ng/mL concentrations against doses
    # in ug; the additive SD 59.512 ng/mL is carried here as mg/L.
    propSd <- 0.320675239538749
    label("Proportional residual error (fraction)") # deposited fit prop.err; Table S1 prop.err 0.321
    addSd <- 0.059512096246098785
    label("Additive residual error (mg/L)") # deposited fit add.err 59.5121 ng/mL / 1000; Table S1 add.err 59.5
  })

  model({
    bmi_ratio <- BMI / 19.72

    cl <- exp(lcl + etalcl) * bmi_ratio^cov_bmi_cl
    vc <- exp(lvc + etalvc) * bmi_ratio^cov_bmi_vc
    vp <- exp(lvp + etalvp) * bmi_ratio^cov_bmi_vp
    q <- exp(lq + etalq) * bmi_ratio^cov_bmi_q
    vp2 <- exp(lvp2) * bmi_ratio^cov_bmi_vp2
    q2 <- exp(lq2) * bmi_ratio^cov_bmi_q2

    # Transit absorption as coded by the authors: the absorption half-life
    # is (1 - FR) * MAT / 3.3, and the two-compartment delay chain
    # (depot -> transit1 -> transit2) runs at 2 / (FR * MAT).
    mat <- exp(lmat)
    mtt <- mat * f_mat_transit
    ka <- log(2) / (mat * (1 - f_mat_transit) / 3.3)
    ktr <- 2 / mtt

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ka * transit2
    d/dt(central) <- ka * transit2 - kel * central -
      k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # Dose in mg and volume in L give mg/L.
    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
