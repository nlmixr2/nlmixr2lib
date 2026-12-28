Cascino_2022_diazepam <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption for",
    "diazepam nasal spray (Valtoco) in healthy adults and in pediatric and",
    "adult patients with epilepsy aged 6-59 years (original model, N = 126).",
    "Apparent clearance and inter-compartmental clearance scale with",
    "(WT/70)^0.75 and both apparent volumes with WT/70 (fixed exponents).",
    "Diagonal IIV on CL/F, V2/F, V3/F, Q/F and ka. The retained",
    "healthy-volunteer effect on ka and the residual error are not reported",
    "and are fixed to 0."
  )
  reference <- paste(
    "Cascino GD, Tarquinio D, Wheless JW, Hogan RE, Sperling MR, Desai J,",
    "Vazquez B, Samara E, Misra SN, Carrazana E, Rabinowicz AL.",
    "Lack of clinically relevant differences in safety and pharmacokinetics",
    "after second-dose administration of intranasal diazepam within 4 h for",
    "acute treatment of seizure clusters: A population analysis.",
    "Epilepsia. 2022;63(7):1714-1723. doi:10.1111/epi.17249.",
    "Typical-value estimates printed in: Segal EB, Wheless JW, Zafar M,",
    "Shih EK, Ngo LY, Carrazana E, Rabinowicz AL. Epilepsia.",
    "2025;66(9):3231-3241. doi:10.1111/epi.18473, Supplementary Table S1",
    "('Original model, ages 6-59 (N=126)')."
  )
  vignette <- "Cascino_2022_diazepam"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  dosing <- "depot"

  compartmentData <- list(
    depot = list(analyte = "diazepam", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "diazepam", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "diazepam", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric power scaling referenced to 70 kg with fixed exponents",
        "printed in the Segal 2025 Table S1 equations: 0.75 on CL/F and Q/F,",
        "1 on V2/F and V3/F. Cascino 2022 Results: 'Weight was added to the",
        "pharmacokinetic model as an allometric covariate.' Cohort weights",
        "18.6-109 kg, median 79 kg (Cascino 2022 Table 3)."
      ),
      source_name = "WT"
    ),
    DIS_HEALTHY = list(
      description = "Healthy-participant indicator (1 = healthy adult volunteer, 0 = patient with epilepsy)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (patient with epilepsy, aged 6-59 years)",
      notes = paste(
        "Cascino 2022 Results: 'Population (volunteers or patients) was",
        "included as a covariate for determining ka.' Its estimate, form and",
        "reference population are not printed in Cascino 2022 or in the",
        "Segal 2025 Table S1 reprint of this model (which prints",
        "ka = THETA_ka with no covariate). The effect is encoded on log(ka)",
        "with its coefficient cov_dis_healthy_ka fixed to 0, so the column",
        "currently has no effect on predictions."
      ),
      source_name = "Population (volunteers or patients)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 126L,
    n_studies = 3L,
    n_observations = 4616L,
    age_range = "6-59 years",
    age_median = "33 years",
    weight_range = "18.6-109 kg",
    weight_median = "79 kg",
    sex_female_pct = 46.8,
    disease_state = paste(
      "Healthy adult volunteers (n = 78; two phase 1 crossover studies) and",
      "pediatric and adult patients with epilepsy (n = 48; one phase 1 study",
      "during ictal/peri-ictal and interictal periods)."
    ),
    dose_range = paste(
      "Single intranasal doses of 5, 10, 15 or 20 mg and a two-dose period",
      "(2 x 10 mg given 4 h apart) in healthy volunteers. Patients were",
      "dosed by age and weight: 0.3 mg/kg at ages 6-11 years and",
      "0.2 mg/kg at ages >= 12 years."
    ),
    regions = "United States",
    notes = paste(
      "Cascino 2022 Table 3: healthy volunteers 45 male / 33 female, median",
      "age 36 (18-55) years, weight 85 (52-109) kg, BMI 29.7 kg/m^2;",
      "patients 22 male / 26 female, median age 27.5 (6-59) years, weight",
      "67.6 (18.6-106) kg, BMI 24.4 kg/m^2. Fitted in NONMEM 7.3 with FOCEI;",
      "bootstrap N = 500 (PsN 3.5.3). The observation count (4616 post-dose",
      "concentrations) is from Segal 2025 Results 'Population PK modeling'."
    )
  )

  ini({
    # Final estimates of the original Cascino 2022 model (ages 6-59 years,
    # N = 126), printed in Segal 2025 Supplementary Table S1, left-hand column
    # 'NONMEM Point Estimates - Original model, ages 6-59 (N=126)'. Cascino
    # 2022 itself prints only the IIV, which match this column exactly. All
    # are apparent (/F) values for the intranasal route; reference weight 70 kg.
    lka <- log(0.572); label("First-order absorption rate constant (1/h)") # Segal 2025 Table S1 original model: ka = 0.572 1/h
    lcl <- log(2.25); label("Apparent clearance CL/F at WT = 70 kg (L/h)") # Segal 2025 Table S1 original model: CL/F = 2.25 L/h
    lvc <- log(49.2); label("Apparent central volume V2/F at WT = 70 kg (L)") # Segal 2025 Table S1 original model: V2/F = 49.2 L
    lvp <- log(173); label("Apparent peripheral volume V3/F at WT = 70 kg (L)") # Segal 2025 Table S1 original model: V3/F = 173 L
    lq <- log(26.5); label("Apparent inter-compartmental clearance Q/F at WT = 70 kg (L/h)") # Segal 2025 Table S1 original model: Q/F = 26.5 L/h

    # Allometric exponents printed in the Table S1 equations with no estimate
    # or uncertainty of their own: CL/F = THETA_CL*(WT/70)^0.75,
    # V2/F = THETA_V2*WT/70, V3/F = THETA_V3*WT/70, Q/F = THETA_Q*(WT/70)^0.75.
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of (WT/70) on CL/F (unitless)") # Segal 2025 Table S1 CL/F equation
    cov_wt_q <- fixed(0.75); label("Allometric exponent of (WT/70) on Q/F (unitless)") # Segal 2025 Table S1 Q/F equation
    cov_wt_vc <- fixed(1); label("Allometric exponent of (WT/70) on V2/F (unitless)") # Segal 2025 Table S1 V2/F equation
    cov_wt_vp <- fixed(1); label("Allometric exponent of (WT/70) on V3/F (unitless)") # Segal 2025 Table S1 V3/F equation

    # Cascino 2022 Results: 'Population (volunteers or patients) was included
    # as a covariate for determining ka.' No estimate is printed, and the
    # Table S1 ka equation has no covariate term; the effect is kept in the
    # structure with its coefficient fixed to 0.
    cov_dis_healthy_ka <- fixed(0); label("Healthy-volunteer effect on log(ka); unreported in source (unitless)") # unreported in source (Cascino 2022 Results names it, no value)

    # IIV reported as %CV (Cascino 2022 Results; identical in Segal 2025
    # Table S1 original model); converted to log-normal variance with
    # omega^2 = log(CV^2 + 1). No covariances reported, so diagonal.
    etalka ~ 0.12314 # Cascino 2022 Results IIV ka 36.2 %CV
    etalcl ~ 0.16103 # Cascino 2022 Results IIV CL 41.8 %CV
    etalvc ~ 0.18816 # Cascino 2022 Results IIV V2 45.5 %CV
    etalvp ~ 0.20036 # Cascino 2022 Results IIV V3 47.1 %CV
    etalq ~ 0.36342 # Cascino 2022 Results IIV Q 66.2 %CV

    # Residual error: neither Cascino 2022 nor Segal 2025 prints the
    # residual-error model or its magnitude. Both an additive and a
    # proportional term are carried, fixed to 0, so the model returns
    # noise-free predictions.
    addSd <- fixed(0); label("Additive residual SD; not reported by the source (ng/mL)") # not reported
    propSd <- fixed(0); label("Proportional residual SD; not reported by the source (fraction)") # not reported
  })
  model({
    wt70 <- WT / 70

    ka <- exp(lka + cov_dis_healthy_ka * DIS_HEALTHY + etalka)
    cl <- exp(lcl + etalcl) * wt70^cov_wt_cl
    vc <- exp(lvc + etalvc) * wt70^cov_wt_vc
    vp <- exp(lvp + etalvp) * wt70^cov_wt_vp
    q <- exp(lq + etalq) * wt70^cov_wt_q

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg and volume in L give mg/L; x 1000 for ng/mL.
    Cc <- central / vc * 1000

    Cc ~ add(addSd) + prop(propSd)
  })
}
