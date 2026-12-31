Segal_2025_diazepam <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption for",
    "diazepam nasal spray (Valtoco) in healthy adults and in pediatric and",
    "adult patients with epilepsy aged 2-59 years (pooled re-estimation of",
    "the Cascino 2022 model with 2-5 year-olds added). Apparent clearance",
    "and inter-compartmental clearance scale with (WT/70)^0.75 and both",
    "apparent volumes with WT/70 (fixed exponents). Diagonal IIV on CL/F,",
    "V2/F, V3/F, Q/F and ka. The retained healthy-volunteer effect on ka and",
    "the residual error are not reported and are fixed to 0."
  )
  reference <- paste(
    "Segal EB, Wheless JW, Zafar M, Shih EK, Ngo LY, Carrazana E,",
    "Rabinowicz AL.",
    "Pharmacokinetics and 180-day safety of diazepam nasal spray in",
    "pediatric patients with epilepsy aged 2-5 years.",
    "Epilepsia. 2025;66(9):3231-3241. doi:10.1111/epi.18473.",
    "Structural model: Cascino GD, Tarquinio D, Wheless JW, et al.",
    "Epilepsia. 2022;63(7):1714-1723. doi:10.1111/epi.17249."
  )
  vignette <- "Segal_2025_diazepam"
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
        "printed in the Table S1 equations: 0.75 on CL/F and Q/F, 1 on V2/F",
        "and V3/F. Pooled cohort weights: 2-5 year-olds mean 17.5 kg (SD",
        "4.9; eligibility 6-33 kg; Segal 2025 Table 1); 6-59 year-olds",
        "18.6-109 kg (Cascino 2022 Table 3)."
      ),
      source_name = "WT"
    ),
    DIS_HEALTHY = list(
      description = "Healthy-participant indicator (1 = healthy adult volunteer, 0 = patient with epilepsy)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (patient with epilepsy, aged 2-59 years)",
      notes = paste(
        "Cascino 2022 Results retain 'Population (volunteers or patients)'",
        "as a covariate on ka, but neither Cascino 2022 nor Segal 2025",
        "prints its estimate, form or reference population, and the Segal",
        "2025 Table S1 equation prints ka = THETA_ka with no covariate. The",
        "effect is encoded on log(ka) with its coefficient cov_dis_healthy_ka",
        "fixed to 0, so the column currently has no effect on predictions.",
        "The validation evidence suggests the printed ka (0.571 1/h) is the",
        "healthy-volunteer value and patients absorb more slowly."
      ),
      source_name = "Population (volunteers or patients)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 161L,
    n_studies = 4L,
    n_observations = 4776L,
    age_range = "2-59 years",
    weight_range = "approximately 6-109 kg",
    sex_female_pct = 45.3,
    disease_state = paste(
      "Healthy adult volunteers (n = 78) and pediatric and adult patients",
      "with epilepsy (n = 48 aged 6-59 years from the Cascino 2022 phase 1",
      "data; n = 35 aged 2-5 years from Segal 2025, NCT05076838)."
    ),
    dose_range = paste(
      "Single and repeat intranasal doses of 5, 10, 15 or 20 mg. In the",
      "2-5 year cohort a single weight-banded dose of about 0.5 mg/kg:",
      "6-11 kg 5 mg, 12-22 kg 10 mg, 23-33 kg 15 mg (one 7.5-mg spray per",
      "nostril). Older children 0.3 mg/kg, ages >= 12 years 0.2 mg/kg."
    ),
    regions = "United States",
    notes = paste(
      "Pooled dataset: 160 post-dose observations from the 35 patients aged",
      "2-5 years (6 samples each over 0-6 h, three randomized sampling",
      "sequences) plus 4616 post-dose observations from 126 subjects aged",
      "6-59 years from three phase 1 studies (Segal 2025 Results 'Population",
      "PK modeling'). The 2-5 year cohort: 21 male / 14-15 female, mean age",
      "3.9 years (Segal 2025 Table 1). The 6-59 year cohort: 67 male / 59",
      "female (Cascino 2022 Table 3)."
    )
  )

  ini({
    # Final pooled-model estimates (ages 2-59 years, N = 161) from Segal 2025
    # Table S1, right-hand column 'Model including data from this study'.
    # All are apparent (/F) values for the intranasal route; bioavailability
    # is not separately identified. Reference weight 70 kg.
    lka <- log(0.571); label("First-order absorption rate constant (1/h)") # Table S1: ka = 0.571 1/h
    lcl <- log(2.26); label("Apparent clearance CL/F at WT = 70 kg (L/h)") # Table S1: CL/F = 2.26 L/h
    lvc <- log(48.9); label("Apparent central volume V2/F at WT = 70 kg (L)") # Table S1: V2/F = 48.9 L
    lvp <- log(176); label("Apparent peripheral volume V3/F at WT = 70 kg (L)") # Table S1: V3/F = 176 L
    lq <- log(26.2); label("Apparent inter-compartmental clearance Q/F at WT = 70 kg (L/h)") # Table S1: Q/F = 26.2 L/h

    # Allometric exponents printed in the Table S1 equations with no estimate
    # or uncertainty of their own: CL/F = THETA_CL*(WT/70)^0.75,
    # V2/F = THETA_V2*WT/70, V3/F = THETA_V3*WT/70, Q/F = THETA_Q*(WT/70)^0.75.
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of (WT/70) on CL/F (unitless)") # Table S1 CL/F equation
    cov_wt_q <- fixed(0.75); label("Allometric exponent of (WT/70) on Q/F (unitless)") # Table S1 Q/F equation
    cov_wt_vc <- fixed(1); label("Allometric exponent of (WT/70) on V2/F (unitless)") # Table S1 V2/F equation
    cov_wt_vp <- fixed(1); label("Allometric exponent of (WT/70) on V3/F (unitless)") # Table S1 V3/F equation

    # Cascino 2022 Results: 'Population (volunteers or patients) was included
    # as a covariate for determining ka.' No estimate is printed in either
    # paper, and the Table S1 ka equation has no covariate term; the effect is
    # kept in the structure with its coefficient fixed to 0.
    cov_dis_healthy_ka <- fixed(0); label("Healthy-volunteer effect on log(ka); unreported in source (unitless)") # unreported in source (Cascino 2022 Results names it, no value)

    # IIV reported as %CV (Table S1); converted to log-normal variance with
    # omega^2 = log(CV^2 + 1). No covariances reported, so diagonal.
    etalka ~ 0.16103 # Table S1 IIV ka 41.8 %CV
    etalcl ~ 0.15890 # Table S1 IIV CL/F 41.5 %CV
    etalvc ~ 0.16604 # Table S1 IIV V2/F 42.5 %CV
    etalvp ~ 0.19652 # Table S1 IIV V3/F 46.6 %CV
    etalq ~ 0.35516 # Table S1 IIV Q/F 65.3 %CV

    # Residual error: Segal 2025 states the residual variability estimates
    # were within 1-2% of the original analysis, but neither Segal 2025 nor
    # Cascino 2022 prints the residual-error model or its magnitude. Both an
    # additive and a proportional term are carried, fixed to 0, so the model
    # returns noise-free predictions.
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
