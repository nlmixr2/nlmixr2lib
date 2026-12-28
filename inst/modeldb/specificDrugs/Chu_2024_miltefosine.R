Chu_2024_miltefosine <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order oral absorption for",
    "miltefosine in 373 Eastern African children and adults with post-kala-azar",
    "dermal leishmaniasis (PKDL, n = 109) or visceral leishmaniasis (VL,",
    "n = 264) (Chu 2024), treated with allometric oral miltefosine for 14, 28,",
    "or 42 days combined with intramuscular paromomycin or intravenous",
    "liposomal amphotericin B (LAmB). CL/F, V2/F, and V3/F are allometrically",
    "scaled on fat-free mass (reference 25 kg; exponents 0.75 and 1 fixed);",
    "Q/F is unscaled. Absorption rate ka is disease-specific (5.43 1/day in",
    "PKDL; 0.99 1/day in VL). Relative oral bioavailability F (fixed to 1",
    "after week 1) incorporates three effects: a 69% first-week reduction in",
    "VL (0% fixed in PKDL; 71% CV IIV), an 8.6% first-week reduction with",
    "LAmB coadministration, and a continuous power decrease with cumulative",
    "miltefosine dose (CumDose^-0.13 in mg/kg). Includes log-normal BSV on",
    "CL/F (20% CV), shared-ETA variance-scaled BSV on V2/F (0.45 x CL/F",
    "variance, 13.3% CV), and proportional residual error (31% CV). The",
    "companion paromomycin model from the same paper is Chu_2024_paromomycin."
  )
  reference <- paste(
    "Chu WY, Verrest L, Younis BM, Musa AM, Mbui J, Mohammed R, Olobo J,",
    "Ritmeijer K, Monnerat S, Wasunna M, Roseboom IC, Solomos A,",
    "Huitema ADR, Alves F, Dorlo TPC. Disease-Specific Differences in",
    "Pharmacokinetics of Paromomycin and Miltefosine Between Post-Kala-Azar",
    "Dermal Leishmaniasis and Visceral Leishmaniasis Patients in Eastern",
    "Africa. J Infect Dis. 2024;230(6):e1375-e1384.",
    "doi:10.1093/infdis/jiae413. PMID: 39166299. PMCID: PMC11646621.",
    "ClinicalTrials.gov NCT03399955 (PKDL) and NCT03129646 (VL).",
    sep = " "
  )
  vignette <- "Chu_2024_paromomycin_miltefosine"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  paper_specific_parameters <- c("lfred_mult")

  compartmentData <- list(
    depot = list(analyte = "miltefosine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "miltefosine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "miltefosine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric power scaling on CL/F (exponent fixed 0.75) and on V2/F",
        "and V3/F (exponent fixed 1), normalized to a standardized fat-free",
        "mass of 25 kg (Table 5 footnote a; Supplement S2). Q/F is NOT scaled.",
        "Table 2 reports median (IQR) FFM of 17.4 / 28.3 / 53.4 kg in PKDL",
        "and 17.1 / 29.0 / 44.9 kg in VL across the <=10, 10-18, and >18 y strata."
      ),
      source_name = "FFM"
    ),
    DIS_VISCERAL_LEISHMANIASIS = list(
      description = "Visceral leishmaniasis disease-state indicator (1 = VL, 0 = PKDL reference)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (PKDL)",
      notes = paste(
        "Time-fixed per subject. 0 = post-kala-azar dermal leishmaniasis (PKDL,",
        "reference); 1 = visceral leishmaniasis (VL). Drives two disease-specific",
        "effects in Table 5: (1) oral absorption rate ka is 5.43 1/day in PKDL",
        "vs 0.99 1/day in VL, and (2) first-week relative bioavailability",
        "reduction COVF,W1 is 0% (fixed) in PKDL vs 69% (with 71% CV BSV) in VL."
      ),
      source_name = "VL"
    ),
    CONMED_AMPHOTERICINB = list(
      description = "Concomitant liposomal amphotericin B (LAmB) coadministration indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant LAmB)",
      notes = paste(
        "Time-fixed per subject in the trial arms (1 = LAmB 5 mg/kg/day IV on",
        "days 1, 3, 5, and 7 plus 28-day oral miltefosine; 0 = paromomycin plus",
        "miltefosine). Reduces miltefosine relative bioavailability by 8.6%",
        "during the first week of treatment (treatment day <= 7, i.e. t < 7",
        "on a 0-based time axis; Table 5 and Supplement S4 Eq. 3)."
      ),
      source_name = "LAmB"
    ),
    DOSE_MF_CUM_MGKG = list(
      description = "Cumulative administered miltefosine dose per kg body weight",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TIME-VARYING running cumulative miltefosine dose in mg/kg up to and",
        "including the current dose. Enters relative bioavailability continuously",
        "from treatment start via COVF,CD = DOSE_MF_CUM_MGKG^(-0.13) with no",
        "threshold or normalizing value (Supplement S4 Eq. 4; Table 5). Must be",
        "strictly positive on every dose record (guard returns 1 if <= 0 on a",
        "pre-dose observation row)."
      ),
      source_name = "Cumulative dose (mg/kg)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on all miltefosine PK parameters and not retained (Supplement S2).",
      source_name = "age"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened on all miltefosine PK parameters and not retained (Supplement S2).",
      source_name = "sex"
    ),
    WAZ = list(
      description = "Weight-for-age WHO z-score (children <= 10 years)",
      units = "(Z-score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Nutritional z-score screened on all miltefosine PK parameters and not retained (Supplement S2; Table 2 footnote b).",
      source_name = "z-score"
    ),
    BMIZ = list(
      description = "BMI-for-age WHO z-score (children and adolescents 10-18 years)",
      units = "(Z-score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Nutritional z-score screened on all miltefosine PK parameters and not retained (Supplement S2; Table 2 footnote c).",
      source_name = "z-score"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on all miltefosine PK parameters and not retained (Supplement S2). Median 38.8 g/L in PKDL vs 27.4 g/L in VL (Table 3).",
      source_name = "albumin"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 373L,
    n_studies = 2L,
    age_range = "Children <=10 y (83 PKDL, median 8.0 y; 130 VL, median 8.0 y), 10-18 y (22 PKDL, median 12.0 y; 61 VL, median 13.0 y), >18 y (4 PKDL, median 25.5 y; 73 VL, median 23.0 y); 96% PKDL and 72% VL aged <=18 y",
    weight_range = "Medians by age stratum: 21.0 / 35.0 / 63.5 kg (PKDL) and 20.5 / 35.0 / 51.0 kg (VL); standardized FFM reference 25 kg",
    sex_female_pct = 24.4,
    race_ethnicity = "Eastern African (Kenya, Uganda, Sudan, Ethiopia; no further breakdown reported)",
    disease_state = paste(
      "Post-kala-azar dermal leishmaniasis (PKDL, n = 109) and visceral",
      "leishmaniasis (VL, n = 264) caused by Leishmania donovani. HIV-positive",
      "and severely malnourished patients were excluded."
    ),
    dose_range = paste(
      "Oral miltefosine allometric dosing (based on weight, height, and sex)",
      "for patients <30 kg; 100 mg/day for 30-44 kg and 150 mg/day for >=45 kg",
      "(~2.5 mg/kg/day, max 150 mg/day). Duration: 28 d (LAmB/MF, n = 54) or",
      "42 d (PM/MF, n = 55) in PKDL; 14 d (n = 97) or 28 d (n = 167) in VL."
    ),
    regions = "Eastern Africa (Sudan: Doka, Umelkher, Tabarakallah; Kenya: Kacheliba; Uganda: Amudat; Ethiopia: Gondar, Abdurafi)",
    co_medication = paste(
      "Liposomal amphotericin B (5 mg/kg/day IV on days 1, 3, 5, and 7; n = 54",
      "PKDL patients) or intramuscular paromomycin (20 mg/kg/day sulphate for",
      "14 days; n = 55 PKDL and 264 VL patients)."
    ),
    samples = paste(
      "1516 miltefosine plasma concentrations across 109 PKDL and 264 VL",
      "patients (Table 1; Supplement S1). Assayed by LC-MS/MS (LLOQ 4 ng/mL)."
    ),
    notes = paste(
      "NONMEM 7.5 (FOCE-I); precision via SIR (95% CI). Demographics from",
      "Tables 1-3 of Chu 2024 (sex_female_pct = 91/373 = 24.4%: 36.7% in PKDL,",
      "19.3% in VL). Efficacy target: in vitro L. donovani intracellular",
      "amastigote EC90 = 10.6 mg/L. Companion paromomycin model from the same",
      "paper: Chu_2024_paromomycin."
    )
  )

  ini({
    # Structural PK parameters -- Chu 2024 Table 5
    # Note: Table 5 prints ka units as 'L/day', a typo for 1/day (Results p. e1379 states 5.43 day^-1 and 0.99 day^-1).
    lka <- log(5.43)
    label("First-order oral absorption rate constant ka in PKDL (1/day)") # Table 5 'Absorption rate in PKDL (ka PKDL)': 5.43 1/day (95% CI 4.54-6.26)
    cov_dis_visceral_leishmaniasis_ka <- log(0.99 / 5.43)
    label("Log ratio of absorption rate constant ka in VL relative to PKDL (unitless)") # Table 5 'Absorption rate in VL (ka VL)': 0.99 1/day (95% CI 0.84-1.17) vs PKDL 5.43 1/day
    lcl <- log(1.53)
    label("Apparent clearance CL/F at FFM = 25 kg (L/day)") # Table 5 'Clearance (CL/F)': 1.53 L/day (95% CI 1.4-1.66), ref FFM 25 kg (footnote a)
    lvc <- log(13.8)
    label("Apparent central volume of distribution V2/F at FFM = 25 kg (L)") # Table 5 'Volume of central compartment (V2/F)': 13.8 L (95% CI 12.66-14.89), ref FFM 25 kg (footnote a)
    lq <- log(0.039)
    label("Apparent intercompartmental clearance Q/F (L/day)") # Table 5 'Intercompartmental clearance (Q/F)': 0.039 L/day (95% CI 0.032-0.049); unscaled on FFM
    lvp <- log(2.01)
    label("Apparent peripheral volume of distribution V3/F at FFM = 25 kg (L)") # Table 5 'Volume of peripheral compartment (V3/F)': 2.01 L (95% CI 1.69-2.54), ref FFM 25 kg (footnote a)

    # Relative bioavailability and nonlinear / covariate modifiers -- Table 5, Supplement S4 Eqs. 3-4
    lfdepot <- fixed(log(1))
    label("Reference relative oral bioavailability F after week 1 (fraction)") # Table 5 'F after a week of treatment': 100% (fixed)
    lfred_mult <- log(1 - 0.69)
    label("Log relative bioavailability multiplier during week 1 in VL (unitless)") # Table 5 'Relative decrease in F during the first week of treatment (COVF,W1), VL patients': 69% (95% CI 62-76) -> multiplier 1 - 0.69 = 0.31; PKDL fixed at 0%
    cov_conmed_amphotericinb_fdepot <- -0.086
    label("Fractional change in week-1 relative bioavailability with LAmB coadministration (fraction)") # Table 5 'Coadministration of LAmB (COVF,LAmB)': 8.6% decrease (95% CI 2-15) -> (1 - 0.086) in week 1 per Supplement S4 Eq. 3
    cov_dose_mf_cum_mgkg_fdepot <- -0.13
    label("Power exponent of cumulative miltefosine dose on relative bioavailability (unitless)") # Table 5 'Exponent of power relationship between cumulative MF dose and F (COVF,CD)': -0.13 (95% CI -0.16 to -0.11); Supplement S4 Eq. 4

    # Allometric exponents on fat-free mass (Table 5 footnote a; Supplement S2)
    cov_ffm_cl <- fixed(0.75)
    label("Allometric fat-free mass exponent on CL/F (unitless)") # Table 5 footnote a: power exponent 0.75 for clearance, ref FFM 25 kg
    cov_ffm_vc_vp <- fixed(1)
    label("Allometric fat-free mass exponent shared by V2/F and V3/F (unitless)") # Table 5 footnote a: power exponent 1 for volume of distribution, ref FFM 25 kg

    # Inter-individual variability (Table 5; exponential variance model: omega^2 = log(1 + CV^2))
    # Table 5 footnote b: V2/F shares etalcl with variance scaling factor 0.45 -> sqrt(0.45) * etalcl in model() (13.3% CV vs Table 5 printed 13% CV)
    etalcl ~ 0.039221
    # Table 5 'Between-subject variability (IIV) CL/F': 20% CV (95% CI 17-22) -> log(1 + 0.20^2) = 0.039221
    etalfred_mult ~ 0.408195
    # Table 5 'Between-subject variability (IIV) COVF,W1 in VL patients': 71% CV (95% CI 61-83) -> log(1 + 0.71^2) = 0.408195

    # Residual unexplained variability (Table 5)
    propSd <- 0.31
    label("Proportional residual error on plasma miltefosine concentration (fraction)") # Table 5 'Residual proportional error': 31% CV (95% CI 30-33)
  })

  model({
    # 1. Individual PK parameters (allometric scaling on FFM, ref 25 kg; Q/F unscaled)
    ka <- exp(lka + cov_dis_visceral_leishmaniasis_ka * DIS_VISCERAL_LEISHMANIASIS)
    cl <- exp(lcl + etalcl) * (FFM / 25)^cov_ffm_cl
    # Table 5 footnote b: V2/F shares etalcl with 0.45 variance scaling (13.3% CV vs printed 13% CV)
    vc <- exp(lvc + sqrt(0.45) * etalcl) * (FFM / 25)^cov_ffm_vc_vp
    q <- exp(lq)
    vp <- exp(lvp) * (FFM / 25)^cov_ffm_vc_vp

    # 2. Relative oral bioavailability modifiers -- Supplement S4 Eqs. 3-4
    # On a 0-based time axis (Day 1 starts at t = 0), treatment days 1-7 correspond to t < 7
    week1 <- (t < 7)
    vl_w1 <- week1 * DIS_VISCERAL_LEISHMANIASIS
    covf_w1 <- exp(lfred_mult + etalfred_mult) * vl_w1 + 1 * (1 - vl_w1)
    covf_lamb <- (1 + cov_conmed_amphotericinb_fdepot * CONMED_AMPHOTERICINB) * week1 + 1 * (1 - week1)
    covf_cd <- ifelse(DOSE_MF_CUM_MGKG > 0, DOSE_MF_CUM_MGKG^cov_dose_mf_cum_mgkg_fdepot, 1)

    # 3. Micro-constants and 2-compartment oral ODE system
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 4. Bioavailability
    f(depot) <- exp(lfdepot) * covf_w1 * covf_cd * covf_lamb

    # 5. Observation and residual error (mg / L = mg/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
