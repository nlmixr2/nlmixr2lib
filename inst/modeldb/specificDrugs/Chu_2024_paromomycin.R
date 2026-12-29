Chu_2024_paromomycin <- function() {
  description <- paste(
    "Three-compartment population PK model with saturable megalin-mediated",
    "renal tubular reabsorption for intramuscular paromomycin in 40 Eastern",
    "African children and adults with post-kala-azar dermal leishmaniasis",
    "(PKDL, n = 14) or visceral leishmaniasis (VL, n = 26) (Chu 2024),",
    "receiving paromomycin sulphate 20 mg/kg/day IM (15 mg/kg/day",
    "paromomycin base) for 14 days combined with oral miltefosine. Glomerular",
    "filtration clearance is driven by BSA-denormalized serum-creatinine eGFR",
    "(CKD-EPI 2021 for >=18 y; bedside Schwartz for <18 y) scaled by",
    "disease-specific adjustment factors (1 fixed in PKDL; 1.44 in VL) and",
    "unbound fraction fu = 0.67 (fixed), then split into irreversible renal",
    "excretion (1 - freab) and saturable tubular uptake into renal_cortex",
    "(freab = 0.30, capacity Bmax = 85 mg in PKDL and 0.55-fold lower in VL,",
    "first-order release kout = 0.009 1/h back to central). Vc/F, Vp/F, and",
    "Q/F are allometrically scaled on body weight (reference 25 kg; exponents",
    "1 and 0.75 fixed). Includes log-normal BSV on Vc/F (11% CV), two-occasion",
    "BOV on adjusted eGFR (40% CV), and proportional residual error (17% CV).",
    "The companion miltefosine model from the same paper is Chu_2024_miltefosine."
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
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "paromomycin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "paromomycin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "paromomycin", units = "mg", specimen = "plasma", verified = TRUE),
    renal_cortex = list(analyte = "paromomycin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric power scaling on Q/F (exponent fixed 0.75) and on Vc/F and",
        "Vp/F (exponent fixed 1), normalized to a standardized body weight of",
        "25 kg (Table 4 footnote b). Also screened on Bmax and not retained."
      ),
      source_name = "WT"
    ),
    CRCL = list(
      description = "BSA-normalized serum-creatinine estimated glomerular filtration rate (eGFRSCr)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TIME-VARYING (measured at baseline and on day 14). Calculated from the",
        "race-neutral CKD-EPI (2021) formula for age >= 18 years and the bedside",
        "Schwartz formula for age < 18 years (Methods Eq. 2; Table 3 footnote c;",
        "Table 4 footnote c). Denormalized inside model() by BSA / 1.73 to",
        "absolute eGFR (mL/min) and converted to L/h (* 0.06)."
      ),
      source_name = "eGFRSCr"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used in Eq. 2 (eGFRadjusted = eGFRSCr * (BSA / 1.73) * theta_PKDL *",
        "theta_VL) to convert BSA-normalized eGFRSCr (mL/min/1.73 m^2) into",
        "individual absolute eGFR (mL/min). Table 2 reports median (IQR) BSA",
        "of 0.87 (0.74-0.95) m^2 in children <=10 y, 1.22 (1.12-1.37) m^2 in",
        "adolescents 10-18 y, and 1.79 (1.67-1.92) m^2 in PKDL adults (1.58",
        "m^2 in VL adults)."
      ),
      source_name = "BSA"
    ),
    DIS_VISCERAL_LEISHMANIASIS = list(
      description = "Visceral leishmaniasis disease-state indicator (1 = VL, 0 = PKDL reference)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (PKDL)",
      notes = paste(
        "Time-fixed per subject. 0 = post-kala-azar dermal leishmaniasis (PKDL,",
        "reference); 1 = visceral leishmaniasis (VL). Drives two disease-specific",
        "effects in Table 4: (1) 1.44-fold adjustment factor relating creatinine-",
        "based eGFR to renal clearance in VL vs 1 (fixed) in PKDL (Eq. 2), and",
        "(2) 0.55-fold lower maximal tubular reabsorption capacity Bmax in VL",
        "vs PKDL (85 mg in PKDL, 46.75 mg in VL)."
      ),
      source_name = "VL"
    ),
    OCC = list(
      description = "Sampling occasion index for between-occasion variability on adjusted eGFR (1 = Day 1, 2 = Day 14)",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "TIME-VARYING integer occasion index (1 = Day 1 intensive sampling",
        "occasion; 2 = Day 14 intensive sampling occasion; 0 disables BOV).",
        "Carries the 40% CV between-occasion variability in adjusted eGFR",
        "(Table 4). Both occasions share the same variance per NONMEM $OMEGA",
        "BLOCK(1) SAME."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as a covariate on tubular Bmax and not retained (Methods; Results).",
      source_name = "age"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened as a covariate on tubular Bmax and not retained (Methods; Results).",
      source_name = "sex"
    ),
    WAZ = list(
      description = "Weight-for-age WHO z-score (children <= 10 years)",
      units = "(Z-score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Nutritional z-score screened as a covariate on tubular Bmax and not retained (Methods; Results; Table 2 footnote b).",
      source_name = "z-score"
    ),
    BMIZ = list(
      description = "BMI-for-age WHO z-score (children and adolescents 10-18 years)",
      units = "(Z-score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Nutritional z-score screened as a covariate on tubular Bmax and not retained (Methods; Results; Table 2 footnote c).",
      source_name = "z-score"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as a covariate on tubular Bmax and not retained (Methods; Results). Median 38.8 g/L in PKDL vs 27.4 g/L in VL (Table 3).",
      source_name = "albumin"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 40L,
    n_studies = 2L,
    age_range = "Full pooled cohort (n = 373): children <=10 y (83 PKDL, median 8.0 y; 130 VL, median 8.0 y), 10-18 y (22 PKDL, median 12.0 y; 61 VL, median 13.0 y), >18 y (4 PKDL, median 25.5 y; 73 VL, median 23.0 y); 96% PKDL and 72% VL aged <=18 y",
    weight_range = "Full pooled cohort medians by age stratum: 21.0 / 35.0 / 63.5 kg (PKDL) and 20.5 / 35.0 / 51.0 kg (VL); standardized model reference 25 kg",
    sex_female_pct = 24.4,
    race_ethnicity = "Eastern African (Kenya, Uganda, Sudan, Ethiopia; intensive PM cohort from Sudan and Kenya; no further breakdown reported)",
    disease_state = paste(
      "Post-kala-azar dermal leishmaniasis (PKDL, n = 14 in intensive PM PK",
      "subset of 109 total) and visceral leishmaniasis (VL, n = 26 in intensive",
      "PM PK subset of 264 total) caused by Leishmania donovani. HIV-positive",
      "and severely malnourished patients were excluded."
    ),
    renal_function = paste(
      "Table 3 full cohort median (IQR): serum creatinine baseline 0.4",
      "(0.2-0.5) mg/dL in PKDL vs 0.8 (0.6-1.0) mg/dL in VL; day 14 0.6",
      "(0.5-0.8) mg/dL in PKDL vs 0.8 (0.6-1.1) mg/dL in VL. Absolute eGFR",
      "baseline 78.5 (55.2-108) mL/min in PKDL vs 56.6 (33.1-98.3) mL/min in",
      "VL; day 14 50.3 (34.2-65.9) mL/min in PKDL vs 50.2 (30.8-90.2) mL/min in VL."
    ),
    dose_range = paste(
      "Paromomycin sulphate 20 mg/kg/day IM (equivalent to 15 mg/kg/day",
      "paromomycin base; dataset amounts are in mg paromomycin base, matching",
      "the shared NCT03129646 VL dataset in Verrest_2023_paromomycin) once",
      "daily for 14 days, combined with oral miltefosine (allometric dosing)."
    ),
    regions = "Eastern Africa (Sudan: Doka, Umelkher, Tabarakallah; Kenya: Kacheliba; Uganda: Amudat; Ethiopia: Gondar, Abdurafi)",
    co_medication = "Oral miltefosine (allometric dosing) for 14, 28, or 42 days.",
    samples = paste(
      "328 paromomycin plasma concentrations from 14 PKDL and 26 VL intensive-",
      "cohort patients (Table 1; Supplement S1), sampled on Day 1 (1, 2, 4, 24 h",
      "or 1, 2, 8, 24 h) and Day 14 (pre-dose plus 1, 4, 24 h or 2, 8, 24 h).",
      "Assayed by UPLC-MS/MS (LLOQ 5 ng/mL)."
    ),
    notes = paste(
      "NONMEM 7.5 (FOCE-I); precision via SIR (95% CI). Demographics from",
      "Tables 1-3 of Chu 2024 (sex_female_pct = 91/373 = 24.4% across the",
      "pooled cohort: 36.7% in PKDL, 19.3% in VL). Companion miltefosine model",
      "from the same paper: Chu_2024_miltefosine."
    )
  )

  ini({
    # Structural PK parameters -- Chu 2024 Table 4 and Methods Eqs. 2-5
    lka <- log(2.5)
    label("First-order intramuscular absorption rate constant ka (1/h)") # Table 4 'Rate of absorption (ka)': 2.5 1/h (95% CI 2.05-3.33)
    lvc <- log(6.92)
    label("Apparent central volume of distribution Vc/F at 25 kg (L)") # Table 4 'Volume of central compartment (Vc/F)': 6.92 L (95% CI 6.55-7.3), ref 25 kg (footnote b)
    lq <- log(0.12)
    label("Apparent intercompartmental clearance Q/F at 25 kg (L/h)") # Table 4 'Intercompartmental clearance (Q/F)': 0.12 L/h (95% CI 0.10-0.15), ref 25 kg (footnote b)
    lvp <- log(20.2)
    label("Apparent peripheral volume of distribution Vp/F at 25 kg (L)") # Table 4 'Volume of peripheral compartment (Vp/F)': 20.2 L (95% CI 7.6-38.7), ref 25 kg (footnote b)

    # Renal filtration and saturable megalin-mediated tubular reabsorption
    fu <- fixed(0.67)
    label("Fraction of paromomycin unbound to plasma proteins (fraction)") # Methods p. e1376 (below Eq. 3): 'fu was fixed to 0.67 based on protein binding of paromomycin in literature [11]'
    freab <- 0.3
    label("Fraction of filtered paromomycin undergoing saturable renal tubular reabsorption (fraction)") # Table 4 'Fraction tubular reabsorption (FR)': 0.3 (95% CI 0.2-0.39); Eqs. 3-4
    lkout <- log(0.009)
    label("First-order rate constant for paromomycin release from renal tubules to central compartment (1/h)") # Table 4 'Rate constant for drug release from renal tubules (kout)': 0.009 (95% CI 0.005-0.015); printed unit 'L/h' is a typo for 1/h per Eq. 5
    lbmax <- log(85)
    label("Maximal paromomycin accumulation capacity in renal tubules Bmax in PKDL (mg)") # Table 4 'Maximal drug accumulation in renal tubules (Bmax)': 85 mg (95% CI 50-134)

    # Allometric exponents (Table 4 footnote b)
    cov_wt_q <- fixed(0.75)
    label("Allometric body weight exponent on Q/F (unitless)") # Table 4 footnote b: power exponent of 0.75 for clearance, ref 25 kg
    cov_wt_vc_vp <- fixed(1)
    label("Allometric body weight exponent shared by Vc/F and Vp/F (unitless)") # Table 4 footnote b: power exponent of 1 for volume of distribution, ref 25 kg

    # Disease-specific eGFR adjustment and tubular capacity scaling (Table 4, Eq. 2)
    cov_crcl_cl <- fixed(1)
    label("Adjustment factor relating creatinine-based eGFR to renal clearance in PKDL (unitless)") # Table 4 'Factor adjusting creatinine-based eGFR to renal clearance, In PKDL': 1 (fixed); Eq. 2 theta_PKDL
    cov_dis_visceral_leishmaniasis_cl <- 1.44
    label("Adjustment factor relating creatinine-based eGFR to renal clearance in VL relative to PKDL (unitless)") # Table 4 'Factor adjusting creatinine-based eGFR to renal clearance, In VL': 1.44 (95% CI 1.23-1.71); Eq. 2 theta_VL
    cov_dis_visceral_leishmaniasis_bmax <- 0.55
    label("Fold difference in tubular reabsorption capacity Bmax in VL relative to PKDL (unitless)") # Table 4 'Fold difference in Bmax (VL relative to PKDL)': 0.55 (95% CI 0.41-0.74)

    # Inter-individual variability and between-occasion variability (Table 4)
    # Exponential variance model (Methods): omega^2 = log(1 + CV^2)
    etalvc ~ 0.012027
    # Table 4 'Between-subject variability in Vc/F': 11% CV (95% CI 6-15) -> log(1 + 0.11^2) = 0.012027
    etaiov_cov_crcl_cl_1 ~ 0.148420
    # Table 4 'Between occasion variability in adjusted eGFR': 40% CV (95% CI 35-49) -> log(1 + 0.40^2) = 0.148420 (occasion 1, Day 1)
    etaiov_cov_crcl_cl_2 ~ fixed(0.148420)
    # Table 4 'Between occasion variability in adjusted eGFR': 40% CV; shared variance on occasion 2 (Day 14)

    # Residual unexplained variability (Table 4)
    propSd <- 0.17
    label("Proportional residual error on plasma paromomycin concentration (fraction)") # Table 4 'Residual proportional error': 17% CV (95% CI 15-19)
  })

  model({
    # 1. Occasion-level variability and adjusted absolute eGFR (L/h) -- Eq. 2
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_egfr <- oc1 * etaiov_cov_crcl_cl_1 + oc2 * etaiov_cov_crcl_cl_2
    egfr_adj <- CRCL * (BSA / 1.73) * 0.06 * cov_crcl_cl *
      (cov_dis_visceral_leishmaniasis_cl^DIS_VISCERAL_LEISHMANIASIS) *
      exp(iov_egfr)

    # 2. Individual PK and tubular reabsorption parameters -- Table 4
    ka <- exp(lka)
    vc <- exp(lvc + etalvc) * (WT / 25)^cov_wt_vc_vp
    q <- exp(lq) * (WT / 25)^cov_wt_q
    vp <- exp(lvp) * (WT / 25)^cov_wt_vc_vp
    kout <- exp(lkout)
    bmax <- exp(lbmax) * (cov_dis_visceral_leishmaniasis_bmax^DIS_VISCERAL_LEISHMANIASIS)

    # 3. Renal clearance split and intercompartmental micro-constants -- Eqs. 3-4, Fig. 1
    clr <- (fu * egfr_adj) * (1 - freab)
    cl_reab <- (fu * egfr_adj) * freab * (1 - renal_cortex / bmax)
    k12 <- q / vc
    k21 <- q / vp

    # 4. ODE system -- Fig. 1 and Eq. 5
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (clr + cl_reab) / vc * central -
      k12 * central + k21 * peripheral1 + kout * renal_cortex
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(renal_cortex) <- (cl_reab / vc) * central - kout * renal_cortex

    # 5. Observation and residual error (mg / L = mg/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
