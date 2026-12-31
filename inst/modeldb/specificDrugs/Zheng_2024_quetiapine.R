Zheng_2024_quetiapine <- function() {
  description <- paste(
    "One-compartment population PK model with first-order oral absorption for",
    "quetiapine in patients with bipolar affective disorder (Zheng 2024), built",
    "from retrospective routine therapeutic drug monitoring (TDM) data.",
    "Apparent oral clearance (CL/F) and apparent volume of distribution (V/F)",
    "are allometrically scaled by body weight (reference 70 kg, fixed exponents",
    "0.75 and 1); the absorption rate constant ka is fixed to a literature value",
    "(1.46 1/h). Exponential between-subject variability is retained on CL/F",
    "only, with combined proportional and additive residual error."
  )
  reference <- paste(
    "Zheng ZQ, Jin YW, Yin D, Chen X, He SM, Liu CX, Zhang C, Wang DD.",
    "Model-informed precision dosing of quetiapine in bipolar affective disorder",
    "patients: initial dose recommendation.",
    "Front Psychiatry. 2024;15:1497119.",
    "doi:10.3389/fpsyt.2024.1497119. PMID: 39698209. PMCID: PMC11652601.",
    "Final model Equations (6) and (7); parameter estimates Table 3.",
    "Fixed absorption rate constant quoted from reference 23:",
    "Zhou D, Bui KH, Li J, Al-Huniti N. Population pharmacokinetic modeling of",
    "quetiapine after administration of seroquel and seroquel XR formulations to",
    "Western and Chinese patients with schizophrenia, schizoaffective disorder,",
    "or bipolar disorder. J Clin Pharmacol. 2015;55(11):1248-1255.",
    "doi:10.1002/jcph.544.",
    sep = " "
  )
  vignette <- "Zheng_2024_quetiapine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling with a 70 kg reference weight, fixed exponent 0.75",
        "on CL/F and 1 on V/F citing Anderson & Holford (2008) (Methods 2.2",
        "Equation 3; Results 3.1 Equations 6-7). Table 1 cohort: mean 73.75 +/-",
        "13.85 kg, median 72.00 kg (range 43.00-119.00 kg). Treated as a",
        "time-fixed baseline covariate from retrospective medical records."
      ),
      source_name = "weight"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened by stepwise covariate modeling (Methods 2.2, p < 0.05 forward / p < 0.01 backward) but not retained; Table 1: mean 39.05 +/- 12.79 years, median 36.66 (range 17.05-69.47) years."
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened but not retained; Table 1 reports 'Gender (men/women)' as 66 men and 33 women (33.3% female)."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Screened but not retained; Table 1: mean 41.80 +/- 3.49 g/L, median 41.65 (range 33.60-50.40) g/L."
    ),
    ALT = list(
      description = "Alanine transaminase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened but not retained; Table 1: mean 29.01 +/- 31.81 IU/L, median 19.00 (range 7.00-308.00) IU/L."
    ),
    AST = list(
      description = "Aspartate transaminase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened but not retained; Table 1: mean 23.89 +/- 18.66 IU/L, median 19.00 (range 11.00-212.00) IU/L."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Screened but not retained; Table 1: mean 68.11 +/- 17.88 umol/L, median 68.00 (range 32.00-150.00) umol/L."
    ),
    BUN = list(
      description = "Serum urea",
      units = "mmol/L",
      type = "continuous",
      notes = "Screened but not retained; Table 1 row 'Urea (mmol/L)': mean 4.50 +/- 1.76 mmol/L, median 4.20 (range 1.99-12.49) mmol/L."
    ),
    TPRO = list(
      description = "Total protein",
      units = "g/L",
      type = "continuous",
      notes = "Screened but not retained; Table 1: mean 69.12 +/- 5.60 g/L, median 69.10 (range 56.80-84.90) g/L."
    ),
    TCHOL = list(
      description = "Total cholesterol",
      units = "mmol/L",
      type = "continuous",
      notes = "Screened but not retained; Table 1: mean 4.62 +/- 1.01 mmol/L, median 4.59 (range 2.45-7.53) mmol/L."
    ),
    TRIG = list(
      description = "Triglyceride",
      units = "mmol/L",
      type = "continuous",
      notes = "Screened but not retained; Table 1: mean 2.28 +/- 1.12 mmol/L, median 2.14 (range 0.70-5.74) mmol/L."
    ),
    DBIL = list(
      description = "Direct bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened but not retained; Table 1: mean 2.74 +/- 1.45 umol/L, median 2.45 (range 0.50-10.30) umol/L."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened but not retained; Table 1: mean 8.51 +/- 4.08 umol/L, median 7.70 (range 3.20-34.80) umol/L."
    ),
    HCT = list(
      description = "Hematocrit",
      units = "%",
      type = "continuous",
      notes = "Screened but not retained; Table 1: mean 41.73 +/- 4.29%, median 41.70 (range 31.00-54.00)%."
    ),
    HGB = list(
      description = "Hemoglobin",
      units = "g/L",
      type = "continuous",
      notes = "Screened but not retained; Table 1: mean 137.12 +/- 15.73 g/L, median 138.00 (range 101.00-185.00) g/L."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "quetiapine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "quetiapine", units = "mg", specimen = "plasma", verified = FALSE)
  )

  population <- list(
    species = "human",
    n_subjects = 99L,
    n_studies = 1L,
    age_range = "17.05-69.47 years",
    age_median = "36.66 years (mean +/- SD 39.05 +/- 12.79)",
    weight_range = "43.00-119.00 kg",
    weight_median = "72.00 kg (mean +/- SD 73.75 +/- 13.85)",
    sex_female_pct = 33.3,
    disease_state = "Bipolar affective disorder (BAD) patients receiving oral quetiapine with routine TDM",
    dose_range = "Real-world clinical TDM dosing (actual administered doses not tabulated; Monte Carlo simulations evaluated 1-28 mg/kg/day)",
    regions = "China (single centre: Xuzhou Oriental Hospital affiliated with Xuzhou Medical University, Jiangsu)",
    notes = paste(
      "Retrospective routine TDM cohort collected between July 2020 and August",
      "2023 (Methods 2.1; 66 men and 33 women; Table 1). Total number of TDM",
      "observations and sampling times relative to dose are not tabulated",
      "(Figure 1 and Figure 2 show sparse TDM observations spanning up to ~20,000 h",
      "of follow-up, with concentrations mostly 20-700 ng/mL; biological matrix",
      "is not explicitly named in Methods 2.1, though Discussion cites 83% plasma",
      "protein binding and references 22-23 use plasma quetiapine). Stepwise",
      "covariate modeling in NONMEM (forward dOFV > 3.84, p < 0.05; backward",
      "dOFV > 6.63, p < 0.01) screened Table 1 demographic/laboratory indices",
      "-- including globulin (mean 27.31 +/- 3.99 g/L, median 27.50, range",
      "18.90-41.30 g/L), mean corpuscular hemoglobin (mean 30.52 +/- 1.58 pg,",
      "median 30.50, range 25.90-34.30 pg), and mean corpuscular hemoglobin",
      "concentration (mean 328.24 +/- 9.32 g/L, median 329.00, range",
      "302.00-356.00 g/L), which have no registered covariate-column canonicals",
      "-- and 23 Table 2 co-medications (alprazolam n=6, amlodipine besylate n=5,",
      "aripiprazole n=32, aspirin enteric-coated n=7, atorvastatin calcium n=8,",
      "clonazepam n=4, clozapine n=3, docusate sodium n=3, irbesartan and",
      "hydrochlorothiazide n=3, lithium carbonate sustained-release n=7, lithium",
      "carbonate n=5, lorazepam n=4, metformin hydrochloride n=7, metoprolol",
      "tartrate n=55, nifedipine sustained-release n=61, omeprazole",
      "enteric-coated n=13, propranolol hydrochloride n=2, risperidone n=4,",
      "silymarin n=17, sodium valproate sustained-release n=3, sodium valproate",
      "n=3, trihexyphenidyl hydrochloride n=4, zopiclone n=3). None of the",
      "screened laboratory variables or co-medications were retained in the final",
      "model; only allometric body weight remained. Qualified via GOF plots",
      "(Figure 1), individual fits (Figure 2), VPC (Figure 1G), and bootstrap",
      "(Table 3, 5th-95th percentile 90% CI)."
    )
  )

  ini({
    # Structural parameters -- Table 3 and Results 3.1 Equations (6)-(7).
    # Reference subject: 70 kg adult/adolescent patient with BAD.
    lka <- fixed(log(1.46))
    label("First-order oral absorption rate constant ka, from Zhou 2015 (1/h)")  # Table 3: Ka = 1.46 (fixed); Methods 2.2 citing Zhou et al. 2015 (ref 23)
    lcl <- log(76.1)
    label("Apparent oral clearance CL/F at 70 kg (L/h)")  # Table 3 & Eq. (6): CL/F = 76.1 L/h (SE 26.9%; bootstrap median 76.5, 90% CI 46.8-118.0)
    lvc <- log(530)
    label("Apparent central volume of distribution V/F at 70 kg (L)")  # Table 3 & Eq. (7): V/F = 530 L (SE 59.6%; bootstrap median 544, 90% CI 210-2088)

    # Allometric scaling exponents -- Methods 2.2 Equation (3), fixed from
    # Anderson & Holford 2008 (ref 24); not estimated in Table 3.
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL/F, from Anderson & Holford 2008 (unitless)")  # Methods 2.2 Eq. (3) and Results 3.1 Eq. (6): M = 0.75 for CL/F
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on V/F, from Anderson & Holford 2008 (unitless)")  # Methods 2.2 Eq. (3) and Results 3.1 Eq. (7): M = 1 for V/F

    # Between-subject variability on CL/F only (no omega reported for V/F or ka).
    # Table 3 prints omega_CL/F = 0.285 (not omega^2). Treated as the SD on the
    # log scale (variance 0.285^2 = 0.081225, ~29.1% CV): this matches the
    # published Table 4 and Figures 4-5 target-attainment probabilities
    # (78.8-85.5%), whereas reading 0.285 as a variance caps attainment near
    # 52-58% across all weights and doses.
    etalcl ~ 0.285^2  # Table 3: omega_CL/F = 0.285 (SE 24.0%; bootstrap median 0.284, 90% CI 0.193-0.410), SD on log scale

    # Combined proportional and additive residual variability -- Methods 2.2
    # Equation (2): E_i = G_i + G_i * eps_1 + eps_2. Table 3 prints sigma_1 and
    # sigma_2 as standard deviations (fraction and ng/mL, respectively).
    propSd <- 0.312
    label("Proportional residual error (fraction)")  # Table 3: sigma_1 = 0.312 (SE 7.9%; bootstrap median 0.310, 90% CI 0.262-0.348)
    addSd <- 23.896
    label("Additive residual error (ng/mL)")  # Table 3: sigma_2 = 23.896 (SE 23.9%; bootstrap median 23.033, 90% CI 10.536-32.288)
  })

  model({
    # 1. Individual parameters -- Results 3.1 Equations (6) and (7)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc

    # 2. Micro-constant
    kel <- cl / vc

    # 3. One-compartment oral ODE system (CL/F and V/F are apparent oral
    #    parameters; bioavailability F is absorbed into CL/F and V/F)
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 4. Observation and combined residual error
    #    Dose in mg and vc in L give mg/L; multiply by 1000 for ng/mL
    #    (matching the 100-500 ng/mL therapeutic window in Methods 2.4).
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
