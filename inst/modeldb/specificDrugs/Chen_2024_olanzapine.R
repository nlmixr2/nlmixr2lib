Chen_2024_olanzapine <- function() {
  description <- "One-compartment population PK model for oral olanzapine with first-order absorption in patients with bipolar disorder, built from routine therapeutic-drug-monitoring troughs (Chen 2024). Apparent oral clearance is allometrically scaled on body weight and reduced by 84.8% when quetiapine is co-administered; the absorption rate constant is fixed to a published value. Between-subject variability was retained on CL/F only."
  reference <- paste(
    "Chen X, Hu K, Shi HZ, Chen L, Zhang YJ, He SM, Zhang C, Wang DD.",
    "Initial dosage optimization of olanzapine in patients with bipolar disorder",
    "based on model-informed precision dosing: a study from the real world.",
    "Front Pharmacol. 2024;15:1444169. doi:10.3389/fphar.2024.1444169.",
    "Final model Equations (6) and (7); parameter estimates Table 3.",
    "The fixed absorption rate constant is quoted from Sun L, Mills R, Sadler BM,",
    "Rege B. Population pharmacokinetics of olanzapine and samidorphan when",
    "administered in combination in healthy subjects and patients with schizophrenia.",
    "J Clin Pharmacol. 2021;61(11):1430-1441. doi:10.1002/jcph.1911.",
    sep = " "
  )
  vignette <- "Chen_2024_olanzapine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "olanzapine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "olanzapine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling with a 70 kg reference weight, exponent 0.75 on CL/F and 1 on V/F,",
        "both fixed to the Anderson & Holford (2008) values rather than estimated (Methods,",
        "Formula 3, and Results, Formulas 6-7). Cohort mean 70.01 kg (SD 8.23), range",
        "45.00-85.00 kg (Table 1). Treated as a baseline, time-fixed covariate."
      ),
      source_name = "weight"
    ),
    CONMED_QUETIAPINE = list(
      description = "Concomitant quetiapine indicator (1 = patient co-prescribed quetiapine fumarate tablets, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant quetiapine)",
      notes = paste(
        "The paper's `QUE` variable (Results, Formula 6: 'When patients took quetiapine, QUE",
        "was 1; otherwise, QUE was 0'). Only 2 of the 39 patients were on quetiapine",
        "(Table 2), so the 84.8% reduction in CL/F rests on very few subjects. The paper",
        "attributes it to inhibition of CYP1A2 and CYP2D6 by quetiapine and its metabolites",
        "(Discussion); it is an empirical exposure shift, not a mechanistic interaction.",
        "Time-fixed per patient in this source."
      ),
      source_name = "QUE"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tabulated as a candidate covariate (Table 1; Discussion: demographic data were used to analyze potential influencing factors) but not retained; mean 43.49 years (SD 12.48), range 14.99-73.09."
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Not retained; 14 women / 25 men (Table 1). The paper reports 'Gender (male/female)'."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Not retained; mean 40.36 g/L (SD 3.41; Table 1)."
    ),
    ALT = list(
      description = "Alanine transaminase",
      units = "IU/L",
      type = "continuous",
      notes = "Not retained; mean 25.58 IU/L (SD 20.24; Table 1)."
    ),
    AST = list(
      description = "Aspartate transaminase",
      units = "IU/L",
      type = "continuous",
      notes = "Not retained; mean 21.69 IU/L (SD 7.87; Table 1)."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Not retained; mean 72.83 umol/L (SD 23.04; Table 1)."
    ),
    BUN = list(
      description = "Serum urea",
      units = "mmol/L",
      type = "continuous",
      notes = "Not retained; mean 4.69 mmol/L (SD 2.12; Table 1). The paper's Table 1 row is labelled 'Urea (mmol/L)'."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Not retained; mean 7.85 umol/L (SD 2.83; Table 1)."
    ),
    DBIL = list(
      description = "Direct (conjugated) bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Not retained; mean 2.73 umol/L (SD 1.14; Table 1)."
    ),
    TCHOL = list(
      description = "Total cholesterol",
      units = "mmol/L",
      type = "continuous",
      notes = "Not retained; mean 4.59 mmol/L (SD 1.17; Table 1)."
    ),
    TRIG = list(
      description = "Serum triglyceride",
      units = "mmol/L",
      type = "continuous",
      notes = "Not retained; mean 1.84 mmol/L (SD 1.11; Table 1)."
    ),
    HCT = list(
      description = "Hematocrit",
      units = "%",
      type = "continuous",
      notes = "Not retained; mean 39.82% (SD 2.79; Table 1)."
    ),
    HGB = list(
      description = "Hemoglobin",
      units = "g/L",
      type = "continuous",
      notes = "Not retained; mean 131.85 g/L (SD 9.74; Table 1)."
    ),
    CONMED_ATORVASTATIN = list(
      description = "Concomitant atorvastatin indicator (1 = co-prescribed, 0 = not)",
      units = "(binary)",
      type = "binary",
      notes = "Not retained; 3 of 39 patients (Table 2)."
    ),
    CONMED_OMEPRAZOLE = list(
      description = "Concomitant omeprazole indicator (1 = co-prescribed, 0 = not)",
      units = "(binary)",
      type = "binary",
      notes = "Not retained; 2 of 39 patients (Table 2)."
    ),
    CONMED_ZOPICLONE = list(
      description = "Concomitant zopiclone indicator (1 = co-prescribed, 0 = not)",
      units = "(binary)",
      type = "binary",
      notes = "Not retained; 6 of 39 patients (Table 2)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 39,
    n_studies = 1,
    age_range = "14.99-73.09 years (mean 43.49, SD 12.48; median 43.09)",
    weight_range = "45.00-85.00 kg (mean 70.01, SD 8.23; median 72.00)",
    sex_female_pct = 35.9,
    disease_state = "Bipolar disorder; patients on routine oral olanzapine therapy.",
    dose_range = "Not reported. Concentrations were sparse therapeutic-drug-monitoring troughs and the paper tabulates no administered olanzapine doses or sampling times.",
    regions = "China (single centre: Xuzhou Oriental Hospital Affiliated to Xuzhou Medical University, Jiangsu)",
    notes = paste(
      "Real-world retrospective analysis of olanzapine therapeutic-drug-monitoring",
      "concentrations collected between July 2020 and August 2023 (Methods, Data",
      "collection). Demographics and laboratory values are Table 1; concomitant",
      "medication counts are Table 2. Estimation used NONMEM 7. Candidate covariates were",
      "the Table 1 demographic and clinical-chemistry variables (age, sex, weight, albumin,",
      "globulin, ALT, AST, creatinine, urea, total protein, total cholesterol,",
      "triglyceride, direct and total bilirubin, hematocrit, hemoglobin, MCH, MCHC) and",
      "the 16 concomitant drugs of Table 2 (atorvastatin, alprazolam, benzhexol,",
      "bezafibrate, buspirone, clonazepam, clozapine, escitalopram, haloperidol,",
      "lorazepam, omeprazole, quetiapine, risperidone, sertraline, valsartan, zopiclone).",
      "Only body weight and concomitant quetiapine were retained (inclusion dOFV > 6.63,",
      "exclusion dOFV > 10.8). Globulin, total protein, MCH, MCHC and the concomitant drugs",
      "without a canonical covariate column are recorded in this note rather than in",
      "covariatesDataExcluded. The model was qualified by goodness-of-fit plots, a VPC and",
      "a 1000-replicate bootstrap (Table 3)."
    )
  )

  ini({
    # Structural parameters -- Results, Formulas (6) and (7); point estimates also
    # in Table 3. Reference subject: 70 kg, no concomitant quetiapine.
    lcl <- log(18.5); label("Apparent oral clearance CL/F at 70 kg without quetiapine (L/h)") # Table 3 / Eq. 6: CL/F = 18.5 L/h (RSE 16%; bootstrap median 18.9 [12.6, 26.2])
    lvc <- log(106); label("Apparent volume of distribution V/F at 70 kg (L)") # Table 3 / Eq. 7: V/F = 106 L (RSE 32%; bootstrap median 113 [52, 282])

    # Ka was not estimated. Methods 2.2: "absorption rate constant [Ka, fixed at
    # 0.861/h (Sun et al., 2021)]"; Table 3 prints "0.861 (fixed)".
    lka <- fixed(log(0.861)); label("First-order oral absorption rate constant ka, from Sun 2021 (1/h)") # Table 3: Ka = 0.861 1/h (fixed)

    # Allometric exponents. Methods, Formula (3): "CL/F was 0.75 and V/F was 1
    # [Anderson and Holford, 2008]". Asserted, not estimated -- neither appears
    # in Table 3.
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL/F for WT/70, from Anderson & Holford 2008 (unitless)") # Methods Formula 3 and Results Formula 6 exponent 0.75
    cov_wt_vc <- fixed(1); label("Allometric exponent on V/F for WT/70, from Anderson & Holford 2008 (unitless)") # Methods Formula 3 and Results Formula 7 exponent 1

    # Concomitant-quetiapine effect on CL/F, in the linear-shift form of Methods
    # Formula (5). Results Formula (6) prints (1 - 0.848 * QUE); Section 3.3 gives
    # the same result as a clearance ratio of 0.152:1 with vs without quetiapine.
    cov_que_cl <- -0.848; label("Proportional change in CL/F with concomitant quetiapine (fraction)") # Table 3: theta_QUE = -0.848 (RSE 4%; bootstrap median -0.836 [-0.896, -0.262])

    # Between-subject variability. Methods Formula (1) is Q_i = TV(Q) * exp(eta_i)
    # (log-normal). Table 3 prints omega_CL/F = 18.4%, i.e. an SD of 0.184 on the
    # log scale; the variance is 0.184^2. The variance reading (SD 0.429) misses
    # the paper's Table 4 target-attainment probabilities by ~35 points, while
    # the SD reading reproduces them (see the vignette).
    etalcl ~ 0.184^2 # Table 3: omega_CL/F = 18.4% (shrinkage 20%; bootstrap median 18.5% [9.2%, 36.9%]), read as an SD of 0.184

    # Residual error. Methods Formula (2) is P_i = R_i + R_i*eps_1 + eps_2, a
    # combined proportional-plus-additive model. Table 3 prints sigma_1 = 30.7%
    # ('proportional error') and sigma_2 = 1.764 ng/mL ('additive error'), both
    # read as standard deviations.
    propSd <- 0.307; label("Proportional residual error (fraction)") # Table 3: sigma_1 = 30.7% (shrinkage 15%; bootstrap median 27.1% [13.3%, 37.8%])
    addSd <- 1.764; label("Additive residual error (ng/mL)") # Table 3: sigma_2 = 1.764 ng/mL (shrinkage 15%; bootstrap median 2.298 [0.526, 4.261])
  })

  model({
    # 1. Individual parameters. Results Formulas (6) and (7):
    #      CL/F = 18.5 * (weight/70)^0.75 * (1 - 0.848 * QUE)
    #      V/F  = 106  * (weight/70)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (1 + cov_que_cl * CONMED_QUETIAPINE)
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc

    # 2. Micro-constants
    kel <- cl / vc

    # 3. ODE system -- one-compartment with first-order oral absorption.
    #    Oral dosing only, so CL and vc are the apparent (CL/F, V/F) quantities
    #    and no bioavailability term is applied.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 4. Observation. Dose in mg and vc in L give mg/L; the factor of 1000
    #    converts to ng/mL (therapeutic range 20-80 ng/mL, Methods 2.4).
    Cc <- 1000 * central / vc

    Cc ~ add(addSd) + prop(propSd)
  })
}
