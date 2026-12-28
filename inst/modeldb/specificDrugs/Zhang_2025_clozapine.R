Zhang_2025_clozapine <- function() {
  description <- "One-compartment population PK model for oral clozapine with first-order absorption in adults with bipolar disorder, built from routine trough therapeutic-drug-monitoring concentrations (Zhang 2025). Apparent oral clearance is allometrically scaled on body weight and reduced by 44.9% with concomitant zopiclone and by 35% with concomitant zolpidem; the absorption rate constant is fixed to a published value. Between-subject variability was retained on CL/F only."
  reference <- paste(
    "Zhang Y, Wang J, Tian X, Zhang YJ, Li Y, He SM, Zhang C, Chen X, Wang DD.",
    "Clozapine Drug-Drug Interactions and Individualized Dosing in Bipolar",
    "Disorder: A Model-Informed Precision Dosing Approach.",
    "Drug Design, Development and Therapy. 2025;19:10119-10134.",
    "doi:10.2147/DDDT.S557624.",
    "Final model Formulas (f) and (g); parameter estimates Table 3.",
    "The fixed absorption rate constant is quoted from the paper's references 31",
    "and 32: Shang DW, Li LJ, Wang XP, et al. Population pharmacokinetic/",
    "pharmacodynamic model of clozapine for characterizing the relationship",
    "between accumulated exposure and PANSS scores in patients with schizophrenia.",
    "Ther Drug Monit. 2014;36:378-386. doi:10.1097/FTD.0000000000000014. And",
    "Li LJ, Shang DW, Li WB, et al. Population pharmacokinetics of clozapine and",
    "its primary metabolite norclozapine in Chinese patients with schizophrenia.",
    "Acta Pharmacol Sin. 2012;33:1409-1416. doi:10.1038/aps.2012.71;",
    "see modellib('Li_2012_clozapine').",
    sep = " "
  )
  vignette <- "Zhang_2025_clozapine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "clozapine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "clozapine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling with a 70 kg standard weight, exponent 0.75 on CL/F and 1 on V/F,",
        "both fixed to the Anderson & Holford (2008) values rather than estimated",
        "(Methods, Formula (c), and Results, Formulas (f)-(g)). Cohort mean 74.93 kg",
        "(SD 12.17), median 75.00, range 45.00-108.00 (Table 1). Treated as a baseline,",
        "time-fixed covariate: the paper reports a single value per patient from the",
        "electronic medical record."
      ),
      source_name = "weight"
    ),
    CONMED_ZOPICLONE = list(
      description = "Concomitant zopiclone indicator (1 = patient co-prescribed zopiclone tablets, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant zopiclone)",
      notes = paste(
        "The paper's `ZOP` variable (Results, after Formula (g): 'When BD patients take ZOP",
        "or ZOL, ZOP or ZOL is assigned the value of 1, otherwise ZOP or ZOL is 0').",
        "Only 2 of the 51 patients were on zopiclone tablets (Table 2), so the -0.449",
        "estimate rests on two subjects. The paper attributes the effect to competition for",
        "CYP3A4 (Discussion). Time-fixed per subject in this source."
      ),
      source_name = "ZOP"
    ),
    CONMED_ZOLPIDEM = list(
      description = "Concomitant zolpidem indicator (1 = patient co-prescribed zolpidem tartrate, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant zolpidem)",
      notes = paste(
        "The paper's `ZOL` variable (Results, after Formula (g)). Only 1 of the 51",
        "patients was on zolpidem tartrate (Table 2), so the -0.35 estimate rests on a",
        "single subject. The paper attributes the effect to competition for CYP3A4",
        "(Discussion). Time-fixed per subject in this source."
      ),
      source_name = "ZOL"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened as a potential covariate but not retained; cohort mean 42.53 years (SD 13.67), median 38.26, range 21.04-70.12 (Table 1)."
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened but not retained; 30 women / 21 men (Table 1). The paper reports 'Gender (men/women)', so a male-oriented source column would need value inversion."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 40.54 g/L (SD 3.72), median 40.50, range 30.90-53.40 (Table 1)."
    ),
    ALT = list(
      description = "Alanine transaminase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 24.97 IU/L (SD 14.46), median 21.00, range 5.00-75.00 (Table 1)."
    ),
    AST = list(
      description = "Aspartate transaminase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 21.72 IU/L (SD 11.31), median 18.50, range 9.00-97.00 (Table 1)."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 61.58 umol/L (SD 13.37), median 61.00, range 35.00-91.00 (Table 1)."
    ),
    BUN = list(
      description = "Serum urea",
      units = "mmol/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 3.94 mmol/L (SD 1.11), median 3.92, range 2.17-6.83 (Table 1). The paper's Table 1 row is labelled 'Urea (mmol/L)'."
    ),
    TPRO = list(
      description = "Total protein",
      units = "g/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 66.95 g/L (SD 5.07), median 67.00, range 53.40-82.10 (Table 1)."
    ),
    TCHOL = list(
      description = "Total cholesterol",
      units = "mmol/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 4.17 mmol/L (SD 0.73), median 4.15, range 2.83-6.43 (Table 1)."
    ),
    TRIG = list(
      description = "Serum triglyceride",
      units = "mmol/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 1.94 mmol/L (SD 0.89), median 1.76, range 0.70-5.03 (Table 1)."
    ),
    DBIL = list(
      description = "Direct (conjugated) bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 2.26 umol/L (SD 0.99), median 2.10, range 0.60-5.80 (Table 1)."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 6.84 umol/L (SD 2.59), median 6.45, range 2.50-15.30 (Table 1; row labelled 'Total bilibrubin', sic)."
    ),
    HCT = list(
      description = "Hematocrit",
      units = "%",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 39.93% (SD 4.11), median 40.45, range 29.10-48.60 (Table 1)."
    ),
    HGB = list(
      description = "Hemoglobin",
      units = "g/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 129.93 g/L (SD 14.99), median 131.50, range 84.00-159.00 (Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 51,
    n_studies = 1,
    age_mean = "42.53 years (SD 13.67)",
    age_median = "38.26 years",
    age_range = "21.04-70.12 years",
    weight_mean = "74.93 kg (SD 12.17)",
    weight_median = "75.00 kg",
    weight_range = "45.00-108.00 kg",
    sex_female_pct = 58.8,
    disease_state = "Bipolar disorder; patients on routine oral clozapine therapy with therapeutic drug monitoring.",
    dose_range = "Not reported. Concentrations came from routine therapeutic drug monitoring; the paper tabulates no administered clozapine doses, dosing frequencies or sampling times.",
    regions = "China (single centre: Xuzhou Oriental Hospital Affiliated to Xuzhou Medical University, Jiangsu)",
    notes = paste(
      "Retrospective analysis of clozapine therapeutic-drug-monitoring concentrations from",
      "the electronic medical record, July 2020 to January 2025 (Methods, Enrolled Patients).",
      "Observations are trough concentrations ('Given trough concentration, we research the",
      "absorption phase with a one-compartment model', Methods, Modeling).",
      "Baseline demographics and laboratory values are Table 1; concomitant medication",
      "counts are Table 2 (27 products).",
      "The covariate search screened the demographic and clinical-chemistry variables of",
      "Table 1 -- age, sex, weight, albumin, globulin, alanine transaminase, aspartate",
      "transaminase, creatinine, urea, total protein, total cholesterol, triglyceride,",
      "direct and total bilirubin, hematocrit, hemoglobin, mean corpuscular hemoglobin and",
      "mean corpuscular hemoglobin concentration -- together with the concomitant",
      "medications of Table 2 (acarbose, alprazolam, amisulpride, aripiprazole orally",
      "disintegrating and conventional tablets, atorvastatin, buspirone, clonazepam,",
      "diazepam injection, aspirin, haloperidol injection, lamotrigine, lithium carbonate",
      "extended-release and conventional tablets, lorazepam, magnesium valproate, metformin,",
      "metoprolol, omeprazole, perospirone, benzhexol ('phenhyxol'), propranolol,",
      "risperidone, sodium valproate sustained-release and conventional tablets, zolpidem",
      "tartrate, zopiclone). Only body weight (asserted allometry), zopiclone and zolpidem",
      "were retained, by a two-step forward-inclusion (dOFV > 3.84) / backward-elimination",
      "(dOFV > 6.63) search (Methods, Modeling). The per-covariate tests are not tabulated.",
      "Globulin, mean corpuscular hemoglobin and mean corpuscular hemoglobin concentration",
      "have no canonical covariate-column entry and so are recorded in this note rather",
      "than in covariatesDataExcluded; their Table 1 summaries are 26.41 g/L (SD 3.26),",
      "30.17 pg (SD 2.15) and 325.14 g/L (SD 12.02) respectively.",
      "The model was qualified by goodness-of-fit plots, individual plots, a VPC (Figures 1",
      "and 2) and a 1000-replicate bootstrap (Table 3)."
    )
  )

  ini({
    # Structural parameters -- Results, Formulas (f) and (g); point estimates
    # also in Table 3. Reference subject: 70 kg, no zopiclone, no zolpidem.
    lcl <- log(26.1); label("Apparent oral clearance CL/F at 70 kg without zopiclone or zolpidem (L/h)") # Table 3 / Formula (f): CL/F = 26.1 L/h (SE 10.0%; bootstrap median 26.7 [20.9, 32.2])
    lvc <- log(246); label("Apparent volume of distribution V/F at 70 kg (L)") # Table 3 / Formula (g): V/F = 246 L (SE 24.7%; bootstrap median 258 [142, 449])

    # Ka was not estimated. Methods, Modeling: "the main parameters included
    # are CL/F, V/F, and Ka, where Ka is fixed at 1.3/h" citing references 31
    # and 32 (Shang 2014; Li 2012). Table 3 prints "1.3 (fixed)".
    lka <- fixed(log(1.3)); label("First-order oral absorption rate constant ka, from Li 2012 / Shang 2014 (1/h)") # Table 3: Ka = 1.3 1/h (fixed)

    # Allometric exponents. Methods, Formula (c): "F is the allometric
    # coefficient: 0.75 for the CL/F and 1 for the V/F", citing Anderson &
    # Holford 2008. Asserted, not estimated -- neither appears in Table 3.
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL/F for WT/70, from Anderson & Holford 2008 (unitless)") # Methods Formula (c) and Results Formula (f) exponent 0.75
    cov_wt_vc <- fixed(1); label("Allometric exponent on V/F for WT/70, from Anderson & Holford 2008 (unitless)") # Methods Formula (c) and Results Formula (g) exponent 1

    # Comedication effects on CL/F, in the linear-shift form of Methods
    # Formula (e), G_i = TV(G) * (1 + Z * H_i). Formula (f) prints the
    # assembled terms (1 - 0.449 * ZOP) and (1 - 0.35 * ZOL); Results,
    # Evaluation, states the 44.9% and 35% decreases in words.
    cov_zop_cl <- -0.449; label("Proportional change in CL/F with concomitant zopiclone (fraction)") # Table 3: theta_ZOP = -0.449 (SE 5.6%; bootstrap median -0.454 [-0.552, -0.295])
    cov_zol_cl <- -0.35; label("Proportional change in CL/F with concomitant zolpidem (fraction)") # Table 3: theta_ZOL = -0.35 (SE 7.7%; bootstrap median -0.35 [-0.41, -0.29])

    # Between-subject variability. Methods Formula (a) is
    # A_i = TV(A) * exp(eta_i), log-normal IIV. Table 3 labels the row
    # 'omega_CL/F' (not omega^2); the printed 0.359 is read as the STANDARD
    # DEVIATION, variance 0.359^2. The vignette settles the scale against the
    # paper's simulated exceedance and target-attainment curves (Figures 7-8):
    # the SD reading reproduces them within a few percentage points, the
    # variance reading (SD 0.599) does not. Same convention as
    # modellib('Han_2025_clozapine'), from the same group and table format.
    etalcl ~ 0.128881 # Table 3: omega_CL/F = 0.359 read as an SD (0.359^2 = 0.128881); SE 14.6%, bootstrap median 0.349 [0.243, 0.465]

    # No IIV on V/F or ka: Table 3 reports a single omega row, for CL/F only.

    # Residual error. Methods Formula (b) is B_i = C_i + C_i * eps_1, a purely
    # proportional model. Table 3 footnote: 'sigma_1, residual variability,
    # proportional error'. Read as an SD on the same convention as omega.
    propSd <- 0.345; label("Proportional residual error (fraction)") # Table 3: sigma_1 = 0.345 (SE 9.6%; bootstrap median 0.348 [0.298, 0.410])
  })

  model({
    # 1. Individual parameters. Results Formulas (f) and (g):
    #      CL/F = 26.1 * (weight/70)^0.75 * (1 - 0.449 * ZOP) * (1 - 0.35 * ZOL)
    #      V/F  = 246  * (weight/70)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl *
      (1 + cov_zop_cl * CONMED_ZOPICLONE) * (1 + cov_zol_cl * CONMED_ZOLPIDEM)
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc

    # 2. Micro-constants
    kel <- cl / vc

    # 3. One-compartment model with first-order oral absorption. Oral-only
    #    TDM data: cl and vc are the apparent CL/F and V/F, no F term.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 4. Observation. Dose in mg and vc in L give mg/L; x1000 converts to the
    #    ng/mL of the paper's therapeutic window (350-800 ng/mL) and toxicity
    #    threshold (1000 ng/mL), Methods, Simulation.
    Cc <- 1000 * central / vc

    Cc ~ prop(propSd)
  })
}
