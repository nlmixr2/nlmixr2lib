Chen_2024_sertraline <- function() {
  description <- paste(
    "One-compartment population PK model for oral sertraline with first-order",
    "absorption in Chinese pediatric patients (11-16 years) with major",
    "depressive disorder, built from routine therapeutic-drug-monitoring",
    "trough concentrations (Chen 2024). Apparent oral clearance and volume are",
    "allometrically scaled on body weight (70 kg reference, exponents 0.75 and",
    "1), and concomitant zopiclone reduces apparent oral clearance by 54.7%",
    "(with:without zopiclone clearance ratio 0.453:1). The absorption rate",
    "constant is held at 0.5 1/h from Poweleit 2023 and between-subject",
    "variability was retained on CL/F only.",
    sep = " "
  )
  reference <- paste(
    "Chen X, Hu K, Shi H-Z, He S-M, Yang Y, Yang C-W, Zhang Y, Tian X, Li Y,",
    "Gao Y-H, Xu W-Y, Zhang C, Wang D-D.",
    "The effect of zopiclone co-administration on sertraline initial dosage",
    "optimization in pediatric major depressive disorder patients based on",
    "model-informed precision dosing.",
    "Front Pharmacol. 2025;15:1470865 (epub 2025 Jan 7; collection 2024).",
    "doi:10.3389/fphar.2024.1470865. PMID 39840087. PMCID PMC11747706.",
    "Final model Formulas (6) and (7); parameter estimates Table 3.",
    "The absorption rate constant ka = 0.5 1/h is from Poweleit EA, Taylor ZL,",
    "Mizuno T, Vaughn SE, Desta Z, Strawn JR. Escitalopram and sertraline",
    "population pharmacokinetic analysis in pediatric patients.",
    "Clin Pharmacokinet. 2023;62(11):1621-1637.",
    "doi:10.1007/s40262-023-01294-8 (Chen 2024 reference B21).",
    "Allometric exponents 0.75 and 1 follow Anderson BJ, Holford NH.",
    "Annu Rev Pharmacol Toxicol. 2008;48:303-332.",
    "doi:10.1146/annurev.pharmtox.48.113006.094708 (Chen 2024 reference B4).",
    sep = " "
  )
  vignette <- "Chen_2024_sertraline"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "sertraline",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "sertraline",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling with a 70 kg reference weight, exponent 0.75 on CL/F",
        "and 1 on V/F, both fixed to the Anderson and Holford (2008) canonical",
        "values rather than estimated (Methods 2.2 Formula 3; Results 3.2",
        "Formulas 6-7; Table 3). Cohort mean 56.58 kg (SD 15.01), median",
        "52.50 kg, range 35.00-117.00 kg (Table 1). Dosing simulations in",
        "Figures 3-7 and Table 4 span 30-80 kg. Treated as a baseline,",
        "time-fixed covariate from retrospective medical records.",
        sep = " "
      ),
      source_name = "weight"
    ),
    CONMED_ZOPICLONE = list(
      description = "Concomitant zopiclone indicator (1 = patient co-prescribed zopiclone tablets, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant zopiclone)",
      notes = paste(
        "The paper's ZOP variable (Results 3.2, following Formula 7: 'ZOP was",
        "zopiclone, when pediatric MDD patients took zopiclone, ZOP was 1,",
        "otherwise ZOP was 0'). 3 of 111 patients took zopiclone tablets",
        "(Table 2). Zopiclone was the only one of 20 screened concomitant drugs",
        "retained by stepwise covariate selection (Supplementary Table S1:",
        "forward inclusion dOFV = -9.84, P < 0.05; backward elimination",
        "dOFV = +9.84, P < 0.01). The authors attribute the 54.7% reduction in",
        "CL/F to competition for CYP3A4 (Discussion), and note that the",
        "estimate rests on a small exposed subgroup (n = 3). Time-fixed at",
        "baseline in this source.",
        sep = " "
      ),
      source_name = "ZOP"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 14.38 years (SD 0.86), median 14.17, range 11.04-16.00 (Table 1)."
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened but not retained; 88 girls / 23 boys (79.3% female; Table 1). Paper reports 'Gender (boys/girls)'."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 41.99 g/L (SD 2.37), median 41.90, range 35.60-50.60 (Table 1)."
    ),
    ALT = list(
      description = "Alanine transaminase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 37.65 IU/L (SD 44.95), median 20.00, range 1.00-267.00 (Table 1)."
    ),
    AST = list(
      description = "Aspartate transaminase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 28.34 IU/L (SD 21.78), median 20.00, range 12.00-147.00 (Table 1)."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 49.68 umol/L (SD 9.24), median 50.00, range 30.00-73.00 (Table 1)."
    ),
    BUN = list(
      description = "Serum urea",
      units = "mmol/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 4.03 mmol/L (SD 1.19), median 3.84, range 1.59-8.06 (Table 1). Paper Table 1 row is labelled 'Urea (mmol/L)'."
    ),
    TPRO = list(
      description = "Total protein",
      units = "g/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 67.19 g/L (SD 3.65), median 66.75, range 59.70-82.80 (Table 1)."
    ),
    TCHOL = list(
      description = "Total cholesterol",
      units = "mmol/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 4.42 mmol/L (SD 0.86), median 4.30, range 2.70-6.78 (Table 1)."
    ),
    TRIG = list(
      description = "Serum triglyceride",
      units = "mmol/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 1.37 mmol/L (SD 0.77), median 1.12, range 0.38-4.79 (Table 1)."
    ),
    DBIL = list(
      description = "Direct (conjugated) bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 2.02 umol/L (SD 1.07), median 1.90, range 0.20-7.00 (Table 1)."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 6.69 umol/L (SD 3.11), median 5.90, range 1.70-21.10 (Table 1, spelt 'Total bilibrubin')."
    ),
    HCT = list(
      description = "Hematocrit",
      units = "%",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 37.36% (SD 3.89), median 36.95, range 27.40-48.80 (Table 1)."
    ),
    HGB = list(
      description = "Hemoglobin",
      units = "g/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 123.32 g/L (SD 15.02), median 122.00, range 82.00-163.00 (Table 1)."
    ),
    CONMED_ARIPIPRAZOLE = list(
      description = "Concomitant aripiprazole coadministration indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened on CL/F and not retained (Supplementary Table S1 Model 3: dOFV = -1.54, P > 0.05; 10/111 patients per Table 2)."
    ),
    CONMED_QUETIAPINE = list(
      description = "Concomitant quetiapine coadministration indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened on CL/F and not retained (Supplementary Table S1 Model 18: dOFV = -1.65, P > 0.05; 52/111 patients per Table 2)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 111L,
    n_studies = 1L,
    age_mean = "14.38 years (SD 0.86)",
    age_median = "14.17 years",
    age_range = "11.04-16.00 years",
    weight_mean = "56.58 kg (SD 15.01)",
    weight_median = "52.50 kg",
    weight_range = "35.00-117.00 kg",
    sex_female_pct = 79.3,
    race_ethnicity = "Chinese (single-centre Xuzhou cohort; not further stratified by the source)",
    disease_state = "Pediatric major depressive disorder (MDD) treated with oral sertraline",
    dose_range = "Not reported for the retrospective TDM dataset; Monte Carlo initial-dosage simulations evaluate 0.5-5.0 mg/kg/day once daily and twice daily over 30-80 kg against a 10-150 ng/mL therapeutic window.",
    regions = "China (Xuzhou Oriental Hospital Affiliated to Xuzhou Medical University, Xuzhou, Jiangsu)",
    co_medication = paste(
      "20 concomitant drugs screened (Table 2; Supplementary Table S1):",
      "clonazepam 54/111 (dOFV -3.71), quetiapine 52/111 (-1.65), olanzapine",
      "42/111 (-0.91), lithium carbonate ER 25/111 (-3.35), alprazolam 18/111",
      "(-0.14), aripiprazole 10/111 (-1.54), oxazepam 5/111 (-1.13), lorazepam",
      "4/111 (-0.03), sodium valproate tablet 3/111 (-0.32), zopiclone 3/111",
      "(-9.84, retained), benzhexol ('benzoxol') 2/111 (0), buspirone 2/111",
      "(-0.02), diazepam inj 2/111 (-0.05), haloperidol inj 2/111 (-0.05),",
      "perphenazine 2/111 (-0.15), propranolol 2/111 (-3.34), sodium valproate",
      "SR 2/111 (0), levetiracetam 1/111 (0), perospirone ('piropilone') 1/111",
      "(-1.20), pregabalin 1/111 (-0.42).",
      sep = " "
    ),
    notes = paste(
      "Retrospective analysis of routine sertraline therapeutic-drug-monitoring",
      "trough concentrations collected September 2021 to January 2024 (Methods",
      "2.1; ethical approval 20220725011). 23 boys and 88 girls. Baseline",
      "demographics and clinical-chemistry indices are Table 1; concomitant",
      "medications are Table 2. Model built in NONMEM 7.4.1 with stepwise",
      "covariate selection (forward inclusion dOFV > 3.84, P < 0.05; backward",
      "elimination dOFV > 6.63, P < 0.01; Supplementary Table S1). Globulin",
      "(25.20 +/- 2.37 g/L), mean corpuscular hemoglobin (28.80 +/- 2.47 pg)",
      "and mean corpuscular hemoglobin concentration (329.61 +/- 11.72 g/L)",
      "were screened in Table 1 and have no canonical covariate-column entries,",
      "so they are recorded here rather than in covariatesDataExcluded.",
      "Qualified by GOF plots, VPC (Figure 1), individual plots (Figure 2),",
      "and a 1,000-replicate bootstrap (Table 3).",
      sep = " "
    )
  )

  ini({
    # Structural parameters -- Results 3.2 Formulas (6) and (7), and Table 3
    # ('Estimate' column). Reference subject: 70 kg without zopiclone.
    lcl <- log(74)
    label("Apparent oral clearance CL/F at 70 kg without zopiclone (L/h)") # Table 3 / Formula 6: CL/F = 74 L/h (SE 12.1%; bootstrap median 74 [43, 91])
    lvc <- log(874)
    label("Apparent central volume of distribution V/F at 70 kg (L)") # Table 3 / Formula 7: V/F = 874 L (SE 36.6%; bootstrap median 886 [215, 2013])

    # Absorption rate constant. Sparse trough TDM data could not identify Ka.
    # Results 3.2 profiled Ka at 0.01, 0.4, 0.5, 0.6, 1.0, and 2.0 1/h (OFV
    # 1138.021, 1104.104, 1104.200, 1104.208, 1104.129, 1104.020) and held Ka
    # at 0.5 1/h following Poweleit et al. (2023). Table 3 prints '0.5 (fixed)'.
    lka <- fixed(log(0.5))
    label("First-order oral absorption rate constant ka, from Poweleit 2023 (1/h)") # Table 3: Ka = 0.5 1/h (fixed); Results 3.2 citing Poweleit 2023

    # Allometric exponents. Methods 2.2 Formula (3) and Table 3 hold the
    # weight exponents at 0.75 for CL/F and 1 for V/F per Anderson and Holford
    # (2008), with no SE or bootstrap row.
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent on CL/F for WT/70, from Anderson and Holford 2008 (unitless)") # Table 3 / Formula 3 / Formula 6: 0.75 (fixed)
    cov_wt_vc <- fixed(1)
    label("Allometric exponent on V/F for WT/70, from Anderson and Holford 2008 (unitless)") # Table 3 / Formula 3 / Formula 7: 1 (fixed)

    # Concomitant-zopiclone effect on CL/F, entered in the linear-shift
    # categorical form of Methods 2.2 Formula (5): TV(G) * (1 + theta * Cov_i).
    # Results 3.2 Formula (6) prints (1 - 0.547 * ZOP); Abstract and Discussion
    # report the with:without zopiclone clearance ratio as 0.453:1, which
    # reproduces 1 - 0.547 = 0.453 exactly.
    cov_zop_cl <- -0.547
    label("Proportional change in CL/F with concomitant zopiclone (fraction)") # Table 3: theta_ZOP = -0.547 (SE 19.0%; bootstrap median -0.550 [-0.727, -0.245]); Formula 6

    # Between-subject variability on CL/F only (Table 3 reports no omega on
    # V/F or Ka). Methods 2.2 Formula (1) is A_i = TV(A) * exp(eta_i) with
    # 'zero mean and variance omega^2'. Table 3 labels the row omega_CL/F
    # (not omega^2), so 0.391 is the log-scale SD (variance 0.391^2 = 0.152881,
    # CV = sqrt(exp(0.391^2) - 1) = 40.6%). Confirmed quantitatively against
    # Table 4 and Figure 7: reading 0.391 as an SD reproduces every Table 4
    # target-attainment range to within ~1-2.5 percentage points, whereas
    # reading 0.391 as a variance drops attainment by 10-22 percentage points
    # across all four panels.
    etalcl ~ 0.391^2 # Table 3: omega_CL/F = 0.391 (SE 11.4%; bootstrap median 0.383 [0.266, 0.481]), read as an SD

    # Residual error. Methods 2.2 Formula (2) is B_i = C_i + C_i*eps_1 + eps_2
    # with 'zero mean and variance sigma^2'. Table 3 labels the rows sigma_1
    # and sigma_2 (not sigma^2), so both values are standard deviations on the
    # same convention as omega above (matching sibling models from the same
    # Xuzhou research group).
    propSd <- 0.159
    label("Proportional residual error (fraction)") # Table 3: sigma_1 = 0.159 (SE 22.4%; bootstrap median 0.157 [0.076, 0.223])
    addSd <- 9.803
    label("Additive residual error (ng/mL)") # Table 3: sigma_2 = 9.803 (SE 18.0%; bootstrap median 9.534 [3.173, 12.500])
  })

  model({
    # 1. Individual parameters -- Results 3.2 Formulas (6) and (7):
    #      CL/F = 74  * (weight/70)^0.75 * (1 - 0.547 * ZOP) * exp(etalcl)
    #      V/F  = 874 * (weight/70)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (1 + cov_zop_cl * CONMED_ZOPICLONE)
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc

    # 2. Micro-constants
    kel <- cl / vc

    # 3. ODE system -- one-compartment with first-order oral absorption.
    #    F is not separately identifiable from oral TDM trough data, so cl and
    #    vc are apparent (CL/F, V/F) quantities and no f(depot) term is applied.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 4. Observation -- doses in mg and vc in L give central/vc in mg/L; the
    #    factor of 1000 converts to ng/mL (therapeutic window 10-150 ng/mL,
    #    Methods 2.4; Figures 3-6).
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
