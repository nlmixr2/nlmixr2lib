Jiang_2025_clozapine <- function() {
  description <- "One-compartment population PK model for oral clozapine with first-order absorption in patients with depression, built from routine trough therapeutic-drug-monitoring concentrations (Jiang 2025). Apparent oral clearance is allometrically scaled on body weight and reduced by 56.5% when fluvoxamine is co-administered; apparent volume scales linearly on body weight. The absorption rate constant is fixed to a published value. Between-subject variability on CL/F and V/F; proportional residual error."
  reference <- paste(
    "Jiang L, Zhang Y, Wang J, Zhang C, Wang D.",
    "Drug-Drug Interactions and Individualized Clozapine Therapy in Patients",
    "with Depression: Insights from Real-World Data.",
    "Drug Design, Development and Therapy. 2025;19:9809-9823.",
    "doi:10.2147/DDDT.S547878.",
    "Final model Equations (ix) and (x); parameter estimates Table 3.",
    "The fixed absorption rate constant is quoted from the paper's references 32",
    "and 33: Shang DW, Li LJ, Wang XP, et al. Population pharmacokinetic/",
    "pharmacodynamic model of clozapine for characterizing the relationship",
    "between accumulated exposure and PANSS scores in patients with",
    "schizophrenia. Ther Drug Monit. 2014;36:378-386.",
    "doi:10.1097/FTD.0000000000000014. And Li LJ, Shang DW, Li WB, et al.",
    "Population pharmacokinetics of clozapine and its primary metabolite",
    "norclozapine in Chinese patients with schizophrenia. Acta Pharmacol Sin.",
    "2012;33:1409-1416. doi:10.1038/aps.2012.71; see modellib('Li_2012_clozapine').",
    sep = " "
  )
  vignette <- "Jiang_2025_clozapine"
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
        "both fixed to the Anderson & Holford (2008) values rather than estimated (Methods,",
        "Equation (v), and Results, Equations (ix)-(x)). Cohort mean 71.58 kg (SD 12.68),",
        "median 75.00, range 45.00-100.00 (Table 1). Treated as a baseline, time-fixed",
        "covariate: the paper reports a single weight per patient from the retrospective",
        "medical record."
      ),
      source_name = "weight"
    ),
    CONMED_FLUVOXAMINE = list(
      description = "Concomitant fluvoxamine indicator (1 = patient co-prescribed fluvoxamine maleate tablets, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant fluvoxamine)",
      notes = paste(
        "The paper's `FLU` variable (Results, after Equation (x): 'FLU 1 represents patients",
        "receiving fluvoxamine maleate; FLU 0 represents patients not receiving fluvoxamine",
        "maleate'). 4 of the 29 patients were on fluvoxamine maleate tablets (Table 2). This",
        "was the only one of the 17 screened concomitant drugs retained by the covariate",
        "search. The paper attributes the effect to fluvoxamine's strong inhibition of",
        "CYP1A2, the primary metabolic pathway of clozapine (Discussion). It is an empirical",
        "shift in CL/F, not a mechanistically parameterised interaction, and the fluvoxamine",
        "dose is not reported. Time-fixed at the analysis baseline in this source."
      ),
      source_name = "FLU"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened as a potential covariate but not retained; cohort mean 39.16 years (SD 16.17), median 42.86, range 14.61-61.73 (Table 1)."
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened but not retained; 17 women / 12 men (Table 1). The paper reports 'Gender (men/women)'."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 40.64 g/L (SD 2.82), median 40.50, range 31.80-47.90 (Table 1)."
    ),
    ALT = list(
      description = "Alanine transaminase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 37.00 IU/L (SD 28.08), median 29.00, range 8.00-144.00 (Table 1)."
    ),
    AST = list(
      description = "Aspartate transaminase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 25.82 IU/L (SD 13.28), median 21.00, range 11.00-67.00 (Table 1)."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 66.85 umol/L (SD 16.58), median 64.00, range 38.00-106.00 (Table 1)."
    ),
    BUN = list(
      description = "Serum urea",
      units = "mmol/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 4.75 mmol/L (SD 1.01), median 4.76, range 3.19-7.52 (Table 1). The paper's Table 1 row is labelled 'Urea (mmol/L)'."
    ),
    TPRO = list(
      description = "Total protein",
      units = "g/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 66.38 g/L (SD 5.07), median 66.80, range 51.80-80.00 (Table 1)."
    ),
    TCHOL = list(
      description = "Total cholesterol",
      units = "mmol/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 4.87 mmol/L (SD 1.25), median 4.52, range 3.11-7.41 (Table 1)."
    ),
    TRIG = list(
      description = "Serum triglyceride",
      units = "mmol/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 2.03 mmol/L (SD 1.15), median 1.68, range 0.53-5.15 (Table 1)."
    ),
    DBIL = list(
      description = "Direct (conjugated) bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 2.60 umol/L (SD 1.35), median 2.20, range 0.50-6.80 (Table 1)."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 8.54 umol/L (SD 4.74), median 7.50, range 3.40-26.30 (Table 1). Table 1 labels the row 'Total bilibrubin' (sic)."
    ),
    HCT = list(
      description = "Hematocrit",
      units = "%",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 40.11% (SD 3.56), median 39.90, range 34.50-47.70 (Table 1)."
    ),
    HGB = list(
      description = "Hemoglobin",
      units = "g/L",
      type = "continuous",
      notes = "Screened but not retained; cohort mean 135.08 g/L (SD 13.13), median 131.00, range 109-164.00 (Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 29,
    n_studies = 1,
    age_mean = "39.16 years (SD 16.17)",
    age_median = "42.86 years",
    age_range = "14.61-61.73 years",
    weight_mean = "71.58 kg (SD 12.68)",
    weight_median = "75.00 kg",
    weight_range = "45.00-100.00 kg",
    sex_female_pct = 58.6,
    disease_state = "Depression; patients on oral clozapine with therapeutic drug monitoring.",
    dose_range = "Not reported. Concentrations came from routine therapeutic drug monitoring and the paper tabulates no administered clozapine doses, dosing frequencies or sampling times.",
    regions = "China (single centre: Xuzhou Oriental Hospital Affiliated to Xuzhou Medical University, Jiangsu)",
    co_medication = "17 concomitant drugs screened (Table 2); 4 of 29 patients on fluvoxamine maleate.",
    notes = paste(
      "Retrospective analysis of clozapine therapeutic-drug-monitoring concentrations",
      "collected between September 2020 and February 2025 (Methods, Patient Information).",
      "All observations are TROUGH concentrations: 'The sample extraction times for plasma",
      "concentrations were before the next administration, which is the value of the trough",
      "concentration.' Clozapine was assayed by homogeneous enzyme immunoassay.",
      "Baseline demographics and laboratory values are Table 1; concomitant medication",
      "counts are Table 2 (17 drugs: alprazolam, diazepam, aspirin, escitalopram,",
      "fluvoxamine, gabapentin, metformin, metoprolol succinate, metoprolol tartrate,",
      "nifedipine, paroxetine, phenhyxol (benzhexol), propranolol, risperidone,",
      "rosuvastatin, venlafaxine, zaleplon). The covariate search screened those drugs",
      "together with the Table 1 demographic and clinical-chemistry variables; only body",
      "weight (entered a priori by allometry) and concomitant fluvoxamine are in the final",
      "model. Forward inclusion at a 3.84 OFV drop (P<0.05) and backward elimination at",
      "6.63 (P<0.01). The per-covariate tests are not tabulated in the paper.",
      "Globulin, mean corpuscular hemoglobin and mean corpuscular hemoglobin concentration",
      "have no canonical covariate-column entry and so are recorded in this note rather than",
      "in covariatesDataExcluded; their Table 1 summaries are 25.74 g/L (SD 2.89),",
      "30.87 pg (SD 1.99) and 336.71 g/L (SD 13.16) respectively.",
      "The model was qualified by goodness-of-fit plots and a VPC (Figure 1), individual",
      "plots (Figure 2) and a 1000-replicate bootstrap (Table 3)."
    )
  )

  ini({
    # Structural parameters -- Results, Equations (ix) and (x), point estimates
    # also in Table 3. Reference subject: 70 kg, no concomitant fluvoxamine.
    lcl <- log(21.6); label("Apparent oral clearance CL/F at 70 kg without fluvoxamine (L/h)") # Table 3 / Eq. (ix): CL/F = 21.6 L/h (SE 11.0%; bootstrap median 21.5 [17.2, 35.9])
    lvc <- log(140); label("Apparent volume of distribution V/F at 70 kg (L)") # Table 3 / Eq. (x): V/F = 140 L (SE 22.8%; bootstrap median 149 [90, 1060])

    # Ka was not estimated. Methods, Modeling: the trough data 'could not
    # accurately determine the Ka value, which needed to be fixed' and Ka was
    # 'fixed at 1.3/h' citing references 32 and 33 (Shang 2014; Li 2012).
    # Table 3 prints '1.3 (fixed)' with no SE and no bootstrap row.
    lka <- fixed(log(1.3)); label("First-order oral absorption rate constant ka, from Shang 2014 / Li 2012 (1/h)") # Table 3: Ka = 1.3 1/h (fixed)

    # Allometric exponents. Methods, Equation (v): 'N represents the allometric
    # coefficient: 0.75,1 for CL/F and V/F, respectively', citing Anderson &
    # Holford (2008). Asserted, not estimated: neither appears in Table 3.
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL/F for WT/70, from Anderson & Holford 2008 (unitless)") # Methods Eq. (v) and Results Eq. (ix) exponent 0.75
    cov_wt_vc <- fixed(1); label("Allometric exponent on V/F for WT/70, from Anderson & Holford 2008 (unitless)") # Methods Eq. (v) and Results Eq. (x) exponent 1

    # Concomitant-fluvoxamine effect on CL/F, entered in the linear-shift form
    # of Methods Equation (vii), O_i = TV(O)*(1 + S*P_i). Results Equation (ix)
    # prints the assembled term as (1 - 0.565 * FLU), a 56.5% reduction in
    # apparent oral clearance (Results, Figure 3; Abstract).
    cov_flu_cl <- -0.565; label("Proportional change in CL/F with concomitant fluvoxamine (fraction)") # Table 3: theta_FLU = -0.565 (SE 9.6%; bootstrap median -0.558 [-0.822, -0.397])

    # Between-subject variability. Methods Equation (i) is F_i = TV(F)*exp(eta_i),
    # exponential IIV. Table 3 labels the rows omega_CL/F and omega_V/F (not
    # omega^2), the same table format as this research group's
    # Han_2025_clozapine and Zhang_2024_olanzapine, so the printed values are
    # read as STANDARD DEVIATIONS. The vignette checks this against the paper's
    # own simulations: the SD reading reproduces the Figure 7 exceedance curves
    # and the Table 4 safety column, whereas the variance reading puts the
    # Table 4 doses at up to 17% exceedance against published bounds of 0-2.6%.
    etalcl ~ 0.168^2 # Table 3: omega_CL/F = 0.168 (SE 36.6%; bootstrap median 0.163 [0.047, 0.492]), read as an SD
    etalvc ~ 0.529^2 # Table 3: omega_V/F = 0.529 (SE 21.6%; bootstrap median 0.512 [0.015, 0.905]), read as an SD

    # Residual error. Methods Equations (ii)-(iv) list additive, proportional and
    # combined candidates; Table 3 reports a single sigma_1 whose footnote reads
    # 'residual variability, proportional error', i.e. Equation (iii)
    # H_i = G_i + G_i*eps_1. Read as an SD on the same basis as omega.
    propSd <- 0.218; label("Proportional residual error (fraction)") # Table 3: sigma_1 = 0.218 (SE 19.9%; bootstrap median 0.205 [0.118, 0.385])
  })

  model({
    # 1. Individual parameters. Results Equations (ix) and (x):
    #      CL/F = 21.6 * (weight/70)^0.75 * (1 - 0.565 * FLU)
    #      V/F  = 140  * (weight/70)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (1 + cov_flu_cl * CONMED_FLUVOXAMINE)
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc

    # 2. Micro-constants
    kel <- cl / vc

    # 3. ODE system -- one-compartment with first-order oral absorption. F is
    #    not identifiable from oral-only TDM data, so cl and vc are the apparent
    #    CL/F and V/F and no bioavailability term is applied.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 4. Observation. Dose in mg and vc in L give mg/L; the factor of 1000
    #    converts to the ng/mL of the paper's therapeutic range (350-800 ng/mL)
    #    and toxicity threshold (1000 ng/mL) (Methods, Concentration Simulation).
    Cc <- 1000 * central / vc

    Cc ~ prop(propSd)
  })
}
