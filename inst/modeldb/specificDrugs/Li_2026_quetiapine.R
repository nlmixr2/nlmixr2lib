Li_2026_quetiapine <- function() {
  description <- "One-compartment population PK model for oral quetiapine with first-order absorption in Chinese hospitalized psychiatric patients aged 13-86 years, built from routine therapeutic-drug-monitoring trough concentrations (Li 2026). Apparent oral clearance decreases with age (power function centred on the 20.5-year cohort median) and is 41.2% higher with concomitant sertraline; the absorption rate constant is fixed to the Zhou 2015 value."
  reference <- paste(
    "Li Y, Huang S, Lu H, Xia H, Yan H, Huang W, Yan X, Zhang M, Xia S, Shang D.",
    "Population Pharmacokinetic Modeling and Simulation of Quetiapine in",
    "Chinese Psychiatric Patients for Individualized Dosing and Missed-Dose Management.",
    "Drug Design, Development and Therapy. 2026;20:626667.",
    "doi:10.2147/DDDT.S626667. PMID 43095228; PMCID PMC13797223.",
    "Final model Equations (5)-(7); parameter estimates Table 2.",
    "The fixed absorption rate constant is quoted from the paper's reference 31:",
    "Zhou D, Bui KH, Li J, et al. Population pharmacokinetic modeling of quetiapine after",
    "administration of Seroquel and Seroquel XR formulations to Western and Chinese patients",
    "with schizophrenia, schizoaffective disorder, or bipolar disorder.",
    "J Clin Pharmacol. 2015;55(11):1248-1255. doi:10.1002/jcph.544.",
    sep = " "
  )
  vignette <- "Li_2026_quetiapine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "quetiapine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "quetiapine", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power function on CL/F centred on the cohort median age of 20.5 years",
        "(Equation 5: (AGE/20.5)^-0.252; Table 1: median 20.50, range 13.00-86.00).",
        "Treated as a baseline, time-fixed covariate."
      ),
      source_name = "AGE"
    ),
    CONMED_SERTRALINE = list(
      description = "Concomitant sertraline indicator (1 = patient co-prescribed sertraline, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant sertraline)",
      notes = paste(
        "The paper's `Sertraline` term in Equation 5, CL/F = 107 * (AGE/20.5)^-0.252 *",
        "(1 + Sertraline * 0.412), i.e. a 41.2% increase in apparent clearance when",
        "sertraline is co-administered. 31 of the 210 patients (14.76%) were on sertraline",
        "(Table 1). The estimate is imprecise (RSE 64%; bootstrap median 0.274, 95% CI",
        "0.024-0.491; Table 2) and the authors treat it as exploratory, noting sertraline",
        "is not a recognised CYP3A4 inducer (Discussion). Time-fixed in this source."
      ),
      source_name = "Sertraline"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Collected (Table 1: 135 female / 75 male) and evaluated in the stepwise covariate search, not retained."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Evaluated in the stepwise covariate search, not retained; cohort median 65.55 kg (range 37.50-115.00; Table 1)."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Evaluated in the stepwise covariate search, not retained; cohort median 165.00 cm (range 148.00-187.00; Table 1)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Evaluated in the stepwise covariate search, not retained; cohort median 24.19 (range 14.88-41.27; Table 1)."
    ),
    CYP2D6_IM = list(
      description = "CYP2D6 intermediate-metaboliser phenotype indicator (CPIC activity score > 0 and < 1.25)",
      units = "(binary)",
      type = "binary",
      notes = "88 IM vs 122 NM patients (Table 1). No CYP2D6 genotype, allele or phenotype was retained (Discussion)."
    ),
    CONMED_ARIPIPRAZOLE = list(
      description = "Concomitant aripiprazole indicator",
      units = "(binary)",
      type = "binary",
      notes = "17 of 210 patients (8.10%; Table 1). Evaluated as a candidate concomitant medication, not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 210,
    n_studies = 1,
    n_observations = 986,
    age_range = "13-86 years (median 20.50)",
    weight_range = "37.50-115.00 kg (median 65.55)",
    sex_female_pct = 64.29,
    race_ethnicity = "Chinese (non-Chinese patients excluded)",
    disease_state = "Hospitalized patients with psychiatric disorders on routine oral quetiapine therapy (immediate-release tablet 80%, sustained-release tablet 20%).",
    dose_range = "Not tabulated. Routine clinical quetiapine regimens; the simulations explore 100-800 mg/day.",
    regions = "China (single centre: Affiliated Brain Hospital of Guangzhou Medical University)",
    notes = paste(
      "Retrospective analysis of quetiapine therapeutic-drug-monitoring data collected",
      "1 December 2021 to 31 December 2025 (Methods, Patients and Data Sources). Samples",
      "were troughs drawn before the morning dose. Baseline demographics, CYP2D6 genotype",
      "(rs16947, rs28371725, rs1135840, rs3892097, rs1065852) and concomitant medication",
      "counts are in Table 1 (fluvoxamine 12, risperidone 11, sertraline 31, mirtazapine 8,",
      "fluoxetine 13, aripiprazole 17 patients). Formulation (tablet vs sustained-release",
      "tablet) was tested and not retained (Discussion). Estimation used NONMEM 7.3.0 with",
      "Pirana 2.9.0; stepwise covariate modelling with forward inclusion dOFV > 6.63 and",
      "backward elimination dOFV > 10.83. Model qualified by goodness-of-fit plots, NPDE",
      "and a 1000-replicate bootstrap (Table 2)."
    )
  )

  ini({
    # Structural parameters -- Results Equations (5) and (6); point estimates
    # also in Table 2. Reference subject: age 20.5 years, no concomitant sertraline.
    lcl <- log(107); label("Apparent oral clearance CL/F at age 20.5 years without sertraline (L/h)") # Table 2: CL/F = 107 L/h (RSE 4%; bootstrap median 107.136 [99.24, 114.75])
    lvc <- log(2090); label("Apparent volume of distribution V/F (L)") # Table 2 / Eq. 6: V/F = 2090 L (RSE 25%; bootstrap median 2063.71 [1283.14, 3101.35])

    # Ka was not estimated: Methods, Base Model, "with the absorption rate
    # constant fixed at 1.46", citing reference 31 (Zhou 2015); Table 2 prints
    # "1.46 fixed" with IIV "0 fixed".
    lka <- fixed(log(1.46)); label("First-order oral absorption rate constant ka, from Zhou 2015 (1/h)") # Table 2 / Eq. 7: Ka = 1.46 1/h fixed

    # Covariate effects on CL/F -- Equation 5:
    #   CL/F = 107 * (AGE/20.5)^-0.252 * (1 + Sertraline * 0.412)
    cov_age_cl <- -0.252; label("Power exponent of AGE/20.5 on CL/F (unitless)") # Table 2: theta_CL-Age = -0.252 (RSE 30%; bootstrap median -0.256 [-0.407, -0.106])
    cov_sertraline_cl <- 0.412; label("Proportional change in CL/F with concomitant sertraline (fraction)") # Table 2: theta_CL-Sertraline = 0.412 (RSE 64%; bootstrap median 0.274 [0.024, 0.491])

    # Between-subject variability. Methods Equation (1): P_i = P_pop * exp(eta_i),
    # eta with variance omega^2. Table 2 reports the IIV as a percentage (CV%);
    # converted to the log-scale variance as omega^2 = log(CV^2 + 1).
    etalcl ~ 0.19620 # Table 2: CL/F IIV = 46.5%; log(0.465^2 + 1) = 0.19620
    etalvc ~ 0.69901 # Table 2: V/F IIV = 100.6%; log(1.006^2 + 1) = 0.69901

    # Residual error. Methods Equation (2): Y = F * (1 + eps2) + eps1, a combined
    # proportional + additive model. Table 2 reports only the proportional
    # component ('PRO (%)' = 21.30); no additive estimate is printed anywhere in
    # the paper, so the additive SD is held at zero.
    propSd <- 0.213; label("Proportional residual error (fraction)") # Table 2: PRO = 21.30% (RSE 7%; bootstrap median 21.16 [18.22, 24.27])
    addSd <- fixed(0); label("Additive residual error, not reported (ng/mL)") # Eq. 2 includes eps1 but Table 2 prints no additive estimate
  })

  model({
    # 1. Individual parameters. Results Equations (5)-(7).
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (AGE / 20.5)^cov_age_cl * (1 + cov_sertraline_cl * CONMED_SERTRALINE)
    vc <- exp(lvc + etalvc)

    # 2. Micro-constant
    kel <- cl / vc

    # 3. One-compartment model with first-order oral absorption. Oral dosing
    #    only, so cl and vc are the apparent CL/F and V/F.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 4. Observation. Doses in mg and vc in L give mg/L; the factor of 1000
    #    converts to the ng/mL in which the paper reports quetiapine serum
    #    concentrations (Figures 3-6).
    Cc <- 1000 * central / vc

    Cc ~ add(addSd) + prop(propSd)
  })
}
