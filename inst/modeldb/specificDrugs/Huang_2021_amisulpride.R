Huang_2021_amisulpride <- function() {
  description <- "Population PK model for oral amisulpride in Chinese patients with schizophrenia (Huang 2021). One-compartment disposition with first-order absorption and linear elimination, parameterised on the apparent (oral) scale as CL/F and V/F. Age enters CL/F as a power function centred on the median age of 32 years (exponent -0.624, clearance falls with age); no other covariate was retained. Exponential inter-individual variability on CL/F and V/F (none on Ka) and a proportional residual error. Developed on 330 therapeutic-drug-monitoring concentrations from 121 inpatients aged 13-69 years."
  reference <- "Huang S, Li L, Wang Z, Xiao T, Li X, Liu S, Zhang M, Lu H, Wen Y, Shang D. Modeling and Simulation for Individualized Therapy of Amisulpride in Chinese Patients with Schizophrenia: Focus on Interindividual Variability, Therapeutic Reference Range and the Laboratory Alert Level. Drug Des Devel Ther. 2021;15:3903-3913. doi:10.2147/DDDT.S327506."
  vignette <- "Huang_2021_amisulpride"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "amisulpride", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "amisulpride", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Applied as CL/F = 61.1 * (AGE/32)^-0.624 (Huang 2021 Table 2 footnote 'Final model: CL (L)=61.1x",
        "(AGE/32)^-0.624'). 32 years is the cohort median (Table 1: median 32, range 13-69). Forward inclusion",
        "dOFV = 44.65 (Results, 'Population Pharmacokinetic Model'). The authors recommend the model for",
        "patients aged 13-69 years (Discussion).",
        sep = " "
      ),
      source_name = "AGE"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened but not retained; the weight effect was attenuated once age was in the model (Huang 2021 Discussion). Cohort median 60 kg (range 36-103; Table 1)."
    ),
    SEXF = list(
      description = "Biological sex, 1 = female",
      units = "(binary)",
      type = "binary",
      notes = "Screened as a binary covariate coded 0 = female, 1 = male (Huang 2021 Methods Eq. 4); not retained. 63 female / 58 male (Table 1)."
    ),
    CONMED_OMEPRAZOLE = list(
      description = "Concomitant omeprazole",
      units = "(binary)",
      type = "binary",
      notes = "Screened with valproic acid, clozapine and lithium co-medication (Huang 2021 Methods, Data Collection); none retained. Omeprazole in 3 of 121 patients (Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 121L,
    n_studies = 1L,
    n_observations = 330L,
    age_range = "13-69 years (median 32, mean 35.83 +/- 13.50; Huang 2021 Table 1)",
    age_median = "32 years",
    weight_range = "36-103 kg (median 60, mean 62.73 +/- 12.86; Huang 2021 Table 1)",
    weight_median = "60 kg",
    sex_female_pct = 52.1,
    race_ethnicity = "Chinese",
    disease_state = "Psychiatric inpatients with schizophrenia receiving oral amisulpride under routine therapeutic drug monitoring at the Affiliated Brain Hospital of Guangzhou Medical University.",
    dose_range = "Oral amisulpride in routine clinical regimens; the paper's simulations cover twice-daily regimens of 100-600 mg per dose (Huang 2021 Methods, Model-Based Simulations). Individual doses are not tabulated.",
    regions = "China (Guangzhou), January 2019 to December 2020",
    renal_function = "Creatinine median 62 umol/L (range 36-120); cystatin C median 0.9 mg/L (Huang 2021 Table 1). Renal markers were screened as covariates but none was retained.",
    co_medication = "Valproic acid 26 (21.5 percent), clozapine 21 (17.4 percent), lithium 6 (5.0 percent), omeprazole 3 (2.5 percent) of 121 patients (Huang 2021 Table 1); none retained as a covariate.",
    notes = paste(
      "Retrospective TDM analysis, 330 serum concentrations (median 395 ng/mL, range 24-1906) by HPLC-MS/MS,",
      "linear range 20-2000 ng/mL. NONMEM 7.2 ADVAN2, FOCE-I; covariate selection p < 0.01 forward,",
      "p < 0.001 backward.",
      sep = " "
    )
  )

  ini({
    # Huang 2021 Table 2 (final model). Oral data only, so F is absorbed into
    # the apparent parameters. Equation 5 of the paper prints the CL/F
    # coefficient as 1.04, and the abstract gives CL/F 1.12 L/h and V/F 12.7 L;
    # these disagree with Table 2, its footnote, the Results text, the Figure 1
    # regression (488.63*AGE^-0.605 = 60 L/h at 32 years) and the Figure 4
    # steady-state simulations, all of which correspond to CL/F 61.1 L/h and
    # V/F 1720 L. See the vignette.
    lka <- log(0.18); label("First-order absorption rate constant Ka (1/h)")  # Huang 2021 Table 2: Ka = 0.18 1/h (RSE 25%); bootstrap median 0.17 [0.08-0.3]
    lcl <- log(61.1); label("Apparent clearance CL/F at age 32 years (L/h)")  # Huang 2021 Table 2: CL/F = 61.1 L/h (RSE 4%); bootstrap median 60.8 [49.9-65.3]
    lvc <- log(1720); label("Apparent volume of distribution V/F (L)")  # Huang 2021 Table 2: V/F = 1720 L (RSE 21%); bootstrap median 1621.9 [104.0-2118.0]

    cov_age_cl <- -0.624; label("Power exponent of age on CL/F, centred at 32 years (unitless)")  # Huang 2021 Table 2: theta CL-AGE = -0.624 (RSE 10%); bootstrap median -0.617 [-0.8 to -0.4]

    # IIV is exponential (Methods Eq. 1). Table 2 prints IIV as CV% with no
    # stated definition, so omega^2 = log(1 + CV^2). The Ka IIV is printed as
    # zero (held, not estimated), i.e. no IIV on Ka, so no eta is carried for Ka.
    etalcl ~ log(1 + 0.301^2)  # Huang 2021 Table 2: IIV CL/F = 30.1% CV
    etalvc ~ log(1 + 1.225^2)  # Huang 2021 Table 2: IIV V/F = 122.5% CV

    propSd <- 0.064; label("Proportional residual error (fraction)")  # Huang 2021 Table 2: PRO = 6.4% CV (RSE 10.0%)
  })

  model({
    # Huang 2021 Table 2 footnote: CL = 61.1 * (AGE/32)^-0.624; V/F = 1720; Ka = 0.18 (Eqs. 6-7)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (AGE / 32)^cov_age_cl
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg and V/F in L give mg/L; x 1000 gives ng/mL.
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
