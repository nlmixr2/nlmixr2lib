Wasmann_2020_posaconazole <- function() {
  description <- paste(
    "Two-compartment intravenous population PK model for posaconazole in morbidly obese",
    "and normal-weight otherwise healthy adult volunteers with power-law total body weight",
    "scaling on clearance, central volume, and peripheral volume.",
    sep = " "
  )
  reference <- paste(
    "Wasmann RE, Smit C, van Donselaar MH, van Dongen EPA, Wiezer RMJ, Verweij PE,",
    "Burger DM, Knibbe CAJ, Bruggemann RJM. Implications for IV posaconazole dosing in",
    "the era of obesity. J Antimicrob Chemother. 2020;75(4):1006-1013.",
    "doi:10.1093/jac/dkz546. PMID: 31971567. PMCID: PMC7069473.",
    sep = " "
  )
  vignette <- "Wasmann_2020_posaconazole"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Standardized to a typical 70 kg adult via power functions (WT / 70)^exponent",
        "on CL (exponent 0.54), Vc (exponent 0.77), and Vp (exponent 1.16); Q is unscaled.",
        "Cohort range 61.4-190 kg (Wasmann 2020 Table 1 and Results equations).",
        sep = " "
      ),
      source_name = "TBW"
    )
  )

  covariatesDataExcluded <- list(
    FFM = list(
      description = "Lean body weight calculated according to Janmahasatian et al. (2005)",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Screened as LBW (Janmahasatian formula, registered under FFM) in covariate analysis",
        "but outperformed by TBW (P < 0.05; Wasmann 2020 Methods and Table 1).",
        "Group medians (ranges): 52.3 (41.3-65.1) kg normal-weight 300 mg,",
        "69.6 (54.2-98.9) kg obese 300 mg, 69.3 (61.5-98.9) kg obese 400 mg.",
        sep = " "
      )
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = paste(
        "Screened in covariate analysis but not retained (Wasmann 2020 Methods and Table 1).",
        "Group medians (ranges): 22.5 (20.2-25.4) kg/m^2 normal-weight 300 mg,",
        "42.1 (38.3-51.5) kg/m^2 obese 300 mg, 43.6 (34.9-46.0) kg/m^2 obese 400 mg.",
        sep = " "
      )
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Screened in covariate analysis but outperformed by TBW (P < 0.05; Wasmann 2020 Methods and Results). Distribution not tabulated."
    ),
    IBW = list(
      description = "Ideal body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened in covariate analysis but outperformed by TBW (P < 0.05; Wasmann 2020 Methods and Results). Distribution not tabulated."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Screened in covariate analysis but did not improve the model (Wasmann 2020 Methods, Results, Table 1).",
        "Group medians (ranges): 22 (20-37) years normal-weight 300 mg,",
        "51 (31-63) years obese 300 mg, 37.5 (25-50) years obese 400 mg.",
        sep = " "
      )
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened as sex in covariate analysis but did not improve the model (Wasmann 2020 Methods, Results, Table 1). Cohort 12 male / 12 female (50% female in each group)."
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "posaconazole",
      units = "mg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Central plasma compartment receiving the intravenous posaconazole infusion."
    ),
    peripheral1 = list(
      analyte = "posaconazole",
      units = "mg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Peripheral distribution compartment exchanging reversibly with the central compartment via intercompartmental clearance Q."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 1L,
    n_observations = 226L,
    age_range = "20-63 years",
    weight_range = "61.4-190 kg",
    bmi_range = "20.2-51.5 kg/m^2",
    sex_female_pct = 50,
    race_ethnicity = "not reported in the source paper",
    disease_state = paste(
      "Morbidly obese (n = 16, BMI > 35 kg/m^2, undergoing laparoscopic gastric bypass or",
      "sleeve gastrectomy) and normal-weight (n = 8, BMI 18.5-25 kg/m^2) otherwise healthy",
      "adult volunteers with normal liver, kidney, and haematological function",
      sep = " "
    ),
    dose_range = "300 mg (8 normal-weight, 8 obese) or 400 mg (8 obese) single IV dose infused over 30 min",
    regions = "The Netherlands (St Antonius Hospital, Utrecht/Nieuwegein; Radboud University Medical Center, Nijmegen)",
    notes = paste(
      "Prospective, open-label, single-dose, multicentre pharmacokinetic study (NCT03246386;",
      "baseline demographics in Wasmann 2020 Table 1). Blood samples were collected at 0.75, 1,",
      "1.25, 1.5, 2, 4, 8, 12, and 24 h after start of the 30-min peripheral IV infusion, with",
      "an additional 48 h sample in all normal-weight subjects and obese subjects still admitted",
      "(226 total plasma observations; UPLC-UV assay, LLOQ 0.053 mg/L, ULOQ 10.55 mg/L).",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters for a typical 70 kg adult (Table 2, Final model)
    lcl <- log(5.83); label("Clearance at 70 kg reference body weight (L/h)") # Table 2, Final model 'CL_70kg (L/h)' = 5.83 (RSE 4.4%, 95% CI 5.33-6.27)
    lq <- log(60.3); label("Intercompartmental clearance between central and peripheral compartments (L/h)") # Table 2, Final model 'Q (L/h)' = 60.3 (RSE 19%, 95% CI 41.2-85.8)
    lvc <- log(150); label("Central volume of distribution at 70 kg reference body weight (L)") # Table 2, Final model 'Vc; 70kg (L)' = 150 (RSE 12%, 95% CI 119-187)
    lvp <- log(96.2); label("Peripheral volume of distribution at 70 kg reference body weight (L)") # Table 2, Final model 'Vp; 70kg (L)' = 96.2 (RSE 12%, 95% CI 73.7-118)

    # Allometric total body weight power exponents (Table 2, Final model; Results equations)
    cov_wt_cl <- 0.54; label("Allometric exponent of total body weight on clearance (unitless)") # Table 2, Final model 'theta1' = 0.54 (RSE 26%, 95% CI 0.26-0.78)
    cov_wt_vc <- 0.77; label("Allometric exponent of total body weight on central volume (unitless)") # Table 2, Final model 'theta2' = 0.77 (RSE 24%, 95% CI 0.40-1.12)
    cov_wt_vp <- 1.16; label("Allometric exponent of total body weight on peripheral volume (unitless)") # Table 2, Final model 'theta3' = 1.16 (RSE 18%, 95% CI 0.779-1.56)

    # Inter-individual variability (Table 2, Final model)
    # IIV on CL was removed in the final model after TBW inclusion reduced it to near zero (OFV +<1, P > 0.05).
    # Table 2 footnote a: CV% = sqrt(exp(omega^2) - 1); for Vc CV = 29.5%, omega^2 = log(0.295^2 + 1) = 0.08344461.
    etalvc ~ 0.08344461 # Table 2, Final model 'Inter-individual variability (%) Vc' = 29.5% (RSE 16%, 95% CI 22.2-42.6%)

    # Residual unexplained variability (Table 2, Final model)
    propSd <- 0.164; label("Proportional residual error (fraction)") # Table 2, Final model 'Residual error (%) sigma_prop' = 16.4% (RSE 5.1%, 95% CI 15.1-18.2%)
  })

  model({
    # Individual PK parameters (Wasmann 2020 Results equations and Table 2, Final model)
    cl <- exp(lcl) * (WT / 70)^cov_wt_cl
    q <- exp(lq)
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    vp <- exp(lvp) * (WT / 70)^cov_wt_vp

    # Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment ODE system
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Plasma concentration and proportional residual error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
