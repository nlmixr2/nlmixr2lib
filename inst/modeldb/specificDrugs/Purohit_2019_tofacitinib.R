Purohit_2019_tofacitinib <- function() {
  description <- paste(
    "Linear mixed-effects population PK model relating systemic tofacitinib",
    "plasma concentrations (representing steady-state average concentration,",
    "Cavg,SS, under flat twice-daily topical profiles) to 2% tofacitinib",
    "ointment dose per application in adults with mild to moderate atopic",
    "dermatitis (Purohit 2019, phase 2a study A3921214 / NCT02001181),",
    "combined with the paper's allometric body-weight scaling (exponent 0.75,",
    "reference weight 70 kg) for pediatric (2-17 years) and body-size",
    "extrapolation. Static algebraic model without ODEs: zero intercept,",
    "normally distributed random effect on the linear slope, and additive",
    "residual error. Setting WT = 70 kg recovers the fitted adult regression",
    "(Equation 5) identically; varying WT reproduces the allometric pediatric",
    "and percentile extrapolations (Equations 3 and 4)."
  )
  reference <- paste(
    "Purohit VS, Ports WC, Wang C, Riley S. Systemic Tofacitinib",
    "Concentrations in Adult Patients With Atopic Dermatitis Treated With 2%",
    "Tofacitinib Ointment and Application to Pediatric Study Planning.",
    "J Clin Pharmacol. 2019;59(6):811-820. doi:10.1002/jcph.1360.",
    "PMID: 30556911. PMCID: PMC6590358."
  )
  vignette <- "Purohit_2019_tofacitinib"
  units <- list(
    time = "n/a (static steady-state dose-concentration regression; no time dimension)",
    dosing = "mg (2% tofacitinib ointment applied per dose, carried in the DOSE covariate; no dose events)",
    concentration = "ng/mL"
  )

  covariateData <- list(
    DOSE = list(
      description = "Amount of 2% (20 mg/g) tofacitinib ointment applied per twice-daily dose (mg of ointment; 1 mg ointment equals 0.02 mg active tofacitinib)",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Independent variable of Equation 5 (Methods, Study Drug Dispensing",
        "and Linear Mixed-Effects Model Development). Computed per dispensing",
        "interval as (ointment dispensed - ointment returned) / number of",
        "actual doses (Equation 1), or equivalently Treated BSA (cm^2) x",
        "application rate (mg/cm^2) (Equation 2). Observed adult range 388 to",
        "10,981 mg per application (median 2,284 mg); extrapolated up to",
        "54,000 mg (90% BSA = 18,000 cm^2 at 3 mg/cm^2). Supply active",
        "ointment mass in mg, NOT active tofacitinib mass."
      ),
      source_name = "Oint Dose"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used for allometric clearance scaling in the pediatric and",
        "body-size extrapolation (Equations 3 and 4): CL_ped = CL_adult *",
        "(WT / 70)^0.75, which scales steady-state concentration by",
        "(WT / 70)^(-0.75) under identical oral and topical bioavailability.",
        "Not estimated in the adult phase 2a regression (Equation 5); set",
        "WT = 70 kg to recover Equation 5 and Table 2 adult predictions",
        "identically."
      ),
      source_name = "Weight"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 31L,
    n_studies = 1L,
    n_observations = 136L,
    age_range = "adults (>=18 years) in phase 2a fit; extrapolated to pediatric subjects 2-17 years (exact adult baseline demographics reported in Bissonnette et al. 2016, Br J Dermatol 175:902-911, not tabulated in Purohit 2019)",
    weight_range = "not tabulated in Purohit 2019; reference adult weight 70 kg in Equation 3; pediatric extrapolation uses CDC 5th, 50th and 95th percentile weight-for-age (ages 2-17 years)",
    sex_female_pct = NA_real_,
    disease_state = "Adults with mild (PGA = 2) or moderate (PGA = 3) atopic dermatitis and 2%-20% treatable BSA involvement (observed tofacitinib-arm treated BSA 2%-17%, median 978 cm^2, range 317-3,385 cm^2)",
    dose_range = "2% (20 mg/g) tofacitinib ointment applied twice daily for 4 weeks at a target application rate of 3 mg/cm^2 (observed median application rate 1.7 mg/cm^2, range 0.4-13.4 mg/cm^2; median ointment dose 2,284 mg, range 388-10,981 mg per application)",
    regions = "Multisite (study A3921214 / NCT02001181)",
    notes = paste(
      "Of 69 randomized patients (35 tofacitinib 2% ointment, 34 vehicle),",
      "34 tofacitinib patients contributed 136 plasma samples (predose and",
      "0.5-3 h postdose at weeks 2 and 4; LC-MS LLOQ 0.01 ng/mL, ULOQ",
      "5 ng/mL), and 31 had ointment tube-weight usage data (3 missing due",
      "to unreturned tubes). Fitted in R 3.3.1 using nlme 3.1-128. Visit",
      "(week 2 vs week 4) was tested as a categorical covariate (Table 1",
      "Model 3, LRT p = 0.5696) and excluded. Pediatric extrapolation",
      "(Equations 3-4) assumes adult oral CL = 26.7 L/h (plaque psoriasis,",
      "Ma et al. 2015; cancels in the adult-to-pediatric ratio) and equal",
      "topical and oral bioavailability in adults and children."
    )
  )

  ini({
    e0 <- fixed(0)
    label("Mean systemic tofacitinib concentration at zero ointment dose (ng/mL)") # Table 1, Final Model Parameter Estimates: alpha0 = 0 (Fixed)
    slope <- 0.0003
    label("Mean systemic tofacitinib concentration per mg of 2% ointment applied per dose at 70 kg reference weight (ng/mL/mg)") # Table 1, Final Model Parameter Estimates: beta0 = 0.0003 (95% CI 0.0002 to 0.0004)
    cov_wt_cl <- fixed(0.75)
    label("Allometric body-weight exponent on clearance, applied inversely to concentration (unitless)") # Methods Eq. 3: CL_ped = CL_adult * (Weight / 70)^0.75

    # Additive normal random effect on the linear slope (Equation 5, Table 1)
    etaslope ~ 4e-08 # Table 1, Final Model Parameter Estimates: 'Omega22 (ng/mL/mg), slope, SD' = 0.0002 (95% CI 0.0001 to 0.0003); variance = 0.0002^2 = 4e-8

    # Additive residual error on systemic tofacitinib plasma concentration
    addSd <- 0.3232
    label("Additive residual error SD on tofacitinib plasma concentration (ng/mL)") # Table 1, Final Model Parameter Estimates: sigma = 0.3232 (95% CI 0.2784 to 0.3752)
  })

  model({
    # Equation 5 (adult linear mixed-effects model) combined with Equations 3-4
    # (allometric body-weight scaling of clearance, reference weight 70 kg).
    # At WT = 70 kg, (WT / 70)^(-cov_wt_cl) = 1, recovering Equation 5 exactly.
    slope_i <- (slope + etaslope) * (WT / 70)^(-cov_wt_cl)
    Cc <- e0 + slope_i * DOSE
    Cc ~ add(addSd)
  })
}
