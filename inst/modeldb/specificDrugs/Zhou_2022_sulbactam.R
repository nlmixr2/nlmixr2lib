Zhou_2022_sulbactam <- function() {
  description <- paste(
    "Two-compartment population pharmacokinetic model for intravenous",
    "sulbactam (co-administered as cefoperazone/sulbactam 2:1) in adult",
    "patients with hospital-acquired or ventilator-associated pneumonia",
    "(Zhou 2022). Includes a linear age effect on clearance (centered at",
    "46.5 years), a categorical concomitant baclofen effect on",
    "intercompartmental clearance (Q), inter-individual variability on CL,",
    "V1, and V2, inter-occasion variability on CL, and a combined additive",
    "plus study-site-specific proportional residual error model."
  )
  reference <- paste(
    "Zhou Y, Zhang J, Chen Y, Wu J, Guo B, Wu X, Zhang Y, Wang M, Ya R,",
    "Huang H. Combined PK/PD Index May Be a More Appropriate PK/PD Index for",
    "Cefoperazone/Sulbactam against Acinetobacter baumannii in Patients with",
    "Hospital-Acquired Pneumonia. Antibiotics (Basel). 2022;11(5):703.",
    "doi:10.3390/antibiotics11050703"
  )
  vignette <- "Zhou_2022_cefoperazone_sulbactam"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    AGE = list(
      description = "Patient age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear covariate effect on CL centered at the cohort median 46.5",
        "years: CL = 15.8 * (1 - 0.0152 * (AGE - 46.5)) (Table 2; Delta OFV =",
        "-17.1, p < 0.001 in Section 2.3). Observed cohort range was 18-70",
        "years (mean 46 +/- 15 years, Table 1); the linear multiplier remains",
        "positive below 112.3 years."
      ),
      source_name = "Age"
    ),
    CONMED_BACLOFEN = list(
      description = "Concomitant baclofen coadministration indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant baclofen)",
      notes = paste(
        "1 = patient taking concomitant baclofen, 0 = not taking baclofen.",
        "Multiplies intercompartmental clearance Q by 2.54 (Table 2:",
        "theta_baclofen on Q = 2.54; Section 4.6 power form TVP * theta^Cov;",
        "Delta OFV = -10.5, p = 0.001 in Section 2.3)."
      ),
      source_name = "baclofen"
    ),
    OCC = list(
      description = "Integer pharmacokinetic sampling-occasion index (1, 2, or 3) for inter-occasion variability on CL",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Table S15 specifies PK sampling across three distinct treatment days",
        "(Day 1, Day 4, and Last day across 4 sampling groups). OCC = 1, 2, or",
        "3 activates the corresponding IOV draw on CL (shared variance pi_CL^2",
        "= 0.204^2); OCC = 1 throughout simulates a single occasion, and OCC =",
        "0 disables IOV."
      ),
      source_name = "OCC"
    ),
    STUDY_YONGHE = list(
      description = "Clinical study-site indicator (1 = Yonghe Branch Hospital, 0 = Huashan Hospital)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Huashan Hospital affiliated with Fudan University)",
      notes = paste(
        "Selects the site-specific proportional residual error SD (Table 2:",
        "sigma_Study in Huashan = 0.362 vs sigma_Study in Yonghe = 0.209).",
        "Subject-level time-fixed indicator for the two centers in",
        "ChiCTR-OPN-16008848."
      ),
      source_name = "Study in Huashan / Study in Yonghe"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "sulbactam",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "sulbactam",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 54L,
    n_studies = 1L,
    age_range = "18-70 years",
    age_mean = "46 +/- 15 years",
    age_median = "46.5 years (from Table 2 CL covariate equation)",
    weight_range = "50-80 kg",
    weight_mean = "63.6 +/- 8.3 kg",
    bmi_range = "17.9-27.9 kg/m^2 (mean 22.1 +/- 2.1 kg/m^2)",
    sex_female_pct = 27.8,
    renal_function = "Cockcroft-Gault CrCL 147 +/- 56 mL/min (range 52-342 mL/min)",
    disease_state = paste(
      "Hospital-acquired pneumonia (HAP) or ventilator-associated pneumonia",
      "(VAP) caused by Acinetobacter spp. (53.7%), Pseudomonas aeruginosa",
      "(40.7%), or both (5.6%); main comorbidities were traumatic brain injury",
      "(44%), hypertension (24%), and cerebral hemorrhage (20%)"
    ),
    dose_range = "1 g sulbactam (as 3 g cefoperazone/sulbactam 2:1 IV infusion over 1.5-2 h) q6h, q8h, or q12h for 7-14 days",
    regions = "China (Huashan Hospital affiliated with Fudan University and Yonghe Branch Hospital, Shanghai)",
    notes = paste(
      "Prospective, two-center, open-label study (ChiCTR-OPN-16008848;",
      "baseline demographics in Table 1; 39 male, 15 female). Concomitant",
      "medications included ambroxol (83%), sodium valproate (50%), piracetam",
      "(31%), fluconazole (15%), and vancomycin (7%). All patients received",
      "vitamin K1 10 mg daily."
    )
  )

  ini({
    # Structural PK parameters (Table 2, Sulbactam Estimate column)
    lcl <- log(15.8)
    label("Clearance at 46.5 years of age (L/h)") # Table 2: CL = 15.8 L/h (RSE 5.99%; bootstrap 15.8, RSE 6.22%)
    lvc <- log(18.0)
    label("Central volume of distribution (L)") # Table 2: V1 = 18.0 L (RSE 7.20%; bootstrap 17.9, RSE 6.43%)
    lq <- log(2.91)
    label("Intercompartmental clearance (L/h)") # Table 2: Q = 2.91 L/h (RSE 37.5%; bootstrap 2.92, RSE 31.4%)
    lvp <- log(5.39)
    label("Peripheral volume of distribution (L)") # Table 2: V2 = 5.39 L (RSE 11.7%; bootstrap 5.41, RSE 11.7%)

    # Covariate effects (Table 2, Sulbactam)
    cov_age_cl <- -0.0152
    label("Linear fractional slope of age on CL (1/year)") # Table 2: gamma_age on CL = -0.0152 (RSE 20.4%; bootstrap -0.0145, RSE 23.0%)
    cov_conmed_baclofen_q <- 2.54
    label("Multiplicative effect of concomitant baclofen on Q (unitless)") # Table 2: theta_baclofen on Q = 2.54 (RSE 33.8%; bootstrap 2.46, RSE 26.5%)

    # Inter-individual variability -- Section 4.6 defines eta ~ N(0, omega^2),
    # and Table 2 reports unsquared omega (SD on the log scale), so variances are omega^2.
    etalcl ~ 0.073984 # Table 2: omega_CL = 0.272 (RSE 23.2%); variance = 0.272^2 = 0.073984
    etalvc ~ 0.0729 # Table 2: omega_V1 = 0.270 (RSE 18.1%); variance = 0.270^2 = 0.0729
    etalvp ~ 0.106929 # Table 2: omega_V2 = 0.327 (RSE 22.7%); variance = 0.327^2 = 0.106929

    # Inter-occasion variability on CL -- Section 4.6 defines kappa ~ N(0, pi^2),
    # and Table 2 reports unsquared pi_CL = 0.204 (SD), so variance = 0.204^2 = 0.041616.
    # Occasions 2 and 3 share the occasion-1 variance (NONMEM SAME).
    etaiov_cl_1 ~ 0.041616 # Table 2: pi_CL = 0.204 (RSE 21.6%); variance = 0.204^2 = 0.041616; occasion 1
    etaiov_cl_2 ~ fixed(0.041616) # Table 2: pi_CL shared variance across occasions (NONMEM SAME); occasion 2
    etaiov_cl_3 ~ fixed(0.041616) # Table 2: pi_CL shared variance across occasions (NONMEM SAME); occasion 3

    # Residual error -- Section 4.6 defines eps ~ N(0, sigma^2) and Table 2 reports unsquared sigma (SD).
    propSd_Cc_study1 <- 0.362
    label("Proportional residual error SD at Huashan Hospital (fraction)") # Table 2: sigma_Study in Huashan = 0.362 (RSE 17.4%; bootstrap 0.366, RSE 18.8%)
    propSd_Cc_study2 <- 0.209
    label("Proportional residual error SD at Yonghe Branch Hospital (fraction)") # Table 2: sigma_Study in Yonghe = 0.209 (RSE 11.5%; bootstrap 0.210, RSE 10.5%)
    addSd <- 2.23
    label("Additive residual error SD (mg/L)") # Table 2: sigma_add = 2.23 (RSE 38.6%; bootstrap 2.08, RSE 68.8%)
  })

  model({
    # 1. Occasion indicators for IOV on CL
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2 + oc3 * etaiov_cl_3

    # 2. Individual PK parameters
    cl <- exp(lcl + etalcl + iov_cl) * (1 + cov_age_cl * (AGE - 46.5))
    vc <- exp(lvc + etalvc)
    q <- exp(lq) * cov_conmed_baclofen_q^CONMED_BACLOFEN
    vp <- exp(lvp + etalvp)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment ODE system (dosing in mg into central, volumes in L)
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Observation (mg/L) and site-specific combined residual error
    Cc <- central / vc
    propSd <- (1 - STUDY_YONGHE) * propSd_Cc_study1 + STUDY_YONGHE * propSd_Cc_study2
    Cc ~ add(addSd) + prop(propSd)
  })
}
