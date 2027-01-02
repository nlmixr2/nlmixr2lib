Zhou_2022_cefoperazone <- function() {
  description <- paste(
    "Two-compartment population pharmacokinetic model for intravenous",
    "cefoperazone (co-administered as cefoperazone/sulbactam 2:1) in adult",
    "patients with hospital-acquired or ventilator-associated pneumonia",
    "(Zhou 2022). Includes a categorical hypertension (high blood pressure)",
    "effect on peripheral distribution volume (V2), inter-individual",
    "variability on CL, V1, and V2, inter-occasion variability on CL, and a",
    "combined additive plus study-site-specific proportional residual error",
    "model."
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
    DIS_HYPERT = list(
      description = "Hypertension (high blood pressure) comorbidity indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no hypertension / high blood pressure)",
      notes = paste(
        "1 = patient with hypertension (high blood pressure), 0 = no",
        "hypertension. Multiplies peripheral volume V2 by 1.44 (Table 2:",
        "gamma_High BP on V2 = 1.44; Section 4.6 power form TVP * theta^Cov;",
        "Table S2 defines 1 = yes, 0 = no). Present in 13/54 (24%) patients",
        "(Table 1)."
      ),
      source_name = "High BP"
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
        "= 0.184^2); OCC = 1 throughout simulates a single occasion, and OCC =",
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
        "sigma_Study in Huashan = 0.234 vs sigma_Study in Yonghe = 0.102;",
        "Delta OFV = -25.1, p < 0.001 in Section 2.3). Subject-level",
        "time-fixed indicator for the two centers in ChiCTR-OPN-16008848."
      ),
      source_name = "Study in Huashan / Study in Yonghe"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "cefoperazone",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "cefoperazone",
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
    age_median = "46.5 years (from sulbactam CL equation in Table 2)",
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
    dose_range = "2 g cefoperazone (as 3 g cefoperazone/sulbactam 2:1 IV infusion over 1.5-2 h) q6h, q8h, or q12h for 7-14 days",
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
    # Structural PK parameters (Table 2, Cefoperazone Estimate column)
    lcl <- log(4.45)
    label("Clearance (L/h)") # Table 2: CL = 4.45 L/h (RSE 4.02%; bootstrap 4.45, RSE 4.00%)
    lvc <- log(7.97)
    label("Central volume of distribution (L)") # Table 2: V1 = 7.97 L (RSE 29.4%; bootstrap 8.34, RSE 11.7%)
    lq <- log(12.03)
    label("Intercompartmental clearance (L/h)") # Table 2: Q = 12.03 L/h (RSE 49.8%; bootstrap 11.05, RSE 18.4%; bottom summary row rounds to 12.0)
    lvp <- log(9.03)
    label("Peripheral volume of distribution (L)") # Table 2: V2 = 9.03 L (RSE 19.4%; bootstrap 8.76, RSE 10.5%)

    # Covariate effect (Table 2, Cefoperazone)
    cov_dis_hypert_vp <- 1.44
    label("Multiplicative effect of hypertension on peripheral volume V2 (unitless)") # Table 2: gamma_High BP on V2 = 1.44 (RSE 13.4%; bootstrap 1.44, RSE 14.2%)

    # Inter-individual variability -- Section 4.6 defines eta ~ N(0, omega^2),
    # and Table 2 reports unsquared omega (SD on the log scale), so variances are omega^2.
    etalcl ~ 0.051076 # Table 2: omega_CL = 0.226 (RSE 18.5%); variance = 0.226^2 = 0.051076
    etalvc ~ 0.200704 # Table 2: omega_V1 = 0.448 (RSE 24.3%); variance = 0.448^2 = 0.200704
    etalvp ~ 0.113569 # Table 2: omega_V2 = 0.337 (RSE 14.2%); variance = 0.337^2 = 0.113569

    # Inter-occasion variability on CL -- Section 4.6 defines kappa ~ N(0, pi^2),
    # and Table 2 reports unsquared pi_CL = 0.184 (SD), so variance = 0.184^2 = 0.033856.
    # Occasions 2 and 3 share the occasion-1 variance (NONMEM SAME).
    etaiov_cl_1 ~ 0.033856 # Table 2: pi_CL = 0.184 (RSE 21.2%); variance = 0.184^2 = 0.033856; occasion 1
    etaiov_cl_2 ~ fixed(0.033856) # Table 2: pi_CL shared variance across occasions (NONMEM SAME); occasion 2
    etaiov_cl_3 ~ fixed(0.033856) # Table 2: pi_CL shared variance across occasions (NONMEM SAME); occasion 3

    # Residual error -- Section 4.6 defines eps ~ N(0, sigma^2) and Table 2 reports unsquared sigma (SD).
    propSd_Cc_study1 <- 0.234
    label("Proportional residual error SD at Huashan Hospital (fraction)") # Table 2: sigma_Study in Huashan = 0.234 (RSE 15.6%; bootstrap 0.231, RSE 18.0%)
    propSd_Cc_study2 <- 0.102
    label("Proportional residual error SD at Yonghe Branch Hospital (fraction)") # Table 2: sigma_Study in Yonghe = 0.102 (RSE 7.72%; bootstrap 0.102, RSE 7.62%)
    addSd <- 1.41
    label("Additive residual error SD (mg/L)") # Table 2: sigma_add = 1.41 (RSE 36.1%; bootstrap 1.29, RSE 26.0%)
  })

  model({
    # 1. Occasion indicators for IOV on CL
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2 + oc3 * etaiov_cl_3

    # 2. Individual PK parameters
    cl <- exp(lcl + etalcl + iov_cl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp) * cov_dis_hypert_vp^DIS_HYPERT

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
