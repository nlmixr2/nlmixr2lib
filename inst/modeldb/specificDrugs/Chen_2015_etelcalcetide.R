Chen_2015_etelcalcetide <- function() {
  description <- paste(
    "Three-compartment linear population PK model for intact AMG 416",
    "(formerly KAI-4169 / velcalcetide; subsequently assigned the INN",
    "etelcalcetide), an IV calcium-sensing receptor agonist, in adults with",
    "chronic kidney disease and secondary hyperparathyroidism receiving",
    "thrice-weekly hemodialysis (Chen 2015). Includes an additive",
    "hemodialysis clearance arm (CLHD = 22.2 L/h) gated on during active",
    "dialysis sessions by the time-varying binary indicator",
    "RRT_HEMODIAL_ACTIVE, alongside low intrinsic systemic clearance",
    "(CL = 0.564 L/h), shallow and deep peripheral compartments (total",
    "Vss = 624.6 L), and correlated IIV on CL and V1 (R = 0.60). No",
    "demographic, hepatic, disease-marker, or concomitant-medication",
    "covariates were retained."
  )
  reference <- paste(
    "Chen P, Melhem M, Xiao J, Kuchimanchi M, Perez Ruixo JJ.",
    "Population Pharmacokinetics Analysis of AMG 416, an Allosteric",
    "Activator of the Calcium-Sensing Receptor, in Subjects With",
    "Secondary Hyperparathyroidism Receiving Hemodialysis.",
    "J Clin Pharmacol. 2015;55(6):620-628. doi:10.1002/jcph.460.",
    "AMG 416 (formerly KAI-4169 / velcalcetide) was subsequently",
    "assigned the INN etelcalcetide."
  )
  vignette <- "Chen_2015_etelcalcetide"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    RRT_HEMODIAL_ACTIVE = list(
      description = "Hemodialysis session currently running",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (off dialysis)",
      notes = paste(
        "Time-varying within subject: 1 during active hemodialysis",
        "sessions, 0 during interdialytic periods (Chen 2015 Equation 1,",
        "page 622: Switch = 1 on dialysis, Switch = 0 off dialysis).",
        "Gates the additive hemodialysis clearance arm cl_hemodialysis.",
        "Clinical studies used thrice-weekly (Monday, Wednesday, Friday)",
        "sessions of approximately 4 h; model-based simulations evaluated",
        "0, 3, and 6 h dialysis durations."
      ),
      source_name = "Switch"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "etelcalcetide",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "etelcalcetide",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "etelcalcetide",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 143,
    n_studies = 3,
    n_observations = 1649,
    age_range = "20-86 years",
    age_median = "55 years",
    weight_range = "52.6-153.7 kg",
    weight_median = "84.7 kg",
    sex_female_pct = 39.2,
    race_ethnicity = c(White = 25.2, Black = 74.1, Asian = 0.7),
    disease_state = paste(
      "chronic kidney disease (CKD) with secondary hyperparathyroidism",
      "(SHPT) receiving thrice-weekly hemodialysis"
    ),
    dose_range = paste(
      "2.5-60 mg IV bolus at the end of hemodialysis during rinseback",
      "(single dose 5-60 mg; fixed 5-10 mg TIW for 2-4 weeks; titrated",
      "2.5-20 mg TIW for 12 weeks)"
    ),
    dialysis = "thrice-weekly (Monday, Wednesday, Friday) hemodialysis, ~4 h (3-4 h) per session",
    notes = paste(
      "Pooled analysis of 1 phase I study (20130139 / KAI-4169-002 /",
      "NCT01134562) and 2 phase II studies (20120330 / KAI-4169-003 /",
      "NCT01254565 and 20120331 / KAI-4169-005 / NCT01414114), totaling",
      "143 subjects (87 male, 56 female) and 1,649 intact AMG 416 plasma",
      "concentrations (LC-MS/MS range 0.2-100 ng/mL). Demographics from",
      "Results (page 623) and study summaries from Table 1 (page 621)."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Structural PK parameters (Chen 2015 Table 2, page 624).
    # ------------------------------------------------------------------
    lcl <- log(0.564); label("Systemic plasma clearance off dialysis (L/h)") # Table 2, p. 624: CL = 0.564 L/h (RSE 14.0%; bootstrap mean 0.545, 95% CI 0.332-0.756)
    lvc <- log(37.6); label("Central compartment volume of distribution (L)") # Table 2, p. 624: V1 = 37.6 L (RSE 9.16%; bootstrap mean 37.9, 95% CI 31.1-44.8)
    lq <- log(42.1); label("Intercompartmental clearance to shallow peripheral compartment (L/h)") # Table 2, p. 624: Q2 = 42.1 L/h (RSE 15.9%; bootstrap mean 40.6, 95% CI 30.3-51.3)
    lvp <- log(105); label("Shallow peripheral compartment volume of distribution (L)") # Table 2, p. 624: V2 = 105 L (RSE 6.30%; bootstrap mean 110, 95% CI 87.7-135)
    lq2 <- log(4.83); label("Intercompartmental clearance to deep peripheral compartment (L/h)") # Table 2, p. 624: Q3 = 4.83 L/h (RSE 20.3%; bootstrap mean 4.61, 95% CI 3.28-6.33)
    lvp2 <- log(482); label("Deep peripheral compartment volume of distribution (L)") # Table 2, p. 624: V3 = 482 L (RSE 8.66%; bootstrap mean 500, 95% CI 424-581)
    lcl_hemodialysis <- log(22.2); label("Additive hemodialysis clearance during active dialysis session (L/h)") # Table 2, p. 624: CLHD = 22.2 L/h (RSE 7.6%; bootstrap mean 22.6, 95% CI 15.5-30.3)

    # ------------------------------------------------------------------
    # Interindividual variability (Chen 2015 Table 2, page 624).
    # Table 2 reports log-normal IIV as %CV; converted to internal
    # variance scale via omega^2 = log(CV^2 + 1).
    # Covariance(CL, V1) = R * sqrt(var_CL * var_V1) using Table 2
    # R = 0.60 (RSE 32.5%; bootstrap mean 0.613, 95% CI 0.496-0.707).
    # IIV on V2 and CLHD were fixed to 0 (Results, page 623).
    # Note: the Abstract prints '0.564 L/h (14.0%CV)' for CL, copying
    # the RSE (14.0%) instead of omega_CL (77% CV in Table 2).
    # ------------------------------------------------------------------
    etalcl + etalvc ~ c(
      0.465556,
      0.243033, 0.352416
    ) # Table 2, p. 624: omega_CL = 77% CV (RSE 28.5%, var = log(0.77^2 + 1)); omega_V1 = 65% CV (RSE 29.5%, var = log(0.65^2 + 1)); correlation R(CL, V1) = 0.60 (RSE 32.5%, cov = 0.60 * sqrt(0.465556 * 0.352416))
    etalq ~ 0.361583 # Table 2, p. 624: omega_Q2 = 66% CV (RSE 27.7%, var = log(0.66^2 + 1))
    etalq2 ~ 0.666151 # Table 2, p. 624: omega_Q3 = 97.3% CV (RSE 26.9%, var = log(0.973^2 + 1))
    etalvp2 ~ 0.233627 # Table 2, p. 624: omega_V3 = 51.3% CV (RSE 22.3%, var = log(0.513^2 + 1))

    # ------------------------------------------------------------------
    # Residual variability (Chen 2015 Table 2, page 624; Methods, p. 622).
    # Fitted as combined proportional + additive error under natural
    # log-transform-both-sides (LTBS). The source gives no weight
    # expression; the usual form is assumed, with log-scale SD
    # sqrt(expSd^2 + addSd^2 / Cc^2), i.e. lnorm(expSd) + pow(addSd, -1).
    # ------------------------------------------------------------------
    expSd <- 0.312; label("Residual SD on the log scale, proportional part (unitless)") # Table 2, p. 624: sigma_Prop = 31.2% CV (RSE 0.9%; bootstrap mean 30.9%, 95% CI 26.8-34.8%)
    powExp <- fixed(-1); label("Exponent of the additive arm of the log-scale residual SD (unitless)")
    addSd <- 1.98; label("Additive residual error SD (ng/mL)") # Table 2, p. 624: sigma_Add = 1.98 SD (RSE 13%; bootstrap mean 1.78, 95% CI 0.0198-3.52)
  })

  model({
    # 1. Individual PK parameters (IIV on V2 and CLHD fixed to 0).
    cl_hemodialysis <- exp(lcl_hemodialysis)

    # Assign the gated sum directly to `cl` so rxode2 honors the
    # time-varying RRT_HEMODIAL_ACTIVE switch in all solver paths
    # (see test-modeldb-active-gate.R).
    cl <- exp(lcl + etalcl) + RRT_HEMODIAL_ACTIVE * cl_hemodialysis
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp)
    q2 <- exp(lq2 + etalq2)
    vp2 <- exp(lvp2 + etalvp2)

    # 2. Micro-constants (Chen 2015, page 622).
    # kel = (CL + Switch * CLHD) / V1 = kel_intrinsic + Switch * kel_HD.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # 3. Three-compartment ODE system (Chen 2015 Equations 1-3, page 622).
    d/dt(central) <- -(k12 + k13 + kel) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # 4. Observation in ng/mL (dose mg / volume L = mg/L; * 1000 = ng/mL).
    Cc <- 1000 * central / vc
    Cc ~ lnorm(expSd) + pow(addSd, powExp)
  })
}
