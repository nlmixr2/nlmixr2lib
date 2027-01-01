Lode_2026_dinutuximabBeta <- function() {
  description <- "Two-compartment population PK model for dinutuximab beta in pediatric and young adult patients with relapsed or refractory high-risk neuroblastoma, with zero-order IV infusion input, exponential time-dependent clearance decline, power-function anti-drug antibody (ADA) titer-mediated clearance, estimated body-weight allometric scaling, and concomitant aldesleukin (IL-2) effects on CL and Vc."
  reference <- "Lode HN, Santulli AR, Van Wart S, Parton T, Buchan P, Rojo IA, Giuliano C, Biondi S, Baumeister H, Ladenstein R. Population Pharmacokinetic Modeling for Dinutuximab Beta in Pediatric Neuroblastoma Patients. Clin Transl Sci. 2026;19(12):e70793. doi:10.1111/cts.70793"
  vignette <- "Lode_2026_dinutuximabBeta"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying by treatment cycle; centered at the PK analysis population median of 18.0 kg for power-function allometric scaling on CL0, Vc, Q, and Vp.",
      source_name = "WTKG"
    ),
    CONMED_ALDESLEUKIN = list(
      description = "Concomitant subcutaneous aldesleukin (IL-2) coadministration status (0 = no, 1 = yes)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant IL-2)",
      notes = "Time-varying by treatment cycle. 68.9% (253/367) of patients received IL-2 cotreatment at any time across cycles (Table S3.3). Enters CL0 as (1 + cov_conmed_aldesleukin_cl * CONMED_ALDESLEUKIN) and Vc as (1 + cov_conmed_aldesleukin_vc * CONMED_ALDESLEUKIN).",
      source_name = "IL2"
    ),
    ADA_TITER = list(
      description = "Time-varying anti-drug antibody (ADA) titer on the log2 reciprocal dilution scale",
      units = "(unitless)",
      type = "continuous",
      negative_value = 0,
      reference_category = NULL,
      notes = "ZERO-ENCODING: ADA-negative records are encoded as 0, and CL_ADA is identically 0 whenever ADA_TITER <= 0 (NONMEM: IF(TITER.GT.0) CLADA = CLADA0*(TITER/7.55)**CLADA_TITER). Defined as log2 of the dilution factor at which the ECLIA bridging assay response equals the titration cut point (Figure S1 and Figure S2 notes), centered at 7.55 (Table 2 note). Imputed by LOCF between ADA sampling times; assumed ADA-negative (0) prior to first ADA measurement or when missing for a subject. Overall 47.7% (175/367) of patients developed ADA.",
      source_name = "TITER"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Patient age",
      units = "year",
      type = "continuous",
      reference_category = NULL,
      notes = "Excluded prior to SCM due to collinearity with body weight (r = 0.882 > 0.6 threshold); no residual EBE trend after weight scaling.",
      source_name = "AGE"
    ),
    BSA = list(
      description = "Body surface area (Mosteller formula)",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Excluded prior to SCM due to collinearity with body weight (r = 0.988 > 0.6 threshold); no residual EBE trend after weight scaling. Used for BSA-based dosing calculations (10 mg/m^2/day or 20 mg/m^2/day).",
      source_name = "BSA"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Excluded prior to SCM due to collinearity with body weight (r = 0.702 > 0.6 threshold); no residual EBE trend after weight scaling.",
      source_name = "BMI"
    ),
    SEXF = list(
      description = "Female sex indicator (0 = male, 1 = female)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Formally tested on CL, Vc, and CLd during SCM forward selection (Table S4 runs 4006, 4008, 4010, 5006, 5008, 5010, 6006, 6008, 6010) and not retained (p > 0.01).",
      source_name = "SEXF"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "dinutuximab beta",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "dinutuximab beta",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 367L,
    n_studies = 4L,
    n_observations = 6470L,
    age_range = "1-27 years",
    age_median = "5 years",
    weight_range = "9.1-75.1 kg",
    weight_median = "18.0 kg",
    height_range = "75-188 cm",
    height_median = "110 cm",
    bmi_range = "11.2-32.1 kg/m^2",
    bmi_median = "15.1 kg/m^2",
    bsa_range = "0.44-1.94 m^2",
    bsa_median = "0.74 m^2",
    sex_female_pct = 38.4,
    disease_state = "relapsed/refractory high-risk neuroblastoma (pediatric and young adult)",
    dose_range = "100 mg/m^2/cycle (10 mg/m^2/day 24-h continuous IV infusion x 10 days or 20 mg/m^2/day 8-h IV infusion x 5 days; dose-finding 100-210 mg/m^2/cycle)",
    co_medication = "IL-2 (aldesleukin) coadministration in 68.9% (253/367) of subjects across cycles; 13-cis-retinoic acid in most protocols",
    immunogenicity = "47.7% (175/367) ADA-positive at any time across cycles (0.545% at baseline)",
    notes = "Pooled data from 4 clinical studies (APN311-201, APN311-202 V1/V2 and V3, APN311-303, APN311-304); 6470 serum samples including 633 (9.78%) BLQ handled with Beal M3. Baseline demographics in Table 1 and Table S3; 32 subjects (8.7%) weighed <= 12 kg."
  )

  ini({
    # Structural PK parameters (reference: WT = 18.0 kg, CONMED_ALDESLEUKIN = 0, ADA_TITER = 0)
    lcl <- log(0.453); label("Baseline nonspecific clearance at 18.0 kg without IL-2 (L/day)") # Table 2, Supplement 4 THETA(1): CL0 = 0.453 L/day (RSE 2.11%)
    lvc <- log(1.27); label("Central volume of distribution at 18.0 kg without IL-2 (L)") # Table 2, Supplement 4 THETA(2): Vc = 1.27 L (RSE 4.36%)
    lq <- log(0.309); label("Distributional clearance at 18.0 kg (L/day)") # Table 2, Supplement 4 THETA(3): CLd = 0.309 L/day (RSE 8.23%)
    lvp <- log(2.64); label("Peripheral volume of distribution at 18.0 kg (L)") # Table 2, Supplement 4 THETA(4): Vp = 2.64 L (RSE 1.56%)

    # Time-dependent nonspecific clearance decline
    lcl_exp_finf <- log(0.467); label("Steady-state clearance as a fraction of baseline CL0 (fraction)") # Table 2: CLSS = 46.7% of CL0 (RSE 8.73%); Supplement 4 THETA(9) = 0.467
    lcl_exp_kdes <- log(0.0381 / 7); label("First-order rate constant for exponential decline of clearance (1/day)") # Table 2, Supplement 4 THETA(10): kdes = 0.0381 week^-1 (RSE 12.2%), converted to 1/day via /7

    # ADA titer-mediated clearance arm
    lcl_ada <- log(0.728); label("ADA-mediated clearance at centering ADA titer 7.55 (L/day)") # Table 2, Supplement 4 THETA(13): CLADA = 0.728 L/day (RSE 6.03%)
    cov_ada_titer_cl_ada <- 2.26; label("Power exponent for ADA titer scaling on CL_ADA (unitless)") # Table 2, Supplement 4 THETA(14): CLADA_TITER = 2.26 (RSE 2.34%)

    # Body-weight allometric scaling exponents (estimated)
    cov_wt_cl <- 0.479; label("Allometric power exponent of body weight on CL0 (unitless)") # Table 2, Supplement 4 THETA(5): 0.479 (RSE 6.73%)
    cov_wt_vc <- 0.834; label("Allometric power exponent of body weight on Vc (unitless)") # Table 2, Supplement 4 THETA(6): 0.834 (RSE 13.2%)
    cov_wt_q <- 0.798; label("Allometric power exponent of body weight on Q (unitless)") # Table 2, Supplement 4 THETA(7): 0.798 (RSE 18.1%)
    cov_wt_vp <- 0.546; label("Allometric power exponent of body weight on Vp (unitless)") # Table 2, Supplement 4 THETA(8): 0.546 (RSE 7.34%)

    # Concomitant aldesleukin (IL-2) covariate effects
    cov_conmed_aldesleukin_cl <- 0.186; label("Proportional shift on CL0 for IL-2 coadministration (fraction)") # Table 2, Supplement 4 THETA(11): 0.186 (RSE 8.36%)
    cov_conmed_aldesleukin_vc <- 0.241; label("Proportional shift on Vc for IL-2 coadministration (fraction)") # Table 2, Supplement 4 THETA(12): 0.241 (RSE 15.7%)

    # Inter-individual variability (diagonal OMEGA matrix; no off-diagonal covariances retained)
    etalcl ~ 0.101 # Table 2, Supplement 4 OMEGA(1,1) = 0.101 (32.6% CV, RSE 8.38%, shrinkage 6.10%)
    etalvc ~ 0.210 # Table 2, Supplement 4 OMEGA(2,2) = 0.210 (48.3% CV, RSE 13.1%, shrinkage 32.3%)
    etalq ~ 0.966 # Table 2, Supplement 4 OMEGA(3,3) = 0.966 (128% CV, RSE 12.1%, shrinkage 18.8%)
    etalcl_ada ~ fixed(1.18) # Table 2, Supplement 4 OMEGA(4,4) = 1.18 (150% CV, per sensitivity analysis Table S4 run 3007e)

    # Residual variability (proportional only; additive SIGMA(2,2) was fixed to 0 in Supplement 4)
    propSd <- sqrt(0.0759); label("Proportional residual error SD (fraction)") # Table 2, Supplement 4 SIGMA(1,1) = 0.0759 (27.6% CV, RSE 0.919%, shrinkage 7.02%)
  })

  model({
    # 1. Individual structural parameters (reference weight 18.0 kg)
    cl0 <- exp(lcl + etalcl) *
      (WT / 18.0)^cov_wt_cl *
      (1 + cov_conmed_aldesleukin_cl * CONMED_ALDESLEUKIN)
    vc <- exp(lvc + etalvc) *
      (WT / 18.0)^cov_wt_vc *
      (1 + cov_conmed_aldesleukin_vc * CONMED_ALDESLEUKIN)
    q <- exp(lq + etalq) * (WT / 18.0)^cov_wt_q
    vp <- exp(lvp) * (WT / 18.0)^cov_wt_vp

    # 2. Time-dependent nonspecific clearance (t = time since first dose in days; first dose at t = 0)
    cl_exp_finf <- exp(lcl_exp_finf)
    cl_exp_kdes <- exp(lcl_exp_kdes)
    cl <- cl0
    if (t > 0) {
      cl <- cl0 * (cl_exp_finf + (1 - cl_exp_finf) * exp(-cl_exp_kdes * t))
    }

    # 3. Time-varying ADA titer-mediated clearance (zero when ADA_TITER <= 0)
    cl_ada0 <- exp(lcl_ada + etalcl_ada)
    cl_ada <- 0
    if (ADA_TITER > 0) {
      cl_ada <- cl_ada0 * (ADA_TITER / 7.55)^cov_ada_titer_cl_ada
    }

    # 4. Micro-constants
    kel <- (cl + cl_ada) / vc
    k12 <- q / vc
    k21 <- q / vp

    # 5. ODE system
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 6. Observation and residual error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
