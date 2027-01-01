Jamois_2021_rituximab <- function() {
  description <- "Two-compartment population PK model of intravenous and subcutaneous rituximab in adults with follicular lymphoma (FL) from the SABRINA phase III trial; first-order subcutaneous absorption with bioavailability, total linear-plus-time-varying clearance cl_exp_inf + cl_exp_component * exp(-cl_exp_kdes * time), plus an additional nonlinear target-mediated elimination route through a depletable non-renewable target compartment (target(0) = 1, drug loss vmax * target * central, target depletion kirrev * Cc * target). Covariates are body surface area on clearances and volumes, age on central volume and (above 60 years) subcutaneous absorption rate, baseline tumor size on time-dependent clearance and its decay rate, and baseline B-cell count (above 74 cells/uL) on time-dependent clearance; log-scale residual error whose SD falls with concentration, with IIV on the residual SD (Jamois 2021)."
  reference <- "Jamois C, Gibiansky E, Gibiansky L, Chavanne C, Morcos PN, McIntyre C, Barrett M, Lundberg L, Zharkov A, Boehnke A, Frey N. Quantitative Clinical Pharmacology Supports the Bridging From i.v. Dosing and Approval of s.c. Rituximab in B-Cell Hematological Malignancies. Clin Pharmacol Ther. 2021;110(5):1261-1272. doi:10.1002/cpt.2308"
  vignette <- "Jamois_2021_rituximab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- c("depot", "central")

  # The IIV on the residual-error SD (Table 1 Omega(6,6), Table S2 ETA(6)) has
  # no structural typical-value partner; the residual SD is the
  # concentration-dependent expression built from sdL / sdH / sd50 in model().
  paper_specific_etas <- c("etaRUV")

  compartmentData <- list(
    depot = list(analyte = "rituximab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rituximab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "rituximab", units = "mg", specimen = "serum", verified = TRUE),
    target = list(
      analyte = "non-renewable CD20 target pool",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Reference 1.9 m^2 (Supplementary Table S2: CLBSA = (BSA/1.9)**THETA(13), VBSA = (BSA/1.9)**THETA(14); Table S3). Power exponent 1.54 shared by CL_inf, CL_T, and Q (Table 1 theta13), and 1.25 shared by VC and VP (Table 1 theta14). The BSA formula is not stated in the paper.",
      source_name = "BSA"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Reference 60 years (Supplementary Table S2 and Table S3). Power exponent 0.211 on VC across the full age range as (AGE/60)^theta11 (Table 1 theta11). Power exponent -2.40 on subcutaneous absorption rate ka only above 60 years: (max(AGE, 60)/60)^theta12 (Table S2: AGE1 = AGE; IF(AGE.LT.60) AGE1=60; Table 1 theta12; Table S3 shows 0% effect for age <= 60 years and -49.9% at 80 years).",
      source_name = "AGE"
    ),
    TUMSZ = list(
      description = "Baseline tumor size (sum of products of perpendicular diameters)",
      units = "mm^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline value, source column BSIZ in mm^2 (median 4420, range 165-76,400, 2.5th-97.5th percentile 477-29,500 mm^2; Tables S3 and S4). Reference 4420 mm^2 (Supplementary Table S2). Power exponent -0.424 on k_des (Table 1 theta18) and 0.355 on CL_T (Table 1 theta19). Supply a positive observed or imputed value (e.g. 4420 mm^2).",
      source_name = "BSIZ"
    ),
    BLBCELL = list(
      description = "Baseline peripheral B-cell count",
      units = "cells/uL",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline value, source column BBCE reported in 10^6/L which equals cells/uL (median 74, range 3-36,300, 97.5th percentile 9610 cells/uL; Tables S3 and S4). Reference threshold 74 cells/uL: power exponent 0.683 on CL_T applies only above 74 cells/uL as max(1, BLBCELL/74)^theta20 (Supplementary Table S2: BBCER = 1; IF(FLGBCE.EQ.0.AND.BBCE.GT.74) BBCER = BBCE/74; Table 1 theta20; Table S3 shows 0% effect for BBCE <= 74). The library model has no missing-value flag; supply an observed value or <= 74 for the reference level.",
      source_name = "BBCE"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Included in the analysis dataset (Table S2 $PROBLEM) but BSA was retained as the body-size descriptor in the final FL PopPK model."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Included in the analysis dataset (Table S2 $PROBLEM) and not retained in the final FL PopPK model."
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Included in the analysis dataset (Table S2 $PROBLEM) and not retained in the final FL PopPK model."
    ),
    WBC = list(
      description = "Baseline white blood cell count",
      units = "10^9 cells/L",
      type = "continuous",
      notes = "Evaluated during covariate model development (Methods 'PK analysis'; Table S2 $PROBLEM) and excluded from the final FL PopPK model."
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Source column BALB; evaluated during covariate model development (Methods 'PK analysis'; Table S2 $PROBLEM) and excluded from the final FL PopPK model."
    ),
    ADA_POS = list(
      description = "Anti-drug antibody status",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (negative)",
      notes = "Source column HAHA; evaluated during covariate model development (Methods 'PK analysis'; Table S2 $PROBLEM) and not retained in the final FL PopPK model (two IV patients with low C7 Ctrough were ADA-positive; Results and Table S4)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 399L,
    n_studies = 1L,
    n_observations = 8163L,
    age_range = "2.5th-97.5th percentile 33-80 years (reference 60 years; Table S3)",
    bsa_range = "2.5th-97.5th percentile 1.44-2.26 m^2 (reference 1.9 m^2; Table S3); tertiles < 1.73, 1.73-1.92, > 1.92 m^2 (Table 2)",
    bcell_summary = "Baseline peripheral B-cell count (BBCE) median 74 (range 3-36,300; 97.5th percentile 9610) x 10^6/L (= cells/uL) (Tables S3 and S4)",
    tumor_size_summary = "Baseline tumor size (BSIZ) median 4420 (range 165-76,400; 2.5th-97.5th percentile 477-29,500) mm^2 (Tables S3 and S4)",
    disease_state = "Previously untreated follicular lymphoma (FL) treated with rituximab plus CHOP or CVP induction chemotherapy followed by maintenance in responders (SABRINA stages 1 and 2).",
    dose_range = "Induction: 375 mg/m^2 IV Q3W for 8 cycles (21-day cycles), or 375 mg/m^2 IV in cycle 1 followed by fixed-dose 1400 mg SC Q3W in cycles 2-8. Maintenance (responders): 375 mg/m^2 IV or 1400 mg SC Q8W (every 2 months) for up to 2 years (Table S1).",
    regions = "International multicentre phase III trial",
    studies = "SABRINA (BO25334, phase III, stages 1 and 2; 399 patients with >= 1 quantifiable rituximab serum concentration: 196 received >= 1 SC dose and 203 received IV only; all received cycle 1 IV).",
    notes = "Sex distribution, race/ethnicity, and body-weight range were not separately tabulated for the 399-patient FL PopPK subset in Jamois 2021. The earlier phase Ib SparkThera FL PopPK model was re-evaluated with SABRINA stages 1 and 2 data."
  )

  ini({
    # Structural PK parameters (Table 1, final FL PopPK model; Table S2 NONMEM
    # control stream). NONMEM clearances and volumes in mL/day and mL are
    # converted to L/day and L here (divided by 1000). Reference subject:
    # BSA 1.9 m^2, age 60 years, baseline tumor size 4420 mm^2, baseline B-cell
    # count <= 74 cells/uL (Table S2 and Table S3).
    lcl_exp_kdes <- log(0.0745); label("Decay rate constant of time-dependent clearance k_des (1/day)") # Table 1 theta1 k_des = 0.0745 1/day (RSE 8.57%)
    lcl_exp_component <- log(0.398); label("Initial time-dependent clearance CL_T at time 0 (L/day)") # Table 1 theta2 CL_T = 398 mL/day = 0.398 L/day (RSE 11.1%)
    lcl_exp_inf <- log(0.200); label("Time-independent nonspecific clearance CL_inf (L/day)") # Table 1 theta3 CL_inf = 200 mL/day = 0.200 L/day (RSE 1.78%)
    lvc <- log(4.54); label("Central volume of distribution VC (L)") # Table 1 theta4 VC = 4540 mL = 4.54 L (RSE 2.20%)
    lvp <- log(4.27); label("Peripheral volume of distribution VP (L)") # Table 1 theta5 VP = 4270 mL = 4.27 L (RSE 1.61%)
    lq <- log(0.573); label("Intercompartmental clearance Q (L/day)") # Table 1 theta6 Q = 573 mL/day = 0.573 L/day (RSE 3.59%)
    lka <- log(0.344); label("Subcutaneous absorption rate constant ka (1/day)") # Table 1 theta7 ka = 0.344 1/day (RSE 7.17%)
    lfdepot <- log(0.646); label("Absolute subcutaneous bioavailability F_SC (fraction)") # Table 1 theta8 F_SC = 0.646 (RSE 0.992%)
    lkirrev <- log(9.73e-5); label("Second-order depletion rate constant of non-renewable target pool KVmax (mL/ug/day)") # Table 1 theta9 KVmax = 9.73 x 10^-5 (RSE 3.94%); Table S2 KVMAX = THETA(9)/10**5 multiplying A(4)*A(2)/S2 where A(2)/S2 is in ug/mL
    lvmax <- log(0.0187); label("Target-mediated elimination rate constant from central via non-renewable target Vmax (1/day)") # Table 1 theta10 Vmax = 0.0187 1/day (RSE 4.5%)

    # Covariate effects (Table 1; functional forms from Supplementary Table S2
    # and confirmed by Table S3).
    cov_age_vc <- 0.211; label("Power exponent of (AGE/60) on VC (unitless)") # Table 1 theta11 VC,AGE = 0.211 (RSE 23.9%)
    cov_age_ka <- -2.40; label("Power exponent of (max(AGE, 60)/60) on ka (unitless)") # Table 1 theta12 ka,AGE = -2.40 (RSE 22.1%); Table S2 AGE1 = max(AGE, 60)
    cov_bsa_cl_q <- 1.54; label("Power exponent of (BSA/1.9) on CL_inf, CL_T, and Q (unitless)") # Table 1 theta13 CL_BSA = CL_T,BSA = Q_BSA = 1.54 (RSE 8.25%)
    cov_bsa_vc_vp <- 1.25; label("Power exponent of (BSA/1.9) on VC and VP (unitless)") # Table 1 theta14 VC,BSA = VP,BSA = 1.25 (RSE 4.69%)
    cov_tumsz_cl_exp_kdes <- -0.424; label("Power exponent of (TUMSZ/4420) on k_des (unitless)") # Table 1 theta18 k_des,BSIZ = -0.424 (RSE 17.4%)
    cov_tumsz_cl_exp_component <- 0.355; label("Power exponent of (TUMSZ/4420) on CL_T (unitless)") # Table 1 theta19 CL_T,BSIZ = 0.355 (RSE 20.2%)
    cov_blbcell_cl_exp_component <- 0.683; label("Power exponent of max(1, BLBCELL/74) on CL_T (unitless)") # Table 1 theta20 CL_T,B-cell = 0.683 (RSE 12.1%)

    # Residual error (Table 1; Supplementary Methods Eq. 2 and Table S2 $ERROR).
    # Log-scale SD W = (sdL - (sdL - sdH) * Cc / (sd50 + Cc)) * exp(etaRUV),
    # with Sigma(1,1) = 1 FIXED in NONMEM.
    sd_resid_low <- 0.602; label("Log-scale residual SD at low concentrations sigma_L (unitless)") # Table 1 theta15 sigma_L = 0.602 (RSE 6.94%)
    sd_resid_high <- 0.113; label("Log-scale residual SD at high concentrations sigma_H (unitless)") # Table 1 theta16 sigma_H = 0.113 (RSE 3.00%)
    conc_sd_resid_50 <- 4.41; label("Concentration at which the residual SD is (sdl + sdh)/2, sigma_50 (ug/mL)") # Table 1 theta17 sigma_50 = 4.41 ug/mL (RSE 12.6%)

    # Inter-individual variability (Table 1; omega^2 on the log scale, diagonal
    # per Table S2 $OMEGA). Paper reports CV = 100 * sqrt(omega^2).
    etalcl_exp_kdes ~ 1.07 # Table 1 Omega(1,1) k_des = 1.07 (CV 103%, RSE 14.5%, shrinkage 23.1%)
    etalcl_exp_component ~ 2.01 # Table 1 Omega(2,2) CL_T = 2.01 (CV 142%, RSE 11.8%, shrinkage 15.4%)
    etalcl_exp_inf ~ 0.0776 # Table 1 Omega(3,3) CL_inf = 0.0776 (CV 27.9%, RSE 8.07%, shrinkage 3.8%)
    etalvc ~ 0.0662 # Table 1 Omega(4,4) VC = 0.0662 (CV 25.7%, RSE 12.9%, shrinkage 20.4%)
    etalka ~ 0.288 # Table 1 Omega(5,5) ka = 0.288 (CV 53.7%, RSE 17.7%, shrinkage 34.4%)
    etaRUV ~ 0.136 # Table 1 Omega(6,6) residual SD = 0.136 (CV 36.9%, RSE 8.32%, shrinkage 2.5%)
  })

  model({
    # Thresholded covariates (Supplementary Table S2 $PK)
    age_ka <- AGE
    if (AGE < 60) {
      age_ka <- 60
    }
    bbcer <- 1
    if (BLBCELL > 74) {
      bbcer <- BLBCELL / 74
    }

    clbsa <- (BSA / 1.9)^cov_bsa_cl_q
    vbsa <- (BSA / 1.9)^cov_bsa_vc_vp

    # Individual parameters (Supplementary Table S2 $PK)
    cl_exp_kdes <- exp(lcl_exp_kdes + etalcl_exp_kdes) * (TUMSZ / 4420)^cov_tumsz_cl_exp_kdes
    cl_exp_component <- exp(lcl_exp_component + etalcl_exp_component) *
      clbsa * (TUMSZ / 4420)^cov_tumsz_cl_exp_component * bbcer^cov_blbcell_cl_exp_component
    cl_exp_inf <- exp(lcl_exp_inf + etalcl_exp_inf) * clbsa
    vc <- exp(lvc + etalvc) * vbsa * (AGE / 60)^cov_age_vc
    vp <- exp(lvp) * vbsa
    q <- exp(lq) * clbsa
    ka <- exp(lka + etalka) * (age_ka / 60)^cov_age_ka
    fdepot <- exp(lfdepot)
    kirrev <- exp(lkirrev)
    vmax <- exp(lvmax)

    # Time-varying plus time-independent clearance (Supplementary Table S2 $DES)
    # time is time since first rituximab dose, matching NONMEM T.
    cl <- cl_exp_component * exp(-cl_exp_kdes * time) + cl_exp_inf

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Dose in mg and volume in L give serum concentration in ug/mL
    # (NONMEM S2 = V2/1000 with V2 in mL).
    Cc <- central / vc

    # ODE system (Supplementary Table S2 $DES; ADVAN13, 4 compartments)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1 - vmax * target * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(target) <- -kirrev * Cc * target

    # Initial condition for the normalized non-renewable target pool (A_0(4) = 1)
    target(0) <- 1

    # Subcutaneous doses enter depot; intravenous doses enter central.
    f(depot) <- fdepot

    # Log-scale residual error: Y = log(Cc) + W * EPS with EPS ~ N(0, 1).
    w <- (sd_resid_low - (sd_resid_low - sd_resid_high) * Cc / (conc_sd_resid_50 + Cc)) * exp(etaRUV)
    Cc ~ lnorm(w)
  })
}
