Gibiansky_2021_ocrelizumab <- function() {
  description <- "Two-compartment population PK model of intravenous ocrelizumab in adults with relapsing multiple sclerosis (externally evaluated in primary progressive MS); total clearance is a time-independent component cl_exp_inf plus a time-dependent component cl_exp_component * exp(-cl_exp_kdes * time) that decays with time on treatment and restarts at a lower value at the start of the Phase II open-label extension. Body weight on all clearances and volumes, sex on the central volume, baseline CD19+ B-cell count on cl_exp_inf; log-scale residual error with a separate SD within 1 day after a dose (Gibiansky 2021)."
  reference <- "Gibiansky E, Petry C, Mercier F, Guenther A, Herman A, Kappos L, Hauser S, Yamamoto Y, Wang Q, Model F, Kletzl H. Ocrelizumab in relapsing and primary progressive multiple sclerosis: Pharmacokinetic and pharmacodynamic analyses of OPERA I, OPERA II and ORATORIO. Br J Clin Pharmacol. 2021;87(6):2511-2520. doi:10.1111/bcp.14658"
  vignette <- "Gibiansky_2021_ocrelizumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- "central"

  compartmentData <- list(
    central = list(analyte = "ocrelizumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "ocrelizumab", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Reference 75 kg (Table 3 footnote a). Power exponents 0.684 on CL_inf, 0.397 on V1, 0.853 on V2, 0.75 (fixed) on Q and 0.981 on the time-dependent clearance CL_T0 (Table 3 theta8-theta12). Cohort mean 74.8 kg (SD 17.9) in RMS; 2.5th-97.5th percentiles 48.5-116 kg (Table 4).",
      source_name = "WT"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female)",
      notes = "The paper's reference patient is female (Results). V1 is multiplied by 1.12 in males (Table 3 theta13 'V1,Male'; Table 4 +11.7%), applied here as cov_sex_vc^(1 - SEXF).",
      source_name = "SEX"
    ),
    BLBCELL = list(
      description = "Baseline CD19+ B-cell count in blood",
      units = "cells/uL",
      type = "continuous",
      reference_category = NULL,
      notes = "Source column BCD19 in 10^9 cells/L (1 x 10^9/L = 1000 cells/uL); reference 0.225 x 10^9/L = 225 cells/uL (Table 3 footnote c). Effect on CL_inf with coefficient 0.0403 (Table 3 theta14, printed 'VLinf,BCD19'). Footnote c calls it a power coefficient, but Table 4 is reproduced only by the linear form CL_inf * (1 + 0.0403 * (BLBCELL/225 - 1)): -2.7% at 71.5 cells/uL and +6.7% at 598 cells/uL, against -4.5% and +4.0% for the power form; the linear form is used. Cohort mean 245 cells/uL (SD 136) in RMS.",
      source_name = "BCD19"
    ),
    STUDY_WA21493_OLE = list(
      description = "Phase II study WA21493 open-label-extension indicator (1 = record from the OLE period of WA21493, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (all other records)",
      notes = "Selects the initial time-dependent clearance at the start of the WA21493 OLE (CLT02 = 0.0199 L/day) in place of the value at the start of treatment (CLT0 = 0.0489 L/day). In the source data set time was reset to zero at the start of the OLE, which followed a variable treatment-free period with partial B-cell recovery (Table 2 run 103 and Table 3 footnotes). The model's time-dependent clearance uses the solver time, so an OLE subject must be simulated with time = 0 at the first OLE dose. Set 0 for new simulations of treatment-naive patients.",
      source_name = "study 21493 Part 2"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Included in the full covariate model screen (Methods) but not retained; PK was independent of age (Results)."
    ),
    RACE_WHITE = list(
      description = "Race (White vs other)",
      units = "(binary)",
      type = "binary",
      notes = "Race and ethnicity were tested on CL_inf and V1 in the full model (Table 2 run 130) and removed (runs 131-132); 'Ethnicity and race had no impact on PK' (Results)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 941L,
    n_studies = 3L,
    n_observations = 4901L,
    age_mean = "37.3 years (SD 9.17) in RMS; 44.6 years (SD 7.85) in PPMS",
    weight_mean = "74.8 kg (SD 17.9) in RMS; 72.4 kg (SD 17.2) in PPMS",
    weight_range = "48.5-116 kg (2.5th-97.5th percentiles, RMS; Table 4)",
    sex_female_pct = NA_real_,
    disease_state = "Relapsing multiple sclerosis (model development: Phase II WA21493 in RRMS, Phase III OPERA I WA21092 and OPERA II WA21093 in RMS); primary progressive MS (ORATORIO WA25046, 482 patients, 4340 samples) used for external evaluation only.",
    dose_range = "600 mg IV every 24 weeks (first dose as 2 x 300 mg 14 days apart); Phase II also 2 x 1000 mg then 1000 mg every 24 weeks before switching to 600 mg",
    regions = "International multicentre trials",
    baseline_bcell = "Baseline CD19+ B-cell count 0.245 x 10^9/L (SD 0.136) in RMS, 0.232 x 10^9/L (SD 0.148) in PPMS",
    notes = "4901 quantifiable serum samples from 941 RMS patients (Phase II 159, OPERA I 393, OPERA II 389). 739 RMS samples (13%) below the 250 ng/mL LLOQ were excluded. Sex distribution is not reported in the paper."
  )

  ini({
    # Final covariate model (run 133), Table 3. Reference patient: female,
    # 75 kg, baseline B-cell count 0.225 x 10^9/L (Results).
    lcl_exp_inf <- log(0.17); label("Time-independent clearance CL_inf (L/day)") # Table 3 theta1 CLinf = 0.17 L/d
    lvc <- log(2.78); label("Central volume of distribution V1 (L)") # Table 3 theta2 V1 = 2.78 L
    lvp <- log(2.68); label("Peripheral volume of distribution V2 (L)") # Table 3 theta3 V2 = 2.68 L
    lq <- log(0.294); label("Intercompartmental clearance Q (L/day)") # Table 3 theta4 Q = 0.294 L/d
    # kdes is reported per year; 1.11 / 365.25 per day (half-life 0.624 y = 32.6 weeks,
    # matching the Results 'declined with a half-life of 33 weeks').
    lcl_exp_kdes <- log(1.11 / 365.25); label("Decay rate constant of the time-dependent clearance kdes (1/day)") # Table 3 theta5 kdes = 1.11 1/y
    lcl_exp_component_start <- log(0.0489); label("Initial time-dependent clearance CL_T0 at the start of treatment (L/day)") # Table 3 theta6 CLT0 = 0.0489 L/d
    lcl_exp_component_ole <- log(0.0199); label("Initial time-dependent clearance CL_T02 at the start of the WA21493 open-label extension (L/day)") # Table 3 theta7 CLT02 = 0.0199 L/d

    # Covariate effects (Table 3; power models with reference 75 kg)
    cov_wt_cl_exp_inf <- 0.684; label("Power exponent of (WT/75) on CL_inf (unitless)") # Table 3 theta8 CLinf,WT = 0.684
    cov_wt_vc <- 0.397; label("Power exponent of (WT/75) on V1 (unitless)") # Table 3 theta9 V1,WT = 0.397
    cov_wt_vp <- 0.853; label("Power exponent of (WT/75) on V2 (unitless)") # Table 3 theta10 V2,WT = 0.853
    cov_wt_q <- fixed(0.75); label("Power exponent of (WT/75) on Q (unitless)") # Table 3 theta11 Q,WT = 0.75 fix
    cov_wt_cl_exp_component <- 0.981; label("Power exponent of (WT/75) on the time-dependent clearance CL_T0 (unitless)") # Table 3 theta12 CLT0,WT = 0.981
    cov_sex_vc <- 1.12; label("Multiplicative factor on V1 for males vs females (unitless)") # Table 3 theta13 V1,Male = 1.12
    cov_blbcell_cl_exp_inf <- 0.0403; label("Coefficient of (BLBCELL/225 - 1) on CL_inf (unitless)") # Table 3 theta14 'VLinf,BCD19' = 0.0403 (form from Table 4)

    # Inter-individual variability (Table 3; omega^2, log-normal). No IIV on V2
    # (Table 2 run 105) or on kdes.
    etalcl_exp_inf + etalvc ~ c(0.0535, 0.026, 0.0453) # Table 3 Omega(1,1) = 0.0535, Omega(1,2) = 0.026, Omega(2,2) = 0.0453
    etalq ~ 0.239 # Table 3 Omega(3,3) = 0.239 (CV 48.9%)
    etalcl_exp_component ~ 0.125 # Table 3 Omega(4,4) CLT0 = 0.125 (CV 35.4%)

    # Residual error: exponential (additive on the log scale, Table 2 run 102),
    # separate variances for time after dose <= 1 day and > 1 day (run 107).
    expSd_early <- 0.18601; label("Log-scale residual SD, time after dose <= 1 day (unitless)") # Table 3 Sigma(1,1) = 0.0346; sqrt = 0.186
    expSd_late <- 0.22068; label("Log-scale residual SD, time after dose > 1 day (unitless)") # Table 3 Sigma(2,2) = 0.0487; sqrt = 0.221
  })

  model({
    # Individual parameters (Table 3 footnotes a-c)
    cl_exp_inf <- exp(lcl_exp_inf + etalcl_exp_inf) * (WT / 75)^cov_wt_cl_exp_inf *
      (1 + cov_blbcell_cl_exp_inf * (BLBCELL / 225 - 1))
    vc <- exp(lvc + etalvc) * (WT / 75)^cov_wt_vc * cov_sex_vc^(1 - SEXF)
    vp <- exp(lvp) * (WT / 75)^cov_wt_vp
    q <- exp(lq + etalq) * (WT / 75)^cov_wt_q
    cl_exp_kdes <- exp(lcl_exp_kdes)

    # CLT0 at the start of treatment, or CLT02 at the start of the WA21493 OLE;
    # the weight effect and IIV of CLT0 are applied to both.
    cl_exp_component <- exp(
      lcl_exp_component_start * (1 - STUDY_WA21493_OLE) +
        lcl_exp_component_ole * STUDY_WA21493_OLE +
        etalcl_exp_component
    ) *
      (WT / 75)^cov_wt_cl_exp_component

    # Total clearance (Table 2 run 103: CLt = CLT0 * exp(-kdes * t)); time is
    # the time since the first dose (since the first OLE dose for the WA21493 OLE).
    cl <- cl_exp_inf + cl_exp_component * exp(-cl_exp_kdes * time)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg and volume in L give mg/L = ug/mL
    Cc <- central / vc

    early_flag <- tad() <= 1
    expSdTad <- expSd_early * early_flag + expSd_late * (1 - early_flag)
    Cc ~ lnorm(expSdTad)
  })
}
