Tran_2026_cis43ls <- function() {
  description <- "Two-compartment population PK model for the long-acting anti-PfCSP monoclonal antibody CIS43LS after a single 30-minute IV infusion in healthy Malian adults exposed to seasonal Plasmodium falciparum transmission, with baseline serum IgG1, age, dose and sex covariates and a Cox-regression protective-efficacy output (Tran 2026)"
  reference <- paste(
    "Tran TM, Hu Z, Kayentao K, Ongoiba A, Jones S, Abla N, Healy SA, Cisse H,",
    "Chang BH, Skinner J, et al. Pharmacokinetics and pharmacodynamics of a",
    "long-acting monoclonal antibody against malaria in African adults.",
    "J Clin Invest. 2026;136(16):e207559. doi:10.1172/jci207559.",
    "Analytic code and rendered analysis: https://github.com/TranLab/CIS43LS-PKPD-Malian-Adults",
    "(commit 88339ff).",
    sep = " "
  )
  vignette <- "Tran_2026_cis43ls"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  paper_specific_parameters <- c(
    "ve_lhr0",
    "ve_lhr_slope"
  )

  compartmentData <- list(
    central = list(analyte = "CIS43LS", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "CIS43LS", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight at infusion",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed (weight at infusion). Enters every disposition parameter through the exponential form log(P) = log(P_pop) + beta_P * (WT / 70)^b of Tran 2026 Methods (b = 0.85 for CL and Q, b = 1.0 for Vc and Vp), NOT as a power (WT / 70)^b. P_pop is therefore the value at the limit WT -> 0, not at 70 kg.",
      source_name = "WeightKGDay0"
    ),
    AGE = list(
      description = "Age at enrollment",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters CL as exp(cov_age_cl * (AGE - 18)); 18 years is the minimum age of the efficacy cohort ('centered by subtracting the minimum age', Methods; Supplemental Table 4 min 18; 'standardized_age = AGE - 18' in the authors' code).",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female)",
      notes = "Tran 2026 codes sex as SEXchar with female as the reference category and a male coefficient (Monolix 'beta_Vc_SEXchar_Male'). Applied in model() as exp(cov_sexf_vc * (1 - SEXF)) so the printed female-reference Vc and male coefficient are kept verbatim.",
      source_name = "SEXchar"
    ),
    DOSE_CIS43LS_MGKG = list(
      description = "Administered CIS43LS dose per kg body weight",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per subject; the nominal weight-based dose (10 or 40 mg/kg in the fitted efficacy cohort). Enters Vc linearly on the log scale, exp(cov_dose_vc * DOSE_CIS43LS_MGKG), uncentred (Monolix 'beta_Vc_DOSE_CONT'). Must agree with the dosed amount, amt = DOSE_CIS43LS_MGKG * WT.",
      source_name = "DOSE_CONT"
    ),
    IMMUNOGLOBULIN_G1 = list(
      description = "Baseline serum immunoglobulin G1 (IgG1 subclass) concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline (enrollment) only. The paper reports mg/dL; converted inside model() as IMMUNOGLOBULIN_G1 * 100 and divided by the weighted mean 1166.3314 mg/dL (authors' code), so CL = ... * exp(cov_igg1_cl * IgG1_mgdL / 1166.3314). Total serum IgG was screened separately and not retained.",
      source_name = "IgG1_mgdL"
    )
  )

  covariatesDataExcluded <- list(
    IMMUNOGLOBULIN_G = list(
      description = "Baseline serum total IgG",
      units = "g/L",
      type = "continuous",
      notes = "Screened on CL and Vc in the forward-selection step (Supplemental Figure 3; supporting data sheet Fig.S4a) but not retained; only IgG1 was."
    ),
    HGB = list(
      description = "Hemoglobin",
      units = "g/dL",
      type = "continuous",
      notes = "Screened on CL and Vc (Supplemental Figure 3) but not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 220L,
    n_studies = 1L,
    n_observations = "serum concentrations from the 220 CIS43LS recipients of the efficacy part (11 scheduled samples to day 168)",
    age_range = "18-54 years",
    age_median = "34-35 years (by dose group)",
    weight_range = "43-101 kg",
    weight_median = "62-64 kg (by dose group)",
    sex_female_pct = 44.5,
    race_ethnicity = "Malian (West African) adults",
    disease_state = "Healthy adults in a malaria-endemic area (Kalifabougou and Torodo, Mali), treated with artemether-lumefantrine 7-15 days before dosing; seasonal Plasmodium falciparum exposure during follow-up.",
    dose_range = "Single 10 or 40 mg/kg IV infusion over 30 minutes",
    regions = "Mali",
    notes = "Phase II trial NCT04329104, efficacy part (110 per CIS43LS arm). Baseline serum IgG1 median 1136-1137 mg/dL (range 438-2816). Demographics from Supplemental Table 4. The 18 dose-escalation participants were not part of the PopPK fit."
  )

  ini({
    # Structural parameters. Each typical value is P_pop of Tran 2026 Methods,
    # the value at WT -> 0 in log(P) = log(P_pop) + beta_P * (WT / 70)^b; the
    # 70-kg value is P_pop * exp(beta_P).
    lcl <- log(0.0322); label("Clearance population intercept P_pop, all covariate terms at 0 (L/day)") # Table 1 'CL (mL/day)' SAEM 32.2 (RSE 2.74%)
    lvc <- log(1.64); label("Central volume population intercept P_pop for a female at dose 0 (L)") # Table 1 'Vc (L)' SAEM 1.64 (RSE 2.98%)
    lq <- log(0.2376); label("Intercompartmental clearance population intercept P_pop (L/day)") # Table 1 'Q (mL/day)' SAEM 237.6 (RSE 7.19%)
    lvp <- log(1.28); label("Peripheral volume population intercept P_pop (L)") # Table 1 'Vp (L)' SAEM 1.28 (RSE 1.91%)

    # Weight coefficients beta_P on (WT / 70)^b, estimated in the base model and
    # fixed in the final model (Table 1 footnote A).
    cov_wt_cl <- fixed(0.76); label("Coefficient of (WT/70)^0.85 on log CL (unitless)") # Table 1 'CL: (Weight/70 kg)^0.85' 0.76, fixed
    cov_wt_q <- fixed(1.49); label("Coefficient of (WT/70)^0.85 on log Q (unitless)") # Table 1 'Q: (Weight/70 kg)^0.85' 1.49, fixed
    cov_wt_vc <- fixed(0.50); label("Coefficient of (WT/70)^1.0 on log Vc (unitless)") # Table 1 'Vc: (Weight/70 kg)^1.0' 0.50, fixed
    cov_wt_vp <- fixed(0.94); label("Coefficient of (WT/70)^1.0 on log Vp (unitless)") # Table 1 'Vp: (Weight/70 kg)^1.0' 0.94, fixed

    # Covariate effects (linear on the log scale, Methods covariate equation)
    cov_igg1_cl <- 0.033; label("Coefficient of baseline IgG1 / 1166.3314 mg/dL on log CL (unitless)") # Table 1 'Baseline IgG1 (mg/dL), centered by weighted mean' 0.033 (RSE 57.1%)
    cov_age_cl <- -0.0023; label("Coefficient of (AGE - 18) on log CL (1/year)") # Table 1 'Age at enrollment (years above cohort minimum)' -0.0023 (RSE 37.7%)
    cov_dose_vc <- -0.0028; label("Coefficient of dose on log Vc (kg/mg)") # Table 1 'Vc: Dose' -0.0028 (RSE 29.0%)
    cov_sexf_vc <- 0.070; label("Coefficient of male sex on log Vc; applied as (1 - SEXF) (unitless)") # Table 1 'Sex (male vs. female)' 0.070 (RSE 36.6%)

    # IIV: Monolix omegas are SDs of the log-scale random effects, so variance
    # = omega^2 and covariance = r * omega_i * omega_j. Order CL, Vc, Q, Vp.
    # Table 1: omega CL 0.14, Vc 0.23, Q1 0.79, Vp 0.22; correlations Q-CL 0.25,
    # Vc-CL 0.34, Vp-CL 0.34, Vc-Q -0.55, Vp-Q 0.72, Vp-Vc -0.46.
    etalcl + etalvc + etalq + etalvp ~ c(
      0.0196,
      0.010948, 0.0529,
      0.02765, -0.099935, 0.6241,
      0.010472, -0.023276, 0.125136, 0.0484
    )

    # Residual error
    propSd <- 0.12; label("Proportional residual error (fraction)") # Table 1 'Error model parameters: b' 0.12 (RSE 1.97%)

    # Protective efficacy (Cox regression, PopPK-predicted concentrations, both
    # dose arms pooled): hazard ratio CIS43LS vs placebo = exp(b0 + b1 * log(1 + C)),
    # with C the concentration 7 days before each smear. Coefficients fitted
    # to the deposited Figure 5D (bottom) curve, which they reproduce to 2e-14.
    ve_lhr0 <- fixed(0.5121378518); label("Log hazard ratio of CIS43LS vs placebo at zero concentration (unitless)") # supporting data sheet 'Fig.5d.b': exact fit of log(1 - pe) on log(1 + conc), intercept
    ve_lhr_slope <- fixed(-0.5086085814); label("Slope of the log hazard ratio on log(1 + concentration) (unitless)") # supporting data sheet 'Fig.5d.b': exact fit, slope
  })

  model({
    # Covariate transforms (Tran 2026 Methods; authors' code for the centring constants)
    wt_flow <- (WT / 70)^0.85 # b = 0.85 for flow parameters (Methods)
    wt_vol <- (WT / 70)^1.0 # b = 1.0 for volume parameters (Methods)
    igg1_mgdl <- IMMUNOGLOBULIN_G1 * 100 # g/L -> mg/dL, the paper's unit
    igg1_rel <- igg1_mgdl / 1166.3314 # 'IgG1_over_weighted_mean' (authors' code)
    age_c <- AGE - 18 # minimum age of the efficacy cohort
    sex_male <- 1 - SEXF

    cl <- exp(lcl + cov_wt_cl * wt_flow + cov_igg1_cl * igg1_rel + cov_age_cl * age_c + etalcl)
    q <- exp(lq + cov_wt_q * wt_flow + etalq)
    vc <- exp(lvc + cov_wt_vc * wt_vol + cov_dose_vc * DOSE_CIS43LS_MGKG + cov_sexf_vc * sex_male + etalvc)
    vp <- exp(lvp + cov_wt_vp * wt_vol + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L -> mg/L = ug/mL
    Cc <- central / vc

    # Protective efficacy (percent) at the current serum concentration. In the
    # paper it is paired with the concentration 7 days before each blood smear.
    ve <- 100 * (1 - exp(ve_lhr0 + ve_lhr_slope * log(1 + Cc)))

    Cc ~ prop(propSd)
  })
}
