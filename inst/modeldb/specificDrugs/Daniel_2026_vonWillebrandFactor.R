Daniel_2026_vonWillebrandFactor <- function() {
  description <- paste(
    "Joint semi-mechanistic population PK/PD model for high-purity",
    "plasma-derived von Willebrand factor (pdVWF; Wilfactin) in patients with",
    "von Willebrand disease (VWD) treated around surgery, from Daniel 2026.",
    "VWF antigen (VWF:Ag) follows a one-compartment model with zero-order",
    "endogenous synthesis (set by the baseline level and the clearance) and",
    "first-order clearance; VWF activity (VWF:Act, platelet-binding GPIbM",
    "assay) is a proportional fraction R_VWF of VWF:Ag. Factor VIII activity",
    "(FVIII:C) is a second one-compartment analyte with zero-order endogenous",
    "synthesis and optional intravenous recombinant FVIII doses, whose",
    "clearance is inhibited by the exogenous rise of VWF:Ag above its baseline",
    "through 1 - Imax * dVWF / (IC50 + dVWF) (Imax fixed at 1). Covariates:",
    "VWF propeptide and age (power) on the VWF:Ag baseline, body weight",
    "(power) on the VWF:Ag volume, blood group O on VWF:Ag clearance, VWD type",
    "2N or 3 on IC50, and VWD type 2A/2B/2M on R_VWF. Fitted in Monolix",
    "2023R1 to 74 patients (99 surgeries)."
  )
  reference <- paste(
    "Daniel MY, Rauch A, Paris C, Jeanpierre E, Goudemand J, Marichez C,",
    "Pradines B, Zawadzki C, Dupont A, Denis CV, Lenting PJ, Susen S,",
    "Delavenne X.",
    "Modeling response to high-purity von Willebrand factor: toward tailored",
    "dosing during surgery in von Willebrand disease.",
    "Blood Adv. 2026;10(3):903-914.",
    "doi:10.1182/bloodadvances.2025017898.",
    sep = " "
  )
  vignette <- "Daniel_2026_vonWillebrandFactor"

  units <- list(
    time = "h",
    dosing = "IU (pdVWF into central; recombinant FVIII into central_fviii)",
    concentration = "IU/mL (VWF:Ag, VWF:Act and FVIII:C activity)"
  )
  dosing <- c("central", "central_fviii")

  paper_specific_parameters <- c("cov_dis_vwd_2a_2b_2m_cal_slope_vwfact")

  compartmentData <- list(
    central = list(
      analyte = "von Willebrand factor antigen",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    central_fviii = list(
      analyte = "factor VIII activity",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight at the time of surgery.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on the VWF:Ag volume of distribution,",
        "(WT/65)^0.76, centred on the cohort median of 65 kg (Table 1;",
        "Methods: continuous covariates were log-transformed and scaled to",
        "the median). Range 10-108 kg."
      ),
      source_name = "Bodyweight"
    ),
    AGE = list(
      description = "Age at the time of surgery.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on the VWF:Ag baseline, (AGE/40)^0.29, centred on the",
        "cohort median of 40 years (Table 1). Range 2-86 years."
      ),
      source_name = "Age"
    ),
    BLOOD_GROUP_O = list(
      description = "ABO blood group O indicator (1 = O, 0 = A, B or AB).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-O blood group)",
      notes = paste(
        "exp(0.74) = 2.10-fold VWF:Ag clearance in blood group O (Table 2:",
        "74.2 vs 157.6 mL/h)."
      ),
      source_name = "Blood group"
    ),
    VWF_PROPEPTIDE = list(
      description = "Historical plasma von Willebrand factor propeptide (VWFpp) level.",
      units = "IU/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on the VWF:Ag baseline, (VWF_PROPEPTIDE/46)^0.24,",
        "centred on the cohort median of 46 IU/dL (Table 1; range 0-136).",
        "A value of 0 gives a zero VWF:Ag baseline; supply a small positive",
        "value (e.g. the assay limit) for type 3 patients with undetectable",
        "VWFpp."
      ),
      source_name = "VWFpp"
    ),
    DIS_VWD_2N_3 = list(
      description = "VWD type 2N or type 3 indicator (1 = type 2N or 3, 0 = type 1 or 2A/2B/2M).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (VWD type 1, 2A, 2B or 2M)",
      notes = paste(
        "exp(-0.77) = 0.46-fold IC50 of the VWF:Ag inhibition of FVIII:C",
        "clearance (Table 2 covariate block; Results)."
      ),
      source_name = "VWD type (2N, 3)"
    ),
    DIS_VWD_2A_2B_2M = list(
      description = "VWD type 2A, 2B or 2M indicator (1 = type 2A, 2B or 2M, 0 = type 1, 2N or 3).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (VWD type 1, 2N or 3)",
      notes = paste(
        "exp(-0.36) = 0.70-fold VWF:Act/VWF:Ag ratio R_VWF (0.42 vs 0.61;",
        "Table 2)."
      ),
      source_name = "VWD type (2A/B/M)"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male).",
      units = "(binary)",
      type = "binary",
      notes = "Screened in the stepwise covariate analysis; not retained (Results)."
    ),
    BMI = list(
      description = "Body mass index.",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened in the stepwise covariate analysis; not retained (Results)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 74L,
    n_studies = 1L,
    age_range = "2-86 years",
    age_median = "40 years",
    weight_range = "10-108 kg",
    weight_median = "65 kg",
    sex_female_pct = 66,
    disease_state = paste(
      "Von Willebrand disease undergoing surgery: type 1 10 (14 %), 2A 10",
      "(14 %), 2B 16 (22 %), 2C 1 (1 %), 2M 25 (34 %), 2N 6 (8 %), 3 7 (9 %)"
    ),
    dose_range = paste(
      "Perioperative high-purity pdVWF (Wilfactin), total 170 (38.9-635.7)",
      "IU/kg per surgery over 4 (1-12) doses; 15 patients also received a",
      "single preoperative FVIII bolus of 31.1 (18.2-50.0) IU/kg"
    ),
    regions = "France (single centre, Lille)",
    n_observations = 1069L,
    biomarkers = c(
      "VWF:Ag -- VWF antigen, immunoturbidimetric (IU/mL); 359 samples",
      "VWF:Act -- VWF platelet-binding activity, GPIbM assay (IU/mL); 359 samples",
      "FVIII:C -- FVIII activity, one-stage clotting assay (IU/mL); 351 samples"
    ),
    notes = paste(
      "Retrospective single-centre WILL-PK study of patients receiving at",
      "least one preoperative injection of high-purity pdVWF between 2016",
      "and 2018 (99 surgeries, 74 % major). About half had blood group O",
      "(Table 1 prints 50 (49 %); Results: half of the population).",
      "Six patients were on pdVWF prophylaxis at surgery and 15 received a",
      "preoperative FVIII bolus; both were folded into the estimated",
      "baselines. Demographics from Table 1."
    )
  )

  ini({
    # ---------------- VWF:Ag (Table 2, fixed effects) ----------------
    lc0 <- log(0.28); label("Baseline VWF:Ag at VWFpp 46 IU/dL and age 40 y (IU/mL)") # Table 2: Baseline VWF = 0.28 IU/mL (RSE 8.5%)
    lvc <- log(4537); label("VWF:Ag volume of distribution at 65 kg (mL)") # Table 2: V VWF = 4537 mL (RSE 7.9%)
    lcl <- log(74.2); label("VWF:Ag clearance, non-O blood group (mL/h)") # Table 2: Cl VWF = 74.2 mL/h (RSE 17.3%)

    # VWF:Act = R_VWF * VWF:Ag (Supplemental Methods)
    lcal_slope_vwfact <- log(0.61); label("VWF:Act/VWF:Ag ratio R_VWF, VWD type 1, 2N or 3 (unitless)") # Table 2: R VWF = 0.61 (RSE 6.1%)

    # ---------------- FVIII:C (Table 2, fixed effects) ----------------
    lc0_fviii <- log(0.53); label("Baseline FVIII:C (IU/mL)") # Table 2: Baseline FVIII = 0.53 (RSE 5.4%)
    lvc_fviii <- log(4944); label("FVIII:C volume of distribution (mL)") # Table 2: V FVIII = 4944 mL (RSE 8.3%)
    lcl_fviii <- log(598.0); label("FVIII:C clearance at baseline VWF:Ag (mL/h)") # Table 2: Cl FVIII = 598.0 mL/h (RSE 6.3%)
    limax <- fixed(log(1)); label("Maximal inhibition of FVIII:C clearance by VWF:Ag (unitless)") # Table 2: Imax = 1 FIXED
    lec50 <- log(1.00); label("VWF:Ag rise giving 50% inhibition of FVIII:C clearance, IC50, VWD type 1/2A/2B/2M (IU/mL)") # Table 2: IC50 = 1.00 IU/mL (RSE 11.0%); Table S4 'IC50 1,2' = 1.00

    # ---------------- Covariate effects (Table 2) ----------------
    cov_vwf_propeptide_c0 <- 0.24; label("Power exponent of (VWF_PROPEPTIDE/46) on baseline VWF:Ag (unitless)") # Table 2: beta propeptide BaselineVWF = 0.24 (RSE 16.4%)
    cov_age_c0 <- 0.29; label("Power exponent of (AGE/40) on baseline VWF:Ag (unitless)") # Table 2: beta Age on BaselineVWF = 0.29 (RSE 38.2%)
    cov_wt_vc <- 0.76; label("Power exponent of (WT/65) on VWF:Ag volume (unitless)") # Table 2 and Table S4: beta BW on VVWF = 0.76 (RSE 23.6%); Results prose 0.72
    cov_blood_group_o_cl <- 0.74; label("Log-shift of VWF:Ag clearance in blood group O (unitless)") # Table 2 and Table S4: beta bloodgroupO on ClVWF = 0.74 (RSE 25.8%); exp(0.74) - 1 = +109%
    cov_dis_vwd_2n_3_ec50 <- -0.77; label("Log-shift of IC50 in VWD type 2N or 3 (unitless)") # Table 2: beta VWD on IC50 (VWD 2N, 3) = -0.77 (RSE 24.9%); 1.00 * exp(-0.77) = 0.46
    cov_dis_vwd_2a_2b_2m_cal_slope_vwfact <- -0.36; label("Log-shift of R_VWF in VWD type 2A, 2B or 2M (unitless)") # Table 2: beta VWD on RVWF (VWD 2A/B/M) = -0.36 (RSE 21.1%); 0.61 * exp(-0.36) = 0.42

    # ---------------- IIV (Table 2: omega printed as the SD of the log-normal eta) ----------------
    etalc0 + etalc0_fviii ~ c(0.4624, 0.130832, 0.1369) # Table 2: omega BaselineVWF 0.68 (CV 76.8%) and omega BaselineFVIII 0.37 (CV 38.8%), squared; correlation 0.52, covariance 0.52*0.68*0.37
    etalvc ~ 0.2601 # Table 2: omega VVWF 0.51 (CV 54.5%), squared
    etalcl ~ 0.2601 # Table 2: omega ClVWF 0.51 (CV 54.5%), squared
    etalec50 ~ 0.0961 # Table 2: omega IC50 0.31 (CV 31.9%), squared
    etalcal_slope_vwfact ~ 0.0676 # Table 2: omega RVWF 0.26 (CV 26.7%), squared

    # ---------------- Residual error (Table 2) ----------------
    propSd <- 0.25; label("Proportional residual error on VWF:Ag (fraction)") # Table 2: pVWF:Ag = 0.25 (RSE 4.9%)
    addSd <- 0.11; label("Additive residual error on VWF:Ag (IU/mL)") # Table 2: aVWF:Ag = 0.11 (RSE 22.5%)
    propSd_Cvwfact <- 0.10; label("Proportional residual error on VWF:Act (fraction)") # Table 2: pVWF:Act = 0.10 (RSE 22.2%)
    propSd_fviii <- 0.22; label("Proportional residual error on FVIII:C (fraction)") # Table 2: pFVIII:C = 0.22 (RSE 8.6%)
    addSd_fviii <- 0.02; label("Additive residual error on FVIII:C (IU/mL)") # Table 2: aFVIII:C = 0.02 (RSE 28.5%)
  })

  model({
    # Covariate reference values are the cohort medians (Table 1).
    c0 <- exp(lc0 + etalc0) *
      (VWF_PROPEPTIDE / 46)^cov_vwf_propeptide_c0 *
      (AGE / 40)^cov_age_c0
    vc <- exp(lvc + etalvc) * (WT / 65)^cov_wt_vc
    cl <- exp(lcl + etalcl + cov_blood_group_o_cl * BLOOD_GROUP_O)

    c0_fviii <- exp(lc0_fviii + etalc0_fviii)
    vc_fviii <- exp(lvc_fviii)
    cl_fviii <- exp(lcl_fviii)
    imax <- exp(limax)
    ec50 <- exp(lec50 + etalec50 + cov_dis_vwd_2n_3_ec50 * DIS_VWD_2N_3)
    cal_slope_vwfact <- exp(
      lcal_slope_vwfact + etalcal_slope_vwfact +
        cov_dis_vwd_2a_2b_2m_cal_slope_vwfact * DIS_VWD_2A_2B_2M
    )

    # Endogenous synthesis holds each analyte at its baseline before dosing
    # (Supplemental Methods: Baseline = Ks / Kd, Cl = Kd * V).
    ksyn <- c0 * cl
    ksyn_fviii <- c0_fviii * cl_fviii

    # VWF:Ag: one compartment, zero-order synthesis, first-order clearance.
    d/dt(central) <- ksyn - cl / vc * central
    central(0) <- c0 * vc
    Cc <- central / vc

    # FVIII:C clearance is inhibited by the rise of VWF:Ag above its own
    # baseline, so Cl_FVIII is the clearance at baseline VWF:Ag (Supplemental
    # Methods). The printed formula omits the '1 -' of the inhibitory Imax
    # term; see the vignette's Assumptions and deviations.
    dvwf <- max(Cc - c0, 0)
    cl_fviii_t <- cl_fviii * (1 - imax * dvwf / (ec50 + dvwf))

    d/dt(central_fviii) <- ksyn_fviii - cl_fviii_t / vc_fviii * central_fviii
    central_fviii(0) <- c0_fviii * vc_fviii
    Cc_fviii <- central_fviii / vc_fviii

    # VWF:Act is proportional to VWF:Ag.
    Cvwfact <- cal_slope_vwfact * Cc

    # Monolix combined error model 'a + b * f' (its default, combined1).
    Cc ~ add(addSd) + prop(propSd) + combined1()
    Cvwfact ~ prop(propSd_Cvwfact)
    Cc_fviii ~ add(addSd_fviii) + prop(propSd_fviii) + combined1()
  })
}
