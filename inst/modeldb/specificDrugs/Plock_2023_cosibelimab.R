Plock_2023_cosibelimab <- function() {
  description <- "Two-compartment linear population PK model for intravenous cosibelimab (anti-PD-L1 IgG1 monoclonal antibody) in adults with advanced cancers (Plock 2023, PAGE 31 Abstr 10300)"
  reference <- "Plock N, Kleijn HJ, Neighbours L, Oliviero J. Population Pharmacokinetic Analysis of PD-L1 Checkpoint Inhibitor Cosibelimab in Subjects with Advanced Cancers. PAGE 31 (2023) Abstr 10300 [www.page-meeting.org/?abstract=10300]."
  vignette <- "Plock_2023_cosibelimab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline body weight applied as power allometry on all clearance (CL, Q; exponent 0.722) and volume (V1, V2; exponent 0.395) parameters (Poster Results text and Table 1). Reference weight was not printed in the abstract or poster; 70 kg is used as the standard adult reference (see vignette Assumptions and deviations).",
      source_name = "WT"
    ),
    ALB = list(
      description = "Serum albumin, time-varying",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying serum albumin (Poster Table 1 footnote) applied as a power effect (ALB / 40)^(-1.04) on CL. Reference value was not printed in the abstract or poster; 40 g/L (4.0 g/dL) is used as the standard adult reference. Power scaling is invariant to g/L vs g/dL provided ALB and the reference share units.",
      source_name = "ALB"
    ),
    TUM_SLD = list(
      description = "Target lesion diameter (sum of longest diameters), time-varying",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying target lesion diameter (Poster Table 1 footnote: DIAM = target lesion diameter, time-varying) applied as a power effect (TUM_SLD / 70)^0.172 on CL. Reference diameter was not printed in the abstract or poster; 70 mm is used as a rounded oncology solid-tumor reference (see vignette Assumptions and deviations).",
      source_name = "DIAM"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator (1 = Asian, 0 = non-Asian)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Asian)",
      notes = "Fractional-change effect (1 + 0.384 * RACE_ASIAN) on CL (Poster Table 1: Clearance difference Asians = 0.384), yielding a 27.7% lower steady-state AUC in Asians (matching the abstract statement of 27% lower AUC vs non-Asians).",
      source_name = "Asians"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Fractional-change effect (1 - 0.178 * SEXF) on central volume V1 (Poster Table 1: V1 difference females = -0.178).",
      source_name = "females"
    )
  )

  compartmentData <- list(
    central = list(analyte = "cosibelimab", units = "mg", specimen = "serum", verified = FALSE),
    peripheral1 = list(analyte = "cosibelimab", units = "mg", specimen = "tissue", verified = FALSE)
  )

  population <- list(
    species = "human",
    n_subjects = 206L,
    n_observations = 2527L,
    n_studies = 1L,
    age_range = "not reported in abstract or poster",
    weight_range = "not reported in abstract or poster",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in abstract or poster (Asian vs non-Asian evaluated on CL)",
    disease_state = "Advanced cancers including metastatic and locally advanced cutaneous squamous cell carcinoma (cSCC) and other solid tumors (Phase 1 study NCT03212404)",
    dose_range = "200 mg Q2W (n = 1), 400 mg Q2W (n = 1), 800 mg Q2W (n = 169), or 1200 mg Q3W (n = 35) as fixed 60-min IV infusions",
    regions = "Multicenter, multiregional",
    notes = "Phase 1 open-label, multicenter, multiregional, dose-escalation and cohort-expansion study (NCT03212404). Dense PK sampling on cycle 1 day 1 followed by sparse sampling at later time points and cycles (2527 evaluable samples from 206 subjects). Baseline demographic summary statistics were not reported in the PAGE 2023 abstract or poster."
  )

  dosing <- "central"

  ini({
    # Structural PK parameters (Poster Table 1, NONMEM 7.3)
    lcl <- log(0.238); label("Clearance CL for the reference patient (L/day)") # Poster Table 1: Clearance CL = 0.238 L/day (RSE 2.70%)
    lvc <- log(3.58);  label("Central volume of distribution V1 for the reference patient (L)") # Poster Table 1: Central Volume V1 = 3.58 L (RSE 2.40%)
    lq  <- log(0.456); label("Intercompartmental clearance Q at reference weight (L/day)") # Poster Table 1: Intercomp. Clearance = 0.456 L/day (RSE 7.90%)
    lvp <- log(2.31);  label("Peripheral volume of distribution V2 at reference weight (L)") # Poster Table 1: Peripheral Volume = 2.31 L (RSE 6.10%)

    # Covariate effects (Poster Table 1)
    cov_wt_cl_q       <- 0.722;  label("Allometric body weight exponent on CL and Q (unitless)") # Poster Table 1: WT on Clearance = 0.722 (RSE 19.70%)
    cov_wt_vc_vp      <- 0.395;  label("Allometric body weight exponent on V1 and V2 (unitless)") # Poster Table 1: WT on Volume = 0.395 (RSE 11.60%)
    cov_alb_cl        <- -1.04;  label("Power exponent of time-varying albumin on CL (unitless)") # Poster Table 1: Albumin effect Clearance = -1.04 (RSE 18.20%)
    cov_tum_sld_cl    <- 0.172;  label("Power exponent of time-varying target lesion diameter on CL (unitless)") # Poster Table 1: DIAM effect Clearance = 0.172 (RSE 15.30%)
    cov_race_asian_cl <- 0.384;  label("Fractional change in CL for Asian vs non-Asian subjects (unitless)") # Poster Table 1: Clearance difference Asians = 0.384 (RSE 11%)
    cov_sexf_vc       <- -0.178; label("Fractional change in V1 for female vs male subjects (unitless)") # Poster Table 1: V1 difference females = -0.178 (RSE 17.90%)

    # Inter-individual variability (Poster Table 1, variance scale; CV% = sqrt(exp(omega^2) - 1) * 100)
    etalcl + etalvc ~ c(0.0905, 0.0135, 0.0277) # Poster Table 1: IIV on CL = 0.0905 (30.8% CV, RSE 14.90%), Covariance CL-V1 = 0.0135 (RSE 46.50%), IIV on V1 = 0.0277 (16.8% CV, RSE 23.80%)
    etalvp          ~ 0.248                     # Poster Table 1: IIV on V2 = 0.248 (53.0% CV, RSE 32.70%)

    # Residual error: model fitted to natural-log-transformed concentrations.
    # Poster Table 1 reports 'Additive res. error = 0.104 (RSE 9.70%)' on the
    # variance scale (confirmed by Table 1 footnote and Figure 3 pcVPC spread),
    # corresponding to log-scale SD = sqrt(0.104) = 0.3225.
    expSd <- 0.3225; label("Log-scale additive residual SD; sqrt(0.104) variance (unitless)") # Poster Table 1: Additive res. error = 0.104 (variance on ln scale, RSE 9.70%); SD = sqrt(0.104) = 0.3225
  })

  model({
    # Reference covariate values (not printed in source; standard adult / oncology defaults)
    wt_ref      <- 70  # kg
    alb_ref     <- 40  # g/L
    tum_sld_ref <- 70  # mm

    # Individual PK parameters
    cl <- exp(lcl + etalcl) *
      (WT / wt_ref)^cov_wt_cl_q *
      (ALB / alb_ref)^cov_alb_cl *
      (TUM_SLD / tum_sld_ref)^cov_tum_sld_cl *
      (1 + cov_race_asian_cl * RACE_ASIAN)
    vc <- exp(lvc + etalvc) *
      (WT / wt_ref)^cov_wt_vc_vp *
      (1 + cov_sexf_vc * SEXF)
    q  <- exp(lq) * (WT / wt_ref)^cov_wt_cl_q
    vp <- exp(lvp + etalvp) * (WT / wt_ref)^cov_wt_vc_vp

    # Micro-constants (1/day)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment linear IV ODE system (amounts in mg, time in day)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # Observation: central concentration in mg/L (= ug/mL)
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
