Xu_2018_daratumumab <- function() {
  description <- "Two-compartment population PK model for intravenous daratumumab (anti-CD38 IgG1k) given with lenalidomide, bortezomib or pomalidomide background regimens in adults with multiple myeloma, with parallel linear and Michaelis-Menten eliminations from the central compartment; the maximum velocity of the saturable (target-mediated) elimination decays mono-exponentially over time (target depletion). Fit to the pooled POLLUX, CASTOR, GEN503 and EQUULEUS combination-therapy studies (Xu 2018)."
  reference <- "Xu XS, Dimopoulos MA, Sonneveld P, Ho PJ, Belch A, Leiba M, Capra M, Gomez D, Medvedova E, Iida S, Min C-K, Schecter J, Jansson R, Zhang L, Sun Y-N, Clemens PL. Pharmacokinetics and Exposure-Response Analyses of Daratumumab in Combination Therapy Regimens for Patients with Multiple Myeloma. Adv Ther. 2018;35(11):1859-1872. doi:10.1007/s12325-018-0815-9"
  vignette <- "Xu_2018_daratumumab"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")
  dosing <- "central"

  compartmentData <- list(
    central = list(analyte = "daratumumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "daratumumab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power covariate on linear CL (exponent 0.934) and on V1 (exponent 0.525), normalised to 78.6 kg (Supplemental Table 5 footnote).",
      source_name = "WT"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power covariate on linear CL (exponent -0.421), normalised to 37.0 g/L (Supplemental Table 5 footnote). Units g/L per Supplemental Table 3.",
      source_name = "ALB"
    ),
    MM_NIGG = list(
      description = "Multiple-myeloma immunoglobulin type indicator: 1 = non-IgG MM, 0 = IgG MM",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (non-IgG MM) -- the typical-value CL is anchored to non-IgG MM; an IgG-MM patient receives the shift factor TPMMCL = 1 + 0.489 (Supplemental Table 5 footnote). Same model-level orientation as Xu_2020_daratumumab and Luo_2021_daratumumab.",
      notes = "Additive (linear) shift on linear CL: 1 + cov_igg_cl * (1 - MM_NIGG), cov_igg_cl = 0.489.",
      source_name = "TPMM (type of myeloma, IgG versus non-IgG)"
    ),
    SEXF = list(
      description = "Biological sex indicator: 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Additive (linear) shift on V1: SEXV1 = 1 for male and 1 - 0.146 for female (Supplemental Table 5 footnote), encoded as 1 + cov_sexf_vc * SEXF.",
      source_name = "Sex"
    ),
    FORM_DARATUMUMAB_PHASE3 = list(
      description = "Daratumumab drug-product indicator: 1 = Phase 3 post-change drug product, 0 = Phase 2 pre-change drug product",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Phase 2 pre-change drug product)",
      notes = "Additive (linear) shift on linear CL: FORMCL = 1 for the Phase 2 pre-change product and 1 - 0.0505 for the Phase 3 post-change product (Supplemental Table 5 footnote), encoded as 1 + cov_form_phase3_cl * FORM_DARATUMUMAB_PHASE3. Set to 1 to simulate the commercial (post-change) material.",
      source_name = "FORM"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 694L,
    n_studies = 4L,
    n_observations = 4426L,
    age_range = "30-89 years",
    age_median = "64 years",
    weight_range = "37.0-137.0 kg",
    weight_median = "75.9 kg",
    sex_female_pct = 41.9,
    race_ethnicity = c(
      White_not_Hispanic = 78.0,
      Black = 4.8,
      White_Hispanic = 2.4,
      Asian = 9.5,
      Native_Hawaiian_or_Pacific_Islander = 0.1,
      American_Indian_or_Alaska_Native = 0.1,
      Other = 5.0
    ),
    disease_state = "Multiple myeloma: relapsed or refractory MM (POLLUX, CASTOR, GEN503) and newly diagnosed or relapsed/refractory MM (EQUULEUS). 57.8% IgG MM. ECOG 0/1/2: 44.6% / 49.8% / 5.6%.",
    dose_range = "Daratumumab IV 16 mg/kg in 684 of 694 patients (GEN503 part 1 also 2, 4 and 8 mg/kg). POLLUX/GEN503/EQUULEUS D-Pd: QW cycles 1-2, Q2W cycles 3-6, Q4W thereafter (28-day cycles). CASTOR: QW cycles 1-3, Q3W cycles 4-8 (21-day cycles), Q4W thereafter. EQUULEUS D-Vd/D-VTd/D-VMP: QW then Q3W.",
    co_medication = "Lenalidomide/dexamethasone (47.0%), bortezomib/dexamethasone (35.4%), pomalidomide/dexamethasone (14.3%), bortezomib/thalidomide/dexamethasone (1.7%), bortezomib/melphalan/prednisone (1.6%).",
    regions = "EU 65.7%, North America 19.3%, Asia/Pacific other than Japan 10.2%, Japan 2.9%, other 1.9%.",
    notes = "Pooled POLLUX (n = 282), CASTOR (n = 240), GEN503 (n = 44) and EQUULEUS (n = 128); demographics from Supplemental Tables 3 and 4. Reference covariates for the typical-value equations: WT 78.6 kg, ALB 37.0 g/L, non-IgG MM, male, Phase 2 pre-change drug product. Objective function value -3218.80; condition number 85.84."
  )

  ini({
    # Structural typical values for the reference patient (Supplemental Table 5;
    # WT 78.6 kg, ALB 37.0 g/L, non-IgG MM, male, Phase 2 pre-change product).
    lcl <- log(0.00489); label("Linear clearance CL at reference covariates (L/h)") # Supplemental Table 5: CL 0.00489 L/hr, RSE 6.6%
    lvc <- log(4.40); label("Central volume of distribution V1 at reference covariates (L)") # Supplemental Table 5: V1 4.40 L, RSE 2.4%
    lvp <- log(3.30); label("Peripheral volume of distribution V2 (L)") # Supplemental Table 5: V2 3.30 L, RSE 4.0%
    lq <- log(0.00863); label("Intercompartmental clearance Q (L/h)") # Supplemental Table 5: Q 0.00863 L/hr, RSE 7.8%

    # Parallel Michaelis-Menten elimination with time-decaying Vmax
    lvmax <- log(0.843); label("Baseline maximum velocity of the saturable elimination Vmax (mg/h)") # Supplemental Table 5: Vmax 0.843 mg/hr, RSE 9.8%
    lvmax_exp_kdes <- log(0.0003); label("First-order rate constant for the decrease of Vmax KDES (1/h)") # Supplemental Table 5: KDES 0.0003 1/hr, RSE 17.3%
    lkm <- log(0.305); label("Michaelis-Menten constant KM (ug/mL)") # Supplemental Table 5: KM 0.305 ug/mL, RSE 13.2%

    # Covariate effects (Supplemental Table 5 and its TVCL / TVV1 footnote equations)
    cov_wt_cl <- 0.934; label("Power exponent of WT/78.6 on linear CL (unitless)") # Supplemental Table 5: WT on CL 0.934, RSE 9.4%
    cov_alb_cl <- -0.421; label("Power exponent of ALB/37.0 on linear CL (unitless)") # Supplemental Table 5: ALB on CL -0.421, RSE 26.1%
    cov_form_phase3_cl <- -0.0505; label("Additive fractional shift on linear CL for the Phase 3 post-change drug product vs the Phase 2 pre-change reference (fraction)") # Supplemental Table 5: FORM on CL -0.0505, RSE 130.5%
    cov_igg_cl <- 0.489; label("Additive fractional shift on linear CL for IgG MM vs the non-IgG MM reference (fraction)") # Supplemental Table 5: TPMM on CL 0.489, RSE 12.0%
    cov_wt_vc <- 0.525; label("Power exponent of WT/78.6 on V1 (unitless)") # Supplemental Table 5: WT on V1 0.525, RSE 17.2%
    cov_sexf_vc <- -0.146; label("Additive fractional shift on V1 for female sex vs the male reference (fraction)") # Supplemental Table 5: Sex on V1 -0.146, RSE 20.6%

    # Inter-individual variability. Supplemental Table 5 reports IIV as %CV;
    # converted to log-normal variance with omega^2 = log(CV^2 + 1). No IIV
    # on V2, Q or KM.
    etalcl ~ 0.11246 # Supplemental Table 5: IIV CL 34.5% CV -> log(0.345^2 + 1)
    etalvc ~ 0.11308 # Supplemental Table 5: IIV V1 34.6% CV -> log(0.346^2 + 1)
    etalvmax ~ 0.48106 # Supplemental Table 5: IIV Vmax 78.6% CV -> log(0.786^2 + 1)
    etalvmax_exp_kdes ~ 0.93610 # Supplemental Table 5: IIV KDES 124.5% CV -> log(1.245^2 + 1)

    # Residual error: 'ADD ERR, additive error term on the log-scale' 32.2 %CV
    # -> log-normal error in nlmixr2.
    expSd <- 0.322; label("Additive residual error on the log scale; SD (unitless)") # Supplemental Table 5: ADD ERR 32.2 %CV, RSE 0.5%
  })
  model({
    # Supplemental Table 5 footnote:
    #   TVCL = 0.00489 * (WT/78.6)^0.934 * (ALB/37.0)^-0.421 * FORMCL * TPMMCL
    #     FORMCL = 1 (Phase 2 pre-change), 1 - 0.0505 (Phase 3 post-change)
    #     TPMMCL = 1 (non-IgG MM), 1 + 0.489 (IgG MM)
    #   TVV1 = 4.40 * (WT/78.6)^0.525 * SEXV1
    #     SEXV1 = 1 (male), 1 - 0.146 (female)
    cl <- exp(lcl + etalcl) *
      (WT / 78.6)^cov_wt_cl *
      (ALB / 37.0)^cov_alb_cl *
      (1 + cov_form_phase3_cl * FORM_DARATUMUMAB_PHASE3) *
      (1 + cov_igg_cl * (1 - MM_NIGG))
    vc <- exp(lvc + etalvc) *
      (WT / 78.6)^cov_wt_vc *
      (1 + cov_sexf_vc * SEXF)
    vp <- exp(lvp)
    q <- exp(lq)
    vmax <- exp(lvmax + etalvmax)
    vmax_exp_kdes <- exp(lvmax_exp_kdes + etalvmax_exp_kdes)
    km <- exp(lkm)

    # Vmax decays mono-exponentially from its baseline at rate KDES; t is the
    # time since the first daratumumab dose (dose the first infusion at t = 0).
    vmax_t <- vmax * exp(-vmax_exp_kdes * t)

    Cc <- central / vc

    d/dt(central) <- -(cl / vc) * central -
      vmax_t * Cc / (km + Cc) -
      (q / vc) * central +
      (q / vp) * peripheral1
    d/dt(peripheral1) <- (q / vc) * central - (q / vp) * peripheral1

    Cc ~ lnorm(expSd)
  })
}
