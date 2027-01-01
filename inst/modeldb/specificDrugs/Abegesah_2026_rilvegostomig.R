Abegesah_2026_rilvegostomig <- function() {
  description <- "Two-compartment population PK model with linear clearance for rilvegostomig (PD-1/TIGIT bispecific IgG1 antibody) in adults with advanced or metastatic non-small cell lung cancer from the ARTEMIDE-01 phase I/II study, with body weight, baseline albumin and titer-stratified treatment-emergent ADA on clearance and body weight on the central volume (Abegesah 2026)"
  reference <- paste(
    "Abegesah A, Bertagnolli L, Tang Z, Ayyoub A, Zhou D, Smart K,",
    "Karanovic D, Liu N, Chen H, Ren S, Vishwanathan K, Lim K. Population",
    "pharmacokinetics and exposure-response analysis of rilvegostomig in",
    "patients with non-small cell lung cancer. J Clin Pharmacol.",
    "2026;66(1):e70349. doi:10.1002/jcph.70349",
    sep = " "
  )
  vignette <- "Abegesah_2026_rilvegostomig"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  # Bioanalytical methods: rilvegostomig was measured in SERUM (MSD
  # electrochemiluminescence assay, LLOQ 0.02 ug/mL).
  compartmentData <- list(
    central = list(analyte = "rilvegostomig", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "rilvegostomig", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects on CL (exponent 0.542) and Vc (exponent 0.590), both normalized to 66.7 kg. The 66.7 kg normalizer is printed inside the CL_cont.cov and Vc,i equations of the Results; Table 1 reports a pooled median of 66.3 kg and Table S5 centres the exposure-response regression on 66.3 kg, so the PK normalizer is not the Table 1 median. The equation value is the only source for the PK reference weight and is used as printed.",
      source_name = "BWT"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL (exponent -1.02), normalized to 4 g/dL in the printed CL_cont.cov equation (BALB / 4)^-1.02. The paper reports albumin in g/dL (Table 1 median 4.00 g/dL); the canonical ALB column is in g/L, so model() converts with ALB / 10 before applying the published normalizer. Baseline (time-fixed) value.",
      source_name = "BALB"
    ),
    ADA_TITER = list(
      description = "Treatment-emergent anti-drug antibody titer (reciprocal dilution); 0 = ADA-negative",
      units = "(reciprocal dilution)",
      type = "continuous",
      reference_category = NULL,
      negative_value = 0,
      notes = "Used only to assign the paper's three-level TEADA category: TEADA = 0 (negative, ADA_TITER = 0), TEADA = 1 (positive, low titer, 0 < ADA_TITER < 2560), TEADA = 2 (positive, high titer, ADA_TITER >= 2560), with multiplicative CL factors 1, (1 + 0.242) and (1 + 0.720) per the printed CL_cat.cov equation. The paper implemented TEADA as time-varying, switching from negative to positive at the first confirmed ADA-positive sample; Table 2 classifies each patient once by titer category (106 / 50 / 21 patients), so the titer carried here is the patient's treatment-emergent titer category value from seroconversion onward (0 before seroconversion). The paper does not say whether a patient can move between the low- and high-titer categories over time.",
      source_name = "TEADA"
    )
  )

  covariatesDataExcluded <- list(
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status >= 1 (restricted activity)",
      units = "(binary)",
      type = "binary",
      notes = "Carried on CL from the preliminary model (Table S2 run 704) but dropped at backward elimination: removing it raised the OFV by only 5.629 (Table S3 run 707), short of the 10.83 criterion. Not in the final model (run 709)."
    ),
    CRCL = list(
      description = "Baseline creatinine clearance",
      units = "mL/min",
      type = "continuous",
      notes = "Screened (Table 1; Table S8c 'In final model: No') but not retained."
    ),
    LDH = list(
      description = "Baseline lactate dehydrogenase",
      units = "U/L",
      type = "continuous",
      notes = "Screened (Table 1; Table S8c 'In final model: No') but not retained."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Summarized in Table 1 and listed in Table S8c, but no age effect appears in Table 3 or in the CL / Vc equations."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 177L,
    n_studies = 1L,
    n_observations = 1906L,
    age_range = "39-85 years",
    age_median = "65.0 years",
    weight_range = "37.0-136 kg",
    weight_median = "66.3 kg",
    sex_female_pct = 31.1,
    race_ethnicity = c(Asian = 54.2, White = 40.1, Black = 0.565, Other = 5.08),
    disease_state = "Advanced or metastatic non-small cell lung cancer (non-squamous 66.7%, squamous 29.4%, unknown 3.95%); PD-L1 tumor proportion score 1-49% in 42.4% and >= 50% in 57.6%",
    dose_range = "70, 210, 750 or 1500 mg every 3 weeks as intravenous infusion (4, 11, 118 and 44 patients)",
    regions = "Global (about 40 sites)",
    albumin_median = "4.00 g/dL (range 2.40-4.97)",
    ada_distribution = "Treatment-emergent ADA negative 59.9%, positive low titer (< 2560) 28.2%, positive high titer (>= 2560) 11.9%",
    notes = "ARTEMIDE-01 (first-in-human phase I/II, Parts A-D) per Tables 1, 2 and S8a-S8d of Abegesah 2026. Median creatinine clearance 78.2 mL/min, median LDH 213 U/L, ECOG restricted activity 65.5%, NCI hepatic function normal 88.1%. Concentrations below the LLOQ (0.02 ug/mL) were handled with the M6 method."
  )

  ini({
    # ---- Structural PK (Table 3, 'Population parameter' block) -----------
    lcl <- log(0.274); label("Clearance CL at the reference covariates (L/day)")      # Table 3: [CL] = 0.274 L/day (bootstrap 95% CI [0.254; 0.301])
    lvc <- log(3.60); label("Central volume of distribution V1 (L)")                  # Table 3: [V1] = 3.60 L (bootstrap 95% CI [3.47; 3.75])
    lvp <- log(3.62); label("Peripheral volume of distribution V2 (L)")               # Table 3: [V2] = 3.62 L (bootstrap 95% CI [2.93; 4.32])
    lq <- log(0.368); label("Intercompartmental clearance Q (L/day)")                 # Table 3: [Q] = 0.368 L/day (bootstrap 95% CI [0.296; 0.456])

    # ---- Covariate effects ------------------------------------------------
    # CL WT exponent: Table 3 (CLBWT1 = 0.542, bootstrap median 0.549), the
    # Results prose and Table S9 all give 0.542; the printed CL_cont.cov
    # equation alone shows 0.520. The estimate table is followed.
    cov_wt_cl <- 0.542; label("Power exponent of body weight on CL (unitless)")         # Table 3: CLBWT1 = 0.542 (bootstrap 95% CI [0.319; 0.779]); Table S9
    cov_alb_cl <- -1.02; label("Power exponent of baseline albumin on CL (unitless)")   # Table 3: CLBALB1 = -1.02; Results CL_cont.cov: (BALB / 4)^-1.02
    cov_ada_low_cl <- 0.242; label("Fractional change in CL for low-titer TEADA (< 2560) (fraction)")   # Table 3: CLTEADA1 = 0.242; Results CL_cat.cov: (1 + 0.242)_{TEADA=1}
    cov_ada_high_cl <- 0.720; label("Fractional change in CL for high-titer TEADA (>= 2560) (fraction)") # Table 3: CLTEADA2 = 0.720; Results CL_cat.cov: (1 + 0.720)_{TEADA=2}
    cov_wt_vc <- 0.590; label("Power exponent of body weight on Vc (unitless)")         # Table 3: V1BWT1 = 0.590; Results Vc,i equation: (WT / 66.7)^0.590

    # ---- Between-subject variability (Table 3, variances of log-normal etas)
    # No covariance is reported, so the block is diagonal.
    etalcl ~ 0.121   # Table 3: ETA CL = 0.121 (shrinkage 11.9%)
    etalvc ~ 0.0624  # Table 3: ETA V1 = 0.0624 (shrinkage 16.2%)

    # ---- Residual error ---------------------------------------------------
    # Y = C * (1 + eps1) + eps2 (Methods). Table 3 reports the two sigmas as
    # VARIANCES (the additive row carries the unit (ug/mL)^2), so the SDs are
    # their square roots. The additive row prints 110 with a bootstrap median
    # of 10.3 and bootstrap 95% CI [1.33; 15.4]: 110 lies outside its own
    # bootstrap interval, so it is read as a decimal slip for 11.0.
    propSd <- 0.26870; label("Proportional residual error (fraction)")               # Table 3: proportional variance 0.0722 -> SD sqrt(0.0722) = 0.2687
    addSd <- 3.3166; label("Additive residual error (ug/mL)")                         # Table 3: additive variance printed 110 (ug/mL)^2, read as 11.0 (bootstrap median 10.3, CI [1.33; 15.4]) -> SD sqrt(11.0) = 3.317
  })

  model({
    # ---- TEADA category (Results CL_cat.cov; Table 2 titer cut-off 2560) --
    ada_high <- (ADA_TITER >= 2560)
    ada_low <- (ADA_TITER > 0) * (1 - ada_high)

    # ---- Covariate multipliers on CL (Results, CL_cat.cov / CL_cont.cov) --
    alb_gdl <- ALB / 10 # canonical g/L -> the paper's g/dL
    cl_cat_cov <- (1 + cov_ada_low_cl)^ada_low * (1 + cov_ada_high_cl)^ada_high
    cl_cont_cov <- (alb_gdl / 4)^cov_alb_cl * (WT / 66.7)^cov_wt_cl

    # ---- Individual parameters (Results, CL_T,i and Vc,i) -----------------
    cl <- exp(lcl + etalcl) * cl_cat_cov * cl_cont_cov
    vc <- exp(lvc + etalvc) * (WT / 66.7)^cov_wt_vc
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L: central / vc is mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
