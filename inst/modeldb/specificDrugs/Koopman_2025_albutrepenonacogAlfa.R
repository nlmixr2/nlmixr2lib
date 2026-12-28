Koopman_2025_albutrepenonacogAlfa <- function() {
  description <- paste(
    "Two-compartment population PK model for factor IX (FIX) activity (IU/dL)",
    "measured by one-stage clotting assay after intravenous prophylaxis with",
    "recombinant factor IX-albumin fusion protein (rIX-FP, albutrepenonacog",
    "alfa, Idelvion) in children, adolescents and adults with severe hemophilia B",
    "(endogenous FIX <= 2 IU/dL) pooled across five clinical trials (Koopman 2025).",
    "CL, V1 and V2 scale with body weight centred at 70 kg with estimated power",
    "exponents (0.588 on CL; shared 0.780 on V1 and V2); Q is unscaled.",
    "Endogenous baseline FIX activity is modelled without trainable parameters as",
    "a modified sigmoid transformation of a standard-normal random effect spanning",
    "0 to 2 IU/dL (typical value 1.0 IU/dL at eta = 0). Correlated IIV is included",
    "between CL and V1 (r = 61%) and between V1 and V2 (r = 51%), with combined",
    "proportional (20.6%) and additive (2.00 IU/dL) residual error. Sister",
    "repeated time-to-event bleeding models from the same paper:",
    "modellib('Koopman_2025_albutrepenonacogAlfa_bleed'),",
    "modellib('Koopman_2025_albutrepenonacogAlfa_bleed_damageCausing') and",
    "modellib('Koopman_2025_albutrepenonacogAlfa_bleed_nuisance').",
    sep = " "
  )
  reference <- paste(
    "Koopman SF, Cnossen MH, Mathot RAA; the OPTI-CLOT study group and SYMPHONY",
    "consortium. Relationship between Dose, Factor IX Activity Levels and",
    "Bleeding Probability for rIX-FP Prophylaxis in Hemophilia B: A Repeated",
    "Time-to-Event Analysis. Clin Pharmacol Ther. 2025;118(4):831-840.",
    "doi:10.1002/cpt.3724. PMID:40386832. PMCID:PMC12439015.",
    "Final PopPK estimates in Table 2; endogenous baseline equation in",
    "Equation 1 and Supplementary Figure S1.",
    sep = " "
  )
  vignette <- "Koopman_2025_albutrepenonacogAlfa"
  units <- list(time = "h", dosing = "IU", concentration = "IU/dL")

  # Equation 1 models endogenous baseline FIX activity without trainable
  # parameters as BASE_i = 2 / (1 + exp(-eta_i * 1.55)) with eta_i ~ N(0, 1);
  # it has no ini() typical-value THETA.
  paper_specific_etas <- "etarbase"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling centred at 70 kg with estimated exponents 0.588 on CL and shared 0.780 on V1 and V2; Q is not scaled by WT (Table 2 and footnote equations). Cohort median 64.0 kg (range 11-130 kg; Table 1) across 114 unique participants, or 65 kg (range 11-114 kg; Table S1) across 157 PK individuals.",
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at study inclusion",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in PopPK stepwise covariate selection and not statistically significant (Results, Population PK model). Median 26 years (range 1-61; Table 1)."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in PopPK covariate analysis and not retained (Methods/Results, Population PK model). Median 172.0 cm (range 78-190; Table 1)."
    ),
    LBM = list(
      description = "Lean body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Significant in univariate screening on CL, V1 and V2 alongside WT and FFM; WT was selected for clinical utility (Results, Population PK model)."
    ),
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Significant in univariate screening on CL, V1 and V2 alongside WT and LBM; WT was selected for clinical utility (Results, Population PK model)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in PopPK covariate analysis and not retained (Methods/Results, Population PK model). Median 21.6 kg/m^2 (range 16-35; Table 1)."
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "albutrepenonacog alfa (FIX activity)",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "albutrepenonacog alfa (FIX activity)",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 114L,
    n_studies = 5L,
    age_range = "1-61 years",
    age_median = "26 years",
    weight_range = "11-130 kg",
    weight_median = "64.0 kg",
    sex_female_pct = NULL,
    race_ethnicity = NULL,
    disease_state = "Severe hemophilia B (endogenous FIX activity <= 2 IU/dL) on intravenous rIX-FP prophylaxis.",
    dose_range = "Intravenous rIX-FP: single PK doses of 25, 50 or 75 IU/kg and routine prophylaxis of 35-50 IU/kg weekly or 75 IU/kg every 10-14 days (median weekly dose 38.0 IU/kg, range 6.5-71.4 IU/kg; Table 1).",
    regions = "Europe 63% (72), Middle East 16% (18), Asia 9% (10), North America 6% (7), Oceania 4% (5), Africa 2% (2) (Table 1).",
    n_observations = "2,493 one-stage-assay FIX activity levels (median 15 per patient, range 2-60; 3 BLQ samples [0.1%] excluded).",
    notes = "Pooled from five open-label clinical trials: CSL654_2001 (NCT01233440, n=25), CSL654_2004 (NCT01361126, n=17), CSL654_3001 (NCT01496274, n=63), CSL654_3002 (NCT01662531, n=27, age < 12 y) and CSL654_3003 (NCT02053792, n=18) (Table 1 and Table S1). 28 persons participating in multiple trials were analysed as separate individuals (150 study participants), and 7 participants with a second PK dose in CSL654_2001 yielded 157 PK individuals. Country, treatment-centre location and study were screened as covariates on PK parameters and residual error and were not significant. Estimated with FOCE-I in NONMEM 7.4.1."
  )

  ini({
    # Structural PK parameters at the 70 kg reference (Table 2; volumes in dL
    # and clearances in dL/h, so central / vc is directly in IU/dL).
    lcl <- log(0.509); label("Clearance at the 70 kg reference (dL/h)")                    # Table 2: CL = 0.509 dL/h (RSE 2%; bootstrap 0.510 [0.49-0.53])
    lvc <- log(60.0);  label("Central volume of distribution at the 70 kg reference (dL)") # Table 2: V1 = 60.0 dL (RSE 3%; bootstrap 59.7 [57-63])
    lq  <- log(0.354); label("Intercompartmental clearance (dL/h)")                        # Table 2: Q = 0.354 dL/h (RSE 19%; bootstrap 0.350 [0.26-0.52])
    lvp <- log(33.3);  label("Peripheral volume of distribution at the 70 kg reference (dL)") # Table 2: V2 = 33.3 dL (RSE 12%; bootstrap 32.3 [25-43])

    # Estimated allometric body-weight exponents (Table 2 and footnote equations).
    cov_wt_cl    <- 0.588; label("Power exponent of (WT / 70) on CL (unitless)")             # Table 2: WT exponent on CL = 0.588 (RSE 5%; bootstrap 0.589 [0.52-0.67])
    cov_wt_vc_vp <- 0.780; label("Shared power exponent of (WT / 70) on V1 and V2 (unitless)") # Table 2: WT exponent on V1 (and V2) = 0.780 (RSE 4%; bootstrap 0.778 [0.71-0.85])

    # Log-normal IIV variances and covariances (Table 2 footnotes a & b):
    #   omega^2 = log(CV^2 + 1), cov = r * sqrt(var1 * var2).
    #   CL: log(0.186^2 + 1) = 0.034011
    #   V1: log(0.196^2 + 1) = 0.037696
    #   V2: log(1.304^2 + 1) = 0.993406
    #   cov(CL, V1) = 0.61 * sqrt(0.034011 * 0.037696) = 0.021842
    #   cov(CL, V2) = 0 (not estimated in Table 2)
    #   cov(V1, V2) = 0.51 * sqrt(0.037696 * 0.993406) = 0.098692
    etalcl + etalvc + etalvp ~ c(
      0.034011,
      0.021842, 0.037696,
      fixed(0), 0.098692, 0.993406
    ) # Table 2: IIV CL 18.6% [Shr 12%], V1 19.6% [Shr 14%], V2 130.4% [Shr 20%]; corr CL-V1 61%, corr V1-V2 51%

    # Standard-normal random effect generating the individual endogenous
    # baseline FIX activity between 0 and 2 IU/dL via Eq. 1 (no trainable
    # parameters; Figure S1).
    etarbase ~ fixed(1) # Eq. 1 and Figure S1: eta_i ~ N(0, 1), no trainable parameters

    # Combined additive + proportional residual error (Table 2 and footnote).
    propSd <- 0.206; label("Proportional residual error SD on FIX activity (fraction)")    # Table 2: Proportional error = 20.6% (RSE 13%; bootstrap 20.1 [15-26])
    addSd  <- 2.00;  label("Additive residual error SD on FIX activity (IU/dL)")           # Table 2: Additive error = 2.00 IU/dL (RSE 34%; bootstrap 1.93 [1-3])
  })

  model({
    ws <- WT / 70

    cl <- exp(lcl + etalcl) * ws^cov_wt_cl
    vc <- exp(lvc + etalvc) * ws^cov_wt_vc_vp
    q  <- exp(lq)
    vp <- exp(lvp + etalvp) * ws^cov_wt_vc_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # Endogenous baseline FIX activity (Eq. 1): uniform-like prior on (0, 2)
    # IU/dL with typical value 1.0 IU/dL at etarbase = 0.
    rbase <- 2 / (1 + exp(-1.55 * etarbase))

    Cc <- central / vc + rbase
    Cc ~ add(addSd) + prop(propSd)
  })
}
