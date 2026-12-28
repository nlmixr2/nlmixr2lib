Stein_2025_vedolizumab <- function() {
  description <- "Two-compartment population PK model for vedolizumab with parallel linear and Michaelis-Menten elimination in children with inflammatory bowel disease (VedoKids study; Stein 2025)."
  reference <- paste(
    "Stein R, Turner D, Hussey S, Kawasmi A, Ledder O, Levine J, Markowitz J,",
    "Matar M, Orlanski-Meyer E, Russell RK, Shaoul R, Yerushalmy-Feler A,",
    "Mould DR, Conrad MA. Baseline drug clearance predicts outcomes in",
    "children with inflammatory bowel disease treated with vedolizumab:",
    "results from the VedoKids prospective multicentre study.",
    "Aliment Pharmacol Ther. 2025;61(6):1000-1010.",
    "doi:10.1111/apt.18484 (PMID 39812549; PMCID PMC11869157;",
    "correction added 14 Feb 2025 adding Supplemental Table 3).",
    "Developed using an informative Bayesian prior from Rosario et al. (2015)",
    "Aliment Pharmacol Ther 42(2):188-202 (doi:10.1111/apt.13243);",
    "see modellib('Rosario_2015_vedolizumab')."
  )
  vignette <- "Stein_2025_vedolizumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte = "vedolizumab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "vedolizumab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power-form effects normalized to 70 kg: estimated exponents on CL (0.374) and Vc (0.464) per Supplemental Table 3; theory-based allometric exponents on Vp (1), Q (0.75), and Vmax (0.75) inherited from the Rosario 2015 Bayesian prior structure and confirmed by Results text.",
      source_name = "WT"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Canonical SI units (g/L), converted inline to g/dL (ALB * 0.1) to match the source paper equation (ALB / 4)^(-1.18) referenced to 4 g/dL (40 g/L).",
      source_name = "ALB"
    ),
    PRIOR_BIO = list(
      description = "Prior biologic exposure indicator (1 = previously treated with any biologic, 0 = biologic-naive)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (biologic-naive)",
      notes = "Multiplicative effect on CL: (1 + 0.165 * PRIOR_BIO), representing a 16.5% increase in clearance with prior biologic use (Supplemental Table 3; Results text). The Methods displayed equation prints the variable token 'ADAP' with the same coefficient 0.165, while Results confirms no anti-drug antibodies were detected in any sample.",
      source_name = "ADAP"
    )
  )

  covariatesDataExcluded <- list(
    IBD_CD = list(
      description = "IBD diagnosis indicator (Crohn's disease vs ulcerative colitis)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ulcerative colitis)",
      notes = "Screened on CL and Vc in Supplemental Table 2; not retained in the final model (backward elimination p < 0.001)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened on CL and Vc in Supplemental Table 2; not retained in the final model."
    ),
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL in Supplemental Table 2; not retained in the final model."
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL, Vmax, Vc, Q, and Vp in Supplemental Table 2; body weight was retained instead."
    ),
    CRP = list(
      description = "C-reactive protein",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL in Supplemental Table 2 (reported in mg/dL in Table 1); not retained in the final model."
    ),
    SCORE_CALPRO = list(
      description = "Fecal calprotectin",
      units = "ug/g",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL in Supplemental Table 2; not retained in the final model."
    ),
    CONMED_IMMUNOMOD = list(
      description = "Concomitant immunomodulator use indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant immunomodulator)",
      notes = "Screened on CL in Supplemental Table 2; not retained in the final model."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 129L,
    n_studies = 1L,
    n_observations = 312L,
    age_range = "<18 years; CD median 15.1 (IQR 12.8-17.3) years, UC median 14.4 (IQR 12.0-16.8) years",
    age_median = "15.1 years (CD), 14.4 years (UC)",
    weight_range = "12.1-112 kg",
    weight_median = "48.8 kg (IQR 23.4-74.2) in CD; 49.4 kg (IQR 23.0-75.8) in UC",
    sex_female_pct = 53.5,
    disease_state = "Paediatric inflammatory bowel disease: Crohn's disease (n = 61, 47%) and ulcerative colitis (n = 68, 53%)",
    dose_range = "Standard 300 mg IV (n = 105 initially; 112 overall after escalation) or reduced initial dose < 300 mg (n = 24, mean 185.2 +/- 49.2 mg, 7.1 +/- 1.9 mg/kg) at Weeks 0, 2, 6, and maintenance per physician discretion",
    regions = "17 international paediatric centres in Israel, USA, Italy, Ireland, Slovenia, and Denmark (Supplemental Table 1)",
    albumin_range = "2.2-4.9 g/dL (22-49 g/L); median 4.1 (IQR 3.7-4.4) g/dL in both CD and UC",
    prior_biologic_pct = 68.2,
    ada_positive_pct = 0,
    notes = "Baseline demographics from Stein 2025 Table 1 (n = 129 PK-evaluable children of 142 enrolled in VedoKids; 312 serum vedolizumab trough concentrations at Weeks 2, 6, 14, and 30, including 40 BLQ handled via the M3 method). Weight and albumin ranges from Results text."
  )

  ini({
    # Structural PK parameters -- Stein 2025 Supplemental Table 3
    # Reference patient: WT = 70 kg, ALB = 4 g/dL (40 g/L), biologic-naive (PRIOR_BIO = 0)
    lcl   <- log(0.160); label("Linear clearance at reference 70 kg and 4 g/dL albumin (L/day)")  # Table S3: CL = 0.160 L/day (SE 0.2% CV); Methods eq gives exp(-1.83) = 0.1604
    lvc   <- log(2.046); label("Central compartment volume of distribution at 70 kg (L)")       # Table S3: Vc = 2.046 L (SE 18.9% CV)
    lvp   <- log(2.340); label("Peripheral compartment volume of distribution at 70 kg (L)")    # Table S3: Vp = 2.340 L (SE 8.8% CV)
    lq    <- log(0.120); label("Intercompartmental clearance at 70 kg (L/day)")                 # Table S3: Q = 0.120 L/day (SE 0.2% CV)
    lvmax <- log(0.273); label("Maximum nonlinear elimination rate at 70 kg (mg/day)")          # Table S3: Vmax = 0.273 mg/day (SE 2.4% CV)
    lkm   <- log(1.107); label("Michaelis-Menten half-saturation concentration (ug/mL)")        # Table S3: KM = 1.107 mg/L = 1.107 ug/mL (SE 119.6% CV)

    # Estimated covariate effects -- Stein 2025 Supplemental Table 3 and Methods equation
    cov_wt_cl        <-  0.374; label("Power exponent of body weight on CL; reference 70 kg (unitless)")    # Table S3: Effect of weight on Clearance = 0.374 (SE 7.9% CV)
    cov_alb_cl       <- -1.18;  label("Power exponent of serum albumin on CL; reference 4 g/dL (unitless)") # Table S3: Effect of Albumin on Clearance = -1.18 (SE 2.3% CV)
    cov_prior_bio_cl <-  0.165; label("Fractional change in CL with prior biologic exposure (unitless)")    # Table S3: Effect of Prior Biologics on Clearance = 0.165 (SE 46.2% CV)
    cov_wt_vc        <-  0.464; label("Power exponent of body weight on Vc; reference 70 kg (unitless)")    # Table S3: Effect of weight on Vc = 0.464 (SE 4.7% CV)

    # Allometric exponents on Vp, Q, and Vmax -- omitted from Table S3 but explicitly
    # reported as active in Results ('weight was found to impact clearance, central and
    # peripheral volumes of distribution, intercompartmental clearance and Vmax'; Vp
    # 0.41-3.84 L across 12.1-112 kg) and inherited from the Rosario 2015 Bayesian prior
    # (Rosario_2015_vedolizumab Table S4: 1 on Vp, 0.75 on Q, 0.75 on Vmax).
    cov_wt_vp   <- fixed(1);    label("Allometric exponent of weight on Vp, taken from Rosario 2015 prior (unitless)")   # Results text (Vp 0.41-3.84 L across 12.1-112 kg) and Rosario 2015 Table S4
    cov_wt_q    <- fixed(0.75); label("Allometric exponent of weight on Q, taken from Rosario 2015 prior (unitless)")    # Results text and Rosario 2015 Table S4
    cov_wt_vmax <- fixed(0.75); label("Allometric exponent of weight on Vmax, taken from Rosario 2015 prior (unitless)") # Results text and Rosario 2015 Table S4

    # Inter-individual variability -- Stein 2025 Supplemental Table 3
    # Translated from reported %CV via omega^2 = log(CV^2 + 1) and
    # cov(i, j) = corr(i, j) * sqrt(omega_i^2 * omega_j^2):
    #   IIVCL   = 33.2%  (SE 4.8%)  -> var = log(0.332^2 + 1) = 0.104563
    #   IIVV1   = 19%    (SE 5.2%)  -> var = log(0.19^2 + 1)  = 0.035464
    #   IIVVmax = 108.6% (SE 5.4%)  -> var = log(1.086^2 + 1) = 0.779047
    #   corr(CL, Vc)   =  0.556 -> cov =  0.033856
    #   corr(CL, Vmax) = -0.19  -> cov = -0.054216
    #   corr(Vc, Vmax) = -0.247 -> cov = -0.041047
    etalcl + etalvc + etalvmax ~ c(
       0.104563,
       0.033856,  0.035464,
      -0.054216, -0.041047, 0.779047
    )  # Table S3: IIVCL 33.2%, IIVV1 19%, IIVVmax 108.6%, corr(CL,Vc) 0.556, corr(CL,Vmax) -0.19, corr(Vc,Vmax) -0.247

    # Fixed IIV terms required by NONMEM SAEM MU-referencing -- Table S3
    #   IIVV2 = 10% FIX -> var = log(0.10^2 + 1) = 0.009950
    #   IIVQ  = 11% FIX -> var = log(0.11^2 + 1) = 0.012027
    #   IIVKM = 12% FIX -> var = log(0.12^2 + 1) = 0.014297
    etalvp ~ fixed(0.009950)  # Table S3: IIVV2 = 10 FIX (%CV)
    etalq  ~ fixed(0.012027)  # Table S3: IIVQ = 11 FIX (%CV)
    etalkm ~ fixed(0.014297)  # Table S3: IIVKM = 12 FIX (%CV)

    # Residual unexplained variability -- Stein 2025 Methods (LTBS) and Supplemental Table 3
    # Log-transform-both-sides (LTBS) additive error on log scale corresponds to lnorm(expSd)
    # in nlmixr2: expSd = sqrt(log(0.504^2 + 1)) = 0.4754 (exact 50.4% CV).
    expSd <- 0.4754; label("Log-normal residual error SD under LTBS; 50.4% CV (unitless)")  # Table S3: Residual error = 50.4% CV (SE 5.6% CV)
  })

  model({
    # 1. Unit conversion for canonical SI ALB (g/L) to source-paper g/dL
    alb_gdL <- ALB * 0.1

    # 2. Individual PK parameters
    cl <- exp(lcl + etalcl) *
      (WT / 70)^cov_wt_cl *
      (alb_gdL / 4)^cov_alb_cl *
      (1 + cov_prior_bio_cl * PRIOR_BIO)
    vc   <- exp(lvc   + etalvc)   * (WT / 70)^cov_wt_vc
    vp   <- exp(lvp   + etalvp)   * (WT / 70)^cov_wt_vp
    q    <- exp(lq    + etalq)    * (WT / 70)^cov_wt_q
    vmax <- exp(lvmax + etalvmax) * (WT / 70)^cov_wt_vmax
    km   <- exp(lkm   + etalkm)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Central concentration (mg / L = ug / mL) and ODE system
    Cc <- central / vc

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 -
      vmax * Cc / (km + Cc)
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Observation error (log-transform-both-sides)
    Cc ~ lnorm(expSd)
  })
}
